"""Matched reference, actual local circuits, and partial-result tests."""
import json
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
from importlib.util import find_spec

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bridge"))
import method_comparison as cmp

EXAMPLE = json.loads((ROOT/"examples/method-comparison.json").read_bytes())
AER = find_spec("qiskit") and find_spec("qiskit_aer")
H2 = dict(EXAMPLE, atoms=[dict(el="H", x=0, y=0, z=z) for z in (0., .74)], activeSweep=[])


@unittest.skipUnless(find_spec("pyscf"), "PySCF needed for the closed-shell reference")
class ComparisonTests(unittest.TestCase):
    @unittest.skipUnless(AER, "Qiskit and Aer needed for circuit tests")
    def test_matched_lih_and_full_ci(self):
        with patch.object(cmp, "_molecule", wraps=cmp._molecule) as rhf:
            output = cmp.calculate(EXAMPLE)
            self.assertEqual(rhf.call_count, 1)
        json.dumps(output, allow_nan=False)
        self.assertEqual(output["format"], "aether.method-comparison.v1")
        self.assertTrue(output["converged"], output["warnings"])
        self.assertFalse(output["hardwareSubmission"])
        self.assertEqual(output["physicalAccuracy"], "unverified")
        self.assertEqual([r["method"] for r in output["rows"]], EXAMPLE["methods"])
        rows = {r["method"]: r for r in output["rows"]}
        for r in rows.values():
            self.assertEqual(r["status"], "ok", r)
            self.assertLess(abs(r["spinSquared"]), 1.e-7)
            active = r["method"] in ("CASCI", "VQE", "SQD")
            self.assertEqual(r["hamiltonianId"], output["hamiltonianId" if active else "fullHamiltonianId"])
            self.assertAlmostEqual(r["standaloneSeconds"], r["seconds"]+r["sharedSeconds"])
        self.assertAlmostEqual(rows["RHF"]["energyHa"], -7.86186476981, places=8)
        self.assertAlmostEqual(rows["MP2"]["energyHa"], -7.87476886626, places=8)
        self.assertAlmostEqual(rows["CCSD"]["energyHa"], -7.88231382, places=7)
        self.assertAlmostEqual(rows["CASCI"]["energyHa"], -7.86212883344, places=8)
        self.assertAlmostEqual(rows["VQE"]["energyHa"], rows["CASCI"]["energyHa"], places=8)
        self.assertGreater(rows["VQE"]["circuit"]["twoQubitGates"], 0)
        self.assertEqual(rows["VQE"]["circuit"]["shots"], 0)
        self.assertGreaterEqual(rows["SQD"]["deltaMilliHa"], -1.e-6)
        self.assertEqual(rows["SQD"]["circuit"]["shots"], EXAMPLE["shots"])
        self.assertAlmostEqual(rows["SQD"]["sharedSeconds"], rows["VQE"]["standaloneSeconds"])
        self.assertLess(rows["SQD"]["selectedResidualHa"], 1.e-8)
        self.assertEqual(output["activeSpace"]["orbitalIndices"], [2, 3])
        self.assertTrue(output["activeSweep"]["nested"])
        self.assertEqual(len(output["activeSweep"]["points"]), 4)
        self.assertGreater(output["activeSpace"]["truncationMilliHa"], 20.)
        self.assertAlmostEqual(rows["VQE"]["deltaFullCIMilliHa"],
                               output["activeSpace"]["truncationMilliHa"], places=6)
        self.assertAlmostEqual(output["reference"]["fullCI"]["energyHa"], -7.88232437888, places=8)

    @unittest.skipUnless(AER, "Qiskit and Aer needed for circuit tests")
    def test_reference_without_explicit_casci(self):
        r = cmp.calculate(dict(H2, methods=["SQD"]))
        self.assertEqual(len(r["rows"]), 1)
        row = r["rows"][0]
        self.assertTrue(row["converged"], row)
        self.assertAlmostEqual(r["reference"]["active"]["energyHa"], -1.13728383449, places=8)
        self.assertEqual(row["selectedDeterminants"], 2)
        self.assertAlmostEqual(row["deltaMilliHa"], 0., places=8)
        self.assertEqual(row["circuit"]["qubits"], 4)

    def test_spin_completion_matches_independent_spin_operator(self):
        from pyscf import lib
        a = dict(n=4, p=2, memory=10)
        ids, singlets = cmp._spin_complete([3+(12 << 4)], a)
        self.assertEqual(singlets.shape, (6, 2))
        with lib.with_omp_threads(1):
            for vector in singlets.T:
                c = np.zeros(36)
                c[ids] = vector
                self.assertAlmostEqual(cmp._spin(c.reshape(6, 6), a), 0., places=11)

    def test_manual_choice_and_rejected_sweep(self):
        r = cmp.calculate(dict(EXAMPLE, methods=["CASCI"], orbitalIndices=[6, 2],
                               activeSweep=[dict(activeElectrons=2, activeOrbitals=2, orbitalIndices=[2, 3])]))
        self.assertEqual(r["activeSpace"]["orbitalIndices"], [2, 6])
        self.assertFalse(r["activeSweep"]["nested"])
        self.assertIsNone(r["activeSweep"]["withinTolerance"])
        self.assertIsNone(r["rows"][0]["deltaFullCIMilliHa"])
        self.assertNotEqual(*[p["hamiltonianId"] for p in r["activeSweep"]["points"]])

    def test_energy_window_preserves_degeneracy_and_tests_outer_shells(self):
        opts = dict(EXAMPLE, methods=["CASCI"], activeSweep=[], activeWindowEV=0,
                    activeExpansionSteps=3, toleranceMilliHa=1.)
        r = cmp.calculate(opts)
        choice, sweep = r["selection"], r["activeSweep"]
        self.assertEqual(choice["mode"], "energy-window")
        self.assertEqual([x["index"] for x in choice["occupied"]], [2])
        self.assertEqual([x["index"] for x in choice["virtual"]], [3])
        self.assertEqual({x["index"] for x in choice["excluded"]}, {1, 4, 5, 6})
        self.assertTrue(all(x["reason"] for x in choice["excluded"]))
        self.assertTrue(choice["limitations"])
        self.assertTrue(sweep["nested"])
        # The two degenerate pi orbitals must enter together.
        self.assertEqual([p["orbitalIndices"] for p in sweep["points"]],
                         [[2,3], [2,3,4,5], [2,3,4,5,6], [1,2,3,4,5,6]])
        self.assertTrue(sweep["fullBasisReached"])
        self.assertTrue(sweep["withinTolerance"])
        self.assertFalse(sweep["twoStepPlateau"])
        with self.assertRaisesRegex(ValueError, "energy window"):
            cmp.calculate(dict(opts, orbitalIndices=[2, 3]))

    def test_partial_degenerate_shells_are_identified_and_can_be_avoided(self):
        n2 = dict(H2, atoms=[dict(el="N", x=0, y=0, z=z) for z in (0., 2.2)], methods=["CASCI"])
        manual = cmp.calculate(dict(n2, orbitalIndices=[7, 8],
                                    activeSweep=[dict(activeElectrons=4, activeOrbitals=4)]))
        pairs = manual["activeSpace"]["splitDegeneracies"]
        self.assertEqual([p["orbitalIndices"] for p in pairs], [[6, 7], [8, 9]])
        self.assertTrue(any("near-degenerate" in w for w in manual["warnings"]))
        self.assertIsNone(manual["activeSweep"]["withinTolerance"])
        self.assertFalse(manual["activeSweep"]["points"][1]["splitDegeneracies"])
        auto = cmp.calculate(dict(n2, activeWindowEV=0, activeExpansionSteps=1))
        self.assertFalse(auto["activeSpace"]["splitDegeneracies"])
        self.assertEqual(auto["activeSpace"]["orbitalIndices"], [6, 7, 8, 9])
        self.assertAlmostEqual(auto["rows"][0]["energyHa"], manual["activeSweep"]["points"][1]["energyHa"])

    @unittest.skipUnless(find_spec("qiskit"), "Install the quantum extra for the statevector test")
    def test_four_electrons_stay_in_the_singlet_sector(self):
        from qiskit.quantum_info import Statevector
        from pyscf import lib
        a = dict(n=4, p=2)
        circuit = cmp._circuit(4, 2, 2)
        angles = np.linspace(-.2, .4, circuit.num_parameters)
        prepared = np.asarray(Statevector.from_instruction(circuit.assign_parameters(angles)))[cmp._sector(a)]
        self.assertAlmostEqual(np.linalg.norm(prepared), 1., places=12)
        self.assertAlmostEqual(np.max(abs(prepared.imag)), 0., places=12)
        with lib.with_omp_threads(1):
            self.assertAlmostEqual(cmp._spin(np.ascontiguousarray(prepared.real), a), 0., places=11)

    def test_failed_or_unavailable_solvers_keep_prior_results(self):
        r = cmp.calculate(dict(H2, methods=["RHF", "CASCI"], activeOrbitals=3))
        self.assertEqual(r["rows"][0]["status"], "ok")
        self.assertEqual(r["rows"][1]["status"], "skipped")
        self.assertIsNone(r["rows"][1]["energyHa"])
        self.assertFalse(r["converged"])
        with patch.object(cmp, "_vqe", side_effect=ImportError("circuit dependency absent")):
            r = cmp.calculate(dict(H2, methods=["MP2", "VQE", "SQD"]))
            self.assertEqual([row["status"] for row in r["rows"]], ["ok", "failed", "skipped"])
            self.assertIn("dependency", r["rows"][1]["reason"])
            self.assertTrue(r["reference"]["active"]["converged"])
        with self.assertRaisesRegex(ValueError, "singlet"):
            cmp.calculate(dict(H2, multiplicity=3))

    def test_source_package_mapping(self):
        project=(ROOT.parent/"pyproject.toml").read_text(encoding="utf-8")
        self.assertIn('aether_research = "source/bridge"',project)
        self.assertTrue((ROOT/"bridge/method_comparison.py").is_file())


if __name__ == "__main__":
    unittest.main()
