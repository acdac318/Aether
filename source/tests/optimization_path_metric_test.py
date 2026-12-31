"""Numerical controls for local metric reuse and optimization proposals."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import Mock, patch

import numpy as np
from pyscf import gto, lib, scf

base = Path(__file__).resolve().parents[1]/"bridge"
ae = runpy.run_path(str(base/"aether_scf.py"))
jobs = runpy.run_path(str(base/"jobs.py"))


class MetricPath(unittest.TestCase):
    def setUp(self):
        old = lib.num_threads()
        lib.num_threads(1)
        self.addCleanup(lib.num_threads, old)

    @staticmethod
    def hf(distance):
        mol = gto.M(atom=[("F", (0, 0, 0)), ("H", (0, 0, distance))],
                    basis="sto-3g", verbose=0, max_memory=768)
        mf = scf.RHF(mol)
        mf.chkfile = None
        mf.conv_tol = 1.e-11
        return mf

    def test_overlap_maps_are_local_to_the_current_solve(self):
        memory = ae["PathMemory"]()
        memory.maps = Mock(wraps=memory.maps)
        for i, x in enumerate((.9, .91, .925), 1):
            mf, _, report = ae["solve"](self.hf(x), memory=memory)
            self.assertTrue(mf.converged)
            self.assertFalse(report["warnings"])
            self.assertEqual(memory.maps.call_count, i)
            # Independently reconstruct the projector saved for prediction.
            root, _ = memory.maps._mock_wraps(mf.get_ovlp())
            orbitals = mf.mo_coeff[:, mf.mo_occ>0]
            np.testing.assert_array_equal(memory.history.entries[-1][1], root @ orbitals)

    def test_custom_overlap_and_state_change(self):
        memory = ae["PathMemory"]()
        memory.maps = Mock(wraps=memory.maps)
        mf = self.hf(.9)
        mf.get_ovlp = Mock(wraps=mf.get_ovlp)
        self.assertFalse(ae["_reuse_metric"](mf))
        first, _, report = ae["solve"](mf, memory=memory)
        self.assertFalse(report["warnings"])
        self.assertEqual(memory.maps.call_count, 2)
        other = first.copy()
        other.mo_coeff = first.mo_coeff[:, ::-1]
        diagnostic = dict(warnings=[])
        memory.commit(other, diagnostic)
        self.assertIn("branch-change", diagnostic["warnings"])
        self.assertLess(diagnostic["referenceOverlap"], .92)
        self.assertEqual(memory.history.entries, [])

    def test_distorted_water_reaches_the_force_target(self):
        from scipy import __version__
        if np.lib.NumpyVersion(__version__) < "1.12.0":
            self.skipTest("SciPy BFGS hess_inv0")
        atoms = [dict(el=a, x=x, y=y, z=z) for a, x, y, z in
                 [("O",0.,0.,0.), ("H",1.05,.02,-.01), ("H",-.36,.83,.07)]]
        spec = dict(method="rhf", task="opt", atoms=atoms, cores=1,
                    memoryMB=768, charge=0, multiplicity=1, basis="sto-3g",
                    pyscf=dict(aetherSCF="auto", maxCycle=100, convTol=1.e-11,
                               optSteps=90, optGradientTol=1.e-5))
        with patch.dict(os.environ, AETHER_PATH_METRIC="on", AETHER_OPT_METRIC="bond"):
            result = jobs["run"](spec, verbose=0)
        self.assertTrue(result["converged"] and result["optimizationConverged"])
        self.assertLessEqual(result["maxGradientHaBohr"], spec["pyscf"]["optGradientTol"])
        self.assertEqual(result["execution"]["optimization"]["metric"], "bond-center-of-mass")
        self.assertEqual(result["execution"]["aether"]["trajectoryAlerts"], 0)


if __name__ == "__main__":
    unittest.main()
