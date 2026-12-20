"""End-to-end H/D trajectory checks, including independent process ownership."""
import math
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

root = Path(__file__).resolve().parents[1]
if (root / "python/src/aether_research").is_dir():
    sys.path.insert(0, str(root / "python/src"))

import aether_research as ae


def lih(distance):
    return [dict(el="Li", x=0, y=0, z=0), dict(el="H", x=0, y=0, z=distance)]


class ScanTest(unittest.TestCase):
    def test_energy_only_does_not_report_a_truncated_reference(self):
        atom = lih(1.5957)
        settings = dict(sites=[2], basis="6-31g")
        for isotope, expected in (("H", -7.942626764960211), ("D", -7.952998579050252)):
            row = ae.neo_energy(atom, **settings, isotope=isotope)
            self.assertTrue(row["converged"])
            self.assertEqual(row["solver"], "joint-verified")
            self.assertNotIn("clampedEnergyHa", row)
            self.assertLess(row["jointResidual"], 1e-8)
            self.assertLess(row["verificationDeltaHa"], 1e-11)
            self.assertAlmostEqual(row["energyHa"], expected, delta=2e-10)
        with patch.dict("os.environ", {"AETHER_JOINT_NEO": "off"}):
            fallback = ae.neo_energy(atom, **settings, isotope="D")
            self.assertEqual(fallback["solver"], "full-restart")
            self.assertAlmostEqual(fallback["energyHa"], row["energyHa"], delta=2e-10)
        with self.assertRaises(ValueError):
            ae.neo_energy(atom, **settings, isotope="T")

    def test_light_scan_projects_only_within_the_same_isotope(self):
        frames = [lih(1.5957), lih(1.61), lih(2.0)]
        result = ae.neo_scan(frames, [2], energy_only=True, basis="sto-3g")
        self.assertEqual([p["projectedInitialGuess"] for p in result["points"]], [False, True, False])
        for atoms, point in zip(frames, result["points"]):
            self.assertNotIn("energyHa", point)
            for symbol in ("H", "D"):
                single = ae.neo_energy(atoms, [2], basis="sto-3g", isotope=symbol)
                self.assertAlmostEqual(single["energyHa"], point["neo"][symbol]["energyHa"], delta=2e-10)

    def test_bad_atom_order_is_rejected_before_solving(self):
        with self.assertRaisesRegex(ValueError, "atom identities"):
            ae.neo_scan([lih(1.6), lih(1.61)[::-1]], [2])
        for bad in (0, -1, True):
            with self.assertRaisesRegex(ValueError, "workers"):
                ae.neo_scan([lih(1.6)], [2], workers=bad)

    def test_identical_order_and_isotope_energies(self):
        frames = [lih(1.59), lih(1.60), lih(1.62)]
        settings = dict(sites=[2], basis="sto-3g", cores=1)
        cold = ae.neo_scan(frames, reuse=False, **settings)
        self.assertFalse(any(row["projectedInitialGuess"] for row in cold["points"]))
        for workers in (1, 2):
            scan = ae.neo_scan(frames, workers=workers, **settings)
            self.assertEqual(scan["physicalConvergence"], "unresolved")
            self.assertEqual([row["index"] for row in scan["points"]], list(range(3)))
            self.assertEqual(sum(r["projectedInitialGuess"] for r in scan["points"]), 3 - workers)
            for ref, row in zip(cold["points"], scan["points"]):
                h, d = row["neo"]["H"], row["neo"]["D"]
                for iso in ("H", "D"):
                    result = row["neo"][iso]
                    self.assertTrue(result["converged"])
                    self.assertLess(result["trace"][-1]["nuclearResidual"], 1e-7)
                    self.assertTrue(math.isclose(result["energyHa"], ref["neo"][iso]["energyHa"],
                                                 rel_tol=0.0, abs_tol=2e-10))
                self.assertAlmostEqual(d["energyHa"] - h["energyHa"], ref["neo"]["deltaEnergyHa"], delta=2e-10)
                self.assertLess(d["nuclei"][0]["rmsA"], h["nuclei"][0]["rmsA"])


if __name__ == "__main__":
    unittest.main()
