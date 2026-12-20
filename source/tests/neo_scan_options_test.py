"""Scan options: shared fixed-centre block, forked workers and energy acceptance.

Every option must reproduce the default scan energies."""
from pathlib import Path
import json
import multiprocessing as mp
import subprocess
import sys
import unittest

import numpy as np
from pyscf import gto

root = Path(__file__).resolve().parents[1]
if (root / "python/src/aether_research").is_dir():
    sys.path.insert(0, str(root / "python/src"))

import aether_research as ae
from aether_research.multicomponent import ScanIntegrals, fixed_block


def water(x):
    return [dict(el="H",x=x,y=0,z=.58), dict(el="O",x=0,y=0,z=0),
            dict(el="H",x=-.76,y=0,z=.58)]


FRAMES = [water(x) for x in (.74,.76,.78,.80)]
BASE = dict(sites=[1], basis="cc-pvdz", energy_only=True, predictor="auto", integral_reuse=True,
            cores=1, memoryMB=1024)


def energies(result):
    rows = sorted(result["points"], key=lambda p: p["index"])
    return np.array([[p["neo"][s]["energyHa"] for s in "HD"] for p in rows])


class ScanOptionsTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.reference = energies(ae.neo_scan(FRAMES, workers=1, **BASE))

    def test_shared_prefix_is_the_scan_invariant_block(self):
        mol = gto.M(atom=[("O",(0,0,0)),("H",(-.76,0,.58)),("H",(.74,0,.58))], basis="cc-pvdz", verbose=0)
        raw, packed = fixed_block(mol, 2)
        own = ScanIntegrals(mol, 2)
        own.update(mol)
        given = ScanIntegrals(mol, 2, (raw, packed))
        counts = given.update(mol)
        self.assertEqual(counts["reused"], raw.size)
        np.testing.assert_array_equal(given.eri[:raw.size], own.eri[:raw.size])
        np.testing.assert_allclose(given.eri, own.eri, rtol=0, atol=1e-13)
        np.testing.assert_allclose(given.rhf, own.rhf, rtol=0, atol=1e-13)

    def test_shared_block_with_spawned_workers(self):
        out = ae.neo_scan(FRAMES, workers=2, share_fixed=True, start_method="spawn", **BASE)
        np.testing.assert_allclose(energies(out), self.reference, rtol=0, atol=2e-11)
        self.assertTrue(all(p["solver"] == "joint-verified" for p in out["points"]))

    @unittest.skipUnless("fork" in mp.get_all_start_methods(), "fork is unavailable on this platform")
    def test_shared_block_with_forked_workers(self):
        # Fork from a fresh interpreter: a test runner may already own threads, and forking a
        # multi-threaded process is exactly what callers of start_method="fork" must avoid.
        script = (
            "import json, sys\n"
            "sys.path[:0] = json.loads(sys.argv[1])\n"
            "import aether_research as ae\n"
            "frames, base = json.loads(sys.argv[2]), json.loads(sys.argv[3])\n"
            "out = ae.neo_scan(frames, workers=2, share_fixed=True, start_method='fork', **base)\n"
            "rows = sorted(out['points'], key=lambda p: p['index'])\n"
            "print(json.dumps([[p['neo'][s]['energyHa'] for s in 'HD'] for p in rows]))\n")
        extra = [str(root / "python/src")] if (root / "python/src/aether_research").is_dir() else []
        done = subprocess.run([sys.executable, "-c", script, json.dumps(extra), json.dumps(FRAMES), json.dumps(BASE)],
                              capture_output=True, text=True, timeout=600)
        self.assertEqual(done.returncode, 0, done.stderr[-2000:])
        np.testing.assert_allclose(np.array(json.loads(done.stdout.splitlines()[-1])), self.reference, rtol=0, atol=2e-11)

    def test_fork_requires_single_threaded_workers(self):
        with self.assertRaises(ValueError):
            ae.neo_scan(FRAMES, workers=2, start_method="fork", **dict(BASE, cores=2))

    def test_default_acceptance_is_unchanged(self):
        out = ae.neo_scan(FRAMES, workers=1, **BASE)
        for p in out["points"]:
            for s in "HD":
                r = p["neo"][s]
                self.assertEqual((r["acceptance"], r["verificationRetries"]), ("state", 0))
                self.assertLess(r["jointResidual"], 1e-8)
                self.assertLess(r["deltaDensity"], 1e-8)

    def test_energy_acceptance_is_recorded_and_accurate(self):
        out = ae.neo_scan(FRAMES, workers=1, energy_options=dict(accept="energy"), **BASE)
        np.testing.assert_allclose(energies(out), self.reference, rtol=0, atol=2e-11)
        for p in out["points"]:
            for s in "HD":
                r = p["neo"][s]
                self.assertEqual(r["acceptance"], "energy")
                self.assertLess(r["verificationDeltaHa"], 1e-11)
                self.assertLess(r["jointResidual"], 1e-5)

    def test_unknown_acceptance_is_refused(self):
        with self.assertRaises(ValueError):
            ae.neo_scan(FRAMES[:2], workers=1, energy_options=dict(accept="loose"), **BASE)


if __name__ == "__main__":
    unittest.main()
