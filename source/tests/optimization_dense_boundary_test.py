"""Bounded RHF integral expansion and spin stability at the 20-AO limit."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch
import pyscf

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1] / "bridge/jobs.py"))


@unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1", "Windows small RHF")
class DenseBoundary(unittest.TestCase):
    def test_hcn(self):
        spec = dict(task="opt", method="rhf", basis="6-31g", charge=0, multiplicity=1,
                    cores=1, memoryMB=768, atoms=[dict(el=s, x=x, y=y, z=z) for s,x,y,z in
                    [("H",-.03,0.,-1.1), ("C",.02,.003,0.), ("N",.04,.01,1.22)]],
                    pyscf=dict(convTol=1.e-11, optGradientTol=1.e-5, maxCycle=100))
        with patch.dict(os.environ, AETHER_OPT_METRIC="auto", AETHER_RHF_OPT="auto"):
            fast = jobs["run"](spec, verbose=0)
        with patch.dict(os.environ, AETHER_RHF_OPT="off"):
            ref = jobs["run"](spec, verbose=0)
        ex = fast["execution"]
        self.assertEqual(ex["nao"], 20)
        self.assertEqual(ex["scfCalls"], ex["denseRHFCalls"])
        self.assertNotIn("denseRHFCalls", ref["execution"])
        self.assertAlmostEqual(fast["energy"], ref["energy"], places=10)
        self.assertEqual(ex["optimization"], ref["execution"]["optimization"])
        self.assertEqual(ex["rhfToUhf"]["review"], ex["rhfToUhf"]["minCurvature"] <= 1.e-5)
        for point in (fast, ref):
            self.assertTrue(point["optimizationConverged"])
            self.assertLessEqual(point["maxGradientHaBohr"],1.e-5)
