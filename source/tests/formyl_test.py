"""Unseeded open-shell formyl. Distinguish stationary UHF from pure spin."""
import sys
from pathlib import Path
import os, runpy, unittest
from unittest.mock import patch
import numpy as np
import pyscf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
checks = runpy.run_path(str(root/"bridge/study_checks.py"))

def request(task="opt", **opts):
    a = [dict(el=s, x=x, y=y, z=z) for s,x,y,z in (
        ("O",.1,-.21,0.),("C",1.24,.08,.01),("H",1.78,.93,.01))]
    return dict(method="uhf", task=task, charge=0, multiplicity=2, atoms=a, basis="sto-3g",
                memoryMB=768, cores=1, pyscf=dict(convTol=1e-11, **opts))

@unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1", "Windows PySCF route")
class Formyl(unittest.TestCase):
    @patch.dict(os.environ,AETHER_UHF_OPT="auto",AETHER_OPT_METRIC="auto")
    def test_minimum_and_cold_replay(self):
        q = request(optGradientTol=1.e-5)
        r = jobs["run"](q, verbose=0)
        self.assertEqual(checks["_molecular_result"](q,r),"")
        ex = r["execution"]
        self.assertEqual(ex["optimization"]["evaluations"],ex["formylBranch"]["checked"])
        self.assertGreater(ex["internalUHF"]["minCurvature"],0)
        self.assertIn("spin-expectation-review",checks["observe"](dict(q,kind="pyscf"),r))
        self.assertIn("minOccupiedOverlap",ex["formylBranch"])
        self.assertAlmostEqual(r["energy"],-111.738555294,places=8)
        for order in ((0,1,2),(2,0,1)):
            atoms = [dict(el=r["atoms"][i]["el"],x=r["atoms"][i]["z"],
                          y=r["atoms"][i]["x"],z=r["atoms"][i]["y"]) for i in order]
            v = jobs["run"](dict(request("sp"),atoms=atoms),verbose=0)
            self.assertAlmostEqual(v["energy"],r["energy"],places=9)
            p = v["execution"]["spinPairs"]
            self.assertEqual(p["normalOccupations"],[1,1])
            self.assertAlmostEqual(p["excess"],v["spinSquare"]-.75,places=10)
            self.assertGreater(p["normalExcess"],.4)
            self.assertTrue(p["review"])

    def test_preserve_intent(self):
        for q in [request("sp",guess="minao"), dict(request("sp"),basis="6-31g")]:
            v = jobs["run"](q,verbose=0)
            self.assertNotIn("formylBranch",v["execution"])
