"""Default NO doublet PES and correlation references. No stored energies."""
from pathlib import Path
import os
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import lib

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
checks = runpy.run_path(str(root/"bridge/study_checks.py"))


def point(method, basis, r, reverse=False):
    axis = np.array([.36,.48,.80]) if reverse else np.array([0.,0.,1.])
    atoms = [dict(el=el,x=float(x),y=float(y),z=float(z))
             for el,(x,y,z) in zip("NO",[axis*0,r*axis])]
    if reverse:
        atoms.reverse()
    return dict(method=method, task="sp", basis=basis, atoms=atoms, kind="pyscf",
                multiplicity=2, charge=0, cores=1, memoryMB=512, pyscf=dict(convTol=1e-10))


@unittest.skipUnless(sys.platform=="win32" and pyscf.__version__=="2.15.1","tested CPU implementation")
class NOReference(unittest.TestCase):
    def test_pes(self):
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_UHF_OPT="auto",AETHER_OPT_METRIC="auto"):
            for basis,methods,distances in [("sto-3g",["uhf","mp2"],[1.15,1.173]),
                                           ("3-21g",["uhf"],[1.173,1.219])]:
                for r in distances:
                    for method in methods:
                        q = point(method,basis,r)
                        a = jobs["run"](q,verbose=0)
                        self.assertFalse(checks["_molecular_result"](q,a))
                        self.assertIn("spin-expectation-review",checks["observe"](q,a))
                        ex = a["execution"]
                        self.assertEqual(ex["noPiBranch"]["piElectrons"],[3,2])
                        self.assertEqual(ex["internalUHF"]["checked"],1)
                        self.assertGreaterEqual(ex["internalUHF"]["minCurvature"],-1e-5)
                        self.assertAlmostEqual(ex["spinPairs"]["excess"],a["spinSquare"]-.75)
                        b = jobs["run"](point(method,basis,r,True),verbose=0)
                        self.assertLess(abs(b["energy"]-a["energy"]),1e-9)

    def test_study_preserves_implicit_guess(self):
        api = runpy.run_path(str(root/"bridge/study_api.py"))
        q = point("uhf","3-21g",1.173)
        with patch.dict(os.environ,AETHER_UHF_OPT="auto",AETHER_OPT_METRIC="auto"):
            result = api["execute"](q,_jobs=jobs)
        self.assertNotIn("guess",q["pyscf"])
        self.assertEqual(result["execution"]["noPiBranch"]["piElectrons"],[3,2])
        self.assertIn("spin-expectation-review",checks["observe"](q,result))

    def test_explicit_state(self):
        q = point("uhf","6-31g",1.45)
        q["pyscf"]["guess"] = "minao"
        with lib.with_omp_threads(1):
            r = jobs["run"](q,verbose=0)
        self.assertNotIn("noPiBranch",r["execution"])
