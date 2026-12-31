"""Numerical UHF vibrational derivatives on isolated doublet branches."""
from pathlib import Path
import copy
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
check = runpy.run_path(str(root/"bridge/study_checks.py"))["_molecular_result"]


def radical():
    return dict(task="freq", method="uhf", charge=0, multiplicity=2, cores=1,
                basis="6-31g", memoryMB=768,
                atoms=[dict(el="O",x=-.65,y=0.,z=0.),dict(el="O",x=.68,y=.05,z=.04),
                       dict(el="H",x=1.14,y=.89,z=.1)],
                pyscf=dict(convTol=1.e-11, maxCycle=100, numericalHessian=True,
                           hessianSCFGradTol=1.e-9, masses=[0.,0.,1.00782503223],
                           massSets=[[0.,0.,2.01410177812]]))


class RelativeMetric(unittest.TestCase):
    def test_relative_gram_and_restore_on_error(self):
        class Probe:
            def extrapolate(self,n):
                self.used = self._H.copy()
                raise ArithmeticError
        driver = jobs["_relative_cdiis_type"](Probe)()
        initial = np.array([[0.,1.,1.],[1.,4.e-18,1.e-18],[1.,1.e-18,2.e-18]])
        original = initial.copy()
        driver._H = initial
        with self.assertRaises(ArithmeticError):
            driver.extrapolate(2)
        self.assertIs(driver._H,initial)
        np.testing.assert_array_equal(driver._H,original)
        np.testing.assert_array_equal(driver.used,[[0.,1.,1.],[1.,1.,.25],[1.,.25,.5]])


@unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1", "Windows UHF")
class DoubletDisplacements(unittest.TestCase):
    def test_scope(self):
        class Stop(Exception):
            pass
        def relative(parent):
            raise Stop(True)
        def reference_done(*args):
            raise Stop(False)
        def active(q):
            with patch.dict(jobs["run"].__globals__, vibration=reference_done,
                            _relative_cdiis_type=relative):
                with self.assertRaises(Stop) as result:
                    jobs["run"](q,verbose=0)
                return result.exception.args[0]
        with patch.dict(os.environ,AETHER_HESSIAN_CDIIS="auto"):
            self.assertTrue(active(radical()))
            for kw in (dict(hessianSCFGradTol=1.e-6), dict(hessianSCFGradTol=0.)):
                q = radical()
                q["pyscf"].update(kw)
                self.assertFalse(active(q))

    def test_transported_doublet_and_saved_record(self):
        q = radical()
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_HESSIAN_CDIIS="auto"):
            r = jobs["run"](copy.deepcopy(q),verbose=0)
        self.assertEqual(check(q,r),"")
        st = r["execution"]["hessianSCF"]
        audit = st["internalUHF"]
        self.assertTrue(audit["relativeCDIIS"])
        self.assertEqual(audit["checked"],19)
        self.assertEqual(audit["displacements"],18)
        self.assertLess(st["maxOrbitalGradient"],q["pyscf"]["hessianSCFGradTol"])
        self.assertLess(st["maxAbsDeltaHa"],q["pyscf"]["convTol"])
        self.assertEqual(len(r["massSeries"]["variants"]),1)
        for key,bad in (("displacements",17),("relativeCDIIS",False),("minDisplacedOverlap",.7),
                        ("maxSpinExcess",.5),("minCurvature",0.),("minDisplacedOverlap",float("nan"))):
            with patch.dict(audit,{key:bad}):
                self.assertTrue(check(q,r),key)
        # Old records do not have the new continuity fields.
        for key in ("relativeCDIIS","displacements","minDisplacedOverlap","maxSpinExcess"):
            del audit[key]
        self.assertEqual(check(q,r),"")

    def test_reject_occupied_space_change(self):
        ae = jobs["_molecular_scf"]()
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_HESSIAN_CDIIS="auto"), \
             patch.dict(ae,match=lambda *args:.8), self.assertRaisesRegex(ValueError,"lost its occupied"):
            jobs["run"](radical(),verbose=0)


if __name__=="__main__":
    unittest.main()
