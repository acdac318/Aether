"""Tight H/D harmonic relaxation must resolve orbital noise before comparing trial forces."""
import os
import runpy
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

from pyscf import __version__, lib

ref = runpy.run_path(str(Path(__file__).with_name("optimization_bent_spectrum_test.py")))


@unittest.skipUnless(sys.platform == "win32" and __version__ == "2.15.1", "qualified PySCF driver")
class TightRadical(unittest.TestCase):
    def test_window_and_explicit_choices(self):
        dispatch = ref["BentIsotopes"]().dispatch
        with patch.dict(os.environ, AETHER_BENT_TIGHT="auto"):
            for tol in (1.e-7, 2.e-7):
                q = ref["formyl"]()
                q["pyscf"]["optGradientTol"] = tol
                self.assertTrue(dispatch(q))
                self.assertFalse(dispatch(q, AETHER_BENT_TIGHT="off"))
                for option in (dict(guess="minao"), dict(convTol=2.e-11), dict(numericalHessian=True),
                               dict(stability="internal"), dict(damping=.1)):
                    u = dict(q, pyscf={**q["pyscf"], **option})
                    self.assertFalse(dispatch(u))
            with self.assertRaisesRegex(ValueError,"gradient tolerance"):
                dispatch(dict(q,pyscf=dict(q["pyscf"],optGradientTol=5.e-8)))
            q["pyscf"]["optGradientTol"] = 3.e-7
            self.assertTrue(dispatch(q, AETHER_BENT_TIGHT="off"))

    def test_two_multiplicities(self):
        for spin, geom in [(1,[("O",0,0,0),("O",1.32,.03,.01),("H",-.31,.91,.09)]),
                           (2,[("H",-.48,.92,.1),("O",1.23,.03,.02),("N",0,.01,0)])]:
            q = ref["formyl"]()
            q.update(multiplicity=spin+1,atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in geom])
            q["pyscf"].update(optGradientTol=1.e-7, masses=[1.007825032 if e=="H" else 0. for e,*_ in geom],
                              massSets=[[2.014101778 if e=="H" else 0. for e,*_ in geom]])
            with self.subTest(spin=spin), lib.with_omp_threads(1), patch.dict(os.environ, AETHER_BENT_TIGHT="auto"):
                r = ref["run"](q,verbose=0)
                self.assertFalse(ref["checks"]["_molecular_result"](q,r))
                self.assertLessEqual(r["maxGradientHaBohr"],q["pyscf"]["optGradientTol"])
                e = r["execution"]
                b = e["uhfBranch"]
                self.assertEqual(b["trialOrbitalTarget"],1.e-9)
                self.assertTrue(b["spectrumStationary"])
                self.assertLessEqual(b["spectrumResidual"],1.e-9)
                self.assertGreater(b["minOccupiedOverlap"],.92)
                self.assertEqual(b["checked"],e["optimization"]["accepted"]+1)
                self.assertGreater(min(r["frequencies"]),0.)
                self.assertLess(r["massSeries"]["variants"][0]["deltaZpeCm"],0.)


if __name__ == "__main__":
    unittest.main()
