"""RHF dimer relaxation with an analytical Hessian and isotope modes."""
import copy
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import Mock, patch

import numpy as np
import pyscf
from pyscf import lib
import scipy

root = Path(__file__).resolve().parents[1]
run = runpy.run_path(str(root/"bridge/jobs.py"))["run"]
validate = runpy.run_path(str(root/"bridge/study_checks.py"))["_molecular_result"]


def dimer():
    atoms = [("F",0.,0.,0.), ("H",.94,.06,.02), ("F",2.73,.05,.1), ("H",3.2,-.74,-.09)]
    h, d = 1.007825032, 2.014101778
    return dict(method="rhf", task="optfreq", basis="sto-3g", cores=1, memoryMB=768,
                charge=0, multiplicity=1, atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in atoms],
                pyscf=dict(convTol=1.e-11, maxCycle=100, optSteps=90, optGradientTol=1.e-7,
                           numericalHessian=False, masses=[0,h,0,h], massSets=[[0,d,0,d],[0,d,0,h]]))


class DimerSpectrum(unittest.TestCase):
    def test_exclusions(self):
        class Captured(Exception):
            pass
        for opts, env in ((dict(guess="minao"),{}), (dict(numericalHessian=True),{}),
                          (dict(stability="internal"),{}), (dict(diisSpace=7),{}),
                          (dict(optGradientTol=1.e-5),{}), (dict(convTol=1.e-8),{}),
                          ({},dict(AETHER_RHF_DIMER_OPT="cartesian")),
                          ({},dict(AETHER_OPT_METRIC="identity")),
                          ({},dict(AETHER_OPT_SPECTRUM="off"))):
            q = dimer()
            q["pyscf"].update(opts)
            capture = Mock(side_effect=Captured)
            with self.subTest(opts=opts,env=env), patch.dict(os.environ,env), patch.dict(run.__globals__,optimize=capture):
                with self.assertRaises(Captured):
                    run(q, verbose=0)
                self.assertFalse(capture.call_args.kwargs["dimer_spectrum"])
                self.assertFalse(capture.call_args.kwargs["bond_metric"])

    @unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1"
                         and np.lib.NumpyVersion(scipy.__version__) >= "1.12.0", "qualified RHF chart")
    def test_chart_and_fallback(self):
        lib.num_threads(1)
        q = dimer()
        with patch.dict(os.environ, AETHER_OPT_SPECTRUM="auto", AETHER_OPT_METRIC="auto",
                        AETHER_RHF_DIMER_OPT="auto"):
            fast = run(copy.deepcopy(q),verbose=0)
            with patch.dict(os.environ,AETHER_OPT_SPECTRUM="off"):
                base = run(copy.deepcopy(q),verbose=0)
            with patch.dict(run.__globals__,_hessian_branch=lambda mf:False):
                fallback = run(copy.deepcopy(q),verbose=0)
        self.assertEqual(base["trajectory"],fallback["trajectory"])
        self.assertEqual(base["frequencies"],fallback["frequencies"])
        ref, opt = [r["execution"]["optimization"] for r in (base,fast)]
        self.assertEqual(opt["coordinates"],"flexible-dimer")
        self.assertLess(opt["evaluations"],ref["evaluations"])
        self.assertLess(abs(base["energy"]-fast["energy"]),1.e-9)
        for r in (base,fast):
            self.assertFalse(validate(q,r))
            self.assertLessEqual(r["maxGradientHaBohr"],q["pyscf"]["optGradientTol"])
            self.assertEqual(len(r["massSeries"]["variants"]),2)
            self.assertFalse(r["numericalHessian"])
        def modes(r):
            return np.array([x["frequencies"] for x in [r,*r["massSeries"]["variants"]]])
        np.testing.assert_allclose(modes(base),modes(fast),rtol=0,atol=.02)
        self.assertTrue(np.all(modes(fast)>0))


if __name__ == "__main__":
    unittest.main()
