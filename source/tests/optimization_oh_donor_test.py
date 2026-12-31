"""UHF/6-31G OH donating to water. Require the same stable doublet and modes."""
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
env = dict(AETHER_OH_DONOR="auto", AETHER_OH_WATER_OPT="auto", AETHER_UHF_OPT="auto",
           AETHER_OPT_METRIC="auto", AETHER_UHF_ENDPOINT="auto", AETHER_OPT_SPECTRUM="auto",
           AETHER_FRAGMENT_RADIUS="auto")
qualified = (sys.platform == "win32" and pyscf.__version__ == "2.15.1"
             and np.lib.NumpyVersion(scipy.__version__) >= "1.12.0")


def request():
    atoms = [("O",.01,.02,.03), ("H",.96,.04,.01), ("O",2.81,.14,-.06),
             ("H",3.11,.75,.66), ("H",3.19,.45,-.8)]
    h, d = 1.007825032, 2.014101778
    return dict(method="uhf",task="optfreq",basis="6-31g",cores=1,memoryMB=768,
                charge=0,multiplicity=2,atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in atoms],
                pyscf=dict(convTol=1.e-11,maxCycle=100,optSteps=90,optGradientTol=1.e-7,
                           numericalHessian=False,masses=[0,h,0,h,h],massSets=[[0,d,0,d,d],[0,d,0,h,h]]))


class Donor(unittest.TestCase):
    def test_routing(self):
        class Captured(Exception):
            pass

        def eligible(q, **changes):
            capture = Mock(side_effect=Captured)
            with patch.dict(os.environ,{**env,**changes}), patch.dict(run.__globals__,optimize=capture):
                with self.assertRaises(Captured):
                    run(q,verbose=0)
            return capture.call_args.kwargs["dimer_spectrum"]

        if qualified:
            self.assertTrue(eligible(request()))
            q = request()
            q["atoms"][0], q["atoms"][2] = q["atoms"][2], q["atoms"][0]
            self.assertTrue(eligible(q))
        self.assertFalse(eligible(request(),AETHER_OH_DONOR="off"))
        self.assertFalse(eligible(request(),AETHER_OPT_SPECTRUM="off"))
        for change in (dict(guess="minao"),dict(numericalHessian=True),dict(optGradientTol=1.e-6),
                       dict(convTol=1.e-9),dict(stability="internal")):
            q = request()
            q["pyscf"].update(change)
            self.assertFalse(eligible(q))
        for change in (dict(basis="sto-3g"),dict(cores=2)):
            self.assertFalse(eligible({**request(),**change}))
        q = request()
        q["atoms"][1].update(x=1.45)
        self.assertFalse(eligible(q))  # shared
        q = request()
        q["atoms"][1].update(x=-.19,y=.92)
        q["atoms"][3].update(x=1.82,y=.13,z=-.04)
        self.assertFalse(eligible(q))  # water donating, split-valence basis

    @unittest.skipUnless(qualified,"qualified UHF path")
    def test_donor_spectra(self):
        def modes(w):
            return np.array([s["frequencies"] for s in [w,*w["massSeries"]["variants"]]])

        q = request()
        with lib.with_omp_threads(1), patch.dict(os.environ,env):
            fast = run(copy.deepcopy(q),verbose=0)
            with patch.dict(os.environ,AETHER_OH_DONOR="off"):
                base = run(copy.deepcopy(q),verbose=0)
        e = fast["execution"]
        a, b = e["optimization"], e["uhfBranch"]
        self.assertFalse(b["waterDonor"])
        self.assertEqual(a["coordinates"],"oh-water")
        self.assertLess(e["scfCalls"],base["execution"]["scfCalls"])
        self.assertEqual(b["checked"],a["accepted"]+1)
        self.assertEqual(e["internalUHF"]["checked"],a["evaluations"])
        self.assertGreater(e["internalUHF"]["minCurvature"],1.e-5)
        self.assertTrue(b["spectrumStationary"])
        self.assertLessEqual(b["spectrumResidual"],1.e-9)
        self.assertGreaterEqual(b["minOccupiedOverlap"],.92)
        self.assertLess(abs(fast["spinSquare"]-.75),.01)
        self.assertLessEqual(fast["maxGradientHaBohr"],q["pyscf"]["optGradientTol"])
        self.assertLess(abs(fast["energy"]-base["energy"]),1.e-9)
        self.assertEqual(modes(fast).shape,(3,9))
        self.assertTrue(np.all(modes(fast)>0))
        np.testing.assert_allclose(modes(fast),modes(base),atol=.02,rtol=0.)


if __name__ == "__main__":
    unittest.main()
