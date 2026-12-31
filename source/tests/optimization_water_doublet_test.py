"""Water donating a hydrogen bond to OH. Check the unrestricted reference."""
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
jobs = runpy.run_path(str(root/"bridge/jobs.py"))
run = jobs["run"]
validate = runpy.run_path(str(root/"bridge/study_checks.py"))["_molecular_result"]


def request():
    atoms = [("O",0.,0.,0.), ("H",-.31,.97,0.), ("O",2.92,.04,0.),
             ("H",1.93,0.,0.), ("H",3.19,-.9,0.)]
    h, d = 1.007825032, 2.014101778
    return dict(method="uhf",task="optfreq",basis="sto-3g",cores=1,memoryMB=768,
                charge=0,multiplicity=2,atoms=[dict(el=e,x=x,y=y,z=z) for e,x,y,z in atoms],
                pyscf=dict(convTol=1.e-11,maxCycle=100,optSteps=90,optGradientTol=1.e-7,
                           numericalHessian=False,masses=[0,h,0,h,h],massSets=[[0,d,0,d,d],[0,d,0,h,h]]))


def spectra(result):
    return np.array([item["frequencies"] for item in [result,*result["massSeries"]["variants"]]])


env = dict(AETHER_OH_WATER_OPT="auto", AETHER_UHF_OPT="auto", AETHER_OPT_METRIC="auto",
           AETHER_UHF_ENDPOINT="auto", AETHER_OPT_SPECTRUM="auto", AETHER_FRAGMENT_RADIUS="auto")


class Doublet(unittest.TestCase):
    def test_guards(self):
        class Captured(Exception):
            pass
        def eligible(q, **changes):
            capture = Mock(side_effect=Captured)
            with patch.dict(os.environ,{**env,**changes}), patch.dict(run.__globals__,optimize=capture):
                with self.assertRaises(Captured):
                    run(q,verbose=0)
            return capture.call_args.kwargs["dimer_spectrum"]
        for change in (dict(numericalHessian=True),dict(guess="minao"),dict(convTol=1.e-8),
                       dict(stability="internal"),dict(diisSpace=5),dict(optGradientTol=1.e-5)):
            q = request()
            q["pyscf"].update(change)
            self.assertFalse(eligible(q))
        for flag in env:
            if flag != "AETHER_FRAGMENT_RADIUS":
                value = {"AETHER_OH_WATER_OPT":"cartesian", "AETHER_OPT_METRIC":"identity"}.get(flag,"off")
                self.assertFalse(eligible(request(), **{flag:value}))
        q = request()
        q["atoms"][1].update(x=.96,y=.01)
        q["atoms"][3].update(x=3.14,y=.97)
        self.assertFalse(eligible(q))  # OH is now the donor
        q = request()
        q["atoms"][3].update(x=1.51)
        self.assertFalse(eligible(q))  # shared hydrogen
        q = request()
        q["basis"] = "6-31g"
        self.assertFalse(eligible(q))

    @unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1"
                         and np.lib.NumpyVersion(scipy.__version__) >= "1.12.0", "qualified UHF path")
    def test_water_donor_modes(self):
        q = request()
        with lib.with_omp_threads(1), patch.dict(os.environ,env):
            fast = run(copy.deepcopy(q),verbose=0)
            with patch.dict(os.environ,AETHER_OPT_SPECTRUM="off"):
                base = run(copy.deepcopy(q),verbose=0)
            q["atoms"][0].update(x=.02,y=.01)
            q["atoms"][1].update(x=-.19,y=.92,z=.02)
            q["atoms"][2].update(x=2.76,y=.08,z=-.02)
            q["atoms"][3].update(x=1.8,y=.02,z=.04)
            q["atoms"][4].update(x=3.14,y=-.69,z=.6)
            rescued = run(copy.deepcopy(q),verbose=0)
        self.assertEqual(rescued["execution"]["internalUHF"]["restarts"],1)
        self.assertLess(rescued["execution"]["internalUHF"]["initialCurvature"],0.)
        self.assertLess(fast["execution"]["scfCalls"],base["execution"]["scfCalls"])
        self.assertLess(abs(fast["energy"]-base["energy"]),1.e-9)
        np.testing.assert_allclose(spectra(fast),spectra(base),atol=.02,rtol=0.)
        for r,source in ((fast,request()),(rescued,q)):
            self.assertFalse(validate(source,r))
            e = r["execution"]
            a = e["optimization"]
            b = e["uhfBranch"]
            self.assertEqual(a["coordinates"],"oh-water")
            self.assertEqual(b["checked"],a["accepted"]+1)
            self.assertEqual(e["internalUHF"]["checked"],a["evaluations"])
            self.assertGreater(e["internalUHF"]["minCurvature"],1.e-5)
            self.assertTrue(b["spectrumStationary"])
            self.assertLessEqual(b["spectrumResidual"],1.e-9)
            self.assertGreaterEqual(b["minOccupiedOverlap"],.92)
            self.assertLess(abs(r["spinSquare"]-.75),.01)
            self.assertLessEqual(r["maxGradientHaBohr"],1.e-7)
            self.assertEqual(spectra(r).shape,(3,9))
            self.assertTrue(np.all(spectra(r)>0))


if __name__ == "__main__":
    unittest.main()
