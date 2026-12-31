"""Full UHF optimization, dense AO reuse and explicit-start exclusions."""
from pathlib import Path
import os
import runpy
import sys
import unittest
from unittest.mock import patch
import numpy as np
import pyscf
import scipy

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root / "bridge/jobs.py"))


@unittest.skipUnless(sys.platform == "win32" and pyscf.__version__ == "2.15.1"
                     and np.lib.NumpyVersion(scipy.__version__) >= "1.12.0",
                     "Windows tiny UHF path")
class OptimizationReuse(unittest.TestCase):
    def test_radical_and_explicit_guess(self):
        q = dict(method="uhf", basis="sto-3g", charge=0, multiplicity=2, cores=1,
                 memoryMB=768, task="opt", atoms=[dict(el=s, x=x, y=y, z=z)
                 for s,x,y,z in [("C",0,0,0), ("O",1.38,.08,.02), ("H",1.68,.99,.05),
                                 ("H",-.54,.92,.06), ("H",-.52,-.95,-.02)]],
                 pyscf=dict(maxCycle=100, optSteps=70, convTol=1e-11, optGradientTol=1e-5))
        with patch.dict(os.environ, AETHER_UHF_OPT="auto", AETHER_OPT_METRIC="auto",
                        AETHER_INTERNAL_OPT="auto"):
            result = jobs["run"](q, verbose=0)
            control = jobs["run"](dict(q, pyscf=dict(q["pyscf"], guess="minao")), verbose=0)
        ex = result["execution"]
        info = ex["optimization"]
        self.assertEqual(info["coordinates"], "redundant-internal")
        self.assertEqual(ex["denseUHFCalls"], ex["scfCalls"])
        self.assertEqual(ex["internalUHF"]["checked"], info["evaluations"])
        self.assertEqual(info["evaluations"], len(result["trajectory"])+info["rejected"])
        self.assertNotIn("denseUHFCalls", control["execution"])
        self.assertLess(info["evaluations"], control["execution"]["optimization"]["evaluations"])
        self.assertLessEqual(result["maxGradientHaBohr"], 1.e-5)
        self.assertLess(abs(result["energy"]-control["energy"]), 1.e-8)
        self.assertLess(abs(result["spinSquare"]-control["spinSquare"]), 1.e-5)

    def test_triplet_chart_and_explicit_start(self):
        q = dict(task="opt", method="uhf", basis="6-31g", charge=0, multiplicity=3,
                 cores=1, memoryMB=768, atoms=[dict(el=s, x=x, y=y, z=z) for s,x,y,z in
                 [("O",.03,.04,1.25), ("C",0.,0.,0.), ("H",.89,.03,-.58), ("H",-.92,-.01,-.52)]],
                 pyscf=dict(maxCycle=100, optSteps=70, convTol=1e-11, optGradientTol=1e-5))
        with patch.dict(os.environ, AETHER_UHF_OPT="auto", AETHER_OPT_METRIC="auto",
                        AETHER_INTERNAL_OPT="auto"):
            result = jobs["run"](q, verbose=0)
            control = jobs["run"](dict(q, pyscf=dict(q["pyscf"], guess="minao")), verbose=0)
        ex = result["execution"]
        self.assertEqual(ex["nao"], 22)
        self.assertEqual(ex["positiveUHFTrials"], ex["optimization"]["evaluations"])
        self.assertEqual(ex["denseUHFCalls"], ex["scfCalls"])
        self.assertEqual(ex["optimization"]["coordinates"], "redundant-internal")
        self.assertNotIn("denseUHFCalls", control["execution"])
        self.assertNotIn("positiveUHFTrials", control["execution"])
        self.assertLess(ex["scfCalls"], control["execution"]["scfCalls"])
        self.assertLessEqual(result["maxGradientHaBohr"], 1e-5)
        self.assertLess(abs(result["energy"]-control["energy"]), 1e-8)
        self.assertLess(abs(result["spinSquare"]-control["spinSquare"]), 1e-5)

    def test_curvature_rejects_weak_or_invalid_trial(self):
        from types import SimpleNamespace
        helper = jobs["_positive_uhf_trial"]
        mf = SimpleNamespace(_eri=np.empty((1,)*4))
        audit = {}
        for curvature, expected in ((-.1,False), (0.,False), (1e-6,False),
                                    (float("nan"),False), (.01,True)):
            with patch.dict(helper.__globals__,
                            _hessian_branch=lambda ref, triplet: triplet,
                            _uhf_curvature=lambda ref: (np.diag([.1, curvature]), 1)):
                self.assertEqual(helper(mf, audit), expected)
        self.assertEqual(audit, {"positiveUHFTrials": 1})
