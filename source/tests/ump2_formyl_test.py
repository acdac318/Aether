"""Spin-aware UMP2 optimization and checked two-channel response."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, lib, mp, scf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root / "bridge/jobs.py"))
checks = runpy.run_path(str(root / "bridge/study_checks.py"))


def request(**opts):
    return dict(method="mp2", task="opt", basis="6-31g", multiplicity=2, charge=0,
                cores=1, memoryMB=768,
                atoms=[dict(el=s,x=x,y=y,z=z) for s,x,y,z in (
                    ("O",.1,-.21,0.), ("C",1.24,.08,.01), ("H",1.78,.93,.01))],
                pyscf=dict(optSteps=70,maxCycle=100,convTol=1.e-11,optGradientTol=1.e-5,**opts))


@unittest.skipUnless(sys.platform == "win32" and __version__ == "2.15.1", "guarded UMP2 route")
class CorrelatedDoublet(unittest.TestCase):
    def setUp(self):
        self.enterContext(lib.with_omp_threads(1))
        self.enterContext(patch.dict(os.environ, AETHER_UHF_OPT="auto", AETHER_OPT_METRIC="auto",
            AETHER_MP2_CHART="auto", AETHER_BENT_UHF="auto", AETHER_INTERNAL_OPT="auto",
            AETHER_UMP2_RESPONSE="auto"))

    def test_automatic_state_and_correlated_forces(self):
        q = request()
        original = jobs["gradient_driver"]
        def driver(target):
            self.assertIs(type(target), mp.ump2.UMP2)
            return original(target)
        with patch.dict(jobs["optimize"].__globals__, gradient_driver=driver):
            result = jobs["run"](q, verbose=0)
        self.assertFalse(checks["observe"](dict(q,kind="pyscf"),result))
        audit = result["execution"]
        opt = audit["optimization"]
        state = audit["internalUHF"]
        self.assertEqual(opt["coordinates"], "two-bond-angle")
        self.assertEqual(opt["evaluations"], state["checked"])
        self.assertEqual(audit["mp2Response"]["direct"], state["checked"])
        self.assertGreater(state["minCurvature"],1.e-5)
        self.assertLessEqual(state["endpointResidual"],1.e-11)
        self.assertGreaterEqual(audit["formylBranch"]["minOccupiedOverlap"],.92)
        self.assertEqual(audit["spinPairs"]["normalOccupations"],[1,1])
        self.assertLessEqual(result["maxGradientHaBohr"],1.e-5)
        self.assertLess(abs(result["energy"]+113.3942632684),1.e-8)

    def test_explicit_guess_and_disabled_path(self):
        for q in (request(guess="minao"),request()):
            with self.subTest(options=q["pyscf"]):
                def stop(*args,**kwargs):
                    self.assertNotIn("formylBranch", args[5])
                    self.assertFalse(kwargs["try_bent"])
                    raise RuntimeError("guard inspected")
                env = {} if "guess" in q["pyscf"] else {"AETHER_MP2_CHART":"off"}
                with patch.dict(os.environ, env), patch.dict(jobs["run"].__globals__,optimize=stop):
                    with self.assertRaisesRegex(RuntimeError,"guard inspected"):
                        jobs["run"](q,verbose=0)

    def test_two_channel_frozen_core(self):
        mol = gto.M(atom="O -.65 0 0; O .68 .05 .04; H 1.14 .89 .1",
                    basis="6-31g", spin=1, max_memory=768, verbose=0)
        mf = scf.UHF(mol)
        mf.chkfile = None
        mf.max_cycle = 100
        mf.conv_tol = 1.e-11
        mf.kernel()
        self.assertTrue(mf.converged)
        post = mp.MP2(mf, frozen=2).run()
        direct, iterative = {}, {}
        g = jobs["_checked_gradient"](post.nuc_grad_method(),direct)
        with patch.dict(os.environ,AETHER_UMP2_RESPONSE="iterative",AETHER_MP2_GRADIENT="full"):
            ref = jobs["_checked_gradient"](post.nuc_grad_method(),iterative)
        self.assertEqual(direct["mp2Response"]["direct"],1)
        self.assertEqual(iterative["mp2Response"]["direct"],0)
        self.assertLessEqual(direct["mp2Response"]["maxResidual"],1.e-11)
        np.testing.assert_allclose(g,ref,rtol=0,atol=1.e-10)
