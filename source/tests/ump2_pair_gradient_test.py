"""Unrestricted MP2 gradient and small hydride optimization regressions."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, lib, mp, scf

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1] / "bridge/jobs.py"))


@unittest.skipUnless(sys.platform == "win32" and __version__ == "2.15.1", "guarded UMP2 kernel")
class UnrestrictedPairs(unittest.TestCase):
    def setUp(self):
        self.enterContext(lib.with_omp_threads(1))
        self.enterContext(patch.dict(os.environ, AETHER_MP2_GRADIENT="auto", AETHER_MP2_CHART="auto",
                                    AETHER_OPT_METRIC="auto", AETHER_INTERNAL_OPT="auto"))

    def test_ump2_frozen_anchor_and_occupations(self):
        mol = gto.M(atom="H .97 -.01 0; N 0 0 0; H -.315 .915 .09", basis="6-31g",
                    spin=1, verbose=0, max_memory=768)
        mf = scf.UHF(mol)
        mf.chkfile = None
        mf.conv_tol = 1.e-12
        mf.kernel()
        self.assertTrue(mf.converged)
        post = mp.MP2(mf, frozen=1).run()
        driver = post.nuc_grad_method()
        audit = {}
        got = jobs["_checked_gradient"](driver, audit)
        with patch.dict(os.environ, AETHER_MP2_GRADIENT="full"):
            ref = jobs["_checked_gradient"](post.nuc_grad_method(), {})
        self.assertEqual(audit["mp2IntegralReuse"], dict(calls=1, slabs=3, anchor=1))
        self.assertLess(audit["mp2Response"]["maxResidual"], 1.e-9)
        np.testing.assert_allclose(got, ref, rtol=0, atol=1.e-10)
        self.assertNotIn("intor", vars(mol))
        for broken in (mf.mo_occ[::-1], mf.mo_occ * .5, tuple(mf.mo_occ)):
            with patch.object(mf, "mo_occ", broken):
                self.assertIsNone(jobs["_mp2_pair_gradient"](driver, None))

    def test_doublet_and_triplet(self):
        for multiplicity, atoms, key, expected in (
            (2, [("N",0,0,0),("H",.97,-.01,0),("H",-.315,.915,.09)], "metric", "bond"),
            (3, [("N",.1,.02,0),("H",.04,-.13,1.127)], "coordinates", "inverse-distance")):
            with self.subTest(spin=multiplicity-1):
                q = dict(method="mp2", task="opt", basis="6-31g", multiplicity=multiplicity,
                         charge=0, cores=1, memoryMB=768,
                         atoms=[dict(el=a,x=x,y=y,z=z) for a,x,y,z in atoms],
                         pyscf=dict(optSteps=70, maxCycle=100, convTol=1.e-11, optGradientTol=1.e-5))
                result = jobs["run"](q, verbose=0)
                with patch.dict(os.environ, AETHER_MP2_CHART="off", AETHER_MP2_GRADIENT="full"):
                    ref = jobs["run"](q, verbose=0)
                audit = result["execution"]
                opt = audit["optimization"]
                self.assertEqual(opt[key], expected)
                self.assertEqual(opt["evaluations"], audit["mp2IntegralReuse"]["calls"])
                self.assertEqual(opt["evaluations"], audit["denseUHFCalls"])
                self.assertLess(opt["evaluations"], ref["execution"]["optimization"]["evaluations"])
                self.assertLessEqual(result["maxGradientHaBohr"], q["pyscf"]["optGradientTol"])
                self.assertLess(abs(result["energy"]-ref["energy"]), 1.e-9)
