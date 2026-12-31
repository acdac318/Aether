"""Exact packed MP2 gradient and correlated bond relaxation regressions."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, lib, mp, scf

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1] / "bridge/jobs.py"))


@unittest.skipUnless(sys.platform == "win32" and __version__ == "2.15.1", "guarded MP2 kernel")
class PairGradient(unittest.TestCase):
    def setUp(self):
        self.enterContext(lib.with_omp_threads(1))
        self.enterContext(patch.dict(os.environ, AETHER_MP2_GRADIENT="auto", AETHER_MP2_CHART="auto"))

    def water(self):
        mol = gto.M(atom="H .03 .81 .63; O 0 0 0; H -.04 -.76 .65",
                    basis="6-31g", verbose=0, max_memory=768)
        mf = scf.RHF(mol)
        mf.chkfile = None
        mf.conv_tol = 1e-12
        mf.kernel()
        return mp.MP2(mf, frozen=1).run()

    def test_all_rows_and_response(self):
        post = self.water()
        with patch.dict(os.environ, AETHER_MP2_GRADIENT="full"):
            ref = jobs["_checked_gradient"](post.nuc_grad_method(), {})
        audit = {}
        driver = post.nuc_grad_method()
        got = jobs["_checked_gradient"](driver, audit)
        self.assertEqual(audit["mp2IntegralReuse"], dict(calls=1, slabs=3, anchor=1))
        self.assertLess(audit["mp2Response"]["maxResidual"], 1e-9)
        np.testing.assert_allclose(ref, got, atol=1e-10, rtol=0)
        np.testing.assert_array_equal(driver.de, got)
        self.assertNotIn("intor", vars(post.mol))

    def test_fallback_and_isolation(self):
        post = self.water()
        driver = post.nuc_grad_method()
        pair = jobs["_mp2_pair_gradient"]
        for obj, key, value in [(post, "max_memory", 0), (driver, "atmlst", [0]),
                                (post.mol, "intor", post.mol.intor)]:
            with patch.object(obj, key, value):
                self.assertIsNone(pair(driver, None))
        def fail(local, response):
            self.assertIsNot(local.mol, post.mol)
            raise RuntimeError("trial failure")
        with patch.dict(pair.__globals__, _run_gradient=fail):
            with self.assertRaisesRegex(RuntimeError, "trial failure"):
                pair(driver, None)
        self.assertIs(driver.mol, post.mol)
        self.assertNotIn("intor", vars(post.mol))
        self.assertIsNone(driver.de)

    def test_correlated_chart(self):
        q = dict(method="mp2", task="opt", basis="6-31g", multiplicity=1, charge=0,
                 cores=1, memoryMB=768, atoms=[dict(el="F", x=.09, y=-.02, z=0),
                                                dict(el="H", x=.05, y=.016, z=1.06)],
                 pyscf=dict(optSteps=70, maxCycle=100, convTol=1e-11, optGradientTol=1e-5))
        got = jobs["run"](q, verbose=0)
        with patch.dict(os.environ, AETHER_MP2_CHART="off", AETHER_MP2_GRADIENT="full"):
            ref = jobs["run"](q, verbose=0)
        stats = got["execution"]
        self.assertEqual(stats["optimization"]["coordinates"], "inverse-distance")
        self.assertEqual(stats["optimization"]["evaluations"], stats["mp2Response"]["calls"])
        self.assertLess(abs(got["energy"]-ref["energy"]), 1e-9)
        self.assertLessEqual(got["maxGradientHaBohr"], 1e-5)
