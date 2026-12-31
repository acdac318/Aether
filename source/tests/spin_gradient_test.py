"""Single-pass UHF Coulomb derivative for a pair of spin densities."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import ao2mo, gto, lib, scf
from pyscf.scf import _vhf

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1] / "bridge/jobs.py"))
gradient = jobs["_checked_gradient"]


@unittest.skipUnless(pyscf.__version__ == "2.15.1" and hasattr(_vhf, "direct_bindm")
                     and hasattr(_vhf.libcvhf, "CVHFnr_direct_ex_drv"), "versioned small HF path")
class SpinGradient(unittest.TestCase):
    def reference(self, atoms, spin, basis):
        m = gto.M(atom=atoms, basis=basis, spin=spin, verbose=0)
        mf = scf.UHF(m)
        mf.chkfile = None
        mf._eri = ao2mo.restore(1, m.intor("int2e", aosym="s8"), m.nao)
        mf.conv_tol = 1e-12
        mf.kernel()
        self.assertTrue(mf.converged)
        return mf

    def test_combined_coulomb_derivative(self):
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_HF_GRADIENT="auto",
                                                AETHER_SMALL_IP="off"):
            for atoms, spin, basis in [
                    ("H .95 .11 -.03; N .01 -.03 0; H -.21 .95 .03", 1, "6-31g"),
                    ("C 0 0 0; H .94 -.02 .01; H -.61 .99 .08", 2, "6-31g"),
                    ("H 1.14 .89 .1; O -.65 0 0; O .68 .05 .04", 1, "sto-3g")]:
                with self.subTest(atoms=atoms):
                    mf = self.reference(atoms, spin, basis)
                    g = mf.nuc_grad_method()
                    audit = dict(denseUHFCalls=1)
                    with patch.object(_vhf, "direct_bindm", wraps=_vhf.direct_bindm) as call:
                        fast = gradient(g, audit)
                    self.assertEqual(call.call_count, 1)
                    args = call.call_args.args
                    self.assertEqual(args[2], ("lk->s1ij", "jk->s1il", "jk->s1il"))
                    total, alpha, beta = args[3]
                    np.testing.assert_array_equal(total, alpha+beta)
                    self.assertNotIn("get_veff", vars(g))
                    self.assertIsNone(g.atmlst)
                    np.testing.assert_array_equal(g.de, fast)
                    np.testing.assert_allclose(fast, g.kernel(), atol=2.e-11, rtol=0)
                    np.testing.assert_allclose(fast.sum(axis=0), 0., atol=1.e-14, rtol=0)

    def test_preconditions(self):
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_HF_GRADIENT="auto"):
            mf = self.reference("N 0 0 0; H .91 .04 0; H -.25 .9 .02", 1, "6-31g")
            ref = mf.nuc_grad_method().kernel()
            def check(g, audit):
                with patch.object(_vhf, "direct_bindm", wraps=_vhf.direct_bindm) as spy:
                    np.testing.assert_allclose(gradient(g, audit), ref, atol=2.e-11, rtol=0)
                    spy.assert_not_called()
            check(mf.nuc_grad_method(), {})
            check(mf.nuc_grad_method(), dict(denseRHFCalls=1))
            g = mf.nuc_grad_method()
            with patch.object(g, "get_veff", wraps=g.get_veff) as override:
                check(g, dict(denseUHFCalls=1))
                override.assert_called_once()
            with patch.object(mf, "_eri", None):
                check(mf.nuc_grad_method(), dict(denseUHFCalls=1))
            with patch.dict(os.environ, AETHER_HF_GRADIENT="full"):
                check(mf.nuc_grad_method(), dict(denseUHFCalls=1))
