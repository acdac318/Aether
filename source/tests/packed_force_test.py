"""Small HF geometry derivatives, including nonsymmetric exchange contractions."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import gto, lib, scf
from pyscf.scf import _vhf

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1] / "bridge/jobs.py"))
gradient = jobs["_checked_gradient"]


class PackedForce(unittest.TestCase):
    def test_spin_blocks(self):
        with lib.with_omp_threads(1):
            m = gto.M(atom="H .91 .11 -.03; N .01 -.03 0; H -.21 .95 .03",
                      basis="6-31g**", spin=1, verbose=0)
            dm = np.random.default_rng(61).normal(size=(2, m.nao, m.nao))
            full = m.intor("int2e_ip1_sph", comp=3, aosym="s1")
            lo, hi, first, last = m.aoslice_by_atom()[1]
            for omit in (None, (lo, hi)):
                if omit:
                    full[:, first:last] = 0.
                j, k = jobs["_small_ip_jk"](m, dm, omit)
                refj = -np.einsum("xijkl,lk->xij", full, dm.sum(axis=0))
                refk = -np.einsum("xijkl,sjk->sxil", full, dm)
                np.testing.assert_allclose(j, refj, atol=2e-12, rtol=0)
                np.testing.assert_allclose(k, refk, atol=2e-12, rtol=0)

    @unittest.skipUnless(pyscf.__version__ == "2.15.1" and
                         hasattr(_vhf.libcvhf, "CVHFnr_direct_ex_drv"), "versioned force path")
    def test_no_direct_driver_and_no_mutation(self):
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_HF_GRADIENT="auto"):
            for el, spin in (("O", 0), ("N", 1)):
                m = gto.M(atom=f"H .95 .11 -.03; {el} .01 -.03 0; H -.21 .95 .03",
                          basis="6-31g", spin=spin, verbose=0)
                mf = scf.UHF(m) if spin else scf.RHF(m)
                mf.chkfile = None
                mf.conv_tol = 1e-12
                mf.kernel()
                self.assertTrue(mf.converged)
                driver = mf.nuc_grad_method()
                with patch.dict(gradient.__globals__, _small_ip_enabled=lambda m: True), \
                     patch.object(_vhf, "nr_direct_drv", side_effect=AssertionError("direct")):
                    fast = gradient(driver, {})
                self.assertNotIn("get_veff", vars(driver))
                self.assertIsNone(driver.atmlst)
                np.testing.assert_array_equal(fast, driver.de)
                np.testing.assert_allclose(fast, driver.kernel(), atol=2e-11, rtol=0)
