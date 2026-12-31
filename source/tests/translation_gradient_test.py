"""Vacuum RHF/UHF force sum rule and full-derivative fallbacks."""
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
supported = pyscf.__version__ == "2.15.1" and hasattr(_vhf.libcvhf, "CVHFnr_direct_ex_drv")


def reference(atom, spin=0, basis="sto-3g", **options):
    mol = gto.M(atom=atom, basis=basis, spin=spin, verbose=0, **options)
    mf = scf.UHF(mol) if spin else scf.RHF(mol)
    mf.chkfile = None
    mf.conv_tol = 1e-12
    mf.kernel()
    if not mf.converged:
        raise AssertionError("Reference failed to converge")
    return mf


class TranslationGradient(unittest.TestCase):
    def test_full_rows_and_no_driver_changes(self):
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_HF_GRADIENT="auto"):
            for atom, spin, anchor in [
                    ("H .91 .11 -.03; O .01 -.03 0; H -.21 .95 .03", 0, 1),
                    ("H .95 .11 -.03; H -.21 .95 .03; N .01 -.03 0", 1, 2),
                    ("C 0 0 0; H .94 -.02 .01; H -.61 .99 .08", 2, 0),
                    ("N 0 0 0; N 1.18 .04 .07", 0, 0)]:
                with self.subTest(atom=atom):
                    mf = reference(atom, spin, basis="6-31g")
                    driver = mf.nuc_grad_method()
                    ab = {}
                    fast = gradient(driver, ab)
                    self.assertIsNone(driver.atmlst)
                    self.assertNotIn("get_jk", vars(driver))
                    np.testing.assert_array_equal(driver.de, fast)
                    np.testing.assert_allclose(fast, driver.kernel(), rtol=0, atol=2e-11)
                    self.assertEqual(ab, dict(translationGradient=dict(anchor=anchor, calls=1))
                                     if supported else {})

    def test_full_gradient_fallbacks(self):
        with lib.with_omp_threads(1):
            mf = reference("H 0 0 0; F 0 .1 .92")
            full = mf.nuc_grad_method().kernel()
            with patch.dict(os.environ, AETHER_HF_GRADIENT="full"):
                ab = {}
                np.testing.assert_allclose(gradient(mf.nuc_grad_method(), ab), full, atol=1e-13)
                self.assertEqual(ab, {})
            g = mf.nuc_grad_method()
            g.atmlst = [1]
            np.testing.assert_allclose(gradient(g, ab), full[[1]], atol=1e-13)
            with patch.object(mf, "get_hcore", mf.get_hcore):
                np.testing.assert_allclose(gradient(mf.nuc_grad_method(), ab), full, atol=1e-13)
            self.assertEqual(ab, {})

    def test_reconstructed_row_against_total_energy(self):
        # The middle oxygen carries the most AOs. Move only that atom.
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_HF_GRADIENT="auto"):
            atom = [("H", [.9, .08, .04]), ("O", [0., 0., 0.]), ("H", [-.25, .92, .01])]
            row = gradient(reference(atom).nuc_grad_method(), {})[1]
            step = 1.e-4
            def energy(x):
                displaced = [atom[0], ("O", [x*lib.param.BOHR, 0., 0.]), atom[2]]
                return reference(displaced).e_tot
            central = (energy(step)-energy(-step))/(2*step)
            self.assertAlmostEqual(central, row[0], delta=1.e-7)


if __name__ == "__main__":
    unittest.main()
