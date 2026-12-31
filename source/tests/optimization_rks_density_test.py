"""The gradient must use the same converged density as the SCF energy."""
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch
import numpy as np
import pyscf
from pyscf import gto, dft, lib

root = Path(__file__).resolve().parents[1]
solve = runpy.run_path(str(root/'bridge/jobs.py'))['_stationary_rks']


@unittest.skipUnless(pyscf.__version__ == '2.15.1', 'qualified RKS backend')
class ForceDensity(unittest.TestCase):
    def setUp(self):
        ctx = lib.with_omp_threads(1)
        ctx.__enter__()
        self.addCleanup(ctx.__exit__, None, None, None)
        mol = gto.M(atom='O 0 0 0;H 0 .81 .61;H 0 -.78 .67', basis='6-31g', verbose=0)
        f = self.f = dft.RKS(mol)
        f.xc = 'PBE'
        f.grids.level = 0
        f.conv_tol = 1.e-11
        f.conv_tol_grad = 1.e-7
        f.chkfile = None
        self.rows = []
        f.callback = lambda env:self.rows.append((env['e_tot'],env['dm'].copy(),env['fock'].copy()))

    @staticmethod
    def run_grid(f, dm0, cache_stats):
        return f.kernel(dm0=dm0)

    def test_energy_density_and_residual(self):
        f, stats = self.f, {}
        cb = f.callback
        result = solve(f, None, self.run_grid, stats)
        self.assertTrue(f.converged)
        self.assertIs(f.callback, cb)
        self.assertTrue(f.conv_check)
        self.assertEqual(f.conv_tol_grad, 1.e-7)
        self.assertEqual(f.cycles, len(self.rows))
        energy, density, F = self.rows[-1]
        self.assertEqual(energy, result)
        self.assertLess(abs(energy-self.rows[-2][0]), f.conv_tol)
        self.assertLess(np.linalg.norm(f.make_rdm1()-density), 1.e-10)
        self.assertLess(np.linalg.norm(f.get_grad(f.mo_coeff, f.mo_occ, F)), 1.e-7)
        self.assertEqual(stats['stationaryRKS']['gradientTolerance'], 1.e-7)
        for occupied in (True, False):
            sel = (f.mo_occ > 0) == occupied
            c = f.mo_coeff[:,sel]
            np.testing.assert_allclose(c.T@F@c, np.diag(f.mo_energy[sel]), rtol=0, atol=1.e-10)

    def test_no_trust_in_missing_callback_or_damaged_orbitals(self):
        def missing(f, dm0, cache_stats):
            f.converged = True
            return -1.
        with self.assertRaisesRegex(ValueError, 'Unverified'):
            solve(self.f, None, missing, {})
        self.f.converged = False
        orig = self.f.canonicalize
        def damaged(*args, **kw):
            e, c = orig(*args, **kw)
            return e, c*2
        with patch.object(self.f, 'canonicalize', damaged), self.assertRaisesRegex(ValueError, 'stationarity'):
            solve(self.f, None, self.run_grid, {})

    def test_cancel_and_shifted_path(self):
        f = self.f
        cb = f.callback
        del f.conv_tol_grad
        def cancel(f, dm0, cache_stats):
            self.assertFalse(f.conv_check)
            self.assertEqual(f.conv_tol_grad, 5.e-7)
            raise TimeoutError
        with self.assertRaises(TimeoutError):
            solve(f, None, cancel, {})
        self.assertTrue(f.conv_check)
        self.assertNotIn('conv_tol_grad', vars(f))
        self.assertIs(f.callback, cb)
        f.level_shift = .2
        def ordinary(f, dm0, cache_stats):
            self.assertTrue(f.conv_check)
            self.assertIs(f.callback, cb)
            return -3.
        self.assertEqual(solve(f, None, ordinary, {}), -3.)
