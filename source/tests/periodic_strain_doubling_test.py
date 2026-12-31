"""Exact doubling chains, independent direct evaluation and memory fallback."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np

neo = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/periodic_neo.py'))
build = neo['_strain_radial_table']
Field = neo['RadialField']


class StrainDoubling(unittest.TestCase):
    def setUp(self):
        self.widths = -.5 * neo['radial_basis']([2, 4, 8, 16, 32, 64, 128])[2]
        self.x = np.r_[0., np.geomspace(1e-20, 1e6, 16388)]
        for p in [patch.object(sys, 'platform', 'win32'),
                  patch.dict(os.environ, AETHER_STRAIN_DOUBLING='1')]:
            p.start()
            self.addCleanup(p.stop)

    def test_exact_chains(self):
        w = self.widths
        for v in (w, np.random.default_rng(1).permutation(w), np.r_[w, w[-1]]):
            x0, w0 = self.x.copy(), v.copy()
            got = build(self.x, v)
            self.assertTrue(got.flags.c_contiguous)
            self.assertEqual(got.dtype, np.float64)
            self.assertTrue(np.all((got >= -1) & (got <= 0)))
            np.testing.assert_allclose(got, np.expm1(self.x[:, None]*v), rtol=2.e-15, atol=0)
            np.testing.assert_array_equal(x0, self.x)
            np.testing.assert_array_equal(w0, v)
        w[0] = np.nextafter(w[0], 0.)
        np.testing.assert_array_equal(build(self.x, w)[:, 0], np.expm1(self.x*w[0]))

    def test_direct_guards(self):
        x, w = self.x, self.widths
        for a, b in [(x[:16383], w), (x, w[:14]), (x, np.resize(w, 37)),
                     (x, -np.linspace(1, 1.5, 24)), (x.astype('f'), w),
                     (x, w.astype('f')), (x, np.r_[w, np.nan]), (x, np.r_[w, 0.])]:
            self.assertIsNone(build(a, b))
        with patch.dict(os.environ, AETHER_STRAIN_DOUBLING='off'):
            self.assertIsNone(build(x, w))
        with patch.object(sys, 'platform', 'linux'):
            self.assertIsNone(build(x, w))

    def test_field_and_budget(self):
        grid = (35,)*3
        n = 35*35*18
        rng = np.random.default_rng(22)
        args = (grid, .5, [1], -2*self.widths, np.linspace(0., 850., 35**3),
                {1: np.ones(n, complex)}, {1: rng.normal(size=n)*.01}, lambda: None)
        direct = Field(*args, half=True)
        fast = Field(*args, half=True, strain_table=True)
        blocked = Field(*args, half=True, strain_table=True, table_budget=4096)
        self.assertIsNone(blocked.table)
        self.assertEqual(fast.table.shape, (n, len(self.widths)))
        np.testing.assert_allclose(fast.table, direct.table, rtol=2.e-15, atol=0)
        z = rng.normal(size=(1, len(self.widths)))
        rho = rng.normal(size=35**3)
        for field in (fast, blocked):
            np.testing.assert_allclose(field.project(rho), direct.project(rho), rtol=0, atol=2.e-15)
            np.testing.assert_allclose(field.potential(z), direct.potential(z), rtol=0, atol=2.e-15)


if __name__ == '__main__':
    unittest.main()
