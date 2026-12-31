"""Analytic and independent numerical checks for periodic Fermi filling."""
import math
from pathlib import Path
import runpy
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BRIDGE = ROOT / 'bridge/periodic_fermi.py'
from aether_research import periodic_fermi as installed
PACKAGE = Path(installed.__file__)
fermi = runpy.run_path(str(BRIDGE))['fermi_occupations']
LEVELS = np.array([[-.61, -.34, -.22, -.21, .02, .09, .21],
                   [-.71, -.37, -.31, -.15, .03, .15, .23],
                   [-.65, -.36, -.32, -.13, .11, .17, .32]])
WEIGHTS = np.array([.125, .625, .25])


def direct_reference(energies, target, width, weights):
    """Plain scalar bisection and binary entropy for moderate exponents only."""
    lo, hi = -3., 3.
    for _ in range(80):
        mid = (lo + hi) / 2
        p = [[1 / (1 + math.exp((e - mid) / width)) for e in row] for row in energies]
        count = math.fsum(2 * w * sum(row) for w, row in zip(weights, p))
        if count < target:
            lo = mid
        else:
            hi = mid
    entropy = -2 * math.fsum(w * (q * math.log(q) + (1-q) * math.log(1-q))
                             for row, w in zip(p, weights) for q in row)
    return 2 * np.array(p), mid, entropy


class PeriodicFermi(unittest.TestCase):
    def test_runtime_and_package_in_sync(self):
        self.assertEqual(BRIDGE.read_bytes(), PACKAGE.read_bytes())

    def test_nine_electrons_nonuniform_k_points(self):
        args = LEVELS, 9, .043, WEIGHTS
        occ, mu, entropy = fermi(*args)
        ref, ref_mu, ref_entropy = direct_reference(*args)
        self.assertEqual(occ.shape, LEVELS.shape)
        self.assertTrue(np.all((0 <= occ) & (occ <= 2)))
        self.assertAlmostEqual(WEIGHTS @ occ.sum(axis=1), 9, places=13)
        np.testing.assert_allclose(occ, ref, atol=1e-14, rtol=1e-13)
        self.assertAlmostEqual(mu, ref_mu, places=14)
        self.assertAlmostEqual(entropy, ref_entropy, places=13)
        self.assertGreater(np.ptp(occ.sum(axis=1)), .1)

    def test_uniform_mesh_repetition_and_zero_weight(self):
        occ, mu, entropy = fermi(LEVELS, 9, .043, WEIGHTS)
        ids = [0, 1, 1, 1, 1, 1, 2, 2]
        expanded, m, s = fermi(LEVELS[ids], 9, .043)
        np.testing.assert_allclose(expanded, occ[ids], atol=1e-14)
        self.assertAlmostEqual(m, mu, places=14)
        self.assertAlmostEqual(s, entropy, places=13)
        probe = np.vstack([LEVELS, np.full(7, mu)])
        sampled, m, s = fermi(probe, 9, .043, [*WEIGHTS, 0])
        np.testing.assert_allclose(sampled[-1], 1., atol=1e-14)
        self.assertAlmostEqual(m, mu, places=14)
        self.assertAlmostEqual(s, entropy, places=13)

    def test_degenerate_and_shifted_spectrum(self):
        for offset in (0., 2**18):
            with self.subTest(offset=offset):
                occ, mu, s = fermi(np.full((3, 6), offset), 9, 2e-10, WEIGHTS)
                np.testing.assert_allclose(occ, 1.5, atol=2e-14, rtol=0)
                self.assertAlmostEqual(mu, offset + 2e-10 * math.log(3), places=14)
                self.assertAlmostEqual(s, -9 * math.log(.75) - 3 * math.log(.25), places=13)

    def test_cold_asymmetric_gap(self):
        # Three conduction levels vs one valence level. The exponentially
        # small corrections to the Boltzmann limit are below FP64 resolution.
        with np.errstate(all='raise'):
            occ, mu, s = fermi([[-1., 1., 1., 1.]], 2, .001)
        np.testing.assert_array_equal(occ, [[2., 0., 0., 0.]])
        self.assertAlmostEqual(mu, -.0005 * math.log(3), places=14)
        self.assertEqual(s, 0.)
        _, m, s = fermi([[-45., 45.]], 2, 1.)
        self.assertAlmostEqual(m, 0., places=14)
        self.assertAlmostEqual(s / math.exp(-45.), 4 * 46, places=10)

    def test_free_energy_derivatives(self):
        def free_energy(n, width):
            occ, _, s = fermi(LEVELS, n, width, WEIGHTS)
            return WEIGHTS @ (occ * LEVELS).sum(axis=1) - width * s

        _, mu, entropy = fermi(LEVELS, 9, .043, WEIGHTS)
        h = 1e-6
        dn = (free_energy(9+h, .043) - free_energy(9-h, .043)) / (2*h)
        dt = (free_energy(9, .043+h) - free_energy(9, .043-h)) / (2*h)
        self.assertAlmostEqual(dn, mu, delta=2e-9)
        self.assertAlmostEqual(dt, -entropy, delta=2e-9)

    def test_input_domain(self):
        good = [[0., 1.], [2., 3.]]
        for bad in ([], [[]], [1., 2.], [[1], [2, 3]], [[1j]], [[np.inf]], [[np.nan]]):
            with self.subTest(energies=bad), self.assertRaises(ValueError):
                fermi(bad, 1, .1)
        for bad in (0, -1, np.inf, np.nan, 1j, [1], True, '1', None):
            with self.subTest(width=bad), self.assertRaises(ValueError):
                fermi(good, 1, bad)
        for bad in (0, -1, 4, 5, np.inf, np.nan, 1j, [1], True, '1', None):
            with self.subTest(electrons=bad), self.assertRaises(ValueError):
                fermi(good, bad, .1)
        for bad in ([1.], [0, 0], [1, 1], [-.1, 1.1], [.5, np.nan], [np.inf, 0], [[.5, .5]]):
            with self.subTest(weights=bad), self.assertRaises(ValueError):
                fermi(good, 1, .1, bad)


if __name__ == '__main__':
    unittest.main()
