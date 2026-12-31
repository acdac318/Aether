"""Check bath contraction tails, momentum scaling, and shared electronic cuts."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bridge'))
import observation_esipt as es


class BathProjection(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((ROOT/'examples/hbq-transfer.json').read_text('utf8'))['model']

    def test_two_rhs_matches_separate_splines_on_nonuniform_grid(self):
        d = self.data
        x = np.asarray(d['xA'])
        z = np.linspace(x[0], x[-1], 67)[1:-1]
        v0, v1 = [np.asarray(d[field]) for field in ('groundEV', 'excitedEV')]
        ground = CubicSpline(x, v0-v0.min())(z)
        excited = CubicSpline(x, v1-v0.min())(z)
        for mass in es.MASS.values():
            m = es.prepare(d, mass, len(z))
            np.testing.assert_allclose(m['ground'], ground, atol=2e-14, rtol=0)
            np.testing.assert_allclose(m['v'], excited-excited.min(), atol=2e-14, rtol=0)

    def test_native_ragged_bath_and_kinetic_energy_vs_dense(self):
        if not hasattr(es._backend().library(), 'aether_esipt_v1'):
            self.skipTest('Native kernels unavailable')
        rng = np.random.default_rng(125)
        for grid, knots, modes in [(31,4,7), (63,5,6), (127,6,5), (255,7,8), (63,9,1024)]:
            with self.subTest(grid=grid, knots=knots, modes=modes):
                x = np.linspace(-.55,1.3,knots)
                bath = dict(xA=x, omegaPerFs=np.linspace(.04,.31,modes),
                            gradients=rng.normal(size=(knots, modes))*.01/np.sqrt(modes))
                d = dict(self.data, bath=bath)
                m = es.prepare(d, es.MASS['D'], grid)
                initial = es.sample(m['w'], 2, 298.15, 205)
                args = m, initial, .04, 24, 2
                expected, _, drift = es.evolve(*args, fuse=False)
                actual, norm, observed = es._native_evolve(*args, bath)
                np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-13)
                self.assertLess(norm, 2e-13)
                self.assertAlmostEqual(observed, drift, delta=4e-13)
