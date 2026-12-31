"""Check the complex strain response predictor independently of relaxation."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np

root = Path(__file__).resolve().parents[1]
neo = runpy.run_path(str(root / 'bridge/periodic_neo.py'))


class BlochSecant(unittest.TestCase):
    def test_common_real_coefficients_and_complex_frames(self):
        x = np.array([np.diag([.8, 1.2]), [[1, .25j], [.5j, 1]]])
        xd = x.conj().swapaxes(1, 2)
        dr = np.array([np.diag([.5, .25]), [[0, 1j], [-1j, 0]]])
        df = np.array([np.diag([.1, -.1]), [[0, .1+.2j], [.1-.2j, 0]]])
        out = np.array([np.eye(2), np.diag([1., 3.])], complex)
        old = out.copy()
        step = neo['_strain_step']
        err = .75 * (xd @ dr @ x)
        got = step(out, err, [(dr, df)], x)
        np.testing.assert_allclose(got, old - .75 * (xd @ df @ x), atol=2e-15, rtol=0)
        np.testing.assert_array_equal(got, got.conj().swapaxes(-1, -2))
        np.testing.assert_array_equal(out, old)
        self.assertIsNone(step(out, err, [(dr, 100*df)], x))
        self.assertIsNone(step(out, err, [(0*dr, df)], x))
        self.assertIsNone(step(out, err, [(dr, df)], x[0]))

    def test_real_weights_do_not_rotate_the_response(self):
        step = neo['_strain_step']
        eye = np.array([np.eye(2)]*2, complex)
        dr = eye.copy()
        dr[1] = [[0, 1j], [-1j, 0]]
        # A purely imaginary multiple must not be fit by a complex scalar.
        self.assertIsNone(step(eye, 1j*dr, [(dr, dr/2)], eye))
        # A contradictory second k point cannot be fit independently.
        self.assertIsNone(step(eye, dr*np.array([1,-1])[:, None, None], [(dr, dr/2)], eye))

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'), 'Periodic solver')
    def test_cold_reference_and_disabling(self):
        from pyscf import lib
        make_job = runpy.run_path(str(root/'tests/periodic_bloch_strain_test.py'))['job']
        p, b = neo['validate'](make_job())
        solve = neo['_solve']
        seed = dict(stencil=[], secants={}, bloch=[], starts=0, retries=0, extraCycles=0)
        states = ('clamped', 'H', 'D')

        def strain(s, cache, tight=False):
            c = copy.deepcopy(b)
            f = np.eye(3)
            f[0, 1] = f[1, 0] = s/2
            c['cell'] = (np.array(b['cell']) @ f).tolist()
            for atom in c['atoms']:
                atom.update(zip('xyz', (np.array([atom[k] for k in 'xyz']) @ f).tolist()))
            q = dict(p, gradient=False, optimization=None, aoMode='reciprocal', bands=c)
            if tight:
                q.update(toleranceHa=1.e-11, radialMode='dense')
            return solve(q, c, strain_seed=cache)

        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_BLOCH_SECANTS='auto',
                                               AETHER_STRAIN_HALF='auto'):
            solve(dict(p, optimization=None), b, strain_seed=seed)
            self.assertFalse(seed['secants'])
            strain(-.001, seed)
            self.assertEqual(set(seed['secants']), {None, 'H', 'D'})
            saved = copy.deepcopy(seed)
            warm = strain(.001, seed)
            self.assertGreater(seed.get('predictions', 0), 0)
            with patch.dict(os.environ, AETHER_BLOCH_SECANTS='off', AETHER_STRAIN_HALF='off'):
                plain = strain(.001, saved)
                self.assertFalse(saved.get('predictions', 0))
            reference = strain(.001, None, tight=True)
            for key in states:
                for r in (warm, plain):
                    self.assertFalse(r[key]['metallic'])
                    self.assertLessEqual(r[key]['trace'][-1]['residualHa'], 1.e-10)
                    self.assertLess(abs(r[key]['energyHa']-reference[key]['energyHa']), 1.e-10)
                    self.assertLess(abs(r[key]['gapEV']-reference[key]['gapEV']), 1.e-7)
