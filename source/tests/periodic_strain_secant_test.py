"""Check residual transport and keep stress histories out of geometry steps."""
import copy
import json
from pathlib import Path
import runpy
import unittest

import numpy as np
from pyscf import lib

root = Path(__file__).resolve().parents[1]
neo = runpy.run_path(str(root / 'bridge/periodic_neo.py'))


class StrainSecants(unittest.TestCase):
    def test_residual_in_new_frame(self):
        step = neo['_strain_step']
        x = np.diag([2., 1., .5])
        y = np.diag([1., 0., 0.])
        z = np.diag([0., 0., 1.])
        f = np.eye(3)[None]
        r = (2*y)[None]
        original = f.copy()
        # In the new frame the residual column is 4*y and the output
        # change is .25*z. The least-squares coefficient should be .5.
        np.testing.assert_allclose(step(f, r, [(y, z)], x), f - .125*z)
        np.testing.assert_array_equal(f, original)
        for pairs in ([], [(0*y, y)], [(z, z)], [(y, 40*z)], [(y, y*np.nan)]):
            self.assertIsNone(step(f, r, pairs, x))
        self.assertIsNone(step(f, 0*r, [(y, z)], x))
        self.assertIsNone(step(f.astype(complex), r, [(y, z)], x))

    def test_stress_pair(self):
        job = json.loads((root / 'examples/periodic-neo.json').read_text())
        job.update(gradient=False, cores=1, aoMode='reciprocal', toleranceHa=1.e-9,
                   fftMesh=[55]*3, maxCycles=80, memoryMB=1536,
                   exponents=[2, 4, 8, 16, 32, 64, 128])
        job['bands'].update(mesh=[1]*3, precision=1.e-5)

        def solve(strain, cache):
            q = copy.deepcopy(job)
            b = q['bands']
            b['cell'] = (np.array(b['cell']) @ np.diag([1+strain, 1, 1])).tolist()
            for atom in b['atoms']:
                atom['x'] *= 1+strain
            return neo['_solve'](*neo['validate'](q), strain_seed=cache)

        seed = dict(starts=0, retries=0, extraCycles=0, stencil=[], secants={})
        with lib.with_omp_threads(1):
            solve(-.001, seed)
            self.assertEqual(set(seed['secants']), {None, 'H', 'D'})
            self.assertNotIn('predictions', seed)
            plain = copy.deepcopy(seed)
            del plain['secants']
            ref = solve(.001, plain)
            out = solve(.001, seed)
        self.assertNotIn('predictions', plain)
        self.assertGreater(seed['predictions'], 0)
        self.assertTrue(all(len(hist) <= 12 for hist in seed['secants'].values()))
        self.assertEqual(seed['retries'], 0)
        for key in ('clamped', 'H', 'D'):
            self.assertLess(abs(out[key]['energyHa']-ref[key]['energyHa']), 1.e-10)
            self.assertLess(abs(out[key]['electrons']-ref[key]['electrons']), 1.e-9)
            self.assertLess(out[key]['trace'][-1]['residualHa'], 1.e-8)
            self.assertFalse(out[key]['metallic'])


if __name__ == '__main__':
    unittest.main()
