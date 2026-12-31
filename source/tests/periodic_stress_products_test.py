"""Finite strain starts and direct contraction controls for the paired Gamma path."""
import json
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np

root = Path(__file__).resolve().parents[1]
neo = runpy.run_path(str(root/'bridge/periodic_neo.py'))


class StressProducts(unittest.TestCase):
    def test_nonfinite_seed_is_rejected_before_eigensolve(self):
        h = np.diag([-1., .3, .6])[None]
        field = np.diag([.04, -.02, .02])[None]
        invalid = field.copy()
        invalid[0, 0, 0] = np.nan
        guess = neo['_strain_guess']
        for frame in (np.eye(3), np.eye(3, dtype=complex)[None]):
            with patch.object(np.linalg, 'eigvalsh', side_effect=AssertionError):
                self.assertIsNone(guess((invalid, field), frame, h, 1))
                self.assertIsNone(guess((h, invalid), frame, h, 1))
                self.assertIsNone(guess((h, field), frame, h, 1, base=invalid))

    @unittest.skipUnless(sys.platform == 'win32', 'private Windows strain kernel')
    def test_products_against_independent_shell_projections(self):
        from pyscf import lib
        job = json.loads((root/'examples/periodic-neo.json').read_text())
        job.update(gradient=False, cores=1, aoMode='reciprocal', toleranceHa=1.e-10,
                   fftMesh=[55]*3, memoryMB=1536, exponents=[2,4,8,16,32,64,128])
        job['bands'].update(mesh=[1]*3, precision=1.e-5)
        transform = np.array([[.997, .009, .003],[.009, 1.003, -.006],[.003, -.006, 1.]])
        job['bands']['cell'] = (np.asarray(job['bands']['cell'])@transform).tolist()
        for atom in job['bands']['atoms']:
            atom.update(dict(zip('xyz', (np.array([atom[k] for k in 'xyz'])@transform).tolist())))
        fields = neo['_gamma_module']('gamma_fields.py')
        build = fields['fields']
        seen = []
        def probe(*args, **kwargs):
            field, coul, local = build(*args, **kwargs)
            if kwargs.get('batch_products'):
                self.assertIsNone(field.product_rows(7))
                original = field.project
                def counted(*a, **kw):
                    if kw.get('shell_out') is not None:
                        seen.append(kw['shell_out'].shape)
                    return original(*a, **kw)
                field.project = counted
            return field, coul, local
        def solve(flag):
            cache = dict(starts=0, retries=0, extraCycles=0, stencil=[])
            with patch.dict(os.environ, AETHER_STRAIN_TABLES='auto',
                            AETHER_STRAIN_PRODUCTS=flag, AETHER_STRAIN_DOUBLING=flag):
                return neo['_solve'](*neo['validate'](job), strain_seed=cache)
        with patch.dict(fields, fields=probe), lib.with_omp_threads(1):
            direct = solve('off')
            self.assertFalse(seen)
            batch = solve('on')
        self.assertEqual(len(seen),6)
        self.assertEqual(len(set(seen)),1)
        self.assertLessEqual(6*seen[0][1]*8,4<<20)
        for name in ('clamped','H','D'):
            a,b = direct[name],batch[name]
            self.assertLess(abs(a['energyHa']-b['energyHa']),1.e-10)
            self.assertLess(abs(a['electrons']-b['electrons']),1.e-10)
            np.testing.assert_allclose(a['points'][0]['energiesEV'],b['points'][0]['energiesEV'],
                                       rtol=0,atol=1.e-8)


if __name__ == '__main__':
    unittest.main()
