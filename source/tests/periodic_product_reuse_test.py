"""Exact projected Gamma products and private parsed inputs at changed lattices."""
from pathlib import Path
import copy
import json
import runpy
import unittest

import numpy as np
import pyscf
from pyscf import lib
from pyscf.pbc import gto

root = Path(__file__).resolve().parents[1]
neo = runpy.run_path(str(root / 'bridge/periodic_neo.py'))
fields = runpy.run_path(str(root / 'bridge/gamma_fields.py'))['fields']


class ProductReuse(unittest.TestCase):
    def test_cached_site_phases_and_destructive_fft(self):
        m = gto.Cell()
        m.a = [[5.,.03,.1],[.13,4.81,.07],[.31,.28,5.17]]
        m.atom = 'H .3 .5 .2; H 1.7 .2 1.; H 1.4 2.5 .1; H 3.2 3.4 3.1'
        m.pseudo, m.basis, m.verbose = 'gth-pade','gth-szv',0
        m.build()
        grid = (33,35,17)  # partial last 1024-row tile and Gram tile
        ng = np.prod(grid)
        widths = np.array([.02,.07,.11,.25])
        field, kernel, _ = fields(m,grid,[1,2],widths,False,lambda:None,None,None,1)
        rng = np.random.default_rng(210)
        ao = rng.normal(size=(ng,3))
        def make(f):
            return neo['_GammaPairs'](ao,grid,m.vol/ng,kernel,f,2,len(widths),lambda:None)
        class Keep:
            def project(self, rho, fg):
                prev = fg.copy()
                result = field.project(rho,fg)
                np.testing.assert_array_equal(fg,prev)
                return result
        original = make(Keep())
        self.assertIsNone(field._product_phase)
        transformed = make(field)
        self.assertEqual(field._product_phase.shape, (2,33*35,9))
        for attr in ('b','j','u'):
            np.testing.assert_array_equal(getattr(transformed,attr),getattr(original,attr))
        # No caching for a large number of phases beyond the scratch reserve.
        large, _, _ = fields(m,(55,55,55),[0,1,2,3],widths,False,lambda:None,None,None,1)
        large.prepare_products(10)
        self.assertIsNone(large._product_phase)

    @unittest.skipUnless(pyscf.__version__ == '2.15.1', 'Parsed GTH input contract')
    def test_parse_once_but_rebuild_cell(self):
        q = json.loads((root/'examples/periodic-neo.json').read_text())
        q.update(gradient=False,cores=1,aoMode='reciprocal',toleranceHa=1.e-9,
                 fftMesh=[55]*3,memoryMB=1536,exponents=[2,4,8,16,32,64,128])
        q['bands'].update(mesh=[1]*3,precision=1.e-5,basis='gth-szv')
        def strained(scale):
            p,b = neo['validate'](copy.deepcopy(q))
            b['cell']=(np.asarray(b['cell'])*scale).tolist()
            b['atoms']=[dict(el=a['el'],**{k:a[k]*scale for k in 'xyz'}) for a in b['atoms']]
            p['bands'].update(cell=b['cell'],atoms=b['atoms'])
            return p,b
        solve = neo['_solve']
        with lib.with_omp_threads(1):
            cache=dict(starts=0,retries=0,extraCycles=0)
            initial = solve(*strained(1.),strain_seed=cache)
            definitions = cache['definitions']
            snapshot = copy.deepcopy(definitions)
            # Supply only the parsed basis/pseudopotential. No previous electronic guess.
            hot = solve(*strained(1.0001),strain_seed=dict(definitions=definitions))
            cold = solve(*strained(1.0001))
        self.assertEqual(definitions,snapshot)
        self.assertNotEqual(initial['clamped']['energyHa'],cold['clamped']['energyHa'])
        for state in ('clamped','H','D'):
            self.assertEqual(hot[state],cold[state])
