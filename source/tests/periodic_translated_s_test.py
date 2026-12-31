"""Reciprocal phases on a distorted cell before folding onto a Gamma mesh."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib
from pyscf.gto.ft_ao import ft_ao
from pyscf.pbc import gto

neo = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/periodic_neo.py'))
atoms = [('H', [.21,.28,.23]), ('H', [.21,.27,1.14]),
         ('H', [1.65,1.75,1.76]), ('H', [1.67,1.74,2.53])]
lattice = [[3.05,.02,.01],[.02,3.08,-.03],[.01,-.03,3.09]]
grid = (49,)*3


class TranslatedS(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cell = gto.Cell(a=lattice,atom=atoms,basis='gth-szv',pseudo='gth-pade',
                            precision=1.e-4,verbose=0).build()
        cls.k = np.zeros((1,3))
        cls.selection = neo['bloch']['gamma_half_grid'](cls.cell,cls.k,grid,1536,10000000)

    def test_unwrapped_phases_and_folded_orbitals(self):
        q,ids = self.selection
        self.assertLess(len(np.unique(ids)),len(ids))
        with lib.with_omp_threads(1):
            phase = neo['_translated_s_coefficients'](self.cell,q)
            self.assertIsNotNone(phase)
            np.testing.assert_allclose(phase,ft_ao(self.cell,q),rtol=0,atol=5.e-14)
            def values(coeff):
                plan = neo['_gamma_selected_plan'](self.cell,grid,self.selection,coefficients=coeff)
                return next(plan['evaluate'](self.cell,self.k,grid,None))
            np.testing.assert_allclose(values(None),values(phase),rtol=0,atol=1.e-13)

    def test_fallback(self):
        q = self.selection[0]
        phase = neo['_translated_s_coefficients']
        self.assertIsNone(phase(self.cell,q[:32]))
        self.assertIsNone(phase(self.cell,q[::2]))
        exponent = self.cell.bas_exp
        with patch.object(self.cell,'bas_exp',side_effect=lambda i:exponent(i)+(i==1)*.01):
            self.assertIsNone(phase(self.cell,q))
        bad = q.copy()
        bad[-1,0] = np.nan
        self.assertIsNone(phase(self.cell,bad))
        def wrong(*args,**kwargs):
            v = ft_ao(*args,**kwargs)
            if 'shls_slice' in kwargs:
                v *= 1.01
            return v
        with patch('pyscf.gto.ft_ao.ft_ao',side_effect=wrong),lib.with_omp_threads(1):
            self.assertIsNone(phase(self.cell,q))

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'), 'Periodic solver')
    def test_probe_and_opt_out(self):
        import pyscf
        if pyscf.__version__!='2.15.1':
            self.skipTest('Fast path requires the checked PySCF version')
        job = dict(kind='periodicNEO',sites=[1,2,3,4],exponents=[2,6,16,42,100],
                   maxCycles=80,toleranceHa=1.e-9,cores=1,memoryMB=1536,gradient=False,
                   aoMode='reciprocal',fftMesh=list(grid),maxSeconds=220,
                   bands=dict(mesh=[1]*3,cell=lattice,precision=1.e-4,basis='gth-szv',
                              atoms=[dict(el=e,x=x,y=y,z=z) for e,(x,y,z) in atoms]))
        solve = neo['_solve']
        p,b = neo['validate'](job)
        def probe():
            return solve(copy.deepcopy(p),copy.deepcopy(b),
                         strain_seed=dict(starts=0,retries=0,extraCycles=0))
        record = []
        original = neo['_translated_s_coefficients']
        def apply(cell,v):
            a = original(cell,v)
            record.append(a is not None)
            return a
        with lib.with_omp_threads(1),patch.dict(solve.__globals__,_translated_s_coefficients=apply), \
             patch.dict(os.environ,AETHER_GAMMA_RFFT='auto',AETHER_FOLD_IMAGES='auto',
                        AETHER_STRAIN_TRANSLATE='auto'):
            result = probe()
            self.assertEqual(record,[True])
            with patch.dict(os.environ,AETHER_STRAIN_TRANSLATE='off'):
                ref = probe()
            self.assertEqual(record,[True])
        for key in ('clamped','H','D'):
            self.assertLess(abs(result[key]['energyHa']-ref[key]['energyHa']),1.e-11)
            self.assertLess(abs(result[key]['gapEV']-ref[key]['gapEV']),1.e-8)
            self.assertEqual(len(result[key]['trace']),len(ref[key]['trace']))


if __name__=='__main__':
    unittest.main()
