"""The product graph contracts the *entire* signed field on the input mesh."""
import os
from pathlib import Path
from types import SimpleNamespace
import runpy
import unittest
from unittest.mock import patch

os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
plan=runpy.run_path(str(ROOT/'bridge'/'periodic_neo.py'))['_primitive_product_plan']


class ProductGraph(unittest.TestCase):
    def make(self,nz=13):
        rng=np.random.default_rng(660)
        n=7
        r=3
        x=rng.normal(size=(8,n,r))
        y=rng.normal(size=(n,9,r))
        z=rng.normal(size=(n,r,nz))
        z[:,:,0]=0.
        for i in range(1,(nz+1)//2):
            z[:,:,-i]=z[:,:,i]*np.array([1,-1,1])
        z[1]=z[0]
        y[1]=y[0]
        x[:,2,-1]=0.
        return SimpleNamespace(x=x,y=y,z=z,nb=n,grid=(8,9,nz),check=lambda:None)

    def test_mixed_parity(self):
        raw=self.make()
        f,stats=plan(raw,True)
        a=np.einsum('xir,iyr,irz->xyzi',raw.x,raw.y,raw.z).reshape(-1,raw.nb)
        rng=np.random.default_rng(8428)
        for v in (rng.standard_normal(len(a)),np.ones(len(a)),np.tile(np.arange(13),8*9)):
            ref=a.T@(v[:,None]*a)
            np.testing.assert_allclose(f(v),ref,rtol=5e-13,atol=2e-10)
        self.assertLess(stats['distinctZ'],stats['primitivePairs'])

    def test_fallback(self):
        self.assertIsNone(plan(self.make(),False))
        self.assertIsNone(plan(self.make(12),True))
        a=self.make()
        a.z[1,1,1]+=.00001
        self.assertIsNone(plan(a,True))

    def test_real_cell(self):
        import json
        from pyscf.pbc.gto import Cell
        b=json.loads((ROOT/'tests'/'rust-lih.json').read_text())['bands']
        cell=Cell(atom=[(a['el'],[a[i] for i in 'xyz']) for a in b['atoms']],
                  a=b['cell'],basis=b['basis'],pseudo='gth-pade',precision=b['precision'],verbose=0).build()
        mod=runpy.run_path(str(ROOT/'bridge'/'separable_ao.py'))
        # A short noncubic grid for quadrature identity, not a converged solve.
        raw=mod['Blocks'](cell,(11,15,81),lambda:None)
        f,stats=plan(raw,True)
        self.assertEqual(stats['primitivePairs'],8778)
        v=np.random.default_rng(9041).standard_normal(np.prod(raw.grid))
        expected=sum(a.T@(v[sl,None]*a) for sl,a in raw)
        np.testing.assert_allclose(f(v),expected,rtol=1e-12,atol=3e-12)

    def test_moving_nuclear_field(self):
        validation=runpy.run_path(str(ROOT/'tests'/'periodic_speed_100.py'))
        calculate=validation['NEO']['calculate']
        j=validation['cell'](2,.08)
        with patch.dict(os.environ,AETHER_GAMMA_JOINT='off',AETHER_RUST_XC='auto'):
            old=calculate(j)
        with patch.dict(os.environ,AETHER_GAMMA_JOINT='on',AETHER_RUST_XC='auto'):
            new=calculate(j)
        self.assertEqual(old['acceleration']['jointInverseSteps'],0)
        self.assertGreater(new['acceleration']['jointInverseSteps'],0)
        errors=validation['compare'](old,new)
        self.assertLess(errors['energyHa'],1e-11)
        self.assertLess(errors['gapEV'],1e-10)


if __name__=='__main__':
    unittest.main()
