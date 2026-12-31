"""Exact one-centre product gradients against unsimplified four-centre integrals."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib

root=Path(__file__).resolve().parents[1]
geom=runpy.run_path(str(root/'bridge/neo_geometry.py'))


class NuclearProducts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.m=gto.M(atom='O -.03 .1 -.02; H .91 .2 -.1; H -.26 .97 .05',basis='cc-pvdz',verbose=0)
        cls.ps=[geom['neo']['nucleus'](cls.m,j,iso,[]) for j,iso in ((1,'H'),(2,'D'))]

    def test_density_and_pair(self):
        rng=np.random.default_rng(4286)
        products=[]
        densities=[]
        for p in self.ps:
            m=p['mol']
            a=rng.normal(size=(m.nao,3))
            d=a@a.T
            d/=np.linalg.norm(d)
            densities.append(d)
            aux,x=geom['_density_product'](m,d)
            products.append((aux,x))
            pts=m.atom_coords()+rng.uniform(-.6,.6,(180,3))
            ao=m.eval_gto('GTOval_sph',pts)
            np.testing.assert_allclose(aux.eval_gto('GTOval_cart',pts)@x,
                np.einsum('pi,ij,pj->p',ao,d,ao),atol=5.e-13,rtol=0.)
            self.assertLessEqual(aux.nao,300)
        a,b=[p['mol'] for p in self.ps]
        joined=gto.conc_mol(a,b)
        ip=joined.intor('int2e_ip1_sph',comp=3,aosym='s1',
                        shls_slice=(0,a.nbas,0,a.nbas)+(a.nbas,joined.nbas)*2)
        expected=-2*np.einsum('xijkl,ij,kl->x',ip,*densities)
        np.testing.assert_allclose(geom['_product_force'](*products),expected,rtol=0.,atol=5.e-13)
        np.testing.assert_allclose(geom['_product_force'](*products[::-1]),-expected,rtol=0.,atol=5.e-13)

    def test_split_polarized_bra(self):
        m=self.m
        p=self.ps[0]['mol']
        a,b,i,j=m.aoslice_by_atom()[1]
        rng=np.random.default_rng(552)
        d=rng.normal(size=(p.nao,p.nao))
        prod=geom['_density_product'](p,d)
        with patch.dict(geom['jobs'],_small_ip_enabled=lambda _:True):
            expected=geom['_pair_ip'](m,p,d)
        for span,rows in [(None,slice(None)),((0,a),slice(i)),((b,m.nbas),slice(j,None))]:
            actual=geom['_electron_product_ip'](m,prod,span)
            np.testing.assert_allclose(actual,expected[:,rows],atol=5.e-13,rtol=0.)

    def test_eligibility(self):
        select=geom['_product_gradients']
        q=dict(kind='NEO-HF',neoOptimize=True)
        with patch.dict(geom['jobs'],_small_ip_enabled=lambda m:True),patch.dict(os.environ,AETHER_NEO_PRODUCT_FORCE='auto'):
            import pyscf
            mol=gto.M(atom=self.m.atom,basis='6-31g',verbose=0)
            self.assertFalse(select(self.m,self.ps,q))
            self.assertEqual(select(mol,self.ps,q),pyscf.__version__=='2.15.1')
            self.assertFalse(select(mol,self.ps[:1],q))
            self.assertFalse(select(mol,self.ps,dict(q,nuclearBasis={})))
            self.assertFalse(select(mol,self.ps,dict(q,kind='NEO-DFT')))
            self.assertFalse(select(mol,self.ps,dict(q,neoOptimize=False)))
            with patch.object(mol,'max_memory',1):
                self.assertFalse(select(mol,self.ps,q))
            with patch.dict(os.environ,AETHER_NEO_PRODUCT_FORCE='off'):
                self.assertFalse(select(mol,self.ps,q))


if __name__=='__main__':
    with lib.with_omp_threads(1):
        unittest.main()
