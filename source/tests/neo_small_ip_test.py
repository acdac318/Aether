"""Exact small NEO force contractions, including the Windows direct-JK replacement."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch
import numpy as np
from pyscf import gto, lib
from pyscf.scf import _vhf

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
scope = calculate.__globals__['_engine']('neo_geometry.py')['calculate'].__globals__
jobs = scope['jobs']


class SmallDerivative(unittest.TestCase):
    def test_unsymmetrized_reference(self):
        # A central nonterminal atom tests both disjoint bra ranges. The
        # individual ket rows are not symmetric in this test density.
        mol = gto.M(atom='H .91 .2 0; O -.03 .1 0; H -.26 .97 -.05', basis='6-31g', verbose=0)
        dm = np.random.default_rng(1761).normal(size=(mol.nao,mol.nao))
        ip = mol.intor('int2e_ip1_sph',comp=3,aosym='s1')
        for site in (None,0,1,2):
            ref = ip.copy()
            interval = None
            if site is not None:
                a,b,p,q = mol.aoslice_by_atom()[site]
                interval = int(a),int(b)
                ref[:,p:q] = 0.
            j,k = jobs['_small_ip_jk'](mol,dm,interval)
            np.testing.assert_allclose(j,-np.einsum('xijkl,lk->xij',ref,dm),rtol=0,atol=3.e-13)
            np.testing.assert_allclose(k,-np.einsum('xijkl,jk->xil',ref,dm),rtol=0,atol=3.e-13)

    def test_mixed_blocks(self):
        a = gto.M(atom='H -.07 .02 .70; F 0 0 -.21',basis='6-31g',verbose=0)
        b = gto.M(atom='He 0 0 .62',basis='cc-pvdz',verbose=0)
        dm = np.random.default_rng(773).normal(size=(b.nao,b.nao))
        ref = gto.conc_mol(a,b).intor('int2e_ip1_sph',comp=3,
            shls_slice=(0,a.nbas,0,a.nbas)+(a.nbas,a.nbas+b.nbas)*2)
        expected = np.einsum('xijkl,lk->xij',ref,dm)
        with patch.dict(jobs,_small_ip_enabled=lambda m: True):
            np.testing.assert_allclose(scope['_pair_ip'](a,b,dm),expected,atol=5.e-14,rtol=0)
            for i,j,p,q in a.aoslice_by_atom():
                val = scope['_pair_ip'](a,b,dm,(i,j))
                np.testing.assert_allclose(val,expected[:,p:q],atol=5.e-14,rtol=0)

    def test_guard(self):
        mol = gto.M(atom='H 0 0 0;H 0 0 .74',basis='sto-3g',verbose=0)
        with patch.dict(os.environ,AETHER_SMALL_IP='off'):
            self.assertFalse(jobs['_small_ip_enabled'](mol))
        mol.max_memory = 0
        self.assertFalse(jobs['_small_ip_enabled'](mol))

    def test_mixed_HD_optimization(self):
        args = dict(kind='NEO-HF',charge=0,basis='sto-3g',cores=1,memoryMB=768,
                    nuclei=[dict(atom=1,isotope='D'),dict(atom=3,isotope='H')],
                    atoms=[dict(el='H',x=.96,y=.03,z=0.),dict(el='O',x=.05,y=0.,z=0.),
                           dict(el='H',x=-.19,y=.95,z=.03)])
        def forbidden(*args,**kwargs):
            raise AssertionError('unexpected direct JK parameterization')
        with lib.with_omp_threads(1):
            with patch.dict(jobs,_small_ip_enabled=lambda m:True), \
                    patch.dict(jobs['_translation_gradient'].__globals__, _small_ip_enabled=lambda m:True), \
                    patch.object(_vhf,'nr_direct_drv',forbidden):
                a = calculate(dict(args,neoOptimize=True,steps=35),advanced=True)
            with patch.dict(os.environ,AETHER_SMALL_IP='off',AETHER_HF_GRADIENT='full'):
                b = calculate(dict(args,atoms=a['atoms'],gradient=True),advanced=True)
        self.assertTrue(a['converged'] and b['converged'])
        self.assertLessEqual(b['maxGradientHaBohr'],3.e-5)
        self.assertAlmostEqual(a['energyHa'],b['energyHa'],places=9)
        for term,vector in a['gradientTermsHaBohr'].items():
            np.testing.assert_allclose(vector,b['gradientTermsHaBohr'][term],rtol=0,atol=1.e-8)
