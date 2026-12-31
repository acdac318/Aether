"""Opt-in NEO-HF force accuracy, final centre completion and Study verification."""
from pathlib import Path
import copy
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib, gto

root = Path(__file__).resolve().parents[1]
api = runpy.run_path(str(root/'bridge/theory.py'))
reject = runpy.run_path(str(root/'bridge/study_checks.py'))['rejection']
geometry = api['_engine']('neo_geometry.py')
jobs = geometry['jobs']
water = dict(kind='NEO-HF',basis='sto-3g',charge=0,cores=1,memoryMB=768,
             atoms=[dict(el='H',x=.96,y=.03,z=0.),dict(el='O',x=.05,y=0.,z=0.),
                    dict(el='H',x=-.19,y=.95,z=.03)],
             nuclei=[dict(atom=1,isotope='D'),dict(atom=3,isotope='H')],
             neoOptimize=True,steps=35)


class ForceLimit(unittest.TestCase):
    def test_input(self):
        validate = api['validate_input']
        for value in (0.,1.e-8,-.1,3.1e-5,True,'1e-6',None,np.nan,np.inf):
            with self.assertRaisesRegex(ValueError,'neoGradientTol'):
                validate(dict(water,neoGradientTol=value),advanced=True)
        for change in (dict(neoOptimize=False),dict(kind='NEO-DFT')):
            with self.assertRaisesRegex(ValueError,'neoGradientTol'):
                validate(dict(water,neoGradientTol=1.e-6,**change),advanced=True)
        validate(dict(water,neoGradientTol=3.e-7),advanced=True)
        validate(dict(water,neoGradientTol=3.e-5),advanced=True)

    def test_complementary_bra_shells(self):
        m = gto.M(atom='H 0.02 .04 .9; O 0 .1 .02; H -.83 .03 -.28',basis='6-31g',verbose=0)
        dm = np.random.default_rng(235).normal(size=(m.nao,m.nao))
        piece = jobs['_small_ip_jk']
        with lib.with_omp_threads(1):
            full = m.intor('int2e_ip1_sph',comp=3,aosym='s1')
            expected = (-np.einsum('xijkl,lk->xij',full,dm),-np.einsum('xijkl,jk->xil',full,dm))
            for a,b,i,j in m.aoslice_by_atom():
                left = piece(m,dm,omit=(a,b))
                right = piece(m,dm,only=(a,b))
                for f,u,v in zip(expected,left,right):
                    np.testing.assert_allclose(u+v,f,rtol=0.,atol=5.e-13)
                    self.assertFalse(u[:,i:j].any())
                    self.assertFalse(v[:,:i].any() or v[:,j:].any())
            with self.assertRaisesRegex(ValueError,'shell range'):
                piece(m,dm,only=(1,1))

    def test_force_gate_and_reuse(self):
        q = dict(water,neoGradientTol=3.e-7)
        calls = []
        raw = jobs['_small_ip_jk']
        def observe(m,dm,omit=None,*,only=None):
            calls.append((omit,only))
            return raw(m,dm,omit,only=only)
        scope = jobs['_translation_gradient'].__globals__
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_HF_GRADIENT='auto'):
            with patch.dict(jobs,_small_ip_enabled=lambda m:True,_small_ip_jk=observe), \
                    patch.dict(scope,_small_ip_enabled=lambda m:True,_small_ip_jk=observe):
                r = api['calculate'](copy.deepcopy(q),advanced=True)
            standard = api['calculate'](copy.deepcopy(water),advanced=True)
        self.assertEqual(standard['neoGeometry']['toleranceHaBohr'],3.e-5)
        self.assertEqual(r['neoGeometry']['toleranceHaBohr'],3.e-7)
        self.assertLessEqual(r['maxGradientHaBohr'],3.e-7)
        self.assertEqual(reject(q,r),'')
        if calls and any(omit is not None for omit,_ in calls):
            self.assertIsNotNone(calls[-1][1])
            self.assertEqual(calls[-2][0],calls[-1][1])
            self.assertTrue(all(a is not None or b is not None for a,b in calls))
        self.assertTrue(reject(q,dict(r,neoGeometry=dict(r['neoGeometry'],toleranceHaBohr=3.e-5))))
        altered = copy.deepcopy(r)
        altered['gradientHaBohr'][1][1] = 9.e-7
        self.assertIn('exceeds',reject(q,altered))
