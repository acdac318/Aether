"""Exact split-valence NEO force rows and independent anchor completion."""
import copy
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, lib

root = Path(__file__).resolve().parents[1]
theory = runpy.run_path(str(root/'bridge/theory.py'))
geom = theory['_engine']('neo_geometry.py')
jobs = geom['jobs']


@unittest.skipUnless(sys.platform == 'win32' and __version__ == '2.15.1', 'qualified RHF derivatives')
class WideNEO(unittest.TestCase):
    def setUp(self):
        threads = lib.with_omp_threads(1)
        threads.__enter__()
        self.addCleanup(threads.__exit__, None, None, None)
        env = patch.dict(os.environ, AETHER_NEO_WIDE_IP='auto', AETHER_SMALL_IP='auto',
                         AETHER_HF_GRADIENT='auto')
        env.start()
        self.addCleanup(env.stop)

    def test_interior_anchor_and_fallback(self):
        m = gto.M(atom='H .85 -.45 -.30; N .02 .01 -.01; H -.824 -.475 -.33; F -.02 1.31 -.44',
                  basis='cc-pvdz', max_memory=768, verbose=0)
        mf = geom['_clamped_solver'](m, {'kind':'NEO-HF'})
        mf.kernel()
        self.assertTrue(mf.converged)
        g = mf.nuc_grad_method()
        partial = jobs['_translation_gradient']
        audit = {}
        got = partial(g, audit, neo_point=True)
        self.assertEqual(audit['translationGradient']['anchor'], 1)
        full = copy.copy(g)
        full.get_jk = jobs['_small_ip_jk']
        np.testing.assert_allclose(got, full.grad_elec(), atol=1.e-11, rtol=0)
        self.assertNotIn('get_jk', vars(g))
        with patch.dict(os.environ, AETHER_NEO_WIDE_IP='off'):
            self.assertIsNone(partial(g, {}, neo_point=True))
        with patch.object(m, 'max_memory', 1):
            self.assertIsNone(partial(g, {}, neo_point=True))

    def test_two_nuclei_final_row_and_split(self):
        atoms = [dict(el=el,x=x,y=y,z=z) for el,x,y,z in
                 [('N',.02,.01,-.01), ('H',.85,-.45,-.30), ('H',-.824,-.475,-.33), ('F',-.02,1.31,-.44)]]
        q = dict(kind='NEO-HF', basis='cc-pvdz', charge=0, atoms=atoms, cores=1,
                 memoryMB=768, nuclei=[dict(atom=2,isotope='H'),dict(atom=3,isotope='D')])
        calls, spans = [], []
        raw = jobs['_small_ip_jk']
        pair = geom['_pair_ip']

        def log(m,dm,omit=None,*,only=None):
            calls.append((omit,only))
            return raw(m,dm,omit,only=only)

        def observe(m,p,dm,span=None):
            if m.natm > 1:
                spans.append(span)
            return pair(m,p,dm,span)

        with patch.dict(jobs,_small_ip_jk=log), \
             patch.dict(jobs['_translation_gradient'].__globals__,_small_ip_jk=log), \
             patch.dict(geom['analytic'].__globals__,_pair_ip=observe):
            a = theory['calculate'](dict(q,neoOptimize=True,steps=40), advanced=True)
        self.assertTrue(a['converged'])
        self.assertIsNotNone(calls[-1][1])
        self.assertEqual(calls[-2][0], calls[-1][1])
        self.assertTrue(all(lo is not None or hi is not None for lo,hi in calls))
        self.assertEqual(len(spans),4*len(a['neoGeometry']['frames']))
        self.assertNotIn(None, spans)
        cold = theory['calculate'](dict(q,atoms=a['atoms'],gradient=True),advanced=True)
        self.assertTrue(cold['converged'])
        self.assertLess(abs(a['energyHa']-cold['energyHa']),1.e-10)
        for field,vector in a['gradientTermsHaBohr'].items():
            np.testing.assert_allclose(vector,cold['gradientTermsHaBohr'][field],rtol=0,atol=1.e-8)
