"""Local raw Bloch samples must reproduce a fresh AO and force calculation."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np

root = Path(__file__).resolve().parents[1]
neo = runpy.run_path(str(root/'bridge/periodic_neo.py'))
bloch = neo['bloch']


class FixedSamples(unittest.TestCase):
    def setUp(self):
        from pyscf.pbc import gto
        self.cell = gto.M(atom='Li .03 0 0; H 1.98 .04 -.02',
                          a=[[.05,2.,2.01],[2.03,.01,2.04],[2.05,2.02,-.01]],
                          basis='gth-szv', pseudo='gth-pade', verbose=0)
        self.grid = (9,11,13)
        self.k = self.cell.make_kpts([1,3,1],wrap_around=True)[:2]
        self.info = bloch['reciprocal_grid'](self.cell,self.k,self.grid,512)
        self.cache = {}
        self.x = np.asarray([np.eye(3),np.diag([1.,.7j,1.3])],complex)

    def compare(self, move, hits, check=lambda:None):
        c = self.cell.set_geom_(self.cell.atom_coords()+move,unit='Bohr',inplace=False)
        grid = self.grid
        ao = np.empty((2,np.prod(grid),3),complex)
        terms,n = bloch['fixed_samples'](c,self.k,grid,self.info,self.cache,ao,self.x,check)
        self.assertEqual(n,hits)
        direct = bloch['coefficients'](c,self.k,self.info)
        for old,new in zip(direct,terms,strict=True):
            for a,b in zip(old,new,strict=True):
                np.testing.assert_array_equal(a,b)
        for i,a in enumerate(bloch['evaluate'](c,self.k,grid,self.info)):
            np.testing.assert_array_equal(ao[i],a@self.x[i])

    def test_displacement_backtrack_and_new_orthogonalization(self):
        self.compare(0.,0)
        self.compare([[0.,0.,0.],[.01,.05,0.]],2)
        self.compare(0.,2)
        self.x[1] *= .94
        self.compare(0.,3)
        self.compare([[-.02,0.,0.],[0.,0.,0.]],1)
        self.compare(.01,0)

    def test_mismatch_and_partial_write(self):
        self.compare(0.,0)
        self.k = self.k[::-1].copy()
        self.compare(0.,0)
        self.info = bloch['reciprocal_grid'](self.cell,self.k,self.grid,512)
        self.compare(0.,0)
        def interrupt():
            interrupt.calls += 1
            if interrupt.calls == 2:
                raise TimeoutError
        interrupt.calls = 0
        with self.assertRaises(TimeoutError):
            self.compare([[0.,0.,0.],[.07,0.,0.]],2,interrupt)
        self.assertNotIn('blochSamples',self.cache)
        self.compare(0.,0)


@unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'), 'Periodic solver')
class ForceReplay(unittest.TestCase):
    def test_full_forces_and_fixed_mesh_lifetime(self):
        import pyscf
        if pyscf.__version__!='2.15.1':
            self.skipTest('Validated PySCF fixed mesh version')
        job = runpy.run_path(str(root/'tests/periodic_bloch_strain_test.py'))['job']()
        job.pop('optimization')
        p,b = neo['validate'](job)
        cache = dict(mobile=False)
        def calculate(p,b):
            return neo['_solve'](dict(p,bands=b),b,fixed_mesh=cache)
        with pyscf.lib.with_omp_threads(1), patch.dict(os.environ,AETHER_BLOCH_SAMPLES='auto',
                AETHER_FIXED_MESH='auto',AETHER_BLOCH_FORCE_ADJOINT='auto'):
            first = calculate(p,b)
            self.assertEqual(first['acceleration']['fixedBlochAOs'],0)
            moved = copy.deepcopy(b)
            moved['atoms'][1]['x'] -= .013
            actual = calculate(p,moved)
            self.assertEqual(actual['acceleration']['fixedBlochAOs'],2)
            self.assertTrue(actual['acceleration']['sharedGradientPass'])
            self.assertFalse(actual['acceleration']['realGammaOrbitals'])
            with patch.dict(os.environ,AETHER_BLOCH_SAMPLES='off'):
                ref = calculate(p,moved)
                self.assertNotIn('fixedBlochAOs',ref['acceleration'])
            for key in ('clamped','H','D'):
                self.assertEqual(actual[key],ref[key])
            self.assertIn('blochSamples',cache)
            calculate(dict(p,gradient=False),moved)
            self.assertFalse(cache)
