"""Fixed-cell k-mesh reuse, exact radial blocks and a checked inversion metric."""
from pathlib import Path
import copy
import os
import runpy
import unittest

import numpy as np
import scipy

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
grad=runpy.run_path(str(root/'bridge/periodic_gradient.py'))


def job():
    return dict(kind='periodicNEO',cores=1,gradient=True,sites=[2,1],toleranceHa=1.e-10,
        bands=dict(atoms=[dict(el='H',x=.21,y=.28,z=.22),dict(el='H',x=1.13,y=.29,z=.236)],
                   mesh=[1,3,1],cell=[[2.60,-.10,.18],[.04,2.71,-.07],[.02,.16,2.68]],
                   basis='gth-szv',precision=1.e-4),kineticLattice='overlap',
        fftMesh=[43]*3,memoryMB=1536,maxCycles=80,
        optimization=dict(isotope='H',atoms=[2,1],maxSteps=10,tolerance=1.e-6,initialMetric='inversion'))


class BlochRelaxTest(unittest.TestCase):
    def test_preserve_radial_block_order(self):
        shape=(7,5,9)
        n=np.prod(shape)
        rng=np.random.default_rng(841)
        si={i:rng.normal(size=n)+1j*rng.normal(size=n) for i in (0,1)}
        ionic={i:rng.normal(size=n) for i in si}
        widths=np.linspace(.004,.5,13)
        r=neo['RadialField'](shape,.5,[0,1],widths,np.arange(n,dtype=float),si,ionic,
                             lambda:None,table_budget=8*len(widths)*37)
        rho=rng.normal(size=n)
        z=rng.normal(size=(2,len(widths)))
        direct=r.project(rho),r.potential(z)
        order=[k for k,_ in r._blocks()]
        self.assertGreater(len(order),1)
        size=8*len(widths)*n
        self.assertEqual(r.retain_blocks(size-1),0)
        self.assertIsNone(r.saved_blocks)
        self.assertEqual(r.retain_blocks(size),size)
        self.assertEqual([k for k,_ in r._blocks()],order)
        self.assertEqual(r.retain_blocks(size),0)
        np.testing.assert_array_equal(direct[0],r.project(rho))
        np.testing.assert_array_equal(direct[1],r.potential(z))

    def test_ineligible(self):
        for key,value in [('tolerance',1.e-4),('atoms',[1]),('trialIsotopeOnly',True)]:
            q=job()
            q['optimization'][key]=value
            with self.assertRaises(ValueError):
                neo['validate'](q)
        for key,value in [('kineticLattice','cell'),('toleranceHa',1.e-7)]:
            with self.assertRaises(ValueError):
                neo['validate'](dict(job(),**{key:value}))
        q=job()
        q['bands']['mesh']=[2,2,2]
        with self.assertRaises(ValueError):
            neo['validate'](q)

    def test_rocksalt_metric(self):
        lat=3.8*(1.-np.eye(3))
        pos=np.array([[0.,0.,0.],[3.9,.001,.001]])
        y=np.array([.0022,-.0015,-.0015])
        g=np.r_[-y,y]
        def get(lattice=lat,force=g):
            return grad['_inversion_metric'](pos,lattice,[0,1],force,bond=True,rocksalt=True)
        scale,M=get()
        self.assertGreater(scale,0.)
        self.assertGreater(np.linalg.eigvalsh(M).min(),0.)
        delta=pos[1]-[3.8,0,0]
        np.testing.assert_allclose(M@g,.5*np.r_[-delta,delta],atol=1.e-14)
        for bad in (get(force=-g),get(force=g+.1),get(lattice=5*np.eye(3))):
            self.assertEqual(bad,(None,None))

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT') and
                         np.lib.NumpyVersion(scipy.__version__)>='1.12.0','Periodic solver')
    def test_cold_gradient_after_relaxation(self):
        q=job()
        o=neo['calculate'](copy.deepcopy(q))
        g=o['geometry']
        self.assertTrue(g['converged'])
        self.assertEqual(g['initialScaleSubspace'],'relative-bond-secant')
        self.assertLessEqual(g['evaluations'][-1]['maxGradientHaBohr'],1.e-6)
        q['bands']['atoms']=g['evaluations'][-1]['atoms']
        q.pop('optimization')
        cold=neo['calculate'](q)
        for key in ('clamped','H','D'):
            self.assertEqual(o[key],cold[key])

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'),'Periodic solver')
    def test_k_mesh_cache_invalidation(self):
        import pyscf
        if pyscf.__version__!='2.15.1' or os.getenv('AETHER_FIXED_MESH')=='off':
            self.skipTest('fixed mesh cache unavailable')
        q=job()
        q.pop('optimization')
        memo={}
        def calc(cache):
            return neo['_solve'](*neo['validate'](copy.deepcopy(q)),fixed_mesh=cache)
        calc(memo)
        first=memo['kernel']
        q['bands']['atoms'][1]['x']+=.02
        calc(memo)
        self.assertIs(first,memo['kernel'])
        q['bands']['mesh']=[2,1,1]
        hot=calc(memo)
        self.assertIsNot(first,memo['kernel'])
        cold=calc(None)
        for key in ('clamped','H','D'):
            self.assertEqual(hot[key],cold[key])
        q['gradient']=False
        calc(memo)
        self.assertFalse(memo)
