"""Opt-in transverse and longitudinal coupling for a periodic hydrogen pair."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import scipy

root=Path(__file__).resolve().parents[1]
grad=runpy.run_path(str(root/'bridge/periodic_gradient.py'))
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))


class BondMetric(unittest.TestCase):
    def test_direction_and_guards(self):
        fn=grad['_bond_metric']
        lat=np.array([[4.9,.1,0],[.2,5.,0],[.2,-.3,5.1]])
        delta=np.array([-.09,.20,-.78])
        a=np.array([[0.,0.,0.],.5*lat[2]+delta])
        y=np.array([.001,-.003,-.07])
        scale,h=fn(a,lat,[1],y)
        self.assertGreater(scale,1.)
        self.assertTrue(np.array_equal(h,h.T))
        self.assertGreater(np.linalg.eigvalsh(h).min(),0.)
        np.testing.assert_allclose(h@y,delta,atol=1.e-14)
        r=np.array([[.6,.8,0.],[-.8,.6,0.],[0.,0.,1.]])
        np.testing.assert_allclose(fn((a+1.)@r.T,lat@r.T,[1],r@y)[1],r@h@r.T,atol=1.e-13)
        np.testing.assert_allclose(fn(a+np.array([lat[1],lat[0]]),lat,[0],-y)[1],h)
        for bad in [-y,y*0,np.ones(3),y*np.nan,y*.001]:
            self.assertEqual(fn(a,lat,[1],bad),(None,None))
        for new in (delta,.5*(lat[0]+lat[2])+delta,.5*lat[2]+delta*.1,.5*lat[2]+2*delta):
            self.assertIsNone(fn(np.array([a[0],new]),lat,[1],y)[1])
        self.assertIsNone(fn(a,lat,[0,1],y)[1])
        self.assertIsNone(fn(a,2*lat,[1],y)[1])

    @unittest.skipIf(np.lib.NumpyVersion(scipy.__version__)<'1.12.0','Requires hess_inv0')
    def test_skew_hydrogen_cell(self):
        q=dict(kind='periodicNEO',cores=1,gradient=True,sites=[2,1],toleranceHa=1.e-10,
               bands=dict(atoms=[dict(el='H',x=.21,y=.28,z=.22),dict(el='H',x=.21,y=.34,z=1.14)],
                          mesh=[1]*3,cell=[[2.65,0.,0.],[.14,2.69,0.],[.12,-.1,2.66]],
                          basis='gth-szv',precision=1.e-4),
               fftMesh=[43]*3,memoryMB=1536,maxCycles=80,
               optimization=dict(isotope='D',atoms=[2],maxSteps=10,tolerance=1.e-6,initialMetric='inversion'))
        with patch.dict(os.environ,AETHER_BOND_METRIC='auto'):
            out=neo['calculate'](q)
        g=out['geometry']
        self.assertTrue(g['converged'])
        self.assertEqual(g['initialScaleSubspace'],'bond-secant')
        self.assertGreaterEqual(g['geometrySolves'],2)
        self.assertLessEqual(g['evaluations'][-1]['maxGradientHaBohr'],1.e-6)
        self.assertEqual(g['evaluations'][-1]['atoms'][0],q['bands']['atoms'][0])
        q['bands']['atoms']=g['evaluations'][-1]['atoms']
        q.update(optimization=None,gammaKernel='reference',radialMode='dense')
        check=neo['calculate'](q)
        for s in ('clamped','H','D'):
            self.assertFalse(out[s]['metallic'])
            self.assertLess(abs(out[s]['energyHa']-check[s]['energyHa']),1.e-10)
            np.testing.assert_allclose(out[s]['gradientHaBohr'],check[s]['gradientHaBohr'],rtol=0.,atol=1.e-9)


if __name__=='__main__':
    unittest.main()
