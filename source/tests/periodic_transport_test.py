"""Kinetic corrector, finite-lag correlated tracers, and scattering controls."""
from pathlib import Path
import runpy
import unittest

import numpy as np

api=runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/periodic_transport.py'))


class Transport(unittest.TestCase):
    def test_fcc(self):
        # Twelve nearest neighbours. Each direction has rate 3/s.
        edges = []
        for i in range(3):
            for j in (-1,1):
                v = np.roll([0.,1.,j],i)
                n = len(edges)
                for k in range(2):
                    edges.append(dict(source='V',target='V',id=n+k,reverse=n+1-k,
                                      displacementA=(v*(-1)**k).tolist(),ratePerS=3.))
        r=api['vacancy_transport'](['V'], edges)
        np.testing.assert_allclose(r['diffusionA2PerS'],np.eye(3)*12,atol=1.e-12)
        self.assertLess(r['maxAbsoluteDifference'],1.e-5)
        # A reversible relay via an intermediate state gives position-dependent drift.
        edges.extend([dict(source='V',target='relay',id=12,reverse=13,displacementA=[1.,1.,0.],ratePerS=2.,multiplicity=3),
                      dict(source='relay',target='V',id=13,reverse=12,displacementA=[-1.,-1.,0.],ratePerS=4.,multiplicity=3),
                      dict(source='relay',target='V',id=14,reverse=15,displacementA=[1.,1.,0.],ratePerS=3.),
                      dict(source='V',target='relay',id=15,reverse=14,displacementA=[-1.,-1.,0.],ratePerS=1.5)])
        r=api['vacancy_transport'](['V','relay'], edges)
        np.testing.assert_allclose(r['stationary'],[2/3,1/3],atol=1.e-12)
        self.assertLess(r['maxAbsoluteDifference'],1.e-5)
        self.assertGreater(np.linalg.norm(r['correctorA']),0.)
        with self.assertRaisesRegex(ValueError,'reverse'):
            api['vacancy_transport'](['V','relay'],edges[:-1])

    def test_neutral_displacements(self):
        rng = np.random.default_rng(7)
        increments = rng.normal(size=(12,150,2,3))
        x = np.cumsum(increments,axis=1)
        def measure(z,frame='laboratory'):
            return api['displacement_transport'](z,['A','B'],{'A':1,'B':-1},[1,4],dt_fs=2.,
                    temperature_K=300.,volume_A3=180.,frame=frame,masses=[2.,1.])['lags']
        y = measure(x)
        w = measure(x,'center-of-mass')
        t = y[0]['tracerM2PerS']['mean']
        np.testing.assert_allclose(t,np.tile(np.eye(3)*2.5e-6,(2,1,1)),rtol=0,atol=3.e-7)
        for a,b in zip(y,w):
            s = a['conductivitySPerM']['mean']
            np.testing.assert_allclose(s,b['conductivitySPerM']['mean'],rtol=1.e-12)
            self.assertGreaterEqual(np.linalg.eigvalsh(s).min(),0.)
        both = measure(np.repeat(x[:,:,:1,:],2,axis=2))
        np.testing.assert_allclose(both[0]['conductivitySPerM']['mean'],0.,atol=1.e-10)
        with self.assertRaisesRegex(ValueError,'charge neutral'):
            api['displacement_transport'](x,['A','B'],{'A':1,'B':2},[1],dt_fs=2.,temperature_K=300.,volume_A3=180.)

    def test_collision(self):
        v = [[1.,0.,0.],[-1.,0.,0.]]
        def response(r):
            return api['conductivity'](v,np.array(r)*1.e12,[.5,.5],[.5,.5],temperature_K=300.,volume_A3=128.)
        forward = response(np.eye(2))
        self.assertIsNone(forward['transportSPerM'])
        np.testing.assert_array_equal(forward['operatorPerS'],0.)
        back = response([[0,1],[1,0]])
        np.testing.assert_allclose(back['transportSPerM']*2,back['sertaSPerM'])
        more = response([[4,1],[1,4]])
        np.testing.assert_allclose(back['transportSPerM'],more['transportSPerM'])
        self.assertGreater(back['sertaSPerM'][0,0],more['sertaSPerM'][0,0])
        self.assertGreaterEqual(np.linalg.eigvalsh(back['transportSPerM']).min(),0.)
        with self.assertRaisesRegex(ValueError,'detailed balance'):
            response([[0,1],[2,0]])


if __name__=='__main__':
    unittest.main()
