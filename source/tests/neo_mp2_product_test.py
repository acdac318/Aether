"""Pair symmetry, projected RHF and MP2 optimization. All calculations local."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__

bridge=Path(__file__).resolve().parents[1]/'bridge'
neo=runpy.run_path(str(bridge/'multicomponent.py'))
compute=runpy.run_path(str(bridge/'theory.py'))['calculate']
check=runpy.run_path(str(bridge/'study_checks.py'))['rejection']
water=dict(kind='NEO-MP2',atoms=[dict(el='O',x=0,y=0,z=0),dict(el='H',x=0,y=.67,z=.68),
        dict(el='H',x=0,y=-.67,z=.68)],nuclei=[dict(atom=2,isotope='H'),dict(atom=3,isotope='H')])
settings={name:'1' for name in ('AETHER_PACKED_MIXED','AETHER_NEO_MP2_PROJECT','AETHER_JOINT_NEO',
           'AETHER_NEO_JOINT_GEOMETRY','AETHER_NEO_MP2_STENCIL','AETHER_OPT_METRIC')}


def solve(request,**env):
    with patch.dict(os.environ,{**settings,**env}):
        return compute(copy.deepcopy(request),advanced=True)


class PairTransitions(unittest.TestCase):
    def test_pair_contraction(self):
        rng=np.random.default_rng(14)
        pair=neo['_PairProduct']
        for n,m,k,l in [(5,4,2,1),(3,6,1,3),(7,7,1,1)]:
            a,b,c,e=(rng.normal(size=t) for t in ((n,k),(n,n-k),(m,l),(m,m-l)))
            eri=pair(rng.normal(size=(n*(n+1)//2,m*(m+1)//2)),n,m)
            raw=eri.operator[eri.x[2][:,:,None,None],eri.y[2][None,None,:,:]]
            ref=np.einsum('ijxy,ia,jb,xc,yd->abcd',raw,a,b,c,e,optimize=True)
            actual=eri.transitions(a,b,c,e)
            self.assertEqual(actual.shape,(k*(n-k),l*(m-l)))
            np.testing.assert_allclose(actual.reshape(ref.shape),ref,atol=1.e-12,rtol=1.e-13)


@unittest.skipUnless(__version__=='2.15.1','MP2 displacement predictor')
class WaterStencil(unittest.TestCase):
    def test_packed_projected_against_dense(self):
        hdo=dict(water,gradient=True,nuclei=[dict(atom=2,isotope='D'),dict(atom=3,isotope='H')])
        r=solve(hdo)
        ref=solve(hdo,AETHER_PACKED_MIXED='off',AETHER_NEO_MP2_PROJECT='off')
        self.assertEqual(r['reference'],ref['reference'])
        self.assertEqual(r['mp2'],ref['mp2'])
        self.assertEqual(r['neoGeometry']['mp2Reference']['projected'],12)
        self.assertNotIn('mp2Reference',ref['neoGeometry'])
        np.testing.assert_allclose(r['gradientHaBohr'],ref['gradientHaBohr'],atol=2.e-8,rtol=0)

    def test_rejected_guess(self):
        request=dict(water,gradient=True)
        scope=compute.__globals__['_engine']('neo_geometry.py')['calculate'].__globals__
        with patch.dict(scope,_projected_reference=lambda *args:None):
            r=solve(request)
        self.assertEqual(r['neoGeometry']['mp2Reference'],dict(projected=0,coldRestarts=6))
        self.assertEqual(r['gradientHaBohr'],solve(request,AETHER_NEO_MP2_PROJECT='off')['gradientHaBohr'])

    def test_bending(self):
        request=dict(water,neoOptimize=True)
        r=solve(request)
        self.assertEqual(check(request,r),'')
        info=r['neoGeometry']
        self.assertEqual(info['initialMetric'],'bond')
        self.assertNotIn('clampedPath',info)
        self.assertEqual(info['toleranceHaBohr'],3.e-5)
        self.assertTrue(np.all(np.diff([row['energyHa'] for row in info['frames']])<0))
        ref=solve(dict(water,atoms=r['atoms'],gradient=True),AETHER_NEO_MP2_STENCIL='off')
        self.assertLessEqual(ref['maxGradientHaBohr'],3.e-5)
        np.testing.assert_allclose(r['gradientHaBohr'],ref['gradientHaBohr'],atol=2.e-8,rtol=0)


if __name__=='__main__':
    unittest.main()
