"""Transport and joint H/D optimization on a staggered water pair."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib, scf

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
neo = calculate.__globals__['_engine']('neo_geometry.py')
xyz = np.array([[0.,0.,0.],[.99,.02,0.],[-.24,.97,0.],
                [2.76,.015,.01],[3.18,-.435,.78],[3.18,-.435,-.76]])
groups = [(0,1,2),(3,4,5)]


class WaterTilt(unittest.TestCase):
    def test_metric_invariants(self):
        metric = neo['_water_metric']
        x = xyz/lib.param.BOHR
        h = metric(x,groups)
        self.assertGreater(np.linalg.eigvalsh(h).min(),0.)
        np.testing.assert_array_equal(h,h.T)
        order = np.roll(np.arange(18),9)
        np.testing.assert_allclose(metric(x,groups[::-1]),h[np.ix_(order,order)])
        np.testing.assert_allclose(metric(x,[(0,2,1),(3,5,4)]),h)
        rot = np.array([[.6,.8,0.],[-.8,.6,0.],[0.,0.,1.]])
        transform = np.eye(18)
        for j in (0,3,9,12):
            transform[j:j+3,j:j+3] = rot
        np.testing.assert_allclose(metric(x@rot.T+1.,groups),transform@h@transform.T,atol=1.e-12)
        x[4:6] = x[3]+[[.8,1.,0.],[.8,-1.,0.]]
        self.assertIsNone(metric(x,groups))

    @unittest.skipUnless(hasattr(scf.hf.RHF,'check_linear_dependency'),'joint HF unavailable')
    def test_tight_deuterium(self):
        q = dict(kind='NEO-HF', basis='sto-3g', charge=0, cores=1, memoryMB=768,
                 atoms=[dict(el=e,x=x,y=y,z=z) for e,(x,y,z) in zip('OHHOHH',xyz.tolist())],
                 nuclei=[dict(atom=2,isotope='D')], neoOptimize=True, steps=55,
                 neoGradientTol=3.e-7)
        with lib.with_omp_threads(1), patch.dict(os.environ, AETHER_NEO_OPT_PATH='auto',
                AETHER_NEO_WATER_PAIR='auto', AETHER_JOINT_NEO='1',
                AETHER_NEO_JOINT_GEOMETRY='1', AETHER_OPT_METRIC='auto') as env:
            env['AETHER_NEO_PAIR_TILT']='off'
            old = calculate(q,advanced=True)
            env['AETHER_NEO_PAIR_TILT']='auto'
            new = calculate(q,advanced=True)
            loose = calculate(dict(q,neoGradientTol=3.e-5),advanced=True)
        self.assertNotIn('pairTilt',old['neoGeometry']['clampedPath'])
        self.assertNotIn('pairTilt',loose['neoGeometry']['clampedPath'])
        self.assertTrue(new['neoGeometry']['clampedPath']['pairTilt'])
        for r in (old,new):
            self.assertLessEqual(r['maxGradientHaBohr'],3.e-7)
            self.assertEqual(r['trace'][-1]['stage'],'full-verification')
            self.assertEqual(r['nuclei'][0]['isotope'],'D')
        self.assertLess(abs(old['energyHa']-new['energyHa']),1.e-10)
        self.assertLess(abs(old['nuclei'][0]['rmsA']-new['nuclei'][0]['rmsA']),1.e-7)


if __name__ == '__main__':
    unittest.main()
