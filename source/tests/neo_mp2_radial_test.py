"""NEO-MP2 stretch preconditioning must leave Cartesian force checks intact."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__

bridge = Path(__file__).resolve().parents[1]/'bridge'
compute = runpy.run_path(str(bridge/'theory.py'))['calculate']
check = runpy.run_path(str(bridge/'study_checks.py'))['rejection']
settings = {k:'1' for k in ('AETHER_NEO_MP2_STENCIL','AETHER_NEO_MP2_RADIAL',
                            'AETHER_JOINT_NEO','AETHER_NEO_JOINT_GEOMETRY','AETHER_OPT_METRIC')}


def hydride(symbol='Li', isotope='D', length=1.45):
    return dict(kind='NEO-MP2', basis='sto-3g', neoOptimize=True,
                atoms=[dict(el=symbol,x=0,y=0,z=0),dict(el='H',x=0,y=0,z=length)],
                nuclei=[dict(atom=2,isotope=isotope)])


def solve(request, **env):
    with patch.dict(os.environ, {**settings, **env}):
        return compute(copy.deepcopy(request), advanced=True)


@unittest.skipUnless(__version__=='2.15.1','Verified displacement solver')
class HydrideSearch(unittest.TestCase):
    def test_stationary_point(self):
        q = hydride()
        old = solve(q,AETHER_NEO_MP2_RADIAL='off')
        new = solve(q)
        self.assertEqual(check(q,new),'')
        a,b = old['neoGeometry'],new['neoGeometry']
        self.assertNotIn('initialMetric',a)
        self.assertNotIn('clampedPath',b)
        self.assertEqual(b['initialMetric'],'radial')
        self.assertEqual(a['frames'][0],b['frames'][0])
        self.assertEqual(b['stepBohr'],.001)
        self.assertEqual(b['toleranceHaBohr'],3.e-5)
        self.assertLessEqual(new['maxGradientHaBohr'],3.e-5)
        self.assertLess(b['evaluations'],a['evaluations'])
        self.assertLess(abs(new['energyHa']-old['energyHa']),1.e-9)
        self.assertTrue(np.all(np.diff([r['energyHa'] for r in b['frames']])<0))
        ref = solve(dict(q,atoms=new['atoms'],gradient=True,neoOptimize=False,
                         gradientSymmetry=False),AETHER_NEO_MP2_STENCIL='off')
        self.assertEqual(ref['neoGeometry']['displacedEvaluations'],12)
        self.assertEqual(ref['reference'],new['reference'])
        np.testing.assert_allclose(ref['gradientHaBohr'],new['gradientHaBohr'],rtol=0,atol=2.e-8)

    def test_rolled_back_initial_pair(self):
        g = compute.__globals__['_engine']('neo_geometry.py')['calculate'].__globals__
        original = g['_same_mp2_branch']
        failed = [True]
        def fail_once(*args):
            if failed:
                failed.pop()
                return False
            return original(*args)
        with patch.dict(g,_same_mp2_branch=fail_once):
            result = solve(hydride())
        audit = result['neoGeometry']
        self.assertEqual(audit['mp2Stencil']['restartedPairs'],1)
        self.assertNotIn('initialMetric',audit)
        self.assertLessEqual(result['maxGradientHaBohr'],3.e-5)

    def test_line_search_rejections(self):
        g = compute.__globals__['_engine']('neo_geometry.py')['calculate'].__globals__
        q = hydride('F','H',.985)
        q['atoms'].reverse()
        q['nuclei'][0]['atom'] = 1
        with patch.dict(g,_radial_inverse=lambda _:100.*np.eye(6)):
            result = solve(q)
        audit = result['neoGeometry']
        self.assertEqual(audit['initialMetric'],'radial')
        self.assertGreater(audit['rejectedEvaluations'],0)
        self.assertEqual(audit['displacedEvaluations'],2*len(audit['frames']))
        self.assertEqual(audit['evaluations'],3*len(audit['frames'])+audit['rejectedEvaluations'])
        self.assertLessEqual(result['maxGradientHaBohr'],3.e-5)
        self.assertEqual(check(q,result),'')


if __name__=='__main__':
    unittest.main()
