"""Numerical NEO-MP2 derivatives must use matched pairs and an untouched centre."""
from pathlib import Path
import copy
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__


bridge=Path(__file__).resolve().parents[1]/'bridge'
compute=runpy.run_path(str(bridge/'theory.py'))['calculate']
check=runpy.run_path(str(bridge/'study_checks.py'))['rejection']
settings={name:'1' for name in ('AETHER_JOINT_NEO','AETHER_NEO_JOINT_GEOMETRY','AETHER_NEO_MP2_STENCIL')}
spec=dict(kind='NEO-MP2',gradient=True,basis='sto-3g',
          atoms=[dict(el='Li',x=0,y=0,z=0),dict(el='H',x=0,y=0,z=1.63)],
          nuclei=[dict(atom=2,isotope='D')])


def solve(q,enabled=True):
    with patch.dict(os.environ,dict(settings,AETHER_NEO_MP2_STENCIL='1' if enabled else 'off')):
        return compute(copy.deepcopy(q),advanced=True)


@unittest.skipUnless(__version__=='2.15.1','Verified joint displacement predictor')
class MatchedMP2(unittest.TestCase):
    def test_centre_and_derivative(self):
        for isotope in ('H','D'):
            request=dict(spec,nuclei=[dict(atom=2,isotope=isotope)])
            old,new=solve(request,False),solve(request)
            self.assertNotIn('mp2Stencil',old['neoGeometry'])
            self.assertEqual(new['neoGeometry']['mp2Stencil'],dict(verifiedPairs=1,restartedPairs=0))
            self.assertEqual(old['reference'],new['reference'])
            self.assertEqual(old['mp2'],new['mp2'])
            self.assertEqual(check(request,new),'')
            np.testing.assert_allclose(new['gradientHaBohr'],old['gradientHaBohr'],atol=2.e-8,rtol=0)

    def test_discard_both_sides(self):
        old=solve(spec,False)
        geom=compute.__globals__['_engine']('neo_geometry.py')
        scope=geom['calculate'].__globals__
        with patch.dict(scope,_same_mp2_branch=unittest.mock.Mock(side_effect=[True,False])):
            r=solve(spec)
        self.assertEqual(r['gradientHaBohr'],old['gradientHaBohr'])
        self.assertEqual(r['neoGeometry']['mp2Stencil'],dict(verifiedPairs=0,restartedPairs=1))
        self.assertEqual(r['neoGeometry']['displacedEvaluations'],4)
        self.assertEqual(r['neoGeometry']['evaluations'],5)
        self.assertEqual(check(spec,r),'')

    def test_failed_denominator_and_normal_failure(self):
        mod=compute.__globals__['_engine']('neo_geometry.py')['calculate'].__globals__['neo']
        original=mod['calculate']
        def trial(*args,**kw):
            if kw.get('state',{}).get('_mp2_trial'):
                raise ValueError('ill-conditioned trial')
            return original(*args,**kw)
        with patch.dict(mod,calculate=trial):
            r=solve(spec)
            self.assertEqual(r['neoGeometry']['mp2Stencil']['restartedPairs'],1)
            self.assertEqual(r['gradientHaBohr'],solve(spec,False)['gradientHaBohr'])
        with patch.dict(mod,calculate=unittest.mock.Mock(side_effect=ValueError('ordinary failure'))):
            with self.assertRaisesRegex(ValueError,'ordinary failure'):
                solve(spec)

    def test_unsupported_and_small_gap(self):
        geom=compute.__globals__['_engine']('neo_geometry.py')
        accept=geom['_mp2_stencil']
        from pyscf import gto
        mol=gto.M(atom='Li 0 0 0; H 0 0 1.63',basis='sto-3g',verbose=0)
        with patch.dict(os.environ,settings):
            self.assertFalse(accept(mol,spec,dict(mp2=dict(minGapHa=.009))))
            for extra in (dict(kind='NEO-CCSD'),dict(maxCycle=10),dict(basis='cc-pvdz'),dict(optimize=True)):
                self.assertFalse(accept(mol,dict(spec,**extra),dict(mp2=dict(minGapHa=.2))))


if __name__=='__main__':
    unittest.main()
