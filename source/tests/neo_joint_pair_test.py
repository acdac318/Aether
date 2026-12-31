"""Packing and two-root solver checks for mixed-site joint predictors."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from scipy.linalg import eigh

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/multicomponent.py'))
Pair=neo['_PairProduct']
plan=neo['_joint_pair_plan']


class JointPairTests(unittest.TestCase):
    def setUp(self):
        self.rng=np.random.default_rng(865)
        enabled=patch.dict(os.environ,AETHER_NEO_JOINT_PACK='1')
        enabled.start()
        self.addCleanup(enabled.stop)

    def product(self,n,m):
        return Pair(self.rng.normal(size=(n*(n+1)//2,m*(m+1)//2)),n,m)

    def test_non_symmetric_and_changed_trial_matrices(self):
        for sizes in ((3,4),(4,3,5),(3,4,4,3)):
            n=7
            ps=[dict(eri=self.product(n,m),h=self.rng.normal(size=(m,m))) for m in sizes]
            nn={(i,j):self.product(sizes[i],sizes[j]) for j in range(len(ps)-1,0,-1) for i in range(j)}
            fields=plan(ps,nn,n)
            self.assertIsNotNone(fields)
            core=self.rng.normal(size=(n,n))
            for _ in range(3):
                de=self.rng.normal(size=(n,n))
                dp=[self.rng.normal(size=(m,m)) for m in sizes]
                h=core-sum(neo['left'](p['eri'],d) for p,d in zip(ps,dp))
                fp=neo['_nuclear_fields'](ps,nn,de,dp)
                with patch.object(Pair,'_pack',side_effect=Pair._pack) as pack:
                    actual,sites=fields(core,de,dp)
                    self.assertEqual(pack.call_count,len(ps)+1)
                np.testing.assert_array_equal(actual,h)
                for a,b in zip(sites,fp):
                    np.testing.assert_array_equal(a,b)

    def test_layout_guards(self):
        ps=[dict(eri=self.product(5,3)),dict(eri=self.product(5,4))]
        nn={(0,1):self.product(3,4)}
        with patch.dict(os.environ,AETHER_NEO_JOINT_PACK='off'):
            self.assertIsNone(plan(ps,nn,5))
        self.assertIsNone(plan(ps[:1],{},5))
        self.assertIsNone(plan(ps,nn,41))
        self.assertIsNone(plan(ps,{(0,1):self.product(4,3)},5))
        self.assertIsNone(plan(ps,{(0,1):np.zeros((3,3,4,4))},5))
        self.assertIsNone(plan([ps[0],dict(eri=None)],nn,5))

    def test_two_root_solver_no_mutation_and_recovery(self):
        build=neo['_joint_lowest_two']
        self.assertIsNone(build([dict(s=np.eye(4))]))
        self.assertIsNone(build([dict(s=np.eye(23,dtype=np.float32))]))
        s=np.diag(np.linspace(.5,2.,23))
        ps=[dict(s=s)]*2
        solve=build(ps)
        if solve is None:
            self.skipTest('No scipy LAPACK gvx workspace query')
        for order in ('C','F','C'):
            x=self.rng.normal(size=s.shape)
            a=np.array(x+x.T,order=order)
            previous=(a.copy(),s.copy())
            w,v=solve(a,s)
            ref=eigh(a,s,subset_by_index=[0,1])
            np.testing.assert_array_equal(w,ref[0])
            np.testing.assert_array_equal(v,ref[1])
            np.testing.assert_array_equal(a,previous[0])
            np.testing.assert_array_equal(s,previous[1])
        with self.assertRaises(ValueError):
            solve(a*np.nan,s)
        with patch('scipy.linalg.lapack.dsygvx',return_value=(None,None,0,None,1)) as bad:
            solve=build(ps)
            for _ in range(2):
                np.testing.assert_array_equal(solve(a,s)[0],ref[0])
            self.assertEqual(bad.call_count,1)

    def test_hod_complete_force(self):
        from pyscf import __version__
        if __version__!='2.15.1':
            self.skipTest('joint predictor guard')
        calculate=runpy.run_path(str(root/'bridge/theory.py'))['calculate']
        def one(mode):
            with patch.dict(os.environ,AETHER_NEO_JOINT_PACK=mode,AETHER_JOINT_NEO='1',
                            AETHER_PACKED_MIXED='1',AETHER_NEO_GRADIENT='1'):
                return calculate(dict(kind='NEO-HF',basis='sto-3g',charge=0,cores=1,memoryMB=768,
                        atoms=[dict(el='O',x=0.,y=0.,z=0.),dict(el='H',x=.04,y=.768,z=.586),
                               dict(el='H',x=-.02,y=-.77,z=.592)],
                        nuclei=[dict(atom=2,isotope='H'),dict(atom=3,isotope='D')],
                        gradient=True),advanced=True)
        ref,fast=one('off'),one('1')
        self.assertTrue(fast['converged'])
        self.assertEqual(fast['trace'][-1]['stage'],'full-verification')
        for key in ('trace','energyHa','gradientHaBohr','nuclei','components'):
            self.assertEqual(fast[key],ref[key],key)


if __name__=='__main__':
    unittest.main()
