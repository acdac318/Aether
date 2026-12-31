"""Path selection, rejected proposals and real harmonic mass projections."""
from pathlib import Path
import copy
import os
import runpy
import sys
import unittest
from unittest.mock import Mock, patch

import numpy as np
import pyscf
from pyscf import gto, lib

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/'bridge/jobs.py'))
check = runpy.run_path(str(root/'bridge/study_checks.py'))['_molecular_result']
run = jobs['run']
start = [('O',(.12,0.,0.)), ('O',(-.05,.03,1.389)), ('H',(.04,.946,-.31)), ('H',(.891,-.124,1.72))]


def request():
    h,d = 1.007825032,2.014101778
    return dict(method='rhf',task='optfreq',basis='sto-3g',cores=1,memoryMB=768,
                charge=0,multiplicity=1,atoms=[dict(el=e,x=x,y=y,z=z) for e,(x,y,z) in start],
                pyscf=dict(convTol=1.e-11,maxCycle=100,optSteps=90,optGradientTol=1.e-6,
                           numericalHessian=False,masses=[0,0,h,h],massSets=[[0,0,d,d],[0,0,d,h]]))


class HydrideModes(unittest.TestCase):
    def test_graph_selection(self):
        def use(x):
            return jobs['_connected_hydride'](gto.M(atom=x,basis='sto-3g',verbose=0))
        self.assertTrue(use(start))
        self.assertTrue(use([(el,(z+.1,x-.3,y)) for el,(x,y,z) in reversed(start)]))
        for geom in ('N 0 0 0;N 1.49 .02 -.03;H -.29 1.0 .1;H -.38 -.48 .82;H 1.73 -.36 -.86;H 1.84 .92 .03',
                     'C 0 0 0;O 0 0 1.26;H .91 .01 -.56;H -.90 .03 -.54',
                     'O 0 0 0;H .96 0 0;O 4 0 0;H 4.96 0 0',
                     'O 0 0 0;H .95 0 0;O 0 1.44 0;H 0 1.49 0',
                     'O 0 0 0;H .95 0 0;O 0 1.7 0;H 0 1.9 .91'):
            self.assertFalse(use(geom),geom)

    def test_explicit_settings(self):
        class Captured(Exception):
            pass
        for opts, env in ((dict(guess='minao'),{}),(dict(numericalHessian=True),{}),
                          (dict(stability='internal'),{}),(dict(convTol=1.e-8),{}),
                          ({},dict(AETHER_RHF_CHART='off')),({},dict(AETHER_INTERNAL_OPT='off')),
                          ({},dict(AETHER_OPT_SPECTRUM='off')),({},dict(AETHER_OPT_METRIC='identity'))):
            q=request()
            q['pyscf'].update(opts)
            capture=Mock(side_effect=Captured)
            with self.subTest(opts=opts,env=env),patch.dict(os.environ,env),patch.dict(run.__globals__,optimize=capture):
                with self.assertRaises(Captured):
                    run(q,verbose=0)
                self.assertFalse(capture.call_args.kwargs['rhf_chart'])

    @unittest.skipUnless(sys.platform=='win32' and pyscf.__version__=='2.15.1','qualified RHF worker')
    def test_same_state_and_cartesian_fallback(self):
        with lib.with_omp_threads(1),patch.dict(os.environ,AETHER_RHF_CHART='auto',
                AETHER_INTERNAL_OPT='auto',AETHER_OPT_METRIC='auto',AETHER_OPT_SPECTRUM='auto'):
            with patch.dict(os.environ,AETHER_RHF_CHART='off'):
                old=run(request(),verbose=0)
            with patch.dict(run.__globals__,_hessian_branch=lambda mf:False):
                fallback=run(request(),verbose=0)
            self.assertEqual(old['trajectory'],fallback['trajectory'])
            r=run(request(),verbose=0)
            self.assertFalse(check(request(),r))
            a=r['execution']['optimization']
            self.assertEqual(a['coordinates'],'redundant-internal')
            self.assertGreaterEqual(a['minOccupiedOverlap'],.92)
            self.assertEqual(a['evaluations'],a['accepted']+a['rejected']+1)
            self.assertLess(a['evaluations'],old['execution']['optimization']['evaluations'])
            self.assertLessEqual(r['maxGradientHaBohr'],1.e-6)
            self.assertLess(abs(r['energy']-old['energy']),1.e-10)
            self.assertEqual(r['spinSquare'],0.)
            for x,y in zip([r,*r['massSeries']['variants']],[old,*old['massSeries']['variants']]):
                np.testing.assert_allclose(x['frequencies'],y['frequencies'],atol=.05,rtol=0)
                self.assertGreater(min(x['frequencies']),0.)


if __name__=='__main__':
    unittest.main()
