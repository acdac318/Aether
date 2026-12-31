"""AO-span upper bound, rejected-step isolation and oxygenated UHF jobs."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
import scipy

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/'bridge/jobs.py'))
opt = runpy.run_path(str(root/'bridge/internal_opt.py'))


class OverlapBound(unittest.TestCase):
    def test_projection_dominates_trial_subspaces(self):
        rng = np.random.default_rng(272)
        for n in (8,26,33):
            # AO columns share an ambient space. Occupied columns must be
            # orthonormal in the metric of their own centres.
            B = rng.normal(size=(3*n,n))
            A = B + .25*rng.normal(size=B.shape)
            cross = A.T@B
            left, actual = [], []
            for k in (n//2, n//2-1):
                U = np.linalg.inv(np.linalg.cholesky(A.T@A).T)
                V = np.linalg.inv(np.linalg.cholesky(B.T@B).T)
                L = U@np.linalg.qr(rng.normal(size=(n,k)))[0]
                R = V@np.linalg.qr(rng.normal(size=(n,k)))[0]
                left.append(L)
                actual.append(np.linalg.svd(L.T@cross@R,compute_uv=False)[-1])
            upper = jobs['_occupied_overlap_bound'](left,cross,B.T@B)
            self.assertGreaterEqual(upper+2e-13,min(actual))
            Q = np.linalg.qr(B)[0]
            limit = min(np.linalg.svd(C.T@A.T@Q,compute_uv=False)[-1] for C in left)
            self.assertAlmostEqual(limit,upper,places=12)

    def test_rank_loss_runs_the_full_solver(self):
        upper = jobs['_occupied_overlap_bound']
        I = np.eye(4)
        L = [I[:,:2], I[:,:1]]
        self.assertIsNone(upper(L,I,np.diag([1.,1.,1.,1.e-9])))
        self.assertIsNone(upper(L,I*np.nan,I))
        self.assertEqual(upper(L,I,I),1.)
        self.assertAlmostEqual(upper(L,.85*I,I),.85)

    def test_screened_points_never_reach_energy_or_gradient(self):
        calls, notes, proposed = [], [], []
        x = np.array([[0.,0.,0.],[1.48,0.,0.]])
        def fun(y):
            calls.append(y.copy())
            r = y[1]-y[0]
            return .5*(r@r), np.array([-r,r])
        def reject(y):
            proposed.append(y.copy())
            return False
        y,e,g,trace,ok = opt['minimise']('HH',x,fun,trial_feasible=reject,
                                        callback=lambda z,*args: notes.append(z.copy()))
        self.assertFalse(ok)
        self.assertGreater(len(proposed),1)
        self.assertEqual((len(calls),len(trace),len(notes)),(1,1,1))
        np.testing.assert_array_equal(y,x)
        self.assertLess(np.linalg.norm(proposed[1]-x), np.linalg.norm(proposed[0]-x))


def molecule(rows):
    return dict(task='opt',method='uhf',basis='6-31g',charge=0,multiplicity=2,cores=1,
                memoryMB=768,atoms=[dict(el=el,x=x,y=y,z=z) for el,x,y,z in rows],
                pyscf=dict(convTol=1e-11,optGradientTol=1.e-5,maxCycle=100,optSteps=70))


@unittest.skipUnless(sys.platform=='win32' and pyscf.__version__=='2.15.1'
                     and np.lib.NumpyVersion(scipy.__version__) >= '1.12.0', 'Windows UHF optimizer')
class OxygenatedRadicals(unittest.TestCase):
    def setUp(self):
        env=patch.dict(os.environ,AETHER_UHF_HYDRIDE='auto',AETHER_UHF_OXYGENATED='auto',
                       AETHER_UHF_OVERLAP_BOUND='auto',AETHER_UHF_OPT='auto',AETHER_SMALL_IP='auto',
                       AETHER_OPT_METRIC='auto',AETHER_INTERNAL_OPT='auto',AETHER_HF_GRADIENT='auto')
        env.start()
        self.addCleanup(env.stop)
        self.q=molecule([('C',-.03,.01,.01),('O',1.43,.03,.01),('O',1.93,.99,.74),
                         ('H',-.33,1.,.05),('H',-.33,-.55,.92),('H',-.37,-.44,-.90)])

    def test_connectivity_and_resources(self):
        class Inspect(Exception):
            pass
        def dispatched(q):
            status=[]
            def capture(mol,solve,steps,assets,corr,audit,**kw):
                status.append(bool(kw['internal'] and audit.get('uhfBranch',{}).get('hydrideChart')))
                raise Inspect
            with patch.dict(jobs['run'].__globals__,optimize=capture), self.assertRaises(Inspect):
                jobs['run'](q,verbose=0)
            return status==[True]
        q=self.q
        self.assertTrue(dispatched(q))
        self.assertTrue(dispatched(dict(q,atoms=q['atoms'][::-1])))
        self.assertTrue(dispatched(dict(q,memoryMB=380)))
        self.assertFalse(dispatched(dict(q,memoryMB=379)))
        self.assertFalse(dispatched(dict(q,pyscf=dict(q['pyscf'],guess='minao'))))
        # Same formula but a terminal OH. No methyl radical shortcut.
        self.assertFalse(dispatched(dict(q,atoms=q['atoms'][:-1]+[dict(el='H',x=2.84,y=1.19,z=.72)])))
        with patch.dict(os.environ,AETHER_UHF_OXYGENATED='off'):
            self.assertFalse(dispatched(q))

    def test_real_methylperoxy(self):
        fast=jobs['run'](self.q,verbose=0)
        with patch.dict(os.environ,AETHER_UHF_OVERLAP_BOUND='off'):
            ref=jobs['run'](self.q,verbose=0)
        for key in ('trajectory','energy','spinSquare','maxGradientHaBohr','charges','spinPopulations'):
            self.assertEqual(fast[key],ref[key])
        ex=fast['execution']
        info=ex['optimization']
        skipped=info['screenedProposals']
        self.assertGreater(skipped,0)
        self.assertEqual(ex['scfCalls']+skipped,ref['execution']['scfCalls'])
        self.assertEqual(info['evaluations'],len(fast['trajectory'])+info['rejected'])
        self.assertEqual(ex['positiveUHFTrials'],ex['scfCalls'])
        self.assertGreaterEqual(ex['uhfBranch']['minOccupiedOverlap'],.92)
        self.assertLessEqual(ex['hydrideStationarity']['endpointResidual'],1.e-9)
        self.assertLessEqual(fast['maxGradientHaBohr'],1.e-5)
