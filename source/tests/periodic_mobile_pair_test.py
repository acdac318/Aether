"""Centre and relative motion of the same periodic H pair."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import scipy

fixture=runpy.run_path(str(Path(__file__).with_name('periodic_pair_axis_test.py')))
grad,neo,checks=(fixture[k] for k in ('grad','neo','checks'))
bohr=neo['BOHR_A']
metric=grad['_mobile_pair_metric']
old_scipy=np.lib.NumpyVersion(scipy.__version__)<'1.12.0'


def coords(b):
    return np.array([[a[k] for k in 'xyz'] for a in b['atoms']])/bohr


class MobilePair(unittest.TestCase):
    def test_channels(self):
        axis=np.array([0.,0.,1.7])
        g=np.array([.004,.002,-.02,.003,.002,.024])
        m,r=metric(axis,g)
        np.testing.assert_array_equal(m,m.T)
        self.assertGreater(np.linalg.eigvalsh(m).min(),0.)
        self.assertLessEqual(np.linalg.norm(m@g),.25+1e-14)
        for i,u in enumerate(np.eye(3)):
            v=np.r_[u,u]
            np.testing.assert_allclose(m@v,r['initialCentreScale']*v,rtol=1e-14)
            v=np.r_[u,-u]
            k='initialInverseScale' if i==2 else 'initialTransverseScale'
            np.testing.assert_allclose(m@v,r[k]*v,rtol=1e-14)
        R=np.array([[1.,0.,0.],[0.,.8,.6],[0.,-.6,.8]])
        P=np.kron([[0.,1.],[1.,0.]],R)
        n,_=metric(-R@axis,P@g)
        np.testing.assert_allclose(P@m@P.T,n,rtol=0,atol=2.e-14)
        for bad in (np.r_[g[:3],g[:3]],np.r_[g[:3],-g[:3]],np.ones(6),
                    np.full(6,np.nan),np.r_[g[:3],np.array([-.04,0.,.1])]):
            self.assertIsNone(metric(axis,bad))

    @unittest.skipIf(old_scipy,'SciPy hess_inv0')
    def test_centre_rejections_and_guards(self):
        q=fixture['cell']()
        q['optimization'].update(atoms=[2,1],maxSteps=35)
        def simulate(gap=4.,switch='auto',**changes):
            p,b=neo['validate'](dict(q,optimization=dict(q['optimization'],**changes)))
            start=coords(b)
            calls=[]
            def solve(job,bs,t):
                x=coords(bs)
                calls.append(x)
                u=x[:2]-start[:2]-np.array([[.003,.001,.014],[.001,.002,-.014]])
                v=u*np.array([.77,1.1,1.2])
                forces=np.vstack((v,-v))
                st=dict(trace=[{}],energyHa=float((v*u).sum()/2),
                        gradientHaBohr=forces.tolist(),gradientType='analytic',
                        translationResidualHaBohr=0.,gapEV=gap,metallic=False)
                return dict(converged=True,H=st,D=st,clamped=st,aoEvaluation='reciprocal',
                            mesh=bs['mesh'],fftMesh=p['fftMesh'],warnings=[])
            with patch.dict(os.environ,AETHER_BOND_METRIC=switch):
                r=grad['optimize'](p,b,solve,bohr)['geometry']
            self.assertTrue(r['converged'])
            self.assertEqual(r['steps']+1+r['rejectedTrials'],len(calls))
            self.assertEqual(r['geometrySolves'],len(calls))
            self.assertEqual(r['scfCycles'],dict.fromkeys(('H','D','clamped'),len(calls)))
            np.testing.assert_array_equal(calls[0][2:],calls[-1][2:])
            np.testing.assert_allclose(calls[-1][:2]-start[:2],[[.003,.001,.014],[.001,.002,-.014]],
                                       rtol=0,atol=1.4e-6)
            return r
        r=simulate()
        self.assertEqual(r['initialMetric'],'mobile-pair')
        self.assertEqual(r['initialBondPartners'],[1,2])
        self.assertGreater(r['rejectedTrials'],0)
        for opts in (dict(gap=1.),dict(switch='off'),dict(initialMetric='identity')):
            self.assertEqual(simulate(**opts)['initialMetric'],'identity')

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT') and not old_scipy,'Periodic NEO gradients')
    def test_wrapped_reversed_and_audit(self):
        q=fixture['cell']()
        q['optimization'].update(atoms=[2,1],maxSteps=40)
        q['bands']['atoms'][0]['z']+=q['bands']['cell'][2][2]
        with patch.dict(os.environ,AETHER_BOND_METRIC='auto'):
            r=neo['calculate'](q)
        g=r['geometry']
        self.assertEqual(g['initialMetric'],'mobile-pair')
        self.assertEqual(g['initialBondPartners'],[1,2])
        self.assertFalse(checks['rejection'](q,r))
        for bad in (dict(initialMetric='pair-axes'),dict(initialBondPartners=[2,1]),
                    dict(initialTransverseScales=[1,2]),dict(initialCentreScale=True),
                    dict(initialCentreScale=3.),dict(initialInverseScale=.81),
                    dict(initialTransverseScale=float('nan')),dict(initialBondPartner=3),
                    dict(rejectedTrials=g['rejectedTrials']+1),dict(movableAtoms=[1,2])):
            self.assertTrue(checks['rejection'](q,dict(r,geometry=dict(g,**bad))))
        bad=copy.deepcopy(r)
        del bad['geometry']['initialCentreScale']
        self.assertTrue(checks['rejection'](q,bad))
        for i in (0,1):
            bad=copy.deepcopy(r)
            bad['D']['gradientHaBohr'][i][1]=.003
            self.assertTrue(checks['rejection'](q,bad))


if __name__=='__main__':
    unittest.main()
