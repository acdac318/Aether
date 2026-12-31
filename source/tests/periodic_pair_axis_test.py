"""Check the initial inverse on disjoint molecular pairs and replay a real cell."""
import copy
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import scipy

root=Path(__file__).resolve().parents[1]
grad=runpy.run_path(str(root/'bridge/periodic_gradient.py'))
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
checks=runpy.run_path(str(root/'bridge/study_checks.py'))
axis=grad['_hydrogen_axis']
inverse=grad['_axis_inverse']


def cell():
    atoms=[dict(el='H',x=x,y=y,z=z) for x,y,z in
           ((.21,.28,.22),(.21,.28,1.14),(1.64,1.75,1.76),(1.66,1.75,2.53))]
    return dict(kind='periodicNEO',gradient=True,sites=[1,2,3,4],maxCycles=80,cores=1,
                bands=dict(atoms=atoms,mesh=[1]*3,cell=(np.eye(3)*3.08).tolist(),
                           basis='gth-szv',precision=1.e-4),
                exponents=[2,6,16,42,100],fftMesh=[49]*3,toleranceHa=1.e-9,memoryMB=1536,
                optimization=dict(isotope='D',atoms=[2],tolerance=1.e-6))


class PairAxis(unittest.TestCase):
    def setUp(self):
        self.lat=np.array([[6.,.1,0.],[0.,6.,.2],[.1,0.,6.]])
        self.pos=np.array([[0.,0.,0.],[.04,.06,1.7],[3.,3.,3.],[3.,3.,4.5]])

    def test_geometry_covariance_and_step(self):
        j,v=axis(self.pos,self.lat,1)
        self.assertEqual(j,0)
        g=np.array([.004,.007,.02])
        m,along,across=inverse(v,g)
        np.testing.assert_allclose(m,m.T,rtol=0,atol=0)
        np.testing.assert_allclose(np.linalg.eigvalsh(m),[along,across,across],atol=1.e-13)
        np.testing.assert_allclose(m@v,along*v,atol=1.e-13)
        self.assertLessEqual(np.linalg.norm(m@g),.25+1.e-14)
        rot=np.array([[.8,-.6,0],[.6,.8,0],[0,0,1.]])
        permuted=(self.pos[[2,1,3,0]]+.23)@rot
        permuted[1]+=2*self.lat[1]@rot
        k,w=axis(permuted,self.lat@rot,1)
        self.assertEqual(k,3)
        np.testing.assert_allclose(w,v@rot,atol=1.e-14)
        np.testing.assert_allclose(inverse(w,g@rot)[0],rot.T@m@rot,atol=2.e-13)

    def test_ambiguous_geometry_and_steps(self):
        self.assertIsNone(axis(self.pos,self.lat*.73,1))
        for point in ((0,0,1.),(0,0,2.2),(np.nan,0,1.6)):
            a=self.pos.copy()
            a[1]=point
            self.assertIsNone(axis(a,self.lat,1))
        a=self.pos.copy()
        a[2]=[1.7,0,0]
        self.assertIsNone(axis(a,self.lat,1))
        for g in (np.zeros(3),np.ones(3),np.full(3,np.nan)):
            self.assertIsNone(inverse(self.pos[1],g))

    @unittest.skipIf(np.lib.NumpyVersion(scipy.__version__)<'1.12.0','SciPy hess_inv0')
    def test_moving_one_site_and_fallback(self):
        def simulate(mode=None,gap=4.,switch='auto'):
            q=cell()
            if mode:q['optimization']['initialMetric']=mode
            p,b=neo['validate'](q)
            seen=[]
            def solve(job,bs,start):
                xyz=np.array([[a[k] for k in 'xyz'] for a in bs['atoms']])/neo['BOHR_A']
                seen.append(xyz)
                delta=xyz[1]-xyz[0]-np.array([.1,-.12,1.64])
                g=delta*np.array([.026,.026,.45])
                force=np.zeros_like(xyz)
                force[0],force[1]=-g,g
                state=dict(energyHa=float(.5*g@delta),trace=[{}],gradientType='analytic',
                           gradientHaBohr=force.tolist(),translationResidualHaBohr=0.,
                           gapEV=gap,metallic=False)
                return dict(converged=True,clamped=state,H=state,D=state,aoEvaluation='reciprocal',
                            mesh=bs['mesh'],fftMesh=p['fftMesh'],warnings=[])
            with patch.dict(os.environ,AETHER_BOND_METRIC=switch):
                g=grad['optimize'](p,b,solve,neo['BOHR_A'])['geometry']
            self.assertTrue(g['converged'])
            self.assertEqual(g['geometrySolves'],len(seen))
            self.assertEqual(g['steps']+1+g['rejectedTrials'],len(seen))
            self.assertEqual(g['scfCycles']['D'],len(seen))
            self.assertFalse(np.array_equal(seen[0],seen[1]))
            np.testing.assert_allclose(seen[-1][1]-seen[-1][0],[.1,-.12,1.64],atol=4e-5)
            return g
        self.assertEqual(simulate()['initialMetric'],'pair-axis')
        for g in (simulate('identity'),simulate(gap=1.),simulate(switch='off')):
            self.assertEqual(g['initialMetric'],'identity')

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT') and
                         np.lib.NumpyVersion(scipy.__version__)>='1.12.0','Periodic NEO gradients')
    def test_replay(self):
        q=cell()
        with patch.dict(os.environ,AETHER_BOND_METRIC='auto'):
            r=neo['calculate'](q)
        g=r['geometry']
        self.assertTrue(g['converged'])
        self.assertEqual(g['initialBondPartner'],1)
        self.assertFalse(checks['rejection'](q,r))
        cold=copy.deepcopy(q)
        cold.update(optimization=None,toleranceHa=1.e-11,gammaKernel='reference',
                    aoMode='reciprocal',radialMode='dense')
        cold['bands']['atoms']=g['evaluations'][-1]['atoms']
        ref=neo['calculate'](cold)
        for key in ('clamped','H','D'):
            self.assertLess(abs(ref[key]['energyHa']-r[key]['energyHa']),1.e-10)
            np.testing.assert_allclose(ref[key]['gradientHaBohr'],r[key]['gradientHaBohr'],
                                       atol=1.e-8,rtol=0)
        for change in (dict(initialBondPartner=2),dict(initialTransverseScale=0.),dict(isotope='H')):
            self.assertTrue(checks['rejection'](q,dict(r,geometry=dict(g,**change))))
        bad=copy.deepcopy(r)
        bad['D']['gradientHaBohr'][1][0]=1.e-3
        self.assertTrue(checks['rejection'](q,bad))


if __name__=='__main__':
    unittest.main()
