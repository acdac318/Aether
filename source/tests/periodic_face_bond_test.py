"""Two-k inverse-curvature proposals on analytic coupled Cartesian wells."""
from pathlib import Path
from unittest.mock import patch
import copy,os,runpy,unittest

import numpy as np

here=Path(__file__).resolve().parent
staged=(here/'axes_periodic_gradient.py').is_file()
root=here.parents[2] if staged else here.parent
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
deriv=runpy.run_path(str(here/'axes_periodic_gradient.py' if staged else root/'bridge/periodic_gradient.py'))
checks=runpy.run_path(str(here/'axes_study_checks.py' if staged else root/'bridge/study_checks.py'))
bohr=neo['BOHR_A']


class FaceBond(unittest.TestCase):
    @patch.dict(os.environ,AETHER_FACE_STEP='auto',AETHER_STRAIN_AXES='auto',
                AETHER_TWO_K_AXES='auto',AETHER_BLOCH_AXES='auto',AETHER_NEO_SECANT='auto',
                AETHER_FACE_BOND='auto',AETHER_BLOCH_BOND='auto',AETHER_BOND_METRIC='auto')
    def test_initial_metric_and_fallback(self):
        import scipy
        from scipy.optimize import minimize
        if np.lib.NumpyVersion(scipy.__version__)<'1.12.0':
            self.skipTest('Initial inverse Hessian requires SciPy 1.12')
        def replay(q,r):
            fn=checks['_face_search_history']
            libs={'periodic_gradient':deriv,'bands':neo['bands']}
            with patch.dict(fn.__globals__,_library=libs.__getitem__):
                return fn(q,r)
        def run(k,move,isotope,control=''):
            mesh=[2 if i==k else 1 for i in range(3)]
            xyz={c:2.04 if i!=k else 2.04+move for i,c in enumerate('xyz')}
            q=dict(kind='periodicNEO',cores=1,sites=[2],symmetry='time-reversal',
                   gradient=True,fftMesh=[51]*3,memoryMB=1536,maxCycles=80,toleranceHa=1.e-10,
                   kineticLattice='overlap',exponents=[2,4,8,16,32,64,128],
                   bands=dict(atoms=[dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',**xyz)],
                       cell=[[0.,2.04,2.04],[2.04,0.,2.04],[2.04,2.04,0.]],mesh=mesh,
                       basis='gth-szv',precision=1.e-4),
                   optimization=dict(isotope=isotope,atoms=[2],maxSteps=22,tolerance=1.e-6,
                        trialIsotopeOnly=False,stressStep=.001))
            if control=='identity':
                q['optimization']['initialMetric']='identity'
            p,b=neo['validate'](copy.deepcopy(q))
            def solve(job,trial,start):
                x=np.array([trial['atoms'][1][c] for c in 'xyz'])
                dx=(x-2.04)/bohr
                r=dict(fftMesh=p['fftMesh'],inequivalentK=2,mesh=mesh,aoEvaluation='reciprocal',
                       settings=copy.deepcopy(job),converged=True,warnings=[])
                for index,state in enumerate(('clamped','H','D')):
                    K=(.04+.001*index)*np.eye(3)
                    for i in range(3):
                        if i!=k:
                            K[i,k]=K[k,i]=-.012
                    v=K@dx
                    if control=='badD' and state=='D':
                        v[(k+1)%3]+=1.e-9
                    r[state]=dict(gradientHaBohr=[(-v).tolist(),v.tolist()],metallic=False,gradientType='analytic',
                        translationResidualHaBohr=0.,gapEV=5.,energyHa=float(-5.+.5*dx@v),points=[
                        dict(k=[0.]*3),dict(k=[-.5 if j==k else 0. for j in range(3)])])
                return r
            metrics=[]
            def spy(*args,**kwargs):
                metrics.append(kwargs['options'].get('hess_inv0'))
                return minimize(*args,**kwargs)
            fn=deriv['optimize']
            with patch.dict(fn.__globals__,_cell_stress=lambda *a,**kw:{}),patch('scipy.optimize.minimize',spy):
                r=fn(p,b,solve,bohr)
            return q,r,metrics
        for k in range(3):
            for iso in ('H','D'):
                q,r,metrics=run(k,.018,iso)
                g=r['geometry']
                self.assertTrue(g['converged'])
                self.assertEqual(g['initialScaleSubspace'],'bond-secant')
                self.assertEqual(g['steps'],1)
                self.assertEqual(g['geometrySolves'],2)
                self.assertEqual(g['rejectedTrials'],0)
                self.assertLess(g['evaluations'][-1]['maxGradientHaBohr'],1.e-12)
                self.assertEqual(len(metrics),1)
                self.assertTrue(np.all(np.linalg.eigvalsh(metrics[0])>0.))
                self.assertTrue(replay(q,r))
                for field,value in (('initialInverseScale',0.),('initialScaleSubspace','relative'),
                                    ('rejectedTrials',1),('steps',2),('measuredInverseScale',5.)):
                    with patch.dict(g,{field:value}):
                        self.assertFalse(replay(q,r))
                with patch.dict(g['evaluations'][-1],energyHa=-4.99):
                    self.assertFalse(replay(q,r))
        for label,step in (('badD',.018),('identity',.018),('too-far',.08),('disable',.018)):
            with patch.dict(os.environ,AETHER_FACE_BOND='off' if label=='disable' else 'auto'):
                q,r,metrics=run(2,step,'H',label)
            self.assertIsNone(metrics[0])
            self.assertEqual(r['geometry']['initialMetric'],'identity')
            self.assertNotIn('initialScaleSubspace',r['geometry'])
            self.assertTrue(r['geometry']['converged'])


if __name__=='__main__':unittest.main()
