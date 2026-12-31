"""Validate exact two-k search gates without a periodic calculation."""
from pathlib import Path
from unittest.mock import patch
import copy,math,os,runpy,unittest

here=Path(__file__).resolve().parent
staged=(here/'axes_periodic_gradient.py').is_file()
root=here.parents[2] if staged else here.parent
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
deriv=runpy.run_path(str(here/'axes_periodic_gradient.py' if staged else root/'bridge/periodic_gradient.py'))
checks=runpy.run_path(str(here/'axes_study_checks.py' if staged else root/'bridge/study_checks.py'))


class FaceSearch(unittest.TestCase):
    @patch.dict(os.environ,AETHER_FACE_STEP='auto',AETHER_STRAIN_AXES='auto',
                AETHER_TWO_K_AXES='auto',AETHER_BLOCH_AXES='auto')
    def test_pair_witness_and_replay(self):
        for k in range(3):
            mesh=[2 if i==k else 1 for i in range(3)]
            xyz={c:2.04 if i!=k else 2.058 for i,c in enumerate('xyz')}
            q=dict(kind='periodicNEO',cores=1,sites=[2],symmetry='time-reversal',
                   gradient=True,fftMesh=[51]*3,memoryMB=1536,maxCycles=80,toleranceHa=1.e-10,
                   kineticLattice='overlap',exponents=[2,4,8,16,32,64,128],
                   bands=dict(atoms=[dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',**xyz)],
                       cell=[[0.,2.04,2.04],[2.04,0.,2.04],[2.04,2.04,0.]],mesh=mesh,
                       basis='gth-szv',precision=1.e-4),
                   optimization=dict(isotope='D',atoms=[2],maxSteps=22,tolerance=1.e-6,
                        trialIsotopeOnly=False,stressStep=.001))
            p,b=neo['validate'](copy.deepcopy(q))
            def pair_for(ids=[2],fast=False):
                return deriv['_face_pair'](p,b,ids,fast)
            pair=pair_for()
            self.assertEqual(pair,'xyz'.replace('xyz'[k],''))
            i='xyz'.index(pair[0])
            self.assertIsNone(pair_for([1]))
            self.assertIsNone(pair_for(fast=True))
            with patch.dict(os.environ,AETHER_FACE_STEP='off'):
                self.assertIsNone(pair_for())
            with patch.dict(p['optimization'],initialMetric='identity'):
                self.assertIsNone(pair_for())
            with patch.dict(b,mesh=[1,1,1]):
                self.assertIsNone(pair_for())
            off={pair[0]:math.nextafter(2.04,math.inf)}
            with patch.dict(p['bands']['atoms'][1],off):
                self.assertIsNone(pair_for())
            atoms=copy.deepcopy(b['atoms'])
            r=dict(fftMesh=p['fftMesh'],inequivalentK=2,mesh=mesh,aoEvaluation='reciprocal',
                   settings=copy.deepcopy(q),converged=True)
            keys=('clamped','H','D')
            for state in keys:
                v=[1.e-8]*3
                v[k]=2.e-8
                v[i]+=1.e-15
                r[state]=dict(gradientHaBohr=[[-x for x in v],v],metallic=False,gradientType='analytic',
                    translationResidualHaBohr=0.,gapEV=5.,energyHa=-5.,points=[
                    dict(k=[0.]*3),dict(k=[-.5 if j==k else 0. for j in range(3)])])
            def witness():
                return deriv['_face_witness'](p,b,atoms,r,pair)
            raw=witness()
            self.assertEqual(raw,{key:r[key]['gradientHaBohr'] for key in keys})
            with patch.dict(atoms[1],off):
                self.assertIsNone(witness())
            with patch.dict(r,converged=False):
                self.assertIsNone(witness())
            with patch.dict(r,inequivalentK=1):
                self.assertIsNone(witness())
            for key in keys:
                with patch.dict(r[key],metallic=True):
                    self.assertIsNone(witness())
                with patch.dict(r[key],gapEV=.1):
                    self.assertIsNone(witness())
                with patch.dict(r[key],gradientType='finite-difference'):
                    self.assertIsNone(witness())
                for site in (0,1):
                    for delta in (1.01e-12,math.nan):
                        altered=copy.deepcopy(raw[key])
                        altered[site][i]+=delta
                        with patch.dict(r[key],gradientHaBohr=altered):
                            self.assertIsNone(witness())
            first=dict(evaluation=1,axes=pair,gradientHaBohr=copy.deepcopy(raw))
            last=dict(evaluation=2,axes=pair,gradientHaBohr=copy.deepcopy(raw))
            def frame():
                return dict(atoms=copy.deepcopy(atoms),maxGradientHaBohr=2.e-8)
            r['geometry']=dict(faceSearch=[first,last],evaluations=[frame(),frame()],
                initial=copy.deepcopy(q['bands']['atoms']),isotope='D',movableAtoms=[2],
                initialMetric='identity',initialInverseScale=1.,targetHaBohr=1.e-6,geometrySolves=2)
            def replay():
                return checks['_face_search_history'](q,r)
            self.assertTrue(replay())
            with patch.dict(first,axes=pair[::-1]):
                self.assertFalse(replay())
            with patch.dict(first,evaluation=2):
                self.assertFalse(replay())
            with patch.dict(r['geometry']['evaluations'][0]['atoms'][1],off):
                self.assertFalse(replay())
            first['gradientHaBohr']['clamped'][0][i]+=1.01e-12
            self.assertFalse(replay())

    @patch.dict(os.environ,AETHER_FACE_STEP='auto',AETHER_STRAIN_AXES='auto',
                AETHER_TWO_K_AXES='auto',AETHER_BLOCH_AXES='auto')
    def test_search_keeps_raw_gradient_and_permanent_fallback(self):
        from types import SimpleNamespace
        q=dict(kind='periodicNEO',cores=1,sites=[2],symmetry='time-reversal',
               gradient=True,fftMesh=[51]*3,memoryMB=1536,maxCycles=80,toleranceHa=1.e-10,
               kineticLattice='overlap',exponents=[2,4,8,16,32,64,128],
               bands=dict(atoms=[dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',x=2.04,y=2.04,z=2.058)],
                   cell=[[0.,2.04,2.04],[2.04,0.,2.04],[2.04,2.04,0.]],mesh=[1,1,2],
                   basis='gth-szv',precision=1.e-4),
               optimization=dict(isotope='H',atoms=[2],maxSteps=3,tolerance=1.e-6,
                    trialIsotopeOnly=False,stressStep=.001))
        p,b=neo['validate'](copy.deepcopy(q))
        original=[.001,.001+1.e-14,.0005]
        seen=[]
        def solve(job,trial,start):
            seen.append(copy.deepcopy(trial['atoms']))
            r=dict(fftMesh=[51]*3,inequivalentK=2,mesh=[1,1,2],aoEvaluation='reciprocal',
                   warnings=[],converged=True)
            for k in ('clamped','H','D'):
                v=original.copy()
                if k=='D' and len(seen)==2:
                    v[0]+=.0001
                r[k]=dict(gradientHaBohr=[[-x for x in v],v],metallic=False,gradientType='analytic',
                    translationResidualHaBohr=0.,gapEV=5.,energyHa=-5.,points=[
                    dict(k=[0.]*3),dict(k=[0.,0.,-.5])])
            return r
        def walk(eval_at,x,**kw):
            for index in (0,1,2):
                v=x.copy()
                v[2]+=.01*index
                _,g=eval_at(v)
                self.assertEqual(g.tolist(),[original[1],*original[1:]] if index==0 else original)
                self.assertEqual(max(abs(g)),max(original))
                self.assertEqual([seen[-1][1][c] for c in 'xyz'],v.tolist())
            return SimpleNamespace(nit=2,nfev=3,x=v,message='mock')
        with patch('scipy.optimize.minimize',walk):
            r=deriv['optimize'](p,b,solve,1.)
        self.assertFalse(r['geometry']['converged'])
        self.assertEqual(len(r['geometry']['faceSearch']),1)
        self.assertEqual(r['geometry']['faceSearch'][0]['gradientHaBohr']['H'][1],original)
        self.assertEqual(r['H']['gradientHaBohr'][1],original)
        self.assertEqual([row['maxGradientHaBohr'] for row in r['geometry']['evaluations']],[max(original)]*3)


if __name__=='__main__':unittest.main()
