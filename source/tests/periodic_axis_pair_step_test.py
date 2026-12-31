"""Exact coordinate swaps only, with separate all-state force evidence."""
from pathlib import Path
import os,runpy,unittest,copy,math
from unittest.mock import patch
here=Path(__file__).resolve().parent
staged=(here/'axes_periodic_gradient.py').is_file()
root=here.parents[3] if staged else here.parent
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
deriv=runpy.run_path(str(here/'axes_periodic_gradient.py' if staged else root/'bridge/periodic_gradient.py'))
checks=runpy.run_path(str(here/'axes_study_checks.py' if staged else root/'bridge/study_checks.py'))


def job(pair):
    xyz={c:2.058 if c in pair else 2.031 for c in 'xyz'}
    return dict(kind='periodicNEO',cores=1,sites=[2],symmetry='time-reversal',
            gradient=True,fftMesh=[51]*3,memoryMB=1536,maxCycles=80,toleranceHa=1.e-10,
            kineticLattice='overlap',exponents=[2,4,8,16,32,64,128],
            bands=dict(atoms=[dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',**xyz)],
                       cell=[[0.,2.04,2.04],[2.04,0.,2.04],[2.04,2.04,0.]],mesh=[1]*3,
                       basis='gth-szv',precision=1.e-4),
            optimization=dict(isotope='H',atoms=[2],maxSteps=22,tolerance=1.e-6,
                              trialIsotopeOnly=False,stressStep=.001))


class ExactAxisPair(unittest.TestCase):
    @patch.dict(os.environ,AETHER_AXIS_STEP='auto',AETHER_STRAIN_AXES='auto',
                AETHER_OVERLAP_AXES='auto',AETHER_AXIS_PAIR_STEP='auto')
    def test_all_pairs(self):
        for pair in ('xy','xz','yz'):
            p,b=neo['validate'](job(pair))
            i,j=map('xyz'.index,pair)
            original=[-.008]*3
            original[i],original[j]=.003,.003+1.e-15
            expected=original.copy()
            expected[i]=expected[j]
            def simulate(perturb=0.,gap=5.):
                def state(values):
                    return dict(gapEV=gap,trace=[1],energyHa=-1.,metallic=False,gradientType='analytic',
                                translationResidualHaBohr=0.,
                                gradientHaBohr=[[-v for v in values],values.copy()])
                states={k:state(original) for k in ('clamped','H','D')}
                other=original.copy()
                other[i]+=perturb
                states['D']=state(other)
                def solve(*args,**kwargs):
                    return dict(fftMesh=p['fftMesh'],converged=True,mesh=[1,1,1],aoEvaluation='reciprocal',**states)
                class Done(Exception):pass
                seen=[]
                def minimize(fn,x,*a,**kwargs):
                    seen.append(fn(x)[1].tolist())
                    raise Done
                with patch('scipy.optimize.minimize',minimize),self.assertRaises(Done):
                    deriv['optimize'](p,b,solve,.529177210903)
                self.assertEqual(states['H']['gradientHaBohr'][1],original)
                return seen[0]
            self.assertEqual(simulate(),expected)
            self.assertEqual(simulate(perturb=2.e-12),original)
            self.assertEqual(simulate(gap=1.),original)
            with patch.dict(os.environ,AETHER_AXIS_PAIR_STEP='off'):
                self.assertEqual(simulate(),original)
            with patch.dict(p,fftMesh=[55]*3):
                self.assertEqual(simulate(),original)
            with patch.dict(p,toleranceHa=1.e-9):
                self.assertEqual(simulate(),original)
            with patch.dict(b['atoms'][1],{pair[0]:2.05800001}):
                self.assertEqual(simulate(),original)
            with patch.dict(p['optimization'],initialMetric='identity'):
                self.assertEqual(simulate(),original)
            with patch.dict(p,fftMesh=[49,51,53]):
                self.assertEqual(simulate(),original)

    def test_history(self):
        for pair in ('xy','xz','yz'):
            q=job(pair)
            atoms=q['bands']['atoms']
            i,j=map('xyz'.index,pair)
            gradient=[-.008]*3
            gradient[i],gradient[j]=.003,.003+1.e-15
            row=dict(evaluation=1,gradientHaBohr=gradient,axes=pair)
            frames=[dict(atoms=copy.deepcopy(atoms),maxGradientHaBohr=f) for f in (.008,1.e-7)]
            g=dict(initialMetric='identity',axisSearch=[row],evaluations=frames,
                   movableAtoms=[2],isotope='H',targetHaBohr=1.e-6,geometrySolves=2)
            r=dict(geometry=g,fftMesh=q['fftMesh'],mesh=[1]*3,settings=copy.deepcopy(q),
                   H=dict(gradientHaBohr=[[0.]*3,[1.e-7]*3]))
            accept=checks['_axis_search_history']
            self.assertTrue(accept(q,r))
            with patch.dict(row,axes=pair[::-1]):
                self.assertFalse(accept(q,r))
            with patch.dict(frames[0]['atoms'][1],{pair[0]:math.nextafter(2.058,math.inf)}):
                self.assertFalse(accept(q,r))
            with patch.dict(frames[0],maxGradientHaBohr=.003):
                self.assertFalse(accept(q,r))
            gradient[j]+=.0001
            self.assertFalse(accept(q,r))


if __name__=='__main__':unittest.main()
