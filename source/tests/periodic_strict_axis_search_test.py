"""Only remove search-vector roundoff when all three paired surfaces agree."""
from pathlib import Path
import os,runpy,unittest
from unittest.mock import patch

here=Path(__file__).resolve().parent
staged=(here/'axes_periodic_gradient.py').is_file()
root=here.parents[2] if staged else here.parent
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
deriv=runpy.run_path(str(here/'axes_periodic_gradient.py' if staged else root/'bridge/periodic_gradient.py'))


class EquivalentAxes(unittest.TestCase):
    def test_axis_record_binds_scf_tolerance(self):
        checks=runpy.run_path(str(root/'bridge/study_checks.py'))
        cell=[[0.,2.,2.],[2.,0.,2.],[2.,2.,0.]]
        atoms=[dict(x=v,y=v,z=v) for v in (0.,2.)]
        bands=dict(cell=cell,atoms=atoms)
        opt=dict(atoms=[2],isotope='H',tolerance=1.e-6)
        search=[dict(evaluation=1,gradientHaBohr=[.003,.003-1.e-15,.003])]
        frames=[dict(atoms=atoms,maxGradientHaBohr=f) for f in (.003,1.e-7)]
        g=dict(initialMetric='identity',axisSearch=search,evaluations=frames,
               movableAtoms=[2],isotope='H',targetHaBohr=1.e-6,geometrySolves=2)
        q=dict(bands=bands,optimization=opt,fftMesh=[51]*3,kineticLattice='overlap')
        r=dict(geometry=g,fftMesh=q['fftMesh'],mesh=[1]*3,
               settings=dict(bands=bands,kineticLattice='overlap'),
               H=dict(gradientHaBohr=[[0.]*3,[1.e-7]*3]))
        for asked in (1.e-9,1.e-10):
            for reported in (1.e-9,1.e-10):
                q['toleranceHa']=asked
                r['settings']['toleranceHa']=reported
                self.assertEqual(checks['_axis_search_history'](q,r),asked==reported)

    @patch.dict(os.environ,AETHER_AXIS_STEP='auto',AETHER_STRAIN_AXES='auto',AETHER_OVERLAP_AXES='auto')
    def test_direction(self):
        p,b=neo['validate'](dict(kind='periodicNEO',cores=1,sites=[2],symmetry='time-reversal',
            gradient=True,fftMesh=[51]*3,memoryMB=1536,maxCycles=80,toleranceHa=1.e-10,
            kineticLattice='overlap',exponents=[2,4,8,16,32,64,128],
            bands=dict(atoms=[dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',x=2.058,y=2.058,z=2.058)],
                       cell=[[0.,2.04,2.04],[2.04,0.,2.04],[2.04,2.04,0.]],mesh=[1]*3,
                       basis='gth-szv',precision=1.e-4),
            optimization=dict(isotope='H',atoms=[2],maxSteps=22,tolerance=1.e-6,
                              trialIsotopeOnly=False,stressStep=.001)))
        original=[-.003,-.003-1.e-15,-.003]
        def simulate(perturb=0.,gap=5.):
            def state(values):
                return dict(gapEV=gap,trace=[1],energyHa=-1.,metallic=False,gradientType='analytic',
                            translationResidualHaBohr=0.,
                            gradientHaBohr=[[-v for v in values],values.copy()])
            states={k:state(original) for k in ('clamped','H','D')}
            states['D']=state([original[0]+perturb,*original[1:]])
            def solve(*args,**kwargs):
                return dict(fftMesh=p["fftMesh"],converged=True,mesh=[1,1,1],aoEvaluation='reciprocal',**states)
            class Done(Exception):pass
            seen=[]
            def minimize(fn,x,*a,**kwargs):
                seen.append(fn(x)[1].tolist())
                raise Done
            with patch('scipy.optimize.minimize',minimize),self.assertRaises(Done):
                deriv['optimize'](p,b,solve,.529177210903)
            self.assertEqual(states['H']['gradientHaBohr'][1],original)
            return seen[0]
        self.assertEqual(simulate(),[min(original)]*3)
        with patch.dict(p,fftMesh=[55]*3):
            self.assertEqual(simulate(),original)
        with patch.dict(p,toleranceHa=1.e-11):
            self.assertEqual(simulate(),original)
        with patch.dict(p,toleranceHa=1.e-9):
            self.assertEqual(simulate(),[min(original)]*3)
        self.assertEqual(simulate(perturb=2.e-12),original)
        self.assertEqual(simulate(gap=1.),original)
        with patch.dict(os.environ,AETHER_AXIS_STEP='off'):
            self.assertEqual(simulate(),original)
        with patch.dict(b['atoms'][1],z=2.0580001):
            self.assertEqual(simulate(),original)
        with patch.dict(p['optimization'],initialMetric='identity'):
            self.assertEqual(simulate(),original)
        with patch.dict(p['optimization'],tolerance=.005):
            self.assertEqual(simulate(),original)


if __name__=='__main__':unittest.main()
