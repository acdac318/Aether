"""Exercise actual Gamma/face-point witnesses without a periodic solver call."""
from pathlib import Path
from unittest.mock import patch
import copy,math,os,runpy,unittest

here=Path(__file__).resolve().parent
staged=(here/'axes_periodic_gradient.py').is_file()
root=here.parents[2] if staged else here.parent
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
deriv=runpy.run_path(str(here/'axes_periodic_gradient.py' if staged else root/'bridge/periodic_gradient.py'))
checks=runpy.run_path(str(here/'axes_study_checks.py' if staged else root/'bridge/study_checks.py'))
names=('xx','yy','zz','yz','xz','xy')


class FacePoint(unittest.TestCase):
    @patch.dict(os.environ,AETHER_STRAIN_AXES='auto',AETHER_TWO_K_AXES='auto',AETHER_BLOCH_AXES='auto')
    def test_allowed_and_forbidden_swaps(self):
        for k in range(3):
            mesh=[2 if i==k else 1 for i in range(3)]
            xyz={c:2.04 if i!=k else 2.041 for i,c in enumerate('xyz')}
            request=dict(kind='periodicNEO',cores=1,sites=[2],symmetry='time-reversal',
                gradient=True,fftMesh=[51]*3,memoryMB=1536,maxCycles=80,toleranceHa=1.e-10,
                kineticLattice='overlap',exponents=[2,4,8,16,32,64,128],
                bands=dict(atoms=[dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',**xyz)],
                    cell=[[0.,2.04,2.04],[2.04,0.,2.04],[2.04,2.04,0.]],mesh=mesh,
                    basis='gth-szv',precision=1.e-4),
                optimization=dict(isotope='D',atoms=[2],maxSteps=22,tolerance=1.e-6,
                    trialIsotopeOnly=False,stressStep=.001))
            p,b=neo['validate'](copy.deepcopy(request))
            r=dict(fftMesh=p['fftMesh'],inequivalentK=2,mesh=mesh,aoEvaluation='reciprocal',
                   settings=request,geometry=dict(evaluations=[dict(atoms=b['atoms'])]))
            for state in ('clamped','H','D'):
                r[state]=dict(gapEV=5.,points=[dict(k=[0.]*3),dict(k=[-.5 if i==k else 0. for i in range(3)])])
            def proof():
                return deriv['_strain_axes'](p,b,b['atoms'],p['fftMesh'],r,names)
            maps=proof()
            self.assertEqual(len(maps),2)
            self.assertTrue(all(m['axes'][k]=='xyz'[k] for m in maps.values()))
            st=dict(axisReuse=maps,geometrySolves=16,fftMesh=p['fftMesh'],mesh=mesh,
                    estimates=[dict(energiesHa={key:dict(plus=1.,minus=.5) for key in names}) for _ in range(2)])
            def replay():return checks['_stress_proof'](request,r,st)
            self.assertTrue(replay())
            with patch.dict(os.environ,AETHER_TWO_K_AXES='off'):
                self.assertFalse(proof())
            with patch.dict(r,inequivalentK=1):
                self.assertFalse(proof())
                self.assertFalse(replay())
            with patch.dict(r['D'],gapEV=0.):
                self.assertFalse(proof())
                self.assertFalse(replay())
            for state in ('clamped','H','D'):
                v=r[state]['points'][1]['k']
                v[(k+1)%3]=1.e-14
                self.assertFalse(proof())
                self.assertFalse(replay())
                v[(k+1)%3]=0.
                v[k]=.5
                self.assertEqual(proof(),maps)
                self.assertTrue(replay())
            with patch.dict(b['atoms'][1],{'xyz'[(k+1)%3]:math.nextafter(2.04,math.inf)}):
                self.assertFalse(proof())
                self.assertFalse(replay())
            with patch.dict(p,fftMesh=[50]*3),patch.dict(r,fftMesh=[50]*3):
                self.assertFalse(proof())
            with patch.dict(b,mesh=[2,2,2]):
                self.assertFalse(proof())
            st['estimates'][1]['energiesHa'][next(iter(maps))]['minus']=.51
            self.assertFalse(replay())


if __name__=='__main__':unittest.main()
