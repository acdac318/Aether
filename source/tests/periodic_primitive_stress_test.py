"""Exact primitive-cell axis reuse and independent stress evidence."""
import copy
import math
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

bridge=Path(__file__).resolve().parents[1]/'bridge'
neo=runpy.run_path(str(bridge/'periodic_neo.py'))
grad=runpy.run_path(str(bridge/'periodic_gradient.py'))
checks=runpy.run_path(str(bridge/'study_checks.py'))
labels=('xx','yy','zz','yz','xz','xy')
states=('clamped','H','D')


def job(reverse):
    a=2.04
    atoms=[dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',x=a,y=a,z=a)]
    if reverse:
        atoms.reverse()
    site=1 if reverse else 2
    return dict(kind='periodicNEO',cores=1,sites=[site],symmetry='time-reversal',
                gradient=True,fftMesh=[51]*3,memoryMB=1536,maxCycles=80,toleranceHa=1.e-9,
                kineticLattice='overlap',exponents=[2,4,8,16,32,64,128],
                bands=dict(atoms=atoms,cell=[[0.,a,a],[a,0.,a],[a,a,0.]],mesh=[1]*3,
                           basis='gth-szv',precision=1.e-4),
                optimization=dict(isotope='D' if reverse else 'H',atoms=[site],maxSteps=22,
                                  tolerance=1.e-6,trialIsotopeOnly=False,stressStep=.001))


class PrimitiveStress(unittest.TestCase):
    @patch.dict(os.environ,AETHER_STRAIN_AXES='auto',AETHER_OVERLAP_AXES='auto')
    def test_witness(self):
        center={k:dict(gapEV=5.) for k in states}
        for reverse in (False,True):
            q=job(reverse)
            p,b=neo['validate'](copy.deepcopy(q))
            fft=list(q['fftMesh'])
            atoms=b['atoms']
            def maps(engine=grad):
                mirror={}
                m=engine['_strain_axes'](p,b,atoms,fft,center,labels,mirrors=mirror)
                self.assertFalse(mirror)
                return m
            self.assertFalse(grad['_overlap_symmetry'](p,b,atoms,fft))
            m=maps()
            self.assertEqual(set(m),{'yy','zz','xy','xz'})
            r=dict(center,geometry=dict(evaluations=[dict(atoms=atoms)]),settings=dict(p,bands=b))
            s=dict(axisReuse=m,geometrySolves=8,fftMesh=fft,mesh=b['mesh'],
                   estimates=[dict(energiesHa=dict.fromkeys(labels,1.))]*2)
            self.assertTrue(checks['_stress_proof'](q,r,s))
            with patch.dict(os.environ,AETHER_OVERLAP_AXES='off'):
                self.assertFalse(maps())
            with patch.dict(p["optimization"],stressStep=.00001):self.assertFalse(maps())
            with patch.dict(q["optimization"],stressStep=.00001):
                self.assertFalse(checks['_stress_proof'](q,r,s))
            with patch.dict(p,cores=2):self.assertFalse(maps())
            with patch.dict(center['H'],gapEV=2.):self.assertFalse(maps())
            with patch.dict(p,kineticLattice='cell'):self.assertFalse(maps())
            with patch.dict(atoms[0],x=math.nextafter(atoms[0]['x'],math.inf)):
                self.assertEqual(len(maps()),2)
                self.assertFalse(checks['_stress_proof'](q,r,s))
            fft[1]+=2
            self.assertEqual(len(maps()),2)
            self.assertFalse(checks['_stress_proof'](q,r,s))
            fft[1]-=2
            b['cell'][0][1]=math.nextafter(b['cell'][0][1],math.inf)
            self.assertFalse(maps())
            q['bands']['cell']=b['cell']
            self.assertFalse(checks['_stress_proof'](q,r,s))
if __name__=='__main__':unittest.main()
