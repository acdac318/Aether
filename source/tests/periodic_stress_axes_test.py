"""Check exact relabelling of a finite-strain stencil on the final cell."""
import copy
import math
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
gradient=runpy.run_path(str(root/'bridge/periodic_gradient.py'))
reject=runpy.run_path(str(root/'bridge/study_checks.py'))['rejection']
components=('xx','yy','zz','yz','xz','xy')


def job():
    return dict(kind='periodicNEO',cores=1,sites=[2,1],symmetry='time-reversal',
                gradient=True,fftMesh=[41]*3,memoryMB=1536,maxCycles=80,toleranceHa=1e-10,
                exponents=[2,4,8,16,32,64,128],
                bands=dict(atoms=[dict(el='H',x=0.,y=0.,z=0.),
                                  dict(el='H',x=1.28,y=1.28,z=1.28)],
                           mesh=[1]*3,cell=np.diag([2.56]*3).tolist(),
                           basis='gth-szv',precision=1e-4),
                optimization=dict(isotope='D',atoms=[2,1],maxSteps=9,tolerance=1.e-6,
                                  trialIsotopeOnly=False,stressStep=.001))


class StrainAxes(unittest.TestCase):
    def test_exact_orbits(self):
        p,b=neo['validate'](job())
        center={k:dict(gapEV=10.) for k in ('clamped','H','D')}
        mesh=[41]*3
        atoms=copy.deepcopy(b['atoms'])
        def mapping():
            return gradient['_strain_axes'](p,b,atoms,mesh,center,components)
        with patch.dict(os.environ,AETHER_STRAIN_AXES='auto'):
            self.assertEqual(set(mapping()),{'yy','zz','xz','xy'})
            # Lattice, actual FFT and relaxed positions must all transform.
            atoms[1]['z']=math.nextafter(1.28,2.)
            self.assertEqual(set(mapping()),{'yy','xz'})
            mesh[0]=43
            self.assertFalse(mapping())
            mesh[0]=41
            b['cell'][0][0]=math.nextafter(2.56,3.)
            self.assertFalse(mapping())
            b['cell'][0][0]=2.56
            atoms[1]['z']=1.28
            center['D']['gapEV']=2.
            self.assertFalse(mapping())
            center['D']['gapEV']=10.
            b['mesh']=[2,2,2]
            self.assertFalse(mapping())
            b['mesh']=[1]*3
            p['angular']={'p':[1.]}
            self.assertFalse(mapping())
            p['angular']=None
            with patch.dict(os.environ,AETHER_STRAIN_AXES='off'):
                self.assertFalse(mapping())

    def test_energy_proof_and_independent_axes(self):
        q=job()
        with patch.dict(os.environ,AETHER_STRAIN_AXES='off'):
            a=neo['calculate'](copy.deepcopy(q))
        with patch.dict(os.environ,AETHER_STRAIN_AXES='auto'):
            b=neo['calculate'](copy.deepcopy(q))
        self.assertFalse(reject(q,a))
        self.assertFalse(reject(q,b))
        self.assertEqual(a['geometry'],b['geometry'])
        self.assertEqual(a['stress']['geometrySolves'],24)
        self.assertEqual(b['stress']['geometrySolves'],8)
        for k in ('clamped','H','D'):
            self.assertEqual(a[k],b[k])
            self.assertLess(b['stress']['scfCycles'][k],a['stress']['scfCycles'][k])
            for u,v in zip(a['stress']['estimates'],b['stress']['estimates']):
                np.testing.assert_allclose(u['tensorGPa'][k],v['tensorGPa'][k],rtol=0.,atol=1.e-7)
                for label in components:
                    for side in ('minus','plus'):
                        self.assertLess(abs(u['energiesHa'][label][side][k]-v['energiesHa'][label][side][k]),1.e-10)
        for key in ('source','order','geometry','count','value','missing'):
            bad=copy.deepcopy(b)
            s=bad['stress']
            if key=='source':s['axisReuse']['yy']['source']='zz'
            if key=='order':s['axisReuse']['yy']['axes']='xyz'
            if key=='geometry':
                for atoms in (bad['settings']['bands']['atoms'],bad['geometry']['evaluations'][-1]['atoms']):
                    atoms[1]['x']=math.nextafter(1.28,2.)
            if key=='count':s['geometrySolves']=24
            if key=='missing':del s['axisReuse']
            if key=='value':
                pair=s['estimates'][0]['energiesHa']['yy']['minus']
                pair['D']=math.nextafter(pair['D'],math.inf)
            self.assertTrue(reject(q,bad),key)


if __name__=='__main__':
    unittest.main()
