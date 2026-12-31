"""Full signed stencil vs certified reflection at the final Γ geometry."""
import copy
import math
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np

root = Path(__file__).resolve().parents[1]
neo = runpy.run_path(str(root/'bridge/periodic_neo.py'))
gradient = runpy.run_path(str(root/'bridge/periodic_gradient.py'))
reject = runpy.run_path(str(root/'bridge/study_checks.py'))['rejection']
states = ('clamped','H','D')
labels = ('xx','yy','zz','yz','xz','xy')


def job():
    return dict(kind='periodicNEO', cores=1, sites=[1,2], symmetry='time-reversal',
                gradient=True, fftMesh=[45]*3, memoryMB=1536, maxCycles=80, toleranceHa=1.e-10,
                exponents=[2,4,8,16,32,64,128],
                bands=dict(atoms=[dict(el='H',x=0.,y=0.,z=0.),dict(el='H',x=1.19,y=0.,z=0.)],
                           mesh=[1]*3, cell=np.diag([2.38,2.24,2.48]).tolist(),
                           basis='gth-szv',precision=1.e-4),
                optimization=dict(isotope='D',atoms=[2],maxSteps=12,tolerance=1.e-6,
                                  trialIsotopeOnly=False,stressStep=.001))


class ReflectedStress(unittest.TestCase):
    @patch.dict(os.environ, AETHER_STRAIN_AXES='auto', AETHER_STRAIN_MIRROR='auto')
    def test_geometric_guard(self):
        p,b = neo['validate'](job())
        center = {k:dict(gapEV=8.) for k in states}
        def proof():
            out = {}
            gradient['_strain_axes'](p,b,b['atoms'],[45]*3,center,labels,mirrors=out)
            return out
        self.assertEqual(proof(),dict(yz='y',xz='z',xy='y'))
        # Even subnormal nonzero positions must not get rounded into a plane.
        tiny = math.nextafter(0.,1.)
        b['atoms'][0]['y'] = tiny
        self.assertEqual(proof(),dict(yz='z',xz='z'))
        b['atoms'][1]['z'] = tiny
        self.assertFalse(proof())
        b['atoms'][0]['y'] = b['atoms'][1]['z'] = 0.
        b['cell'][0][1] = tiny
        self.assertFalse(proof())
        b['cell'][0][1] = 0.
        for key,val in (('cores',2),('angular',{'p':[1.]}),('toleranceHa',1.e-8),
                        ('gammaKernel','reference'),('epc','epc17-2')):
            with patch.dict(p,{key:val}):
                self.assertFalse(proof())
        with patch.dict(b,mesh=[3,1,1]):
            self.assertFalse(proof())
        with patch.dict(os.environ,AETHER_STRAIN_AXES='off'):
            self.assertFalse(proof())
        with patch.dict(center['clamped'],gapEV=2.):
            self.assertFalse(proof())
        b['cell'] = np.diag([2.38]*3).tolist()
        self.assertFalse(proof())  # no chains with existing axis aliases

    @patch.dict(os.environ, AETHER_STRAIN_AXES='auto', AETHER_STRAIN_MIRROR='auto')
    def test_direct_derivatives_and_witness(self):
        q = job()
        with patch.dict(os.environ, AETHER_STRAIN_MIRROR='off'):
            a = neo['calculate'](copy.deepcopy(q))
        b = neo['calculate'](copy.deepcopy(q))
        self.assertFalse(reject(q,a))
        self.assertFalse(reject(q,b))
        self.assertEqual(a['geometry'],b['geometry'])
        self.assertEqual(a['stress']['geometrySolves'],24)
        self.assertEqual(b['stress']['geometrySolves'],18)
        self.assertEqual(b['stress']['mirrorReuse'],dict(xy='y',xz='z',yz='y'))
        for k in states:
            self.assertEqual(a[k],b[k])
            self.assertLess(b['stress']['scfCycles'][k],a['stress']['scfCycles'][k])
            for u,v in zip(a['stress']['estimates'],b['stress']['estimates']):
                np.testing.assert_allclose(u['tensorGPa'][k],v['tensorGPa'][k],rtol=0.,atol=1.e-7)
                for label in labels:
                    for side in ('minus','plus'):
                        self.assertLess(abs(u['energiesHa'][label][side][k]-v['energiesHa'][label][side][k]),1.e-10)
        for tag in ('count','normal','axis','coords','energy','missing','mixed','empty'):
            bad = copy.deepcopy(b)
            s = bad['stress']
            if tag=='count':s['geometrySolves']=24
            if tag=='normal':s['mirrorReuse']['xx']=s['mirrorReuse'].pop('xy')
            if tag=='axis':s['mirrorReuse']['xy']='z'
            if tag=='coords':
                for atoms in (bad['settings']['bands']['atoms'],bad['geometry']['evaluations'][-1]['atoms']):
                    atoms[1]['y']=math.nextafter(0.,1.)
            if tag=='energy':
                for sample in s['estimates']:
                    pair=sample['energiesHa']['xz']['plus']
                    pair['D']=math.nextafter(pair['D'],math.inf)
            if tag=='missing':del s['mirrorReuse']
            if tag=='mixed':s['axisReuse']={}
            if tag=='empty':
                s['mirrorReuse']={}
                s['geometrySolves']=24
            self.assertTrue(reject(q,bad),tag)


if __name__ == '__main__':
    unittest.main()
