"""Reflection and axis reuse for insulating Gamma overlap-lattice stresses."""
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
deriv=runpy.run_path(str(root/'bridge/periodic_gradient.py'))
reject=runpy.run_path(str(root/'bridge/study_checks.py'))['rejection']
states=('clamped','H','D')
labels=('xx','yy','zz','yz','xz','xy')


def job():
    return dict(kind='periodicNEO',cores=1,sites=[1,2],symmetry='time-reversal',
                gradient=True,fftMesh=[45]*3,memoryMB=1536,maxCycles=80,toleranceHa=1.e-10,
                kineticLattice='overlap',exponents=[2,4,8,16,32,64,128],
                bands=dict(atoms=[dict(el='H',x=0.,y=0.,z=0.),dict(el='H',x=.86,y=0.,z=0.)],
                           mesh=[1]*3,cell=np.diag([2.38,2.24,2.24]).tolist(),
                           basis='gth-szv',precision=1.e-4),
                optimization=dict(isotope='D',atoms=[2],maxSteps=12,tolerance=1.e-6,
                                  trialIsotopeOnly=False,stressStep=.001))


@patch.dict(os.environ,AETHER_STRAIN_AXES='auto',AETHER_STRAIN_MIRROR='auto',
            AETHER_OVERLAP_AXES='auto',AETHER_PLANE_STEP='auto',AETHER_NEO_GRADIENT='1')
class OverlapTests(unittest.TestCase):
    def test_witness_domain(self):
        p,b=neo['validate'](job())
        center={k:dict(gapEV=12.) for k in states}
        def proof():
            mirrors={}
            aliases=deriv['_strain_axes'](p,b,b['atoms'],p['fftMesh'],center,labels,mirrors=mirrors)
            return set(aliases),mirrors
        self.assertEqual(proof(),({'xy','zz'},dict(yz='y',xz='z')))
        with patch.dict(p,fftMesh=[44,45,45]):
            self.assertEqual(proof(),(set(),{}))
        with patch.dict(p,cores=2):
            self.assertEqual(proof(),(set(),{}))
        with patch.dict(p,kineticLattice='cell'):
            self.assertEqual(proof(),(set(),{}))
        with patch.dict(center['H'],gapEV=2.):
            self.assertEqual(proof(),(set(),{}))
        with patch.dict(b['atoms'][1],y=math.nextafter(0.,1.)):
            self.assertEqual(proof(),(set(),dict(yz='z',xz='z')))
        b['cell'][0][2]=math.nextafter(0.,1.)
        self.assertEqual(proof(),(set(),{}))

    def test_projection_is_guarded(self):
        p,b=neo['validate'](job())
        def simulate(force):
            # Fabricate no actual SCF data. Capture only the initial search derivative.
            seen=[]
            class Done(Exception): pass
            def minimize(fn,x,*a,**kw):
                seen.append(fn(x)[1])
                raise Done
            def solve(*args,**kwargs):
                state=dict(gapEV=10.,trace=[1],energyHa=-1.,
                           gradientHaBohr=[[0.,0.,0.],[.01,force,0.]])
                return dict(fftMesh=[45]*3,**{k:state for k in states})
            with patch('scipy.optimize.minimize',minimize),self.assertRaises(Done):
                deriv['optimize'](p,b,solve,.529177210903)
            return seen[0][1]
        self.assertEqual(simulate(1.e-16),0.)
        self.assertEqual(simulate(1.01e-12),1.01e-12)
        with patch.dict(os.environ,AETHER_PLANE_STEP='off'):
            self.assertEqual(simulate(1.e-16),1.e-16)
        with patch.dict(b['atoms'][1],y=1.e-14):
            self.assertEqual(simulate(1.e-16),1.e-16)

    def test_motion_and_signed_probes(self):
        q=job()
        with patch.dict(os.environ,AETHER_OVERLAP_AXES='off'):
            a=neo['calculate'](copy.deepcopy(q))
        b=neo['calculate'](copy.deepcopy(q))
        self.assertFalse(reject(q,a))
        self.assertFalse(reject(q,b))
        self.assertGreater(b['geometry']['steps'],0)
        self.assertEqual(a['stress']['geometrySolves'],24)
        self.assertEqual(b['stress']['geometrySolves'],12)
        self.assertEqual(b['geometry']['rejectedTrials'],a['geometry']['rejectedTrials'])
        self.assertLessEqual(np.max(abs(np.array(b['D']['gradientHaBohr'])[1])),1.e-6)
        for k in states:
            self.assertLess(abs(a[k]['energyHa']-b[k]['energyHa']),1.e-10)
            np.testing.assert_allclose(a[k]['gradientHaBohr'],b[k]['gradientHaBohr'],atol=1.e-10,rtol=0.)
            for u,v in zip(a['stress']['estimates'],b['stress']['estimates']):
                np.testing.assert_allclose(u['tensorGPa'][k],v['tensorGPa'][k],atol=1.e-7,rtol=0.)
                for label in labels:
                    for sign in ('minus','plus'):
                        self.assertLess(abs(u['energiesHa'][label][sign][k]-v['energiesHa'][label][sign][k]),1.e-10)
        for tag in ('duplicate','kinetic','value','count','plane','final','source'):
            bad=copy.deepcopy(b)
            s=bad['stress']
            g=bad['geometry']
            if tag=='duplicate':
                s['mirrorReuse']['xy']='y'
                s['geometrySolves']-=2
            if tag=='kinetic':bad['settings']['kineticLattice']='cell'
            if tag=='value':s['estimates'][0]['energiesHa']['xy']['plus']['D']+=1.e-9
            if tag=='count':s['geometrySolves']=11
            if tag=='source':s['axisReuse']['xy']['source']='xy'
            if tag=='plane':g['planeSearch']=[dict(axis='x',evaluation=1,forceHaBohr=1.e-16)]
            if tag=='final':
                if not g.get('planeSearch'):continue
                bad['D']['gradientHaBohr'][1][1]=.001
            self.assertTrue(reject(q,bad),tag)


if __name__=='__main__':
    unittest.main()
