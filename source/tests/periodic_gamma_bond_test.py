"""Gamma BFGS initialization must not impose a stationary position."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import scipy

root=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))
opt=runpy.run_path(str(root/'bridge/periodic_gradient.py'))['optimize']
reject=runpy.run_path(str(root/'bridge/study_checks.py'))['rejection']
bohr=neo['BOHR_A']


def job(ids):
    return dict(kind='periodicNEO',sites=[2],gradient=True,cores=1,memoryMB=1536,
                fftMesh=[55]*3,toleranceHa=1.e-10,maxCycles=80,
                bands=dict(cell=[[0.,2.04,2.04],[2.04,0.,2.04],[2.04,2.04,0.]],
                    mesh=[1]*3,basis='gth-szv',atoms=[dict(el='Li',x=0.,y=0.,z=0.),
                        dict(el='H',x=2.09,y=.028,z=-.036)]),
                optimization=dict(atoms=ids,isotope='D',tolerance=1.e-6,maxSteps=20))


def simulate(ids,*,shift=0.,gap=5.,metal=False,identity=False,off=False,net=0.,mesh=55):
    q=job(ids)
    q['fftMesh']=[mesh]*3
    if identity:q['optimization']['initialMetric']='identity'
    p,b=neo['validate'](copy.deepcopy(q))
    seen=[]
    def solve(job,cell,start):
        a,h=np.array([[s[t] for t in 'xyz'] for s in cell['atoms']])
        seen.append(h-a)
        y=(h-a-[2.04+shift,0.,0.])/bohr
        g=np.array([.04,.047,.053])*y
        row=dict(energyHa=.5*float(y@g),gradientHaBohr=[(-g+net).tolist(),g.tolist()],
                 gapEV=gap,metallic=metal,gradientType='analytic',translationResidualHaBohr=abs(net),
                 trace=[{}])
        return dict(converged=True,mesh=[1]*3,fftMesh=[mesh]*3,aoEvaluation='reciprocal',warnings=[],
            deltaGapMeV=0.,clamped=row,H=row,D=row,settings=dict(bands=cell),kind='periodicNEO')
    with patch.dict(os.environ,AETHER_GAMMA_BOND='off' if off else 'auto',AETHER_BOND_METRIC='auto'):
        result=opt(p,b,solve,bohr)
    return q,result,seen


@unittest.skipIf(np.lib.NumpyVersion(scipy.__version__)<'1.12.0','SciPy hess_inv0')
class GammaBond(unittest.TestCase):
    def test_one_and_two_mobile(self):
        for ids in ([1],[2],[1,2],[2,1]):
            q,r,seen=simulate(ids)
            g=r['geometry']
            self.assertEqual(g['geometrySolves'],len(seen))
            self.assertEqual(g['steps'],1)
            self.assertEqual(g['initialScaleSubspace'],'relative-bond-secant' if len(ids)==2 else 'bond-secant')
            self.assertTrue(g['converged'])
            self.assertFalse(reject(q,r))
            np.testing.assert_allclose(seen[-1],[2.04,0.,0.],atol=2.e-14)

    def test_real_line_search(self):
        q,r,seen=simulate([2,1],shift=.004)
        self.assertFalse(reject(q,r))
        self.assertGreater(len(seen),2)
        np.testing.assert_allclose(seen[1],[2.04,0.,0.],atol=1.e-14)
        np.testing.assert_allclose(seen[-1],[2.044,0.,0.],rtol=0,atol=3.e-5)
        for ctrl in (dict(gap=2.),dict(metal=True),dict(identity=True),dict(off=True),
                     dict(net=2.e-8),dict(mesh=53)):
            g=simulate([2],**ctrl)[1]['geometry']
            self.assertNotIn('gammaBondGradientHaBohr',g)
            self.assertGreater(g['geometrySolves'],2)

        with self.assertRaisesRegex(ValueError,'fftMesh'):
            simulate([2],mesh=56)

    def test_record_tampering(self):
        q,r,_=simulate([2])
        for field,value in [('initialInverseScale',1.),('rejectedTrials',9),
                           ('gammaBondGradientHaBohr',[[0.,0.,0.]]),
                           ('initialScaleSubspace','relative'),('isotope','H')]:
            invalid=copy.deepcopy(r)
            invalid['geometry'][field]=value
            self.assertIn('secant',reject(q,invalid))
        del r['geometry']['gammaBondGradientHaBohr']
        self.assertIn('secant',reject(q,r))

    @unittest.skipUnless(os.getenv('AETHER_NEO_GRADIENT'),'Periodic SCF')
    def test_full_relaxation(self):
        q=job([2])
        with patch.dict(os.environ,AETHER_GAMMA_BOND='auto',AETHER_BOND_METRIC='auto'):
            new=neo['calculate'](copy.deepcopy(q))
            with patch.dict(os.environ,AETHER_GAMMA_BOND='off'):
                old=neo['calculate'](copy.deepcopy(q))
        for r in (new,old):
            self.assertFalse(reject(q,r))
        a,b=new['geometry'],old['geometry']
        self.assertLess(a['geometrySolves'],b['geometrySolves'])
        self.assertLess(sum(a['scfCycles'].values()),sum(b['scfCycles'].values()))
        self.assertLess(a['evaluations'][-1]['maxGradientHaBohr'],1.e-8)
        for k in ('clamped','H','D'):
            self.assertLess(abs(new[k]['energyHa']-old[k]['energyHa']),1.e-10)
            self.assertFalse(new[k]['metallic'])


if __name__=='__main__':
    unittest.main()
