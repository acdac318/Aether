"""Opt-in secant scaling for two-site, fixed-cell NEO optimizations."""
import json
from pathlib import Path
import runpy
import unittest

import numpy as np
import scipy

ROOT=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(ROOT/'bridge/periodic_neo.py'))
grad=runpy.run_path(str(ROOT/'bridge/periodic_gradient.py'))


def job(**change):
    q=json.loads((ROOT/'examples/periodic-rocksalt.json').read_text())
    q['bands']['mesh']=[1]*3
    q['bands']['atoms'][1]['x']+=.055
    q.update(symmetry='time-reversal',gradient=True)
    q['optimization']=dict(isotope='D',atoms=[2],maxSteps=10,tolerance=1e-5,initialMetric='inversion')
    q['optimization'].update(change)
    return q


class InversionMetric(unittest.TestCase):
    def test_displaced_cell_full_and_fused_forces(self):
        q=job()
        q.update(optimization=None,toleranceHa=1.e-9,memoryMB=1536)
        q['bands']['atoms'][1].update(y=.02,z=-.01)
        a=neo['calculate'](dict(q,radialMode='dense'))
        b=neo['calculate'](q)
        self.assertEqual(a['fftMesh'],b['fftMesh'])
        self.assertEqual(a['acceleration']['jointInverseSteps'],0)
        if np.prod(b['fftMesh'])>=131072 and all(x%2 for x in b['fftMesh']):
            self.assertGreater(b['acceleration']['jointInverseSteps'],0)
        for species in ('clamped','H','D'):
            self.assertLess(abs(a[species]['energyHa']-b[species]['energyHa']),1.e-10)
            np.testing.assert_allclose(a[species]['gradientHaBohr'],b[species]['gradientHaBohr'],
                                       rtol=0,atol=1.e-10)
            self.assertLess(abs(a[species]['gapEV']-b[species]['gapEV']),1.e-8)

    def test_ineligible(self):
        for change in [dict(initialMetric=True),dict(initialMetric='anything'),dict(atoms=[1,1])]:
            with self.assertRaises(ValueError):
                neo['validate'](job(**change))
        q=job()
        q['bands']['mesh']=[2,2,2]
        with self.assertRaisesRegex(ValueError,'Inversion'):
            neo['validate'](q)

    def test_secant_guard_and_translation(self):
        scale=grad['_inversion_scale']
        lattice=np.eye(3)*6
        def attempt(x,g):
            return scale(np.array([[0.,0.,0.],[x,0,0]]),lattice,1,np.array(g))
        self.assertIsNone(attempt(3.1,[0,.01,0]))
        self.assertIsNone(attempt(3.1,[-.01,0,0]))
        self.assertIsNone(attempt(3.1,[.00001,0,0]))
        self.assertIsNone(attempt(3.1,[float('nan'),0,0]))
        self.assertIsNone(attempt(3.5,[.01,0,0]))
        self.assertIsNone(attempt(6.1,[.01,0,0]))
        for x in (3.1,9.1,-2.9):
            self.assertAlmostEqual(attempt(x,[.01,0,0]),10.)

    def test_relative_metric_preserves_translation(self):
        positions=np.array([[0.,0.,0.],[3.1,0.,0.]])
        direction=np.array([-.01,0.,0.,.01,0.,0.])
        move=np.array([1.,2.,3.]*2)
        def metric(g):
            return grad['_inversion_metric'](positions,np.eye(3)*6,[0,1],g)
        scale,m=metric(direction)
        self.assertAlmostEqual(scale,5.)
        np.testing.assert_allclose(m@move,move)
        np.testing.assert_allclose(m@direction,5.*direction)
        self.assertTrue((np.linalg.eigvalsh(m)>0.).all())
        self.assertIsNone(metric(direction+.001*move)[0])
        self.assertIsNone(metric(-direction)[0])
        self.assertIsNone(metric(np.full(6,np.nan))[0])

    @unittest.skipIf(np.lib.NumpyVersion(scipy.__version__)<'1.12.0','SciPy BFGS hess_inv0')
    def test_both_mobile_reordered_and_shifted_minimum(self):
        for ids,target in [([1,2],2.04),([2,1],2.055)]:
            p,b=neo['validate'](job(atoms=ids,trialIsotopeOnly=True))
            calls=[]
            def solve(q,cell,start,*,trial_isotope=None):
                x,y=[atom['x'] for atom in cell['atoms']]
                calls.append((x,y))
                dx=y-x-target
                state=dict(energyHa=.025*dx**2,gradientHaBohr=[
                    [-.05*dx,0.,0.],[.05*dx,0.,0.]],trace=[{}])
                if trial_isotope:
                    return {trial_isotope:state,'_clampedCycles':1}
                return dict(converged=True,warnings=[],clamped=state,H=state,D=state)
            result=grad['optimize'](p,b,solve,1.)['geometry']
            self.assertEqual(result['initialScaleSubspace'],'relative')
            self.assertTrue(result['converged'] and result['pairedFinalCheck'])
            self.assertEqual(result['geometrySolves'],len(calls))
            self.assertEqual(calls[-1],calls[-2])
            self.assertAlmostEqual(calls[1][1]-calls[1][0],2.04)
            self.assertAlmostEqual(calls[-1][1]-calls[-1][0],target)
            for x,y in calls:
                self.assertAlmostEqual(x+y,sum(calls[0]))

    def simulate(self,target,**params):
        p,b=neo['validate'](job(**params))
        calls=[]
        def solve(q,cell,start,*,trial_isotope=None):
            x=cell['atoms'][1]['x']
            calls.append(x)
            def state(n):
                dx=x-target
                return dict(energyHa=.025*dx**2,gradientHaBohr=[[-.05*dx,0,0],[.05*dx,0,0]],trace=[{}]*n)
            if trial_isotope:
                return {trial_isotope:state(4),'_clampedCycles':2}
            return dict(converged=True,warnings=[],clamped=state(2),H=state(3),D=state(4))
        r=grad['optimize'](p,b,solve,1.)
        path=r['geometry']
        self.assertEqual(path['geometrySolves'],len(calls))
        self.assertTrue(path['converged'])
        self.assertAlmostEqual(calls[-1],target,places=6)
        self.assertEqual(path['scfCycles']['clamped'],2*len(calls))
        return path,calls

    @unittest.skipIf(np.lib.NumpyVersion(scipy.__version__)<'1.12.0','SciPy BFGS hess_inv0')
    def test_full_forces_and_independent_line_search(self):
        a,old=self.simulate(2.04,initialMetric='identity')
        b,new=self.simulate(2.04)
        self.assertEqual(b['initialMetric'],'inversion')
        self.assertEqual(b['rejectedTrials'],0)
        self.assertLess(len(new),len(old))
        self.assertEqual(b['scfCycles'],dict(clamped=4,H=6,D=8))
        alt,x=self.simulate(2.055,trialIsotopeOnly=True)
        self.assertEqual(alt['scfCycles']['H'],3)
        self.assertEqual(alt['scfCycles']['D'],4*len(x))
        self.assertTrue(alt['pairedFinalCheck'])
        self.assertAlmostEqual(x[1],2.04)
        self.assertNotAlmostEqual(x[-1],x[1])
        self.assertEqual(x[-1],x[-2])
        wrong,_=self.simulate(2.115)
        self.assertEqual(wrong['initialMetric'],'identity')


if __name__=='__main__':
    unittest.main()
