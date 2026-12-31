"""Coupled NEO extrapolation recovery and isolated diatomic geometry."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib, scf, __version__

root = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
geo = calculate.__globals__['_engine']('neo_geometry.py')['calculate'].__globals__
shared = geo['neo']['mean_field'].__globals__


class Radial(unittest.TestCase):
    def test_inverse_and_exact_cubic(self):
        for axis in (np.array([0.,0.,1.]), np.array([.36,.48,.8])):
            for distance in (1.5,3.4):
                x = np.array([[1.,1.,1.], [1.,1.,1.]+distance*axis])
                inv = geo['_radial_inverse'](x)
                p = np.r_[-axis,axis]
                np.testing.assert_allclose(inv@p,distance**3/4.*p,atol=1.e-14,rtol=0)
                trans = np.tile(np.eye(3),(2,1))
                np.testing.assert_allclose(inv@trans,trans,atol=1.e-14,rtol=0)
                self.assertGreater(np.linalg.eigvalsh(inv).min(),0.)
                for t0 in (-.63,.25):
                    def energy(t):
                        return .5*(t-t0)**2+.025*(t-t0)**3
                    def gradient(t):
                        return (t-t0+.075*(t-t0)**2)*p/(p@p)
                    step = geo['_hermite_step'](p,energy(0)-energy(-1),gradient(-1),gradient(0))
                    np.testing.assert_allclose(step,t0*p,atol=1.e-14,rtol=0)

    def test_bad_cubic_reverts(self):
        direction = np.array([1.,0.])
        predict = geo['_hermite_step']
        # No model step across the energy noise floor, flat or negative
        # curvature, excessive extrapolation, or a transverse residual.
        for args in ((-1.e-14, [-2.,0.],[-1.,0.]),(-1.,[-1.,0.],[-1.,0.]),
                     (-1.5,[-1.,0.],[-2.,0.]),(-4.5,[-5.,0.],[-4.,0.]),
                     (-1.5,[-2.,0.],[-1.,1.])):
            change,a,b = args
            self.assertIsNone(predict(direction,change,np.array(a),np.array(b)))


def hydride(isotope='D', **kw):
    q = dict(kind='NEO-HF', basis='cc-pvdz', cores=1, memoryMB=768, charge=0,
             atoms=[dict(el='Li',x=0.,y=0.,z=0.),dict(el='H',x=0.,y=0.,z=1.77)],
             nuclei=[dict(atom=2,isotope=isotope)], gradient=True)
    return calculate(copy.deepcopy(dict(q,**kw)),advanced=True)


@unittest.skipUnless(__version__=='2.15.1' and hasattr(scf.hf.RHF,'check_linear_dependency'),
                     'requires the validated joint-predictor reference')
@patch.dict(os.environ,AETHER_OPT_METRIC='auto', AETHER_NEO_POLAR_DIIS='auto',
            AETHER_JOINT_NEO='1', AETHER_NEO_JOINT_GEOMETRY='1', AETHER_NEO_OPT_PATH='auto',
            AETHER_NEO_MIDPOINT='auto')
class Recovery(unittest.TestCase):
    def setUp(self):
        one = lib.with_omp_threads(1)
        one.__enter__()
        self.addCleanup(one.__exit__,None,None,None)

    def test_midpoint_and_cold_fallback(self):
        fast = hydride(maxCycle=24)
        first,last = fast['trace']
        self.assertEqual(first['jointMidpointRetries'],1)
        self.assertLessEqual(first['jointSteps'],22)
        self.assertLess(first['jointCommutator'],2.e-10)
        self.assertEqual(last['stage'],'full-verification')
        for k in ('electronicGradient','nuclearResidual','deltaDensity'):
            self.assertLess(last[k],1.e-8)
        ordinary = hydride('H')
        self.assertNotIn('jointMidpointRetries',ordinary['trace'][0])
        with patch.dict(os.environ,AETHER_NEO_MIDPOINT='off'):
            cold = hydride(maxCycle=24)
        self.assertTrue(cold['converged'])
        self.assertNotIn('jointMidpointRetries',cold['trace'][0])
        self.assertLess(abs(fast['energyHa']-cold['energyHa']),2.e-11)
        np.testing.assert_allclose(fast['gradientHaBohr'],cold['gradientHaBohr'],atol=1.e-8,rtol=0)
        original = shared['_joint_seed']
        seen = []
        def corrupt(*args,**kw):
            seed = original(*args,**kw)
            seen.append(seed[2]['jointMidpointRetries'])
            seed[2]['energyHa'] += .01
            return seed
        with patch.dict(shared,_joint_seed=corrupt):
            rejected = hydride(maxCycle=24)
        self.assertEqual(seen,[1])
        self.assertEqual(rejected['trace'],cold['trace'])

    def test_rotation_and_acceptance(self):
        u = np.array([.36,.48,.8])
        atoms=[dict(el='H',**dict(zip('xyz',(1.77*u).tolist()))),dict(el='Li',x=0.,y=0.,z=0.)]
        sites=[dict(atom=1,isotope='D')]
        opt = hydride(atoms=atoms,nuclei=sites,neoOptimize=True,gradient=False)
        info = opt['neoGeometry']
        self.assertEqual(info['clampedPath']['metric'],'radial')
        for prev,curr in zip(info['frames'],info['frames'][1:]):
            self.assertLessEqual(curr['energyHa'],prev['energyHa'])
            for a,b in zip(prev['atoms'],curr['atoms']):
                self.assertLessEqual(np.linalg.norm([a[k]-b[k] for k in 'xyz']),.18*lib.param.BOHR+1.e-12)
        with patch.dict(os.environ,AETHER_NEO_JOINT_GEOMETRY='off'):
            ref = hydride(atoms=opt['atoms'],nuclei=sites)
        self.assertLessEqual(ref['maxGradientHaBohr'],3.e-5)
        self.assertAlmostEqual(ref['energyHa'],opt['energyHa'],delta=2.e-11)
        np.testing.assert_allclose(ref['gradientHaBohr'],opt['gradientHaBohr'],atol=1.e-8,rtol=0)
