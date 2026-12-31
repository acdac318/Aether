"""Projected force, dense reciprocal reference and isotope-only trials."""
import copy
import json
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
neo=runpy.run_path(str(ROOT/'bridge/periodic_neo.py'))


def cell():
    q=json.loads((ROOT/'examples/periodic-rocksalt.json').read_text())
    q.update(gradient=True,symmetry='time-reversal',cores=1,memoryMB=1536,
             toleranceHa=1.e-9,maxCycles=80,exponents=[2,4,8,16,32,64,128],
             fftMesh=[55,55,55])
    q['bands'].update(mesh=[1,1,1],precision=1.e-5)
    q['bands']['atoms'][1].update(x=2.095,y=.02,z=-.01)
    return q


class ProjectedForce(unittest.TestCase):
    def compare(self,fast,ref):
        self.assertEqual(len(fast['trace']),len(ref['trace']))
        self.assertLess(abs(fast['energyHa']-ref['energyHa']),1.e-10)
        self.assertLess(abs(fast['electrons']-ref['electrons']),1.e-9)
        self.assertLess(fast['nuclearResidualHa'],1.e-8)
        np.testing.assert_allclose(fast['gradientHaBohr'],ref['gradientHaBohr'],rtol=0,atol=1.e-10)
        np.testing.assert_allclose(fast['points'][0]['energiesEV'],ref['points'][0]['energiesEV'],rtol=0,atol=1.e-8)

    @patch.dict(os.environ,AETHER_GAMMA_RFFT='auto',AETHER_REAL_GRADIENT='auto',AETHER_PROJECTED_FORCE='auto',AETHER_GRADIENT_SEED='auto')
    def test_full_gradient_and_trial(self):
        q=cell()
        with patch.dict(os.environ,AETHER_PROJECTED_FORCE='off'):
            slow=neo['calculate'](copy.deepcopy(q))
        dense=neo['calculate'](dict(copy.deepcopy(q),radialMode='dense'))
        fast=neo['calculate'](copy.deepcopy(q))
        a=fast['acceleration']
        self.assertTrue(a['projectedGradient'])
        self.assertEqual(a['gammaKernel'],'projected-pairs')
        self.assertEqual(a['jointInverseSteps'],2)
        self.assertEqual(a['isotopeSeedHits'],1)
        with patch.dict(os.environ,AETHER_GRADIENT_SEED='off'):
            independent=neo['calculate'](copy.deepcopy(q))
        self.assertTrue(independent['acceleration']['projectedGradient'])
        self.assertEqual(independent['acceleration']['isotopeSeedHits'],0)
        for key in ('clamped','H','D'):
            self.assertEqual(fast[key],independent[key])
        # Perturb one occupied coefficient on the initial D step. The
        # changed projector must invalidate the saved seed even for a
        # roundoff-sized mismatch. Keep the final electronic solve intact.
        first_d=1+sum(len(fast[k]['trace']) for k in ('clamped','H'))
        calls=0
        def change(*args):
            nonlocal calls
            calls+=1
            e,c=original(*args)
            if calls==first_d:
                c=c.copy()
                ix=np.unravel_index(np.abs(c).argmax(),c.shape)
                c[ix]=np.nextafter(c[ix],0.)
            return e,c
        original=neo['_orbitals']
        with patch.dict(neo['_solve'].__globals__,_orbitals=change):
            different=neo['calculate'](copy.deepcopy(q))
        self.assertGreater(calls,first_d)
        self.assertTrue(different['acceleration']['projectedGradient'])
        self.assertEqual(different['acceleration']['isotopeSeedHits'],0)
        self.compare(different['D'],independent['D'])
        for ref in (dense,slow):
            self.assertFalse(ref['acceleration']['projectedGradient'])
            self.assertEqual(ref['fftMesh'],fast['fftMesh'])
            for k in ('clamped','H','D'):
                self.compare(fast[k],ref[k])
        trial=neo['_solve'](*neo['validate'](q),trial_isotope='D')
        self.assertEqual(set(trial),{'D','_clampedCycles'})
        self.compare(trial['D'],fast['D'])


if __name__=='__main__':
    unittest.main()
