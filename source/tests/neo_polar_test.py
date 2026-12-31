"""Projected NEO-HF predictor must pass an unscaled, independent SCF."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import lib, scf

calculate = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/theory.py'))['calculate']
request = dict(kind='NEO-HF', basis='6-31g**', cores=1, gradient=True,
               atoms=[dict(el='O', x=0, y=0, z=0), dict(el='H', x=.04, y=.768, z=.586),
                      dict(el='H', x=-.02, y=-.77, z=.592)],
               nuclei=[dict(atom=i, isotope='H') for i in (2,3)])


def solve(**changes):
    return calculate(copy.deepcopy(dict(request, **changes)), advanced=True)


@unittest.skipUnless(hasattr(scf.hf.RHF,'check_linear_dependency'),'joint HF unavailable')
class PolarizedPredictor(unittest.TestCase):
    def setUp(self):
        env = patch.dict(os.environ, AETHER_NEO_POLAR_DIIS='auto', AETHER_JOINT_NEO='1',
                         AETHER_NEO_JOINT_GEOMETRY='1', AETHER_NEO_OPT_PATH='auto')
        env.start()
        self.addCleanup(env.stop)
        lib.num_threads(1)

    def test_verified_polarized_and_cold(self):
        fast = solve()
        first, last = fast['trace']
        self.assertEqual(first['jointNuclearWeight'],10)
        self.assertEqual(first['jointHistoryLimit'],11)
        self.assertLess(first['jointCommutator'],2e-10)
        self.assertEqual(last['stage'],'full-verification')
        for key in ('electronicGradient','nuclearResidual','deltaDensity'):
            self.assertLess(last[key],1e-8)
        with patch.dict(os.environ,AETHER_NEO_JOINT_GEOMETRY='0'):
            cold = solve()
        self.assertAlmostEqual(fast['energyHa'],cold['energyHa'],delta=2e-11)
        np.testing.assert_allclose(fast['gradientHaBohr'],cold['gradientHaBohr'],atol=1.e-8,rtol=0)
        self.assertNotIn('jointNuclearWeight',solve(basis='6-31g')['trace'][0])

    def test_reduced_fit_preserves_progress_history(self):
        original = np.linalg.lstsq
        dropped = []
        def oversized(a, b, *args, **kwargs):
            out = original(a,b,*args,**kwargs)
            if (not dropped and b.ndim==1 and a.shape[1]>=6 and a.shape[0]>500
                    and np.linalg.norm(b)<1.e-4):
                dropped.append(True)
                return (np.full_like(out[0], 30.), *out[1:])
            return out
        with patch.object(np.linalg, 'lstsq', oversized):
            actual = solve()
        self.assertTrue(dropped)
        self.assertGreaterEqual(actual['trace'][0]['jointHistoryDrops'],1)
        self.assertEqual(actual['trace'][-1]['stage'],'full-verification')
        self.assertAlmostEqual(actual['energyHa'],solve()['energyHa'],delta=2.e-11)

    def test_polarized_diatomic_transfer(self):
        job = dict(atoms=[dict(el='Li',x=0,y=0,z=0),dict(el='H',x=0,y=0,z=1.77)],
                   nuclei=[dict(atom=2,isotope='D')])
        with patch.dict(os.environ,AETHER_OPT_METRIC='identity'):
            fast = solve(**job, neoOptimize=True, gradient=False)
        with patch.dict(os.environ,AETHER_OPT_METRIC='auto'):
            radial = solve(**job, neoOptimize=True, gradient=False)
        self.assertEqual(radial['neoGeometry']['clampedPath']['metric'],'radial')
        self.assertLess(abs(radial['energyHa']-fast['energyHa']),1.e-8)
        self.assertLessEqual(radial['maxGradientHaBohr'],3.e-5)
        path = fast['neoGeometry']['clampedPath']
        self.assertEqual(path['metric'],'identity')
        self.assertGreater(path['projected'],0)
        with patch.dict(os.environ,AETHER_NEO_POLAR_DIIS='off'):
            cold = solve(**dict(job, atoms=fast['atoms']))
        self.assertNotIn('jointNuclearWeight',cold['trace'][0])
        self.assertAlmostEqual(fast['energyHa'],cold['energyHa'],delta=2.e-11)
        np.testing.assert_allclose(fast['gradientHaBohr'],cold['gradientHaBohr'],atol=1.e-8,rtol=0)
