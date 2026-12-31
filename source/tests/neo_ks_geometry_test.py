"""Closed-shell RKS proposal, independent verification and exact nested restart."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__


ROOT = Path(__file__).resolve().parents[1]
calculate = runpy.run_path(str(ROOT/'bridge/theory.py'))['calculate']
H2 = dict(kind='NEO-DFT', method='pbe0', basis='sto-3g', cores=1, gradient=True,
          atoms=[dict(el='H', x=0, y=0, z=z) for z in (0., .85)],
          nuclei=[dict(atom=2, isotope='H')])


@unittest.skipUnless(__version__ == '2.15.1', 'Version-specific RKS predictor')
class KSGeometry(unittest.TestCase):
    def setUp(self):
        flags = patch.dict(os.environ, AETHER_NEO_AUTO_KS='1', AETHER_JOINT_NEO='1',
                           AETHER_NEO_JOINT_GEOMETRY='1', AETHER_PACKED_MIXED='1')
        flags.start()
        self.addCleanup(flags.stop)

    def solve(self, **kw):
        return calculate(copy.deepcopy(dict(H2, **kw)), advanced=True)

    def test_epc_gradient_and_guards(self):
        ref = self.solve(neoDftSolver='standard')
        with patch.dict(os.environ, AETHER_NEO_JOINT_GEOMETRY='off'):
            self.assertEqual(self.solve(), ref)
        self.assertEqual(self.solve(maxCycle=22), ref)
        trial = self.solve()
        self.assertEqual(trial['neoDftSolver'], 'semi-verified')
        a,b = trial['trace']
        self.assertEqual(a['stage'], 'epc-predictor')
        self.assertEqual(b['stage'], 'full-verification')
        self.assertTrue(b['packedMixed'])
        self.assertLess(b['epcPotentialResidual'], 1e-9)
        self.assertLess(abs(trial['energyHa'] - ref['energyHa']), 2e-10)
        np.testing.assert_allclose(trial['gradientHaBohr'], ref['gradientHaBohr'], rtol=0, atol=1e-8)
        np.testing.assert_allclose(trial['nuclei'][0]['centroidA'], ref['nuclei'][0]['centroidA'],
                                   rtol=0, atol=1e-8)
        stretched = [dict(H2['atoms'][0]), dict(H2['atoms'][1], z=1.2)]
        self.assertNotIn('neoDftSolver', self.solve(atoms=stretched, epc='none'))

    def test_verified_force_and_cold_restart(self):
        ref = self.solve(epc='none', neoDftSolver='standard')
        trial = self.solve(epc='none')
        self.assertEqual(trial['neoDftSolver'], 'joint-verified')
        np.testing.assert_allclose(trial['gradientHaBohr'], ref['gradientHaBohr'], rtol=0, atol=1e-8)
        geom = calculate.__globals__['_engine']('neo_geometry.py')
        scope = geom['neo']['mean_field'].__globals__
        seed = scope['_joint_seed']
        def corrupt(*args, **kwargs):
            proposal = seed(*args, **kwargs)
            proposal[2]['energyHa'] += .01
            return proposal
        for bad in (corrupt, lambda *args, **kwargs: None):
            with patch.dict(scope, _joint_seed=bad):
                out = self.solve(epc='none')
                self.assertEqual(out.pop('neoDftSolver'), 'standard-fallback')
                self.assertEqual(out, ref)
