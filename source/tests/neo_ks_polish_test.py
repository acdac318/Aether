"""Tangent accuracy for small proton gaps and accepted-step RKS transfers."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__

root = Path(__file__).resolve().parents[1]
compute = runpy.run_path(str(root/'bridge/theory.py'))['calculate']
geometry = compute.__globals__['_engine']('neo_geometry.py')


class ProtonPolish(unittest.TestCase):
    def test_small_force_can_leave_large_density_residual(self):
        # A gap of .01 Ha magnifies a 7.2e-13 orbital residual by two
        # orders of magnitude even in an orthonormal two-function basis.
        grid = (np.ones(2), np.zeros((2,1)), np.eye(2))
        target = np.diag([1., 0.])
        y = np.array([1., 7.2e-11])
        initial = np.outer(y,y)
        self.assertGreater(np.linalg.norm(initial-target), 1e-10)
        result = geometry['neo']['_minimize_proton'](
            grid,np.ones((1,1)),dict(s=np.eye(2)),initial,np.diag([0.,.01]),'epc17-2')
        self.assertLess(np.linalg.norm(result-target), 1e-12)
        self.assertAlmostEqual(np.trace(result), 1., places=14)


@unittest.skipUnless(__version__=='2.15.1', 'Automatic solver needs PySCF 2.15.1')
class AcceptedStep(unittest.TestCase):
    def test_pbe0_optimization_and_cold_gradient(self):
        q = dict(kind='NEO-DFT',basis='sto-3g',method='pbe0',epc='none',
                 atoms=[dict(el='Li',x=0,y=0,z=0),dict(el='H',x=0,y=0,z=1.77)],
                 nuclei=[dict(atom=2,isotope='H')],cores=1)
        with patch.dict(os.environ, AETHER_NEO_AUTO_KS='1', AETHER_JOINT_NEO='1',
                        AETHER_NEO_OPT_PATH='auto', AETHER_NEO_JOINT_GEOMETRY='1'):
            result = compute(dict(q,neoOptimize=True),advanced=True)
            trace = result['neoGeometry']['clampedPath']
            self.assertGreater(trace['projected'],0)
            self.assertEqual(result['trace'][-1]['stage'],'full-verification')
            self.assertLessEqual(result['maxGradientHaBohr'],3e-5)
            cold = compute(dict(q,atoms=result['atoms'],gradient=True),advanced=True)
            self.assertNotIn('clampedPath',cold['neoGeometry'])
            self.assertAlmostEqual(cold['energyHa'],result['energyHa'],delta=2e-10)
            np.testing.assert_allclose(cold['gradientHaBohr'],result['gradientHaBohr'],
                                       rtol=0,atol=1e-8)
