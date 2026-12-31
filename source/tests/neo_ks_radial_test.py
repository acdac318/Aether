"""A radial inverse affects only trial proposals, never the NEO gradient."""
import copy
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__

compute = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/theory.py'))['calculate']


@unittest.skipUnless(__version__ == '2.15.1','Automatic RKS predictor')
class KSRadial(unittest.TestCase):
    def test_deuteride_and_cold_state(self):
        q = dict(kind='NEO-DFT', method='b3lyp', epc='mass-epc17-2', basis='sto-3g',
                 atoms=[dict(el='F',x=0,y=0,z=0),dict(el='H',x=0,y=0,z=1.02)],
                 cores=1, memoryMB=768, nuclei=[dict(atom=2,isotope='D')])
        with patch.dict(os.environ,AETHER_NEO_OPT_PATH='auto',AETHER_NEO_AUTO_KS='1',
                        AETHER_JOINT_NEO='1',AETHER_NEO_JOINT_GEOMETRY='1',
                        AETHER_OPT_METRIC='auto',AETHER_NEO_KS_RADIAL='auto'):
            a = compute(dict(copy.deepcopy(q),neoOptimize=True),advanced=True)
            self.assertEqual(a['neoGeometry']['clampedPath']['metric'],'radial')
            self.assertEqual(a['trace'][-1]['stage'],'full-verification')
            self.assertLessEqual(a['maxGradientHaBohr'],3.e-5)
            with patch.dict(os.environ,AETHER_NEO_KS_RADIAL='off',AETHER_GRID_ORDER='off'):
                b = compute(dict(copy.deepcopy(q),atoms=a['atoms'],neoOptimize=True),advanced=True)
            self.assertEqual(b['neoGeometry']['clampedPath']['metric'],'identity')
            self.assertEqual(b['neoGeometry']['acceptedSteps'],0)
            self.assertLess(abs(a['energyHa']-b['energyHa']),2.e-10)
            np.testing.assert_allclose(a['gradientHaBohr'], b['gradientHaBohr'], atol=1.e-8, rtol=0.)
            np.testing.assert_allclose(a['nuclei'][0]['densityAO'], b['nuclei'][0]['densityAO'], atol=1.e-8, rtol=0.)
