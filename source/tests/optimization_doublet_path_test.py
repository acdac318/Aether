"""Neutral UHF optimization, near-projector response and fallback behavior."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch
import numpy as np
from pyscf import lib, gto, scf
import scipy

bridge = Path(__file__).resolve().parents[1] / 'bridge'
jobs = runpy.run_path(str(bridge/'jobs.py'))
api = jobs['_molecular_scf']()


def request():
    return dict(method='uhf', task='opt', basis='sto-3g', charge=0,
                multiplicity=2, cores=1, memoryMB=768,
                atoms=[dict(el='N', x=0., y=0., z=0.),
                       dict(el='H', x=.99, y=.01, z=.04),
                       dict(el='H', x=-.28, y=.95, z=.01)],
                pyscf=dict(aetherSCF='auto', maxCycle=100, optSteps=90,
                           convTol=1.e-11, optGradientTol=1.e-5))


class DoubletPath(unittest.TestCase):
    def setUp(self):
        previous = lib.num_threads()
        lib.num_threads(1)
        self.addCleanup(lib.num_threads, previous)

    def test_spin_overlap_reuse_and_override(self):
        m = gto.M(atom="N 0 0 0; H 0 .802 .618; H 0 -.802 .618",
                  spin=1, basis="sto-3g", verbose=0)
        mf = scf.UHF(m)
        mf.chkfile = None
        mf, _, result = api['solve'](mf, target='response')
        self.assertTrue(mf.converged)
        self.assertAlmostEqual(mf.spin_square()[0], result['spinSquare'], places=12)
        self.assertFalse(api['PathMemory']().geometry_response)
        other = scf.UHF(m)
        other.get_ovlp = other.get_ovlp
        self.assertFalse(api['_reuse_metric'](other))

    @unittest.skipIf(np.lib.NumpyVersion(scipy.__version__) < '1.12.0', 'SciPy hess_inv0')
    def test_response_and_small_step(self):
        def run(enabled):
            with patch.dict(os.environ, AETHER_OPT_METRIC='bond',
                            AETHER_PATH_METRIC='on', AETHER_DOUBLE_PATH=enabled):
                os.environ.pop('AETHER_HF_RESPONSE', None)
                return jobs['run'](request(), verbose=0)
        old = run('off')
        new = run('on')
        for r in (old, new):
            self.assertTrue(r['optimizationConverged'] and r['converged'])
            self.assertLessEqual(r['maxGradientHaBohr'], 1.e-5)
            self.assertLess(abs(r['spinSquare']-.75), .1)
            self.assertEqual(r['execution']['aether']['trajectoryAlerts'], 0)
        self.assertLess(abs(new['energy']-old['energy']), 1.e-9)
        self.assertEqual(new['execution']['optimization']['metric'], 'bond-center-of-mass')
        final = new['execution']['aether']
        if any(row.get('orbitalNewton') for row in final['trace']):
            self.assertTrue(final['orbitalResponse']['verified'])
        self.assertTrue(final['trace'][-1]['verification'])


if __name__ == '__main__':
    unittest.main()
