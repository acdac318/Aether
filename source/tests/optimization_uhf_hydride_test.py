"""Real open-shell relaxations, occupied-space rollback and explicit-start guards."""
from pathlib import Path
import os
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
import scipy

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1] / 'bridge/jobs.py'))


def spec(rows, multiplicity):
    return dict(task='opt', method='uhf', basis='6-31g', charge=0, multiplicity=multiplicity,
                cores=1, memoryMB=768, atoms=[dict(el=e, x=x, y=y, z=z) for e,x,y,z in rows],
                pyscf=dict(maxCycle=100, optSteps=70, convTol=1e-11, optGradientTol=1e-5))


def triplet():
    return spec([('C',-.71,0,.04), ('C',.69,.01,.02), ('H',-1.28,.99,.01),
                 ('H',-1.27,-.9,-.19), ('H',1.19,.03,.91), ('H',1.29,.01,-.92)], 3)


@unittest.skipUnless(sys.platform == 'win32' and pyscf.__version__ == '2.15.1'
                     and np.lib.NumpyVersion(scipy.__version__) >= '1.12.0', 'Windows UHF optimizer')
class OpenHydrides(unittest.TestCase):
    def setUp(self):
        env = patch.dict(os.environ, AETHER_UHF_HYDRIDE='auto', AETHER_OPT_METRIC='auto',
                         AETHER_UHF_OPT='auto', AETHER_INTERNAL_OPT='auto', AETHER_SMALL_IP='auto',
                         AETHER_HF_GRADIENT='auto')
        env.start()
        self.addCleanup(env.stop)

    def test_dispatch(self):
        class ReachedOptimizer(Exception):
            pass

        def dispatch(q):
            flags = []
            def capture(mol, solve, steps, assets, corr, audit, **kw):
                flags.append(bool(kw['internal'] and audit.get('uhfBranch', {}).get('hydrideChart')))
                raise ReachedOptimizer

            with patch.dict(jobs['run'].__globals__, optimize=capture), self.assertRaises(ReachedOptimizer):
                jobs['run'](q, verbose=0)
            return flags == [True]

        q = triplet()
        self.assertTrue(dispatch(q))
        for change in [dict(guess='minao'), dict(damping=.2), dict(convTol=1e-8)]:
            self.assertFalse(dispatch(dict(q, pyscf=dict(q['pyscf'], **change))))
        self.assertFalse(dispatch(dict(q, cores=2)))
        with patch.dict(os.environ, AETHER_UHF_HYDRIDE='off'):
            self.assertFalse(dispatch(q))

    def check_path(self, q):
        r = jobs['run'](q, verbose=0)
        ex = r['execution']
        branch = ex['uhfBranch']
        opt = ex['optimization']
        self.assertTrue(r['optimizationConverged'] and r['converged'])
        self.assertLessEqual(r['maxGradientHaBohr'], q['pyscf']['optGradientTol'])
        self.assertEqual(branch['checked'], len(r['trajectory']))
        self.assertEqual(opt['evaluations'], len(r['trajectory']) + opt['rejected'])
        self.assertEqual(ex['denseUHFCalls'], ex['scfCalls'])
        self.assertEqual(opt['coordinates'], 'redundant-internal')
        self.assertGreaterEqual(branch['minOccupiedOverlap'], .92)
        self.assertLess(branch['maxSpinExcess'], .1)
        self.assertLessEqual(ex['hydrideStationarity']['endpointResidual'], 1.e-9)
        return r

    def test_triplet_and_explicit_cold_check(self):
        q = triplet()
        r = self.check_path(q)
        self.assertEqual(r['execution']['positiveUHFTrials'], r['execution']['optimization']['evaluations'])
        cold = dict(q, atoms=r['atoms'], pyscf=dict(q['pyscf'], guess='minao'))
        check = jobs['run'](cold, verbose=0)
        self.assertNotIn('hydrideChart', check['execution'].get('uhfBranch', {}))
        self.assertAlmostEqual(r['energy'], check['energy'], places=9)
        self.assertLess(abs(r['spinSquare'] - check['spinSquare']), 1.e-5)

    def test_reject_large_torsion(self):
        q = spec([('C',-.75,.03,.01), ('N',.68,0,-.01), ('H',-1.15,1.02,0),
                  ('H',-1.13,-.54,.9), ('H',-1.1,-.48,-.88), ('H',1.25,.79,.08)], 2)
        r = self.check_path(q)
        opt = r['execution']['optimization']
        self.assertGreater(opt['overlapRejects'], 0)
        self.assertGreater(opt['rejected'], 0)
        self.assertNotIn('cartesianRestart', opt)
        self.assertNotIn('reviewOverlap', r['execution']['uhfBranch'])


class TrialIsolation(unittest.TestCase):
    def test_veto_preserves_geometry_and_bfgs_history(self):
        minimize = jobs['_internal_optimizer']()[0]
        x = np.array([[0.,0.,0.], [1.5,0.,0.]])
        seen, accepted = [], []
        state = {}

        def radial(y):
            seen.append(y.copy())
            v = y[1] - y[0]
            r = np.linalg.norm(v)
            g = (r - 1.46) * v/r
            return .5*(r-1.46)**2, np.array([-g,g])

        z,e,g,trace,ok = minimize('HH', x, radial, gmax=1.e-10, state=state,
                                  callback=lambda y,*_: accepted.append(y.copy()),
                                  trial_ok=lambda: False)
        self.assertFalse(ok)
        self.assertGreater(len(seen), 2)
        self.assertEqual(len(trace), 1)
        self.assertEqual(len(accepted), 1)
        np.testing.assert_array_equal(z, x)
        np.testing.assert_array_equal(accepted[0], x)
        self.assertIsNone(state['H'])
        self.assertLess(np.linalg.norm(seen[2]-x), np.linalg.norm(seen[1]-x))

    def test_hook_errors_propagate(self):
        minimize = jobs['_internal_optimizer']()[0]
        def trial():
            raise RuntimeError('trial check aborted')
        def harmonic(y):
            r = y[1] - y[0]
            return .5*r@r, np.array([-r,r])
        with self.assertRaisesRegex(RuntimeError, 'trial check aborted'):
            minimize('HH', [[0.,0.,0.],[1.5,0.,0.]], harmonic, trial_ok=trial)
