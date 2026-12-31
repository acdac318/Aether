"""Large-grid sine-transform checks without a second electronic calculation."""
import json
import os
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'bridge'))
import observation_esipt as es


def example(**options):
    job = json.loads((ROOT/'examples/hbq-transfer.json').read_text(encoding='utf-8'))
    job['settings'].update(options)
    return job


class WideFallback(unittest.TestCase):
    def test_unsupported_grid_and_older_library_keep_requested_grid(self):
        data = example()['model']
        for grid in (510, 511, 512, 1023, 2047):
            m = es.prepare(data, es.MASS['H'], grid)
            initial = es.sample(m['w'], 0, 0, 0)
            old = SimpleNamespace(aether_esipt_v1=None)
            with patch.object(es._backend(), 'library', return_value=old) as load:
                self.assertIsNone(es._native_evolve(m, initial, .02, 4, 1, data['bath']))
                self.assertEqual(load.called, grid in (511, 1023, 2047))
        job = example(grid=511, replicas=0, temperatureK=0, steps=10, stride=1)
        with patch.object(es._backend(), 'library', return_value=old):
            actual = es.compute(job)
        with patch.dict(os.environ, AETHER_OBSERVATION_NATIVE='0'):
            self.assertEqual(actual, es.compute(job))


class WideTrajectories(unittest.TestCase):
    def setUp(self):
        if not hasattr(es._backend().library(), 'aether_esipt_wide_v1'):
            self.skipTest('Wide ESIPT library unavailable')

    def test_sine_mode_superposition_and_scratch_boundaries(self):
        # Zero forces and flat potential. Use the exact propagator on a
        # superposition of low, middle and near-Nyquist sine eigenmodes.
        data = example()['model']
        data['bath']['gradients'] = np.zeros_like(data['bath']['gradients'])
        for grid in (511, 1023, 2047):
            with self.subTest(grid=grid):
                m = es.prepare(data, es.MASS['D'], grid)
                m['v'].fill(0.)
                modes = np.array([1, 6, grid//2, grid-1])
                x = np.arange(1, grid+1)
                basis = np.sin(np.pi/(grid+1)*np.outer(modes, x))*np.sqrt(2./(grid+1))
                m['psi'] = basis.sum(axis=0)*.5
                initial = es.sample(m['w'], 0, 0, 0)
                samples = np.arange(17)*.001
                phases = np.exp(-1j/es.HBAR*np.outer(samples, m['kinetic'][modes-1]))
                expected = abs(.5*phases @ basis)**2 @ m['obs']
                target = 21*(grid+1)
                allocate = np.empty
                guards = []
                def checked(size, *args, **kwargs):
                    if isinstance(size, int) and size == target:
                        a = np.full(target+32, 271828., dtype=np.float64)
                        a[16:-16] = np.nan
                        guards.append(a)
                        return a[16:-16]
                    return allocate(size, *args, **kwargs)
                with patch.object(es.np, 'empty', side_effect=checked):
                    trace, drift, _ = es._native_evolve(m, initial, .001, 16, 1, data['bath'])
                self.assertEqual(len(guards), 1)
                np.testing.assert_array_equal(guards[0][:16], 271828.)
                np.testing.assert_array_equal(guards[0][-16:], 271828.)
                np.testing.assert_allclose(trace[:,0], expected, atol=2e-13, rtol=0)
                self.assertLess(drift, 2e-13)

    def test_finite_bath_and_parallel_determinism(self):
        job = example(grid=511, steps=130, replicas=4, stride=5)
        with patch.dict(os.environ, AETHER_OBSERVATION_THREADS='4'), \
                patch.object(es, 'evolve', side_effect=AssertionError('Unexpected fallback')):
            expected = es.compute(dict(job, cores=1))
            actual = es.compute(dict(job, cores=4))
        self.assertEqual(expected, actual)
        for label in es.MASS:
            ref = es.propagate(job['model'], label, job['settings'], reference=True)
            np.testing.assert_allclose(actual[label]['trace'], ref['trace'], rtol=0, atol=2.e-13)
            self.assertAlmostEqual(actual[label]['energyDriftEV'], ref['energyDriftEV'],
                                   delta=4.e-13)
