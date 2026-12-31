"""Optional H/D kernels, independent numerical controls and dense fallback."""
import json
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bridge'))
import observation_esipt as es
native = es._backend()


def hbq(**settings):
    job = json.loads((ROOT / 'examples/hbq-transfer.json').read_text(encoding='utf-8'))
    job['settings'].update(settings)
    return job


class TransferFallback(unittest.TestCase):
    def test_disabled_and_unsupported_grids(self):
        for grid in (63, 64):
            with self.subTest(grid=grid):
                job = hbq(grid=grid, steps=30, replicas=3)
                with patch.dict(os.environ, AETHER_OBSERVATION_NATIVE='0'):
                    expected = es.compute(job)
                with patch.object(native, 'library', return_value=None) as load:
                    actual = es.compute(job)
                self.assertEqual(actual, expected)
                self.assertEqual(load.called, grid == 63)
                for label in es.MASS:
                    ref = es.propagate(job['model'], label, job['settings'], reference=True)
                    np.testing.assert_allclose(actual[label]['trace'], ref['trace'], rtol=0, atol=2e-13)

    def test_failed_kernel_recomputes_complete_trajectories(self):
        job = hbq(steps=30, replicas=3)
        with patch.dict(os.environ, AETHER_OBSERVATION_NATIVE='0'):
            expected = es.compute(job)
        with patch.object(native, 'library') as load:
            kernel = load.return_value.aether_esipt_v1
            kernel.return_value = 3
            self.assertEqual(es.compute(job), expected)
            self.assertEqual(kernel.call_count, 2)

    def test_inconsistent_spline_stays_dense(self):
        data = hbq()['model']
        m = es.prepare(data, es.MASS['H'], 63)
        m['f'][20, 3] += 1.e-7
        initial = es.sample(m['w'], 0, 0, 0)
        with patch.object(native, 'library') as load:
            self.assertIsNone(es._native_evolve(m, initial, .04, 40, 4, data['bath']))
            load.return_value.aether_esipt_v1.assert_not_called()

    def test_cpu_budget(self):
        for bad in (0, -2, True, 1.5):
            with self.assertRaisesRegex(ValueError, 'CPU budget'):
                es.compute(dict(hbq(steps=10), cores=bad))
        cpu = 'process_cpu_count' if hasattr(os, 'process_cpu_count') else 'cpu_count'
        with patch.object(os, cpu, return_value=8), patch.object(native, '_workers') as workers:
            with patch.dict(os.environ, AETHER_OBSERVATION_THREADS='6'):
                self.assertIsNone(native.pool(10, cores=1))
                self.assertIsNone(native.pool(1, cores=8))
                workers.assert_not_called()
                for count, cores, limit in ((10, 2, 2), (3, 8, 3), (12, 9, 6)):
                    native.pool(count, cores)
                    workers.assert_called_with(os.getpid(), limit)
            with patch.dict(os.environ, AETHER_OBSERVATION_THREADS='invalid'):
                self.assertIsNone(native.pool(10))


class NativeTransfer(unittest.TestCase):
    def setUp(self):
        if not hasattr(native.library(), 'aether_esipt_v1'):
            self.skipTest('Optional ESIPT library unavailable')

    def test_grids_and_stride_against_unfused_steps(self):
        data = hbq()['model']
        # Exercise both small and large phase advances, including the 255 grid.
        for grid, dt in ((31, .02), (63, .04), (127, .02), (255, .08)):
            with self.subTest(grid=grid):
                m = es.prepare(data, es.MASS['H'], grid)
                initial = es.sample(m['w'], 3, 298.15, 1234)
                original = np.array(initial)
                args = m, initial, dt, 96
                ref, _, energy = es.evolve(*args, 1, fuse=False)
                dense, drift, actual = es._native_evolve(*args, 1, data['bath'])
                sparse, _, _ = es._native_evolve(*args, 8, data['bath'])
                np.testing.assert_array_equal(initial, original)
                np.testing.assert_array_equal(sparse, dense[::8])
                np.testing.assert_allclose(dense, ref, rtol=0, atol=3e-13)
                self.assertLess(drift, 4e-13)
                self.assertAlmostEqual(actual, energy, delta=4e-13)

    def test_nonuniform_four_mode_bath_against_coupled_ode(self):
        data = hbq()['model']
        x = np.array([-.48, -.15, .2, .72, 1.12])
        f = np.column_stack((.01-.1*x, .04*x*x, .05*x, .025*x**3))
        data['bath'] = dict(xA=x, omegaPerFs=[.05, .13, .21, .35], gradients=f)
        m = es.prepare(data, es.MASS['H'], 31)
        initial = np.array([[[.1, -.2, .05, .16]], [[.06, .01, .02, -.03]]])
        y0 = np.r_[m['psi'], initial.ravel()].astype(complex)
        t = es.HBAR**2 / (2*m['mass']*es.U*m['dx']**2)
        h = np.diag(2*t+m['v']) - t*(np.eye(31, k=1)+np.eye(31, k=-1))

        def rhs(_, y):
            psi, q, p = y[:31], y[31:35].real, y[35:].real
            return np.r_[-1j*(h@psi+(m['f']@q)*psi)/es.HBAR, p,
                         -m['w']**2*q-abs(psi)**2@m['f']]

        ref = solve_ivp(rhs, (0., 3.), y0, method='DOP853', rtol=1e-12, atol=1e-14)
        self.assertTrue(ref.success)
        expected = abs(ref.y[:31, -1])**2 @ m['obs']
        errors = []
        for steps in (150, 300):
            z, _, _ = es._native_evolve(m, initial, 3./steps, steps, 10, data['bath'])
            errors.append(np.max(abs(z[-1, 0]-expected)))
        self.assertLess(errors[1], .26*errors[0])
        self.assertLess(errors[1], 1e-6)

    def test_paired_isotopes_reproducible_across_budgets(self):
        job = hbq(steps=400, stride=8, replicas=4, seed=147)
        with patch.dict(os.environ, AETHER_OBSERVATION_THREADS='4'), \
                patch.object(es, 'evolve', side_effect=AssertionError('Unexpected fallback')):
            out = es.compute(dict(job, cores=1))
            other = es.compute(dict(job, settings=dict(job['settings'], seed=148), cores=2))
            self.assertEqual(out, es.compute(dict(job, cores=2)))
        for label in es.MASS:
            self.assertNotEqual(out[label]['finalPopulation'], other[label]['finalPopulation'])
            ref = es.propagate(job['model'], label, job['settings'], reference=True)
            self.assertIsNotNone(ref['transfer63Fs'])
            np.testing.assert_allclose(out[label]['trace'], ref['trace'], rtol=0, atol=1e-12)
            for key, value in ref.items():
                if isinstance(value, float):
                    self.assertAlmostEqual(out[label][key], value, delta=1e-11, msg=key)
                elif key != 'trace':
                    self.assertEqual(out[label][key], value)

    def test_zero_replicas_ignore_seed(self):
        job = hbq(steps=50, temperatureK=0, replicas=0)
        with patch.object(es, 'evolve', side_effect=AssertionError('Unexpected fallback')):
            expected = es.compute(job)
            job['settings']['seed'] += 1
            self.assertEqual(expected, es.compute(job))
        for label in es.MASS:
            self.assertIsNone(expected[label]['maxPopulationSE'])


if __name__ == '__main__':
    unittest.main()
