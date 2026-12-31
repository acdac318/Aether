"""Offline analytic and numerical checks of the fixed-endpoint model."""
import copy
import json
import os
from pathlib import Path
import runpy
from types import SimpleNamespace
import unittest
from unittest.mock import patch

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np
from scipy.constants import atomic_mass, electron_volt, hbar

ROOT = Path(__file__).resolve().parents[1]
engine = runpy.run_path(str(ROOT/'bridge'/'instanton.py'))
calculate = engine['calculate']
EXAMPLE = json.loads((ROOT/'examples'/'instanton.json').read_text(encoding='utf8'))


class Instanton(unittest.TestCase):
    def test_continuation_rechecks_forces_and_falls_back(self):
        j = dict(EXAMPLE, seedOffsetsFs=[{}], beadCounts=[33, 65, 129])
        result = calculate(j)
        _, surface = engine['inputs'](j)
        for label in ('H', 'D'):
            state = result[label]
            info = state['refinements'][-1]
            self.assertEqual(info['optimizerMessage'], 'Banded Newton continuation')
            self.assertLessEqual(info['newtonSteps'], 5)
            self.assertTrue(info['curvatureOK'])
            masses = np.asarray(state['massesU'])*engine['U']
            q = np.array(state['pathA'])
            value, grad, _, _ = engine['action'](surface, q, masses, info['dtFs'])
            self.assertEqual(info['actionOverHbar'], value)
            self.assertLessEqual(np.max(np.abs(grad)), 1.e-10)
            engine['factor_hessian'](surface, q, masses, info['dtFs'])
        def reject(*args):
            raise np.linalg.LinAlgError('unusable trial factorization')
        with patch.dict(calculate.__globals__, _continue_path=reject):
            retry = calculate(j)
        self.assertTrue(retry['converged'])
        for label in ('H','D'):
            self.assertAlmostEqual(result[label]['actionOverHbar'], retry[label]['actionOverHbar'], places=10)
            self.assertNotIn('Banded',retry[label]['refinements'][-1]['optimizerMessage'])
        with patch.dict(calculate.__globals__, _continue_path=None):
            self.assertFalse(calculate(dict(j, maxIterations=1))['converged'])

    def test_continuation_rejects_saddle_even_at_zero_force(self):
        # A zero gradient alone cannot certify a minimum.
        j, s = engine['inputs'](dict(kind='instanton', durationFs=500, beadCounts=[5,9],
            coordinates=[dict(label='q', massU=1., startA=-.4, endA=.4, barrierEV=.18),
                         dict(label='R', massU=12, startA=0, endA=0, forceEVPerA2=8)]))
        path = np.array([s.start, s.center, s.end])
        masses = s.mass*engine['U']
        initial = engine['action'](s, path, masses, 250.)
        self.assertEqual(np.max(np.abs(initial[1])), 0.)
        with self.assertRaises(np.linalg.LinAlgError):
            engine['_continue_path'](s, masses, path, initial, 250., 1.e-6, lambda: None)

    def test_independent_quartic_long_time(self):
        # Integral from -a to a of sqrt(2 m B) (1-q²/a²) dq.
        r = calculate(dict(kind='instanton', durationFs=120, beadCounts=[129, 257, 513],
                           coordinates=[dict(label='q', massU=1.007825, startA=-.4, endA=.4,
                                             barrierEV=.18, deuterate=True),
                                        dict(label='R', massU=12, startA=0, endA=0, forceEVPerA2=8)]))
        self.assertTrue(r['converged'])
        for name, mass in [('H', 1.007825), ('D', 2.014102)]:
            exact = 4/3 * .4e-10 * np.sqrt(2*mass*atomic_mass*.18*electron_volt)/hbar
            self.assertAlmostEqual(r[name]['actionOverHbar'], exact, delta=.0003)
            rows = r[name]['refinements']
            self.assertAlmostEqual(rows[1]['actionChange']/rows[2]['actionChange'], 4, delta=.05)
            self.assertEqual(r[name]['contributions'][1]['kineticFraction'], 0.)
            self.assertIsNone(r[name]['synchronicity']['spreadFs'])
        self.assertGreater(r['logAmplitudeRatioHD'], 0)

    def test_derivatives_and_curvature(self):
        j = copy.deepcopy(EXAMPLE)
        j['coordinates'].reverse()  # modes before transfers, mixed transfer directions
        _, s = engine['inputs'](j)
        q = np.random.default_rng(200).normal(size=(7, 4))*.21
        q[0], q[-1] = s.start, s.end
        v, g = s.evaluate(q)
        np.testing.assert_allclose(v[[0, -1]], 0., atol=1e-14)
        np.testing.assert_allclose(g[[0, -1]], 0., atol=1e-14)
        for e in np.eye(4)*1e-6:
            left, gl = s.evaluate(q-e)
            right, gr = s.evaluate(q+e)
            np.testing.assert_allclose((right-left)/2, g @ e, atol=1e-14)
            np.testing.assert_allclose((gr[4]-gl[4])/2, s.hessian(q[4]) @ e, atol=1e-14)
        action = engine['action']
        masses = s.mass * engine['U']
        dt = .7
        direction = np.ones_like(q)*1e-6
        direction[[0, -1]] = 0.
        gradient = action(s, q, masses, dt)[1]
        slope = (action(s, q+direction, masses, dt)[0]-action(s, q-direction, masses, dt)[0])/2
        self.assertAlmostEqual(slope, (gradient*direction[1:-1]).sum()*dt/engine['HBAR'], places=10)
        # Long time spent exactly at the joint barrier has a negative direction.
        q[1:-1] = s.center
        with self.assertRaises(np.linalg.LinAlgError):
            engine['factor_hessian'](s, q, masses, 50.)

    def test_refine_weak_translation_mode(self):
        # Reproduce an optimizer stopping very close to the long-time solution.
        # Its action has converged, but the small width error biases a soft mode.
        j, s = engine['inputs'](dict(kind='instanton', durationFs=120, beadCounts=[129, 257],
            coordinates=[dict(label='q', massU=1.007825, startA=-.4, endA=.4, barrierEV=.18),
                         dict(label='R', massU=12, startA=0, endA=0, forceEVPerA2=8)]))
        q = np.array(calculate(j)['H']['pathA'])
        q[:, 0] -= 6.e-8*q[:, 0]*(1-(q[:, 0]/.4)**2)
        masses, dt = s.mass*engine['U'], 120/256
        residual = engine['action'](s, q, masses, dt)[1]
        self.assertLess(np.abs(residual).max(), j['gradientToleranceEVPerA'])
        with self.assertRaises(np.linalg.LinAlgError):
            engine['factor_hessian'](s, q, masses, dt, shift=1.e-8)

        def stop_at_seed(objective, z, **options):
            return SimpleNamespace(x=z, nit=1, message='small objective change')

        refine = engine['refine']
        with patch.dict(refine.__globals__, minimize=stop_at_seed):
            info, path, _, _ = refine(s, masses, q, 257, j, float('inf'))
        self.assertTrue(info['stationary'])
        self.assertGreater(info['newtonSteps'], 0)
        self.assertLess(info['maxResidualEVPerA'], 1.e-10)
        engine['factor_hessian'](s, path, masses, dt, shift=1.e-8)

    def test_model_observables_and_seeds(self):
        r = calculate(EXAMPLE)
        json.dumps(r, allow_nan=False)
        self.assertTrue(r['converged'])
        self.assertEqual(r['physicalConvergence'], 'unresolved')
        for name in ('H', 'D'):
            path = r[name]
            self.assertEqual(len(path['attempts']), 3)
            self.assertEqual(len(path['pathA']), 257)
            for row, key in [(0, 'startA'), (-1, 'endA')]:
                self.assertEqual(path['pathA'][row], [c[key] for c in EXAMPLE['coordinates']])
            self.assertAlmostEqual(path['actionOverHbar'], path['kineticActionOverHbar'] + path['potentialActionOverHbar'])
            self.assertAlmostEqual(sum(path['groupKineticFractions'].values()), 1.)
            self.assertGreater(path['groupKineticFractions']['framework'], .01)
            self.assertGreater(path['synchronicity']['spreadFs'], .1)
            self.assertGreater(path['sampledPathBarrierEV'], 0)
            self.assertEqual(path['sampledPathBarrierEV'], max(path['potentialEV']))
            self.assertTrue(all(g['maxResidualEVPerA'] < 1e-6 for g in path['refinements']))
            self.assertTrue(all(a['converged'] for a in path['attempts']))
        self.assertAlmostEqual(r['logAmplitudeRatioHD'], r['D']['actionOverHbar']-r['H']['actionOverHbar'])

    def test_active_36_coordinates(self):
        extra = [dict(label=f'm{i}', massU=12+i, startA=0, endA=0,
                      forceEVPerA2=8, shiftsA={'H1': .01}) for i in range(32)]
        r = calculate(dict(EXAMPLE, coordinates=EXAMPLE['coordinates']+extra,
                           seedOffsetsFs=[{}], beadCounts=[33, 65, 129]))
        self.assertTrue(r['converged'])
        for name in ('H', 'D'):
            self.assertEqual(np.shape(r[name]['pathA']), (129, 36))
            self.assertTrue(all(c['kineticFraction'] > 0 for c in r[name]['contributions']))
            self.assertAlmostEqual(sum(c['kineticFraction'] for c in r[name]['contributions']), 1.)

    def test_all_transfer_and_linear_start(self):
        coords = [dict(label=label, massU=1., startA=-.3, endA=.3, barrierEV=.1) for label in ('a', 'b')]
        r = calculate(dict(kind='instanton', coordinates=coords, durationFs=40,
                           couplings=[dict(a='a', b='b', strengthEV=.2)], initialPathA=[[-.3]*2, [.3]*2]))
        self.assertNotIn('D', r)
        self.assertTrue(r['converged'])
        self.assertIsNone(r['logAmplitudeRatioHD'])
        self.assertAlmostEqual(r['H']['synchronicity']['spreadFs'], 0, places=5)
        self.assertAlmostEqual(r['H']['contributions'][0]['kineticFraction'], .5)
        first = r['H']['refinements'][0]
        self.assertLess(first['actionOverHbar'], first['initialActionOverHbar'])

    def test_unresolved_refinement(self):
        r = calculate(dict(EXAMPLE, seedOffsetsFs=[{}], beadCounts=[33, 65], actionTolerance=1e-5))
        self.assertFalse(r['converged'])
        self.assertIsNone(r['logAmplitudeRatioHD'])
        r = calculate(dict(EXAMPLE, seedOffsetsFs=[{}], beadCounts=[33, 65], maxIterations=1))
        self.assertFalse(r['converged'])
        self.assertFalse(r['H']['refinements'][-1]['stationary'])

    def test_invalid_inputs(self):
        for override in [dict(coordinates=[]), dict(kind='rate'), dict(durationFs=float('nan')),
                         dict(beadCounts=[33, 33]), dict(beadCounts=[65]), dict(beadCounts=[True, 65]),
                         dict(temperatureK=300), dict(seedOffsetsFs=[{'R': 1}]), dict(memoryMB=0),
                         dict(couplings=[dict(a='H1', b='R', strengthEV=1)]), dict(initialPathA=[[0]*4]*2)]:
            with self.subTest(override=override), self.assertRaises(ValueError):
                calculate(dict(EXAMPLE, **override))
        for index, change in [(0, dict(massU=0)), (0, dict(label='H2')), (2, dict(deuterate=True)),
                              (2, dict(shiftsA={'X': .01})), (0, dict(barrierEV=-1)), (1, dict(endA=.35))]:
            j = copy.deepcopy(EXAMPLE)
            j['coordinates'][index].update(change)
            with self.subTest(change=change), self.assertRaises(ValueError):
                calculate(j)
        with patch('time.perf_counter', side_effect=[0, 2]), self.assertRaisesRegex(ValueError, 'deadline'):
            calculate(dict(EXAMPLE, maxSeconds=1))


if __name__ == '__main__':
    unittest.main()
