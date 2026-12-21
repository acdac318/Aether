"""Offline tests of ordered transfer starts, coalescence and isotope comparisons."""
import copy
import json
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
engine = runpy.run_path(str(ROOT/'bridge'/'transfer_routes.py'))
calculate = engine['calculate']
EXAMPLE = json.loads((ROOT/'examples'/'transfer-routes.json').read_text(encoding='utf8'))


def small_job():
    j = copy.deepcopy(EXAMPLE)
    j['surface']['beadCounts'] = [33, 65, 129]
    return j


class TransferRoutes(unittest.TestCase):
    def test_automatic_starts_and_collapse(self):
        r = calculate(EXAMPLE)
        self.assertTrue(r['converged'])
        self.assertTrue(r['allOrdersSeeded'])
        self.assertEqual(r['format'], 'aether.transfer-routes.v1')
        self.assertEqual(len(r['starts']), 3)
        self.assertEqual(len(r['table']['rows']), 6)
        self.assertEqual(len(r['chart']['series']), 2)
        self.assertFalse(r['comparison']['possibleOrderChange'])
        self.assertGreater(r['comparison']['deltaActionDMinusH'], 0.)
        json.dumps(r, allow_nan=False)
        for isotope in ('H', 'D'):
            state = r[isotope]
            self.assertEqual(state['collapsedStarts'], 1)
            self.assertEqual(state['competitiveRoutes'], [1])
            self.assertEqual([a['route'] for a in state['attempts']], [1, 2, 1])
            self.assertEqual(len(state['routes']), 2)
            best, alternate = state['routes']
            self.assertEqual(best['crossingGroups'], [['H2'], ['H1']])
            self.assertEqual(alternate['crossingGroups'], [['H1'], ['H2']])
            self.assertGreater(alternate['deltaActionOverHbar'], .05)
            self.assertEqual(len(best['pathA']), 257)
            self.assertEqual(set(best['starts']), {0, 2})
            for attempt in state['attempts']:
                self.assertLessEqual(attempt['distanceA'], r['settings']['pathToleranceA'])
                self.assertEqual(len(attempt['refinements']), 4)

    def test_selective_isotope_changes_best_order(self):
        j = small_job()
        j['surface']['coordinates'][1]['deuterate'] = False
        r = calculate(j)
        self.assertTrue(r['converged'])
        self.assertTrue(r['comparison']['possibleOrderChange'])
        self.assertEqual(r['comparison']['status'], 'different-crossing-groups')
        self.assertEqual(r['H']['routes'][0]['crossingGroups'], [['H2'], ['H1']])
        self.assertEqual(r['D']['routes'][0]['crossingGroups'], [['H1'], ['H2']])
        self.assertEqual(r['D']['routes'][0]['massesU'], [2.014102, 1.007825, 40.])

    def test_tie_and_failed_search_do_not_infer_switch(self):
        j = small_job()
        j['surface']['actionTolerance'] = .1
        r = calculate(j)
        self.assertTrue(r['converged'])
        self.assertEqual(r['comparison']['status'], 'ambiguous')
        self.assertIsNone(r['comparison']['possibleOrderChange'])
        self.assertEqual(r['D']['competitiveRoutes'], [1, 2])
        j['surface']['maxIterations'] = 1
        r = calculate(j)
        self.assertFalse(r['converged'])
        self.assertIsNone(r['H']['bestRoute'])
        self.assertIsNone(r['comparison']['possibleOrderChange'])
        self.assertTrue(all(a['route'] is None for a in r['H']['attempts']))

    def test_custom_order_and_no_substitution(self):
        j = small_job()
        j.update(cores=2, memoryMB=768, maxSeconds=60)
        j['surface']['memoryMB'] = 512
        j['orders'] = [['H2', 'H1']]
        for c in j['surface']['coordinates']:
            c.pop('deuterate', None)
        r = calculate(j)
        self.assertTrue(r['converged'])
        for key in ('cores', 'memoryMB', 'maxSeconds'):
            self.assertEqual(r['settings']['surface'][key], j[key])
        self.assertNotIn('D', r)
        self.assertEqual(r['comparison']['status'], 'no-deuteration')
        self.assertFalse(r['allOrdersSeeded'])
        self.assertEqual(r['starts'][1]['offsetsFs'], {'H2': -7., 'H1': 7.})
        self.assertEqual(len(r['H']['routes']), 1)
        self.assertEqual(r['H']['collapsedStarts'], 1)

    def test_bounded_permutations(self):
        for n, limit, expected in [(2, 12, 2), (3, 12, 6), (4, 12, 12), (36, 3, 3)]:
            labels = [f'H{i}' for i in range(n)]
            orders = list(engine['ordered_starts'](labels, limit))
            self.assertEqual(len(set(orders)), expected)
            self.assertEqual(orders[0], tuple(labels))
            self.assertEqual(orders[1], tuple(reversed(labels)))
            for order in orders:
                self.assertEqual(set(order), set(labels))

    def test_path_alignment_and_crossing_groups(self):
        def shifted(t):
            points = np.clip(np.arange(9)-t, -1, 1)
            return dict(pathA=np.column_stack([points, points]),
                        synchronicity=dict(firstHalfCrossingFs={'a': t, 'b': t}))
        a, b = shifted(2), shifted(5)
        distance = engine['path_distance']
        self.assertEqual(distance(a, b, np.arange(9)), 0.)
        b['pathA'][5, 1] += 1
        self.assertEqual(distance(a, b, np.arange(9)), 1.)
        timing = dict(firstHalfCrossingFs={'a': 4., 'b': 4.9, 'c': 5.1})
        self.assertEqual(engine['crossing_groups'](timing, 1.), [['a', 'b'], ['c']])

    def test_invalid_settings_and_budget(self):
        for override in [dict(maxOrders=0), dict(orders=[]), dict(orders=[['H1', 'H1']]),
                         dict(orders=[['H1', 'H2']]*2), dict(maxOrders=1, orders=[['H1', 'H2']]),
                         dict(pathToleranceA=-.1), dict(offsetSpanFs=100), dict(limit=42),
                         dict(surface=dict(EXAMPLE['surface'], seedOffsetsFs=[{}]))]:
            with self.subTest(override=override), self.assertRaises(ValueError):
                calculate(dict(EXAMPLE, **override))
        j = small_job()
        j['surface']['coordinates'] = [dict(j['surface']['coordinates'][0], label=f'H{i}') for i in range(10)]
        j['maxOrders'] = 1000000
        with self.assertRaisesRegex(ValueError, 'memoryMB'):
            calculate(j)
        with patch('time.perf_counter', side_effect=[0, 2]), self.assertRaisesRegex(ValueError, 'deadline'):
            calculate(dict(EXAMPLE, maxSeconds=1))


if __name__ == '__main__':
    unittest.main()
