"""H/D memory projections and concurrency in the finite-bath model."""
import json
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bridge'))
import observation_esipt as es


class PairedMemory(unittest.TestCase):
    def test_dst_kinetic_energy_against_coordinate_space(self):
        from scipy.linalg import expm
        data = json.loads((ROOT/'examples/hbq-transfer.json').read_text('utf8'))['model']
        n, dt, steps = 64, .04, 40
        m = es.prepare(data, es.MASS['D'], n, closed=True)
        initial = es.sample(m['w'], 0, 0, 0)
        t = es.HBAR**2/(2*m['mass']*es.U*m['dx']**2)
        kinetic = t*(2*np.eye(n)-np.eye(n, k=-1)-np.eye(n, k=1))
        h = kinetic + np.diag(m['v'])
        half = expm((-.5j*dt/es.HBAR)*kinetic)
        step = half @ np.diag(np.exp((-1j*dt/es.HBAR)*m['v'])) @ half
        state = m['psi']
        energy, expected = [], []
        for _ in range(steps+1):
            energy.append(np.vdot(state, h@state).real)
            expected.append(abs(state)**2 @ m['obs'])
            state = step @ state
        drift = max(abs(np.asarray(energy)-energy[0]))
        self.assertGreater(drift, 1.e-10)
        for fuse in (False, True):
            values, _, actual = es.evolve(m, initial, dt, steps, 1, fuse=fuse)
            np.testing.assert_allclose(values[:,0], expected, atol=2.e-13, rtol=0)
            self.assertAlmostEqual(actual, drift, delta=2.e-13)

    def test_tiled_has_bounded_phase_table_and_independent_mass_weights(self):
        w = np.linspace(.001, .7, 128)
        g = w*np.sin(np.arange(w.size))
        t = np.arange(513)*.04  # two full tiles and a one-row tail
        masses = tuple(es.MASS.values())
        with patch.object(es.np, 'outer', wraps=np.outer) as outer:
            output = es._memory_kernels(w, g, masses, t)
            self.assertEqual(outer.call_count, 3)
            for call in outer.call_args_list:
                self.assertLessEqual(len(call.args[0])*len(call.args[1]), 32768)
        u = t[:, None]*w
        for mass, (memory, drag) in zip(masses, output):
            weights = (g/w)**2/(mass*es.U)
            np.testing.assert_allclose(memory, np.cos(u) @ weights, atol=2e-15, rtol=2e-15)
            np.testing.assert_allclose(drag, t*.5*(np.sinc(u/(2*np.pi))**2 @ weights),
                                       atol=2e-15, rtol=2e-15)

    def test_drag_against_direct_quadrature_including_slow_mode(self):
        w = np.array([1.e-12, .055, .32])
        g = w*np.array([.8, .2, .6])
        times = np.array([0., 1.e-8, .1, 20.])
        for mass in es.MASS.values():
            memory, drag = es.kernel(w, g, mass, times)
            def corr(t):
                return np.sum((g/w)**2*np.cos(w*t))/(mass*es.U)
            for i, t in enumerate(times):
                expected = t*quad(lambda s: (1-s)*corr(s*t), 0, 1, epsabs=1.e-15)[0]
                self.assertAlmostEqual(memory[i], corr(t), delta=2.e-16)
                self.assertAlmostEqual(drag[i], expected, delta=2.e-14*abs(expected))

    def test_single_trajectory_isotopes_concurrent_and_reproducible(self):
        native = es._backend()
        if not hasattr(native.library(), 'aether_esipt_v1'):
            self.skipTest('ESIPT native library unavailable')
        job = json.loads((ROOT/'examples/hbq-transfer.json').read_text('utf8'))
        job['settings'].update(steps=540, grid=63, replicas=0, temperatureK=0, stride=1)
        with patch.dict(os.environ, AETHER_OBSERVATION_THREADS='2'):
            serial = es.compute(dict(job, cores=1))
            with patch.object(native, 'pool', wraps=native.pool) as pool:
                parallel = es.compute(dict(job, cores=2))
                self.assertEqual([x.args for x in pool.call_args_list], [(2, 2), (2, 2)])
            self.assertEqual(parallel, serial)
            self.assertEqual(es.compute(dict(job, cores=2)), serial)
        for label in es.MASS:
            ref = es.propagate(job['model'], label, job['settings'], reference=True)
            np.testing.assert_allclose(parallel[label]['trace'], ref['trace'], rtol=0, atol=2e-13)
