"""Run with python tests/observation_open_test.py."""
import json
import math
import os
from pathlib import Path
import sys
import unittest

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bridge"))
from observation_open import evolve, convergence, DEBYE, HBAR


def system(**change):
    return dict(dict(hamiltonian=[[0., 0.], [0., 0.]], initial=dict(state=1),
                     duration=10., dt=.1, stride=9), **change)


def density(result):
    return np.array(result["density"]["real"]) + 1j*np.array(result["density"]["imag"])


class OpenTests(unittest.TestCase):
    def test_free_branching_against_independent_master_equation(self):
        # Competing exits, complex phases and dephasing on a product state.
        h = np.diag([0., .31, .1])
        psi = np.array([.5j, .5, np.sqrt(.5)])
        initial = np.outer(psi, psi.conj())
        zero, one, two = np.eye(3)
        ops = [np.diag([.5j, .3, 1.]), np.diag([0, 0, 1.]),
               np.outer(zero, one), np.outer(two, one)]
        rates = [.07, .12, .05, .1]
        model = system(hamiltonian=h, initial=dict(density=initial), duration=6., dt=.01, stride=71,
                       jumps=[dict(operator=op, rate=k, name=str(i))
                              for i, (op, k) in enumerate(zip(ops, rates))])
        result = evolve(model)
        self.assertEqual(result['metadata']['method'], 'field-free-exact')
        times = np.array([row['time'] for row in result['trace']])
        np.testing.assert_allclose(times, np.r_[np.arange(0, 600, 71)*.01, 6.], atol=1e-15, rtol=0)

        def rhs(t, y):
            rho = y[:9].reshape(3, 3)
            drho = -1j/HBAR*(h @ rho-rho @ h)
            counts = []
            for op, k in zip(ops, rates):
                q = op.conj().T @ op
                drho += k*(op @ rho @ op.conj().T-.5*(q @ rho+rho @ q))
                counts.append(k*np.trace(q @ rho))
            return np.r_[drho.ravel(), counts]

        solution = solve_ivp(rhs, (0., 6.), np.r_[initial.ravel(), np.zeros(4)], method='DOP853',
                             t_eval=times, atol=1e-15, rtol=1e-13)
        self.assertTrue(solution.success)
        np.testing.assert_allclose(density(result), solution.y[:9, -1].reshape(3, 3), atol=1e-13, rtol=0)
        for row, ref in zip(result['trace'], solution.y.T):
            np.testing.assert_allclose(row['populations'], ref[:9].reshape(3, 3).diagonal(), atol=1e-13, rtol=0)
            np.testing.assert_allclose(list(row['jumpCounts'].values()), ref[9:], atol=1e-13, rtol=0)

    def test_small_product_residence_and_phase_stability(self):
        jumps = [{'name':'decay','from':1,'to':0,'rate':1e-12},
                 {'name':'phase','from':0,'to':0,'rate':1.}]
        result = evolve(system(jumps=jumps, duration=1., dt=.001))
        self.assertAlmostEqual(result['jumpCounts']['phase'], .5e-12-1e-24/6, delta=1e-27)
        coherent = system(hamiltonian=[[1e9, .125j], [-.125j, 1e9]], duration=100., dt=.01, stride=103)
        for row in evolve(coherent)['trace']:
            self.assertAlmostEqual(row['populations'][0], math.sin(.125*row['time']/HBAR)**2, delta=1e-14)

    def test_no_silent_drop_of_feedback_or_coherent_coupling(self):
        jumps = [{'name':'decay','from':1,'to':0,'rate':.1}]
        reverse = {'name':'reverse','from':0,'to':1,'rate':1e-16}
        for model in (system(jumps=jumps+[reverse]),
                      system(jumps=jumps, hamiltonian=[[0., 1e-15], [1e-15, 0.]]),
                      system(jumps=[dict(name='mix',operator=[[0, 1], [1, 0]],rate=.12)])):
            self.assertEqual(evolve(model)['metadata']['method'], 'lindblad-strang-midpoint')

    def test_exact_concentration_dependent_jump_counts(self):
        jumps = [{"name": "return", "from": 1, "to": 0, "rate": .035},
                 {"name": "quench", "from": 1, "to": 0, "perMolar": .1, "species": "Q"}]
        for c in (0., .3):
            r = evolve(system(jumps=jumps), None, dict(concentrationsM={"Q": c}))
            json.dumps(r, allow_nan=False)
            k = .035+.1*c
            for row in r["trace"]:
                p = math.exp(-k*row["time"])
                self.assertAlmostEqual(row["populations"][1], p, places=12)
                self.assertAlmostEqual(row["jumpCounts"]["return"], (1-p)*.035/k, places=12)
                self.assertAlmostEqual(row["jumpCounts"]["quench"], (1-p)*.1*c/k, places=12)
            self.assertLess(r["metadata"]["maxTraceError"], 1e-12)
            self.assertGreaterEqual(r["metadata"]["minEigenvalue"], -1e-12)

    def test_exact_dephasing_rate_and_complex_phase(self):
        m = system(hamiltonian=[[0, 0], [0, .35]], initial=dict(density=[[.5, .5], [.5, .5]]),
                   jumps=[dict(name="dephase", operator=[[1, 0], [0, -1]], rate=.12)])
        r = evolve(m)
        self.assertAlmostEqual(density(r)[0, 1], .5*np.exp((.35j/HBAR-.24)*10), places=12)
        np.testing.assert_allclose(r["populations"], [.5, .5], rtol=0, atol=1e-12)
        # Expected number of dephasing events may exceed one.
        self.assertAlmostEqual(r["jumpCounts"]["dephase"], 1.2, places=12)

    def test_pulse_boundaries_and_interference(self):
        # A non-grid-aligned rectangular DC drive with an exact pulse area.
        p = dict(amplitude=.8, energy=0, center=2., delay=.123, fwhm=1.13, shape="rectangular")
        m = system(dipoles=dict(x=[[0, 1.7], [1.7, 0]]), dt=1.)
        r = evolve(m, dict(pulses=[p]))
        self.assertAlmostEqual(r["populations"][0], math.sin(.8*1.13*1.7*DEBYE/HBAR)**2, places=13)
        self.assertEqual(r["metadata"]["steps"], 12)
        r = evolve(m, dict(pulses=[p, dict(p, phase=math.pi)]))
        self.assertLess(abs(r["populations"][0]), 1e-24)

    def test_polarization_vectors_and_chirp(self):
        m = system(dipoles=dict(x=[[1, 0], [0, 0]]), duration=1., stride=1, dt=.25)
        for eta in (1, -1, .6):
            p = dict(amplitude=1., energy=.3, center=.25, delay=.25, fwhm=.75, phase=.21,
                     polarization="circular" if abs(eta) == 1 else "elliptical",
                     ellipticity=eta, axis=[0, 2, 0], secondary=[0, 0, 1], chirp=.1)
            for row in evolve(m, dict(pulses=[p]))["trace"]:
                t = row["time"]-.5
                q = .3*t/HBAR+.21+.05*t**2
                envelope = 2**(-4*(t/.75)**2)
                np.testing.assert_allclose(row["field"], [0., envelope*math.cos(q), eta*envelope*math.sin(q)],
                                           atol=1e-14, rtol=0)

    def test_conditional_and_nonselective_povm(self):
        # A nonprojective measurement applied twice to a coherent state.
        effects = dict(hit=[[.8, 0], [0, .2]], miss=[[.2, 0], [0, .8]])
        event = dict(name="probe", time=1.234, effects=effects)
        m = system(initial=dict(density=[[.5, .5], [.5, .5]]), observations=[event])
        r = evolve(m)
        self.assertAlmostEqual(density(r)[0, 1], .4)
        self.assertAlmostEqual(r["observations"][0]["probabilities"]["hit"], .5)
        r = evolve(dict(m, observations=[dict(event, outcome="hit"), dict(event, time=2.1, outcome="hit")]))
        self.assertAlmostEqual(r["observations"][1]["probabilities"]["hit"], .68)
        self.assertAlmostEqual(r["metadata"]["postselectionProbability"], .34)
        self.assertAlmostEqual(r["populations"][0], 16/17)
        self.assertGreaterEqual(r["metadata"]["minEigenvalue"], -1e-12)

    def test_degenerate_spectral_projector_does_not_destroy_coherence(self):
        rho = np.array([[.4, .4j, 0], [-.4j, .4, 0], [0, 0, .2]])
        m = system(hamiltonian=np.zeros((3, 3)), initial=dict(density=dict(real=rho.real, imag=rho.imag)),
                   observables=dict(energy=np.diag([1, 1, 3])),
                   observations=[dict(time=0., observable="energy", outcome="0")])
        r = evolve(m)
        self.assertEqual(len(r["observations"][0]["probabilities"]), 2)
        self.assertAlmostEqual(r["observations"][0]["probabilities"]["0"], .8)
        self.assertAlmostEqual(density(r)[0, 1], .5j)
        self.assertAlmostEqual(r["observables"]["energy"], 1.)

    def test_split_order_against_independent_master_equation(self):
        bare = np.diag([0., .22])
        mu = np.array([[.3, 1.], [1., -.2]])
        op = np.array([[.1j, .7], [0., -.2]])
        m = system(hamiltonian=bare, dipoles=dict(x=mu), dt=.2,
                   jumps=[dict(name="bath", operator=op, rate=.18)])
        p = dict(amplitude=.7, energy=.25, center=3., fwhm=4.)
        def rhs(t, y):
            rho = y.reshape(2, 2)
            field = .7*math.exp(-4*math.log(2)*((t-3)/4)**2)*math.cos(.25*(t-3)/HBAR)
            h = bare - DEBYE*field*mu
            q = op.conj().T @ op
            dissipator = op @ rho @ op.conj().T - .5*(q @ rho + rho @ q)
            return (-1j/HBAR*(h @ rho - rho @ h) + .18*dissipator).ravel()
        direct = solve_ivp(rhs, (0., 10.), np.array([0, 0, 0, 1], complex), method="DOP853",
                           rtol=1e-12, atol=1e-14)
        self.assertTrue(direct.success)
        exact = direct.y[:, -1].reshape(2, 2)
        coarse = evolve(m, dict(pulses=[p]))
        c = convergence(m, dict(pulses=[p]))
        a, b = np.linalg.norm(density(coarse)-exact), np.linalg.norm(density(c["refined"])-exact)
        self.assertTrue(3.9 < a/b < 4.1)
        self.assertLess(b, 1e-4)
        self.assertGreater(c["finalTraceDistance"], 0.)

    def test_bad_inputs(self):
        with self.assertRaisesRegex(ValueError, "Hermitian"):
            evolve(system(hamiltonian=[[0, 1], [0, 0]]))
        with self.assertRaisesRegex(ValueError, "positive"):
            evolve(system(initial=dict(density=[[1., .3], [.3, 0.]])))
        with self.assertRaisesRegex(ValueError, "sum to identity"):
            evolve(system(observations=[dict(time=0, effects=dict(hit=[[1, 0], [0, 0]]))]))
        with self.assertRaisesRegex(ValueError, "zero"):
            evolve(system(observables=dict(z=np.diag([0., 1.])),
                          observations=[dict(time=0, observable="z", outcome="0")]))
        with self.assertRaisesRegex(ValueError, "nonnegative"):
            evolve(system(jumps=[{"name":"bad", "from":0, "to":1, "rate":-.1}]))
        with self.assertRaisesRegex(ValueError, "orthogonal"):
            evolve(system(), dict(pulses=[dict(polarization="circular", secondary=[1, 0, 0])]))


if __name__ == "__main__":
    unittest.main()
