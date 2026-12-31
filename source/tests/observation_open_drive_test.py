"""Independent midpoint and measurement controls for driven small systems."""
import math
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bridge"))
from observation_open import DEBYE, HBAR, evolve


def density(result):
    return np.array(result["density"]["real"]) + 1j*np.array(result["density"]["imag"])


def bath_generator(jumps, n):
    # Use row-major Liouville space throughout this reference, including the
    # coherent part. Each count is a separate component of the state vector.
    m = n*n
    g = np.zeros((m+len(jumps),)*2, complex)
    eye = np.eye(n)
    for j, jump in enumerate(jumps):
        op, k = jump["operator"], jump["rate"]
        q = op.conj().T @ op
        g[:m, :m] += k*(np.kron(op, op.conj()) - .5*(np.kron(q, eye) + np.kron(eye, q.T)))
        g[m+j, :m] = k*q.T.ravel()
    return g


class DrivenTests(unittest.TestCase):
    def test_repeated_complex_spectral_projection(self):
        for n in (2, 3):
            with self.subTest(n=n):
                op = np.array([[.12, .5j, .75], [-.5j, .09, .2j], [.75, -.2j, .51]])[:n, :n]
                events = [dict(time=t, observable="probe") for t in (0., 0., .1, .8, 1.)]
                model = dict(hamiltonian=np.zeros_like(op), initial=dict(state=0),
                             duration=1., dt=.1, observables=dict(probe=op), observations=events)
                # A nonselective spectral probe removes all off-diagonal
                # terms in its eigenbasis. Repeating it has no further effect.
                _, vectors = np.linalg.eigh(op)
                weights = abs(vectors[0])**2
                projected = vectors @ np.diag(weights) @ vectors.conj().T
                result = evolve(model)
                np.testing.assert_allclose(density(result), projected, rtol=0, atol=2e-14)
                for record in result["observations"]:
                    np.testing.assert_allclose(list(record["probabilities"].values()), weights,
                                               rtol=0, atol=2e-14)
                events[-1]["outcome"] = "missing"
                with self.assertRaisesRegex(ValueError, "Unknown postselected"):
                    evolve(model)

    def test_repeated_effects_require_identical_shape_and_values(self):
        effects = dict(yes=np.diag([.2, .8]), no=np.diag([.8, .2]))
        for bad in (dict(effects, yes=effects["yes"].ravel()), dict(effects, no=np.diag([.8, .3]))):
            with self.assertRaises(ValueError):
                evolve(dict(hamiltonian=np.zeros((2, 2)), initial=dict(state=0), duration=1., dt=.1,
                            observations=[dict(time=0., effects=effects), dict(time=1., effects=bad)]))

    def test_coincident_probes_and_rectangular_edges(self):
        for n in (2, 3):
            with self.subTest(n=n):
                self.check_probes(n)

    def check_probes(self, n):
        eye = np.eye(n)
        h = np.array([[0., .03j, -.06], [-.03j, .25, .05], [-.06, .05, .5]])[:n, :n]
        mu = np.array([[.2, 1., .07j], [1., -.1, .51], [-.07j, .51, .3]])[:n, :n]
        op = np.array([[.1j, .7, .22], [.03, -.2, .31j], [.1, -.1j, -.31]])[:n, :n]
        jumps = [dict(name="mix", operator=op, rate=.18),
                 dict(name="back", operator=op.conj().T, rate=.07)]
        # Positive roots known analytically. The first selected outcome at
        # t_probe creates a nearly pure intermediate state. The second probe
        # mixes it in a different basis before the checkpoint is recorded.
        first = np.diag([.99] + [.01]*(n-1))
        second = .5*eye.astype(complex)
        second[0, 1], second[1, 0] = .4j, -.4j
        t_probe = 2.-1/512
        events = [(t_probe, "select", first, "yes"),
                  (t_probe, "mix", second, None),
                  (3.+1/256, "mix", second, "no"),
                  (4., "mix", second, None)]
        observations = [dict(time=t, name=name, effects=dict(yes=a, no=eye-a), outcome=outcome)
                        for t, name, a, outcome in events]
        pulse = dict(amplitude=.48, energy=.3, shape="rectangular", center=2., fwhm=3.+27/128,
                     chirp=.04, phase=.25, polarization="circular", secondary=[0, 1, 0])
        dt = 1/128
        model = dict(hamiltonian=h, initial=dict(density=eye/n), dipoles=dict(x=mu, y=mu.conj()),
                     duration=4., dt=dt, stride=73, jumps=jumps, observations=observations,
                     observables=dict(moment=mu))
        actual = evolve(model, dict(pulses=[pulse]))

        def field(t):
            s = t-pulse["center"]
            if not -pulse["fwhm"]/2 <= s < pulse["fwhm"]/2:
                return np.zeros(3)
            phase = .25 + .3*s/HBAR + .02*s*s
            return .48*np.array([math.cos(phase), math.sin(phase), 0.])

        edges = {2.-pulse["fwhm"]/2, 2.+pulse["fwhm"]/2}
        probes = {e[0] for e in events}
        times = sorted({i*dt for i in range(513)} | edges | probes)
        saved = {i*dt for i in range(0, 512, 73)} | probes | {4.}
        self.assertEqual([row["time"] for row in actual["trace"]], sorted(saved))
        self.assertEqual(len(actual["observations"]), len(events))
        rows, records = iter(actual["trace"]), iter(actual["observations"])
        bath = bath_generator(jumps, n)
        decays = {width: expm(width*bath) for width in set(np.diff(times))}
        rho, counts = eye/n, np.zeros(len(jumps))
        minimum, log_prob = 1./n, 0.
        for i, t in enumerate(times):
            if i:
                width = t-times[i-1]
                x, y, _ = field(t-width/2)
                ham = h - DEBYE*(x*mu + y*mu.conj())
                half = expm(-.5j*width/HBAR*(np.kron(ham, eye)-np.kron(eye, ham.T)))
                v = decays[width] @ np.r_[half @ rho.ravel(), counts]
                rho, counts = (half @ v[:n*n]).reshape(n, n), v[n*n:]
                minimum = min(minimum, np.linalg.eigvalsh(rho)[0])
            for time, name, a, selected in events:
                if time != t:
                    continue
                record = next(records)
                self.assertEqual((record["time"], record["name"], record["outcome"]), (t, name, selected))
                np.testing.assert_allclose(record["populationsBefore"], rho.diagonal(), rtol=0, atol=2e-13)
                states = []
                for label, effect in (("yes", a), ("no", eye-a)):
                    p = np.trace(effect @ rho).real
                    self.assertAlmostEqual(record["probabilities"][label], p, delta=2e-13)
                    if selected in (None, label):
                        if a is first:
                            root = np.diag(np.sqrt(effect.diagonal()))
                        else:
                            # The 2x2 block has trace one and determinant .09.
                            root = eye.astype(complex)/math.sqrt(2.)
                            root[:2, :2] = (effect[:2, :2]+.3*np.eye(2))/math.sqrt(1.6)
                        states.append(root @ rho @ root)
                        if selected:
                            log_prob += math.log(p)
                            states[-1] /= p
                rho = sum(states)
                minimum = min(minimum, np.linalg.eigvalsh(rho)[0])
                np.testing.assert_allclose(record["populationsAfter"], rho.diagonal(), rtol=0, atol=2e-13)
            if t in saved:
                row = next(rows)
                np.testing.assert_allclose(row["field"], field(t), rtol=0, atol=2e-15)
                np.testing.assert_allclose(row["populations"], rho.diagonal(), rtol=0, atol=2e-13)
                self.assertAlmostEqual(row["observables"]["moment"], np.trace(mu @ rho), delta=2e-13)
                for jump, count in zip(jumps, counts):
                    self.assertAlmostEqual(row["jumpCounts"][jump["name"]], count, delta=2e-13)
        np.testing.assert_allclose(density(actual), rho, rtol=0, atol=2e-13)
        meta = actual["metadata"]
        self.assertEqual(meta["steps"], len(times)-1)
        self.assertAlmostEqual(meta["minEigenvalue"], minimum, delta=2e-13)
        self.assertLess(meta["maxTraceError"], 2e-13)
        self.assertLess(meta["maxHermiticityError"], 2e-13)
        self.assertAlmostEqual(meta["logPostselectionProbability"], log_prob, delta=2e-13)
        self.assertAlmostEqual(meta["postselectionProbability"], math.exp(log_prob), delta=2e-13)

    def test_minimum_on_an_unsaved_step(self):
        # Driven relaxation reaches its lowest eigenvalue between checkpoints.
        # Use exact amplitude-damping Kraus operators as an independent check.
        dt, rate = 1/64, .6
        light = dict(pulses=[dict(amplitude=1., energy=0., shape="rectangular", center=2.5, fwhm=5.)])
        for n in (2, 3):
            with self.subTest(n=n):
                mu = np.zeros((n, n))
                mu[0, 1] = mu[1, 0] = 2.
                model = dict(hamiltonian=np.zeros_like(mu), dipoles=dict(x=mu), initial=dict(density=np.eye(n)/n),
                             duration=5., dt=dt, stride=320, jumps=[{"name":"decay", "rate":rate, "from":1, "to":0}])
                result = evolve(model, light)
                self.assertEqual(len(result["trace"]), 2)
                u = expm(.5j*dt*DEBYE/HBAR*mu)
                a, b = np.eye(n), np.zeros((n, n))
                a[1, 1], b[0, 1] = math.exp(-rate*dt/2), math.sqrt(-math.expm1(-rate*dt))
                operators = [u @ k @ u for k in (a, b)]
                rho = np.eye(n)/n
                least = [1/n]
                for _ in range(320):
                    rho = sum(k @ rho @ k.conj().T for k in operators)
                    least.append(np.linalg.eigvalsh(rho)[0])
                self.assertLess(min(least), min(least[0], least[-1])-.05)
                self.assertAlmostEqual(result["metadata"]["minEigenvalue"], min(least), delta=2e-13)

    def test_common_energy_shift_preserves_weak_drive(self):
        # The bare splittings are exactly representable at either origin.
        # Adding the field to absolute energies first would erase its diagonal shifts.
        for n in (2, 3):
            with self.subTest(n=n):
                h = np.diag(np.arange(n)/8.) + .125*(np.eye(n, k=1)+np.eye(n, k=-1))
                model = dict(hamiltonian=h, dipoles=dict(x=np.diag(np.arange(n))),
                             initial=dict(state=0), duration=8., dt=1/64, stride=64)
                light = dict(pulses=[dict(amplitude=1e-7, energy=.1, fwhm=5., center=4.)])
                reference = density(evolve(model, light))
                self.assertGreater(np.max(abs(reference-density(evolve(model)))), 1e-9)
                shifted = evolve(dict(model, hamiltonian=h+1e9*np.eye(n)), light)
                np.testing.assert_allclose(density(shifted), reference, rtol=0, atol=2e-13)

    def test_dense_drives_with_degenerate_measurement(self):
        # Bare phases at the upper level range from 0.43 to 1.71 radians
        # per rotation. Use real and complex dipoles, and two distinct baths.
        for n, dt in ((4, .125), (5, .25), (7, .375), (12, .5)):
            with self.subTest(n=n):
                rng = np.random.default_rng(n)
                a, b, c = rng.standard_normal((3, n, n))/math.sqrt(n)
                x, y = a+a.T, 1j*(b-b.T)
                h = np.diag(np.linspace(0., 4.5, n)) + .1*x
                jumps = [dict(name="real", operator=c, rate=.11),
                         dict(name="complex", operator=a+1j*b, rate=.05)]
                odd = np.diag(np.arange(n) % 2)
                probe = 9.5*dt
                pulse = dict(amplitude=.7, energy=.83, center=12*dt, fwhm=19*dt, polarization="circular")
                rho = np.eye(n)/n
                model = dict(hamiltonian=h, initial=dict(density=rho), dipoles=dict(x=x, y=y),
                             duration=24*dt, dt=dt, stride=11, jumps=jumps, observables=dict(odd=odd),
                             observations=[dict(time=probe, observable="odd")])
                result = evolve(model, dict(pulses=[pulse]))
                self.assertEqual([row["time"] for row in result["trace"]], [0., probe, 11*dt, 22*dt, 24*dt])
                counts, minimum = np.zeros(2), 1./n
                g = bath_generator(jumps, n)
                decay = {width: expm(width*g) for width in (dt, dt/2)}
                times = sorted([i*dt for i in range(25)]+[probe])
                for start, end in zip(times, times[1:]):
                    width = end-start
                    s = (start+end)/2 - pulse["center"]
                    amp = .7*2**(-4*(s/pulse["fwhm"])**2)
                    phase = .83*s/HBAR
                    ham = h - DEBYE*amp*(x*math.cos(phase) + y*math.sin(phase))
                    u = expm(-.5j*width/HBAR*ham)
                    v = decay[width] @ np.r_[(u @ rho @ u.conj().T).ravel(), counts]
                    rho, counts = u @ v[:n*n].reshape(n, n) @ u.conj().T, v[n*n:]
                    minimum = min(minimum, np.linalg.eigvalsh(rho)[0])
                    if end == probe:
                        p = np.trace(odd @ rho)
                        self.assertAlmostEqual(result["observations"][0]["probabilities"]["1"], p, delta=2e-13)
                        even = np.eye(n)-odd
                        rho = odd @ rho @ odd + even @ rho @ even
                        minimum = min(minimum, np.linalg.eigvalsh(rho)[0])
                np.testing.assert_allclose(density(result), rho, atol=2e-13, rtol=0)
                np.testing.assert_allclose(list(result["jumpCounts"].values()), counts, atol=2e-13, rtol=0)
                meta = result["metadata"]
                self.assertEqual(meta["steps"], 25)
                self.assertAlmostEqual(meta["minEigenvalue"], minimum, delta=2e-13)
                self.assertLess(meta["maxTraceError"], 2e-13)
                self.assertLess(meta["maxHermiticityError"], 2e-13)

    def test_seven_level_cascade_and_phase_counts(self):
        # In this model coherences are uncoupled during the bath step,
        # but consecutive population transfers and counts are coupled.
        n, dt = 7, 1/64
        basis = np.eye(n)
        jumps = [dict(name=str(k), operator=np.outer(basis[k-1], basis[k]), rate=.05*k)
                 for k in range(1, n)]
        jumps.extend([dict(name="phase", operator=np.diag((1+.1j)**np.arange(n)), rate=.11),
                      dict(name="project", operator=np.diag(basis[-1]), rate=.03)])
        mu = np.eye(n, k=1) + np.eye(n, k=-1)
        h = np.diag(np.arange(n)/4)
        model = dict(hamiltonian=h, initial=dict(state=n-1), dipoles=dict(x=mu), jumps=jumps,
                     duration=9., dt=dt, stride=576)
        light = dict(pulses=[dict(amplitude=.8, energy=0., center=4.5, fwhm=9., shape="rectangular")])
        # Count every sampled density, including those outside the trace.
        with patch.object(np.linalg, "eigvalsh", wraps=np.linalg.eigvalsh) as eigen:
            result = evolve(model, light)
        self.assertEqual(sum(len(c.args[0]) for c in eigen.call_args_list), 577)
        unitary = expm(-.5j*dt/HBAR*(h-.8*DEBYE*mu))
        rotation = np.eye(n*n+len(jumps), dtype=complex)
        rotation[:n*n, :n*n] = np.kron(unitary, unitary.conj())
        step = rotation @ expm(dt*bath_generator(jumps, n)) @ rotation
        expected = np.linalg.matrix_power(step, 576)[:, n*n-1]
        np.testing.assert_allclose(density(result), expected[:n*n].reshape(n, n), rtol=0, atol=2e-13)
        np.testing.assert_allclose(list(result["jumpCounts"].values()), expected[n*n:], rtol=0, atol=2e-13)
        with patch.object(np.linalg, "eigvalsh", side_effect=np.linalg.LinAlgError("test failure")):
            with self.assertRaisesRegex(np.linalg.LinAlgError, "test failure"):
                evolve(model, light)

    def test_pure_state_with_repeated_zero_eigenvalues(self):
        # A DC pulse couples only the bright superposition. The remaining
        # n-1 dark states acquire no phase, even at large per-step angles.
        pulse = dict(amplitude=1., energy=0., center=4., fwhm=8., shape="rectangular")
        for n in (4, 5, 7, 12):
            with self.subTest(n=n):
                bright = (1j)**np.arange(n)/math.sqrt(n)
                projector = np.outer(bright, bright.conj())
                model = dict(hamiltonian=np.zeros((n, n)), initial=dict(state=0),
                             dipoles=dict(x=-4.*projector/DEBYE), duration=8., dt=.25, stride=7)
                result = evolve(model, dict(pulses=[pulse]))
                psi = np.eye(n)[0] + np.expm1(-32j/HBAR)*projector[:, 0]
                np.testing.assert_allclose(density(result), np.outer(psi, psi.conj()), atol=2e-13, rtol=0)
                self.assertAlmostEqual(result["metadata"]["minEigenvalue"], 0., delta=2e-13)


if __name__ == "__main__":
    unittest.main()
