"""Independent limits and convergence tests for the coupled wavepacket engine."""
import json
import math
import os
from pathlib import Path
import sys
import unittest

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bridge"))
from observation_wave import HBAR, KINETIC, KB, propagate, convergence


def system(states=1, **change):
    return dict(dict(axes=[dict(min=-5, max=5, points=128, mass=1)], states=states,
                     potential=np.zeros((states, states)),
                     initial=dict(state=0, center=[0], sigma=[.3]), dt=.1, duration=4, stride=9), **change)


def crossing(points=256, coupling=.08):
    # Force to the right in channel 0, to the left in channel 1. Only a
    # diabatic transfer can feed the second channel from this preparation.
    x = np.linspace(-5, 5, points, endpoint=False)
    v = np.zeros((points, 2, 2))
    v[:, 0, 0], v[:, 1, 1] = -.75*x, .75*x
    v[:, 0, 1] = v[:, 1, 0] = coupling * np.exp(-x*x/.16)
    return system(2, axes=[dict(min=-5, max=5, points=points, mass=1)], potential=v,
                  initial=dict(state=0, center=[0], sigma=[.18]), dt=.08, duration=44, stride=25,
                  products=[dict(axis=0, name="left", side="left", start=-2.5, strength=1.5, state=1),
                            dict(axis=0, name="right", side="right", start=2.5, strength=1.5, state=0)])


class WaveTests(unittest.TestCase):
    def test_separable_pulses_against_coupled_grid(self):
        # Noncommuting, complex three-state pulses across a block boundary.
        # Use a full wavefunction on the reference route to force all grid FFTs.
        axes = [dict(min=-2., max=2., points=k, mass=mass)
                for k, mass in ((15, 1.), (12, 2.))]
        h = np.array([[.15, .1j, .03], [-.1j, .05, -.13], [.03, -.13, .08]])
        mu = np.array([[.1, 1., .2j], [1., .2, .3], [-.2j, .3, 0.]])
        a = np.array([.5, .2j, -.1])
        model = system(3, axes=axes, potential=h, dipole=mu,
                       initial=dict(amplitudes=a, center=[0., 0.], sigma=[.4, .6], momentum=[6., -3.]),
                       duration=5.23, dt=.02, stride=23,
                       detectors=[dict(name="one", state=1, axis=1, weights=np.arange(12)/12),
                                  dict(name="all", axis=0, weights=np.arange(15)/15)])
        light = dict(pulses=[dict(amplitude=.7, energy=.27, center=t, fwhm=2.3) for t in (1., 3.)])
        x, y = [np.linspace(-2., 2., p["points"], endpoint=False) for p in axes]
        packet = (np.exp(-(x/.8)**2 + 6j*x)[:, None, None]
                  * np.exp(-(y/1.2)**2 - 3j*y)[:, None] * a)
        actual = propagate(model, light)
        reference = propagate(dict(model, initial=dict(wavefunction=packet)), light)
        for key in ("maxEdgePopulation", "maxHighKPopulation"):
            self.assertAlmostEqual(actual["metadata"][key], reference["metadata"][key], places=12)
        for left, right in zip(actual["trace"], reference["trace"], strict=True):
            for key in ("meanPosition", "positionStd", "populations"):
                np.testing.assert_allclose(left[key], right[key], atol=5e-13, rtol=0)
            for name in ("one", "all"):
                self.assertAlmostEqual(left["detectors"][name], right["detectors"][name], places=12)

    def test_translated_packet_width_and_mixed_batches(self):
        for origin in (0., 2.**26, -2.**26):
            axis = dict(min=origin-4, max=origin+4, points=128, mass=1.)
            pure = dict(center=[origin], sigma=[.25])
            components = [dict(center=[origin+d], weight=w) for d, w in ((-.5, 1.), (0., 0.), (.5, 3.))]
            for init, variance in ((pure, .25**2), (dict(pure, components=components), .25)):
                for batch in (1, 3):
                    result = propagate(system(axes=[axis], initial=init, batchSize=batch))
                    for row in result["trace"]:
                        expected = variance + (KINETIC*row["time"]/(HBAR*.25))**2
                        self.assertAlmostEqual(row["positionStd"][0]**2, expected, places=12)

    def test_driven_grid_with_overlapping_state_resolved_sinks(self):
        model = crossing(points=64)
        model["products"].append(dict(name="third", axis=0, side="left", start=-1.2, strength=.4))
        model.update(initial=dict(center=[0], sigma=[.28],
                                  components=[dict(state=0, weight=3), dict(state=1, weight=1)]),
                     dipole=[[.11, -.85], [-.85, .22]], dt=.2, stride=1)
        light = dict(pulses=[dict(amplitude=.6, energy=.5, center=14., fwhm=8.)])
        left = propagate(model, light)
        # Reverse the state-selective channel order and force one packet per batch.
        other = dict(model, batchSize=1, products=model["products"][::-1])
        right = propagate(other, light)
        for a, b in zip(left["trace"], right["trace"], strict=True):
            self.assertLess(abs(a["balanceError"]), 2e-13)
            for name in a["products"]:
                self.assertAlmostEqual(a["products"][name], b["products"][name], places=12)
                self.assertAlmostEqual(a["flux"][name], b["flux"][name], places=12)

    def test_exact_2d_free_gaussian_and_isotope(self):
        params = dict(center=[-.2, .4], sigma=[.31, .26], momentum=[4, -2])
        m = system(axes=[dict(min=-4, max=4, points=96, mass=mass) for mass in (1, 3)],
                   initial=params, duration=7.6, dt=.2)
        for masses in ([1., 3.], [2., 3.]):
            r = propagate(m, None, dict(masses=masses))
            for row in r["trace"]:
                for j, mass in enumerate(masses):
                    b = KINETIC*row["time"]/(mass*HBAR)
                    center = params["center"][j] + 2*b*params["momentum"][j]
                    sigma = params["sigma"][j]
                    self.assertAlmostEqual(row["meanPosition"][j], center, places=11)
                    self.assertAlmostEqual(row["positionStd"][j], math.hypot(sigma, b/sigma), places=11)
                    self.assertAlmostEqual(row["survival"], 1., places=11)
            self.assertEqual(r["trace"][-1]["time"], m["duration"])

    def test_independent_constant_electronic_exponential(self):
        for n in (2, 3):
            h = np.array([[0, .1j, .03], [-.1j, .05, -.13], [.03, -.13, .08]])[:n, :n]
            m = system(n, potential=h, duration=7., dt=.17)
            r = propagate(m, {}, {})
            reference = abs(expm(-1j*h*m["duration"]/HBAR)[:, 0])**2
            np.testing.assert_allclose(r["populations"], reference, rtol=0, atol=2e-13)
            self.assertLess(r["metadata"]["maxBalanceError"], 2e-13)

    def test_passive_state_and_position_weighted_detection(self):
        m = system(2, axes=[dict(min=-4, max=4, points=n, mass=1) for n in (48, 64)],
                   initial=dict(center=[0, .35], sigma=[.25, .26]), potential=[[0, .1], [.1, 0]])
        x = np.linspace(-4, 4, 64, endpoint=False)
        detectors = [dict(name="window", state=1, axis=1, weights=4+x),
                     dict(name="all", axis=0, weights=[1.]*48)]
        r = propagate(dict(m, detectors=detectors))
        for row in r["trace"]:
            self.assertAlmostEqual(row["detectors"]["all"], 1., places=11)
            self.assertAlmostEqual(row["detectors"]["window"], 4.35*row["populations"][1], places=11)

    def test_noncommuting_split_against_full_hamiltonian(self):
        x = np.linspace(-1, 1, 16, endpoint=False)
        v = np.zeros((len(x), 2, 2))
        v[:, 0, 0], v[:, 1, 1] = -.7*x, .7*x
        v[:, 0, 1] = v[:, 1, 0] = .25*np.exp(-x*x/.16)
        m = system(2, axes=[dict(min=-1, max=1, points=16, mass=.5)],
                   initial=dict(center=[0], sigma=[.18]), potential=v, duration=3.,
                   products=[dict(axis=0, name="sink", side="left", start=-.35, strength=.8, state=1)])
        # Dense matrix exponential is independent of the split propagator.
        k = 2*np.pi*np.fft.fftfreq(len(x), d=1/8)
        f = np.exp(-1j*np.outer(k, x))/math.sqrt(len(x))
        h = np.kron(f.conj().T @ np.diag(KINETIC*k*k/.5) @ f, np.eye(2))
        for i, block in enumerate(v):
            h[2*i:2*i+2, 2*i:2*i+2] += block
            h[2*i+1, 2*i+1] -= .8j * (max(-x[i]-.35, 0)/.65)**2
        psi = np.kron(np.exp(-x*x/(4*.18**2)), [1., 0.])
        endpoint = expm((-3j/HBAR)*h) @ (psi/np.linalg.norm(psi))
        expected = np.sum(abs(endpoint.reshape(-1, 2))**2, axis=0)
        errors = [np.max(abs(propagate(dict(m, dt=dt))["populations"]-expected)) for dt in (.1, .05, .025)]
        for a, b in zip(errors, errors[1:]):
            self.assertTrue(3.9 < a/b < 4.1)
        self.assertLess(errors[-1], 1e-5)

    def test_optical_pulse_area(self):
        # A degenerate doublet with a single real transition dipole has
        # commuting H(t). Quadrature of the field gives an exact rotation.
        m = system(2, duration=16., dt=.025, stride=60, dipole=[[0., 1.3], [1.3, 0.]])
        p = dict(amplitude=.75, energy=.18, center=8., fwhm=2.4, phase=.21)
        lit = propagate(m, dict(pulses=[p]), {})
        def field(t):
            return .75 * math.exp(-4*math.log(2)*((t-8.)/2.4)**2) * math.cos(.18*(t-8.)/HBAR+.21)
        area = quad(field, 0, 16, epsabs=1e-13)[0]
        self.assertAlmostEqual(lit["populations"][1], math.sin(area*1.3*.20819433270935597/HBAR)**2, places=9)
        self.assertEqual(propagate(m)["populations"][1], 0.)

    def test_thermal_mixture_and_batch_invariance(self):
        m = system(2, initial=dict(center=[0], sigma=[.2],
                                    components=[dict(state=0, energy=.1), dict(state=1, energy=.13, weight=2)]))
        q = 2*math.exp(-.03/(KB*300))
        for batch in (1, 2):
            r = propagate(dict(m, batchSize=batch), None, dict(temperature=300))
            np.testing.assert_allclose(r["populations"], [1/(1+q), q/(1+q)], atol=1e-12, rtol=0)
        self.assertEqual(propagate(m)["populations"][1], 0.)

    def test_mass_dependent_thermal_harmonic_preparation(self):
        m = system(initial=dict(center=[0], forceConstants=[2.5], thermalTolerance=1e-11), batchSize=2)
        for mass in (1, 2):
            r = propagate(m, None, dict(temperature=300, masses=[mass]))
            spacing = math.sqrt(2*KINETIC*2.5/mass)
            exact_variance = KINETIC/(mass*spacing) / math.tanh(spacing/(2*KB*300))
            self.assertAlmostEqual(r["trace"][0]["positionStd"][0]**2, exact_variance, places=9)
            self.assertLess(r["metadata"]["omittedThermalWeight"], 1e-11)

    def test_competing_products_and_refinement(self):
        uncoupled = propagate(crossing(coupling=0))
        self.assertEqual(uncoupled["products"]["left"], 0.)
        self.assertGreater(uncoupled["products"]["right"], .999)
        m = crossing()
        r = propagate(m)
        json.dumps(r, allow_nan=False)
        self.assertGreater(r["products"]["left"], .15)
        self.assertGreater(r["products"]["right"], .65)
        self.assertGreater(r["survival"], .18)
        self.assertAlmostEqual(sum(r["branches"].values()), 1.)
        self.assertLess(r["metadata"]["maxBalanceError"], 1e-11)
        for prev, row in zip(r["trace"], r["trace"][1:]):
            for k, flux in row["flux"].items():
                self.assertGreaterEqual(flux, 0)
                self.assertAlmostEqual(prev["products"][k] + flux*(row["time"]-prev["time"]),
                                       row["products"][k], places=13)
        conv = convergence(m, None, {}, crossing(512))
        self.assertLess(conv["time"]["maxAbsDelta"], 1e-5)
        self.assertLess(conv["grid"]["maxAbsDelta"], 1e-6)
        self.assertLess(conv["combined"]["maxAbsDelta"], 1e-5)
        with self.assertRaisesRegex(ValueError, "changed potential"):
            convergence(m, None, {}, crossing(512, .09))
        with self.assertRaisesRegex(ValueError, "initial wavefunction"):
            convergence(m, None, {}, dict(crossing(512), initial=dict(center=[0], sigma=[.21])))

    def test_overlapping_sinks_conserve_and_are_order_independent(self):
        # A wave localized on both masks, effectively frozen nuclei. The
        # exponential decay and every CAP's share admit closed forms.
        axis = dict(min=-4., max=4., points=16, mass=1e20)
        packet = np.zeros((16, 16))
        packet[12, 12] = 1.
        products = [dict(axis=j, name=str(j), side="right", start=1., strength=s)
                    for j, s in enumerate((.1, .2))]
        m = system(axes=[axis, axis], initial=dict(wavefunction=packet), duration=2.)
        exact = math.exp(-2*.3*(1/3)**2*2/HBAR)
        for order in (products, products[::-1]):
            r = propagate(dict(m, products=order))
            self.assertAlmostEqual(r["survival"], exact, places=12)
            self.assertAlmostEqual(r["products"]["0"], (1-exact)/3, places=12)
            self.assertAlmostEqual(r["products"]["1"], (1-exact)*2/3, places=12)
            self.assertEqual(r["metadata"]["initialAbsorberPopulation"], 1.)

    def test_reject_invalid_physics(self):
        with self.assertRaisesRegex(ValueError, "Hermitian"):
            propagate(system(2, potential=[[0, 1], [0, 0]]))
        with self.assertRaisesRegex(ValueError, "branching"):
            propagate(system(products=[dict(name="left", branchingRatio=.8)]))
        with self.assertRaisesRegex(ValueError, "masses"):
            propagate(system(), None, dict(masses=[0]))
        with self.assertRaisesRegex(ValueError, "dipole"):
            propagate(system(), dict(pulses=[dict(energy=1., amplitude=.2, center=0, fwhm=1)]))


if __name__ == "__main__":
    unittest.main()
