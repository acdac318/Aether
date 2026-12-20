"""Offline nuclear split-operator checks. No remote service or provider."""
import json
from importlib.util import find_spec
from pathlib import Path
import runpy
import unittest

import numpy as np

BRIDGE = Path(__file__).resolve().parents[1]/"bridge"
qft = runpy.run_path(str(BRIDGE/"observation_qft.py"))
wave = runpy.run_path(str(BRIDGE/"observation_wave.py"))


def model(n=32):
    x = np.linspace(-3., 3., n, endpoint=False)
    return dict(axes=[dict(min=-3., max=3., points=n, mass=1.)], states=1,
                potential=(.75*x*x+.06*x**3+.035*x**4).tolist(),
                initial=dict(center=[-.35], sigma=[.29], momentum=[-2.7]),
                dt=.23, duration=1., detectors=[dict(axis=0, name="right", weights=(x > 0)*1.)])


class NuclearQFT(unittest.TestCase):
    @unittest.skipUnless(find_spec("qiskit"), "Install the quantum extra to test QFT circuits")
    def test_positions_against_existing_solver(self):
        m = model()
        m["detectors"] += [dict(name=str(j), axis=0, weights=w) for j, w in enumerate(np.eye(32))]
        for mass in (1., 2.):
            sample = dict(masses=[mass])
            out = qft["calculate"](m, sample)
            control = wave["propagate"](m, sample=sample)["trace"][-1]
            np.testing.assert_allclose(out["probabilities"],
                [control["detectors"][str(i)] for i in range(32)], atol=1e-12, rtol=0.)
            self.assertAlmostEqual(out["meanPosition"], control["meanPosition"][0], places=12)
            self.assertAlmostEqual(out["positionStd"], control["positionStd"][0], places=12)
            self.assertAlmostEqual(out["detectors"]["right"], control["detectors"]["right"], places=12)
            self.assertLess(out["maxAmplitudeError"], 1e-12)
            self.assertEqual(out["steps"], 5)
            self.assertAlmostEqual(out["dtFs"], .2)
            self.assertGreater(out["twoQDepth"], 0)
            self.assertGreaterEqual(out["twoQ"], out["twoQDepth"])
            self.assertFalse(out["hardwareSubmission"])
            json.dumps(out, allow_nan=False)

    @unittest.skipUnless(find_spec("qiskit"), "Install the quantum extra to test QFT circuits")
    def test_signed_modes_nyquist_and_circuit(self):
        from qiskit.quantum_info import Statevector
        n = 16
        orders = np.array([3, -2, -8])
        waves = np.exp(2j*np.pi*np.outer(np.arange(n), orders)/n)/np.sqrt(n*len(orders))
        m = dict(model(n), initial=dict(wavefunction=waves.sum(axis=1)), potential=.35, duration=1.1, dt=.3)
        energy = .35+wave["KINETIC"]*(2*np.pi*orders/6)**2
        expected = waves @ np.exp(-1j*energy*m["duration"]/wave["HBAR"])
        measured = qft["build_circuit"](m, measure=True)
        self.assertEqual(measured.count_ops()["measure"], 4)
        self.assertEqual(measured.num_qubits, 4)
        actual = Statevector.from_instruction(measured.remove_final_measurements(inplace=False)).data
        phase = np.angle(np.vdot(expected, actual))
        np.testing.assert_allclose(actual*np.exp(-1j*phase), expected, atol=1e-12, rtol=0.)

    def test_unsupported(self):
        for m in (model(15), dict(model(), potential=-1j), dict(model(), states=2),
                  dict(model(), products=[dict(name="loss")]), dict(model(), dt=0.),
                  dict(model(), initial=dict(components=[dict()]))):
            with self.assertRaises(ValueError):
                qft["calculate"](m)
        with self.assertRaises(ValueError):
            qft["build_circuit"](model(), sample=dict(temperature=300.))


if __name__ == "__main__":
    unittest.main()
