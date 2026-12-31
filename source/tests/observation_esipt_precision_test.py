"""Numerical controls for H/D transfer sampling and the bath phase integral."""
import json
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'bridge'))
import observation_esipt as es


class TransferPrecision(unittest.TestCase):
    def test_force_lag_against_integrated_impulse_response(self):
        # Integrate the oscillator impulse response twice, without subtracting
        # two nearly equal terms at small frequencies.
        u = np.array([0., 1e-9, .001, .003, .02, .25, .5, .51, 1., 3.7])
        dt = .04
        expected = [dt**3 * quad(lambda x: (1-x)*x*np.sinc(z*x/np.pi), 0., 1.)[0]
                    for z in u]
        np.testing.assert_allclose(es._force_lag(u, dt), expected, rtol=3e-15, atol=0.)

    def test_sampling_does_not_perturb_thermal_trajectories(self):
        job = json.loads((ROOT / 'examples/hbq-transfer.json').read_text(encoding='utf-8'))
        for isotope, mass in es.MASS.items():
            with self.subTest(isotope=isotope):
                m = es.prepare(job['model'], mass, 63)
                initial = es.sample(m['w'], 3, 298.15, 20261222)
                args = m, initial, .04, 120
                dense, _, _ = es.evolve(*args, 1)
                sparse, drift, energy = es.evolve(*args, 10)
                reference, _, ref_energy = es.evolve(*args, 10, fuse=False)
                np.testing.assert_array_equal(sparse, dense[::10])
                np.testing.assert_allclose(sparse, reference, rtol=0, atol=2e-13)
                self.assertLess(drift, 2e-13)
                self.assertAlmostEqual(energy, ref_energy, delta=2e-13)


if __name__ == '__main__':
    unittest.main()
