"""Analytic and synthetic controls, including an independently propagated packet."""
import json
import math
from pathlib import Path
import runpy
import unittest

import numpy as np
from scipy.constants import Avogadro, atomic_mass, elementary_charge

BRIDGE = Path(__file__).resolve().parents[1] / "bridge"
calculate = runpy.run_path(str(BRIDGE/"observation_instrument.py"))["calculate"]


class InstrumentTests(unittest.TestCase):
    def test_population_needs_rate_and_gate(self):
        source = dict(photons=1e6, trace=[dict(timeFs=0, states=[1., 0.]),
                                          dict(timeFs=1, states=[.25, .75])])
        q = dict(kind="fluorescence", source=source, gateFs=100,
                 radiativeRatesPerS=[0, 1e9], instrument=dict(efficiency=.4))
        rows = calculate(q)["rows"]
        self.assertEqual(rows[0]["ideal"], 0.)
        self.assertAlmostEqual(rows[1]["counts"], 30.)
        self.assertAlmostEqual(rows[1]["recovered"], 75.)
        del q["radiativeRatesPerS"]
        with self.assertRaises(ValueError):
            calculate(q)

    def test_lif_wavepacket(self):
        # Both packets have unit electronic population and very different overlap.
        propagate = runpy.run_path(str(BRIDGE/"observation_wave.py"))["propagate"]
        x = np.linspace(1., 9., 256, endpoint=False)
        window = np.exp(-.5*((x-4.)/.3)**2)
        q = dict(kind="lif", molecules=2e4, excitationProbability=.04,
                 fluorescenceYield=.25, detector="probe", instrument=dict(efficiency=.5))
        values = []
        for center in (4., 6.):
            wave = propagate(dict(axes=[dict(min=1., max=9., points=256, mass=10.)],
                                  states=1, potential=0., dt=.05, duration=.1,
                                  initial=dict(state=0, center=[center], sigma=[.2]),
                                  detectors=[dict(axis=0, state=0, name="probe", weights=window)]))
            values.append(calculate(dict(q, source=wave))["rows"][0]["counts"])
        self.assertAlmostEqual(values[0], 100*.3/math.hypot(.2, .3), places=8)
        self.assertLess(values[1], .001)
        with self.assertRaises(ValueError):
            calculate(dict(q, source=dict(trace=[dict(time=0, populations=[1.])])))

    def test_absorbance_and_resolution(self):
        sigma = math.log(10)*1000/Avogadro
        q = dict(kind="absorbance", wavelengthsNm=[200, 201, 202],
                 crossSectionCm2=[0, sigma, 0], pathCm=1, concentrationM=1, incidentPhotons=2e4)
        sample = calculate(q)["rows"][1]
        self.assertAlmostEqual(sample["recovered"], 1.)
        self.assertAlmostEqual(sample["counts"], 2000.)
        blurred = calculate(dict(q, instrument=dict(fwhm=2)))["rows"][1]
        p = math.erf(.5*math.sqrt(math.log(2)))
        self.assertAlmostEqual(blurred["signal"], -math.log10(1-.9*p))
        self.assertLess(blurred["signal"], p)  # broadening log intensity would give p
        r = calculate(dict(kind="absorbance", incidentPhotons=20,
                           source=dict(rows=[dict(nm=200, absorbedFraction=.9)])))
        self.assertAlmostEqual(r["rows"][0]["signal"], 1.)

    def test_signed_transient_absorption(self):
        source = dict(trace=[dict(time=0, populations=[1., 0.]), dict(time=1, populations=[.5, .5])])
        q = dict(kind="transientAbsorption", source=source, incidentPhotons=1e5,
                 offAbsorbance=.5, pathCm=2., concentrationM=.3,
                 deltaCrossSectionCm2=[0., -1000*math.log(10)/Avogadro])
        rows = calculate(q)["rows"]
        self.assertAlmostEqual(rows[1]["recovered"], -.3)
        self.assertGreater(rows[1]["counts"], rows[1]["referenceCounts"])
        self.assertAlmostEqual(rows[0]["signal"], 0.)
        self.assertAlmostEqual(calculate(dict(q, instrument=dict(fwhm=.75)))["rows"][1]["ideal"], -.3)
        with self.assertRaises(ValueError):
            calculate(dict(q, offAbsorbance=.1))

    def test_mass_time_and_normalization(self):
        voltage = 1000.
        length = 1e-6*math.sqrt(2*voltage*elementary_charge/(20*atomic_mass))
        q = dict(kind="tof", voltageV=voltage, flightM=length, delayNs=10,
                 timesNs=list(range(900, 1121)), ions=[dict(massU=40, charge=2, count=120),
                         dict(massU=20, charge=1, product="P", ionization=.2)],
                 source=dict(products=dict(P=.5)), molecules=1000, instrument=dict(fwhm=20))
        r = calculate(q)
        self.assertAlmostEqual(r["peaks"][0]["timeNs"], 1010.)
        self.assertAlmostEqual(r["rows"][110]["massOverCharge"], 20.)
        self.assertAlmostEqual(sum(row["signal"] for row in r["rows"]), 220.)
        self.assertAlmostEqual(r["rows"][110]["ideal"], 220.)
        self.assertLess(r["rows"][110]["signal"], 12.)
        json.dumps(r, allow_nan=False)

    def test_inverse_noise_and_clipping(self):
        setup = dict(axisScale=2., axisOffset=8, gain=3., offset=5., background=2.,
                     efficiency=[.5, .2, 0.], saturation=100.)
        q = dict(kind="spectrum", wavelengthsNm=[550., 551., 552.], photons=[10., 200., 20.],
                 instrument=setup)
        rows = calculate(q)["rows"]
        raw = [r["counts"] for r in rows]
        self.assertEqual(raw, [26., 100., 11.])
        inv = calculate(dict(kind="calibrate", rawAxis=[r["rawX"] for r in rows], axisUnit="nm",
                             counts=raw, instrument=setup))["rows"]
        self.assertEqual([r["recovered"] for r in inv], [10., None, None])
        self.assertEqual([r["x"] for r in inv], q["wavelengthsNm"])
        noisy = dict(q, instrument=dict(setup, readNoise=2., shotNoise=True, seed=10))
        self.assertEqual(calculate(noisy), calculate(noisy))
        self.assertAlmostEqual(calculate(noisy)["rows"][0]["noiseStd"], math.sqrt(67.))
        paired = calculate(dict(kind="calibrate", rawAxis=[1], axisUnit="nm", counts=[10.],
                                referenceCounts=[100.]))
        self.assertAlmostEqual(paired["rows"][0]["recovered"], 1.)
        for change in (dict(gain=0), dict(fwhm=-1), dict(efficiency=1.5), dict(shotNoise="yes")):
            with self.assertRaises(ValueError):
                calculate(dict(q, instrument=change))


if __name__ == "__main__":
    unittest.main()
