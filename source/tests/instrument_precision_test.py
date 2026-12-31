"""Independent bin integration, weak signed transients and very weak ion tails."""
import math
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from scipy.constants import atomic_mass, elementary_charge

mod = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"observation_instrument.py"))
calculate = mod["calculate"]
blur = mod["_blur"]
FWHM = math.sqrt(8*math.log(2))


def integral(a, b):
    def cdf(z):
        return .5*math.erfc(-z/math.sqrt(2))
    return cdf(-a)-cdf(-b) if a >= 0 else cdf(b)-cdf(a)


def brute(x, y, sigma, boundary):
    mid = x[:-1] + np.diff(x)/2
    edges = np.r_[0. if boundary=="causal" else -np.inf, mid, np.inf]
    out = []
    for t in x:
        lo = max(0, edges.searchsorted(t-8*sigma)-1)
        hi = min(len(x), edges.searchsorted(t+8*sigma))
        out.append(math.fsum(y[j]*integral((edges[j]-t)/sigma, (edges[j+1]-t)/sigma)
                             for j in range(lo, hi)))
    return out


class InstrumentPrecision(unittest.TestCase):
    def test_regular_response_including_window_ties(self):
        rng = np.random.default_rng(610)
        for n in (16, 17, 126, 257):
            x = np.arange(n)*.125
            y = rng.normal(size=n)
            y[0], y[-1] = 3., 2.
            for sigma in (.001, .125*2.5/8, .091, .8, 120.):
                width = sigma*FWHM
                for mode in ("causal", "hold"):
                    with self.subTest(n=n, mode=mode, sigma=sigma):
                        result = blur(x, y, width, mode)
                        ref = brute(x, y, width/FWHM, mode)
                        np.testing.assert_allclose(result, ref, rtol=0., atol=3.e-15)

    def test_irregular_and_rounded_half_steps(self):
        x = np.arange(110)*.125
        x[27] = np.nextafter(x[27], np.inf)
        for grid in (x, 2.**52+np.arange(110)):
            y = np.sin(grid)
            with patch.object(np, "correlate", side_effect=AssertionError("not a common stencil")):
                got = blur(grid, y, FWHM, "hold")
            np.testing.assert_allclose(got, brute(grid, y, 1., "hold"), rtol=0., atol=1.e-15)

    def test_endpoints_and_no_wrap(self):
        x = np.arange(257)*.25
        for mode in ("hold", "causal"):
            for site in (0, -1):
                y = np.zeros_like(x)
                y[site] = 1.
                actual = blur(x, y, FWHM, mode)
                self.assertTrue(np.all(actual>=0.))
                self.assertEqual(actual[-1 if site==0 else 0], 0.)
                np.testing.assert_allclose(actual, brute(x, y, 1., mode), rtol=2.e-13, atol=0.)

    def test_signed_sub_ulp_transient(self):
        t = np.arange(65)*.25
        for delta in (-1.e-19, 1.e-19):
            for width in (0., FWHM):
                out = calculate(dict(kind="transientAbsorption", timesFs=t, offAbsorbance=1.,
                                     incidentPhotons=1.e10, deltaAbsorbance=delta,
                                     instrument=dict(fwhm=width)))
                for i in (0, 2, 16, 61, 64):
                    expected = .5*math.erfc(-t[i]/math.sqrt(2)) if width else 1.
                    self.assertAlmostEqual(out["rows"][i]["signal"]/delta, expected, places=13)
                    # Two identical stored counts cannot recover the synthetic signal.
                    self.assertEqual(out["rows"][i]["recovered"], 0.)

    def test_opaque_sample_preserves_transmitted_intensity(self):
        t = np.arange(97)*.25
        out = calculate(dict(kind="transientAbsorption", timesFs=t, offAbsorbance=0.,
                             incidentPhotons=1.e7, deltaAbsorbance=20.,
                             instrument=dict(fwhm=FWHM)))
        self.assertAlmostEqual(out["rows"][0]["signal"], math.log10(2.), places=13)
        self.assertAlmostEqual(out["rows"][-1]["signal"], 20., places=13)
        self.assertAlmostEqual(out["rows"][-1]["recovered"], 20., places=13)

    def test_ion_tails_and_large_offset_counts(self):
        scale = 1.e-6*math.sqrt(2*1000*elementary_charge/atomic_mass)
        r = calculate(dict(kind="tof", voltageV=1000., flightM=scale,
                           timesNs=np.arange(900, 1101), ions=[dict(massU=1., charge=1, count=1.)],
                           instrument=dict(fwhm=FWHM)))
        center = r["peaks"][0]["timeNs"]
        for j in (90, 91, 100, 109, 110, 115):
            t = r["rows"][j]["x"]-center
            exact = integral(t-.5, t+.5)
            self.assertAlmostEqual(r["rows"][j]["signal"]/exact, 1., places=12)
        obs = calculate(dict(kind="calibrate", rawAxis=[1.], axisUnit="fs",
                             counts=[1.e15], referenceCounts=[1.e15+1.]))
        self.assertAlmostEqual(obs["rows"][0]["recovered"]/math.log1p(1.e-15), 1/math.log(10), places=14)


if __name__ == "__main__":
    unittest.main()
