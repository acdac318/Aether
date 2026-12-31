"""Reference solutions and synthetic challenges. No private data or network."""
import json
import math
from pathlib import Path
import runpy
import unittest
import numpy as np


ROOT = Path(__file__).resolve().parents[1]
engine = runpy.run_path(str(ROOT/"bridge/tunnel_dynamics.py"))
calculate = engine["calculate"]


def example():
    return json.loads((ROOT/"examples/tunnel-dynamics.json").read_text(encoding="utf-8"))


def single(**settings):
    row = dict(id="case", isotope="HH", splittingHz=5, dephasingPerS=0)
    row.update(settings)
    return calculate({"cases": [row]})["cases"][0]


class DynamicsTests(unittest.TestCase):
    def test_block_boundaries_and_independent_lists(self):
        rows = [dict(id=str(i),isotope="HD" if i%2 else "HH",
                     splittingHz=5 if i%3 else 0, dephasingPerS=0)
                for i in range(259)]
        results = calculate(dict(cases=rows))["cases"]
        refs = [single(splittingHz=f)["coherent"] for f in (0,5)]
        for i,case in enumerate(results):
            self.assertEqual(case["id"],str(i))
            self.assertEqual(case["coherent"],refs[int(i%3!=0)])
        results[1]["coherent"]["probabilityB"][0] = 7.
        self.assertEqual(results[2]["coherent"]["probabilityB"][0],0.)

    def test_filtered_signal_across_tiles(self):
        stm = engine["_stm"]
        for i,(n,band,noise,forward,reverse) in enumerate([
                (1023,10.,.7,8.,2.), (1024,.001,0.,9.,13.),
                (16641,40.,0.,2.,9.), (33000,31.,2.3,3.,22.),
                (65537,1.e6,14.,11800.,13121.), (131073,1.e-9,5.,0.,4.)]):
            s = dict(seed=431, durationS=n/16384, sampleHz=16384, bandwidthHz=band,
                     currentAPa=55., currentBPa=35., noisePa=noise)
            self.assertEqual(stm(s,forward,reverse,i),stm(s,forward,reverse,i,batch=False))

    def test_threshold_guard_and_sample_time_jump(self):
        tail = engine["_sample_tail"]
        noise = np.zeros(260)
        noise[256] = .6
        self.assertIsNone(tail(1.,1.,math.inf,None,0,0.,255.,1.,noise,0,[0,0],[0.,0.],[0,0]))
        counts,exposure,actual = [0,0],[0.,0.],[0,0]
        noise[256] = 0.
        ok = tail(1.,100.,256.,lambda i:math.inf,0,0.,255.,1.,noise,0,counts,exposure,actual)
        self.assertTrue(ok)
        self.assertEqual((counts,exposure,actual),([1,0],[2.,2.],[1,0]))

    def test_unitary(self):
        for bias in (0, -12, 12):
            case = single(biasHz=bias)
            self.assertIsNone(case["forwardPerS"])
            self.assertEqual(case["regime"], "coherent")
            transient = case["coherent"]
            gap = math.hypot(5, bias)
            t = np.array(transient["timeS"])
            exact = (5/gap*np.sin(math.pi*gap*t))**2
            np.testing.assert_allclose(transient["probabilityB"], exact, atol=1.e-13)

    def test_critical_damping(self):
        delta = math.tau*5
        case = single(dephasingPerS=2*delta)
        transient = case["coherent"]
        x = delta*np.array(transient["timeS"])
        exact = (1-(1+x)*np.exp(-x))/2
        self.assertIsNone(case["reversePerS"])
        np.testing.assert_allclose(transient["probabilityB"], exact, atol=1.e-13)

    def test_direction_and_bath(self):
        case = single(splittingHz=0, forwardBathPerS=2, reverseBathPerS=3)
        self.assertEqual(case["stationaryB"], .4)
        t = np.array(case["coherent"]["timeS"])
        np.testing.assert_allclose(case["coherent"]["probabilityB"], .4*(1-np.exp(-5*t)), atol=1.e-14)
        self.assertIsNone(single(splittingHz=0)["stationaryB"])

    def test_strong_limit_and_pole(self):
        gamma = 200
        case = single(dephasingPerS=gamma)
        delta = math.tau*5
        self.assertAlmostEqual(case["forwardPerS"], delta**2/(2*gamma))
        exact = (gamma-math.sqrt(gamma**2-4*delta**2))/2
        self.assertAlmostEqual(case["rateApproximationCheck"]["blochDecayPerS"], exact)
        self.assertIsNone(single(dephasingPerS=gamma, dephasingErrorPerS=50)["forwardPerS"])

    def test_bounds_include_interior_maximum(self):
        case = single(dephasingPerS=400, dephasingErrorPerS=150, biasHz=60,
                      biasErrorHz=5, splittingErrorHz=1)
        lo, hi = case["symmetricRangePerS"]
        self.assertAlmostEqual(hi, (6*math.tau)**2/(4*55*math.tau))
        for hz in (4, 6):
            for g in (250, 350, 550):
                for b in (55, 60, 65):
                    k = .5*(hz*math.tau)**2*g/(g**2+(b*math.tau)**2)
                    self.assertLessEqual(lo-1.e-14, k)
                    self.assertLessEqual(k, hi+1.e-14)

    def test_holdout_and_directional_challenge(self):
        spec = example()
        report = calculate(spec)
        self.assertEqual(spec, example())
        self.assertEqual(report["calibration"]["splittingScale"], 1.)
        hh, dd, hd, dh, control, probe = report["cases"]
        self.assertEqual(report["validation"]["holdoutMismatchIds"], ["mixed-HD", "mixed-DH"])
        self.assertEqual(hh["comparison"]["status"], "compatible")
        self.assertEqual(dd["comparison"]["status"], "compatible")
        self.assertEqual(hd["comparison"]["status"], "positiveExcess")
        self.assertGreater(hd["comparison"]["allowedExtraSymmetricPerS"][0], 2.9)
        self.assertEqual(dh["comparison"]["status"], "incompatibleWithSymmetricChannel")
        self.assertIsNone(dh["comparison"]["allowedExtraSymmetricPerS"])
        self.assertNotIn("stm", control)
        spec["cases"][2]["observation"]["reversePerS"] = 1.e5
        self.assertEqual(calculate(spec)["calibration"], report["calibration"])
        json.dumps(report, allow_nan=False)

    def test_filter_and_reproducibility(self):
        spec = example()
        def signal():
            return calculate(spec)["cases"][0]["stm"]
        first = signal()
        self.assertEqual(first, signal())
        self.assertAlmostEqual(sum(first["apparentExposureS"]), 5)
        self.assertGreater(sum(first["trueCountsAB_BA"]), sum(first["detectedCountsAB_BA"]))
        spec["stm"].update(sampleHz=4000, noisePa=0, bandwidthHz=.001)
        slow = signal()
        self.assertEqual(first["trueCountsAB_BA"], slow["trueCountsAB_BA"])
        self.assertEqual(sum(slow["detectedCountsAB_BA"]), 0)

    def test_prediction_before_revealing_observations(self):
        spec = example()
        spec.pop("stm")
        hd = spec["cases"][2]
        obs = hd.pop("observation")
        before = calculate(spec)
        self.assertNotIn("comparison", before["cases"][2])
        hd["observation"] = dict(obs, forwardPerS=2., reversePerS=1.5)
        after = calculate(spec)
        self.assertEqual(before["calibration"], after["calibration"])
        self.assertEqual(before["cases"][2]["forwardPerS"], after["cases"][2]["forwardPerS"])
        self.assertEqual(after["cases"][2]["comparison"]["status"], "overprediction")
        self.assertIsNone(after["cases"][2]["comparison"]["allowedExtraSymmetricPerS"])

    def test_stm_budget(self):
        spec = example()
        spec["stm"].update(durationS=100000, sampleHz=.1)
        report = calculate(spec)
        self.assertEqual(report["cases"][0]["stm"]["status"], "eventBudgetExceeded")
        self.assertNotIn("preview", report["cases"][0]["stm"])

    def test_unsuitable_model_is_not_a_match(self):
        spec = example()
        spec["cases"][2]["dephasingPerS"] = 200
        report = calculate(spec)
        self.assertEqual(report["validation"]["unscoredIds"], ["mixed-HD"])
        self.assertNotIn("mixed-HD", report["validation"]["scoredIds"])
        self.assertNotIn("stm", report["cases"][2])

    def test_alternative_mechanisms(self):
        spec = example()
        del spec["stm"]
        check = calculate(spec)["challenge"]
        self.assertEqual(check["models"][0]["mismatchIds"], ["mixed-HD", "mixed-DH"])
        self.assertEqual(check["models"][1]["mismatchIds"], ["mixed-DH"])
        self.assertEqual(check["nextMeasurement"]["id"], "probe-HD")
        self.assertGreater(check["nextMeasurement"]["minGapPerS"], 3.9)
        spec["cases"][2]["observation"]["forwardPerS"] = 2000
        self.assertEqual(check["tests"], calculate(spec)["challenge"]["tests"])
        spec["alternatives"][0]["changes"]["probe-HD"] = {"splittingHz":40}
        self.assertIsNone(calculate(spec)["challenge"]["nextMeasurement"])
        for invalid in ("holdout", "observation", "isotope", "id"):
            spec["alternatives"][0]["changes"]["mixed-DH"] = {invalid:False}
            with self.assertRaises(ValueError):
                calculate(spec)

    def test_inapplicable_alternative(self):
        spec = example()
        del spec["stm"]
        spec["alternatives"][0]["changes"]["endpoint-H"] = {"dephasingPerS":0}
        check = calculate(spec)["challenge"]
        self.assertEqual(check["models"][1]["verdict"], "unresolved")
        self.assertIsNone(check["nextMeasurement"])

    def test_all_eight_site_patterns(self):
        import itertools
        cases = [dict(id="".join(bits), isotope="".join(bits), splittingHz=1, dephasingPerS=500)
                 for bits in itertools.product("HD", repeat=8)]
        result = calculate(dict(cases=cases))
        self.assertEqual(len(result["cases"]),256)
        self.assertEqual(len(result["validation"]["holdoutIds"]),254)

    def test_reject_invalid_inputs(self):
        for settings in (dict(biasHz=float("nan")), dict(dephasingPerS=True), dict(splittingErrorHz=6),
                         dict(isotope="DH", holdout=False), dict(temperature=2), dict(isotope="DDX")):
            with self.assertRaises(ValueError):
                single(**settings)
        for edit in (lambda q: q["cases"].pop(1), lambda q: q["stm"].update(durationS=1000000),
                     lambda q: q.update(observationSource=""), lambda q: q["cases"].append(q["cases"][0]),
                     lambda q: q["cases"][1]["observation"].update(forwardSigmaLog=0)):
            spec = example()
            edit(spec)
            with self.assertRaises(ValueError):
                calculate(spec)


if __name__ == "__main__":
    unittest.main(verbosity=2)
