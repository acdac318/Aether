"""Checks of stationary path sensitivity and conditional PES sampling design."""
from copy import deepcopy
import json
import os
from pathlib import Path
import runpy
import unittest

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
api = runpy.run_path(str(ROOT / "bridge/instanton_sampling.py"))
EXAMPLE = json.loads((ROOT / "examples/instanton-sampling.json").read_text(encoding="utf8"))
HBAR = api["HBAR"]


def paths(h, d):
    return dict(imaginaryTimeFs=[0, HBAR, 2*HBAR],
                H=dict(pathA=[[0], [h], [3]]), D=dict(pathA=[[0], [d], [3]]))


class Sampling(unittest.TestCase):
    def test_endpoint_quadrature_and_cancellation(self):
        np.testing.assert_allclose(api["_weights"]([0, 2*HBAR, 6*HBAR]), [1, 3, 2])
        nodes, w = api["_sensitivity"](paths(-1, 1))
        np.testing.assert_array_equal(nodes.ravel(), [-1, 1])
        np.testing.assert_allclose(w, [-1, 1])
        gp = dict(lengthScaleA=.1, amplitudeEV=2.)
        points = [dict(id="A", pointA=[1], noiseEV=0, cost=1)]
        self.assertEqual(api["_plan"](paths(1, 1), points, gp, 1, np.inf), (0., []))

    def test_independent_cost_noise_and_duplicates(self):
        gp = dict(lengthScaleA=.01, amplitudeEV=2.)
        points = [dict(id=k, pointA=[v], noiseEV=noise, cost=cost)
                  for k,v,noise,cost in [("slow", -1, 0, 8), ("quick", 1, 2, 1),
                                         ("same", -1, 0, 9), ("far", 20, 0, 1)]]
        prior, chosen = api["_plan"](paths(-1, 1), points, gp, 4, np.inf)
        self.assertAlmostEqual(prior**2, 8.)
        self.assertEqual([c["id"] for c in chosen], ["quick", "slow"])
        self.assertAlmostEqual(chosen[0]["varianceReduction"], 2.)
        self.assertAlmostEqual(chosen[1]["varianceReduction"], 4.)
        self.assertAlmostEqual(chosen[1]["posteriorStd"]**2, 2.)

    def test_stationarity_against_reoptimized_barriers(self):
        model = dict(kind="instanton", beadCounts=[33, 65, 129], durationFs=45.,
                     coordinates=[dict(label="H", massU=1., startA=-.3, endA=.3,
                                       barrierEV=.09, deuterate=True),
                                  dict(label="X", massU=12., startA=0., endA=0.,
                                       forceEVPerA2=5., shiftsA={"H": .06})])
        solve = api["_path"]["calculate"]
        center = solve(model)
        nodes, w = api["_sensitivity"](center)
        derivative = w @ (1-(nodes[:, 0]/.3)**2)**2
        values = []
        for step in (1e-5, -1e-5):
            varied = deepcopy(model)
            varied["coordinates"][0]["barrierEV"] += step
            result = solve(varied)
            self.assertTrue(result["converged"])
            values.append(result["logAmplitudeRatioHD"])
        self.assertAlmostEqual(derivative, (values[0]-values[1])/2e-5, delta=1e-5)

    def test_greedy_plan_against_direct_conditioning(self):
        out = api["calculate"](EXAMPLE)
        self.assertTrue(out["converged"])
        self.assertEqual(out["physicalConvergence"], "unresolved")
        json.dumps(out, allow_nan=False)
        sol = api["_path"]["calculate"](EXAMPLE["surface"])
        points = EXAMPLE["candidates"]
        x = np.vstack((sol["H"]["pathA"], sol["D"]["pathA"], [p["pointA"] for p in points]))
        w = np.ones(len(sol["H"]["pathA"])) * sol["imaginaryTimeFs"][1] / HBAR
        w[[0, -1]] *= .5
        signed = np.r_[-w, w]
        n = len(signed)
        gp = EXAMPLE["gp"]
        dist = np.sum((x[:, None] - x[None, :])**2, axis=2)
        matrix = gp["amplitudeEV"]**2 * np.exp(-dist / (2*gp["lengthScaleA"]**2))
        target = signed @ matrix[:n, :n] @ signed
        cross = signed @ matrix[:n, n:]
        cov = matrix[n:, n:] + np.diag([p["noiseEV"]**2 for p in points])

        def variance(indices):
            block = cov[np.ix_(indices, indices)]
            return target - cross[indices] @ np.linalg.solve(block, cross[indices])

        self.assertAlmostEqual(out["priorStd"]**2, target, places=12)
        self.assertEqual(len(out["selected"]), EXAMPLE["batchSize"])
        chosen = []
        current = target
        for item in out["selected"]:
            scores = {i:(current - variance(chosen+[i]))/c["cost"]
                      for i,c in enumerate(points) if i not in chosen}
            index = max(scores, key=scores.get)
            self.assertEqual(item["id"], points[index]["id"])
            self.assertAlmostEqual(item["reductionPerCost"], scores[index], places=12)
            chosen.append(index)
            current = variance(chosen)
            self.assertAlmostEqual(item["posteriorStd"]**2, current, places=12)
        self.assertAlmostEqual(out["posteriorStd"]**2, current, places=12)

    def test_reject_unresolved_or_invalid(self):
        surface = dict(EXAMPLE["surface"], beadCounts=[5, 9], maxIterations=1)
        with self.assertRaisesRegex(ValueError, "stationary"):
            api["calculate"](dict(EXAMPLE, surface=surface))
        for override in [dict(batchSize=0), dict(batchSize=True), dict(batchSize=7),
                         dict(gp=dict(EXAMPLE["gp"], amplitudeEV=0)),
                         dict(gp=dict(EXAMPLE["gp"], lengthScaleA=-1)),
                         dict(gp=dict(EXAMPLE["gp"], lengthScaleA=float("inf"))),
                         dict(candidates=[EXAMPLE["candidates"][0]]*3)]:
            with self.subTest(override=override), self.assertRaises(ValueError):
                api["calculate"]({**EXAMPLE, **override})
        for change in [dict(pointA=[0]), dict(pointA=[0, 0, 0, float("nan")]),
                       dict(cost=0), dict(noiseEV=-.1), dict(id="")]:
            candidate = {**EXAMPLE["candidates"][0], **change}
            with self.subTest(change=change), self.assertRaises(ValueError):
                api["calculate"](dict(EXAMPLE, batchSize=1, candidates=[candidate]))


if __name__ == "__main__":
    unittest.main()
