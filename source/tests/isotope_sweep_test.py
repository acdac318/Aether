"""Check every H/D pattern in the cyclic four-pair fixture against explicit solves."""
from collections import Counter
from copy import deepcopy
from itertools import product
import json
from math import comb
import os
from pathlib import Path
import runpy
import time
import unittest
from unittest.mock import patch

for name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
api = runpy.run_path(str(ROOT / "bridge/isotope_sweep.py"))
calculate = api["calculate"]
EXAMPLE = json.loads((ROOT / "examples/isotope-sweep.json").read_text(encoding="utf-8"))


def two_sites(**options):
    surface = deepcopy(EXAMPLE["surface"])
    surface.update(coordinates=surface["coordinates"][:2], couplings=[], **options)
    return dict(kind="isotopeSweep", surface=surface)


class IsotopeSweep(unittest.TestCase):
    def test_256_patterns(self):
        runs = []
        for job in (deepcopy(EXAMPLE), dict(deepcopy(EXAMPLE), permutations=[])):
            start = time.perf_counter()
            result = calculate(job)
            elapsed = time.perf_counter() - start
            print(f'{result["solves"]} path solves in {elapsed:.3f} s', flush=True)
            json.dumps(result, allow_nan=False)
            self.assertTrue(result["converged"])
            self.assertEqual(result["massInversions"], [])
            self.assertEqual(result["physicalConvergence"], "unresolved")
            self.assertEqual(result["patterns"], 256)
            self.assertEqual(result["siteLabels"], [c["label"] for c in EXAMPLE["surface"]["coordinates"]])
            self.assertEqual(len(result["table"]["rows"]), 256)
            self.assertEqual([g["resolved"] for g in result["groups"]], [comb(8, k) for k in range(9)])
            self.assertEqual(result["chart"]["x"], list(range(9)))
            self.assertAlmostEqual(result["fullDActionChange"], 4.474509916956222, delta=1e-7)
            runs.append(result)
        reduced, full = runs
        self.assertEqual((reduced["solves"], full["solves"]), (70, 256))
        # The four rotations fix 256, 4, 16 and 4 strings respectively.
        reps = {row["pattern"]: row["multiplicity"] for row in reduced["representatives"]}
        self.assertEqual(Counter(reps.values()), {1: 4, 2: 6, 4: 60})
        self.assertEqual(Counter(row[7] for row in reduced["table"]["rows"]), reps)
        expected = {"".join(p) for p in product("HD", repeat=8)}
        raw = {row[0]: row for row in full["table"]["rows"]}
        self.assertEqual(set(raw), expected)
        self.assertEqual({r[0] for r in reduced["table"]["rows"]}, expected)
        errors = np.zeros(3)
        for row in reduced["table"]["rows"]:
            pattern, d, hdo, action, delta, nonadditive, resolved, rep = row
            self.assertTrue(resolved and raw[pattern][6])
            self.assertEqual(raw[pattern][7], pattern)
            self.assertIn(rep, {pattern[i:] + pattern[:i] for i in range(0, 8, 2)})
            self.assertEqual(d, pattern.count("D"))
            self.assertEqual(hdo, sum(a != b for a,b in zip(pattern[::2], pattern[1::2])))
            self.assertEqual(row[:3], raw[pattern][:3])
            errors = np.maximum(errors, np.abs(np.subtract(row[3:6], raw[pattern][3:6])))
            self.assertAlmostEqual(delta, action - raw["HHHHHHHH"][3], places=9)
            singles = ["H"*i + "D" + "H"*(7-i) for i, b in enumerate(pattern) if b == "D"]
            self.assertAlmostEqual(nonadditive, delta - sum(raw[p][4] for p in singles), places=9)
        print("Maximum |reduced - full| in action, change, nonadditivity:", errors)
        np.testing.assert_allclose(errors, 0, atol=1e-9, rtol=0)
        for group in reduced["groups"]:
            values = [r[3] for r in raw.values() if r[1] == group["deuteriums"]]
            self.assertAlmostEqual(group["minAction"], min(values), places=9)
            self.assertAlmostEqual(group["maxAction"], max(values), places=9)
            self.assertAlmostEqual(group["spread"], max(values) - min(values), places=9)

    def test_endpoints_match_single_instanton(self):
        job = two_sites()
        plain = api["_path"]["calculate"](job["surface"])
        sweep = calculate(job)
        self.assertTrue(plain["converged"] and sweep["converged"])
        self.assertEqual(sweep["solves"], 4)
        rows = {r[0]: r for r in sweep["table"]["rows"]}
        for isotope in ("H", "D"):
            self.assertAlmostEqual(rows[isotope*2][3], plain[isotope]["actionOverHbar"])
        self.assertAlmostEqual(sweep["fullDActionChange"], plain["logAmplitudeRatioHD"])
        self.assertTrue(all(r[2] is None for r in rows.values()))
        self.assertGreater(rows["DD"][5], 0)

    def test_unresolved_paths_do_not_contribute_ranges(self):
        out = calculate(two_sites(beadCounts=[5, 9], maxIterations=1))
        self.assertFalse(out["converged"])
        self.assertIsNone(out["chart"])
        self.assertIsNone(out["fullDActionChange"])
        self.assertFalse(out["groups"])
        for row in out["table"]["rows"]:
            self.assertFalse(row[6])
            self.assertEqual(row[4:6], [None, None])

    def test_inversion_across_unresolved_intermediates(self):
        # Artificial competing minima, with both single-D paths unresolved.
        def competing_paths(surface, mass, settings, deadline):
            d = int((mass > 1.5).sum())
            return dict(actionOverHbar=[4., 4.5, 3.][d], converged=d != 1, seed="synthetic",
                        refinements=[], synchronicity={})

        with patch.dict(api["_path"], solve=competing_paths):
            out = calculate(two_sites())
        self.assertEqual(out["massInversions"], [["HH", "DD"]])
        self.assertFalse(out["converged"])
        self.assertIsNone(out["fullDActionChange"])
        self.assertFalse(out["groups"])
        self.assertTrue(all(not r[6] for r in out["table"]["rows"]))

    def test_symmetry_requires_invariant_problem(self):
        for field in ("mass", "coupling", "shift", "pairing", "seed", "path", "permutation"):
            job = deepcopy(EXAMPLE)
            s = job["surface"]
            if field == "mass":
                s["coordinates"][0]["massU"] = 1.01
            elif field == "coupling":
                s["couplings"][0]["strengthEV"] *= 2
            elif field == "shift":
                s["coordinates"][1]["shiftsA"] = {"T2": .09}
            elif field == "pairing":
                job["waterPairs"].pop()
            elif field == "seed":
                s["seedOffsetsFs"] = [{"T1": 2}]
            elif field == "path":
                s["initialPathA"] = [[c[k] for c in s["coordinates"]] for k in ("startA", "endA")]
            else:
                job["permutations"][0][0] = "S2"
            with self.subTest(field=field), self.assertRaises(ValueError):
                calculate(job)

    def test_invalid_sites_and_budget(self):
        for pairs in ([["T1", "T1"]], [["T1", "S1"], ["S1", "T1"]], [["T1", "other"]]):
            with self.subTest(pairs=pairs), self.assertRaises(ValueError):
                calculate(dict(two_sites(), waterPairs=pairs))
        job = two_sites()
        for coord in job["surface"]["coordinates"]:
            coord["deuterate"] = False
        with self.assertRaises(ValueError):
            calculate(job)
        job = two_sites()
        job["surface"]["coordinates"] = [
            dict(job["surface"]["coordinates"][0], label=f"T{i}") for i in range(20)]
        with self.assertRaisesRegex(ValueError, "memory"):
            calculate(dict(job, memoryMB=256))


if __name__ == "__main__":
    unittest.main()
