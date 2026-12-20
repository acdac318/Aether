"""Verify the bundled measurements and use synthetic controls for exclusion rules."""
import json
import math
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"bridge"))
import comparison_benchmark as benchmark
import study_api


class BenchmarkTests(unittest.TestCase):
    def setUp(self):
        self.job=json.loads((ROOT/"examples/comparison-benchmark.json").read_bytes())

    def test_saved_diatomics(self):
        report=benchmark.calculate(self.job)
        json.dumps(report,allow_nan=False)
        self.assertTrue(report["converged"])
        self.assertEqual(len(report["rows"]),12)
        self.assertEqual(report["quantumAdvantage"]["status"],"not-applicable")
        for r in self.job["results"]:
            self.assertLess(r["diagnostics"]["refinementCm1"],.1)
            self.assertLess(r["diagnostics"]["forceResidualHaBohr"],1e-7)
            self.assertEqual(len(r["wallSeconds"]),3)
        distances,frequencies=report["comparisons"]
        self.assertAlmostEqual(distances["mae"],.0175017726)
        self.assertAlmostEqual(frequencies["mae"],89.57177858)
        self.assertAlmostEqual(frequencies["baselineMAE"],321.32865553)
        self.assertEqual(frequencies["n"],3)
        self.assertLess(frequencies["speedup"],1)
        self.assertIsNone(frequencies["costRatio"])
        self.assertTrue(all(r["combinedSigma"] is None for r in report["rows"]))

    def test_incomplete_pairs(self):
        self.job["results"]=[r for r in self.job["results"] if r["referenceId"]!="CO-re" or r["methodId"]!="MP2"]
        self.job["results"][0]["conditions"]["phase"]="solid"
        report=benchmark.calculate(self.job)
        self.assertFalse(report["converged"])
        self.assertEqual((report["excludedCount"],report["missingCount"]),(1,1))
        pair=report["comparisons"][0]
        self.assertEqual(pair["referenceIds"],["HF-re"])
        self.assertAlmostEqual(pair["baselineMAE"],abs(.9014858498444653-.916808))
        self.assertEqual(report["rows"][0]["reason"],"conditions mismatch")

    def test_study_and_ui_artifact(self):
        study=study_api.execute(self.job)
        expected=json.loads((ROOT/"examples/comparison-benchmark-result.json").read_bytes())
        self.assertEqual(study,benchmark.calculate(self.job))
        # math.hypot can vary by one ulp between supported Python platforms.
        for actual,stored in zip(study["summary"],expected["summary"],strict=True):
            for k,v in actual.items():
                if isinstance(v,float):
                    self.assertAlmostEqual(v,stored[k],places=10)
                    stored[k]=v
        self.assertEqual(study,expected)
        metrics=study_api.extract(study)
        self.assertEqual(len(metrics),16)
        self.assertAlmostEqual(metrics["MP2.omega_e.cm⁻¹.experiment.mae"],89.57177858)

    def test_incompatible_values_and_exclusions(self):
        for changes in (dict(converged=False),dict(value=True),dict(value=math.nan),
                        dict(unit="eV"),dict(sigma=-1),dict(molecule="NO"),
                        dict(property="fundamental"),dict(excludeReason="wrong electronic state")):
            with self.subTest(changes=changes):
                self.setUp()
                self.job["results"][0].update(changes)
                report=benchmark.calculate(self.job)
                self.assertEqual(report["excludedCount"],1)
                self.assertTrue(report["rows"][0]["reason"])
                self.assertIsNone(report["rows"][0]["error"])
                json.dumps(report,allow_nan=False)

    def test_unit_conversion_and_uncertainty(self):
        self.job["references"][0]["sigma"]=.003
        self.job["results"][0].update(unit="pm",sigma=.4,value=110.2685)
        row=benchmark.calculate(self.job)["rows"][0]
        self.assertAlmostEqual(row["combinedSigma"],.005)
        self.assertAlmostEqual(row["zScore"],1.)
        self.job["references"][2].update(value=112.8323,unit="pm",sourceType="reference")
        out=benchmark.calculate(self.job)
        self.assertEqual(len(out["summary"]),6)
        self.assertEqual(out["comparisons"][0]["n"],2)
        self.assertAlmostEqual(out["rows"][4]["reference"],1.128323)

    def test_unpaired_timings_and_costs(self):
        for r in self.job["results"]:
            r.update(cost=6 if r["methodId"]=="RHF" else 3,currency="JPY")
        self.assertEqual(benchmark.calculate(self.job)["comparisons"][0]["costRatio"],2.)
        self.job["results"][0].update(timingScope="solve only",currency="USD")
        pair=benchmark.calculate(self.job)["comparisons"][0]
        self.assertIsNone(pair["costRatio"])
        self.assertIsNone(pair["speedup"])
        self.assertEqual(pair["n"],3)

    def test_duplicate_rows_and_invalid_sources(self):
        self.job["results"].append(self.job["results"][0])
        with self.assertRaises(ValueError):
            benchmark.calculate(self.job)
        self.job["results"].pop()
        self.job["references"][0].pop("source")
        with self.assertRaises(ValueError):
            benchmark.calculate(self.job)

    def test_eligibility_screen_with_synthetic_inputs(self):
        alternative=self.job["methods"][1]
        alternative.update(engine="quantum-simulator",backend="synthetic",evidence="synthetic test")
        for r in self.job["results"]:
            wall=[9,10,11] if r["methodId"]=="RHF" else [5,4,6]
            r.update(cost=1,currency="JPY",timingScope="end-to-end",wallSeconds=wall,sigma=.001)
        for ref in self.job["references"]:
            ref.update(sigma=.001,tolerance=.1 if ref["property"]=="re" else 500)
        def screen():
            return benchmark.calculate(self.job)["quantumAdvantage"]
        self.assertEqual(screen()["status"],"not-established")
        alternative["engine"]="quantum-hardware"
        self.assertEqual(screen()["status"],"candidate")
        self.assertFalse(screen()["proven"])
        self.job["results"][0]["wallSeconds"]=[5,8,7]
        self.assertEqual(screen()["status"],"not-established")
        self.job["references"][1]["sigma"]=None
        self.job["results"][-1]["converged"]=False
        self.assertGreaterEqual(len(screen()["reasons"]),3)

    def test_source_package_mapping(self):
        project=(ROOT.parent/"pyproject.toml").read_text(encoding="utf-8")
        self.assertIn('aether_research = "source/bridge"',project)
        self.assertTrue((ROOT/"bridge/comparison_benchmark.py").is_file())


if __name__=="__main__":
    unittest.main()
