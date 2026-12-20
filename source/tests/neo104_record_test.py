"""Recompute the reported scan-option comparison from the archived runs."""
from pathlib import Path
import hashlib
import json
import statistics
import unittest

here=Path(__file__).resolve().parent
docs=here.parent/"docs"
if not (docs/"neo104.json").exists():
    docs=here.parents[1]/"docs"


class ScanOptionEvidenceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report=json.loads((docs/"neo104.json").read_bytes())
        cls.jobs={job["basis"]:job for job in json.loads((here/"neo_lab102.json").read_bytes())["scans"]}

    def test_runs(self):
        runs=self.report["runs"]
        self.assertEqual(sorted((r["basis"],r["workers"]) for r in runs),
                         [("6-31g",1),("6-31g",4),("cc-pvdz",1),("cc-pvdz",4)])
        for run in runs:
            key=hashlib.sha256(json.dumps(self.jobs[run["basis"]],sort_keys=True).encode()).hexdigest()
            self.assertEqual(run["fixtureSha256"],key)
            self.assertEqual(run["settings"],dict(cores=1,maxCycle=150,memoryMB=3072))
            self.assertEqual(run["rejected"],[])
            results=run["results"]
            self.assertEqual(set(results),set(run["options"]))
            expected={"default","energy"} if run["workers"]==1 else {"default","share","fork","share+fork","energy+share+fork"}
            self.assertEqual(set(results),expected)
            reference=statistics.median(results["default"]["seconds"])
            for name,row in results.items():
                self.assertEqual(len(row["seconds"]),5)
                self.assertGreater(min(row["seconds"]),0)
                self.assertEqual(row["medianSeconds"],statistics.median(row["seconds"]))
                self.assertAlmostEqual(row["ratioToDefault"],reference/row["medianSeconds"])
                self.assertGreaterEqual(row["ratioToDefault"],1)
                self.assertEqual(row["verificationRetries"],0)
                for errors in (row["fixture"],row["vsDefault"]):
                    self.assertLess(max(errors.values()),2e-10)
                energy="energy_options" in run["options"][name]
                self.assertEqual(energy,name.startswith("energy"))
                # The energy acceptance stops the predictor earlier. The other options keep its path.
                builds=results["default"]["fockBuilds"]
                if energy:
                    self.assertLess(row["fockBuilds"],builds)
                else:
                    self.assertLessEqual(abs(row["fockBuilds"]-builds),2)


if __name__=="__main__":
    unittest.main()
