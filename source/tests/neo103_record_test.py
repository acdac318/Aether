"""Recompute the reported scan, DFT and TDDFT comparisons from archived data."""
from pathlib import Path
import hashlib
import json
import statistics
import unittest

here=Path(__file__).resolve().parent
docs=here.parent/"docs"
if not (docs/"neo103.json").exists():
    docs=here.parents[1]/"docs"


class StudyEvidenceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.report=json.loads((docs/"neo103.json").read_bytes())

    def test_scans(self):
        for job in json.loads((here/"neo_lab102.json").read_bytes())["scans"]:
            rec=self.report["scans"][job["basis"]]
            ref=rec["public"]
            key=hashlib.sha256(json.dumps(job,sort_keys=True).encode()).hexdigest()
            for mode in ("candidate","joint","pool"):
                series=rec[mode]
                self.assertEqual(len(series["trials"]),3)
                med=statistics.median(r["seconds"] for r in series["trials"])
                self.assertAlmostEqual(ref["seconds"]/med,series["ratioToPublic"])
                for r in series["trials"]:
                    self.assertEqual(r["fixtureSha256"],key)
                    self.assertEqual(r["settings"],ref["settings"])
                    self.assertEqual(r["workers"],4 if mode=="pool" else 1)
                    self.assertEqual(len(r["details"]),8)
                    count=0
                    for i,p in enumerate(r["details"]):
                        self.assertEqual(p["index"],i)
                        self.assertEqual(p["solver"],"joint-verified")
                        info=p["integrals"]
                        self.assertEqual(info["reused"]+info["updated"],info["total"])
                        for iso in ("H","D"):
                            count+=p[iso]["fockBuilds"]
                            self.assertLess(p[iso]["jointResidual"],1e-8)
                            self.assertLess(p[iso]["nuclearResidual"],1e-8)
                        a,b=r["energiesHa"][i]
                        for x,y in (ref["energiesHa"][i],job["referenceEnergiesHa"][i]):
                            self.assertLess(max(abs(a-x),abs(b-y),abs((a-b)-(x-y))),2e-10)
                    self.assertEqual(count,series["fockBuilds"])

    def test_dft_and_response(self):
        for case in self.report["dft"]:
            ref=[t for t in case["trials"] if t["solver"]=="standard"]
            fast=[t for t in case["trials"] if t["solver"]=="semi"]
            self.assertEqual((len(ref),len(fast)),(3,3))
            self.assertAlmostEqual(case["speedup"],statistics.median(t["seconds"] for t in ref)/
                                   statistics.median(t["seconds"] for t in fast))
            for a,b in zip(ref,fast):
                self.assertEqual(b["mode"],"semi-verified")
                self.assertLess(abs(a["energyHa"]-b["energyHa"]),1e-11)
        for case in self.report["response"]:
            self.assertAlmostEqual(case["speedup"],statistics.median(case["standardSeconds"])/
                                   statistics.median(case["fastSeconds"]))
            self.assertLess(max(case["maxAbsDelta"].values()),1e-7)

    def test_combined_path(self):
        study=self.report["pipeline"]
        trials=study["trials"]
        self.assertEqual(len(trials),3)
        self.assertAlmostEqual(study["speedup"],statistics.median(row["standard"]["seconds"] for row in trials)/
                               statistics.median(row["combined"]["seconds"] for row in trials))
        for row in trials:
            a,b=row["standard"],row["combined"]
            self.assertEqual(b["neoDftSolver"],"semi-verified")
            self.assertEqual(b["responseKernel"],"mo-davidson")
            self.assertLess(abs(a["energyHa"]-b["energyHa"]),2e-10)
            self.assertEqual(len(a["states"]),3)
            self.assertEqual(len(b["states"]),3)
            for x,y in zip(a["states"],b["states"]):
                self.assertEqual(x["root"],y["root"])
                self.assertLess(max(x["residualHa"],y["residualHa"]),2e-9)
                self.assertLess(abs(x["excitationEV"]-y["excitationEV"]),1e-7)
                self.assertLess(abs(x["oscillatorStrength"]-y["oscillatorStrength"]),1e-7)


if __name__=="__main__":
    unittest.main()
