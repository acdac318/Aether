"""Run with python -m unittest discover -s tests -p 'observation_*_test.py'."""
import json
import math
from pathlib import Path
import runpy
import shutil
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
requires_node = unittest.skipUnless(shutil.which("node"), "Node.js required for the reduced calculation")
def api(name):
    return runpy.run_path(str(ROOT / "bridge" / (name+".py")))

calculate=api("materials_study")["calculate"]
freeze=api("quantum_observation")["freeze_yields"]
unblind=api("observation_validation")["unblind"]


class Observation(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.job=json.loads((ROOT/"examples/quantum-observation.json").read_text(encoding="utf-8"))

    @requires_node
    def test_reference(self):
        r=calculate(dict(self.job,reference=True))
        self.assertTrue(r["converged"])
        self.assertLess(r["reference"]["maxAbsDelta"],3e-6)
        self.assertLess(max(v['maxBalanceError'] for v in r['rows']),2e-12)
        self.assertLess(r["propagations"], len(r["rows"])*len(self.job["model"]["states"])*3)
        self.assertFalse(r["rows"][-1]["open"][1])

    @requires_node
    def test_balance(self):
        m=self.job["model"]
        m["states"]=m["states"][:1]
        m["couplings"]=[]
        m["channels"]=[dict(name="OH pair",products=["OH","OH"],rates=[.01],thresholdEV=0.)]
        m.pop("crossSectionCm2")
        r=calculate(self.job)
        for v in r["rows"]:
            self.assertAlmostEqual(v["yield"],2*(-math.expm1(-2)),places=11)
            self.assertIsNone(v["photons"])
            self.assertIsNone(v["expectedCounts"])
        m["channels"][0]["products"]=["OH"]
        with self.assertRaisesRegex(ValueError,"imbalance"):
            calculate(self.job)
        self.job["sample"]["atoms"]=[dict(el="O",x=0,y=0,z=0)]
        with self.assertRaisesRegex(ValueError,"coordinates"):
            calculate(self.job)

    @requires_node
    def test_study_roundtrip(self):
        Study=api("study_api")["Study"]
        study=Study("Photochemistry",self.temp.name,timeout=120)
        d=study.run(self.job)
        self.assertEqual(d["status"],"complete",d.get("error"))
        self.assertIn("yield.OH.193nm",d["metrics"])
        self.assertEqual(Study("Photochemistry",self.temp.name,timeout=120).run(self.job)["digest"],d["digest"])

    @requires_node
    def test_freeze(self):
        folder=Path(self.temp.name)/"record"
        with self.assertRaises(ValueError):
            freeze(self.job,folder,scope="prospective",margin=.2)
        self.job["model"].update(illustrative=False,source="Synthetic unit test")
        receipt=freeze(self.job,folder,scope="retrospective",margin=.2)
        records=json.loads((folder/"frozen.json").read_text())["predictions"]
        for row in records:
            row["measurement"]=row.pop("ideal")
        result=unblind(folder,records,expected_digest=receipt["digest"])
        self.assertEqual(result["scope"],"retrospective")
        records[0]["conditions"]["wavelengthNm"]=190
        with self.assertRaises(ValueError):
            unblind(folder,records,expected_digest=receipt["digest"])

    def test_engines(self):
        base=dict(kind="quantumObservation")
        model=dict(axes=[dict(min=-4,max=4,points=64,mass=1)],states=1,potential=[[0.]],
                   initial=dict(state=0,center=[0],sigma=[.4]),dt=.04,duration=2,stride=5,
                   products=[dict(axis=0,name="right",side="right",start=2.5,strength=1.)])
        r=calculate(dict(base,engine="wave",model=model,observe="X",productCounts=dict(right=2)))
        self.assertIsNone(r["converged"])
        self.assertEqual(r["productYield"]["unit"],"per prepared ensemble")
        self.assertAlmostEqual(r["productYield"]["value"],2*r["products"]["right"])
        model=dict(hamiltonian=[[0.,0.],[0.,0.]],initial=dict(state=1),dt=.1,duration=5,stride=4,
                   jumps=[dict(name="return",rate=.1,to=0,**{"from":1})])
        r=calculate(dict(base,engine="open",model=model,refineTime=True))
        self.assertTrue(r["converged"])
        self.assertAlmostEqual(r["populations"][1],math.exp(-.5))
        with self.assertRaisesRegex(ValueError,"local"):
            calculate(dict(base,engine="local-quantum",request={"mode":"submit"}))

if __name__=="__main__":
    unittest.main()
