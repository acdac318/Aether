"""Synthetic cases only. Test the public workflow without private experimental records."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bridge"))
import observation_validation as api


class ObservationValidation(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)/"locked"
        self.meta = dict(id="one", observable="branching", unit="1",
                         conditions={"wavelength_nm": 300, "phase":"gas"})
        self.plan = dict(scope="prospective", alpha=.05, uncertaintyModel="independent-normal",
                         cases=[dict(self.meta, kind="binary", margin=.1, role="validation")])
        self.predictions = [dict(self.meta, hardware={"value":.55,"se":.02},
                                 ideal={"value":.50,"se":0})]
        self.data = [dict(self.meta, measurement={"value":.52,"se":.02})]

    def run_case(self):
        digest = api.freeze(self.plan,self.predictions,self.folder)["digest"]
        return api.unblind(self.folder,self.data,expected_digest=digest)

    def test_split_sources_and_multiplicity(self):
        report = self.run_case()
        self.assertEqual(report["familySize"],3)
        hw, ideal, pair = report["rows"]
        self.assertAlmostEqual(hw["tvd"], .03)
        self.assertAlmostEqual(ideal["difference"], -.02)
        self.assertAlmostEqual(pair["tvd"], .05)
        self.assertAlmostEqual(hw["tost"]["alpha"],.05/3)
        self.assertAlmostEqual(hw["tost"]["standardError"],.02*2**.5)
        self.assertEqual(hw["tost"]["status"],"equivalent")
        self.assertFalse(report["experimentReplacementApproved"])
        self.assertFalse(report["independentBlindingVerified"])

    def test_multiplicity_changes_decision(self):
        self.predictions[0]["hardware"]={"value":.56,"se":.03}
        result=self.run_case()["rows"][0]["tost"]
        self.assertLess(result["pUpper"], .05)
        self.assertGreater(result["adjustedP"], .05)
        self.assertEqual(result["status"],"equivalence-not-demonstrated")

    def test_sensitivity_width_is_not_standard_error(self):
        self.data[0]["measurement"]={"value":.51,"halfwidth":.04}
        self.predictions[0]["hardware"]={"value":.55,"halfwidth":.03}
        row=self.run_case()["rows"][0]
        self.assertTrue(row["pointInside"])
        self.assertFalse(row["sensitivityInside"])
        self.assertEqual(row["tost"]["status"],"insufficient-uncertainty-information")

    def test_distribution(self):
        self.plan["cases"][0].update(kind="distribution",bins=["x","y","z"])
        self.predictions=[dict(self.meta, bins=["x","y","z"],ideal={"value":[.2,.3,.5]})]
        self.data=[dict(self.meta,bins=["x","y","z"],measurement={"value":[.1,.2,.7]})]
        row=self.run_case()["rows"][0]
        self.assertAlmostEqual(row["tvd"],.2)
        self.assertAlmostEqual(row["mae"],.4/3)
        self.assertAlmostEqual(row["rmse"],(.06/3)**.5)
        self.assertEqual(row["tost"]["status"],"distribution-descriptive-only")

    def test_digest_before_reference_and_no_overwrite(self):
        digest=api.freeze(self.plan,self.predictions,self.folder)["digest"]
        with self.assertRaises(FileExistsError):
            api.freeze(self.plan,self.predictions,self.folder)
        with (self.folder/"frozen.json").open("ab") as file:
            file.write(b" ")
        with self.assertRaisesRegex(ValueError,"changed"):
            api.unblind(self.folder,self.folder/"no-reference",expected_digest=digest)

    def test_calibration(self):
        self.plan["cases"][0]["role"]="calibration"
        report=self.run_case()
        self.assertEqual(report["familySize"],0)
        self.assertEqual(report["rows"][0]["tost"]["status"],"calibration")

    def test_leakage_and_coverage(self):
        case=self.plan["cases"][0]
        self.plan["cases"].append(dict(case,id="two",role="calibration"))
        with self.assertRaisesRegex(ValueError,"calibration"):
            api.freeze(self.plan,self.predictions,self.folder)
        self.plan["cases"].pop()
        with self.assertRaises(ValueError):
            api.freeze(self.plan,self.data,self.folder)
        digest=api.freeze(self.plan,self.predictions,self.folder)["digest"]
        for edit in (dict(id="other"),dict(unit="%"),dict(observable="other"),
                     dict(conditions={"wavelength_nm":302}),dict(measurement={"value":1.1})):
            with self.assertRaises(ValueError):
                api.unblind(self.folder,[dict(self.data[0],**edit)],expected_digest=digest)
        with self.assertRaises(ValueError):
            api.unblind(self.folder,self.data*2,expected_digest=digest)

    def test_invalid_predictions(self):
        for invalid in [True, float("inf"), -.1, 2, "3"]:
            rows=copy.deepcopy(self.predictions)
            rows[0]["ideal"]["value"]=invalid
            with self.assertRaises(ValueError):
                api.freeze(self.plan,rows,self.folder)

    def test_cli_and_mirror(self):
        source=ROOT/"bridge/observation_validation.py"
        mirror=ROOT/"python/src/aether_research"/source.name
        if mirror.is_file():
            self.assertEqual(source.read_bytes(),mirror.read_bytes())
        else:
            config=(ROOT.parent/"pyproject.toml").read_text(encoding="utf-8")
            self.assertIn('aether_research = "source/bridge"',config)
            self.assertTrue(source.is_file())
        cmd=[sys.executable,"-IB",str(ROOT/"tools/observation_replay.py")]
        def file(name, data):
            path=self.folder.parent/name
            path.write_text(json.dumps(data))
            return str(path)
        receipt=json.loads(subprocess.check_output([*cmd,"freeze","--plan",file("plan",self.plan),
                      "--predictions",file("predictions",self.predictions),"--out",str(self.folder)]))
        target=self.folder.parent/"report"
        subprocess.check_output([*cmd,"unblind","--frozen",str(self.folder),"--digest",receipt["digest"],
                                "--measurements",file("measurements",self.data),"--out",str(target)])
        self.assertEqual(json.loads(target.read_bytes())["familySize"],3)


if __name__=="__main__":
    unittest.main()
