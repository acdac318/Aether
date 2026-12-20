"""One-thread local checks for the predictive closed-shell SCF scan."""
import copy
import json
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key] = "1"
os.environ["PYSCF_CONFIG_FILE"] = os.devnull
import numpy as np
from pyscf import lib
lib.num_threads(1)

ROOT = Path(__file__).resolve().parents[1]
api = runpy.run_path(str(ROOT/"bridge/predictive_scf.py"))
Molecule = runpy.run_path(str(ROOT/"bridge/electronic.py"))["Molecule"]
job = json.loads((ROOT/"examples/predictive-scf.json").read_text())
job["molecule"]["basis"] = "sto-3g"
job["scan"]["offsetsAngstrom"] = [0,.01,.02,.03,.35]
job["method"] = "RHF"


class TestScan(unittest.TestCase):
    def test_pure_projector(self):
        for mode in ("ridge","tanh","kriging"):
            hist = api["History"](mode)
            for i in range(3):
                hist.learn(np.array([[.01*i,0,0]]), np.array([[np.cos(i*.02)],[np.sin(i*.02)]]), .2)
            s = np.array([[1.1,.3],[.3,.95]])
            _, inv = api["overlap_maps"](s)
            d, source = hist.guess(np.array([[.03,0,0]]),inv)
            self.assertEqual(source,mode)
            self.assertAlmostEqual(np.trace(d @ s),2)
            np.testing.assert_allclose(d @ s @ d,2*d,atol=1e-10)
            hist.learn(np.zeros((1,3)),np.eye(2),0.001)
            self.assertFalse(hist.entries)

    def test_causal_audit_and_reset(self):
        for mode in ("ridge","tanh","kriging"):
            result = api["calculate"](job | {"mode":mode})
            self.assertEqual(result["status"],"verified")
            runs = [r["runs"][mode] for r in result["rows"]]
            self.assertEqual([x["seed"] for x in runs],["fresh","previous","previous",mode,"reset-distance"])
            self.assertTrue(all(abs(x["deltaHa"]) <= 1e-8 for x in runs))
            self.assertNotEqual(runs[0]["energyHa"],runs[-1]["energyHa"])
            self.assertTrue(all(x["minOccupiedCosine"] > .999999 for x in runs))

    def test_one_integral_tensor_per_frame(self):
        counts=[]
        cls=api['gto'].Mole
        original=cls.intor
        def count(mol,name,*args,**kwargs):
            if name=='int2e':
                counts.append(mol.atom_coords().copy())
            return original(mol,name,*args,**kwargs)
        with patch.object(cls,'intor',count):
            result=api['calculate'](job)
        self.assertEqual(len(counts),len(result['rows']))
        self.assertEqual(result['status'],'verified')
        self.assertFalse(np.array_equal(counts[0],counts[-1]))

    def test_kriging_unseen_direction(self):
        history = api["History"]("kriging")
        for i in range(4):
            history.learn(np.array([[.01*i,0,0]]), np.eye(2)[:,:1], .1)
        dm, seed = history.guess(np.array([[.03,.05,0]]),np.eye(2))
        self.assertEqual(seed, "previous")
        np.testing.assert_array_equal(dm, np.diag([2.,0.]))

    def test_public_api(self):
        mol = Molecule(**job["molecule"])
        frame = np.array([a[1] for a in mol.xyz])
        r = mol.predictive_scan([frame],method="PBE",grid=0)
        self.assertEqual(r["status"],"converged")
        self.assertEqual(set(r["rows"][0]["runs"]),{"ridge"})
        self.assertGreater(r['rows'][0]['runs']['ridge']['reusedGridPasses'],0)
        ref,_,_=api['solve'](mol.build(1),frame,api['History']('fresh'),'PBE',0)
        self.assertAlmostEqual(r['rows'][0]['runs']['ridge']['energyHa'],ref['energyHa'],places=9)
        with self.assertRaises(ValueError):
            mol.predictive_scan([frame],method="UHF")
        with self.assertRaises(ValueError):
            mol.predictive_scan([np.zeros_like(frame)])

    def test_seed_retry(self):
        mol = Molecule(**job["molecule"])
        frame = np.array([a[1] for a in mol.xyz])
        history = api["History"]("ridge")
        api["solve"](mol.build(1),frame,history,"RHF",1)
        rhf = api["scf"].hf.RHF
        kernel = rhf.kernel
        calls = []
        def fail_first(self, dm0=None):
            calls.append(dm0 is None)
            if dm0 is not None:
                raise np.linalg.LinAlgError("test")
            return kernel(self,dm0=None)
        with patch.object(rhf,"kernel",fail_first):
            row,_,_ = api["solve"](mol.build(1),frame,history,"RHF",1)
        self.assertEqual(calls,[False,True])
        self.assertTrue(row["seed"].endswith("retry-fresh"))

    def test_invalid_inputs(self):
        for change in ({"mode":"network"}, {"frames":[]},{"grid":False},{"audit":"true"},
                       {"scan":{"atom":0,"axis":"z","offsetsAngstrom":[.5]}}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                api["calculate"](copy.deepcopy(job)|change)

    def test_mpi_audit_digest(self):
        digest = runpy.run_path(str(ROOT/"tools/predictive_mpi.py"))["fingerprint"]
        class Serial:
            rank = 0
            size = 1
            def allgather(self,value):
                return [value]
        rows = api["calculate"](job,comm=Serial())["rows"]
        value = digest(rows)
        rows[1]["runs"]["ridge"]["seconds"] += .25
        self.assertEqual(value,digest(rows))
        rows[1]["runs"]["ridge"]["projectorSHA256"] = "changed"
        self.assertNotEqual(value,digest(rows))
        with self.assertRaises(ValueError):
            api["calculate"](job|{"audit":False},comm=Serial())


if __name__ == "__main__":
    unittest.main()
