"""Optional PySCF features must not eagerly register unrelated backends."""
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import unittest
from unittest.mock import patch

from pyscf import __version__, gto, mp, scf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root / "bridge/jobs.py"))


class Defaults(unittest.TestCase):
    def setUp(self):
        self.mol = gto.M(atom="H 0 0 0; H 0 0 .74", basis="sto-3g", verbose=0)

    def test_never_overwrite_configured_corrections(self):
        obj = scf.RHF(self.mol)
        obj.gcp = "keep"
        marker = obj.with_x2c = object()
        jobs["_declare_scf_defaults"](obj, True)
        self.assertEqual(obj.gcp, "keep")
        self.assertIs(obj.with_x2c, marker)

    @unittest.skipUnless(__version__ == "2.15.1", "specific missing-option behavior")
    def test_fresh_reference_only_and_class_keys_unchanged(self):
        obj = scf.UHF(self.mol)
        previous = type(obj)._keys.copy()
        jobs["_declare_scf_defaults"](obj, True)
        self.assertIsNone(obj.gcp)
        self.assertIsNone(obj.with_x2c)
        self.assertEqual(type(obj)._keys, previous)
        self.assertFalse(obj.do_gcp())
        self.assertTrue({"gcp","with_x2c"} <= obj._keys)
        self.assertNotIn("gcp", vars(scf.UHF(self.mol)))

    def test_factory_preserved_for_wrappers(self):
        mf = scf.RHF(self.mol).density_fit()
        with patch.object(mp, "MP2", return_value="factory") as hook:
            self.assertEqual(jobs["_conventional_mp2"](mf, 0), "factory")
            hook.assert_called_once_with(mf, frozen=0)

    def test_conventional_solver_class(self):
        for ref in (scf.RHF(self.mol), scf.UHF(self.mol)):
            post = jobs["_conventional_mp2"](ref, 0)
            self.assertIs(type(post), type(mp.MP2(ref, frozen=0)))
            self.assertIs(post._scf, ref)

    @unittest.skipUnless(__version__ == "2.15.1", "registry behavior of this PySCF version")
    def test_real_worker_does_not_import_all(self):
        env = dict(os.environ, PYSCF_CONFIG_FILE=os.devnull, OPENBLAS_NUM_THREADS="1",
                   OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1")
        job = dict(method="rhf", basis="sto-3g", cores=1, memoryMB=512, charge=0, multiplicity=1,
                   task="sp", atoms=[dict(el="H", x=0., y=0., z=z) for z in (0.,.74)])
        code = ('import runpy,sys; runpy.run_path(sys.argv[1],run_name="__main__"); '
                'print("REGISTRY", "pyscf.__all__" in sys.modules)')
        proc = subprocess.run([sys.executable,"-I","-B","-X","utf8","-c",code,str(root/"bridge/jobs.py")],
                              env=env, input=json.dumps(job), text=True, capture_output=True,
                              encoding="utf-8", timeout=90)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertNotIn("does not have attributes", proc.stderr)
        self.assertIn("REGISTRY False", proc.stdout)
        out = next(json.loads(x.split(" ",1)[1]) for x in proc.stdout.splitlines() if x.startswith("AETHER_RESULT "))
        self.assertTrue(out["converged"])
        self.assertAlmostEqual(out["energy"], -1.116759307396, places=9)


if __name__ == "__main__":
    unittest.main()
