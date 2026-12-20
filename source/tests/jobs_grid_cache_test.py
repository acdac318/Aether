"""Compare the default CPU KS stages to plain PySCF with the same XC."""
import os
from pathlib import Path
import runpy
import unittest

for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name]="1"
os.environ["PYSCF_CONFIG_FILE"]=os.devnull

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
run=runpy.run_path(str(ROOT/"bridge/jobs.py"))["run"]
spec=runpy.run_path(str(ROOT/"tools/jobs_scf_io_bench.py"))["spec"]


class JobsGridCacheTest(unittest.TestCase):
    def compare(self,job):
        # A custom LibXC expression bypasses the optimization by design.
        control=dict(job,method="custom-xc",pyscf=dict(job["pyscf"],functional=job["method"].upper()))
        expected=run(control,verbose=0)
        actual=run(job,verbose=0)
        self.assertTrue(expected["converged"] and actual["converged"])
        self.assertEqual(expected["electronicSettings"],actual["electronicSettings"])
        before=expected["execution"]["stages"]
        after=actual["execution"]["stages"]
        self.assertNotIn("reusedGridPasses",before[0])
        self.assertEqual([(r["name"],r["cycles"]) for r in before],
                         [(r["name"],r["cycles"]) for r in after])
        self.assertGreater(after[0]["reusedGridPasses"],0)
        self.assertGreater(after[0]["cachedAOBytes"],0)
        self.assertLessEqual(after[0]["cachedAOBytes"],job["memoryMB"]*.16e6)
        self.assertEqual([(o.get("spin"),o["occupation"]) for o in expected["orbitals"]],
                         [(o.get("spin"),o["occupation"]) for o in actual["orbitals"]])
        for field in ("energy","energies","scfEnergy","charges","dipole","spinSquare",
                      "spinPopulations","gradientHaBohr"):
            if field in expected:
                np.testing.assert_allclose(actual[field],expected[field],rtol=0.,atol=1.e-9)

    def test_rks_gradient(self):
        self.compare(spec("pbe0","3-21g",[("O",0.,0.),("H",.756,.586),("H",-.756,.586)],
                          grid=0,analyticGradient=True))

    def test_uks_with_density_fitting(self):
        self.compare(spec("pbe0","3-21g",[("O",0.,0.),("O",0.,1.21)],spin=2,ri=True,grid=0))

    def test_meta_gga(self):
        self.compare(spec("tpss","3-21g",[("N",0.,0.),("N",0.,1.30)],grid=0))


if __name__=="__main__":
    unittest.main()
