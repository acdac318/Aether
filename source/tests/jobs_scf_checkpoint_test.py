"""Verify that the internal job runner skips redundant PySCF iteration dumps."""
from contextlib import contextmanager, redirect_stdout
from io import StringIO
import os
from pathlib import Path
import runpy
import shutil
import tempfile
import unittest
from unittest.mock import patch

for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name]="1"
os.environ["PYSCF_CONFIG_FILE"]=os.devnull

import numpy as np
from pyscf.scf import hf

ROOT=Path(__file__).resolve().parents[1]
run=runpy.run_path(str(ROOT/"bridge/jobs.py"))["run"]
Asset=runpy.run_path(str(ROOT/"bridge/wave_asset.py"))["Asset"]
WATER=[dict(el=el,x=0.,y=y,z=z) for el,y,z in
       (("O",0.,0.),("H",.756,.586),("H",-.756,.586))]


def spec(method="rhf",task="sp",**options):
    return dict(method=method,task=task,atoms=WATER,basis="sto-3g",charge=0,multiplicity=1,
                cores=1,memoryMB=1024,pyscf=dict(convTol=1e-10,**options))


@contextmanager
def no_dumps():
    with patch.object(hf.chkfile,"save_mol",side_effect=AssertionError("automatic molecule dump")), \
            patch.object(hf.SCF,"dump_chk",side_effect=AssertionError("automatic SCF dump")):
        yield


def with_checkpoints(job):
    # Control arm. Re-enable PySCF dumps on entry to every real SCF,
    # including the preparatory calculation before a MOM state selection.
    original=hf.kernel
    with tempfile.TemporaryDirectory() as folder:
        def kernel(mf,*args,**kwargs):
            mf.chkfile=str(Path(folder)/"control.h5")
            return original(mf,*args,**kwargs)
        with patch.object(hf,"kernel",kernel):
            result=run(job,verbose=0)
        if not (Path(folder)/"control.h5").stat().st_size:
            raise RuntimeError("Checkpoint control produced no data")
    return result


class CheckpointTest(unittest.TestCase):
    def compare(self,job):
        baseline=with_checkpoints(job)
        with no_dumps():
            result=run(job,verbose=0)
        self.assertTrue(baseline["converged"] and result["converged"])
        for field in ("energy","scfEnergy","energies","charges","dipole","spinSquare"):
            np.testing.assert_allclose(result[field],baseline[field],rtol=0,atol=1e-11)
        self.assertEqual(result["execution"]["scfCalls"],baseline["execution"]["scfCalls"])
        self.assertEqual([x["occupation"] for x in result["orbitals"]],
                         [x["occupation"] for x in baseline["orbitals"]])
        return result

    def test_scf_and_optimize(self):
        self.compare(spec("pbe",grid=0))
        self.compare(spec("mp2"))
        result=self.compare(spec(task="opt",aetherSCF="auto"))
        self.assertTrue(result["optimizationConverged"])
        self.assertGreater(result["execution"]["scfCalls"],1)

    def test_correlated_post_scf(self):
        for method in ("ccsd","casci","casscf","nevpt2"):
            with self.subTest(method=method):
                self.compare(spec(method))

    def test_mom_reference_and_target(self):
        job=spec("uhf",swapAlpha=[1,2])
        job["atoms"]=[dict(el="H",x=0.,y=0.,z=z) for z in (0.,.74)]
        result=self.compare(job)
        self.assertEqual([x["occupation"] for x in result["orbitals"] if x["spin"]=="alpha"],[0,1])

    def test_explicit_wave_asset_round_trip(self):
        initial=Path.cwd()
        with tempfile.TemporaryDirectory() as folder,no_dumps():
            try:
                os.chdir(folder)
                config=dict(mode="all",key="47"*32)
                saved=Asset(dict(spec(),_assets=config))
                first=run(saved.spec,verbose=0,assets=saved)
                self.assertIn("density",saved.info["arrays"])
                self.assertIn("eri_s8",saved.info["arrays"])
                shutil.copyfile("wave.h5","previous.h5")
                resume=Asset(dict(spec(),_assets=dict(config,sha256=saved.info["sha256"])))
                log=StringIO()
                with redirect_stdout(log):
                    second=run(resume.spec,verbose=0,assets=resume)
                self.assertIn("AETHER_WAVE_REUSED density + eri_s8",log.getvalue())
                self.assertFalse(resume.pending)
                self.assertTrue(resume.info and second["converged"])
                self.assertAlmostEqual(first["energy"],second["energy"],places=10)
            finally:
                os.chdir(initial)


if __name__=="__main__":
    unittest.main()
