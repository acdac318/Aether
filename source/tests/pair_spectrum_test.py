"""Analytic HF optimization with an isotope series and constrained SCF reuse."""
import os
from pathlib import Path
import runpy
import sys
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, lib, scf
from pyscf.hessian.thermo import harmonic_analysis

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge/jobs.py"))


def job(element="N",spin=2,**kw):
    return dict(method="uhf" if spin else "rhf",task="optfreq",basis="6-31g",charge=0,
                multiplicity=spin+1,cores=1,memoryMB=768,
                atoms=[dict(el=element,x=0.,y=0.,z=0.),dict(el="H",x=0.,y=0.,z=1.16)],
                pyscf=dict(convTol=1.e-11,optGradientTol=1.e-5,masses=[0.,1.007825032],
                           massSets=[[0.,2.014101778]],**kw))


@unittest.skipUnless(sys.platform=="win32" and __version__=="2.15.1","Windows PySCF driver")
class Spectrum(unittest.TestCase):
    def test_open_shell_endpoint(self):
        for element,spin in (("N",2),("O",1)):
            with self.subTest(element=element), lib.with_omp_threads(1), patch.dict(
                    os.environ,AETHER_OPT_METRIC="auto",AETHER_UHF_OPT="auto",
                    AETHER_PAIR_SPECTRUM="on"):
                q=job(element,spin)
                r=jobs["run"](q,verbose=0)
                a=r["execution"]
                self.assertEqual(a["optimization"]["coordinates"],"inverse-distance")
                self.assertGreater(a["pairSpectrum"]["predictions"],0)
                self.assertEqual(a["optimization"]["evaluations"],
                                 len(r["trajectory"])+a["optimization"]["rejected"])
                self.assertEqual(r["trajectory"][-1]["atoms"],r["atoms"])
                self.assertEqual(r["trajectory"][-1]["energy"],r["energy"])
                mol=gto.M(atom=[(x["el"],[x[k] for k in "xyz"]) for x in r["atoms"]],
                          basis=q["basis"],spin=spin,verbose=0)
                f=scf.UHF(mol)
                f.chkfile=None
                f.conv_tol=1.e-13
                f.conv_tol_grad=1.e-9
                f.kernel()
                self.assertTrue(f.converged)
                self.assertLess(abs(f.e_tot-r["energy"]),1.e-10)
                self.assertLess(abs(f.spin_square()[0]-r["spinSquare"]),1.e-6)
                self.assertLess(abs(f.nuc_grad_method().kernel()).max(),1.e-7)
                h=f.Hessian().kernel()
                for row in [r,*r["massSeries"]["variants"]]:
                    expected=harmonic_analysis(mol,h,mass=np.array(row["masses"]),imaginary_freq=False)
                    np.testing.assert_allclose(row["frequencies"],expected["freq_wavenumber"],rtol=0,atol=3.e-5)

    def test_respect_explicit_choices(self):
        with lib.with_omp_threads(1):
            for q in (job(guess="minao"),job(numericalHessian=True),job(maxCycle=39)):
                self.assertNotIn("pairSpectrum",jobs["run"](q,verbose=0)["execution"])
            with patch.dict(os.environ,AETHER_PAIR_SPECTRUM="off"):
                self.assertNotIn("pairSpectrum",jobs["run"](job(),verbose=0)["execution"])
