"""Free diatomic HF harmonic response and isotope re-projection."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, scf, lib
from pyscf.hessian import thermo

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"jobs.py"))


@unittest.skipUnless(__version__ == "2.15.1", "validated PySCF convention")
class PairHessian(unittest.TestCase):
    def test_full_response_and_uhf_exchange(self):
        for atoms,spin in [("H .3 .4 .8; F 0 0 0",0),("O 0 0 0; H .36 .48 .8",1),
                           ("N 0 0 0; N 0 0 1.1",0)]:
            with self.subTest(atom=atoms), lib.with_omp_threads(1):
                m = gto.M(atom=atoms,spin=spin,basis="6-31g",verbose=0)
                f = scf.UHF(m) if spin else scf.RHF(m)
                f.chkfile = None
                f.kernel()
                self.assertTrue(f.converged)
                h = f.Hessian()
                args = (h,f.mo_energy,f.mo_coeff,f.mo_occ)
                with patch.dict(os.environ,AETHER_PAIR_HESSIAN="on",AETHER_HESSIAN_SUM_RULE="on"):
                    block = jobs["_pair_partial_hessian"](*args)
                    self.assertIsNotNone(block)
                    np.testing.assert_allclose(block,h.partial_hess_elec(),atol=5.e-11,rtol=0)
                    actual = jobs["_vacuum_hessian"](h)
                    self.assertNotIn("partial_hess_elec",vars(h))
                    np.testing.assert_allclose(actual,f.Hessian().kernel(),atol=5.e-11,rtol=0)
                with patch.dict(os.environ,AETHER_PAIR_HESSIAN="off"):
                    self.assertIsNone(jobs["_pair_partial_hessian"](*args))
                with patch.object(h,"max_memory",.01):
                    self.assertIsNone(jobs["_pair_partial_hessian"](*args))

    def test_labelled_basis_and_hd_optfreq(self):
        r = dict(task="optfreq",charge=0,multiplicity=1,method="rhf",basis="6-31g",
                 cores=1,memoryMB=768,atoms=[dict(el="Li",x=0.,y=0.,z=0.),dict(el="H",x=0.,y=0.,z=1.73)],
                 pyscf=dict(convTol=1.e-11,optGradientTol=1.e-5,masses=[0,1.007825032],
                            massSets=[[0,2.014101778],[0,1.007825032]]))
        active=[]
        orig=jobs["_pair_partial_hessian"]
        def track(*args):
            value=orig(*args)
            active.append(value is not None)
            return value
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_PAIR_HESSIAN="on",
                                                AETHER_HESSIAN_SUM_RULE="on"):
            # patch the function's globals, not the copy returned by run_path
            with patch.dict(jobs["run"].__globals__,_pair_partial_hessian=track):
                a = jobs["run"](r,verbose=0)
            with patch.dict(os.environ,AETHER_HESSIAN_SUM_RULE="off",AETHER_MASS_QR="0"):
                b = jobs["run"](r,verbose=0)
        self.assertEqual(active,[True])
        for field in ("energy","atoms","trajectory","orbitals","maxGradientHaBohr"):
            self.assertEqual(a[field],b[field])
        self.assertLessEqual(a["maxGradientHaBohr"],1.e-5)
        self.assertLess(a["massSeries"]["variants"][0]["deltaZpeCm"],0)
        for x,y in zip(a["massSeries"]["variants"],b["massSeries"]["variants"]):
            np.testing.assert_allclose(x["frequencies"],y["frequencies"],atol=1.e-7,rtol=0)

    def test_mixed_masses_noninvariant_matrix(self):
        m=gto.M(atom="H 0 0 0; H .6 .4 .1",basis="sto-3g",verbose=0)
        keys=[(1.,2.),(2.,1.),(.5,350.)]
        h=np.random.default_rng(10).normal(size=(2,2,3,3))
        with patch.dict(os.environ,AETHER_MASS_QR="1"):
            for sign in (1,-1):
                v=jobs["_isotope_spectra"](m,sign*h,keys)
                for w in keys:
                    ref=thermo.harmonic_analysis(m,sign*h,mass=np.array(w),imaginary_freq=False)
                    np.testing.assert_allclose(v[w],ref["freq_wavenumber"],atol=1.e-8,rtol=0)
            self.assertFalse(jobs["_isotope_spectra"](m,h*1.e-12,keys))


if __name__=="__main__":
    unittest.main()
