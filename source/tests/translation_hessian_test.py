"""Regression of RHF sum rules at fixed AO coefficients before CPHF."""
from pathlib import Path
from contextlib import ExitStack
import os
import runpy
import unittest
from unittest.mock import patch
import numpy as np
from pyscf import gto, scf, dft, lib
from pyscf.hessian.rhf import Hessian

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"jobs.py"))


class TranslationHessian(unittest.TestCase):
    def setUp(self):
        stack=ExitStack()
        self.addCleanup(stack.close)
        stack.enter_context(patch.dict(os.environ,AETHER_HESSIAN_SUM_RULE="on"))
        stack.enter_context(lib.with_omp_threads(1))

    def test_omits_only_fixed_orbital_block(self):
        mol = gto.M(atom="H .7 .3 .3; O .1 -.1 -.3; H -.6 .45 .2", basis="sto-3g",verbose=0)
        f = scf.RHF(mol).run(conv_tol=1.e-12)
        with patch.dict(os.environ,AETHER_HESSIAN_SUM_RULE="off"):
            full,ref = jobs["dipole_hessian"](f)
        orig, first = Hessian.partial_hess_elec, Hessian.make_h1
        seen = []
        def partial(self,*a,**kw):
            seen.append(list(a[3]))
            return orig(self,*a,**kw)
        def response(self,*a,**kw):
            seen.append(list(a[3]))
            return first(self,*a,**kw)
        with patch.object(Hessian,"partial_hess_elec",partial),patch.object(Hessian,"make_h1",response):
            actual,jac = jobs["dipole_hessian"](f)
        self.assertEqual(seen,[[0,2],[0,1,2]])
        np.testing.assert_allclose(actual,full,rtol=0,atol=1.e-11)
        self.assertIsNotNone(jac)
        np.testing.assert_array_equal(jac,ref)

    def test_plain_frequencies(self):
        mol = gto.M(atom="Li 0 0 0; H 0 0 1.6",basis="6-31g",verbose=0)
        f = scf.RHF(mol).run(conv_tol=1.e-12)
        options = dict(numericalHessian=False,ri=False,masses=[7.016,2.014])
        with patch.dict(os.environ,AETHER_HESSIAN_SUM_RULE="off"):
            full = jobs["vibration"](f,options,None)
        reduced = jobs["vibration"](f,options,None)
        np.testing.assert_allclose(full["frequencies"],reduced["frequencies"],rtol=0,atol=1.e-7)

    def test_symmetry_protects_degenerate_subspaces(self):
        for atom in ("O 0 0 -1.1; C 0 0 0; O 0 0 1.1",
                     "N 0 0 .1; H 1 0 -.3; H -.5 .8660254 -.3; H -.5 -.8660254 -.3"):
            mol = gto.M(atom=atom,basis="sto-3g",verbose=0)
            f = scf.RHF(mol).run()
            h = f.Hessian()
            def unchanged():
                self.assertNotIn("partial_hess_elec",vars(h))
                return 1
            with patch.object(h,"kernel",unchanged):
                self.assertEqual(jobs["_vacuum_hessian"](h),1)

    def test_unsupported_and_exceptions(self):
        mol = gto.M(atom="H 0 0 0; H 0 0 .75",basis="sto-3g",verbose=0)
        for f in (scf.RHF(mol),scf.UHF(mol),dft.RKS(mol)):
            f.converged = True
            f.mo_coeff = np.eye(2)
            f.mo_occ = np.array([2.,0.])
            if type(f) is scf.hf.RHF:
                f.get_hcore = lambda *args: None  # e.g. lab-fixed electric field
            h = f.Hessian()
            def unchanged():
                self.assertNotIn("partial_hess_elec",vars(h))
                return 1
            with patch.object(h,"kernel",unchanged):
                self.assertEqual(jobs["_vacuum_hessian"](h),1)
        f = scf.RHF(mol).run()
        h = f.Hessian()
        def fail():
            self.assertIn("partial_hess_elec",vars(h))
            raise RuntimeError("abort")
        with patch.object(h,"kernel",fail), self.assertRaisesRegex(RuntimeError,"abort"):
            jobs["_vacuum_hessian"](h)
        self.assertNotIn("partial_hess_elec",vars(h))


if __name__=="__main__":
    unittest.main()
