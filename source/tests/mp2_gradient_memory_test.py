"""MP2 scratch storage, private response and rotation checks."""
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import gto, lib, mp, scf
from pyscf.grad import mp2 as mp2_grad

BRIDGE = Path(__file__).resolve().parents[1] / "bridge"
run_gradient = runpy.run_path(str(BRIDGE / "jobs.py"))["_run_gradient"]
api = runpy.run_path(str(BRIDGE / "mp2_derivatives.py"))


class MP2GradientMemory(unittest.TestCase):
    def setUp(self):
        threads = lib.with_omp_threads(1)
        threads.__enter__()
        self.addCleanup(threads.__exit__, None, None, None)

    def driver(self, spin):
        atoms = "O 0 0 0; H .757 0 .587"
        if not spin:
            atoms += "; H -.757 0 .587"
        mol = gto.M(atom=atoms, spin=spin, basis="sto-3g", verbose=0)
        ref = scf.UHF(mol) if spin else scf.RHF(mol)
        ref.chkfile = None
        ref.conv_tol = 1e-12
        ref.kernel()
        self.assertTrue(ref.converged)
        return mp.MP2(ref).run().nuc_grad_method()

    def test_restricted_and_unrestricted_disk_equivalence(self):
        original = lib.H5TmpFile.__init__
        files = []

        def count(obj, *args, **kw):
            files.append(1)
            return original(obj, *args, **kw)

        for spin in (0, 1):
            driver = self.driver(spin)
            ref = driver.kernel()
            with self.subTest(spin=spin), patch.object(lib.H5TmpFile, "__init__", count):
                files.clear()
                np.testing.assert_array_equal(run_gradient(driver), ref)
                if pyscf.__version__ == "2.15.1":
                    self.assertEqual(files, [])
                self.assertNotIn("grad_elec", vars(driver))
                driver.base.max_memory = 0
                # The library can also change integral blocking at zero
                # budget. Compare against its identical-budget reference.
                low_memory_ref = driver.kernel()
                files.clear()
                np.testing.assert_array_equal(run_gradient(driver), low_memory_ref)
                if pyscf.__version__ == "2.15.1":
                    self.assertTrue(files)
                self.assertNotIn("grad_elec", vars(driver))

    def test_private_binding_and_failure_cleanup(self):
        driver = self.driver(0)
        standard = mp2_grad.cphf
        method = driver.grad_elec

        def stop(*args, **kwargs):
            self.assertIs(mp2_grad.cphf, standard)
            raise RuntimeError("interrupted response")

        response = api["_Response"]()
        response.solve = stop
        with self.assertRaisesRegex(RuntimeError, "interrupted response"):
            run_gradient(driver, response)
        self.assertEqual(driver.grad_elec, method)
        self.assertIs(mp2_grad.cphf, standard)
        self.assertTrue(np.isfinite(run_gradient(driver, api["_Response"]())).all())

    def test_final_matvec_must_be_the_returned_vector(self):
        # Simulate a solver mutating the product buffer or returning a
        # different solution. Only an exact argument match permits reuse.
        for same in (True, False):
            calls = []

            def gmres(matrix, rhs, **kw):
                v = np.array([1.0]) if same else np.array([2.0])
                matrix.matvec(v)[:] = 0
                v[:] = 1.0
                return v, 0

            def fvind(x):
                calls.append(1)
                return 2*x

            response = api["_Response"]()
            with patch.dict(response.solve.__globals__, gmres=gmres):
                response.solve(fvind, np.array([0., 1.]), np.array([2., 0.]), np.array([[-3.]]))
            self.assertEqual(response.residual, 0.)
            self.assertEqual(len(calls), 1 if same else 2)

    def test_refine_only_new_displacements(self):
        spec = dict(kind="mp2Derivatives", stepBohr=.1,
                    molecule=dict(atoms=[dict(el="H", x=0, y=0, z=z) for z in (0, .74)]),
                    coordinates=[dict(atom=1, axis="z")])
        calc = api["calculate"]
        with self.assertRaises(ValueError):
            calc(dict(spec, maxRefinements=True))
        refined = calc(dict(spec, maxRefinements=1))
        checks = refined["work"]["stepChecks"]
        self.assertEqual(len(checks), 2)
        self.assertFalse(checks[0]["passed"])
        self.assertEqual(refined["work"]["gradientEvaluations"], 7)
        independent = calc(dict(spec, stepBohr=.05))
        self.assertEqual(refined["hessianHaBohr2"], independent["hessianHaBohr2"])
        self.assertEqual(refined["convergence"], independent["convergence"])

    def test_transverse_hessian_by_rotation(self):
        output = api["calculate"](dict(
            kind="mp2Derivatives",
            molecule=dict(atoms=[dict(el="H", x=0, y=0, z=z) for z in (0, .74)]),
            coordinates=[dict(atom=i, axis="x") for i in (0, 1)]))
        self.assertTrue(output["converged"])
        hxx = output["gradientHaBohr"][1][2] * lib.param.BOHR / .74
        np.testing.assert_allclose(output["hessianHaBohr2"],
                                   [[hxx, -hxx], [-hxx, hxx]], atol=1e-8, rtol=0)


if __name__ == "__main__":
    unittest.main()
