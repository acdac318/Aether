"""Conventional MP2 response on the original CPHF and UCPHF equations."""
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import gto, lib, mp, scf
from pyscf.grad import mp2 as restricted, ump2 as unrestricted

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root / "bridge/jobs.py"))
Response = jobs["_mp2_response_type"]()
run = jobs["_run_gradient"]


class MP2Response(unittest.TestCase):
    def setUp(self):
        threads = lib.with_omp_threads(1)
        threads.__enter__()
        self.addCleanup(threads.__exit__, None, None, None)

    def post(self, spin=1, frozen=0):
        mol = gto.M(atom="O 0 0 0; H 0 0 .97" if spin else "H 0 0 0; F 0 0 .92",
                    spin=spin, basis="6-31g", verbose=0)
        mf = scf.UHF(mol) if spin else scf.RHF(mol)
        mf.chkfile = None
        mf.conv_tol = 1e-12
        mf.kernel()
        self.assertTrue(mf.converged)
        return mp.MP2(mf, frozen=frozen).run()

    def test_same_gradient_as_matrix_free_response_including_frozen(self):
        for spin, frozen in [(0, 0), (1, 0), (1, 1), (0, 1)]:
            with self.subTest(spin=spin, frozen=frozen):
                obj = self.post(spin, frozen)
                direct, iterative = Response(), Response()
                standard = restricted.cphf, unrestricted.ucphf
                a = run(obj.nuc_grad_method(), direct)
                if obj._scf._eri is not None:
                    self.assertEqual(direct.path, "ao-pair")
                    self.assertEqual(direct.products, 1)
                with patch.object(iterative, "_direct", return_value=None):
                    b = run(obj.nuc_grad_method(), iterative)
                self.assertEqual(standard, (restricted.cphf, unrestricted.ucphf))
                self.assertEqual(iterative.path, "gmres")
                self.assertLessEqual(direct.residual, 1e-11)
                self.assertLessEqual(iterative.residual, 1e-9)
                np.testing.assert_allclose(a, b, atol=1e-10, rtol=0)

    def test_incorrect_matrix_falls_back_on_true_residual(self):
        driver = self.post().nuc_grad_method()
        response = Response()
        with patch.object(response, "_direct", side_effect=lambda shape, gap, rhs: np.zeros_like(rhs)):
            value = run(driver, response)
        self.assertTrue(np.isfinite(value).all())
        self.assertEqual(response.path, "gmres")
        self.assertGreater(response.products, 1)
        self.assertLessEqual(response.residual, 1e-9)

    def test_frozen_partition_must_not_split_degenerate_orbitals(self):
        post = self.post(0, 1)
        post._scf.mo_energy[1] = post._scf.mo_energy[0]
        with self.assertRaisesRegex(ValueError, "degenerate orbitals"):
            jobs["_checked_gradient"](post.nuc_grad_method(), {})

    def test_invalid_gap_and_noncanonical_order(self):
        for energies, occ in [([1., 1.], [2., 0.]), ([1., 0.], [2., 0.]),
                              ([0., 1.], [0., 2.]), ([0., 1.], [1., 1.])]:
            with self.assertRaises(ValueError):
                Response().solve(lambda x: x, np.array(energies), np.array(occ), np.ones((1, 1)))

    def test_open_shell_job_and_independent_energy_differences(self):
        job = dict(method="mp2", multiplicity=2, charge=0, task="sp", memoryMB=512, cores=1,
                   basis="6-31g", pyscf=dict(analyticGradient=True, convTol=1e-12, frozen=1),
                   atoms=[dict(el="O", x=0, y=0, z=0), dict(el="H", x=0, y=0, z=.97)])
        result = jobs["run"](job, verbose=0)
        audit = result["execution"]["mp2Response"]
        self.assertEqual(audit["calls"], 1)
        self.assertLessEqual(audit["maxResidual"], 1e-9)
        self.assertEqual(result["electronicSettings"]["reference"], "UHF")
        mol = gto.M(atom="O 0 0 0; H 0 0 .97", spin=1, basis="6-31g", verbose=0)

        def energy(offset):
            xyz = mol.atom_coords()
            xyz[1, 2] += offset
            ref = scf.UHF(mol.set_geom_(xyz, unit="Bohr", inplace=False))
            ref.chkfile = None
            ref.conv_tol = 1e-13
            ref.conv_tol_grad = 1e-10
            ref.max_cycle = 130
            ref.kernel()
            self.assertTrue(ref.converged)
            post = mp.MP2(ref, frozen=1)
            post.kernel(with_t2=False)
            return post.e_tot

        coarse, fine = [(energy(h)-energy(-h))/(2*h) for h in (.004, .002)]
        self.assertLess(abs((4*fine-coarse)/3-result["gradientHaBohr"][1][2]), 1e-8)


if __name__ == "__main__":
    unittest.main()
