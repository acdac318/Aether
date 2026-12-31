"""Real RHF magnetic response, including independent ordered-index contractions."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
os.environ["PYSCF_CONFIG_FILE"] = os.devnull

import numpy as np
from pyscf import gto, lib, scf
from pyscf.scf import cphf

lib.num_threads(1)
driver = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"prop_nmr_rhf.py"))
NMR = driver["NMR"]


def reference(nmr):
    """Build a small square CPHF system by applying full AO exchange to unit vectors."""
    mf = nmr._scf
    c = mf.mo_coeff
    n = c.shape[1]
    no = mf.mol.nelectron//2
    occ = c[:, :no]
    ei = mf.mo_energy[:no]
    gaps = mf.mo_energy[no:, None] - ei
    eri = mf.mol.intor("int2e", aosym="s1")
    s = c.T @ nmr.get_ovlp() @ occ
    h = c.T @ nmr.get_fock() @ occ - s*ei

    def action(x):
        d = c @ x @ occ.T
        k = np.einsum("ijkl,xjk->xil", eri, d-d.transpose(0, 2, 1))
        return -(c.T @ k @ occ)

    x = np.zeros_like(h)
    x[:, :no] = -.5*s[:, :no]
    rhs = -(h + action(x))[:, no:]
    vectors = np.zeros((gaps.size, n, no))
    vectors[:, no:] = np.eye(gaps.size).reshape(gaps.size, n-no, no)
    matrix = np.diag(gaps.ravel()) + action(vectors)[:, no:].reshape(gaps.size, -1).T
    x[:, no:] = np.linalg.solve(matrix, rhs.reshape(3, -1).T).T.reshape(rhs.shape)
    e1 = (h+action(x))[:, :no] + x[:, :no]*(ei[:, None]-ei)
    return x, e1


class MagneticResponse(unittest.TestCase):
    @staticmethod
    def molecule(atom, basis):
        mol = gto.M(atom=atom, basis=basis, verbose=0)
        mf = scf.RHF(mol)
        mf.chkfile = None
        mf.conv_tol = 1.e-11
        mf.kernel()
        assert mf.converged
        return mf

    def test_all_tensor_components(self):
        for atoms, basis in (("N 0 0 0; N 0 0 1.1", "6-31g"),
                             ("O 0 0 0; H .07 .752 .586; H .12 -.746 .581", "sto-3g")):
            with self.subTest(atoms=atoms):
                nmr = NMR(self.molecule(atoms, basis))
                x, e1 = reference(nmr)
                expected = nmr.shielding(mo1=x)
                with patch.object(cphf, "solve", side_effect=AssertionError("unexpected fallback")):
                    result = nmr.kernel()
                np.testing.assert_allclose(nmr.mo10, x, rtol=0, atol=1.e-11)
                np.testing.assert_allclose(nmr.mo_e10, e1, rtol=0, atol=1.e-11)
                np.testing.assert_allclose(result, expected, rtol=0, atol=1.e-8)

    def test_zero_drive(self):
        nmr = NMR(self.molecule("H 0 0 0; H 0 0 .74", "6-31g"))
        with patch("scipy.linalg.cho_factor", side_effect=AssertionError("zero drive")), \
                patch.object(cphf, "solve", side_effect=AssertionError("unexpected fallback")):
            x, e1 = nmr.solve_mo1()
        self.assertEqual(x.shape, (3, 4, 1))
        self.assertEqual(e1.shape, (3, 1, 1))
        np.testing.assert_array_equal(x, 0.)
        np.testing.assert_array_equal(e1, 0.)

    def test_ordinary_fallbacks(self):
        mf = self.molecule("F 0 0 0; H 0 0 .917", "6-31g")
        nmr = NMR(mf)
        vind = driver["gen_vind"](mf, mf.mo_coeff, mf.mo_occ)
        with patch.object(cphf, "solve", wraps=cphf.solve) as solve:
            target = nmr.solve_mo1(with_cphf=vind)
            self.assertEqual(solve.call_count, 1)
            with patch.object(mf, "max_memory", 0):
                small = nmr.solve_mo1()
            self.assertEqual(solve.call_count, 2)
            with patch.object(mf, "_eri", None):
                direct = nmr.solve_mo1()
            self.assertEqual(solve.call_count, 3)
            # A damaged solve must not survive the independent residual check.
            with patch("scipy.linalg.cho_solve", side_effect=lambda a, b: np.zeros_like(b)):
                rejected = nmr.solve_mo1()
            self.assertEqual(solve.call_count, 4)
        for result in (small, direct, rejected):
            for a, b in zip(result, target):
                np.testing.assert_allclose(a, b, rtol=0, atol=1.e-12)

    def test_excluded_environments(self):
        mf = self.molecule("H 0 0 0; H 0 0 .74", "sto-3g")
        for option in ("with_qmmm", "with_x2c", "with_solvent"):
            with patch.dict(vars(mf), {option: True}), self.assertRaises(NotImplementedError):
                NMR(mf).dia()


if __name__ == "__main__":
    unittest.main()
