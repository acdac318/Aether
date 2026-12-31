"""Cross-check the IR response against independently displaced RHF dipoles."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"
os.environ["PYSCF_CONFIG_FILE"] = os.devnull

import numpy as np
from pyscf import gto, lib, scf

lib.num_threads(1)
jobs = runpy.run_path(str(Path(__file__).resolve().parents[1]/"bridge"/"jobs.py"))


def rhf(mol, guess=None):
    mf = scf.RHF(mol)
    mf.chkfile = None
    mf.conv_tol = 1.e-13
    mf.conv_tol_grad = 1.e-10
    mf.diis_space = 12
    mf.max_cycle = 120
    mf.conv_tol_cpscf = 1.e-12
    mf.kernel(dm0=guess)
    if not mf.converged:
        raise AssertionError("RHF did not converge for an IR test geometry")
    return mf


def dipole_difference(mf, step=.006):
    # A fixed origin in the laboratory frame is essential for charged systems.
    xyz = mf.mol.atom_coords()
    guess = mf.make_rdm1()
    jac = np.empty((xyz.size,3))
    for i in range(xyz.size):
        def sample(shift):
            moved = xyz.copy()
            moved.flat[i] += shift*step
            mol = mf.mol.set_geom_(moved,unit="Bohr",inplace=False)
            return rhf(mol,guess).dip_moment(unit="AU",verbose=0)
        jac[i] = (8*(sample(1)-sample(-1))-(sample(2)-sample(-2)))/(12*step)
    return jac


class DipoleHessian(unittest.TestCase):
    def compare(self, geometry, charge):
        mol = gto.M(atom=geometry, charge=charge, unit="Angstrom", basis="6-31g", verbose=0)
        mf = rhf(mol)
        reference = mf.Hessian().kernel()
        solver = mf.Hessian()
        original = solver.solve_mo1
        with patch.object(mf,"Hessian",return_value=solver), patch.dict(os.environ,AETHER_IR_RESPONSE="on"):
            hessian,jac = jobs["dipole_hessian"](mf)
        self.assertEqual(solver.solve_mo1,original)
        self.assertNotIn("solve_mo1",vars(solver))
        np.testing.assert_allclose(hessian,reference,atol=1.e-11,rtol=0)
        self.assertIsNotNone(jac)
        self.assertEqual(jac.shape,(3*mol.natm,3))
        # d(mu)/dR for a rigid translation equals the total molecular charge.
        total = jac.reshape(mol.natm,3,3).sum(axis=0)
        np.testing.assert_allclose(total,charge*np.eye(3),atol=1.e-9 if charge else 2.e-7,rtol=0)
        np.testing.assert_allclose(jac,dipole_difference(mf),atol=2.e-7,rtol=0)

    def test_strict_response_uses_all_centres(self):
        mol = gto.M(atom="O .431 -.21 .53; H 1.16 .208 .054; H .042 .512 1.002",
                    basis="6-31g",verbose=0)
        mf = rhf(mol)
        cls = type(mf.Hessian())
        original = cls.partial_hess_elec
        centres = []
        def observe(self, energy, coeff, occ, atmlst, *args, **kwargs):
            centres.append(list(atmlst))
            return original(self, energy, coeff, occ, atmlst, *args, **kwargs)
        with patch.object(cls, "partial_hess_elec", observe), patch.dict(
                os.environ, AETHER_IR_RESPONSE="on", AETHER_HESSIAN_SUM_RULE="on"):
            _, jac = jobs["dipole_hessian"](mf)
        self.assertEqual(centres, [list(range(mol.natm))])
        self.assertIsNotNone(jac)

    def test_off_axis_water(self):
        self.compare("O .431 -.21 .53; H 1.16 .208 .054; H .042 .512 1.002",0)

    def test_charged_helium_hydride(self):
        self.compare("He .34 -.82 .27; H .98 -.61 .69",1)

    def test_disabled_and_unrestricted_keep_ordinary_hessian(self):
        mol = gto.M(atom="H 0 0 0; H .29 .63 .24",basis="sto-3g",verbose=0)
        for mf,switch in ((rhf(mol),"off"),(scf.UHF(mol).run(),"on")):
            with self.subTest(reference=type(mf).__name__,switch=switch):
                solver = mf.Hessian()
                original = solver.solve_mo1
                reference = solver.kernel()
                with patch.object(mf,"Hessian",return_value=solver), patch.dict(os.environ,AETHER_IR_RESPONSE=switch):
                    hessian,jac = jobs["dipole_hessian"](mf)
                self.assertIsNone(jac)
                self.assertNotIn("solve_mo1",vars(solver))
                self.assertEqual(solver.solve_mo1,original)
                np.testing.assert_array_equal(hessian,reference)


if __name__ == "__main__":
    unittest.main()
