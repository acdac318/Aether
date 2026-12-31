"""Same-operator reuse across displacements, including spin-dependent K."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import __version__, gto, lib, scf
from pyscf.grad import rhf

root = Path(__file__).resolve().parents[1]
jobs = runpy.run_path(str(root/"bridge/jobs.py"))


def molecule():
    return gto.M(atom="H .97 .16 .03;O 0 0 0;H -.19 .91 .04;F 2.74 .2 .11;H 2.97 .21 .96",
                 basis="sto-3g", verbose=0, max_memory=768)


class IntegralReuse(unittest.TestCase):
    def test_moving_first_middle_last_and_both_spins(self):
        center = molecule()
        state = {}
        rng = np.random.default_rng(391)
        with lib.with_omp_threads(1):
            for which in (0, 2, 4, 0):
                xyz = center.atom_coords()
                xyz[which, 2] += .001 if which else -.001
                mol = center.set_geom_(xyz, unit="Bohr", inplace=False)
                slices = mol.aoslice_by_atom()
                pivot = 1
                keep = np.r_[0:slices[pivot,2], slices[pivot,3]:mol.nao]
                for shape in [(mol.nao,)*2, (2,mol.nao,mol.nao)]:
                    dm = rng.normal(size=shape)
                    dm = dm + dm.swapaxes(-1,-2)
                    jk = jobs["_stencil_jk"](mol, dm, pivot, slices, (center, which, state))
                    for fast, full in zip(jk, rhf.get_jk(mol,dm)):
                        np.testing.assert_allclose(fast[...,keep,:],full[...,keep,:],atol=2e-11,rtol=0)
        self.assertEqual(state["gradientIntegrals"]["patchedBlocks"],24)
        self.assertGreater(state["gradientIntegrals"]["reusedElements"],0)

    def test_direct_fallback_for_wide_shells_and_memory(self):
        center = molecule()
        slices = center.aoslice_by_atom()
        for site, mb in [(1,768),(4,1)]:
            state = {}
            with patch.object(center,"max_memory",mb):
                self.assertIsNone(jobs["_stencil_jk"](center,None,1,slices,(center,site,state)))
            self.assertEqual(state,{})

    @unittest.skipUnless(__version__ == "2.15.1", "guarded HF gradient implementation")
    def test_forces_match_all_rows(self):
        center = molecule()
        state = {}
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_HF_GRADIENT="auto"):
            for site in (2, 4):
                xyz = center.atom_coords()
                xyz[site,0] += .001
                mol = center.set_geom_(xyz,unit="Bohr",inplace=False)
                mf = scf.RHF(mol)
                mf.chkfile = None
                mf.conv_tol = 1e-12
                mf.kernel()
                self.assertTrue(mf.converged)
                driver = mf.nuc_grad_method()
                forces = jobs["_checked_gradient"](driver,None,context=(center,site,state))
                np.testing.assert_allclose(forces,driver.kernel(),atol=2e-11,rtol=0)
                self.assertNotIn("get_jk",vars(driver))
        self.assertEqual(state["gradientIntegrals"]["patchedBlocks"],6)


if __name__ == "__main__":
    unittest.main()
