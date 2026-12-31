"""Small RHF/CAS surfaces must keep point-local integrals and signed roots."""
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch
import numpy as np
import pyscf
from pyscf import gto, lib, scf

root = Path(__file__).resolve().parents[1]
pes = runpy.run_path(str(root / "bridge/observation_pes.py"))
reference = pes["_CAS"]["surface_reference"]


@unittest.skipUnless(pyscf.__version__ == "2.15.1", "Optimized fixed-geometry PySCF path")
class SurfaceReference(unittest.TestCase):
    def test_fresh_seed_storage_and_cleanup(self):
        with lib.with_omp_threads(1):
            for bond in (.92, .98):
                mol = gto.M(atom=f"F 0 0 0; H 0 0 {bond}", basis="6-31g", verbose=0)
                mf = scf.RHF(mol)
                other = mol.set_geom_(np.array([[0.,0.,0.],[0.,0.,1.23]]), unit="Angstrom", inplace=False)
                seed, h, s = mf.get_init_guess(), mf.get_hcore(), mf.get_ovlp()
                with self.assertRaisesRegex(RuntimeError, "interrupted"):
                    with reference(mf) as dm:
                        np.testing.assert_array_equal(dm, seed)
                        for getter, ref in ((mf.get_hcore,h), (mf.get_ovlp,s)):
                            first = getter()
                            self.assertEqual(first.strides,ref.strides)
                            first.fill(0.)
                            np.testing.assert_array_equal(getter(mol),ref)
                            self.assertFalse(np.array_equal(getter(other),ref))
                        raise RuntimeError("interrupted")
                self.assertNotIn("get_ovlp",vars(mf))
                self.assertNotIn("get_hcore",vars(mf))

    def test_override_untouched(self):
        mf = scf.RHF(gto.M(atom="H 0 0 0; H 0 0 .71", basis="sto-3g", verbose=0))
        provider = lambda: np.eye(2)
        mf.get_hcore = provider
        with reference(mf) as dm:
            self.assertIsNone(dm)
            self.assertIs(mf.get_hcore,provider)
        self.assertIs(mf.get_hcore,provider)

    def test_one_core_build_per_geometry(self):
        r = dict(atoms=[dict(el="Li",x=0.,y=0.,z=0.),dict(el="H",x=0.,y=0.,z=1.6)],
                 axes=[dict(kind="distance",atoms=[1,2],values=[1.54,1.60,1.66])])
        original = gto.Mole.intor
        calls = []
        def observed(mol,name,*a,**kw):
            if name in ("int1e_kin","int1e_nuc"):
                calls.append(name)
            return original(mol,name,*a,**kw)
        with patch.object(gto.Mole,"intor",observed):
            result = pes["calculate"](r,reuse_basis=True)
        for key in ("int1e_kin","int1e_nuc"):
            self.assertEqual(calls.count(key),3)
        self.assertTrue(result["trackingReliable"])
        with patch.object(pyscf,"__version__","other"):
            self.assertEqual(result,pes["calculate"](r,reuse_basis=True))


if __name__ == "__main__":
    unittest.main()
