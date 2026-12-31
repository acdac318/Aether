"""Worker controls. Run in a fresh interpreter with the private PySCF runtime."""
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import gto, scf, lib

folder = Path(__file__).resolve().parent
sys.path.insert(0, str(folder/"joined" if (folder/"joined/relax.py").exists() else folder.parent/"bridge"))
import relax


@patch.dict(os.environ, AETHER_HF_TEMPLATE="auto", AETHER_HF_GRADIENT="auto",
            AETHER_HF_STARTUP="auto")
class Preparation(unittest.TestCase):
    def test_version_fallback(self):
        with lib.with_omp_threads(1):
            m = gto.M(atom="O 0 0 0; H .05 .97 .02; H .91 -.28 .15",
                      basis="6-31g", verbose=0)
            mf = scf.RHF(m)
            mf.chkfile = None
            mf.kernel()
            self.assertTrue(mf.converged)
            full = mf.nuc_grad_method().kernel()
            full[0] = 0.
            with patch.object(pyscf, "__version__", "untested"):
                self.assertIsNone(relax._hf_gradient(mf, [0], {}))
                active = relax._active_gradient(mf.nuc_grad_method(), [0], {})
                self.assertIsNotNone(active)
                np.testing.assert_allclose(active, full, atol=1e-11, rtol=0.)
                cache = {"key": "stale"}
                p = dict(method="HF", basis="6-31g", atoms=[["O"], ["H"], ["H"]])
                mol = relax._prepared_molecule(p, None, lambda _: m, cache)
                self.assertIs(mol, m)
                self.assertFalse(cache)

    @unittest.skipUnless(pyscf.__version__ == "2.15.1", "private PySCF derivative ABI")
    def test_direct(self):
        cases = (
            ("N 0 0 0; N .06 .04 1.15", 0, 0, "6-31g", []),
            ("H 0 .91 .06; N 0 0 0; H .95 -.25 .1", 1, 0, "6-31g", []),
            ("O 0 0 0; O .1 .04 1.33; H .8 .21 1.74", 1, 0, "6-31g", [0]),
            ("F -1.15 0 0; H .08 .04 .1; F 1.31 0 0", 0, -1, "6-31g", [0,2]),
            ("O 0 0 0; H .05 .97 .02; H .91 -.28 .15", 0, 0, "cc-pVDZ", [0]),
            ("C 0 0 0; O .1 1.25 0; H .97 -.55 .1; H -.95 -.56 .02", 0, 0, "sto-3g", []),
        )
        with lib.with_omp_threads(1):
            for atoms, spin, charge, basis, frozen in cases:
                with self.subTest(atoms=atoms):
                    m = gto.M(atom=atoms, basis=basis, spin=spin, charge=charge, verbose=0)
                    mf = scf.UHF(m) if spin else scf.RHF(m)
                    mf.chkfile = None
                    mf.conv_tol = 1.e-10
                    mf.kernel()
                    self.assertTrue(mf.converged)
                    ref = mf.nuc_grad_method().kernel()
                    ref[frozen] = 0.
                    before = m._env.copy()
                    for path in ("auto","off"):
                        with patch.dict(os.environ,AETHER_S_BRA=path):
                            stats = {}
                            actual = relax._hf_gradient(mf,frozen,stats)
                            self.assertIsNotNone(actual)
                            self.assertLess(stats["derivativeRows"], m.nao)
                            self.assertEqual("translationAnchor" in stats, not frozen)
                            np.testing.assert_allclose(actual,ref,rtol=0,atol=1.e-10)
                            np.testing.assert_array_equal(m._env,before)
                    with patch.dict(os.environ,AETHER_HF_GRADIENT="full"):
                        self.assertIsNone(relax._hf_gradient(mf,frozen,None))
                    with patch.object(mf, "converged", False):
                        self.assertIsNone(relax._hf_gradient(mf,frozen,None))
                    with patch.object(m, "nucmod", gto.mole.NUC_GAUSS):
                        self.assertIsNone(relax._hf_gradient(mf,frozen,None))

    @unittest.skipUnless(pyscf.__version__ == "2.15.1", "private PySCF molecule template")
    def test_template(self):
        x = np.array([[0.,.91,.06], [0.,0.,0.], [.95,-.25,.1]])
        y = x.copy()
        y[2] += [.01,.02,-.015]
        p = dict(method="HF",basis="6-31g",charge=0,multiplicity=2,workerMiB=768,
                 atoms=[[s,*r] for s,r in zip("HNH",x)])
        def plain(x):
            return gto.M(atom=[(row[0],tuple(t)) for row,t in zip(p["atoms"],x)],
                         unit="Angstrom",spin=p["multiplicity"]-1, charge=p["charge"],
                         basis=p["basis"],max_memory=int(p["workerMiB"]*.8),verbose=0)
        cache = {}
        calls = []
        def build(z):
            calls.append(1)
            return plain(z)
        def get(z):
            return relax._prepared_molecule(p,z,build,cache)
        def compare(z):
            mol = get(z)
            ref = plain(z)
            for attr in ("_atm","_bas","_env"):
                np.testing.assert_array_equal(getattr(mol,attr),getattr(ref,attr))
            self.assertEqual(mol.energy_nuc(),ref.energy_nuc())
            return mol
        with lib.with_omp_threads(1):
            first = compare(x)
            first._env[-1] = -123.
            first._bas[0,0] = -1
            second = compare(y)
            second._atm[0,0] = -8
            compare(x)
            self.assertEqual(len(calls),1)
            for index,changes in enumerate([
                    dict(basis="sto-3g"), dict(workerMiB=1024), dict(multiplicity=4),
                    dict(charge=2), dict(atoms=list(reversed([p["atoms"][1],p["atoms"][0],p["atoms"][2]])))
            ],2):
                p.update(changes)
                compare(y)
                compare(x)
                self.assertEqual(len(calls),index)
            p["charges"] = [[.2, 0, 0, 4.]]
            compare(y)
            self.assertFalse(cache)
            p.pop("charges")
            with patch.dict(os.environ,AETHER_HF_TEMPLATE="off"):
                compare(x)
                self.assertFalse(cache)


if __name__ == "__main__":
    unittest.main()
