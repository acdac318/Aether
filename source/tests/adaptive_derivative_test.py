"""Small analytic HF gradients for constrained PES preparation."""
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import numpy as np
from pyscf import gto, scf, lib, dft

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here/'guarded' if (here/'guarded/relax.py').is_file() else here.parent/'bridge'))
import relax

class DerivativeTest(unittest.TestCase):
    def molecule(self, atom, basis='6-31g', spin=0, charge=0):
        mol = gto.M(atom=atom, basis=basis, spin=spin, charge=charge, verbose=0, max_memory=700)
        mf = scf.UHF(mol) if spin else scf.RHF(mol)
        mf.conv_tol = 1.e-11
        mf.kernel()
        self.assertTrue(mf.converged)
        return mf

    @patch.dict(os.environ, AETHER_HF_GRADIENT='auto', AETHER_S_BRA='auto')
    def test_restricted_and_unrestricted(self):
        with lib.with_omp_threads(1):
            for atom, basis, spin, charge, frozen in [
                ('O 0 0 0; H .05 .97 .02; H .91 -.28 .15','6-31g',0,0,[]),
                ('H .03 .9 .01; N 0 0 0; H .94 -.15 .1','6-31g',1,0,[1]),
                ('F -1.2 0 0; H .08 .05 .04; F 1.18 0 0','6-31g',0,-1,[0,2]),
                ('C 0 0 0; O 1.2 0 0; H -.55 .94 0; H -.57 -.92 .1','sto-3g',0,0,[]),
                ('O 0 0 0;O 0 0 1.3;H .7 .2 1.8','6-31g',1,0,[0]),
                ('O 0 0 0; H .05 .97 .02; H .91 -.28 .15','cc-pvdz',0,0,[0]),
            ]:
                with self.subTest(atom=atom, basis=basis):
                    mf = self.molecule(atom,basis,spin,charge)
                    mol = mf.mol
                    ref = mf.nuc_grad_method().kernel()
                    ref[frozen] = 0.
                    before = (mol._bas.copy(),mol._env.copy())
                    for path in ('auto','off'):
                        with patch.dict(os.environ, AETHER_S_BRA=path):
                            driver = mf.nuc_grad_method()
                            stats = {}
                            grad = relax._active_gradient(driver,frozen,stats)
                            self.assertIsNotNone(grad)
                            np.testing.assert_allclose(grad,ref,rtol=0,atol=1.e-10)
                            self.assertLess(stats['derivativeRows'],mol.nao)
                            self.assertEqual('translationAnchor' in stats, not frozen)
                            self.assertIsNone(driver.atmlst)
                            self.assertNotIn('get_veff',vars(driver))
                            np.testing.assert_array_equal(mol._bas,before[0])
                            np.testing.assert_array_equal(mol._env,before[1])

    def test_ineligible(self):
        with lib.with_omp_threads(1):
            mf = self.molecule('H 0 0 0; H .74 0 0')
            grad = mf.nuc_grad_method()
            fn = relax._active_gradient
            self.assertIsNone(fn(dft.RKS(mf.mol).nuc_grad_method(),[],{}))
            with patch.dict(os.environ,AETHER_HF_GRADIENT='full'):
                self.assertIsNone(fn(grad,[],{}))
            with patch.object(mf.mol,'max_memory',.001):
                self.assertIsNone(fn(grad,[],{}))
            with patch.object(mf,'converged',False):
                self.assertIsNone(fn(grad,[],{}))
            with patch.object(mf,'get_hcore'):
                self.assertIsNone(fn(grad,[],{}))
            self.assertIsNone(fn(grad,[0,1],{}))

if __name__=='__main__':
    unittest.main()
