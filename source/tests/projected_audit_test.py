"""Check a TDA energy derivative independently of the response equation."""
import json
import sys
from pathlib import Path
import unittest
import numpy as np
from pyscf import scf, gto, lib
from pyscf.grad import tdrhf

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'python/src'))
from aether_research.excited_path import verify_projected_spectrum


def reference(basis):
    mol=gto.M(atom="O 0 0 0; H 1.78 .1 .05; H -.5 1.68 -.15",unit="Bohr",basis=basis,verbose=0)
    mf=scf.RHF(mol)
    mf.chkfile=None
    mf.conv_tol=1.e-13
    mf.kernel()
    return mol,mf


class Audit(unittest.TestCase):
    def test_derivatives_and_response(self):
        mol,mf=reference('3-21g')
        d=np.array([[[0.,0.,0.],[.2,.1,0.],[0.,0.,0.]],
                    [[0.,0.,0.],[0.,0.,0.],[-.1,.3,.05]]])
        old=(lib.krylov,tdrhf.Gradients.extra_force,mf.conv_tol,mf.max_cycle,mf._eri)
        xyz=mol.atom_coords()
        q=verify_projected_spectrum(mol,mf,3,d,atol_ha=1e-8)
        json.dumps(q,allow_nan=False)
        self.assertEqual(len(q['points']),12)
        self.assertTrue(all(v['overlap']>.99 and v['root']==1 for v in q['points']))
        self.assertTrue(q['finiteDifferenceStable'])
        self.assertTrue(q['agrees'])
        self.assertLess(max(q['absoluteDifferenceHa']),1.e-8)
        r=q['analytic']['response']
        self.assertLess(r['denseResidual'],1.e-12)
        self.assertEqual(r['passed'],r['preconditionedResidual']<=r['tolerance'])
        # PySCF releases use different Krylov stopping criteria. Never
        # promote agreement with differences to a passing response check.
        self.assertEqual(q['verified'],r['passed'])
        self.assertIs(lib.krylov,old[0])
        self.assertIs(tdrhf.Gradients.extra_force,old[1])
        self.assertEqual((mf.conv_tol,mf.max_cycle),old[2:4])
        self.assertIs(mf._eri,old[4])
        np.testing.assert_array_equal(mol.atom_coords(),xyz)

    def test_scale_and_budget(self):
        mol,mf=reference('sto-3g')
        d=np.zeros((3,3))
        d[1,:]=[.2,.1,0.]
        with self.assertRaisesRegex(ValueError,'budget'):
            verify_projected_spectrum(mol,mf,3,d,max_points=5)
        with self.assertRaisesRegex(ValueError,'nonzero'):
            verify_projected_spectrum(mol,mf,3,[d,d*0.])
        q=verify_projected_spectrum(mol,mf,3,d,atol_ha=1.e-15)
        self.assertEqual(len(q['points']),6)
        self.assertFalse(q['verified'])
        self.assertAlmostEqual(q['directionalForceHa'],-q['directionalDerivativeHa'],delta=1.e-15)
        self.assertAlmostEqual(q['directionalDerivativeHa'],q['analytic']['directionalDerivativeHa'],delta=1.e-8)


if __name__=='__main__':unittest.main()
