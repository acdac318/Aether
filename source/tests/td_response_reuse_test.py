"""Small molecular response checks. Requires PySCF only for electronic tests."""
import importlib.util
from pathlib import Path
import runpy
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
J=runpy.run_path(str(ROOT/'bridge/jobs.py'))


@unittest.skipUnless(importlib.util.find_spec('pyscf'), 'Missing optional PySCF')
class MolecularResponse(unittest.TestCase):
    def test_dipoles_once_and_norm_guard(self):
        from pyscf import gto, scf, lib
        with lib.with_omp_threads(1):
            mf=scf.RHF(gto.M(atom='H 0 0 0; H 0 0 .74',basis='sto-3g',verbose=0)).run()
            td=mf.TDHF()
            td.nstates=1
            td.kernel()
            ref=td.oscillator_strength()[0]
            with patch.object(mf,'TDHF',return_value=td), patch.object(td,'kernel'), \
                    patch.object(td,'transition_dipole',wraps=td.transition_dipole) as moments:
                out=J['excited'](mf,'rhf','tddft',1)
                self.assertEqual(ref,out[0]['oscillatorStrength'])
                self.assertEqual(moments.call_count,1)
                x,y=td.xy[0]
                td.xy=[(y,x)]
                with self.assertRaisesRegex(ValueError,'norm'):
                    J['excited'](mf,'rhf','tddft',1)
                td.xy=[(x,y)]
                moments.return_value=np.array([[0.,0.,np.nan]])
                with self.assertRaisesRegex(ValueError,'dipoles'):
                    J['excited'](mf,'rhf','tddft',1)
                td.e[0]=np.nan
                with self.assertRaisesRegex(RuntimeError,'positive roots'):
                    J['excited'](mf,'rhf','tddft',1)

    def test_grid_lifetime_even_on_failure(self):
        from pyscf import gto, dft
        mf=dft.RKS(gto.M(atom='H 0 0 0; H 0 0 .74',basis='sto-3g',verbose=0))
        original=mf._numint
        def fail():
            self.assertIsNot(mf._numint,original)
            raise TimeoutError('budget')
        with self.assertRaises(TimeoutError):
            J['_response_kernel'](SimpleNamespace(_scf=mf,kernel=fail))
        self.assertIs(mf._numint,original)
        mf.grids.level=0
        J['_response_kernel'](SimpleNamespace(_scf=mf,kernel=lambda:self.assertIs(mf._numint,original)))

    def test_open_shell_response_against_direct_diagonalization(self):
        from pyscf import gto, scf, lib
        from pyscf.data.nist import HARTREE2EV
        with lib.with_omp_threads(1):
            mol=gto.M(atom='N 0 0 0; H 0 -.8 .6; H 0 .8 .6',spin=1,basis='sto-3g',verbose=0)
            mf=scf.UHF(mol).run(conv_tol=1e-12,conv_tol_grad=1e-10)
            self.assertTrue(mf.converged)
            def matrix(blocks):
                aa,ab,bb=[v.reshape(np.prod(v.shape[:2]),-1) for v in blocks]
                return np.block([[aa,ab],[ab.T,bb]])
            a,b=map(matrix,mf.TDHF().get_ab())
            n=len(a)
            response=J['excited'](mf,'uhf','tddft',n)
            e=np.array([x['energyEV']/HARTREE2EV for x in response])
            mu=np.array([x['transitionDipoleAU'] for x in response])
            vals=np.linalg.eigvals(np.block([[a,b],[-b,-a]]))
            np.testing.assert_allclose(vals.imag,0.,atol=1e-10,rtol=0.)
            np.testing.assert_allclose(e,np.sort(vals.real)[n:],atol=1e-9,rtol=0.)
            r=mol.intor('int1e_r',comp=3)[2]
            d=np.concatenate([(c[:,occ>0].T@r@c[:,occ==0]).ravel()
                              for c,occ in zip(mf.mo_coeff,mf.mo_occ)])
            direct=2*d@np.linalg.solve(a+b,d)
            self.assertAlmostEqual(2*np.sum(mu[:,2]**2/e),direct,delta=1e-8)

    def test_uks_tda_grid_and_spin(self):
        from pyscf import gto, dft, lib
        from pyscf.data.nist import HARTREE2EV
        with lib.with_omp_threads(1):
            mol=gto.M(atom='O 0 0 0; H 0 0 .97',spin=1,basis='6-31g',verbose=0)
            mf=dft.UKS(mol)
            mf.xc='pbe0'
            mf.grids.level=1
            mf.kernel()
            self.assertTrue(mf.converged)
            td=mf.TDA()
            td.nstates=3
            td.kernel()
            self.assertTrue(np.all(td.converged))
            ref=td.oscillator_strength()
            original=mf._numint
            reuse=[]
            cache=J['_molecular_scf']()['GridCache']
            release=cache.release
            def done(obj):
                reuse.append(obj.hits)
                release(obj)
            with patch.object(cache,'release',done):
                actual=J['excited'](mf,'pbe0','tda',3)
            self.assertIs(mf._numint,original)
            self.assertGreater(sum(reuse),0)
            np.testing.assert_allclose([r['energyEV'] for r in actual],td.e*HARTREE2EV,atol=1e-10,rtol=0)
            np.testing.assert_allclose([r['oscillatorStrength'] for r in actual],ref,atol=1e-11,rtol=0)


if __name__=='__main__':
    unittest.main()
