"""Local fixed-geometry NEO SCF optimizations preserve full solver results."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

for name in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'
os.environ['PYSCF_CONFIG_FILE']=os.devnull

import numpy as np
from pyscf import gto, scf, lib, __version__

lib.num_threads(1)
folder=Path(__file__).resolve().parents[1]/'bridge'
neo=runpy.run_path(str(folder/'multicomponent.py'))
scope=neo['_nested_solver'].__globals__


def make(basis='sto-3g'):
    mol=gto.M(atom='O 0 0 0; H .03 .78 .59; H .02 -.74 .60',basis=basis,verbose=0)
    mf=scf.RHF(mol)
    mf.conv_tol=1.e-11
    mf.chkfile=None
    mf._eri=mol.intor('int2e',aosym='s8')
    return mf


@unittest.skipUnless(__version__=='2.15.1','fast path is specific to PySCF 2.15.1')
class FixedGeometry(unittest.TestCase):
    def test_exact_s8(self):
        rng=np.random.default_rng(140)
        for basis in ('sto-3g','6-31g','cc-pvdz'):
            mf=make(basis)
            n=mf.mol.nao
            fast=neo['_small_rhf_field'](mf)
            if fast is None:
                self.skipTest('native s8 symbols unavailable')
            eri=mf._eri.copy()
            earlier=[]
            for k in range(6):
                dm=rng.normal(size=(n,n))
                if k%2:dm=dm+dm.T
                ref=mf.get_veff(mf.mol,dm)
                trial=fast(dm)
                earlier.append((ref,trial))
                self.assertEqual(ref.ecoul,trial.ecoul)
                self.assertIsNone(fast(dm.astype('f')))
                self.assertIsNone(fast(dm.T))
            for ref,trial in earlier:
                np.testing.assert_array_equal(ref,trial)
            np.testing.assert_array_equal(eri,mf._eri)
            mf._eri=eri
            self.assertIsNone(fast(dm))
            mf._eri=eri[:-1]
            self.assertIsNone(neo['_small_rhf_field'](mf))

    def test_exception_restores(self):
        mf=make()
        def fail(*args,**kw):
            self.assertIn('get_veff',vars(mf))
            raise TimeoutError
        with patch.dict(os.environ,AETHER_NEO_FIXED_SCF='1'):
            run=neo['_nested_solver'](mf,fail,None,False)
            with self.assertRaises(TimeoutError):run(mf.get_init_guess())
        for key in ('get_veff','get_ovlp','check_linear_dependency'):
            self.assertNotIn(key,vars(mf))

    def test_wrong_native_first_field_is_discarded(self):
        mf=make()
        guess=mf.get_init_guess()
        ref=mf.kernel(dm0=guess)
        trial=make()
        calls=[]
        def bad(dm):
            calls.append(1)
            return lib.tag_array(np.ones_like(dm)*2.,ecoul=0.)
        with patch.dict(os.environ,AETHER_NEO_FIXED_SCF='1'),patch.dict(scope,_small_rhf_field=lambda mf:bad):
            solve=neo['_nested_solver'](trial,None,None,False)
            self.assertEqual(solve(guess),ref)
        self.assertEqual(len(calls),1)
        np.testing.assert_array_equal(mf.mo_energy,trial.mo_energy)


class Coupled(unittest.TestCase):
    def test_correlated_trace_densities_and_reuse(self):
        mf=make()
        mf.kernel()
        spec=dict(kind='NEO-MP2',nuclei=[dict(atom=2,isotope='H'),dict(atom=3,isotope='D')])
        states=[]
        outputs=[]
        for flag in ('0','1'):
            state={}
            with patch.dict(os.environ,AETHER_NEO_FIXED_SCF=flag):
                outputs.append(neo['calculate'](mf.mol,mf,spec,state=state))
            states.append(state)
            for key in ('get_veff','get_ovlp','check_linear_dependency'):
                self.assertNotIn(key,vars(state['mf']))
        self.assertEqual(outputs[0],outputs[1])
        for key in ('de','dp'):
            np.testing.assert_array_equal(states[0][key],states[1][key])
        for key in ('mo_energy','mo_occ'):
            np.testing.assert_array_equal(getattr(states[0]['mf'],key),getattr(states[1]['mf'],key))


if __name__=='__main__':
    unittest.main()
