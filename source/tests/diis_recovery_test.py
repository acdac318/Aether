"""Pulay recovery is local, conditional and retains the original rank cutoff."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import scipy.linalg as la
import pyscf
from pyscf import gto, scf

bridge = Path(__file__).resolve().parents[1]/'bridge'
code = runpy.run_path(str(bridge/'aether_scf.py'))
neo = runpy.run_path(str(bridge/'multicomponent.py'))


def sample(singular=False):
    driver = code['_guarded_cdiis_type']()()
    h = np.ones((4,4))
    h[0,0] = 0.
    h[1:,1:] = np.diag([.2,.3,.4])
    if singular:
        h[:,2] = h[:,1]
        h[2,:] = h[1,:]
    driver._H = h
    driver._bookkeep = [0,1,2]
    driver._buffer = {f'x{k}':row for k,row in enumerate(np.eye(3))}
    driver.verbose = 0
    return driver


@unittest.skipUnless(pyscf.__version__=='2.15.1','Tested PySCF history layout')
class PulayRecovery(unittest.TestCase):
    def test_only_evr_failure(self):
        original = la.eigh
        for singular in (False, True):
            driver = sample(singular)
            h = driver._H.copy()
            reference = driver.extrapolate()
            tried = []
            def fail_evr(a, **kw):
                tried.append(kw.get('driver'))
                if not kw:
                    raise np.linalg.LinAlgError('Internal Error.')
                return original(a,**kw)
            with patch.object(la,'eigh',fail_evr):
                weights = driver.extrapolate()
            self.assertEqual(tried,[None,'evd'])
            np.testing.assert_array_equal(h,driver._H)
            np.testing.assert_allclose(weights,reference,rtol=0,atol=2.e-14)
            self.assertAlmostEqual(sum(weights),1.)
            self.assertIs(la.eigh,original)

    def test_bad_data_and_other_errors_propagate(self):
        a = sample()
        with patch.object(la,'eigh',side_effect=np.linalg.LinAlgError('Singular matrix')) as f:
            with self.assertRaisesRegex(np.linalg.LinAlgError,'Singular matrix'):
                a.extrapolate()
            self.assertEqual(f.call_count,1)
        for bad in (np.nan, .5):
            a = sample()
            a._H[1,2] = bad
            with patch.object(la,'eigh',side_effect=np.linalg.LinAlgError('Internal Error.')) as f:
                with self.assertRaises(np.linalg.LinAlgError):
                    a.extrapolate()
                self.assertEqual(f.call_count,1)
        for bad in ((np.arange(4.),np.eye(4)), (np.zeros(4),np.zeros((4,4)))):
            with patch.object(la,'eigh',side_effect=[np.linalg.LinAlgError('Internal Error.'),bad]):
                with self.assertRaises(np.linalg.LinAlgError):
                    sample().extrapolate()

    def test_first_history_is_not_aliased(self):
        rng = np.random.default_rng(296)
        for cls in [code['_small_cdiis_type'](fast) for fast in (False,True)]:
            driver = cls(Corth=np.eye(5))
            ref = scf.diis.CDIIS(Corth=np.eye(5))
            for iteration in range(11):
                dm,f = rng.standard_normal((2,5,5))
                dm,f = dm+dm.T,f+f.T
                y = driver.update(np.eye(5),dm,f)
                z = ref.update(np.eye(5),dm,f)
                np.testing.assert_array_equal(y,z)
                y.fill(0.)
                np.testing.assert_array_equal(driver._H,ref._H)
                np.testing.assert_array_equal(driver.get_vec(0),ref.get_vec(0))

    def test_no_solver_leak_on_error_or_customization(self):
        m = gto.M(atom='H 0 0 0; H 0 0 .74',basis='sto-3g',verbose=0)
        mf = scf.RHF(m)
        stock = mf.DIIS
        def stop(instance, **kw):
            self.assertIsNot(instance.DIIS,stock)
            self.assertTrue(issubclass(instance.DIIS,stock))
            raise TimeoutError
        for mode in ('0','1'):
            with patch.dict(os.environ,AETHER_NEO_FIXED_SCF=mode):
                run = neo['_nested_solver'](mf,None,None,False)
                with patch.object(type(mf),'kernel',stop):
                    with self.assertRaises(TimeoutError):
                        run(np.eye(2))
                self.assertIs(mf.DIIS,stock)
                for name in ('DIIS','_eigh','get_ovlp','check_linear_dependency','get_veff'):
                    self.assertNotIn(name,vars(mf))
        mf.DIIS = scf.diis.EDIIS
        with patch.object(type(mf),'kernel',lambda obj,**kw:obj.DIIS):
            self.assertIs(neo['_nested_solver'](mf,None,None,False)(np.eye(2)),scf.diis.EDIIS)
        self.assertIs(mf.DIIS,scf.diis.EDIIS)


if __name__=='__main__':
    unittest.main()
