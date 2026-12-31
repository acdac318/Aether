"""All-mode TDHF sweeps, pole guards and fallback to the direct equations."""
from pathlib import Path
import os
import runpy
import unittest
from unittest.mock import patch

for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key] = '1'
os.environ['PYSCF_CONFIG_FILE'] = os.devnull
import numpy as np

mod = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge'/'response.py'))
tensor = mod['_response_tensor']


class AllModeSweep(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(127)
        x,y = rng.normal(size=(2,64,64))*.05
        self.minus = x@x.T+.8*np.eye(64)
        self.plus = y@y.T+.65*np.eye(64)
        self.a = (self.plus+self.minus)/2
        self.b = (self.plus-self.minus)/2
        self.d = rng.normal(size=(64,3))

    def test_modes_reuse_and_coupled_equations(self):
        a,b,d = self.a,self.b,self.d
        solve = tensor(a,b,d,.3,90)
        with patch.object(np.linalg,'solve',side_effect=AssertionError('unexpected direct solve')):
            result = [solve(w) for w in np.linspace(.1,.3,30)]
        for w,actual in zip(np.linspace(.1,.3,30), result):
            # Independent coupled X+Y and X-Y equations, without the inverse.
            field = -w*np.eye(len(a))
            op = np.block([[a+b,field],[field,a-b]])
            rhs = np.vstack((d,np.zeros_like(d)))
            expected = 4*d.T@np.linalg.solve(op,rhs)[:len(a)]
            np.testing.assert_allclose(actual,expected,atol=1e-12,rtol=2e-14)
        np.testing.assert_array_equal(solve(.31),tensor(a,b,d,.3)(.31))

    def test_unsafe_modes_fall_back_and_poles_still_raise(self):
        a,b,d = self.a.copy(),self.b,self.d
        direct = tensor(a,b,d,.3)
        for failure in (dict(side_effect=np.linalg.LinAlgError('bad factor')),
                        dict(return_value=(np.ones(len(a)),np.eye(len(a))))):
            with patch('scipy.linalg.eigh',**failure) as broken:
                solve = tensor(a,b,d,.3,90)
                np.testing.assert_array_equal(solve(.2),direct(.2))
                np.testing.assert_array_equal(solve(.15),direct(.15))
                self.assertEqual(broken.call_count,1)
        a[0,2] += .001
        with patch('scipy.linalg.eigh',side_effect=AssertionError('unsafe decomposition')):
            np.testing.assert_array_equal(tensor(a,b,d,.3,90)(.2),tensor(a,b,d,.3)(.2))
        eye = np.eye(len(a))
        z = np.zeros_like(a)
        close = tensor(eye,z,d,.999,90)
        np.testing.assert_array_equal(close(.999),tensor(eye,z,d,.999)(.999))
        with self.assertRaisesRegex(ValueError,'Response pole'):
            tensor(eye,z,d,1.,90)(1.)

    def test_many_wavelengths_on_real_molecule(self):
        obj = dict(atoms=[dict(el=e,x=0.,y=y,z=z) for e,y,z in [
            ('O',0.,0.),('H',.75695,.58588),('H',-.75695,.58588)]],
            basis='6-31g**',raman=False,wavelengthsNM=list(range(400,429))+[400])
        variants = [{},dict(wavelengthsNM=list(range(500,530))),dict(wavelengthsNM=[600])]
        from pyscf import scf
        ordinary = mod['_field_state']
        def original(ref,h,overlap,trial,nocc,cycles,v0):
            return ordinary(ref,h,overlap,trial,nocc,cycles)
        def fresh(ref):
            mf = scf.RHF(ref.mol)
            mf.chkfile = None
            mf._eri = ref._eri
            mf.conv_tol, mf.conv_tol_grad = ref.conv_tol, ref.conv_tol_grad
            return mf
        with patch.dict(mod['run'].__globals__,_response_modes=lambda *args:None,
                        _field_solver=fresh,_field_state=original):
            expected = mod['run_series'](obj,variants)
        with patch.object(scf,'RHF',wraps=scf.RHF) as solver:
            actual = mod['run_series'](obj,variants)
        self.assertEqual(solver.call_count,1)
        first = actual['results'][0]
        self.assertEqual(first['fieldSCF']['method'],'batchedRHF')
        self.assertEqual(first['dynamic'][0],first['dynamic'][-1])
        result = [x for row in actual['results'] for x in row.pop('dynamic')]
        reference = [x for row in expected['results'] for x in row.pop('dynamic')]
        self.assertEqual(actual,expected)
        for row,ref in zip(result,reference):
            self.assertEqual(row['wavelengthNM'],ref['wavelengthNM'])
            np.testing.assert_allclose(row['alphaAU'],ref['alphaAU'],atol=2e-13,rtol=2e-14)


if __name__=='__main__':
    unittest.main()
