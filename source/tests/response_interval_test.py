"""RHF field and TDHF pole checks. Compare tensors to independent per-frequency tests."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
mod=runpy.run_path(str(ROOT/'bridge'/'response.py'))
solver=mod['_response_tensor']


class StabilityInterval(unittest.TestCase):
    def test_real_spd_random_with_repeats_and_rounding_asymmetry(self):
        rng=np.random.default_rng(881)
        n=54
        x,y=rng.normal(size=(2,n,n))
        minus=x@x.T+.8*np.eye(n)
        plus=y@y.T+.5*np.eye(n)
        a=(plus+minus)/2
        b=(plus-minus)/2
        a[2,5]=np.nextafter(a[2,5],np.inf)
        d=rng.normal(size=(n,3))
        with patch.object(np.linalg,'eigvalsh',wraps=np.linalg.eigvalsh) as ev:
            polar=solver(a,b,d,.3)
            got=[polar(w) for w in (0.,.29,.3,.12,.29)]
            self.assertEqual(ev.call_count,0)
            polar(.31)
            self.assertEqual(ev.call_count,1)
        inverse=np.linalg.inv(a-b)
        for w,t in zip((0.,.29,.3,.12,.29),got):
            op=a+b-w**2*inverse
            self.assertGreater(np.linalg.eigvalsh(op)[0],1.e-6)
            self.assertEqual(t.tobytes(),(4*d.T@np.linalg.solve(op,d)).tobytes())

    def test_pole_guard_including_endpoints(self):
        d=np.eye(3)
        with self.assertRaisesRegex(ValueError,'Unstable RHF'):
            solver(np.diag([1e-7,1.,1.]),np.zeros((3,3)),d,0.)
        with self.assertRaisesRegex(ValueError,'Response pole'):
            solver(np.diag([1e-6,1.,1.]),np.zeros((3,3)),d,0.)()
        polar=solver(np.eye(3),np.zeros((3,3)),d,1.)
        self.assertAlmostEqual(polar(.5)[0,0],4/.75)
        with self.assertRaisesRegex(ValueError,'pole'):
            polar(1.)
        low=np.nextafter(1.e-6,np.inf)
        with patch.object(np.linalg,'eigvalsh',wraps=np.linalg.eigvalsh) as ev:
            x=solver(np.diag([low,1.,1.]),np.zeros((3,3)),d,0.)()
            self.assertGreater(ev.call_count,0)
            self.assertAlmostEqual(x[0,0],4/low)

    def test_no_inverse_for_static_or_empty_wavelengths(self):
        with patch.object(np.linalg,'inv',side_effect=AssertionError):
            self.assertTrue(np.array_equal(solver(np.eye(3),np.zeros((3,3)),np.eye(3),0.)(),4*np.eye(3)))

    def test_seed_only_at_fixed_geometry(self):
        from pyscf.scf import hf
        from pyscf import lib
        lib.num_threads(1)
        initial=[]
        original=hf.RHF.get_veff
        def record(mf,mol=None,dm=None,dm_last=None,vhf_last=None,hermi=1):
            if dm_last is None:
                initial.append(mol.atom_coords().copy())
            return original(mf,mol,dm,dm_last,vhf_last,hermi)
        water=[dict(el=el,x=0.,y=y,z=z) for el,y,z in
               (('O',0.,0.),('H',.75695,.58588),('H',-.75695,.58588))]
        # Count the ordinary solver's seeds separately from batched J/K validation.
        with patch.dict(mod['run'].__globals__,_field_batch=lambda ref,cores,*args:[None]*len(cores)), \
                patch.object(hf.RHF,'get_veff',record):
            out=mod['run'](dict(atoms=water,basis='sto-3g',wavelengthsNM=[488.,785.],raman=True))
        self.assertEqual(out['fieldSCF']['method'],'ordinaryRHF')
        self.assertEqual(out['scfCalls'],25)
        self.assertEqual(len(initial),8)
        np.testing.assert_array_equal(initial[0],initial[1])
        for frame in initial[2:]:
            self.assertFalse(np.array_equal(initial[0],frame))
        initial.clear()
        with patch.object(hf.RHF,'get_veff',record),patch.object(hf.SCF,'_is_mem_enough',return_value=False):
            out=mod['run'](dict(atoms=water,basis='sto-3g',wavelengthsNM=[],raman=False))
        self.assertEqual(len(initial),19)


if __name__=='__main__':
    unittest.main()
