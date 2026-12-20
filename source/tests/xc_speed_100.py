"""Numerical gates for the no-allocation Rust bridge and LibXC fallback."""
import os
import sys
from pathlib import Path
from unittest.mock import patch
import unittest
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[key]='1'
import numpy as np
from pyscf.dft import libxc
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'bridge'))
import desktop_native as native
import periodic_neo as neo


class Kernels(unittest.TestCase):
    def test_fallback(self):
        rho=np.geomspace(1e-14,1e2,2050)
        with patch.dict(os.environ,AETHER_RUST='0'):
            self.assertIsNone(native.kernel_library())
        with patch.dict(os.environ,AETHER_RUST_XC='off'):
            a,b=neo._lda_fields(rho,libxc.eval_xc)
        e,v=libxc.eval_xc('lda,vwn',rho,spin=0,deriv=1)[:2]
        np.testing.assert_array_equal(a,e)
        np.testing.assert_array_equal(b,v[0])
        self.assertIsNone(native.half_exchange(rho,3))
        self.assertIsNone(native.half_exchange(rho[:6:2],2))
        self.assertIsNone(native.half_exchange(rho[:6].astype('f'),2))
        def other(*a,**kw):
            return e+1,[v[0]-1],None,None
        x,y=neo._lda_fields(rho,other)
        np.testing.assert_array_equal(x,e+1)
        np.testing.assert_array_equal(y,v[0]-1)

    def test_edges(self):
        if native.kernel_library() is None:
            self.skipTest('Set AETHER_RUST_LIBRARY to the native library')
        kernel=native.vwn_functions(libxc.eval_xc,None)
        self.assertIsNotNone(kernel)
        boundaries=np.array([1e-15,2e-15])
        rng=np.random.default_rng(2513)
        edge=np.r_[0.,-1.,boundaries,np.nextafter(boundaries,0.),np.nextafter(boundaries,np.inf)]
        for count in (1,16383,16384,16385,131071,131073):
            r=np.r_[edge,rng.random(count)**12,edge[::-1]]
            a,b=kernel(r)
            e,v=libxc.eval_xc('lda,vwn',r,spin=0,deriv=1)[:2]
            np.testing.assert_allclose(a,e,rtol=6e-15,atol=3e-16)
            np.testing.assert_allclose(b,v[0],rtol=6e-15,atol=3e-16)
            if len(r)>=2048:
                np.testing.assert_array_equal(b,neo._lda_fields(r,libxc.eval_xc)[1])
        for invalid in [r[::2],np.array([np.nan]),np.array([np.inf]),r.astype('f'),
                        np.array([1.e7]),np.empty((8,2))]:
            self.assertIsNone(kernel(invalid))
        vj=rng.normal(size=len(r))
        checks=[neo._gamma_xc(r,vj.copy(),libxc.eval_xc,batch=24576,lanes=t) for t in (1,3)]
        np.testing.assert_array_equal(checks[0][0],checks[1][0])
        self.assertEqual(checks[0][1],checks[1][1])


if __name__=='__main__':
    unittest.main()
