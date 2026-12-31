"""Check the native Gamma sample kernel against unmodified screened PySCF."""
import math
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np

root=Path(__file__).resolve().parents[1]
bands=runpy.run_path(str(root/'bridge/bands.py'))
neo=runpy.run_path(str(root/'bridge/periodic_neo.py'))


class GammaSP(unittest.TestCase):
    def test_exact_block_boundary(self):
        for radius in (1.,.7,math.nextafter(1.,2.),8.94712869,10.32238037,39.4):
            first=bands['_distance_cutoff'](radius)
            self.assertGreaterEqual(math.sqrt(first),radius)
            self.assertLess(math.sqrt(math.nextafter(first,0.)),radius)

    def test_restore_on_failure(self):
        class Cell:
            def pbc_eval_gto(self,*args):
                raise AssertionError('unexpected call')
        class Core:
            cell=Cell()
            def get_hcore(self):
                raise TimeoutError('deadline')
        core=Core()
        with patch.dict(neo['bands'],_native_sp=lambda *args:lambda *args:None):
            with self.assertRaises(TimeoutError):
                neo['_gamma_sp_core'](core)
        self.assertNotIn('pbc_eval_gto',vars(core.cell))

    def test_native_mask_and_tail(self):
        from pyscf.pbc import gto
        from pyscf import lib
        c=gto.Cell(a=[[3.25,0,0],[.15,3.34,0],[-.02,.11,3.33]],
            atom='O 1.27 1.34 1.16; H 1.93 1.31 1.84; H .45 1.35 1.64',
            basis='gth-szv',pseudo='gth-pade',precision=1.e-4,verbose=0).build()
        original=c.pbc_eval_gto
        with patch.dict(os.environ,AETHER_RUST_GAMMA_SP='off'):
            self.assertIsNone(bands['_native_sp'](c,original))
        with lib.with_omp_threads(1):
            fn=bands['_native_sp'](c,original)
            if fn is None:
                if os.environ.get('AETHER_TEST_GAMMA_SP')=='1':self.fail('native AO kernel missing')
                self.skipTest('requires aether_gamma_sp_v1')
            rng=np.random.default_rng(184)
            xyz=rng.normal(0.,2.5,(131,3))
            mask=np.array([[0,255,5,1],[3,0,255,255],[255,6,0,99]],dtype=np.uint8)
            for n,m in ((131,mask),(56,None),(1,None),(113,mask)):
                args=('GTOval_sph_deriv0',xyz[:n],1,np.zeros((1,3)))
                got=fn(*args,non0tab=m)
                expected=original(*args,non0tab=m)
                self.assertEqual(got[0].shape,(n,c.nao))
                np.testing.assert_allclose(got[0],expected[0],atol=2.e-14,rtol=0.)
            calls=fn.points
            self.assertEqual(calls,301)
            for name,comp,k in [('GTOval_sph_deriv1',4,0.),('GTOval_sph_deriv0',1,.01)]:
                args=(name,xyz,comp,np.array([[k,0.,0.]]))
                np.testing.assert_array_equal(fn(*args)[0],original(*args)[0])
            self.assertEqual(fn.points,calls)


if __name__=='__main__':
    unittest.main()
