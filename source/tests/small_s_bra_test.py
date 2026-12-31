"""Derivative on an s-only bra versus the full spatial derivative tensor."""
import os
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
import pyscf
from pyscf import gto, lib

jobs = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/jobs.py'))
compute = jobs['_small_ip_jk']
scope = compute.__globals__
bra = jobs['_small_s_bra']


@unittest.skipUnless(pyscf.__version__ == '2.15.1', 'versioned libcint path')
class SmallSBra(unittest.TestCase):
    def test_pivot_on_both_sides_and_split(self):
        atoms = [('C',(.02,.02,0)), ('H',(.63,.62,.60)), ('H',(-.61,-.67,.59)),
                 ('H',(.58,-.60,-.66)), ('H',(-.67,.64,-.62))]
        with lib.with_omp_threads(1), patch.dict(os.environ,AETHER_S_BRA='1'):
            for pivot in (0,2,4):
                rows=atoms[1:]
                rows.insert(pivot,atoms[0])
                m=gto.M(atom=rows,basis={'C':'6-31g','H':'6-31g'} if pivot==2 else '6-31g',verbose=0)
                saved=(m._bas.copy(),m._env.copy())
                a,b,lo,hi=map(int,m.aoslice_by_atom()[pivot])
                d=np.random.default_rng(302+pivot).normal(size=(m.nao,m.nao))
                ref=m.intor('int2e_ip1_sph',comp=3,aosym='s1')
                for left,right in ((0,a),(b,m.nbas)):
                    if left==right:
                        continue
                    test=bra(m,left,right)
                    loc=m.ao_loc_nr()
                    p,q=np.tril_indices(m.nao)
                    np.testing.assert_allclose(test,ref[:,loc[left]:loc[right]][:,:,:,p,q],
                                               atol=2e-14,rtol=0)
                ref[:,lo:hi]=0.
                with patch.dict(scope,_small_ip_enabled=lambda m:True), \
                     patch.dict(scope,_small_s_bra=bra):
                    j,k=compute(m,d,(a,b))
                np.testing.assert_allclose(j,-np.einsum('xijkl,lk->xij',ref,d),atol=3e-13,rtol=0)
                np.testing.assert_allclose(k,-np.einsum('xijkl,jk->xil',ref,d),atol=3e-13,rtol=0)
                np.testing.assert_array_equal(saved[0],m._bas)
                np.testing.assert_array_equal(saved[1],m._env)

    def test_fallback(self):
        m=gto.M(atom='O .03 .04 .01; H .92 -.02 0; H -.22 .86 .03',basis='6-31g',verbose=0)
        a=int(m.aoslice_by_atom()[0,1])
        with patch.dict(os.environ,AETHER_S_BRA='off'):
            self.assertIsNone(bra(m,a,m.nbas))
        with patch.dict(os.environ,AETHER_S_BRA='1'):
            self.assertIsNone(bra(m,0,m.nbas))
            with patch.object(m,'intor',wraps=m.intor):
                self.assertIsNone(bra(m,a,m.nbas))
            with patch.object(m,'basis',{'H':'6-31g','O':'6-31g**'}):
                self.assertIsNone(bra(m,a,m.nbas))
            with patch.dict(scope,_small_ip_enabled=lambda m:True):
                with patch.dict(scope,_small_s_bra=lambda *args:self.fail('unexpected s-shell path')):
                    d=np.eye(m.nao)
                    compute(m,d,only=(a,m.nbas))
                    compute(m,d)
                    compute(m,np.stack((d,d)),(0,a))

if __name__=='__main__':
    unittest.main()
