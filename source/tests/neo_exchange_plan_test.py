"""Portable RHF pairing map for NEO solves, scans and derivative points."""
from pathlib import Path
import runpy
import unittest
from unittest.mock import patch

import numpy as np
from pyscf import scf, lib

root = Path(__file__).resolve().parents[1]
neo = runpy.run_path(str(root/"bridge/multicomponent.py"))
pack = neo["_pack_rhf"]


def length(n):
    p = n*(n+1)//2
    return p*(p+1)//2


class ExchangeMap(unittest.TestCase):
    def test_pairings_and_fixed_prefix(self):
        rng = np.random.default_rng(44134)
        with lib.with_omp_threads(1), patch.dict(pack.__globals__,_rust_rhf=lambda *_:False):
            for n in (5,6,13,23,26,40,41):
                raw = rng.normal(size=length(n))
                work = raw.copy()
                op = pack(work,n)
                self.assertEqual(op.packing_backend,"numpy")
                d = rng.normal(size=(n,n))
                d = (d+d.T)*.5
                j,k = scf.hf.dot_eri_dm(raw,d,hermi=1)
                np.testing.assert_allclose(op(dm=d),j-.5*k,atol=2.e-12,rtol=2.e-13)
                for pivot in (1,n//2,n-1,n):
                    other = raw.copy()
                    other[:length(pivot)] = work[:length(pivot)]
                    pack(other,n,first_ao=pivot)
                    np.testing.assert_array_equal(work,other)

    def test_mirror_and_cache_independence(self):
        n = 13
        rng = np.random.default_rng(31337)
        i,j = np.tril_indices(n)
        mirror = np.arange(n)%2==0
        labels = mirror[i]^mirror[j]
        u,v = np.tril_indices(len(labels))
        d = rng.normal(size=(n,n))
        d = (d+d.T)/2
        with lib.with_omp_threads(1), patch.dict(pack.__globals__,_rust_rhf=lambda *_:False):
            for _ in range(2):
                raw = rng.normal(size=length(n))
                raw[labels[u]^labels[v]] = 0.
                op = pack(raw.copy(),n,mirror)
                self.assertLess(op.operator_size,len(raw))
                jmat,kmat = scf.hf.dot_eri_dm(raw,d,hermi=1)
                np.testing.assert_allclose(op(dm=d),jmat-.5*kmat,atol=2.e-12,rtol=2.e-13)
            plan = neo["_exchange_plan"](n)
            self.assertTrue(all(not idx.flags.writeable for idx in plan))
            self.assertEqual(plan[0][-1],n*(n+1)*(n+2)//6)

    def test_shared_mixed_indices(self):
        pair = neo["_PairProduct"]
        n,p = 13,23
        rng = np.random.default_rng(725)
        shape = n*(n+1)//2,p*(p+1)//2
        a,b = [pair(rng.normal(size=shape),n,p) for _ in range(2)]
        self.assertIs(a.x,b.x)
        self.assertIs(a.y,b.y)
        self.assertIsNot(a.operator,b.operator)
        self.assertTrue(all(not idx.flags.writeable for idx in a.x+a.y))
        x = rng.normal(size=(p,p))
        y = rng.normal(size=(n,n))
        for op in (a,b):
            dense = op.operator[op.x[2][:,:,None,None],op.y[2]]
            np.testing.assert_allclose(op.apply(x,False),np.einsum('abij,ij->ab',dense,x),rtol=1.e-13,atol=1.e-12)
            np.testing.assert_allclose(op.apply(y,True),np.einsum('abij,ab->ij',dense,y),rtol=1.e-13,atol=1.e-12)


if __name__ == "__main__":
    unittest.main()
