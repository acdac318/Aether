"""Verify the accelerated columns against scalar Slater–Condon enumeration."""
import itertools
import os
from pathlib import Path
import runpy
import unittest

for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
    os.environ[key] = '1'

import numpy as np
from pyscf import ao2mo

ci = runpy.run_path(str(Path(__file__).resolve().parents[1]/'bridge/selected_ci.py'))


def models(n,sector,count):
    rng = np.random.default_rng(411)
    m = n*(n+1)//2
    h = rng.normal(size=(n,n))
    g = rng.normal(size=(m,m))
    eri = ao2mo.restore(1,g+g.T,n)
    ref,fast = [ci['Determinants'](h+h.T,eri,sector,ci['Budget'](512,60)) for _ in range(2)]
    fast.enable_cache(count)
    return ref,fast


class SparseCacheTests(unittest.TestCase):
    def test_columns_denominators_selection_and_replica_sums(self):
        for n,sector in [(5,(3,2)),(7,(3,3)),(5,(2,0))]:
            with self.subTest(n=n,sector=sector):
                def strings(k):
                    return [sum(1<<j for j in c) for c in itertools.combinations(range(n),k)]
                rng = np.random.default_rng(301)
                masks = [a|(b<<n) for a,b in itertools.product(*map(strings,sector))]
                rng.shuffle(masks)
                masks = masks[:8]
                ref,fast = models(n,sector,len(masks))
                cache = fast.cache
                self.assertIsNotNone(cache)
                for block in (masks[:3],masks[3:]):
                    ref.grow(block)
                    fast.grow(block)
                    np.testing.assert_array_equal(cache.diagonals(fast),[ref.diagonal(d) for d in cache.targets])
                    self.assertEqual((ref.rows,ref.cols,ref.values),(fast.rows,fast.cols,fast.values))
                    for i,mask in enumerate(ref.basis):
                        ids,vals = cache.column(i)
                        self.assertEqual(list(ref.links(mask)),[(cache.targets[j],float(v)) for j,v in zip(ids,vals)])
                    c = rng.normal(size=len(ref.basis))
                    c /= np.linalg.norm(c)
                    for mode in ('cipsi','shci'):
                        for threshold in (0.,.04,99.):
                            args = -43.,c,threshold,mode,12
                            self.assertEqual(ref.select(*args),fast.select(*args))
                    for cutoff in (0.,.5):
                        args = -43.,c,cutoff,200,7,441
                        self.assertEqual(ref.pt2(*args),fast.pt2(*args))

    def test_equal_scores_boundary_zero_weight(self):
        h = np.full((6,6),.5)
        obj = ci['Determinants'](h,np.zeros((6,)*4),(1,0),ci['Budget'](128,10))
        obj.enable_cache(2)
        obj.grow([32,1])
        c = np.array([1.,0.])
        self.assertEqual(obj.select(-1.,c,.5,'shci',2),([2,4],4))
        answer = obj.pt2(-1.,c,.5,20,4,0)
        self.assertEqual(answer[2]['sampledTargets'],0)
        obj.drop_cache()
        self.assertEqual(answer,obj.pt2(-1.,c,.5,20,4,0))

    def test_memory_preflight_retains_streaming_mode(self):
        n = 12
        obj = ci['Determinants'](np.eye(n),np.zeros((n,)*4),(6,6),ci['Budget'](64,10))
        obj.enable_cache(10000)
        self.assertIsNone(obj.cache)
        obj.grow([(63<<n)|63])
        self.assertEqual(obj.select(12.,np.ones(1),0.,'cipsi',5),([],0))


if __name__=='__main__':
    unittest.main()
