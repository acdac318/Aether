"""Verify the accelerated columns against scalar Slater–Condon enumeration."""
import itertools
from decimal import Decimal, localcontext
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
    def test_first_accepted_edge_and_cancellation(self):
        # The first source has no weight. Target 5 is discovered in the
        # deterministic part but its two contributions cancel exactly.
        h = np.diag([0., 0., 0., 4., 5., 6., 7.])
        h[:3, 3:] = [[.5, .5, .5, .5], [.1, 0., .5, -.8], [.5, .5, -.5, .1]]
        h[3:, :3] = h[:3, 3:].T
        obj = ci['Determinants'](h, np.zeros((7,)*4), (1,0), ci['Budget'](128,10))
        obj.enable_cache(3)
        obj.grow([1,2,4])
        c = np.array([0., .5, .5])
        sums, keys = obj.cache.deterministic(obj, c, .25)
        self.assertEqual([obj.cache.targets[i] for i in keys], [32,64,8,16])
        self.assertEqual(sums[keys[0]], 0.)
        for cutoff in (0., .25, .8):
            args = (-1., c, cutoff, 80, 7, 42)
            self.assertEqual(obj.pt2(*args), self._streamed(obj, args))
            self.assertIsNotNone(obj.cache)

    @staticmethod
    def _streamed(obj, args):
        cache, cost = obj.cache, obj.cache_cost
        try:
            obj.drop_cache()
            return obj.pt2(*args)
        finally:
            obj.cache, obj.cache_cost = cache, cost

    def test_replica_reduction_over_many_blocks(self):
        ref, fast = models(7,(3,2),10)
        masks = [7 | ((1 | (1 << i)) << 7) for i in range(1,7)]
        ref.grow(masks)
        fast.grow(masks)
        c = np.array([.3, -.2, 0., .1, .3, -.4])
        c /= np.linalg.norm(c)
        for cutoff in (.05, .4, 200.):
            args = (-42., c, cutoff, 233, 97, 123)
            self.assertEqual(ref.pt2(*args), fast.pt2(*args))
            self.assertIsNotNone(fast.cache)

    def test_subnormal_en_term(self):
        # v**2 rounds to zero before division. The quotient is representable.
        v, gap = 1e-164, 1e-10
        h = np.array([[0., v], [v, gap]])
        with localcontext() as ctx:
            ctx.prec = 100
            expected = float(-Decimal(v)**2/Decimal(gap))
        self.assertLess(expected, 0.)
        for cached in (False, True):
            obj = ci['Determinants'](h, np.zeros((2,)*4), (1,0), ci['Budget'](128,10))
            if cached:
                obj.enable_cache(1)
            obj.grow([1])
            self.assertEqual(obj.select(0.,np.ones(1),0.,'cipsi',1), ([2],1))
            self.assertEqual(obj.pt2(0.,np.ones(1),0.,10,2,42)[0], expected)
            self.assertEqual(obj.pt2(0.,np.ones(1),v,10,2,42)[0], expected)

    def test_empty_and_single_destination(self):
        for value in (0., .125):
            h = np.array([[0., value], [value, 1.]])
            obj = ci['Determinants'](h, np.zeros((2,)*4), (1,0), ci['Budget'](128,10))
            obj.enable_cache(1)
            obj.grow([1])
            args = (0., np.ones(1), .25, 100, 8, 2)
            self.assertEqual(obj.pt2(*args), self._streamed(obj, args))
            self.assertEqual(obj.pt2(*args)[0], -value**2)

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
