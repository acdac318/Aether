"""Run FP64 periodic projections on small tiles. Optionally compare an older build."""
import argparse
import ctypes
import json
import statistics
import time
from pathlib import Path
import numpy as np


def projection(lib, index, weights, dm, packed, density):
    n, rank, width = weights.shape
    m = int(index.max()) + 1
    scratch = np.empty((m, width))
    out = np.zeros_like(packed if density else dm)
    if density:
        fn = lib.aether_rust_density_v1
        args = [n, m, rank, width]
        arrays = [index, weights, dm, scratch, out]
    else:
        fn = lib.aether_rust_axial_v1
        args = [n, m, rank, width, 0, n]
        arrays = [index, weights, packed, scratch, out]
    fn.argtypes = [ctypes.c_size_t]*len(args) + [ctypes.c_void_p]*5 + ([ctypes.c_double] if density else [])
    args.extend(a.ctypes.data for a in arrays)
    if density:
        args.append(0.)

    def compute():
        arrays[-1].fill(0.)
        if fn(*args) != 0:
            raise RuntimeError("Kernel refused valid input")
        return out
    return compute


def run(new, old=None, repeats=7):
    rng = np.random.default_rng(81452)
    for n, rank, width, group in [(5, 1, 3, 5), (11, 3, 8, 3), (17, 4, 17, 8),
                                   (32, 4, 64, 4), (64, 4, 121, 8), (96, 4, 128, 12)]:
        index = (np.arange(n)[:,None]//group)*rank + np.arange(rank)
        if n == 17:
            index[:8,1] = index[:8,0]   # repeated slot in each column
        index = np.ascontiguousarray(index, dtype=np.int32)
        m = int(index.max()) + 1
        d = rng.normal(size=(n,n))
        dm = d + d.T
        weights = rng.normal(size=(n,rank,width))
        packed = rng.normal(size=(m*(m+1)//2, width))
        kind = (index, weights, dm, packed)
        lo, hi = np.tril_indices(m)
        R = np.zeros((n,m,width))
        for i in range(n):
            np.add.at(R[i], index[i], weights[i])
        K = np.empty((m,m,width))
        K[lo,hi,:] = K[hi,lo,:] = packed
        for density in [False, True]:
            current = projection(new, *kind, density)
            observed = current()
            if density:
                full = np.einsum('iat,ij,jbt->abt', R, dm, R, optimize=True)
                ref = (full[lo,hi] + full[hi,lo]) / (1 + (lo == hi)[:,None])
            else:
                ref = np.tril(np.einsum('iat,abt,jbt->ij', R, K, R, optimize=True))
            np.testing.assert_allclose(observed, ref, rtol=2e-13, atol=2e-11)
            if old is None:
                continue
            original = projection(old, *kind, density)
            assert np.array_equal(observed.view(np.uint64), original().view(np.uint64))
            if n < 32:
                continue
            samples = [[], []]
            count = max(4, int(8e6 / (n*n*rank*width)))
            for trial in range(-2, repeats):
                for i in [trial & 1, 1-(trial & 1)]:
                    call = [original, current][i]
                    start = time.perf_counter()
                    for _ in range(count):
                        call()
                    if trial >= 0:
                        samples[i].append((time.perf_counter()-start)*1000/count)
            before, after = map(statistics.median, samples)
            print(json.dumps(dict(test='density' if density else 'potential', n=n, width=width,
                                  count=count, repeats=repeats, beforeMs=before, afterMs=after, speedup=before/after)))
    print('All tile comparisons passed.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('library', type=Path)
    parser.add_argument('--previous', type=Path)
    parser.add_argument('--repeats', type=int, default=7)
    args = parser.parse_args()
    run(ctypes.CDLL(str(args.library.resolve())),
        ctypes.CDLL(str(args.previous.resolve())) if args.previous else None, args.repeats)
