"""Single-thread molecular SCF timing and memory checks.

python tests/scf_speed_99.py --repeats 6
"""
import argparse
import gc
import json
import os
from pathlib import Path
import statistics
import sys
import time
import tracemalloc
from unittest.mock import patch

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "OMP_THREAD_LIMIT", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pyscf
from pyscf import gto, lib, scf
import scipy

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bridge"))
import aether_scf as solver

CASES = {
    "H2O": ("O 0 0 0; H 0 .756 .586; H 0 -.756 .586", "cc-pvdz", 0),
    "NO": ("N 0 0 0; O 0 0 1.15", "cc-pvdz", 1),
    "O2": ("O 0 0 0; O 0 0 1.21", "cc-pvdz", 2),
    "N2": ("N 0 0 0; N 0 0 1.098", "cc-pvdz", 0)
}


def verify(ok, reason):
    if not ok:
        raise ValueError(reason)


def reference_pair_map(mf, spin):
    """Recreate the previous full-map path using the dense response helper."""
    n = mf.mol.nao_nr()
    if mf._eri is None:
        mf._eri = mf.mol.intor("int2e", aosym="s8")
    charge, magnetic = solver._pair_maps(mf._eri, n, spin)
    i, j = np.tril_indices(n)
    weights = np.where(i == j, 1., 2.)
    lookup = lib.square_mat_in_trilu_indices(n)

    def apply(mol, dm, *args, **kwargs):
        if not spin:
            return (charge @ (weights * dm[i, j]))[lookup]
        if dm.ndim == 2:
            shared = (charge @ (weights * dm[i, j]))[lookup]
            return np.stack((shared, shared))
        a, b = dm[:, i, j]
        v = charge @ (weights * (a+b))
        k = magnetic @ (weights * (a-b))
        return np.stack((v-k, v+k))[:, lookup]
    apply.pair_matrix_bytes = charge.nbytes + (magnetic.nbytes if spin else 0)
    return apply


def check_maps():
    rng = np.random.default_rng(42)
    for n in (1, 2, 5, 14, 21, 33):
        p = n*(n+1)//2
        eri = rng.normal(size=p*(p+1)//2)
        eri.setflags(write=False)
        i, j = np.tril_indices(n)
        layout = (i, j, lib.square_mat_in_trilu_indices(n))
        for spin in (False, True):
            ref = solver._pair_maps(eri, n, spin)
            compact = solver._pair_maps(eri, n, spin, layout)
            for full, packed in zip(ref, compact):
                if full is not None:
                    np.testing.assert_array_equal(packed, full[np.tril_indices(p)])
    mf = molecule("H2O")
    mf.max_memory = 5
    verify(solver.packed_rhf(mf) is not None, "Compact path must fit this memory budget")
    mf.max_memory = .01
    verify(solver.packed_rhf(mf) is None, "Direct SCF fallback must remain available")


def molecule(name):
    xyz, basis, spin = CASES[name]
    mol = gto.M(atom=xyz, basis=basis, unit="Angstrom", spin=spin, verbose=0, max_memory=1024)
    mf = scf.UHF(mol) if spin else scf.RHF(mol)
    mf.chkfile = None
    mf.max_cycle = 100
    mf.conv_tol = 1.e-11
    return mf


def solve(name, factory):
    mf = molecule(name)
    with patch.object(solver, "_packed_hf", factory):
        start = time.perf_counter()
        solved, _, report = solver.solve(mf, target="reference", cores=1)
        elapsed = time.perf_counter()-start
    verify(report["converged"] and report["packedPairs"], "SCF did not converge with the pair map")
    verify(report["trace"][-1]["verification"], "Unshifted verification skipped")
    return dict(seconds=elapsed, cycles=report["cycles"], energy=solved.e_tot, density=solved.make_rdm1(),
                spin=report["spinSquare"] or 0., warnings=report["warnings"], norm=report["trace"][-1]["gradient"])


def memory(mf, factory):
    # Measure after building the unmodified s8 tensor. NumPy's data
    # allocator is visible to tracemalloc. Native work areas may not be.
    gc.collect()
    tracemalloc.start()
    try:
        apply = factory(mf, bool(mf.mol.spin))
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    verify(peak >= apply.pair_matrix_bytes, "NumPy payload tracing is unavailable")
    return dict(mapBytes=apply.pair_matrix_bytes, tracedBuildPeakBytes=peak,
                eriAndMapBytes=mf._eri.nbytes+apply.pair_matrix_bytes)


def benchmark(name, repeats):
    paths = [("prior", reference_pair_map), ("compact", solver._packed_hf)]
    mf = molecule(name)
    mf._eri = mf.mol.intor("int2e", aosym="s8")
    data = {key: memory(mf, fn) for key, fn in paths}
    del mf
    # Untimed warm-up, then fresh molecules and integrals for every timed solve.
    for _, fn in paths:
        solve(name, fn)
    runs = {key: [] for key, _ in paths}
    for i in range(repeats):
        for key, fn in (paths[::-1] if i % 2 else paths):
            runs[key].append(solve(name, fn))
    for key, records in runs.items():
        timings = [x["seconds"] for x in records]
        data[key].update(seconds=timings, medianSeconds=statistics.median(timings),
                         cycles=[x["cycles"] for x in records])
    all_runs = runs["prior"] + runs["compact"]
    first = all_runs[0]
    def delta(key):
        return max(float(np.max(abs(x[key]-first[key]))) for x in all_runs)
    verify(all(x["warnings"] == first["warnings"] for x in all_runs), "State warnings changed")
    verify(delta("energy") < 1.e-10 and delta("spin") < 1.e-8 and delta("density") < 1.e-7,
           "Changed energy, spin or density")
    data.update(energyHa=first["energy"], warnings=first["warnings"], maxEnergyDifferenceHa=delta("energy"),
                maxDensityDifference=delta("density"), maxSpinSquaredDifference=delta("spin"),
                maxGradient=max(x["norm"] for x in all_runs),
                speedup=data["prior"]["medianSeconds"]/data["compact"]["medianSeconds"])
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=6)
    parser.add_argument("--systems", nargs="+", choices=list(CASES), default=list(CASES))
    args = parser.parse_args()
    verify(args.repeats > 0, "Positive repeats required")
    lib.num_threads(1)
    check_maps()
    print(json.dumps(dict(python=sys.version.split()[0], pyscf=pyscf.__version__,
                          numpy=np.__version__, scipy=scipy.__version__)), flush=True)
    for name in args.systems:
        print(json.dumps({name:benchmark(name, args.repeats)}, allow_nan=False), flush=True)
