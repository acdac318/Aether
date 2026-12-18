"""Learn a local geometry-to-density initial guess only from previous converged structures."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import runpy
import sys
import time

if __name__ == "__main__":
    os.environ["PYSCF_CONFIG_FILE"] = os.devnull
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[name] = "1"

import numpy as np
import pyscf
from pyscf import dft, gto, lib, scf

METHODS = ("RHF", "PBE", "PBE0", "B3LYP")
SEEDS = ("fresh", "previous", "ridge", "tanh", "kriging")
CLOCK = time.perf_counter


def need(ok, text):
    if not ok:
        raise ValueError(text)


def overlap_maps(s):
    eigen, u = np.linalg.eigh(s)
    need(eigen[0] > 1e-9, "Ill-conditioned AO overlap.")
    return (u * np.sqrt(eigen)) @ u.T, (u / np.sqrt(eigen)) @ u.T


def principal_cosine(a, b):
    return float(np.linalg.svd(a.T @ b, compute_uv=False)[-1])


class History:
    """Bounded, branch-local memory of occupied projectors in symmetric orthogonal AOs."""
    def __init__(self, mode):
        need(mode in SEEDS, "Unknown density initializer.")
        self.mode = mode
        self.entries = []

    def learn(self, xyz, occupied, gap):
        if gap < .01:
            self.entries.clear()
            return
        self.entries.append((xyz.copy(), occupied.copy()))
        self.entries = self.entries[-6:]

    def guess(self, xyz, inv):
        if self.mode == "fresh" or not self.entries:
            return None, "fresh"
        previous, occ = self.entries[-1]
        step = np.linalg.norm(xyz-previous, axis=1).max()
        if step > .12:
            self.entries.clear()
            return None, "reset-distance"
        proj, source = occ @ occ.T, "previous"
        if self.mode in ("ridge", "tanh", "kriging") and len(self.entries) >= 3:
            # The last projector is the intercept. Fit its increments in a low-rank
            # dual basis, so there is no (nAO^2 x nAO^2) regression matrix.
            path = np.array([x-previous for x, _ in self.entries[:-1]] + [xyz-previous])
            offsets = path.reshape(len(path), -1)
            x = offsets / max(.02, np.linalg.norm(offsets[:-1], axis=1).max())
            if self.mode == "tanh":
                rng = np.random.default_rng(535)
                w = rng.normal(size=(x.shape[1], 48)) * .45
                b = rng.normal(size=48) * .5
                features = np.hstack((x, (np.tanh(x @ w + b) - np.tanh(b)) / np.sqrt(48)))
                kernel = features @ features.T
            elif self.mode == "kriging":
                # Covariance of increments f(x)-f(0), centered at the last
                # accepted structure. No matrix bigger than the history length.
                # A length of two history radii avoids overfitting smooth scans.
                x = .5 * x
                sq = np.sum(x*x, axis=1)
                base = np.exp(-.5 * sq)
                dist = np.maximum(0., sq[:,None] + sq[None,:] - 2*x@x.T)
                kernel = np.exp(-.5 * dist) - base[:,None] - base[None,:] + 1
            else:
                kernel = (1 + x @ x.T)**2 - 1
            weights = np.linalg.solve(kernel[:-1,:-1] + np.eye(len(x)-1)*1e-6, kernel[:-1,-1])
            # Prediction variance is a trust heuristic, not an energy bound.
            variance = max(0., kernel[-1,-1] - weights @ kernel[:-1,-1])
            if self.mode == "kriging" and variance > .1:
                return 2 * inv @ proj @ inv, "previous"
            if np.linalg.norm(weights, 1) <= 6 and occ.shape[1] < len(proj):
                delta = sum(w*(c@c.T - proj) for w, (_, c) in zip(weights, self.entries[:-1]))
                eig, vec = np.linalg.eigh(proj+delta)
                n = occ.shape[1]
                updated = vec[:, -n:]
                if eig[-n] - eig[-n-1] > .5 and principal_cosine(updated, occ) > .95:
                    proj, source = updated @ updated.T, self.mode
        # Exactly recover the specified number of paired electrons at the new geometry.
        return 2 * inv @ proj @ inv, source


class FrameIntegrals:
    """Local to one immutable geometry on one rank. No orbitals or densities."""
    def __init__(self,mol):
        self.mol=mol
        self.maps=None
        self.eri=None


def solve(mol, xyz, history, method, grid, *, integrals=None, grid_cache=None):
    begin = CLOCK()
    if integrals is None:
        integrals=FrameIntegrals(mol)
    need(integrals.mol is mol, "Frame integral cache does not belong to this molecule.")
    if integrals.maps is None:
        integrals.maps=overlap_maps(mol.intor_symmetric("int1e_ovlp"))
    root, inv = integrals.maps
    dm, source = history.guess(xyz, inv)
    guess_seconds = CLOCK() - begin
    cycles = 0
    grid_hits = 0
    for attempt in range(2):
        mf = scf.RHF(mol) if method == "RHF" else dft.RKS(mol)
        mf._eri = integrals.eri
        cache = None
        if method != "RHF":
            mf.xc, mf.grids.level = method, grid
            # Grid pruning can depend on the initial density. Reuse tiles
            # within each solve, never across guesses or a fresh retry.
            if grid_cache is not None:
                cache=grid_cache(mf)
                original_ni=mf._numint
                mf._numint=cache.ni
        mf.chkfile = None
        mf.max_cycle = 80
        mf.conv_tol, mf.conv_tol_grad = 1e-10, 1e-6
        try:
            energy = mf.kernel(dm0=dm)
        except (np.linalg.LinAlgError, FloatingPointError):
            if dm is None:
                raise
            energy = np.nan
        finally:
            if cache is not None:
                grid_hits+=cache.hits
                mf._numint=original_ni
                cache.cache=None
                cache.ni.__dict__.pop('block_loop',None)
        # Preserve direct-SCF routing when the backend chose not to store ERIs.
        integrals.eri=mf._eri
        cycles += int(getattr(mf, "cycles", 0))
        ok = mf.converged and np.isfinite(energy)
        if ok:
            n = mol.nelectron//2
            coeff = mf.mo_coeff[:, :n]
            occ = root @ coeff
            gap = float(mf.mo_energy[n]-mf.mo_energy[n-1])
            check = float(np.linalg.norm(occ.T @ occ-np.eye(n)))
            ok = check <= 1e-7 and np.isfinite(gap)
            if ok and dm is not None:
                alignment = principal_cosine(occ, history.entries[-1][1])
                ok = alignment >= .90 and gap >= .01
        if ok:
            break
        need(dm is not None, "Fresh SCF did not converge to a finite orthogonal solution.")
        history.entries.clear()
        source += "-retry-fresh"
        dm = None
    need(ok, "SCF failed after retry.")
    history.learn(xyz, occ, gap)
    return dict(seed=source, energyHa=float(energy), gapHa=gap, cycles=cycles, reusedGridPasses=grid_hits,
                orthogonalityError=check, guessSeconds=guess_seconds, seconds=CLOCK()-begin), occ, mf


def gpu_check(mf):
    """Time one density-grid kernel separately. It never feeds back into the reference."""
    need(hasattr(mf, "grids"), "OpenCL density validation requires RKS.")
    Predictor = runpy.run_path(str(Path(__file__).with_name("opencl_seed.py")))["Predictor"]
    coords, weights = mf.grids.coords, mf.grids.weights
    need(len(coords)*mf.mol.nao*8 <= 128*1024**2, "GPU check exceeds the 128 MiB AO budget.")
    ao = dft.numint.eval_ao(mf.mol, coords)
    occ = mf.mo_coeff[:, mf.mo_occ > 0]
    def cpu():
        x = ao @ occ
        return 2*np.einsum("pi,pi->p",x,x)
    start = CLOCK()
    predictor = Predictor(ao[None], np.ones(1), occ.shape[1])
    try:
        setup = CLOCK()-start
        cpu()
        predictor.evaluate(occ[None])
        times = [[], []]
        for i in range(8):
            for device in (i%2, 1-i%2):
                start = CLOCK()
                if device:
                    test = predictor.evaluate(occ[None])
                else:
                    ref = cpu()
                times[device].append(CLOCK()-start)
        diff = float(np.linalg.norm(test-ref)/np.linalg.norm(ref))
        count = float(abs(weights @ (test-ref)))
        return dict(device=predictor.name, gridPoints=len(coords), setupSeconds=setup,
                    cpu64Seconds=float(np.median(times[0])), opencl32Seconds=float(np.median(times[1])),
                    samplesPerDevice=8, relativeDensityError=diff, integratedDeltaElectrons=count,
                    passed=bool(diff<1e-5 and count<1e-4))
    finally:
        predictor.close()


def scan(molecule, frames, method="PBE", grid=1, mode="ridge", audit=False, opencl=False, *, comm=None):
    """Frames contain Cartesian coordinates in angstrom in the original atom order."""
    need(method in METHODS and mode in SEEDS, "Invalid method or seed.")
    need(type(grid) is int and 0 <= grid <= 4 and type(audit) is bool and type(opencl) is bool,
         "Invalid grid, audit or opencl option.")
    frames = np.asarray(frames, dtype=float)
    need(frames.ndim == 3 and frames.shape[1:] == (len(molecule.xyz), 3) and 1 <= len(frames) <= 128
         and np.isfinite(frames).all() and np.abs(frames).max()<10000, "Invalid Cartesian frames.")
    base = molecule.build(1)
    need(0 < base.nelectron//2 < base.nao, "Require a closed shell with virtual orbitals.")
    modes = list(dict.fromkeys([mode, "fresh", "previous"])) if audit else [mode]
    if comm is not None:
        need(audit and not opencl and 1 <= comm.size <= len(modes),
             "MPI requires a CPU audit and at most one rank per distinct strategy.")
    histories = {name:History(name) for name in modes}
    grid_cache=(runpy.run_path(str(Path(__file__).with_name('aether_scf.py')))['GridCache']
                if method!='RHF' else None)
    rows, agreed = [], True
    for i, frame in enumerate(frames):
        need(all(np.linalg.norm(a-b)>.05 for j,a in enumerate(frame) for b in frame[:j]), "Atoms overlap.")
        row = dict(index=i, runs={})
        occs = {}
        mol = base.set_geom_(frame, unit="Angstrom", inplace=False)
        integrals = FrameIntegrals(mol)
        # Alternate execution order to avoid giving the same solver warm caches each time.
        offset = i % len(modes)
        for key in modes[offset:]+modes[:offset]:
            # Keep each history on its owner. No point may continue until all
            # occupied projectors at this geometry have been cross-checked.
            if comm is not None and modes.index(key) % comm.size != comm.rank:
                continue
            result, occ, solver = solve(mol, frame-frame.mean(0), histories[key], method, grid,
                                         integrals=integrals, grid_cache=grid_cache)
            row["runs"][key], occs[key] = result, occ
            if opencl and i==len(frames)-1 and key == mode:
                last = solver
            del solver
        del integrals
        if comm is not None:
            parts = comm.allgather((row["runs"], occs))
            for runs, spaces in parts:
                row["runs"].update(runs)
                occs.update(spaces)
            for key, occ in occs.items():
                projector = np.asarray(occ @ occ.T, dtype="<f8")
                row["runs"][key]["projectorSHA256"] = hashlib.sha256(projector.tobytes()).hexdigest()
        if audit:
            for key, result in row["runs"].items():
                delta = result["energyHa"] - row["runs"]["fresh"]["energyHa"]
                align = principal_cosine(occs[key], occs["fresh"])
                match = bool(abs(delta) <= 1e-8 and align >= .999999)
                result.update(deltaHa=delta, minOccupiedCosine=align, matchesFresh=match)
                if not match:
                    agreed = False
                    histories[key].entries.clear()
        rows.append(row)
    summary = {k:{name:sum(r["runs"][k][name] for r in rows) for name in ("cycles","seconds","guessSeconds")}
               for k in modes}
    gpu = gpu_check(last) if opencl else None
    if gpu and not gpu["passed"]:
        agreed = False
    return dict(kind="predictiveSCF", status=("verified" if audit else "converged") if agreed else "unresolved",
                method=method, grid=grid if method!="RHF" else None, mode=mode, ao=base.nao, rows=rows,
                pyscf=pyscf.__version__, orbitals=base.nelectron//2, opencl=gpu, summary=summary,
                protocol=dict(convTolHa=1e-10,gradTol=1e-6,history=6,trustAngstrom=.12,gapFloorHa=.01),
                molecule=molecule.input, frames=frames.tolist())


def calculate(job, *, comm=None):
    need(type(job) is dict and job.get("kind") == "predictiveSCF" and
         not set(job)-{"kind","molecule","frames","scan","method","grid","mode","audit","opencl"},
         "Use a predictiveSCF job.")
    need(("frames" in job) != ("scan" in job), "Specify either frames or a scan.")
    Molecule = runpy.run_path(str(Path(__file__).with_name("electronic.py")))["Molecule"]
    m = Molecule(**job["molecule"])
    frames = job.get("frames")
    if "scan" in job:
        spec = job["scan"]
        need(type(spec) is dict and set(spec)=={"atom","axis","offsetsAngstrom"} and
             type(spec["atom"]) is int and 1<=spec["atom"]<=len(m.xyz) and
             spec["axis"] in ("x","y","z") and 1<=len(spec["offsetsAngstrom"])<=128,
             "Provide a one-based atom number, x/y/z axis and 1–128 offsets.")
        frames = np.repeat(np.array([p for _,p in m.xyz],float)[None],len(spec["offsetsAngstrom"]),axis=0)
        frames[:,spec["atom"]-1,"xyz".index(spec["axis"])] += np.asarray(spec["offsetsAngstrom"],float)
    return scan(m,frames,comm=comm,**{k:job[k] for k in ("method","grid","mode","audit","opencl") if k in job})


if __name__ == "__main__":
    lib.num_threads(1)
    try:
        raw = sys.stdin.buffer.read(2**20+1)
        need(len(raw)<=2**20,"Input exceeds 1 MiB.")
        out = calculate(json.loads(raw.decode("utf-8-sig")))
        out["inputSHA256"] = hashlib.sha256(raw).hexdigest()
        print(json.dumps(out,allow_nan=False))
        sys.exit(int(out["status"]=="unresolved"))
    except Exception as exc:
        print(json.dumps(dict(status="error",error=str(exc))))
        sys.exit(2)
