"""Periodic force constants, adiabatic electron–phonon response and gap shifts.

Runs locally with PySCF. JSON on stdin and stdout. See docs/vibronic.md.
"""
import contextlib
import itertools
import json
import math
import os
from pathlib import Path
import runpy
import sys
import time

# Only resolve the sibling implementation. The input never contains a path.
_bands = runpy.run_path(str(Path(__file__).with_name("bands.py")))
HA = _bands["HA_EV"]
BOHR = _bands["BOHR_A"]
check = _bands["require"]
DEFAULTS = dict(kind="vibronic", repeat=[1, 1, 1], stepA=.01, temperaturesK=[0, 100, 200, 300, 500],
                maxSeconds=1800, forceConstantsOnly=False)


def _number(x, lo, hi):
    return type(x) in (float, int) and lo <= x <= hi


def validate(spec):
    check(type(spec) is dict and spec.keys() <= set(DEFAULTS) | {"bands", "massesU", "isotopeMassesU", "fftMesh"},
          "Unknown vibronic option")
    p = {**DEFAULTS, **spec}
    check(p["kind"] == "vibronic", "Use kind=vibronic")
    b = p.get("bands")
    check(type(b) is dict, "Specify a periodic bands input")
    b = _bands["validate"]({"pdos": False, **b})
    check(not b["pdos"] and not b["path"] and b["integration"] == "fft",
          "Use FFTDF, pdos=false and path=[] for frozen phonons")
    check(b["xc"] in ("lda,vwn", "pbe") and (b["xc"] == "pbe") == (b["pseudo"] == "gth-pbe"),
          "Use LDA/GTH-PADE or PBE/GTH-PBE")
    check(b["cores"] <= 16 and b["memoryMB"] <= 16384, "Use at most 16 cores and 16384 MB per job")
    check(type(p["maxSeconds"]) is int and 1 <= p["maxSeconds"] <= 2**53-1, "Invalid total maxSeconds")
    check(type(p["forceConstantsOnly"]) is bool, "Use true or false for forceConstantsOnly")
    rep = p["repeat"]
    check(type(rep) is list and len(rep) == 3 and all(type(i) is int and 1 <= i <= 8 for i in rep),
          "Supply three positive repeat counts up to 8")
    n = len(b["atoms"])
    size = n * math.prod(rep)
    check(2 <= size <= 32 and size * math.prod(b["mesh"]) <= 192,
          "Use 2–32 supercell atoms and at most 192 atom × k pairs")
    for key in ["massesU"] + (["isotopeMassesU"] if "isotopeMassesU" in p else []):
        v = p.get(key)
        check(type(v) is list and len(v) == n and all(_number(m, .5, 400) for m in v),
              "Supply a positive mass in u for each primitive-cell site")
    check(_number(p["stepA"], .001, .04), "Use stepA from 0.001 to 0.04 Å")
    if "fftMesh" in p:
        mesh = p["fftMesh"]
        check(type(mesh) is list and len(mesh) == 3 and all(
            type(i) is int and 15 <= i <= 255 and i % 2 == 1 for i in mesh),
              "Use three odd FFT mesh sizes in [15,255]")
    temps = p["temperaturesK"]
    check(type(temps) is list and 1 <= len(temps) <= 128 and all(_number(t, 0, 5000) for t in temps)
          and sorted(set(temps)) == temps, "Use 1–128 increasing temperatures in [0,5000] K")
    return {**p, "bands": b}


def _supercell(p):
    import numpy as np
    b = p["bands"]
    cells = np.array(list(itertools.product(*map(range, p["repeat"]))))
    xyz = np.array([[a[k] for k in "xyz"] for a in b["atoms"]], dtype=float)
    a = np.array(b["cell"], dtype=float)
    lattice = np.diag(p["repeat"]) @ a
    # Short lattice vectors amplify the cost of the real-space image sums.
    check(np.linalg.svd(lattice, compute_uv=False).min() >= 1.5, "Use a less skewed or larger supercell")
    coords = np.vstack([xyz + r @ a for r in cells])
    labels = [atom["el"] for atom in b["atoms"]] * len(cells)
    return cells, coords, labels, lattice


class _Runner:
    def __init__(self, p, labels, lattice, start):
        self.p, self.b = p, p["bands"]
        self.labels, self.lattice = labels, lattice
        self.end = start + p["maxSeconds"]
        self.count = self.cycles = 0
        self.base = None
        self.cache = {}

    def __call__(self, coords, forces=False):
        import numpy as np
        from pyscf.pbc import gto, dft
        b = self.b
        stop = min(self.end, time.perf_counter() + b["maxSeconds"])

        def deadline(*_):
            if time.perf_counter() >= stop:
                raise TimeoutError("Frozen phonon SCF or study exceeded its time budget")

        deadline()
        c = gto.M(atom=list(zip(self.labels, coords.tolist())), a=self.lattice,
                  unit="Angstrom", basis=b["basis"], pseudo=b["pseudo"], precision=b["precision"],
                  verbose=0, max_memory=b["memoryMB"])
        native = c.mesh.tolist()
        if "fftMesh" in self.p:
            c.mesh = np.array(self.p["fftMesh"])
        mesh = c.mesh.tolist()
        n = c.nao_nr()
        i = c.nelectron // 2
        check(c.nelectron % 2 == 0 and 0 < i < n, "Even valence count and virtual bands required")
        check(n <= 240 and math.prod(mesh) <= 8000000 and math.prod(mesh)*n*16 <= b["memoryMB"]*1024**2/2,
              "FFT grid or basis exceeds worker budget")
        ks = c.make_kpts(b["mesh"], wrap_around=True)
        mf = dft.KRKS(c, kpts=ks, xc=b["xc"])
        mf.max_cycle = b["maxCycles"]
        mf.conv_tol = 1e-10
        mf.callback = deadline
        mf.chkfile = None
        with _bands["_fixed_cell_ao"](c, b["memoryMB"]):
            e = float(mf.kernel(dm0=self.base["dm"] if self.base else None))
            deadline()
            check(mf.converged and math.isfinite(e), "A displaced SCF did not converge")
            if forces:
                g = np.asarray(mf.nuc_grad_method().kernel())
        self.count += 1
        self.cycles += int(mf.cycles)
        bands = np.asarray(mf.mo_energy) * HA
        check(bands.shape == (len(ks), n) and np.isfinite(bands).all(), "Invalid KS spectrum")
        v, w = bands[:, i-1], bands[:, i]
        top, bottom = int(np.argmax(v)), int(np.argmin(w))
        gap = float(w[bottom] - v[top])
        occ = np.asarray(mf.mo_occ)
        check(abs(occ.sum() - c.nelectron*len(ks)) < 1e-6, "Ambiguous occupations")
        # Sorted, isolated insulating edges are needed for the gap Taylor expansion.
        isolated = (gap > 1e-4 and (i == 1 or max(bands[:, i-2]) < max(v) - 1e-4)
                    and (i+1 == n or min(bands[:, i+1]) > min(w) + 1e-4))
        edges = [np.flatnonzero(abs(a-x) < 1e-5).tolist() for a,x in ((v,max(v)),(w,min(w)))]
        out = dict(energyHa=e, gap=gap, isolated=bool(isolated), edges=edges, v=v, c=w)
        if forces:
            check(g.shape == coords.shape and np.isfinite(g).all() and np.isrealobj(g),
                  "Invalid analytic PBC gradient")
            out["grad"] = g * (HA / BOHR)
        if self.base is None:
            out.update(dm=mf.make_rdm1(), coeff=np.asarray(mf.mo_coeff), cell=c, edge=i,
                       primary=[top, bottom], kpoints=c.get_scaled_kpts(ks).tolist(), fftMesh=mesh,
                       automaticFFT=native)
            self.base = out
        elif not forces:
            a = self.base
            overlap = gto.cell.intor_cross("int1e_ovlp", a["cell"], c, kpts=ks)
            out["matrix"], out["overlapMin"] = _matrix(a["coeff"], np.asarray(overlap),
                                                         np.asarray(mf.mo_coeff), bands, i)
        deadline()
        return out

    def mode_sample(self, coords, disp):
        # Uniform isotope scaling can leave normalized Cartesian displacements identical.
        key = tuple(disp.round(13).ravel())
        if key not in self.cache:
            self.cache[key] = self(coords+disp)
        return self.cache[key]


def _matrix(ref, cross, moved, energies, edge):
    """Project the nearby Hamiltonian into the fixed reference MO frame.

    Use the unitary polar factor of the inter-basis overlap. This cancels
    arbitrary phase choices and rotations within degenerate eigenspaces.
    """
    import numpy as np
    overlap = ref.conj().transpose(0, 2, 1) @ cross @ moved
    left, sigma, right = np.linalg.svd(overlap)
    u = (left @ right)[:, edge-1:edge+1, :]
    return (u * energies[:, None, :]) @ u.conj().transpose(0, 2, 1), float(sigma.min())


def _hessian(p, cells, coords, run):
    import numpy as np
    n = len(p["bands"]["atoms"])
    step = p["stepA"]
    raw = np.empty((n*3, len(coords)*3))
    for j in range(3*n):
        v = np.zeros_like(coords)
        v.ravel()[j] = step
        a, b = [run(coords + d, forces=True) for d in (v, -v)]
        raw[j] = ((a["grad"] - b["grad"]) / (2*step)).ravel()
    return _restore(raw, n, p["repeat"], cells)


def _restore(raw, n, repeat, cells):
    # Equivalent sites in different primitive copies give cyclic permutations.
    import numpy as np
    shifted = raw.reshape(3*n, len(cells), 3*n)
    blocks = [shifted[:, np.ravel_multi_index(((cells-r) % repeat).T, repeat), :].reshape(raw.shape)
              for r in cells]
    h = np.vstack(blocks)
    sym = (h + h.T) * .5
    translation = np.tile(np.eye(3), (len(cells)*n, 1))
    proj = np.eye(len(h)) - translation @ translation.T / (len(cells)*n)
    fixed = proj @ sym @ proj
    fixed = (fixed + fixed.T) * .5
    info = dict(asymmetryEVPerA2=float(abs(h-h.T).max()),
                rawSumRuleEVPerA2=float(abs(h@translation).max()),
                correctionNormFraction=float(np.linalg.norm(h-fixed)/max(np.linalg.norm(h), 1e-20)),
                sumRuleEVPerA2=float(abs(fixed@translation).max()))
    return fixed, info


def _phonon_input(p, cells, h):
    # Symmetric pair splitting at even half-box offsets preserves all sampled q.
    import numpy as np
    b, rep = p["bands"], p["repeat"]
    n = len(b["atoms"])
    blocks = []
    for m,r in enumerate(cells):
        shifts = [(-int(a), int(a)) if 2*a == L else (int(a if 2*a < L else a-L),)
                  for a,L in zip(r,rep)]
        images = list(itertools.product(*shifts))
        for i,j in itertools.product(range(n),repeat=2):
            k = 3*(n*m+j)
            val = h[3*i:3*i+3,k:k+3] / len(images)
            for image in images:
                blocks.append([i+1,j+1,list(image),val.tolist()])
    frac = np.array([[a[k] for k in "xyz"] for a in b["atoms"]]) @ np.linalg.inv(b["cell"])
    path = [(r/rep).tolist() for r in cells]
    out = dict(atoms=[a["el"] for a in b["atoms"]], massesU=p["massesU"],
               latticeA=b["cell"], fractional=frac.tolist(), forceConstants=blocks,
               intervals=1, path=path)
    if "isotopeMassesU" in p:
        out["isotopeMassesU"] = p["isotopeMassesU"]
    return out


def _modes(h, masses):
    import numpy as np
    from scipy.constants import atomic_mass, elementary_charge
    root = np.sqrt(np.repeat(masses, 3))
    t = root[:,None] * np.tile(np.eye(3), (len(masses), 1))
    internal = np.linalg.qr(t, mode="complete")[0][:,3:]
    coord = internal / root[:,None]
    values, vectors = np.linalg.eigh(coord.T @ h @ coord)
    factor = math.sqrt(elementary_charge / (1e-20 * atomic_mass)) / (2*math.pi*1e12)
    return np.sign(values) * np.sqrt(abs(values)) * factor, coord @ vectors


def _variance(frequency, temperature):
    from scipy.constants import hbar, k, atomic_mass
    omega = 2 * math.pi * 1e12 * frequency
    zero = hbar / (2*omega*atomic_mass) * 1e20
    return zero if not temperature else zero / math.tanh(hbar*omega/(2*k*temperature))


def _curve(modes, temperatures, static):
    out = []
    for t in temperatures:
        shift = math.fsum(.5*m["gapCurvature"]*_variance(m["frequencyTHz"], t) for m in modes)
        out.append(dict(temperatureK=t, gapEV=static+shift, shiftMeV=1000*shift))
    return out


def _response(p, run, coords, freq, vectors, common):
    import numpy as np
    a = run.base
    warnings = []
    blockers = list(common)
    modes = []
    for i, f in enumerate(freq):
        axis = vectors[:,i].reshape(coords.shape)
        item = dict(index=i+1, frequencyTHz=float(f), direction=axis.tolist())
        modes.append(item)
        if f <= .1:
            blockers.append("Unstable or unresolved modes at or below 0.1 THz")
            continue
        if p["forceConstantsOnly"] or not a["isolated"] or common:
            continue
        dq = p["stepA"] / np.linalg.norm(axis, axis=1).max()
        plus, minus = [run.mode_sample(coords, axis*x) for x in (dq,-dq)]
        item.update(stepQ=float(dq), gapPlusEV=plus["gap"], gapMinusEV=minus["gap"])
        if any(not x["isolated"] or x["edges"] != a["edges"] for x in (plus, minus)):
            blockers.append("Band edge switched, closed or became degenerate")
            item["status"] = "unresolved edges"
            continue
        item["minimumSingularValue"] = min(plus["overlapMin"], minus["overlapMin"])
        if item["minimumSingularValue"] < .8:
            blockers.append("Poor overlap between displaced and original orbital spaces")
            item["status"] = "unresolved orbital transport"
            continue
        z = _variance(f, 0)
        sigma = math.sqrt(z)
        slope = (plus["gap"] - minus["gap"]) / (2*dq)
        curvature = (plus["gap"] + minus["gap"] - 2*a["gap"]) / dq**2
        g = (plus["matrix"] - minus["matrix"]) * (1000*sigma / (2*dq))
        item.update(gapSlope=float(slope), gapCurvature=float(curvature),
                    gapCouplingMeV=float(1000*sigma*slope), zeroPointShiftMeV=float(500*z*curvature),
                    gRealMeV=g.real.tolist(), gImagMeV=g.imag.tolist(),
                    maxZeroPointRmsA=float(np.linalg.norm(axis,axis=1).max()*sigma))
        if sigma > 4*dq:
            warnings.append("Zero-point amplitudes exceed four displacement steps. Test larger steps and anharmonicity.")
    blocked = sorted(set(blockers))
    curve = [] if blocked else _curve(modes, p["temperaturesK"], a["gap"])
    zero = None if blocked else _curve(modes,[0],a["gap"])[0]["shiftMeV"]
    if any(pt["gapEV"] <= 0 for pt in curve):
        blocked.append("Quadratic extrapolation closes the gap")
        curve, zero = [], None
    return dict(modes=modes, curve=curve, zeroPointShiftMeV=zero, withheld=blocked,
                warnings=sorted(set(warnings)))


def calculate(job):
    started = time.perf_counter()
    p = validate(job)
    import numpy as np
    import pyscf
    from pyscf import lib
    cells, coords, labels, lattice = _supercell(p)
    b = p["bands"]
    warnings = [
        "Harmonic adiabatic frozen phonons. Only supercell-commensurate phonons and sampled KS edges.",
        "Check electronic mesh, supercell, displacement, FFT, basis and structure convergence before use."
    ]
    if len(cells) == 1:
        warnings.append("Primitive-cell Γ phonons only. A single cell cannot determine dispersion.")
    if min(b["mesh"]) == 1:
        warnings.append("Electronic Γ-only sampling along at least one axis may miss band extrema.")
    run = _Runner(p, labels, lattice, started)
    with lib.with_omp_threads(b["cores"]):
        base = run(coords, forces=True)
        if base["fftMesh"] != base["automaticFFT"]:
            warnings.append("Explicit FFT mesh differs from the PySCF estimate. Converge energy and force derivatives.")
        h, diag = _hessian(p, cells, coords, run)
        force = float(np.linalg.norm(base["grad"], axis=1).max())
        blocked = []
        if p["forceConstantsOnly"]:
            blocked.append("Force constants only requested")
        if not base["isolated"]:
            blocked.append("Reference band edges are metallic or degenerate")
        if force > .05:
            blocked.append("Residual forces above 0.05 eV/Å. Relax the structure first.")
        if diag["correctionNormFraction"] > .03:
            blocked.append("Force-constant correction exceeds 3%. Refine numerical settings.")
        freqs, directions = _modes(h, p["massesU"]*len(cells))
        first = _response(p, run, coords, freqs, directions, blocked)
        alt = None
        shifts = []
        if "isotopeMassesU" in p:
            ratios = np.array(p["isotopeMassesU"]) / p["massesU"]
            if np.allclose(ratios, ratios[0], rtol=1e-12, atol=0.):
                scale = math.sqrt(ratios[0])
                f2, v2 = freqs/scale, directions/scale
            else:
                f2, v2 = _modes(h, p["isotopeMassesU"]*len(cells))
            alt = _response(p, run, coords, f2, v2, blocked)
            shifts = [dict(temperatureK=a["temperatureK"], deltaMeV=c["shiftMeV"]-a["shiftMeV"])
                      for a,c in zip(first["curve"],alt["curve"])]
            warnings.extend(alt["warnings"])
            warnings.extend("Isotope result withheld. "+x for x in alt["withheld"])
        warnings.extend(first.pop("warnings"))
        warnings.extend("Gap result withheld. "+x for x in first["withheld"])
        out = dict(kind="vibronic", format="aether.vibronic.v1", engine="PySCF "+pyscf.__version__,
                   settings=p, calculations=run.count, cycles=run.cycles,
                   supercellAtoms=len(coords), phononInput=_phonon_input(p, cells, h),
                   diagnostics=diag, fftMesh=base["fftMesh"], automaticFFT=base["automaticFFT"],
                   maxForceEVPerA=force, forcesEVPerA=(-base["grad"]).tolist(),
                   staticEnergyHa=base["energyHa"], staticGapEV=max(0.,base["gap"]),
                   signedGapEV=base["gap"], kpoints=base["kpoints"], edgeIndices=base["primary"],
                   isotope=alt, isotopeShift=shifts, warnings=list(dict.fromkeys(warnings)),
                   elapsedSeconds=time.perf_counter()-started, **first)
        json.dumps(out, allow_nan=False)
        return out


if __name__ == "__main__":
    try:
        raw = sys.stdin.buffer.read(131073)
        check(len(raw) <= 131072, "Input exceeds 128 KiB")
        spec = validate(json.loads(raw.decode("utf-8-sig")))
        for key in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
            os.environ[key] = str(spec["bands"]["cores"])
        with contextlib.redirect_stdout(sys.stderr):
            result = calculate(spec)
        print(json.dumps(result, allow_nan=False, separators=(",",":")))
    except Exception as exc:
        print(str(exc), file=sys.stderr)
        print(json.dumps({"error": str(exc)}))
        sys.exit(1)

