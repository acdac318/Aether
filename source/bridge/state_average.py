"""Local singlet state-averaged CASSCF and consecutive wavefunction overlaps."""
import argparse
import contextlib
import json
import math
from pathlib import Path
import sys
import runpy

cas=runpy.run_path(str(Path(__file__).with_name("cas_resources.py")))

ELEMENTS = "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar".split()
BASES = ("sto-3g", "6-31g", "6-31g**", "cc-pvdz", "def2-svp")
DEFAULTS = dict(format="aether.state-average.v1", charge=0, multiplicity=1,
                basis="sto-3g", weights=[.5, .5], activeElectrons=2,
                activeOrbitals=2, orbitals=None, cores=1, memoryMB=1024,
                maxCycle=80, minOverlapSquared=.5, minMargin=.1)


def check(condition, message):
    if not condition:
        raise ValueError(message)


def number(x, lo, hi):
    return type(x) in (float, int) and lo <= x <= hi


def validate(spec):
    check(isinstance(spec, dict) and spec.keys() <= DEFAULTS.keys() | {"frames"}, "Unknown field")
    job = {**DEFAULTS, **spec}
    check(job["format"] == DEFAULTS["format"] and job["basis"] in BASES, "Check format and basis")
    for name, lo, hi in (("charge", -32, 32), ("multiplicity", 1, 1), ("activeElectrons", 2, 2**53-1),
                         ("activeOrbitals", 2, 2**53-1), ("cores", 1, 32), ("memoryMB", 512, 32768),
                         ("maxCycle", 5, 300)):
        check(type(job[name]) is int and lo <= job[name] <= hi, "Invalid " + name)
    check(number(job["minOverlapSquared"], 0, 1) and number(job["minMargin"], 0, 1),
          "Invalid tracking threshold")
    w = cas["weights"](job["weights"])
    n, e = job["activeOrbitals"], job["activeElectrons"]
    cas["estimate"](n,e,0,job["memoryMB"],roots=len(w),mode="casscf")
    ids = job["orbitals"]
    if ids is not None:
        check(isinstance(ids, list) and len(ids) == n and all(type(i) is int and i > 0 for i in ids)
              and len(set(ids)) == n, "Use distinct one-based RHF orbital numbers")
    frames = job.get("frames")
    check(isinstance(frames, list) and 1 <= len(frames) <= 32, "Expected 1–32 frames")
    labels = None
    for f in frames:
        check(isinstance(f, dict) and set(f) == {"atoms"} and isinstance(f["atoms"], list)
              and 1 <= len(f["atoms"]) <= 24, "Each frame requires 1–24 atoms")
        xyz, elements = [], []
        for a in f["atoms"]:
            check(isinstance(a, dict) and set(a) == {"el", "x", "y", "z"} and a["el"] in ELEMENTS,
                  "Use H–Ar with x,y,z in angstrom")
            p = [a[d] for d in "xyz"]
            check(all(number(x, -10000, 10000) for x in p) and all(math.dist(p, q) >= .15 for q in xyz),
                  "Invalid geometry")
            xyz.append(p)
            elements.append(a["el"])
        check(labels is None or labels == elements, "Keep the same atom order in every frame")
        labels = elements
    electrons = sum(ELEMENTS.index(el)+1 for el in labels)-job["charge"]
    check(electrons % 2 == 0 and electrons >= e, "Use an even electron count covering the active space")
    return job


def determinant_overlaps(cross_mo, ncore, ncas, nalpha):
    """Brute-force minors in PySCF string order. Include inactive spin orbitals."""
    import numpy as np
    from pyscf.fci import cistring
    occ = cistring.gen_occslst(range(ncas), nalpha) + ncore
    rows = np.concatenate((np.tile(np.arange(ncore), (len(occ), 1)), occ), axis=1)
    return np.array([[np.linalg.det(cross_mo[np.ix_(a, b)]) for b in rows] for a in rows])


def _ci_overlaps(previous, current, d):
    """Contract real singlet states, keeping only one transported root at a time."""
    import numpy as np
    result = np.empty((len(previous), len(current)), dtype=np.result_type(d, previous[0], current[0]))
    for j, b in enumerate(current):
        # The two spin bases coincide. Both products depend only on the ket.
        transported = d @ b @ d.T
        for i, a in enumerate(previous):
            # Preserve the reduction order and sign of each original overlap.
            result[i, j] = np.sum(a * transported)
        del transported
    return result


def overlaps(previous, current):
    """Signed many-electron overlaps in the input Cartesian frame."""
    import numpy as np
    from pyscf import gto
    ao = gto.intor_cross("int1e_ovlp", previous["mol"], current["mol"])
    mo = previous["coeff"].T @ ao @ current["coeff"]
    d = determinant_overlaps(mo, current["ncore"], current["ncas"], current["nalpha"])
    matrix = _ci_overlaps(previous["ci"], current["ci"], d)
    check(np.isfinite(matrix).all() and np.linalg.norm(matrix, 2) <= 1+1e-6, "Invalid CI overlap")
    return matrix


def assign(matrix, threshold=.5, margin=.1):
    """One-to-one pairing. A strong match has separated competitors in both directions."""
    import numpy as np
    from scipy.optimize import linear_sum_assignment
    p = np.asarray(matrix, dtype=float)**2
    check(p.ndim == 2 and 2 <= p.shape[0] == p.shape[1] and np.isfinite(p).all(), "Invalid overlaps")
    rows, cols = linear_sum_assignment(-p)
    pairs = []
    for i, j in zip(rows, cols):
        score = float(p[i, j])
        separation = score-float(max(np.max(np.delete(p[i], j)), np.max(np.delete(p[:, j], i))))
        pairs.append(dict(previousRoot=int(i)+1, root=int(j)+1, overlapSquared=score,
                          margin=separation, reliable=bool(score >= threshold and separation >= margin and separation > 1e-12)))
    return pairs


def solve(job, frame):
    import numpy as np
    from pyscf import fci, gto, mcscf, scf
    atoms = [(a["el"], (a["x"], a["y"], a["z"])) for a in frame["atoms"]]
    mol = gto.M(atom=atoms, unit="Angstrom", charge=job["charge"], spin=0, basis=job["basis"],
                max_memory=job["memoryMB"], verbose=0)
    n, e = job["activeOrbitals"], job["activeElectrons"]
    nc = (mol.nelectron-e)//2
    check(nc+n <= mol.nao_nr(), "Not enough basis functions for this CAS")
    resources=cas["estimate"](n,e,0,mol.max_memory,roots=len(job["weights"]),mode="casscf",nao=mol.nao_nr())
    ids = job["orbitals"] or list(range(nc+1, nc+n+1))
    check(max(ids) <= mol.nao_nr(), "Active MO exceeds the AO dimension")
    mf = scf.RHF(mol)
    mf.chkfile = None
    mf.conv_tol = 1e-11
    mf.max_cycle = job["maxCycle"]
    with cas["surface_reference"](mf) as dm:
        mf.kernel(dm0=dm)
        check(mf.converged and np.isfinite(mf.e_tot), "RHF did not converge")
        mc = mcscf.CASSCF(mf, n, e)
        mc.fcisolver = fci.direct_spin0.FCI(mol)
        mc = mc.state_average_(job["weights"])
        mc.conv_tol = 1e-9
        mc.max_cycle_macro = job["maxCycle"]
        mc.fcisolver.conv_tol = 1e-11
        mc.chkfile = None
        mc.kernel(mc.sort_mo(ids, base=1))
        check(mc.converged, "SA-CASSCF did not converge")
    energies = np.asarray(mc.e_states)
    check(energies.shape == (len(job["weights"]),) and np.isfinite(energies).all()
          and np.all(np.diff(energies) >= -1e-8), "Missing or disordered roots")
    check(abs(float(energies @ job["weights"])-mc.e_tot) < 1e-7, "State average mismatch")
    roots = []
    for j, vector in enumerate(mc.ci):
        spin = float(fci.spin_op.spin_square0(vector, n, mc.nelecas)[0])
        check(abs(spin) < 1e-5, "Non-singlet root. Choose a different active space or root count")
        dm = fci.direct_spin1.make_rdm1(vector, n, mc.nelecas)
        occ = np.linalg.eigvalsh(dm)[::-1]
        check(abs(float(sum(occ))-e) < 1e-6, "Occupation sum mismatch")
        roots.append(dict(root=j+1, energy=float(energies[j]), weight=job["weights"][j],
                          spinSquared=spin, gapHa=float(energies[j]-energies[0]),
                          activeNaturalOccupations=occ.tolist()))
    ci = np.asarray(mc.ci)
    dimension = math.comb(n, e//2)
    check(ci.shape == (len(energies), dimension, dimension) and np.isrealobj(ci) and
          np.max(abs(np.einsum("iab,jab->ij", ci, ci)-np.eye(len(ci)))) < 1e-6, "Invalid CI roots")
    state = dict(mol=mol, ncore=nc, ncas=n, nalpha=e//2, coeff=mc.mo_coeff[:, :nc+n], ci=ci)
    row = dict(resources=resources, rhfEnergy=float(mf.e_tot), energy=float(mc.e_tot), roots=roots, initialActiveMOs=ids,
               ncore=nc, converged=True, nearDegenerate=bool(np.min(np.diff(energies)) < 1e-5))
    return state, row


def compute(spec):
    job = validate(spec)
    import pyscf
    from pyscf import lib
    prev, rows = None, []
    with lib.with_omp_threads(job["cores"]):
        for index, frame in enumerate(job["frames"]):
            try:
                current, row = solve(job, frame)
            except Exception as exc:
                raise ValueError(f"Frame {index+1}: {exc}") from exc
            row["frame"] = index+1
            if prev is None:
                for root in row["roots"]:
                    root.update(track=root["root"], reliable=not row["nearDegenerate"])
            else:
                matrix = overlaps(prev, current)
                row["overlapFromPrevious"] = matrix.tolist()
                for link in assign(matrix, job["minOverlapSquared"], job["minMargin"]):
                    old = rows[-1]["roots"][link["previousRoot"]-1]
                    new = row["roots"][link["root"]-1]
                    trusted = link["reliable"] and old["reliable"] and not row["nearDegenerate"]
                    new.update(link)
                    new.update(track=old["track"], reliable=trusted, weightChanged=old["weight"] != new["weight"])
            prev = current
            rows.append(row)
    return dict(format="aether.state-average.result.v1", settings=job, pyscf=pyscf.__version__,
                method="SA-CASSCF", frames=rows, energyUnit="Ha",
                allTracksReliable=all(r["reliable"] for f in rows for r in f["roots"]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?", help="Job JSON or standard input")
    args = parser.parse_args()
    if args.input:
        check(args.input.is_file() and args.input.stat().st_size <= 1048576, "Use a JSON file up to 1 MiB")
        raw = args.input.read_bytes()
    else:
        raw = sys.stdin.buffer.read(1048577)
    check(len(raw) <= 1048576, "Input exceeds 1 MiB")
    with contextlib.redirect_stdout(sys.stderr):
        result = compute(json.loads(raw.decode("utf-8-sig")))
    print(json.dumps(result, allow_nan=False, ensure_ascii=True, separators=(",", ":")))


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(f"{type(error).__name__}: {error}", file=sys.stderr)
        raise SystemExit(1)
