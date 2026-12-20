"""Isolated Aether gradient evaluation. All lengths in Å outside electronic engines."""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from adaptive import digest, require, validate, atomic

BOHR = 0.529177210903


def coordinate(x, idx):
    import numpy as np
    d = np.zeros_like(x)
    q = 0.
    for i, sign in [(idx[0], 1)] + ([(idx[2], -1)] if len(idx)==3 else []):
        j = idx[1]
        v = x[i] - x[j]
        r = np.linalg.norm(v)
        require(r > .05, "Degenerate distance")
        d[i] += sign*v/r
        d[j] -= sign*v/r
        q += sign*r
    return q, d


def normal(x, p):
    import numpy as np
    q, d = coordinate(x, p["coordinate"])
    d[p.get("frozen", [])] = 0
    norm = np.linalg.norm(d)
    require(norm > 1e-8, "Singular constraint. Change the starting geometry or frozen atoms")
    return q, d/norm, norm


def project(x, p, target):
    import numpy as np
    for _ in range(32):
        q, u, norm = normal(x,p)
        if abs(q-target) < 1e-9:
            for i in range(1,len(x)):
                require(np.linalg.norm(x[:i]-x[i], axis=1).min() > .1, "Atom collision")
            return x
        x = x - u*((q-target)/norm)
    raise ValueError("Coordinate projection failed")


def occupied(mo, occ):
    import numpy as np
    if np.ndim(occ) == 1:
        require(np.isin(occ, [0,1,2]).all(), "Fractional occupations")
        return mo[:,occ>0], mo[:,occ==2]
    require(len(occ)==2 and np.isin(occ,[0,1]).all(), "Unsupported spin occupations")
    return tuple(m[:,o>0] for m,o in zip(mo,occ))


def continuity(a, ca, b, cb):
    """Worst principal cosine over occupied alpha and beta subspaces."""
    import numpy as np
    from pyscf import gto
    cross = gto.intor_cross("int1e_ovlp", a, b)
    aa, bb = (mol.intor_symmetric("int1e_ovlp") for mol in (a,b))
    score = 1.
    for old,new in zip(ca,cb):
        require(old.shape[1] == new.shape[1], "Occupied subspace changed rank")
        if not old.shape[1]:
            continue
        left = np.linalg.cholesky(old.T @ aa @ old)
        right = np.linalg.cholesky(new.T @ bb @ new)
        m = np.linalg.solve(left, old.T @ cross @ new)
        m = np.linalg.solve(right, m.T).T
        score = min(score, float(np.linalg.svd(m,compute_uv=False)[-1]))
    return score


def pyscf_eval(p, x, old, prev, threads):
    from pyscf import gto, scf, dft, lib
    import numpy as np
    lib.num_threads(threads)
    def molecule(geom):
        return gto.M(atom=[(a[0],tuple(y)) for a,y in zip(p["atoms"],geom)], unit="Angstrom",
                     spin=p["multiplicity"]-1,charge=p["charge"],basis=p["basis"],
                     max_memory=int(p["workerMiB"]*.8), verbose=0)
    mol = molecule(x)
    unrestricted = bool(mol.spin)
    if p["method"] == "HF":
        mf = scf.UHF(mol) if unrestricted else scf.RHF(mol)
    else:
        mf = dft.UKS(mol) if unrestricted else dft.RKS(mol)
        mf.xc = "B88,P86" if p["method"] == "BP86" else p["method"]
    if p.get("charges"):
        from pyscf import qmmm
        q = np.asarray(p["charges"])
        mf = qmmm.mm_charge(mf, q[:,1:], q[:,0], unit="Angstrom")
    dm = None
    if prev:
        with np.load(prev/"state.npz", allow_pickle=False) as f:
            dm, ca = f["dm"], (f["alpha"],f["beta"])
    mf.chkfile = None  # state.npz below remains the explicit continuation record.
    mf.conv_tol, mf.max_cycle = 1e-10, 120
    energy = mf.kernel(dm0=dm)
    require(mf.converged and np.isfinite(energy), "SCF did not converge")
    cb = occupied(mf.mo_coeff, mf.mo_occ)
    score = continuity(molecule(old), ca, mol, cb) if prev else 1.
    grad = mf.nuc_grad_method().kernel()
    np.savez_compressed("state.npz",dm=mf.make_rdm1(),alpha=cb[0],beta=cb[1])
    return float(energy), grad / BOHR, score, ["state.npz"]


def parse_engrad(path, x, p):
    from pyscf import gto
    import numpy as np
    numbers = [float(v.replace("D","E")) for s in path.read_text().splitlines()
               if not s.lstrip().startswith("#") for v in s.split()]
    n = len(x)
    require(len(numbers) == 2+7*n and numbers[0] == n, "Truncated ORCA gradient")
    geo = np.array(numbers[2+3*n:]).reshape(n,4)
    require(np.array_equal(geo[:,0],[gto.charge(a[0]) for a in p["atoms"]]) and
            np.allclose(geo[:,1:]*BOHR, x, atol=2e-6, rtol=1e-7), "ORCA geometry mismatch")
    return numbers[1], np.array(numbers[2:2+3*n]).reshape(n,3) / BOHR


def orca_eval(p, x, old, prev, cpus, exe):
    from affinity import run_orca
    from pyscf.tools import molden
    import numpy as np
    folder = Path.cwd()
    method = p["method"]
    # Keep per-rank %maxcore invariant as widths change.
    maxcore = int(p["workerMiB"] * .75 / max(p["widths"]))
    require(maxcore >= 64, "Increase memory per worker")
    inp = f'! {method} {p["basis"]} TightSCF EnGrad NoAutoStart\n%pal nprocs 1 end\n%maxcore {maxcore}\n'
    if prev:
        shutil.copyfile(prev/"job.gbw","previous.gbw")
        inp += '! MOREAD\n%moinp "previous.gbw"\n'
    if p.get("charges"):
        Path("embedding.pc").write_text(str(len(p["charges"]))+"\n"+"".join(
            " ".join(map(str,row))+"\n" for row in p["charges"]))
        inp += '%pointcharges "embedding.pc"\n'
    inp += '* xyz %d %d\n' % (p["charge"],p["multiplicity"])
    inp += "".join("%s %.12f %.12f %.12f\n" % (a[0],*b) for a,b in zip(p["atoms"],x))+"*\n"
    if os.name=="nt":
        from adaptive import windows_mask
        require(len(cpus)==1 and set(cpus)==windows_mask(), "Serial ORCA CPU mask")
        Path("job.inp").write_text(inp.replace("%pal nprocs 1 end\n",""), encoding="utf-8")
        with Path("job.out").open("w") as log:
            rc=subprocess.run([exe,"job.inp"],stdout=log,stderr=subprocess.STDOUT).returncode
        audit=dict(ranks=1,cpus=cpus,verified=True,mode="serial-inherited-mask",returncode=rc,hash=digest("job.inp"))
        atomic(Path("job.placement.json"),audit)
    else:
        audit = run_orca(exe, inp, folder, cpus)
    require(audit["verified"] and audit["ranks"]==len(cpus) and audit["returncode"]==0, "Rank audit failed")
    log = Path("job.out").read_text(errors="replace")
    require("ORCA TERMINATED NORMALLY" in log and "SCF CONVERGED" in log and
            "SCF NOT CONVERGED" not in log and "SCF DID NOT CONVERGE" not in log, "ORCA SCF failed")
    e, grad = parse_engrad(folder/"job.engrad",x,p)
    subprocess.run([str(Path(exe).with_name("orca_2mkl.exe" if os.name=="nt" else "orca_2mkl")), "job", "-molden"], check=True)
    def read(path, geom):
        mol, _, mo, occ, _, _ = molden.load(str(path/"job.molden.input"),verbose=0)
        require(np.allclose(mol.atom_coords()*BOHR,geom,atol=1e-5), "Molden geometry mismatch")
        occs = occupied(mo,occ)
        require(occs[0].shape[1]-occs[1].shape[1] == p["multiplicity"]-1, "Molden spin mismatch")
        return mol,occs
    now = read(folder,x)
    score = continuity(*read(prev,old),*now) if prev else 1.
    return e,grad,score,["job.gbw","job.molden.input","job.placement.json"]


def main():
    t = json.loads(Path("task.json").read_text())
    cpus, lane, p = t["cpus"], t["lane"], validate(t["plan"])
    from adaptive import pin
    pin(cpus)
    import numpy as np
    prev = old = None
    if lane["steps"]:
        prev = Path.cwd().parent/lane["folder"]
        require(all(digest(prev/f)==h for f,h in lane["files"].items()), "Checkpoint changed")
        r = json.loads((prev/"result.json").read_text())
        old = np.array(r["xyz"])
        g = np.array(r["tangent"])
        step = min(lane["trust"]/max(1e-15,np.max(np.linalg.norm(g,axis=1))),.35)
        x = old - g*step
    else:
        x = np.array([a[1:] for a in p["atoms"]],dtype=float)
    x = project(x,p,lane["q"])
    if p["engine"]=="pyscf":
        e,g,score,files = pyscf_eval(p,x,old,prev,len(cpus))
    else:
        e,g,score,files = orca_eval(p,x,old,prev,cpus,t["orca"])
    require(g.shape==x.shape and np.isfinite(g).all() and np.isfinite(e), "Invalid energy or gradient")
    q,u,_ = normal(x,p)
    g[p.get("frozen",[])] = 0
    g -= np.sum(u*g)*u
    result = dict(energy=e,gradient=float(np.linalg.norm(g,axis=1).max()),tangent=g.tolist(),
                  xyz=x.tolist(),q=float(q),cpus=cpus,overlap=score,converged=True,files=files+["result.json"])
    atomic(Path("result.json"),result)


if __name__=="__main__":
    main()

