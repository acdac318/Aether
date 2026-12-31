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


def continuity(a, ca, b, cb, *, right_overlap=None):
    """Worst principal cosine over occupied alpha and beta subspaces."""
    import numpy as np
    from pyscf import gto
    cross = gto.intor_cross("int1e_ovlp", a, b)
    aa = a.intor_symmetric("int1e_ovlp")
    bb = b.intor_symmetric("int1e_ovlp") if right_overlap is None else right_overlap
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


def _active_ip_block(mol, a, b):
    """Three spatial derivatives of the first AO, with k,l packed.

    For unpolarized H in 6-31G differentiate s primitives as p functions
    without renormalizing. This standalone worker also runs without jobs.py.
    """
    from copy import copy
    import numpy as np
    from pyscf import gto
    bra = mol._bas[a:b]
    if (mol.basis == "6-31g" and np.all(bra[:,gto.ANG_OF] == 0)
            and np.all(bra[:,gto.NCTR_OF] == 1)
            and np.all(mol.atom_charges()[bra[:,gto.ATOM_OF]] == 1)
            and os.getenv("AETHER_S_BRA", "").lower() not in ("0", "off", "false")):
        db = bra.copy()
        db[:,gto.ANG_OF] = 1
        env = [mol._env]
        end = mol._env.size
        for row in db:
            n, p, c = row[[gto.NPRIM_OF, gto.PTR_EXP, gto.PTR_COEFF]]
            # libcint's spherical p polynomial has sqrt(3) times the s scale.
            env.append((-2/np.sqrt(3)*mol._env[p:p+n])*mol._env[c:c+n])
            row[gto.PTR_COEFF] = end
            end += n
        aug = copy(mol)
        aug._bas = np.vstack((mol._bas,db))
        aug._env = np.concatenate(env)
        raw = aug.intor("int2e_sph", aosym="s2kl",
                        shls_slice=(mol.nbas,aug.nbas)+(0,mol.nbas)*3)
        return raw.reshape(b-a,3,*raw.shape[1:]).transpose(1,0,2,3)
    return mol.intor("int2e_ip1_sph", comp=3, aosym="s2kl",
                     shls_slice=(a,b)+(0,mol.nbas)*3)



def _hf_rows(mf, active, active_veff):
    """RHF/UHF energy derivatives in Ha/bohr, for isolated point nuclei.

    Only the plain private worker uses this path. No import of unrelated
    correlated, excited-state or DFT derivative drivers is needed here.
    """
    import numpy as np
    m = mf.mol
    xyz = m.atom_coords()
    z = m.atom_charges()
    sep = xyz[:,None] - xyz[None,:]
    lengths = np.linalg.norm(sep, axis=2)
    np.fill_diagonal(lengths, np.inf)
    inv = 1. / lengths
    repulsion = np.einsum("i,j,ijx,ij->ix",-z,z,sep,inv**3)
    dm = mf.make_rdm1()
    spin = dm.ndim == 3
    total = dm.sum(axis=0) if spin else dm
    def weighted(c, occ, eps):
        keep = occ > 0
        orbitals = c[:,keep]
        return (orbitals * (occ[keep] * eps[keep])) @ orbitals.T
    data = mf.mo_coeff, mf.mo_occ, mf.mo_energy
    if spin:
        wa, wb = (weighted(*s) for s in zip(*data))
        weight = wa+wb
    else:
        weight = weighted(*data)
    kinetic_nuclear = -(m.intor("int1e_ipkin", comp=3) + m.intor("int1e_ipnuc",comp=3))
    overlap = m.intor("int1e_ipovlp",comp=3)
    two_body = active_veff(m,dm)
    bounds = m.aoslice_by_atom()
    result = np.zeros((len(active),3))
    for row,i in enumerate(active):
        _,_,a,b = bounds[i]
        with m.with_rinv_at_nucleus(i):
            # Differentiating the attraction operator and the moving bra.
            h = m.intor("int1e_iprinv",comp=3)
        h *= -z[i]
        h[:,a:b] += kinetic_nuclear[:,a:b]
        result[row] = np.einsum("xij,ij->x",h+h.transpose(0,2,1),total)
        if spin:
            result[row] += 2*np.einsum("sxij,sij->x",two_body[:,:,a:b],dm[:,a:b])
        else:
            result[row] += 2*np.einsum("xij,ij->x",two_body[:,a:b],dm[a:b])
        # dS/dR is minus the spatial derivative used by int1e_ipovlp.
        result[row] += 2*np.einsum("xij,ij->x",overlap[:,a:b],weight[a:b])
        result[row] += repulsion[i]
    return result


def _active_gradient(driver, frozen, stats):
    from pyscf.grad import rhf, uhf
    if (type(driver) not in (rhf.Gradients, uhf.Gradients)
            or driver.base.mol is not driver.mol or driver.atmlst is not None
            or any(k in vars(driver) for k in ("get_veff","extra_force","grad_elec","kernel"))):
        return None
    return _hf_gradient(driver.base, frozen, stats, driver)


def _hf_gradient(mf, frozen, stats, driver=None):
    """Small private HF jobs only. Return zero for intentionally frozen rows.

    Compute every j,k,l for the differentiated i ranges. With no frozen
    atoms, translation invariance gives the widest centre's force. Never
    apply that identity to a field, a charge embedding or a finite XC grid.
    """
    from copy import copy
    import numpy as np
    from pyscf import gto, scf
    m = mf.mol
    if driver is None:
        from pyscf import __version__
        if (__version__ != "2.15.1" or type(m) is not gto.Mole
                or m.nucmod not in ({},gto.mole.NUC_POINT)
                or np.any(m._atm[:,gto.mole.NUC_MOD_OF] != gto.mole.NUC_POINT)
                or vars(mf).get("with_x2c") is not None):
            return None
    if (os.getenv("AETHER_HF_GRADIENT") == "full" or type(m) is not gto.Mole
            or type(mf) not in (scf.hf.RHF, scf.uhf.UHF)
            or not mf.converged
            or m.cart or m.symmetry or m.omega or m.has_ecp() or m._pseudo
            or mf.do_disp() or mf.do_gcp() or mf.mo_coeff.dtype != np.float64
            or not 2 <= m.natm <= 10 or m.nao > 24 or 32*m.nao**4 > .04*m.max_memory*1e6
            or min(m.atom_charges()) < 1 or max(m.atom_charges()) > 10
            or any(k in vars(mf) for k in ("get_hcore","get_veff","get_jk","nuc_grad_method"))):
        return None
    slices = m.aoslice_by_atom()
    pivot = None if frozen else int(np.argmax(slices[:,3]-slices[:,2]))
    active = [i for i in range(m.natm) if i != pivot and i not in frozen]
    count = int(sum(slices[i,3]-slices[i,2] for i in active))
    if not active or 5*count > 4*m.nao:
        return None
    groups = []
    for i in active:
        if not groups or groups[-1][-1]+1 != i:
            groups.append([])
        groups[-1].append(i)

    def active_veff(mol, dm):
        n = mol.nao
        spin = dm.ndim == 3
        total = dm[0]+dm[1] if spin else dm
        k,l = np.tril_indices(n)
        packed = total[k,l]+total[l,k]
        packed[k==l] *= .5
        out = np.zeros(((2,) if spin else ())+(3,n,n))
        for group in groups:
            a,_,lo,_ = slices[group[0]]
            _,b,_,hi = slices[group[-1]]
            ip = _active_ip_block(mol, a, b)
            j = np.einsum("xijt,t->xij",ip,packed)
            tmp = np.empty((*j.shape,n))
            for dest,density in zip(out if spin else (out,), dm if spin else (dm,)):
                # Reconstruct the two distinct exchange contractions. The
                # diagonal is assigned twice with the same value, never added.
                tmp[:,:,k,l] = np.einsum("xijt,jt->xit",ip,density[:,k])
                tmp[:,:,l,k] = np.einsum("xijt,jt->xit",ip,density[:,l])
                dest[:,lo:hi] = (1. if spin else .5)*tmp.sum(axis=2)-j
            del tmp,ip
        return out

    result = np.zeros((m.natm,3))
    # with_rinv_at_nucleus leaves the index of its last centre in
    # libcint's environment even after restoring the operator origin.
    slot = gto.mole.AS_RINV_ORIG_ATOM
    previous = m._env[slot]
    try:
        if driver is None:
            result[active] = _hf_rows(mf,active,active_veff)
        else:
            partial = copy(driver)
            partial.get_veff = active_veff
            result[active] = partial.kernel(atmlst=active)
    finally:
        m._env[slot] = previous
    if pivot is not None:
        result[pivot] = -result[active].sum(axis=0)
    if stats is not None:
        stats["derivativeRows"] = count
        if pivot is not None:
            stats["translationAnchor"] = pivot
    return result




def _prepared_molecule(p, geom, build, preparation):
    """One private basis template per resident process, never a solver.

    Even the first evaluation receives an independent Mole.  Rebuild on
    any change to arguments of gto.M except the geometry. Use only the
    validated built-in bases, no external charges or custom nuclei.
    """
    if preparation is None:
        return build(geom)
    from pyscf import __version__, gto
    if (__version__ != "2.15.1" or p["method"] != "HF" or p.get("charges")
            or not 2 <= len(p["atoms"]) <= 10
            or p["basis"] not in ("sto-3g","6-31g","def2-SVP","def2-TZVP","cc-pVDZ")
            or os.getenv("AETHER_HF_TEMPLATE") == "off"):
        preparation.clear()
        return build(geom)
    key = (tuple(row[0] for row in p["atoms"]),p["basis"],p["charge"],
           p["multiplicity"],p["workerMiB"])
    if key != preparation.get("key"):
        preparation.clear()
        mol = build(geom)
        if (type(mol) is not gto.Mole or mol.symmetry or mol.cart or mol.has_ecp()
                or mol.nucmod not in ({},gto.mole.NUC_POINT) or mol._pseudo or mol.nao > 64
                or (mol._atm[:,gto.mole.NUC_MOD_OF] != gto.mole.NUC_POINT).any()
                or min(mol.atom_charges()) < 1 or max(mol.atom_charges()) > 10):
            return mol
        preparation.update(key=key, template=mol.copy())
        return mol
    import numpy as np
    mol = preparation["template"].copy()
    return mol.set_geom_(np.asarray(geom, dtype=float), unit="Angstrom", inplace=True)


def _relative_diis(base):
    """Equilibrate late Pulay steps without changing the sum constraint.

    The residual Gram block vanishes quadratically near a stationary point,
    but the constraint row still contains ones. Normalize the whole block
    by a common binary scale before the driver's rank decision. Restore
    the physical Gram matrix before it receives another residual.
    """
    import math

    class RelativeDIIS(base):
        def extrapolate(self, nd=None):
            n = self.get_num_vec() if nd is None else nd
            if n < 2:
                return super().extrapolate(nd)
            original = self._H
            gram = original[1:n+1,1:n+1]
            peak = float(gram.diagonal().real.max())
            if not 0. < peak < 1.e-4:
                return super().extrapolate(nd)
            self._H = original.copy()
            try:
                scale = math.ldexp(1., min(1000, -math.frexp(peak)[1]))
                self._H[1:n+1,1:n+1] *= scale
                return super().extrapolate(nd)
            finally:
                self._H = original

    return RelativeDIIS




def _torque_bond(mol, p):
    """One fixed, one constrained and at least one free atom. No fields."""
    fixed = p.get("frozen", [])
    pair = p["coordinate"]
    from pyscf import __version__
    if (__version__ != "2.15.1" or p["method"] != "HF" or p.get("charges") or p.get("charge")
            or p.get("multiplicity") != 2 or p.get("followSurface")
            or p.get("optimizer") != "lbfgs" or len(pair) != 2
            or len(fixed) != 1 or fixed[0] not in pair
            or not 3 <= mol.natm <= 10 or mol.nao > 24
            or mol.cart or mol.symmetry or mol.has_ecp() or mol._pseudo
            or min(mol.atom_charges()) < 1 or max(mol.atom_charges()) > 10
            or os.getenv("AETHER_TORQUE_STEP") == "off"):
        return None
    a = fixed[0]
    b = pair[0] if pair[1] == a else pair[1]
    slices = mol.aoslice_by_atom()
    def width(i):
        return slices[i, 3] - slices[i, 2]
    if 2*width(b) < mol.nao-width(a):
        return None
    return a, b


def _torque_tangent(mf, pair, threshold, stats):
    """Reconstruct only the tangent at a distance-constrained centre.

    About the sole fixed atom A, the residual torque of all free atoms
    equals -AB cross g_B. The component parallel to AB is removed by the
    constraint. Do not use this formula for a full Cartesian derivative.
    """
    import numpy as np
    a, b = pair
    x = mf.mol.atom_coords()
    d = x-x[a]
    arm = d[b]
    length = np.linalg.norm(arm)
    if length < .5 or np.max(np.linalg.norm(d,axis=1)) > 4.*length:
        return None
    report = {}
    g = _hf_gradient(mf,[a,b],report)
    if g is None:
        return None
    torque = np.sum(np.cross(d,g),axis=0)
    # The other forces must be compatible with a single missing moment.
    if abs(arm @ torque) > length**2 * .01*threshold*BOHR:
        return None
    g[b] = np.cross(arm,torque)/(arm@arm)
    if stats is not None:
        stats.update(report)
        stats["torqueTangent"] = b
    return g




def pyscf_eval(p, x, old, prev, threads, stats=None, *, active_only=False, anchored=False, preparation=None, tangent_only=False, axial_probe=False):
    from pyscf import gto, scf, lib
    import numpy as np
    lib.num_threads(threads)
    def fresh_molecule(geom):
        return gto.M(atom=[(a[0],tuple(y)) for a,y in zip(p["atoms"],geom)], unit="Angstrom",
                     spin=p["multiplicity"]-1,charge=p["charge"],basis=p["basis"],
                     max_memory=int(p["workerMiB"]*.8), verbose=0)
    def molecule(geom):
        return _prepared_molecule(p, geom, fresh_molecule, preparation)
    mol = molecule(x)
    unrestricted = bool(mol.spin)
    if p["method"] == "HF":
        mf = scf.UHF(mol) if unrestricted else scf.RHF(mol)
    else:
        from pyscf import dft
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
    # This worker is also shipped on its own, without jobs.py. Apply the
    # same private solver defaults without touching user or embedded objects.
    from pyscf import __version__
    from inspect import getattr_static
    plain = (__version__ == "2.15.1" and not p.get("charges") and
             type(mf) in ((scf.hf.RHF, scf.uhf.UHF) if p["method"] == "HF"
                          else (dft.rks.RKS, dft.uks.UKS)))
    if stats is not None:
        # Only the private resident loop consumes this flag. Limit even a
        # dense ERI tensor to 0.5% of the configured SCF workspace.
        stats["_smallHF"] = bool(plain and p["method"] == "HF" and
                                8*mol.nao**4 <= 5000*mol.max_memory)
    moving_grid = plain and not unrestricted and _tight_rks(p)
    if axial_probe and plain and p["method"] == "HF":
        # Resolve the sign of the small, off-axis restoring force.
        mf.conv_tol_grad = min(1.e-9, .01*p["gradient"])
    if anchored and plain and p["method"] == "HF":
        # Resolve librations with a tight orbital residual. Keep the
        # original electronic energy threshold and all acceptance tests.
        mf.conv_tol_grad = .01*p["gradient"]
    pair = _torque_bond(mol,p) if (
        plain and active_only and tangent_only and unrestricted
        and os.getenv("AETHER_HF_STARTUP") != "off"
        and os.getenv("AETHER_HF_GRADIENT") != "full") else None
    if pair is not None:
        # Resolve rotational covariance before taking force differences.
        mf.conv_tol_grad = min(1.e-7, .01*p["gradient"])
    if (plain and p["method"] == "HF" and (anchored or axial_probe or pair is not None)
            and os.getenv("AETHER_RELAX_DIIS") != "off"):
        from pyscf import __version__
        if __version__ == "2.15.1" and mf.DIIS is scf.diis.CDIIS:
            mf.DIIS = _relative_diis(mf.DIIS)
    if moving_grid:
        # The energy criterion alone permits an orbital residual on the
        # scale of the requested force. Resolve it before evaluating forces.
        mf.conv_tol_grad = min(1.e-8, .001*p["gradient"])
    if plain:
        missing = object()
        for name in ("gcp", "with_x2c"):
            if getattr_static(mf, name, missing) is missing:
                setattr(mf, name, None)
                mf._keys = mf._keys | {name}

    # Save the actual SCF metric for the current half of the overlap test.
    # Its lifetime ends here. No matrix is shared across geometries.
    metric = None
    if plain and prev and "get_ovlp" not in vars(mf) and 8*mol.nao**2 < mol.max_memory*1e4:
        get_ovlp = mf.get_ovlp
        def collect(mol=None):
            nonlocal metric
            s = get_ovlp(mol)
            if mol is None or mol is mf.mol:
                metric = s.copy(order="K")
            return s
        mf.get_ovlp = collect
        try:
            energy = mf.kernel(dm0=dm)
        finally:
            del mf.get_ovlp
    else:
        energy = mf.kernel(dm0=dm)
    require(mf.converged and np.isfinite(energy), "SCF did not converge")
    if stats is not None and getattr(mf, "cycles", None) is not None:
        stats["scfCycles"] = int(mf.cycles)
    cb = occupied(mf.mo_coeff, mf.mo_occ)
    score = 1.
    if prev:
        # Basis and labels match the validated plan. Only coordinates change.
        previous = (mol.set_geom_(np.asarray(old), unit="Angstrom", inplace=False)
                    if plain else molecule(old))
        score = continuity(previous, ca, mol, cb, right_overlap=metric)
    grad = None
    if active_only and plain and p["method"] == "HF" and os.getenv("AETHER_HF_STARTUP") != "off":
        if pair is not None:
            grad = _torque_tangent(mf,pair,p["gradient"],stats)
        if grad is None:
            grad = _hf_gradient(mf,p.get("frozen",[]),stats)
    if grad is None:
        derivative = mf.nuc_grad_method()
        # Differentiate the same atom-centred quadrature as the SCF energy.
        if moving_grid:
            derivative.grid_response = True
            if stats is not None:
                stats["gridResponse"] = True
        # Preserve the driver-assisted path on other PySCF versions
        # and whenever the private direct implementation declines a job.
        if active_only and plain and p["method"] == "HF":
            grad = _active_gradient(derivative,p.get("frozen",[]),stats)
        if grad is None:
            grad = derivative.kernel()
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


def _update_history(x, g, u, old, previous):
    """Transport accepted secants to the new tangent space, including frozen rows."""
    import numpy as np
    history = []
    if previous is None:
        return history
    def tangent(v):
        a = np.asarray(v, dtype=float)
        require(a.shape == x.shape and np.isfinite(a).all(), "Invalid relaxation history")
        return a - u*np.sum(u*a)
    if old is None:
        # Transport only the old within-point secants. The change of normal
        # between different constraints is not an electronic curvature.
        pairs = previous["secants"][-6:]
    else:
        pairs = previous["secants"][-5:] + [(x-old, g-np.asarray(previous["tangent"]))]
    for step, change in pairs:
        s, y = tangent(step), tangent(change)
        if np.sum(s*y) > max(1e-20, 1e-8*np.linalg.norm(s)*np.linalg.norm(y)):
            history.append((s.tolist(),y.tolist()))
    return history


def _tight_rks(p):
    if (p["method"] != "PBE0" or p["multiplicity"] != 1 or p.get("charges")
            or p.get("gradient", 1.) > 1.e-5 or len(p["atoms"]) > 12):
        return False
    from pyscf import __version__
    return __version__ == "2.15.1"


def _bond_graph(p):
    """Small neutral molecule or independently anchored fragments."""
    if (p.get("optimizer") == "steepest" or p["engine"] != "pyscf"
            or (p["method"] != "HF" and not _tight_rks(p))
            or p.get("charges") or p["charge"] or p["multiplicity"] > 2
            or len(p["coordinate"]) != 2
            or not 4 <= len(p["atoms"]) <= 24):
        return None
    from pyscf import gto
    from pyscf.data import radii
    import numpy as np
    numbers = [gto.charge(a[0]) for a in p["atoms"]]
    if not all(1 <= z <= 10 for z in numbers):
        return None
    r = np.array([radii.COVALENT[z] for z in numbers])*BOHR
    x = np.array([atom[1:] for atom in p["atoms"]], dtype=float)
    edges = []
    near = [set() for _ in x]
    for i in range(len(x)):
        for j in range(i):
            t = np.linalg.norm(x[i]-x[j])/(r[i]+r[j])
            if t < .55:
                return None
            if t <= 1.25:
                edges.append((i,j))
                near[i].add(j)
                near[j].add(i)
    first, second = p["coordinate"]
    if second not in near[first] or max(map(len, near)) > 4:
        return None
    fixed = set(p.get("frozen", []))
    if len(fixed) > 1:
        # A constrained cluster with one fixed centre per fragment.
        # Fit the intrafragment stretches and bends independently. The
        # coupling between fragments comes only from live HF derivatives.
        if (p["method"] != "HF" or p["multiplicity"] != 1 or p.get("followSurface")
                or p.get("optimizer") != "lbfgs" or p.get("gradient", 1.) > 1.e-6
                or (first in fixed) == (second in fixed)
                or os.getenv("AETHER_CLUSTER_METRIC") == "off"):
            return None
        # Disallow crosslinks, isolated sites and shared protons. No
        # translationally free fragment can use this preconditioner.
        for i, links in enumerate(near):
            if i in fixed:
                if not links or links & fixed or numbers[i] == 1:
                    return None
            elif numbers[i] != 1 or len(links) != 1 or not links <= fixed:
                return None
        return edges
    seen, todo = set(), [first]
    while todo:
        i = todo.pop()
        seen.add(i)
        todo.extend(near[i]-seen)
    return edges if len(seen) == len(x) else None


def _pyramidal_direction(x, i, adjacent):
    """Unit gradient of the signed volume of three unit bond vectors.

    At a trigonal plane, lengths and ordinary bends have zero first
    derivative along the local out-of-plane displacement. The missing
    direction is a scalar triple product. Only use its outer product in
    the search metric. Bond order and handedness cannot affect the result.
    """
    import numpy as np
    if len(adjacent) != 3:
        return None
    (_,v,_), (_,w,_), (_,t,_) = adjacent
    vt = np.cross(w,t)
    volume = float(v @ vt)
    if abs(volume) >= .2:
        return None
    a = np.zeros_like(x)
    for (j,bond,r), cross in zip(adjacent, (vt, np.cross(t,v), np.cross(v,w))):
        a[j] = (cross - volume*bond)/r
        a[i] -= a[j]
    size = np.linalg.norm(a)
    if size <= 1.e-6:
        return None
    return a/size


def _model_action(z, x, edges, frozen, normal, pyramidal=False):
    """Solve a positive length/angle model in the active tangent plane.

    The ridge bounds soft modes. The stretch and bend weights set only
    the initial L-BFGS metric, never the energy or the reported forces.
    """
    import numpy as np
    neighbours = [[] for _ in x]
    mat = np.eye(x.size)*.05
    for i, j in edges:
        v = x[i]-x[j]
        length = np.linalg.norm(v)
        v /= length
        a = np.zeros_like(x)
        a[i], a[j] = v, -v
        mat += 2.*np.outer(a, a)
        neighbours[i].append((j, -v, length))
        neighbours[j].append((i, v, length))
    for i, adjacent in enumerate(neighbours):
        if pyramidal:
            axis = _pyramidal_direction(x, i, adjacent)
            if axis is not None:
                # Two bend-scale units in the missing direction. As for
                # the length metric, this never enters the actual forces.
                mat += .70*np.outer(axis, axis)
        for n, (j,v,r) in enumerate(adjacent):
            for k,w,t in adjacent[:n]:
                c = v@w
                a = np.zeros_like(x)
                a[j], a[k] = (w-c*v)/r, (v-c*w)/t
                a[i] = -(a[k]+a[j])
                mat += .35*np.outer(a, a)/max(.01, 1.-c*c)
    proj = np.eye(x.size)-np.outer(normal, normal)
    for i in frozen:
        proj[3*i:3*i+3] = 0.
    tangent = proj@mat@proj.T + np.eye(x.size)-proj
    return (proj@np.linalg.solve(tangent, proj@z.ravel())).reshape(x.shape)


def _bend_step(x, dx, g, lane, edges, frozen, normal):
    """Undo spurious second-order stretch during a rotation.

    Match first-order bond changes only for the trial. The ordinary
    constraint projection and all electronic and force tests still follow.
    """
    import numpy as np
    target = []
    for i,j in edges:
        v = x[i]-x[j]
        t = np.linalg.norm(v)
        target.append(t + v@(dx[i]-dx[j])/t)
    trial = x+dx
    for _ in range(3):
        rows, errors = [], []
        for (i,j), wanted in zip(edges, target):
            v = trial[i]-trial[j]
            length = np.linalg.norm(v)
            if length < .1:
                return dx
            e = np.zeros_like(x)
            e[i], e[j] = v/length, -v/length
            e[frozen] = 0.
            e -= np.sum(e*normal)*normal
            rows.append(e.ravel())
            errors.append(wanted-length)
        if np.max(np.abs(errors)) < 1e-10:
            break
        trial += np.linalg.lstsq(rows, errors, rcond=1e-4)[0].reshape(x.shape)
    z = trial-x
    z[frozen] = 0.
    if not np.isfinite(z).all() or np.sum(g*z) >= 0 or np.linalg.norm(z-dx) > .2*np.linalg.norm(dx):
        return dx
    return z*min(1., lane["trust"]/max(1e-15, np.linalg.norm(z, axis=1).max()))


def _trial_step(g, lane, secants, geometry=None):
    """Tangent L-BFGS with a per-atom displacement limit in Angstrom."""
    import numpy as np
    scale = .35
    z = g.copy()
    corrections = []
    for pair in reversed(secants):
        s, y = np.asarray(pair, dtype=float)
        sy = np.sum(s*y)
        require(s.shape == g.shape and y.shape == g.shape and sy > 0 and np.isfinite(sy),
                "Invalid relaxation secant")
        if not corrections:
            scale = np.clip(sy/np.sum(y*y), .05, 4.)
        a = np.sum(s*z)/sy
        z -= a*y
        corrections.append((s,y,sy,a))
    if geometry is None:
        z *= scale
    else:
        z = _model_action(z, *geometry)
    for s,y,sy,a in reversed(corrections):
        z += s*(a - np.sum(y*z)/sy)
    if not np.isfinite(z).all() or np.sum(g*z) <= 0:
        z = .35*g
    # Both limits must shrink after rejection, even if the trial was
    # already shorter than the trust radius.
    return -z*min(2.**-lane["rejected"], lane["trust"]/max(1e-15,np.linalg.norm(z,axis=1).max()))


def _quadrature_step(x, g, lane, history, edges, frozen, u):
    """Decouple orientation of the finite quadrature from bond curvature.

    A rigid rotation leaves the constraint invariant but the discrete energy
    can still depend on it. Keep that force, rotate exactly about a fixed
    centre, and do not mix the two stiffness scales in a secant.
    """
    import numpy as np
    from scipy.spatial.transform import Rotation
    pivot = x[frozen[0]] if frozen else x.mean(axis=0)
    y = x - pivot
    axes = np.cross(np.eye(3)[:, None, :], y).reshape(3, -1).T
    inverse = np.linalg.pinv(axes, rcond=1.e-8)
    def internal(z):
        a = np.asarray(z).ravel()
        return (a - axes @ (inverse @ a)).reshape(x.shape)
    secants = []
    for s, v in history:
        a, b = internal(s), internal(v)
        if np.sum(a*b) > max(1.e-20, 1.e-8*np.linalg.norm(a)*np.linalg.norm(b)):
            secants.append((a,b))
    residual = internal(g)
    dx = internal(_trial_step(residual, lane, secants, (x, edges, frozen, u)))
    dx = _bend_step(x, dx, residual, lane, edges, frozen, u)
    # Use the ordinary bond metric away from convergence, then allow
    # the soft rotation to relax. Apply the same rejection backoff.
    rate = 500. if np.linalg.norm(residual) < .001 else 20.
    omega = -(inverse @ g.ravel()) * rate * 2.**-lane["rejected"]
    omega *= min(1., .03/max(np.linalg.norm(omega),1.e-16))
    trial = Rotation.from_rotvec(omega).apply(y+dx)-y
    trial[frozen] = 0.
    if not np.isfinite(trial).all() or np.sum(trial*g) >= 0.:
        return _trial_step(g, lane, [], (x, edges, frozen, u))
    return trial*min(1., lane["trust"]/max(1.e-15,np.linalg.norm(trial,axis=1).max()))


def _spectral_scale(x, old, g, previous, normal, steps):
    """Barzilai-Borwein length in the tangent plane at the new geometry."""
    import numpy as np
    step = x - old
    change = g - np.asarray(previous["tangent"])
    step -= normal*np.sum(normal*step)
    change -= normal*np.sum(normal*change)
    sy = float(np.sum(step*change))
    ss, yy = float(np.sum(step*step)), float(np.sum(change*change))
    # Near-zero or negative curvature provides no reliable inverse scale.
    if not (sy > 1e-18 and sy*sy > 1e-8*ss*yy and yy > 0):
        return None
    # Alternate the two scalar secant fits to resolve soft and stiff modes.
    return min(4., max(.05, ss/sy if steps % 2 else sy/yy))


def _plane_length(x, old, g, previous, normal, steps, result):
    """Two-dimensional Ritz estimates in the new constraint tangent plane."""
    import numpy as np
    def project(v):
        require(v.shape == g.shape and np.isfinite(v).all(), "Invalid projected secant")
        return v - normal*np.sum(v*normal)
    base = _spectral_scale(x, old, g, previous, normal, steps)
    if base is None:
        return base
    s = project(x-old)
    y = project(g-np.asarray(previous["tangent"]))
    result["lastSecant"] = (s.tolist(), y.tolist())
    if "lastSecant" not in previous:
        return base
    a, b = (project(np.asarray(v, dtype=float)) for v in previous["lastSecant"])
    # Modified Gram-Schmidt applied to both sides of the secant equations.
    ss = np.sum(s*s)
    aa = np.sum(a*a)
    k = np.sum(s*a)/ss
    u, v = a-k*s, b-k*y
    uu = np.sum(u*u)
    if uu <= max(1.e-18, 1.e-5*aa):
        return base
    c, e = np.sum(s*y)/ss, np.sum(u*v)/uu
    f, h = np.sum(s*v)/np.sqrt(ss*uu), np.sum(u*y)/np.sqrt(ss*uu)
    if min(c,e) <= 0 or abs(f-h) > .2*np.sqrt(c*e):
        return base
    off = .5*(f+h)
    delta = np.hypot(c-e,2*off)
    lo, hi = .5*(c+e-delta), .5*(c+e+delta)
    if not (0. < lo <= hi):
        return base
    gs, gu = np.sum(s*g)/np.sqrt(ss), np.sum(u*g)/np.sqrt(uu)
    norm = gs*gs+gu*gu
    if norm <= .8*np.sum(g*g):
        return base
    curvature = (gs*gs*c + gu*gu*e + 2*gs*gu*off)/norm
    # Choose a steepest step only. Keep the original displacement and
    # energy controls, and avoid overstepping newly stiff directions.
    return float(np.clip(1/(lo if curvature < 1.35*lo else hi), .05, 4.))


def _axial_probe(x, g, lane, p):
    """First radial secant trial for an isolated three-site transfer scan.

    With both ends fixed and no external field the constrained energy is
    even in each transverse displacement through the molecular axis. Its
    quadratic model has a stationary point on that axis. Keep a *nonzero*
    transverse probe so a restoring force can still be verified there.
    """
    if (len(x) != 3 or len(p["coordinate"]) != 3 or p["engine"] != "pyscf"
            or p["method"] != "HF" or p["multiplicity"] != 1 or p.get("charges")
            or p.get("optimizer") != "lbfgs" or lane["steps"] != 1 or lane["rejected"]
            or p["gradient"] < 1.e-6 or p["gradient"] > 1.e-5
            or os.getenv("AETHER_AXIAL_PROBE") == "off"):
        return None
    import numpy as np
    i,j,k = p["coordinate"]
    if set(p.get("frozen", [])) != {i,k}:
        return None
    span = x[k]-x[i]
    length = np.linalg.norm(span)
    if length < 1. or abs(lane["q"]) > .5*length:
        return None
    axis = span/length
    arm = x[j]-x[i]
    radial = arm-axis*(axis@arm)
    rho = np.linalg.norm(radial)
    if not .002 <= rho <= min(.06, .02*(length-abs(lane["q"]))):
        return None
    slope = (g[j]@radial)/rho
    if slope < .05*rho or np.linalg.norm(np.cross(g[j], radial)) > .03*slope*rho:
        return None
    z = x.copy()
    # Sample slightly off axis. The transverse probe is relative to
    # the measured offset and preserves covariance under rotation.
    z[j] = x[i]+.5*(length+lane["q"])*axis+radial*1.e-5
    if np.linalg.norm(z[j]-x[j]) > .99*lane["trust"]:
        return None
    return z


def _slide_bridge(x, p, target, edges):
    """Shift two connected fragments along their common bridge.

    A single distance correction can unnecessarily stretch the neighbouring
    bonds. If removing the scanned edge leaves two fragments, rigidly move
    both instead. Preserve the Cartesian centroid and reject atom clashes.
    """
    import numpy as np
    if not edges or p.get("frozen") or p.get("charges"):
        return None
    a,b = p["coordinate"]
    linked = [set() for _ in x]
    for i,j in edges:
        if (i,j) not in ((a,b),(b,a)):
            linked[i].add(j)
            linked[j].add(i)
    side = set()
    pending = [a]
    while pending:
        k = pending.pop()
        side.add(k)
        pending.extend(linked[k]-side)
    if b in side:
        return None
    axis = x[b]-x[a]
    length = np.linalg.norm(axis)
    stretch = axis*((target-length)/length)
    shift = np.array([0. if k in side else 1. for k in range(len(x))])
    proposal = x + (shift-shift.mean())[:,None]*stretch
    if np.linalg.norm(proposal-x,axis=1).max() > p["trust"]:
        return None
    try:
        return project(proposal, p, target)
    except ValueError:
        return None


def _entry(root, p, lane, sources):
    """Generate a geometry proposal only. Validate each input, then project it.
    Carry the adjacent occupied space for an explicit continuity check.
    Never use the old gradient as the current force.
    """
    import re
    import numpy as np
    from adaptive import _neighbours, _chains
    require(p.get("followSurface") and not lane["steps"] and 1 <= len(sources) <= 2,
            "Unexpected surface sources")
    idx = lane["index"]
    points = [dict(q=q, status="ready") for q in p["targets"]]
    require(lane["q"] == p["targets"][idx], "Surface target changed")
    for j,src in enumerate(sources,1):
        require(src["index"] == idx-j >= 0 and src["q"] == p["targets"][idx-j],
                "Nonadjacent source")
        points[idx-j].update(src,status="converged")
    require(_neighbours(p, points, _chains(p, points), idx) == sources, "Invalid surface order")
    start = np.array([a[1:] for a in p["atoms"]],dtype=float)
    frozen = p.get("frozen",[])
    samples = []
    for src in sources:
        token = src["folder"]
        folder = root/token
        require(re.fullmatch(r"p[0-9]+-[0-9]+-[0-9a-f]{10}",token)
                and folder.resolve().parent == root.resolve()
                and set(src["files"]) == {"result.json","state.npz"}
                and all((folder/f).resolve().parent == folder.resolve() and digest(folder/f) == h
                        for f,h in src["files"].items()), "Surface checkpoint changed")
        row = json.loads((folder/"result.json").read_text())
        coords = np.asarray(row["xyz"],dtype=float)
        require(row["converged"] is True and 0 <= row["gradient"] <= p["gradient"]
                and row["overlap"] >= p["minOverlap"] and abs(row["q"]-src["q"]) <= 1.e-9
                and coords.shape == start.shape and np.isfinite(coords).all()
                and np.array_equal(coords[frozen],start[frozen])
                and abs(coordinate(coords,p["coordinate"])[0]-src["q"]) <= 1.e-9,
                "Invalid surface checkpoint")
        if not samples:
            source = row
        samples.append(coords)
    target, previous = lane["q"], samples[0]
    candidate = None
    if len(samples) == 1 and not frozen and p["method"] == "HF" and p["multiplicity"] == 1:
        edges = _bond_graph(p)
        if edges and _bond_graph(dict(p,atoms=[[a[0], *row] for a,row in zip(p["atoms"],previous)])) == edges:
            candidate = _slide_bridge(previous,p,target,edges)
    if candidate is None:
        candidate = project(previous.copy(),p,target)
    used = 1
    if len(samples) == 2:
        ratio = (target-sources[0]["q"])/(sources[0]["q"]-sources[1]["q"])
        dx = ratio*(previous-samples[1])
        if np.linalg.norm(dx,axis=1).max() <= p["trust"]:
            try:
                extra = project(previous+dx,p,target)
            except ValueError:
                extra = None
            if extra is not None and np.linalg.norm(extra-previous,axis=1).max() <= p["trust"]:
                candidate, used = extra, 2
    return candidate, previous, root/sources[0]["folder"], source, dict(
        indices=[src["index"] for src in sources[:used]],
        digests=[src["files"] for src in sources[:used]])


def main(t=None, *, preparation=None):
    if t is None:
        t = json.loads(Path("task.json").read_text())
    cpus, lane, p = t["cpus"], t["lane"], validate(t["plan"])
    from adaptive import pin
    pin(cpus)
    import numpy as np
    edges = _bond_graph(p)
    lbfgs = bool(edges) or p.get("optimizer") == "lbfgs"
    axial = None
    prev = old = r = None
    if lane["steps"]:
        prev = Path.cwd().parent/lane["folder"]
        require(all(digest(prev/f)==h for f,h in lane["files"].items()), "Checkpoint changed")
        r = json.loads((prev/"result.json").read_text())
        old = np.array(r["xyz"])
        g = np.array(r["tangent"])
        if lbfgs:
            if edges:
                u = normal(old,p)[1]
                frozen = p.get("frozen", [])
                if r.get("gridResponse"):
                    x = old + _quadrature_step(old, g, lane, r["secants"], edges, frozen, u)
                else:
                    pyramidal = (p.get("followSurface") and p["method"] == "HF"
                                 and p["multiplicity"] == 1 and not frozen)
                    dx = _trial_step(g, lane, r["secants"], (old, edges, frozen, u, pyramidal))
                    x = old + _bend_step(old, dx, g, lane, edges, frozen, u)
            else:
                axial = _axial_probe(old,g,lane,p)
                x = axial if axial is not None else old + _trial_step(g, lane, r["secants"])
        else:
            step = min(lane["trust"]/max(1e-15,np.max(np.linalg.norm(g,axis=1))),
                       lane.get("descentScale", .35))
            x = old - g*step
    else:
        x = np.array([a[1:] for a in p["atoms"]],dtype=float)
    if not t.get("sources"):
        x = project(x,p,lane["q"])
    seed = None
    initial, checkpoint = old, prev
    if t.get("sources"):
        x, initial, checkpoint, source, seed = _entry(Path.cwd().parent,p,lane,t["sources"])
    stats = {}
    if p["engine"]=="pyscf":
        e,g,score,files = pyscf_eval(
            p,x,initial,checkpoint,len(cpus),stats,active_only=True,
            anchored=bool(edges and len(p.get("frozen", [])) > 1),
            preparation=preparation,tangent_only=True,axial_probe=axial is not None)
    else:
        e,g,score,files = orca_eval(p,x,old,prev,cpus,t["orca"])
    require(g.shape==x.shape and np.isfinite(g).all() and np.isfinite(e), "Invalid energy or gradient")
    q,u,_ = normal(x,p)
    g[p.get("frozen",[])] = 0
    g -= np.sum(u*g)*u
    result = dict(energy=e,gradient=float(np.linalg.norm(g,axis=1).max()),tangent=g.tolist(),
                  xyz=x.tolist(),q=float(q),cpus=cpus,overlap=score,converged=True,files=files+["result.json"])
    if axial is not None:
        # A probe with no reliable restoring force could be a symmetry
        # saddle. Reject it before accepting a state or its curvature.
        i,j,k = p["coordinate"]
        span = x[k]-x[i]
        arm = x[j]-x[i]
        radial = arm-span*((span@arm)/(span@span))
        result["axialRestoring"] = bool(g[j]@radial > .025*(radial@radial))
    if seed is not None:
        result["surfaceSeed"] = dict(seed,overlap=score)
    if lbfgs:
        if edges:
            result["searchMetric"] = "bond-angle"
        if seed is not None and score >= .99 and edges and source.get("searchMetric") == "bond-angle":
            # Only history from a verified neighbouring minimum with the
            # same bonding graph, frozen subspace and similar constraint normal.
            def graph(z):
                return _bond_graph(dict(p, atoms=[[a[0], *row] for a,row in zip(p["atoms"],z)]))
            if (np.sum(u * normal(initial,p)[1]) > .99 and graph(initial) == edges == graph(x)):
                r = source
        result["secants"] = _update_history(x, g, u, old, r)
        if seed is not None:
            result["surfaceSeed"]["history"] = len(result["secants"])
    elif prev and p["engine"]=="pyscf" and p["method"]=="HF" and not p.get("charges"):
        scale = _plane_length(x, old, g, r, u, lane["steps"], result)
        if scale is not None:
            result["descentScale"] = scale
    small = stats.pop("_smallHF", False)
    result.update(stats)
    atomic(Path("result.json"),result)
    return small


def _serve():
    """Only the controller can send a trial directory name, never code."""
    import gc
    import re
    import tempfile
    root = Path.cwd()
    preparation = {}
    assigned = None
    young = 0
    with os.fdopen(os.dup(1), "wb", buffering=0) as reply, open(os.devnull, "wb") as sink:
        for raw in sys.stdin.buffer:
            require(re.fullmatch(rb"p[0-9]+-[0-9]+-[0-9a-f]{10}\n", raw), "Invalid trial name")
            folder = root / raw.strip().decode("ascii")
            require(folder.resolve().parent == root, "Unexpected trial directory")
            os.chdir(folder)
            with open("worker.log","ab") as log:
                os.dup2(log.fileno(), 1)
                os.dup2(log.fileno(), 2)
            t = json.loads(Path("task.json").read_text())
            require(t["plan"]["engine"] == "pyscf", "Only PySCF can reuse a process")
            if assigned is None:
                assigned = t["cpus"]
            require(assigned == t["cpus"], "CPU assignment changed")
            previous = tempfile.tempdir
            os.environ["TMPDIR"] = tempfile.tempdir = str(folder)
            if "pyscf" in sys.modules and "PYSCF_TMPDIR" not in os.environ:
                import pyscf
                for module in (pyscf.lib.param, pyscf.__config__):
                    if module.TMPDIR == previous:
                        module.TMPDIR = str(folder)
            small = main(t, preparation=preparation)
            # A full traversal of PySCF and its imports can take longer than
            # the SCF itself. Reclaim young cycles after every small trial.
            # Keep full collections at startup, every eighth trial and for
            # all other calculations. Automatic GC stays enabled.
            if small and young:
                gc.collect(1)
            else:
                gc.collect()
            young = (young + 1) % 8 if small else 0
            sys.stdout.flush()
            sys.stderr.flush()
            os.chdir(root)
            for stream in (1, 2):
                os.dup2(sink.fileno(), stream)
            reply.write(raw)


if __name__=="__main__":
    if sys.argv[1:] == ["--session"]:
        _serve()
    else:
        main()

