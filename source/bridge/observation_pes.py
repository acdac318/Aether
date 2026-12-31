"""Adiabatic singlet surfaces, signed wavefunction tracking and explicit external tables."""
import json
import math
from pathlib import Path
import re
import runpy

import numpy as np
from scipy.constants import physical_constants
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import linear_sum_assignment

_EV = physical_constants["Hartree energy in eV"][0]
_CAS = runpy.run_path(str(Path(__file__).with_name("cas_resources.py")))
_SIZE = {"distance":2, "angle":3, "dihedral":4}


def _check(test, reason):
    if not test:
        raise ValueError(reason)


def _finite(x, name):
    _check(type(x) in (int,float) and math.isfinite(x), "expected a finite " + name)
    return x


def _axes(axes, natoms=None):
    _check(isinstance(axes, list) and axes, "specify one or more axes")
    out = []
    for spec in axes:
        kind = spec.get("kind")
        _check(kind in _SIZE, "use distance, angle or dihedral")
        unit = "angstrom" if kind == "distance" else "deg"
        _check(spec.get("unit", unit) == unit, "expected axis unit " + unit)
        values = [_finite(x,"coordinate") for x in spec["values"]]
        _check(len(values) >= 2 and np.all(np.diff(values)>0), "axis values must increase strictly")
        if kind == "distance":
            _check(values[0] > 0, "distance must be positive")
        elif kind == "angle":
            _check(0 < values[0] and values[-1] < 180, "use angles between 0 and 180 degrees")
        else:
            _check(values[-1]-values[0] <= 360, "dihedral scan spans more than one revolution")
        axis = dict(spec, unit=unit, values=values)
        if natoms is not None:
            ids = axis["atoms"]
            _check(len(ids)==_SIZE[kind] and len(set(ids))==len(ids), "wrong atom list")
            movable = axis.setdefault("move", [ids[-1]])
            _check(all(type(i) is int and 1 <= i <= natoms for i in [*ids,*movable]),
                   "use one-based atom indices")
            _check(len(set(movable))==len(movable) and ids[-1] in movable
                   and not set(ids[:-1]).intersection(movable), "move the terminal fragment only")
        out.append(axis)
    return out


def _unit(v):
    length = np.linalg.norm(v)
    _check(length > 1e-10,"undefined coordinate or rotation axis")
    return v/length


def _coordinate(xyz, axis):
    points = xyz[np.asarray(axis["atoms"])-1]
    if len(points) == 2:
        a,b = points
        return np.linalg.norm(b-a), a, _unit(b-a)
    if len(points) == 3:
        a,b,c = points
        u,v = _unit(a-b),_unit(c-b)
        cross = np.cross(u,v)
        return math.degrees(math.atan2(np.linalg.norm(cross),u@v)), b, _unit(cross)
    a,b,c,d = points
    axis = _unit(c-b)
    v,w = a-b,d-c
    u = _unit(v-axis*(v@axis))
    t = _unit(w-axis*(w@axis))
    return math.degrees(math.atan2(axis@np.cross(u,t),u@t)), c, axis


def _coordinates(atoms):
    return np.array([[_finite(a[k],"Cartesian coordinate") for k in "xyz"] for a in atoms],float)


def geometry(atoms, axes, point):
    """Apply rigid translations and rotations, verifying all requested coordinates."""
    return _geometry(_coordinates(atoms), _axes(axes,len(atoms)), point)


def _geometry(xyz, axes, point):
    for axis, target in zip(axes,point,strict=True):
        _check(axis["values"][0] <= target <= axis["values"][-1],"coordinate outside scan")
        before, origin, direction = _coordinate(xyz,axis)
        moving = np.asarray(axis["move"])-1
        if axis["kind"] == "distance":
            xyz[moving] += direction*(target-before)
        else:
            v = xyz[moving]-origin
            theta = math.radians(target-before)
            c,s = math.cos(theta),math.sin(theta)
            xyz[moving] = origin + c*v + s*np.cross(direction,v) + (1-c)*np.outer(v@direction,direction)
    for axis,target in zip(axes,point,strict=True):
        delta = _coordinate(xyz,axis)[0]-target
        if axis["kind"] == "dihedral":
            delta = math.remainder(delta,360)
        _check(abs(delta)<1e-7,"axis conflict: adjust moving fragments or axis order")
    return xyz


def _walk(shape, reverse=False):
    """Reflected product traversal. Consecutive geometries share a grid edge."""
    if not shape:
        yield ()
        return
    indices = range(shape[0])
    for i in reversed(indices) if reverse else indices:
        for tail in _walk(shape[1:], reverse ^ bool(i%2)):
            yield (i,*tail)


def _overlap(previous, current):
    """Cross-geometry overlap of full determinants including inactive orbitals."""
    from pyscf import gto
    from pyscf.fci import cistring
    ao = gto.intor_cross("int1e_ovlp", previous["mol"], current["mol"])
    mo = previous["coeff"].T @ ao @ current["coeff"]
    core = current["core"]
    strings = cistring.gen_occslst(range(current["active"]),current["electrons"]//2)
    occ = np.concatenate((np.broadcast_to(np.arange(core), (len(strings),core)), strings+core), axis=1)
    n = len(occ)
    minors = np.empty((n,n))
    # Bound temporary matrices during the batched determinant calculation.
    block = max(1, (4 << 20)//(8*occ.shape[1]**2))
    for start in range(0,n*n,block):
        stop = min(start+block,n*n)
        i,j = np.divmod(np.arange(start,stop),n)
        minors.ravel()[start:stop] = np.linalg.det(mo[occ[i,:,None],occ[j,None,:]])
    # Alpha and beta use identical strings in this real singlet model.
    transported = (minors @ current["ci"]) @ minors.T
    overlap = np.einsum("iab,jab->ij",previous["ci"],transported)
    _check(np.isfinite(overlap).all() and np.linalg.norm(overlap,2)<=1+1e-6,
           "inconsistent many-electron overlaps")
    return overlap


def _track(matrix, threshold, separation):
    power = matrix**2
    rows, order = linear_sum_assignment(-power)
    signed = matrix[rows,order]
    chosen = power[rows,order]
    power[rows,order] = -1
    margins = chosen - np.maximum(power.max(axis=1),power.max(axis=0)[order])
    phase = np.where(signed<0,-1,1)
    good = (chosen>=threshold) & (margins>=separation) & (margins>1e-12)
    return order,phase,good,dict(overlapSquared=chosen.tolist(),margin=margins.tolist(),
                                signedOverlap=matrix.tolist(),phaseAlignedOverlap=(matrix[:,order]*phase).tolist())


def _model(job, xyz):
    """Prepare one pristine basis template per scan. No SCF arrays are shared."""
    from pyscf import gto
    n, e, roots = job["activeOrbitals"],job["activeElectrons"],job["roots"]
    labels = [a["el"] for a in job["atoms"]]
    _check(all(re.fullmatch(r"[A-Z][a-z]?",s) for s in labels),"invalid element")
    mol = gto.M(atom=list(zip(labels,xyz.tolist())),unit="Angstrom",charge=job["charge"],
                basis=job["basis"],spin=0,max_memory=job["memoryMB"],verbose=0)
    core = (mol.nelectron-e)//2
    _check(0 <= core and core+n <= mol.nao_nr(), "active space does not fit the molecule")
    resources = _CAS["estimate"](n,e,0,mol.max_memory,roots=roots,mode=job["method"],nao=mol.nao_nr())
    ids = job.get("orbitals") or list(range(core+1,core+n+1))
    _check(len(ids)==n and len(set(ids))==n and all(type(i) is int and 1<=i<=mol.nao_nr() for i in ids),
           "expected distinct one-based active MO indices")
    return mol, core, resources, ids


def _solve(job, xyz, model=None):
    from pyscf import scf, fci, mcscf
    n, e, roots = job["activeOrbitals"],job["activeElectrons"],job["roots"]
    if model is None:
        mol, core, resources, ids = _model(job, xyz)
    else:
        template, core, resources, ids = model
        # Copy the coordinate environment. A previous frame and a pending
        # midpoint may both remain live for signed many-body overlaps.
        mol = template.set_geom_(xyz, unit="Angstrom", inplace=False)
    mf = scf.RHF(mol)
    mf.chkfile = None
    mf.conv_tol = 1e-11
    with _CAS["surface_reference"](mf) as dm:
        mf.kernel(dm0=dm)
        _check(mf.converged and np.isfinite(mf.e_tot),"RHF did not converge")
        sa = job["method"] == "SA-CASSCF"
        solver = (mcscf.CASSCF if sa else mcscf.CASCI)(mf,n,e)
        solver.fcisolver = fci.direct_spin0.FCI(mol)
        if sa:
            solver = solver.state_average_(job["weights"])
            solver.conv_tol = 1e-9
        else:
            solver.fcisolver.nroots = roots
        solver.fcisolver.conv_tol = 1e-11
        solver.chkfile = None
        solver.kernel(solver.sort_mo(ids,base=1))
        _check(np.all(solver.converged),"multistate electronic calculation did not converge")
    energies = np.asarray(solver.e_states if sa else solver.e_tot)
    _check(energies.shape==(roots,) and np.isfinite(energies).all()
           and np.all(np.diff(energies)>=-1e-9),"missing or disordered energies")
    if sa:
        _check(abs(energies @ job["weights"]-solver.e_tot)<1e-7,"state average mismatch")
    ci = np.asarray(solver.ci)
    size = math.comb(n,e//2)
    _check(ci.shape==(roots,size,size) and np.isrealobj(ci)
           and np.allclose(np.einsum("iab,jab->ij",ci,ci),np.eye(roots),atol=1e-7,rtol=0),
           "invalid CI states")
    spins = [float(fci.spin_op.spin_square0(c,n,solver.nelecas)[0]) for c in ci]
    _check(max(map(abs, spins))<1e-5,"a non-singlet entered the requested manifold")
    state = dict(mol=mol,core=core,active=n,electrons=e,coeff=solver.mo_coeff[:,:core+n],ci=ci)
    return state, energies*_EV, dict(rhfHa=float(mf.e_tot),spinSquared=spins,resources=dict(resources),
                                    initialActiveMOs=list(ids),converged=True)


def _minima(energies, tolerance):
    """Local positive gap minima are candidates, not a crossing classification."""
    gaps = np.diff(energies,axis=-1)
    for axis in range(gaps.ndim-1):
        probe = np.moveaxis(gaps,axis,0)
        mask = ((probe[1:-1]<probe[:-2]) & (probe[1:-1]<probe[2:]) & (probe[1:-1]>tolerance))
        for coord in np.argwhere(mask):
            idx = coord[1:-1].tolist()
            idx.insert(axis,int(coord[0])+1)
            r = int(coord[-1])
            yield dict(axis=axis,index=idx,roots=[r+1,r+2],gapEV=float(gaps[(*idx,r)]))


def calculate(request, *, reuse_basis=False):
    """Calculate singlet surfaces in eV. Opt in to a shared, pristine basis template."""
    from pyscf import lib
    _check(type(reuse_basis) is bool, "reuse_basis must be boolean")
    job = dict(method="CASCI", basis="sto-3g", charge=0, roots=2, activeOrbitals=2,
               activeElectrons=2, memoryMB=1024, minOverlapSquared=.5, minMargin=.1,
               nearDegenerateEV=.001,maxTrackingPoints=0)
    _check(set(request)<=job.keys()|{"atoms","axes","orbitals","weights"}, "unknown PES option")
    job.update(request)
    n = job["roots"]
    _check(job["method"] in ("CASCI","SA-CASSCF") and type(n) is int and n>=2,
           "choose CASCI or SA-CASSCF with at least two singlet roots")
    _check(type(job["charge"]) is int and type(job["memoryMB"]) is int
           and re.fullmatch(r"[a-zA-Z0-9+*,()_-]+",job["basis"]),"invalid charge, memory or basis")
    _CAS["estimate"](job["activeOrbitals"],job["activeElectrons"],0,job["memoryMB"],roots=n)
    if job["method"]=="SA-CASSCF":
        job["weights"] = _CAS["weights"](job.get("weights", [1/n]*n))
        _check(len(job["weights"])==n,"supply a weight for each root")
    else:
        _check("weights" not in job,"weights only apply to SA-CASSCF")
    threshold = _finite(job["minOverlapSquared"],"overlap threshold")
    separation = _finite(job["minMargin"],"assignment margin")
    tolerance = _finite(job["nearDegenerateEV"],"gap tolerance")
    _check(0<=threshold<=1 and 0<=separation<=1 and tolerance>=0,"invalid tracking thresholds")
    axes = _axes(job["axes"],len(job["atoms"]))
    shape = tuple(len(a["values"]) for a in axes)
    _check(math.prod(shape)*n*16 <= job["memoryMB"]*1e6,"energy grid exceeds memory budget")
    energies = np.empty((*shape,n))
    tracked = np.empty_like(energies)
    previous, frames = None,[]
    reliable = True
    budget=job['maxTrackingPoints']
    _check(type(budget) is int and budget>=0, 'use a nonnegative midpoint budget')
    extra=[]
    rejected=[]
    base = _coordinates(job["atoms"])
    model = None

    def solve(point):
        nonlocal model
        xyz = _geometry(base.copy(),axes,point)
        if reuse_basis and model is None:
            model = _model(job, xyz)
        return (point, xyz, *_solve(job,xyz,model))

    with lib.with_omp_threads(1):
        for index in _walk(shape):
            target = [a["values"][i] for a,i in zip(axes,index)]
            # Refine only ambiguous steps along the scan path. Keep the
            # original eigenpairs at each destination, including failed links.
            todo=[solve(target)]
            while todo:
                point,xyz,current,spectrum,frame=todo.pop()
                near=bool(np.min(np.diff(spectrum))<=tolerance)
                if previous is None:
                    order,phase=np.arange(n),np.ones(n,dtype=int)
                    ok=True
                else:
                    order,phase,good,info=_track(_overlap(previous,current),threshold,separation)
                    ok=bool(good.all()) and not last_near
                    if not ok and budget and not near and not last_near:
                        mid=[.5*(u+v) for u,v in zip(last,point)]
                        if mid!=last and mid!=point:
                            budget-=1
                            rejected.append(dict(start=last,end=point,**info))
                            todo.append((point,xyz,current,spectrum,frame))
                            todo.append(solve(mid))
                            continue
                    frame.update(fromCoordinates=last,**info)
                current["ci"]=current["ci"][order]*phase[:,None,None]
                reliable=reliable and ok and not near
                frame.update(coordinates=point,xyzAngstrom=xyz.tolist(),rootOrder=(order+1).tolist(),
                             phase=phase.tolist(),nearDegenerate=near,stepReliable=ok and not near,
                             trackingReliable=reliable)
                if point==target:
                    energies[index]=spectrum
                    tracked[index]=spectrum[order]
                    frame["index"]=list(index)
                    frames.append(frame)
                else:
                    frame["energiesEV"]=spectrum.tolist()
                    extra.append(frame)
                previous,last,last_near=current,point,near
    return dict(format="aether.observation.pes.v1", representation="adiabatic", axes=axes, settings=job,
                energiesEV=energies.tolist(), trackedEnergiesEV=tracked.tolist(), frames=frames,
                trackingReliable=reliable, nonadiabaticCouplings=None, trackingPoints=extra, refinedLinks=rejected,
                avoidedCrossingCandidates=list(_minima(energies,tolerance)))


def _table_arrays(source):
    """Read an independent rectangular JSON table, keeping its representation explicit."""
    table = json.loads(Path(source).read_bytes()) if isinstance(source,(str,Path)) else source
    axes = _axes(table["axes"])
    shape = tuple(len(a["values"]) for a in axes)
    representation = table.get("representation")
    _check(representation in ("adiabatic","diabatic"),"specify the electronic representation")
    adiabatic = representation=="adiabatic"
    key = "energiesEV" if adiabatic else "potentialEV"
    _check(key in table and ("potentialEV" if adiabatic else "energiesEV") not in table,
           "provide only the requested eV data")
    array = np.asarray(table[key],dtype=float)
    _check(np.isfinite(array).all() and array.ndim==len(shape)+(1 if adiabatic else 2)
           and array.shape[:len(shape)]==shape and array.shape[-1]>0,"invalid electronic table shape")
    if adiabatic:
        _check(np.all(np.diff(array,axis=-1)>=-1e-7),"sort adiabatic states by energy")
    else:
        _check(array.shape[-2]==array.shape[-1] and np.allclose(array,array.swapaxes(-1,-2),rtol=0,atol=1e-12),
               "supply real symmetric diabatic matrices")
    return axes, representation, key, array


def load_table(source):
    """Validate a rectangular surface and return its portable JSON representation."""
    axes, representation, key, array = _table_arrays(source)
    return dict(axes=axes,representation=representation,**{key:array.tolist()})


def _interpolate(table, point, batch):
    data, representation, key, array = _table_arrays(table)
    axes = [a["values"] for a in data]
    q = np.asarray(point,dtype=float)
    valid = q.ndim == 2 and q.shape[0] > 0 and q.shape[1] == len(axes) if batch else q.shape == (len(axes),)
    _check(valid and np.isfinite(q).all(),"invalid query coordinates")
    result = RegularGridInterpolator(axes,array,bounds_error=True)(q if batch else q[None])
    return dict(representation=representation, **{key:(result if batch else result[0]).tolist()})


def interpolate(table, point):
    """Multilinear interpolation in axis order. Extrapolation is disallowed."""
    return _interpolate(table, point, False)


def interpolate_many(table, points):
    """Evaluate [point, axis] coordinates in order. Reject the entire batch on extrapolation."""
    return _interpolate(table, points, True)
