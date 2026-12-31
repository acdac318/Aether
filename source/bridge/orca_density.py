"""Compare collinear determinants on a common all-electron molecular AO grid.

Coordinates, lengths and volume weights are in bohr. The optional PySCF
reader accepts local ORCA Molden exports. It never invokes an external
program, copies an input or infers an electron count from a file name.
"""
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
from time import monotonic

import numpy as np


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _real(x, label):
    arr = np.asarray(x)
    _check(arr.dtype.kind in 'iuf' and np.isfinite(arr).all(), 'Expected finite real '+label)
    return np.ascontiguousarray(arr, dtype=np.float64)


def _digest(*arrays):
    h = sha256()
    for array in arrays:
        a = np.ascontiguousarray(array)
        h.update(str((a.dtype.str, a.shape)).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def _ao_key(mol):
    """Include contraction scales and order. A matching AO count is insufficient."""
    _check(not mol.has_ecp() and not getattr(mol, 'pseudo', None),
           'Only all-electron wavefunctions are supported')
    shells = [(mol.bas_atom(i), mol.bas_angular(i), mol.bas_kappa(i), mol.bas_nctr(i))
              for i in range(mol.nbas)]
    radial = [a for i in range(mol.nbas) for a in (mol.bas_exp(i), mol._libcint_ctr_coeff(i))]
    return _digest([bool(mol.cart)], mol.atom_charges(), mol.atom_coords(),
                   mol.ao_labels(), shells, *radial)


@dataclass(frozen=True, eq=False)
class State:
    mol: object
    alpha: np.ndarray
    beta: np.ndarray
    charge: int
    multiplicity: int
    basis_geometry: str
    orbital_digest: str
    source_sha256: str | None
    orthogonality_error: float
    spin_squared: float

    def verify(self):
        _check(_ao_key(self.mol) == self.basis_geometry and
               _digest(self.alpha, self.beta) == self.orbital_digest,
               'Molecule or occupied orbitals changed after validation')

    def summary(self):
        s = (self.multiplicity-1)*.5
        return dict(charge=self.charge, multiplicity=self.multiplicity,
                    electrons=self.alpha.shape[1]+self.beta.shape[1], aoCount=self.alpha.shape[0],
                    basisGeometrySHA256=self.basis_geometry, occupiedSHA256=self.orbital_digest,
                    sourceSHA256=self.source_sha256, overlapResidual=self.orthogonality_error,
                    spinSquared=self.spin_squared, spinExcess=self.spin_squared-s*(s+1))


def occupied(mol, alpha, beta=None, *, charge, multiplicity, source_sha256=None):
    """Build a verified determinant. Supply *occupied columns only* in PySCF AO order.

    Omit beta only for a doubly occupied closed shell. For zero beta electrons
    pass an explicit (nao, 0) matrix. The checks tolerate only export roundoff.
    """
    _check(type(charge) is int and type(multiplicity) is int and multiplicity > 0,
           'Specify integer charge and positive multiplicity')
    key = _ao_key(mol)
    overlap = mol.intor_symmetric('int1e_ovlp')
    n = len(overlap)
    worst = 0.
    def validate(c):
        nonlocal worst
        c = _real(c, 'occupied coefficients').copy()
        _check(c.ndim == 2 and c.shape[0] == n and c.shape[1] <= n, 'Wrong AO or occupied dimension')
        residual = c.T @ overlap @ c - np.eye(c.shape[1])
        err = max(float(np.max(abs(residual), initial=0)), abs(float(np.trace(residual))))
        _check(err < 1e-6, 'Check orbital normalization, AO convention, order and overlap')
        worst = max(worst, err)
        c.flags.writeable = False
        return c
    a = validate(alpha)
    b = a if beta is None else validate(beta)
    na, nb = a.shape[1], b.shape[1]
    _check(na+nb == sum(mol.atom_charges())-charge and na-nb == multiplicity-1,
           'Electron count or spin disagrees with charge and multiplicity')
    s = (na-nb)*.5
    spin = s*(s+1)+nb-float(np.sum((a.T @ overlap @ b)**2))
    return State(mol, a, b, charge, multiplicity, key, _digest(a,b), source_sha256, worst, spin)


def from_molden(path, *, charge, multiplicity, expected_sha256=None, expected_ao=None):
    """Read a local all-electron Molden export. Check every occupied MO in the AO metric."""
    from pyscf.tools import molden
    path = Path(path)
    def checksum():
        h = sha256()
        with path.open('rb') as f:
            for block in iter(lambda:f.read(1 << 20), b''):
                h.update(block)
        return h.hexdigest()
    digest = checksum()
    _check(expected_sha256 is None or digest == expected_sha256, 'Unexpected Molden checksum')
    mol, _, mo, occ, _, spin = molden.load(str(path), verbose=0)
    _check(checksum() == digest, 'Molden file changed while reading it')
    _check(expected_ao is None or expected_ao == mol.nao_nr(), 'Wrong number of AOs')
    if isinstance(occ, tuple):
        _check(len(occ) == 2 and all(np.isin(x, [0.,1.]).all() for x in occ),
               'Use integer unrestricted occupations')
        _check(all(len(labels) == len(x) and all(label.upper() == kind for label in labels)
                   for labels,x,kind in zip(spin,occ,('ALPHA','BETA'),strict=True)),
               'Check alpha/beta Molden labels')
        a,b = (c[:,x == 1] for c,x in zip(mo,occ,strict=True))
    else:
        _check(occ is not None and np.isin(occ, [0.,2.]).all() and multiplicity == 1,
               'Expected restricted closed shell or separate alpha and beta orbitals')
        a,b = mo[:,occ == 2],None
    return occupied(mol, a, b, charge=charge, multiplicity=multiplicity, source_sha256=digest)


class Densities:
    """Evaluate all [delta electrons, alpha minus beta] columns per grid tile.

    Each delta is a total density minus the reference. The spin density belongs
    to the specified target only. No screening or approximate rank reductions.
    """
    def __init__(self, reference, targets):
        _check(isinstance(targets, dict) and targets and all(isinstance(k,str) and k for k in targets),
               'Supply named target states')
        states = [reference,*targets.values()]
        names = list(targets)
        for state in states:
            state.verify()
            _check(state.basis_geometry == reference.basis_geometry,
                   'A shared AO grid requires identical coordinates, atom order and basis')
        blocks, lookup, pairs = [], {}, []
        for state in states:
            pair = []
            for c in (state.alpha,state.beta):
                if id(c) not in lookup:
                    lookup[id(c)] = len(blocks)
                    blocks.append(c)
                pair.append(lookup[id(c)])
            pairs.append(pair)
        self.states = states
        self.labels = names
        self.coeff = np.ascontiguousarray(np.concatenate(blocks, axis=1))
        self.coeff.flags.writeable = False
        # Keep the AO and occupied rows of one matrix product near 2 MiB.
        # The caller may supply a much larger slab for grid generation.
        self.tile_rows = max(32,(2 << 20)//(8*sum(self.coeff.shape)*32)*32)
        cuts = np.cumsum([0]+[c.shape[1] for c in blocks])
        self.slices = [slice(i,j) for i,j in zip(cuts,cuts[1:])]
        self.pairs = pairs

    def evaluate(self, ao):
        """Return shape (points, targets, 2) from AO values in the reference convention."""
        # PySCF commonly returns column-major tiles. BLAS accepts either
        # layout, so preserve strides instead of making a second full grid.
        ao = np.asarray(ao)
        _check(ao.ndim==2 and ao.dtype.kind in 'iuf' and ao.shape[1] == self.coeff.shape[0],
               'Expected a real matrix matching the AO count')
        ao = np.asarray(ao, dtype=np.float64)
        if not self.coeff.shape[1]:
            _check(np.isfinite(ao).all(), 'Non-finite AO input')
        # Non-finite AO entries propagate into the projection. Check the
        # narrow result and only rescan the AO tile for empty determinants.
        out = np.empty((len(ao), len(self.labels), 2))
        for start in range(0,len(ao),self.tile_rows):
            rows = slice(start,start+self.tile_rows)
            orbitals = ao[rows] @ self.coeff
            rho = []
            for part in self.slices:
                c = orbitals[:,part]
                rho.append(np.einsum('ij,ij->i', c,c))
            u,v = self.pairs[0]
            ref = rho[u]+rho[v]
            for j,(u,v) in enumerate(self.pairs[1:]):
                out[rows,j,0] = rho[u]+rho[v]-ref
                out[rows,j,1] = rho[u]-rho[v]
        _check(np.isfinite(out).all(), 'Non-finite electronic density')
        return out

    def integrate(self, origin, axes, shape, regions, *, block=2048, timeout=None, compare_to=None):
        """Midpoint quadrature on a parallelepiped with three full edge vectors.

        Regions are disjoint lists of zero-based atoms. The closest nucleus
        defines ownership, with ties resolved by lower atom index. Unassigned
        nuclei belong to the remainder. This is a partition convention only.
        """
        for state in self.states:
            state.verify()
        mol = self.states[0].mol
        origin,axes = _real(origin,'grid origin'),_real(axes,'box edges')
        _check(origin.shape==(3,) and axes.shape==(3,3), 'Expected three-dimensional box')
        volume = abs(float(np.linalg.det(axes)))
        _check(np.isfinite(volume) and volume > 0 and len(shape)==3
               and all(type(k) is int and 1<=k<=65536 for k in shape), 'Invalid integration box')
        _check(type(block) is int and block>0 and (timeout is None or np.isfinite(timeout) and timeout>0),
               'Choose a positive tile and optional time budget')
        _check(isinstance(regions,dict) and 'remainder' not in regions, 'Invalid region definitions')
        names = [*regions,'remainder']
        owners = np.full(mol.natm, len(regions))
        for i,(label,atoms) in enumerate(regions.items()):
            _check(isinstance(label,str) and label and len(atoms), 'Expected a named region with atoms')
            for atom in atoms:
                _check(type(atom) is int and 0<=atom<mol.natm and owners[atom]==len(regions),
                       'Overlapping or invalid atom regions')
                owners[atom] = i
        totals = np.zeros((len(names), len(self.labels), 2))
        if compare_to is not None:
            _check(compare_to in self.labels and len(self.labels)>1, 'Choose a target for state comparison')
            base = self.labels.index(compare_to)
            ref = self.states[base+1]
            _check(all((s.charge,s.multiplicity)==(ref.charge,ref.multiplicity)
                       for s in self.states[1:]), 'Compare states in a single electron sector')
            absolute = np.zeros((len(self.labels), 2))
        start = monotonic()
        count = int(np.prod(shape, dtype=np.int64))
        xyz = mol.atom_coords()
        for first in range(0,count,block):
            if timeout is not None and monotonic()-start > timeout:
                raise TimeoutError('Density analysis timed out. No partial total returned.')
            idx = np.arange(first,min(first+block,count), dtype=np.int64)
            grid = (np.column_stack(np.unravel_index(idx,shape))+.5)/shape @ axes + origin
            ao = mol.eval_gto('GTOval_cart' if mol.cart else 'GTOval_sph',grid)
            tile = self.evaluate(ao)
            if compare_to is not None:
                absolute += np.abs(tile-tile[:,base:base+1,:]).sum(axis=0)
            closest = np.full(len(grid),np.inf)
            groups = np.empty(len(grid), dtype=int)
            for i,center in enumerate(xyz):
                r = grid-center
                dist = np.einsum('ij,ij->i',r,r)
                take = dist < closest
                closest[take] = dist[take]
                groups[take] = owners[i]
            for j in range(len(self.labels)):
                for k in (0,1):
                    totals[:,j,k] += np.bincount(groups,weights=tile[:,j,k],minlength=len(names))
        totals *= volume/count
        if timeout is not None and monotonic()-start > timeout:
            raise TimeoutError('Density analysis timed out. No partial total returned.')
        _check(np.isfinite(totals).all(), 'Invalid integration total')
        results = {}
        for j,state in enumerate(self.states[1:]):
            delta,spin = totals[:,j,:].sum(axis=0)
            results[self.labels[j]] = dict(
                regions={name:dict(deltaElectrons=float(totals[i,j,0]),spinElectrons=float(totals[i,j,1]))
                         for i,name in enumerate(names)},
                deltaElectrons=float(delta), spinElectrons=float(spin),
                chargeResidual=float(delta-(self.states[0].charge-state.charge)),
                spinResidual=float(spin-(state.multiplicity-1)), state=state.summary())
        report = dict(reference=self.states[0].summary(), points=count, shape=list(shape),
                    originBohr=origin.tolist(), boxBohr=axes.tolist(),
                    partition='nearest nucleus, first index on ties', atoms=regions,
                    targets=results, elapsedSeconds=monotonic()-start)
        if compare_to is not None:
            absolute *= volume/count
            _check(np.isfinite(absolute).all(), 'Invalid absolute density difference')
            report['comparedTo'] = compare_to
            report['absoluteDifferences'] = {
                name:dict(densityElectrons=float(absolute[j,0]),spinElectrons=float(absolute[j,1]))
                for j,name in enumerate(self.labels) if j!=base}
        return report

    def convergence(self, origin, axes, shapes, regions, *, tolerance=1e-3, **options):
        """Compare nested resolutions. This cannot establish electronic-state identity."""
        shapes = [tuple(x) for x in shapes]
        _check(len(shapes)>=2 and all(len(s)==3 for s in shapes)
               and all(all(x<y for x,y in zip(a,b)) for a,b in zip(shapes,shapes[1:]))
               and np.isfinite(tolerance) and tolerance>0, 'Need increasing grids and positive tolerance')
        runs = [self.integrate(origin,axes,s,regions,**options) for s in shapes]
        changes = []
        for a,b in zip(runs,runs[1:]):
            errors = [abs(a['targets'][k]['regions'][r][v]-b['targets'][k]['regions'][r][v])
                      for k in self.labels for r in [*regions,'remainder']
                      for v in ['deltaElectrons','spinElectrons']]
            errors.extend(abs(x-b['absoluteDifferences'][k][v])
                          for k,row in a.get('absoluteDifferences',{}).items() for v,x in row.items())
            changes.append(max(errors))
        balance = max(abs(t[k]) for t in runs[-1]['targets'].values()
                      for k in ('chargeResidual','spinResidual'))
        report = dict(runs=runs,maxRegionChanges=changes,maxBalanceError=balance,
                      toleranceElectrons=tolerance,
                      lastGridPairPassed=max(changes[-1],balance)<=tolerance,
                      physicalConvergence='unresolved')
        if 'comparedTo' in runs[-1]:
            key = runs[-1]['comparedTo']
            base = self.states[1+self.labels.index(key)]
            final = runs[-1]['targets']
            comparisons = {}
            for label,other in zip(self.labels,self.states[1:]):
                if label==key:
                    continue
                errors = {region:{v:final[label]['regions'][region][v]-x for v,x in row.items()}
                          for region,row in final[key]['regions'].items()}
                peak = max(abs(x) for r in errors.values() for x in r.values())
                comparisons[label] = dict(regions=errors, maxAbsoluteRegionDelta=peak,
                    spinSquaredDelta=other.spin_squared-base.spin_squared,
                    orbitals=subspace_overlap(base,other),
                    regionsWithinTolerance=(peak<=tolerance if report['lastGridPairPassed'] else None),
                    targetStateVerified=None)
            report.update(comparedTo=key, comparisons=comparisons)
        return report


def subspace_overlap(left, right):
    """Rotation-invariant continuous state diagnostics including moved centres."""
    from pyscf.gto import intor_cross
    left.verify()
    right.verify()
    a,b = left.mol,right.mol
    _check(a.cart == b.cart and np.array_equal(a.atom_charges(),b.atom_charges())
           and (left.charge,left.multiplicity)==(right.charge,right.multiplicity),
           'Track a fixed electron sector, atom sequence and AO convention')
    s = intor_cross('int1e_ovlp', a,b)
    def scores(x,y):
        values = np.linalg.svd(x.T @ s @ y, compute_uv=False)
        return dict(principalCosines=values.tolist(), determinantMagnitude=float(np.prod(values)))
    return dict(alpha=scores(left.alpha,right.alpha), beta=scores(left.beta,right.beta))


def bond_force(coordinates, gradient, i, j):
    """Return -dE/dR at fixed bond midpoint, in Eh/bohr for an Eh/bohr gradient."""
    xyz,g = _real(coordinates,'coordinates'), _real(gradient,'gradient')
    _check(xyz.shape == g.shape and xyz.ndim == 2 and xyz.shape[1]==3 and
           type(i) is int and type(j) is int and min(i,j)>=0 and max(i,j)<len(xyz),
           'Check atoms and gradient dimensions')
    r = xyz[j]-xyz[i]
    d = np.linalg.norm(r)
    _check(d>0, 'Coincident atoms')
    return float(.5*(g[i]-g[j]) @ (r/d))
