"""Selected Cartesian MP2 Hessian by differencing relaxed nuclear gradients."""
import json
import math
import os
from functools import lru_cache
from pathlib import Path
import runpy
import sys
from time import perf_counter

if __name__ == "__main__":
    os.environ["PYSCF_CONFIG_FILE"] = os.devnull
    for name in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "BLIS_NUM_THREADS"):
        os.environ[name] = "1"

import numpy as np
import pyscf
from pyscf import lib, mp, scf
from scipy.sparse.linalg import LinearOperator, gmres

SCF_TOL = 1e-12
GRAD_TOL = 1e-8


def _scf_converged(env):
    # Require both criteria even in PySCF's extra canonicalization cycle.
    return abs(env["e_tot"] - env["last_hf_e"]) < SCF_TOL and env["norm_gorb"] < GRAD_TOL


@lru_cache(maxsize=1)
def _gradient_helper():
    if __package__:
        from .jobs import _run_gradient, _molecular_scf
        return _run_gradient, _molecular_scf
    module = runpy.run_path(str(Path(__file__).with_name("jobs.py")))
    return module["_run_gradient"], module["_molecular_scf"]


@lru_cache(maxsize=1)
def _molecule_type():
    if __package__:
        from .electronic import Molecule
        return Molecule
    return runpy.run_path(str(Path(__file__).with_name("electronic.py")))["Molecule"]


class _Response:
    """One static R/U-MP2 Z-vector, verified with the original response map."""
    residual = None
    post = None
    path = "gmres"
    products = 0

    def _direct(self, shapes, gap, rhs):
        """Small real references only. Transform symmetric AO pairs, not full ERIs."""
        from inspect import getattr_static
        if self.post is None:
            return None
        mf = self.post._scf
        n = mf.mol.nao
        p = n*(n+1)//2
        d = gap.size
        spin = len(shapes) == 2
        eri = getattr(mf, "_eri", None)
        # Small two-channel references can exceed the restricted cutoff.
        # The scratch estimate and original response product still guard
        # every direct solve, including frozen-core gradients.
        limit = (200 if 160 < d <= 200 and spin and n <= 20 and sys.platform == "win32"
                 and pyscf.__version__ == "2.15.1"
                 and lib.num_threads() == 1 and os.getenv("AETHER_UMP2_RESPONSE") != "iterative"
                 else 160)
        if (n > 24 or d > limit or getattr_static(mf, "with_df", None) is not None
                or not isinstance(eri, np.ndarray) or eri.dtype != np.float64
                or eri.shape != (p*(p+1)//2,) or getattr_static(mf, "xc", None) is not None
                or getattr_static(mf, "with_solvent", None) is not None):
            return None
        # Maps, transformation products, LAPACK copies and packing temporaries.
        budget = float(self.post.max_memory)
        if 8*(4*p*p + 6*p*d + 5*d*d + 6*n**3) > 1e6*min(16, .08*budget, budget-lib.current_memory()[0]):
            return None
        coeffs = self.post.mo_coeff if spin else (self.post.mo_coeff,)
        row, col = np.tril_indices(n)
        t = np.empty((d, p))
        start = 0
        for coeff, (nv, no) in zip(coeffs, shapes):
            if coeff.shape != (n, no+nv) or coeff.dtype != np.float64:
                return None
            v, o = coeff[:, no:], coeff[:, :no]
            block = t[start:start+nv*no].reshape(nv, no, p)
            block[:] = v[row].T[:, None, :] * o[col].T[None, :, :]
            block += v[col].T[:, None, :] * o[row].T[None, :, :]
            block[:, :, row == col] *= .5
            start += nv*no
        # C = J-K/2, S = K/2. A restricted perturbation moves both spins.
        # The unrestricted charge couples alpha and beta with the same sign,
        # magnetization with opposite signs. T includes the AO off-diagonals.
        charge, magnetic = self.pair_maps(eri, n, spin)
        a = (t @ charge) @ t.T
        if spin:
            t[shapes[0][0]*shapes[0][1]:] *= -1
            a -= (t @ magnetic) @ t.T
        a *= 2 if spin else 4
        a.flat[::d+1] += gap
        return np.linalg.solve(a, -rhs)

    def solve(self, fvind, mo_energy, mo_occ, h1, max_cycle=30):
        spin = isinstance(h1, (tuple, list))
        blocks = h1 if spin else (h1,)
        _require(len(blocks) == (2 if spin else 1), "Invalid MP2 response channels.")
        shapes = [b.shape for b in blocks]
        gaps = []
        for s, shape in enumerate(shapes):
            occ = mo_occ[s] if spin else mo_occ
            e = mo_energy[s] if spin else mo_energy
            no = np.count_nonzero(occ > 0)
            _require(0 < no < e.size and shape == (e.size-no, no)
                     and np.all(occ[:no] == (1 if spin else 2)) and np.all(occ[no:] == 0),
                     "Expected occupied-first orbitals and full MP2 response dimensions.")
            gaps.append((e[no:, None] - e[:no]).ravel())
        gap = np.concatenate(gaps)
        rhs = np.concatenate([b.ravel() for b in blocks])
        _require(np.isfinite(gap).all() and np.all(gap > 0) and np.isfinite(rhs).all(),
                 "Invalid MP2 response gap or right-hand side.")

        last = None

        def product(x):
            nonlocal last
            self.products += 1
            value = gap*x + fvind(x.reshape((1, -1) if spin else shapes[0])).ravel()
            # GMRES can overwrite either vector during orthogonalization.
            last = (x.copy(), value.copy())
            return value

        try:
            x = self._direct(shapes, gap, rhs)
        except (MemoryError, np.linalg.LinAlgError):
            x = None
        if x is not None and np.isfinite(x).all() and np.linalg.norm(product(x)+rhs) <= 1e-11:
            self.path = "ao-pair"
            info = 0
        else:
            size = gap.size
            matrix = LinearOperator((size, size), matvec=product, dtype=float)
            precond = LinearOperator((size, size), matvec=lambda x: x / gap, dtype=float)
            x, info = gmres(matrix, -rhs, M=precond, atol=1e-11, rtol=1e-11, maxiter=max_cycle)
        ax = last[1] if last is not None and np.array_equal(x, last[0]) else product(x)
        self.residual = float(np.linalg.norm(ax + rhs))
        if info or not self.residual <= 1e-9:
            raise RuntimeError("MP2 orbital response failed the residual check.")
        if spin:
            a = blocks[0].size
            return (x[:a].reshape(shapes[0]), x[a:].reshape(shapes[1])), None
        return x.reshape(shapes[0]), None


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _selection(job, n):
    coords = job.get("coordinates", [dict(atom=i, axis=a) for i in range(n) for a in "xyz"])
    _require(type(coords) is list and 1 <= len(coords) <= 3*n, "Select one or more Cartesian coordinates.")
    ids = []
    for c in coords:
        _require(type(c) is dict and set(c) == {"atom", "axis"} and type(c["atom"]) is int
                 and 0 <= c["atom"] < n and c["axis"] in ("x", "y", "z"),
                 "Specify a zero-based atom index and x, y or z.")
        ids.append(3*c["atom"] + "xyz".index(c["axis"]))
    _require(len(set(ids)) == len(ids), "Duplicate Cartesian coordinate.")
    return coords, ids


class _GradientIntegrals:
    """Reuse only four-centre ERIs with no AO on the displaced atom.

    A derivative with respect to the first Gaussian centre (int2e_ip1)
    has the same locality as int2e. Other integrals, notably attraction to
    the moving nucleus, must always be recomputed. The cache belongs to one
    isolated-molecule stencil, with an unchanged basis and operator.
    """
    def __init__(self, mol, work):
        self.mol = mol
        self.xyz = mol.atom_coords()
        self.slices = mol.aoslice_by_atom()
        self.tables = {}
        # _bas contains offsets into _env, not the primitive exponents or
        # contraction coefficients themselves. Ignore only xyz and the
        # one-electron origin index left by the nuclear attraction gradient.
        # The latter is not an argument of the two-electron operators.
        self.fixed = np.ones(mol._env.size, dtype=bool)
        self.fixed[mol._atm[:,pyscf.gto.PTR_COORD,None]+np.arange(3)] = False
        self.fixed[pyscf.gto.AS_RINV_ORIG_ATOM] = False
        self.parameters = mol._env[self.fixed]
        n = mol.nao
        # The centre holds one scalar and three derivative components.
        # Allow space for changed j, k and l ranges and a result slab.
        size = 4*8*n*n*(n*(n+1)//2)
        self.enabled = 4*size <= min(256<<20, mol.max_memory*1e6*.25)
        self.stats = work['gradientIntegrals'] = dict(enabled=self.enabled, centerBytes=0,
                    reusedElements=0, patchedBlocks=0)

    def reader(self, mol):
        original = mol.intor
        if not self.enabled:
            return original
        n, b = mol.nao, mol.nbas
        changed = np.flatnonzero(np.any(mol.atom_coords()!=self.xyz, axis=1))
        if mol is not self.mol:
            if (len(changed)!=1 or not np.array_equal(mol._bas,self.mol._bas)
                    or not np.array_equal(mol._atm,self.mol._atm)
                    or mol._env.shape != self.fixed.shape
                    or not np.array_equal(mol._env[self.fixed],self.parameters)):
                return original
            first,last,lo,hi = map(int,self.slices[changed[0]])
            if 4*(hi-lo)>n:
                return original
        offsets = mol.ao_loc_nr()
        updates = {}

        def update(name, comp):
            # Keep k >= l exactly as in the original s2kl order. Computing
            # (ij|lk) instead could change the last bits of the response.
            def block(j0, j1, k0, k1, l0, l1, symmetry='s1'):
                return original(name, comp=comp, aosym=symmetry,
                                shls_slice=(0,b,j0,j1,k0,k1,l0,l1))
            j = block(first,last,0,b,0,b,'s2kl')
            k = block(0,b,first,last,0,last)
            tail = block(0,b,last,b,first,last) if hi < n else None
            return j,k,tail

        def read(name, *args, **kw):
            comp = {'int2e':1, 'int2e_ip1':3}.get(name)
            shells = kw.get('shls_slice')
            if (not comp or args or set(kw)-{'aosym','shls_slice','comp'}
                    or kw.get('comp',1)!=comp or kw.get('aosym')!='s2kl'
                    or not isinstance(shells,tuple) or shells[2:]!=(0,b,0,b,0,b)):
                return original(name,*args,**kw)
            key = name,shells[0],shells[1]
            start,stop = map(int,offsets[list(shells[:2])])
            if mol is self.mol:
                if key not in self.tables:
                    data = original(name,**kw)
                    self.tables[key] = data
                    self.stats['centerBytes'] += data.nbytes
                return self.tables[key]
            # A block that includes the displaced i shell needs fresh
            # integrals throughout. The same holds for unknown block layouts.
            if key not in self.tables or (start<hi and stop>lo):
                return original(name,**kw)
            if name not in updates:
                updates[name] = update(name,comp)
            j,k,tail = updates[name]
            out = self.tables[key].copy()
            out[..., :,lo:hi,:] = j[..., start:stop,:,:]
            for p in range(lo,hi):
                base = p*(p+1)//2
                out[...,base:base+p+1] = k[...,start:stop,:,p-lo,:p+1]
            for p in range(hi,n):
                base = p*(p+1)//2
                out[...,base+lo:base+hi] = tail[...,start:stop,:,p-hi,:]
            keep = n-(hi-lo)
            self.stats['reusedElements'] += comp*(stop-start)*keep*(keep*(keep+1)//2)
            self.stats['patchedBlocks'] += 1
            return out
        return read


def _cartesian_operations(molecule, mol, density, gradient, state_limit):
    """Signed Cartesian isometries of the actual labelled RHF reference.

    Compare translations exactly on the binary coordinate lattice, including
    contractions in the label. No distance tolerance or symmetry fitting.
    An operation must also preserve the reference density and gradient.
    """
    from itertools import permutations, product
    xyz = mol.atom_coords()
    ratios = [[float(x).as_integer_ratio() for x in row] for row in xyz]
    denom = max(b for row in ratios for a,b in row)
    integers = [[a*(denom//b) for a,b in row] for row in ratios]
    sums = list(map(sum, zip(*integers)))
    centered = [tuple(mol.natm*x-s for x,s in zip(row,sums)) for row in integers]
    labels = [(int(mol.atom_charge(i)), repr(molecule.basis[label]))
              for i,(label,_) in enumerate(molecule.xyz)]
    lookup = {key:i for i,key in enumerate(zip(labels, centered))}
    shells = mol.aoslice_by_atom()[:,2:]
    overlap = mol.intor_symmetric('int1e_ovlp')
    scale = .5*np.linalg.norm(overlap, ord=np.inf)
    parity = np.repeat([(-1.)**mol.bas_angular(i) for i in range(mol.nbas)],
                       np.diff(mol.ao_loc_nr()))
    for axes in permutations(range(3)):
        for signs in product((1,-1), repeat=3):
            if axes == (0,1,2) and signs == (1,1,1):
                continue
            dst = []
            for label,row in zip(labels,centered):
                target = tuple(s*row[i] for s,i in zip(signs,axes))
                index = lookup.get((label,target))
                if index is None:
                    break
                dst.append(index)
            if len(dst) != mol.natm:
                continue
            rotation = np.eye(3)[list(axes)]*np.asarray(signs)[:,None]
            if np.max(np.abs(gradient@rotation.T-gradient[dst])) > state_limit:
                continue
            # PySCF's angular rotation takes a proper rotation. Apply the
            # shell parity separately for improper rotations and reflections.
            improper = np.linalg.det(rotation) < 0
            # PySCF expects the local axes as rows. This transpose matters
            # for a quarter turn, even when reflections look correct.
            u = mol.ao_rotation_matrix(-rotation.T if improper else rotation.T)
            if improper:
                u *= parity[:,None]
            order = np.concatenate([np.arange(*shells[j]) for j in dst])
            ao = np.empty_like(u)
            ao[order] = u
            if not (np.max(abs(ao@overlap@ao.T-overlap)) <= 1e-10 and
                    scale*np.linalg.norm(ao@density@ao.T-density) <= state_limit):
                continue
            yield dst, rotation, ao


class _GradientImages:
    """Map equivalent displacements. Full point reuse is explicitly opt-in."""
    def __init__(self, molecule, mol, density, gradient, tol, step, work, points=False):
        self.limit = min(1e-9, .001*step*tol)
        self.ops = list(_cartesian_operations(molecule, mol, density, gradient, self.limit))
        self.stats = work['cartesianSymmetry'] = dict(operations=len(self.ops),
            stateLimit=self.limit, reusedGradients=0, stateMismatches=0, maxProjectorBound=0.,
            maxEnergyDifferenceHa=0., maxGapDifferenceHa=0., images=[])
        self.xyz = mol.atom_coords()
        self.pending = {}
        self.points = points
        if points:
            self.audit = work["symmetryPoints"] = dict(checked=0, reused=0, fallback=0,
                maxOrthogonalityError=0., maxOrbitalGradient=0., maxProjectorError=0.,
                maxRHFEnergyDifferenceHa=0., maxGapDifferenceHa=0.)

    def start(self, ids, step):
        self.step = step
        self.pending.clear()
        self.remaining = {(index,sign) for index in ids for sign in (1,-1)}

    def lookup(self, key, label, energy, gap, dm, overlap):
        self.remaining.remove(key)
        candidate = self.pending.pop(key, None)
        if candidate is None:
            return None
        source, src_dm, src_grad, src_e, src_gap, op, _ = candidate
        dst, rotation, ao = op
        # Bound ||S^(1/2) (D' - U D U.T) S^(1/2) / 2||_F, including
        # occupied orbital rotations and sign changes. Keep MP2 energies
        # independent for the diagonal finite-difference check.
        S = overlap()
        err = float(.5*np.linalg.norm(S, ord=np.inf)*np.linalg.norm(dm-ao@src_dm@ao.T))
        de = abs(energy-src_e)
        dg = abs(gap-src_gap)
        if not (err <= self.limit and de <= SCF_TOL and dg <= self.limit):
            self.stats['stateMismatches'] += 1
            return None
        self.stats['maxProjectorBound'] = max(self.stats['maxProjectorBound'], err)
        self.stats['maxEnergyDifferenceHa'] = max(self.stats['maxEnergyDifferenceHa'], de)
        self.stats['maxGapDifferenceHa'] = max(self.stats['maxGapDifferenceHa'], dg)
        return self._rotate(source, label, src_grad, op)

    def _rotate(self, source, label, src_grad, op):
        dst, rotation, _ = op
        g = np.empty_like(src_grad)
        g[dst] = src_grad@rotation.T
        self.stats['reusedGradients'] += 1
        self.stats['images'].append(dict(source=source, target=label, permutation=dst,
                                         rotation=rotation.astype(int).tolist()))
        return g

    def point(self, key, label, mol):
        """Check the mapped occupied space with a fresh target Fock build.

        For an exact spatial isometry and the same RHF solution the all-electron
        MP2 energy is a scalar, and each relaxed gradient is a polar vector.
        No translated or rounded geometry is used to establish equivalence.
        """
        candidate = self.pending.pop(key, None)
        if candidate is None:
            return None
        source, _, grad, energy, gap, op, state = candidate
        self.audit["checked"] += 1
        if state is not None:
            coeff, occ, scf_energy, source_gap, source_projector = state
            c = op[2] @ coeff
            ref = scf.RHF(mol)
            ref.chkfile = None
            overlap = ref.get_ovlp()
            gram = c.T @ overlap @ c
            orth = float(np.max(abs(gram-np.eye(len(gram)))))
            if orth <= 1e-10:
                # Never reuse the source ERIs here. This independent one-step
                # check also detects an incorrect atom permutation or AO map.
                dm = ref.make_rdm1(c, occ)
                h = ref.get_hcore()
                v = ref.get_veff(dm=dm)
                de = abs(float(ref.energy_tot(dm, h, v))-scf_energy)
                fock = c.T @ (h+v) @ c
                k = mol.nelectron//2
                norm = float(2*np.linalg.norm(fock[k:,:k]))
                if de <= SCF_TOL and norm <= GRAD_TOL:
                    eig, u = np.linalg.eigh(fock)
                    gap_here = float(eig[k]-eig[k-1])
                    # Apply the same one-step Fock test to both geometries.
                    # Comparing a once-updated projector to a pre-update one
                    # would conflate SCF tolerance with a broken isometry.
                    err = float(np.linalg.norm(u[:,:k]@u[:,:k].T-source_projector))
                    dg = abs(gap_here-source_gap)
                    if min(gap_here,source_gap) > GRAD_TOL and dg <= self.limit and err <= self.limit:
                        self.remaining.remove(key)
                        self.audit["reused"] += 1
                        for name, value in (("maxOrthogonalityError",orth),("maxOrbitalGradient",norm),
                                            ("maxProjectorError",err),("maxRHFEnergyDifferenceHa",de),
                                            ("maxGapDifferenceHa",dg)):
                            self.audit[name] = max(self.audit[name],value)
                        return energy, self._rotate(source,label,grad,op), dm, min(gap,gap_here)
        # A failed check consumes the candidate, so lookup() cannot use its
        # gradient either. Run the entire point with the original settings.
        self.audit["fallback"] += 1
        return None

    def remember(self, key, frame, label, energy, gap, dm, gradient, mf=None):
        from fractions import Fraction
        index, sign = key
        atom, axis = divmod(index, 3)
        diff = Fraction(float(frame.flat[index])) - Fraction(float(self.xyz.flat[index]))
        state = None
        for op in self.ops:
            dst, rotation, _ = op
            j = int(np.argmax(abs(rotation[:,axis])))
            direction = int(rotation[j,axis])
            target = (3*dst[atom]+j, sign*direction)
            if target not in self.remaining or target in self.pending:
                continue
            # A translation of the undisplaced atoms need not commute with
            # adding a floating-point step. Demand the same exact increment.
            pos = float(self.xyz.flat[target[0]])
            if Fraction(pos+self.step*target[1])-Fraction(pos) == direction*diff:
                # Only representatives with an actual image pay for a source
                # check. Do not retain the SCF object or its four-index ERIs.
                if self.points and mf is not None and state is None:
                    c, k = mf.mo_coeff, mf.mol.nelectron//2
                    f = c.T @ (mf.get_hcore()+mf.get_veff(dm=dm)) @ c
                    eig, u = np.linalg.eigh(f)
                    state = (c, mf.mo_occ, float(mf.e_tot), float(eig[k]-eig[k-1]), u[:,:k]@u[:,:k].T)
                self.pending[target] = label,dm,gradient,energy,gap,op,state


def _point(mol, seed, label, work, images=None, key=None, integrals=None):
    """Only a converged density can seed a new, independent RHF solve."""
    if images is not None and images.points:
        image = images.point(key, label, mol)
        if image is not None:
            return image
    for dm in ([None] if seed is None else [seed, None]):
        mf = scf.RHF(mol)
        mf.chkfile = None
        mf.conv_tol, mf.conv_tol_grad, mf.max_cycle = SCF_TOL, GRAD_TOL, 100
        mf.check_convergence = _scf_converged
        initial = dm
        if initial is None and not mol.charge:
            initial = _gradient_helper()[1]()["_indexed_minao"](mf)
        mf.kernel(dm0=initial)
        work["scfCycles"] += int(mf.cycles)
        if mf.converged and np.isfinite(mf.e_tot):
            work["seededSCF"] += int(dm is not None)
            break
        if dm is not None:
            work["freshRetries"] += 1
    else:
        raise RuntimeError(f"RHF convergence failed at {label}.")
    gap = float(mf.mo_energy[mf.mo_occ == 0].min() - mf.mo_energy[mf.mo_occ > 0].max())
    if not math.isfinite(gap) or gap <= 0:
        raise RuntimeError(f"Invalid RHF orbital gap at {label}.")
    post = mp.MP2(mf)
    post.kernel(with_t2=True)
    work["mp2Evaluations"] = work.get("mp2Evaluations",0) + 1
    dm = mf.make_rdm1()
    if not math.isfinite(post.e_tot):
        raise RuntimeError(f"Non-finite MP2 energy at {label}.")
    if images is not None:
        g = images.lookup(key, label, float(post.e_tot), gap, dm, mf.get_ovlp)
        if g is not None:
            return float(post.e_tot), g, dm, gap
    # Keep the full response at each point that needs a new gradient.
    # Bind the residual-checked solver only to this gradient.
    response = _Response()
    evaluate, _ = _gradient_helper()
    if integrals is None or not integrals.enabled:
        gradient = evaluate(post.nuc_grad_method(), response)
    else:
        previous = vars(mol).get("intor")
        mol.intor = integrals.reader(mol)
        try:
            gradient = evaluate(post.nuc_grad_method(), response)
        finally:
            if previous is None:
                del mol.intor
            else:
                mol.intor = previous
    if response.residual is None:
        raise RuntimeError("PySCF MP2 gradient did not use the checked orbital response.")
    work["maxResponseResidual"] = max(response.residual, work["maxResponseResidual"])
    work["responseProducts"] = work.get("responseProducts", 0) + response.products
    work["directResponses"] = work.get("directResponses", 0) + int(response.path == "ao-pair")
    if not np.isfinite(gradient).all():
        raise RuntimeError(f"Non-finite MP2 energy or gradient at {label}.")
    work["gradientEvaluations"] += 1
    if images is not None:
        images.remember(key, mol.atom_coords(), label, float(post.e_tot), gap, dm, gradient, mf)
    return float(post.e_tot), gradient, dm, gap


def _stencil(mol, ids, step, seed, energy, work, images=None, integrals=None):
    xyz = mol.atom_coords()
    block = np.empty((len(ids), len(ids)))
    diagonal = np.empty(len(ids))
    min_gap = math.inf
    if images is not None:
        images.start(ids, step)
    for j, index in enumerate(ids):
        energies, gradients = [], []
        for offset in (step, -step):
            frame = xyz.copy()
            frame.flat[index] += offset
            moved = index // 3
            dist = np.linalg.norm(frame - frame[moved], axis=1)
            dist[moved] = np.inf
            _require(dist.min() * lib.param.BOHR >= .05, "Displaced atoms overlap.")
            displaced = mol.set_geom_(frame, unit="Bohr", inplace=False)
            label = f"atom {moved} {'xyz'[index%3]} {offset:+g} bohr"
            key = (index, 1 if offset>0 else -1)
            e, g, _, gap = _point(displaced, seed, label, work, images, key, integrals)
            min_gap = min(min_gap, gap)
            gradients.append(g.ravel()[ids])
            energies.append(e - energy)
        block[:, j] = (gradients[0] - gradients[1]) / (2*step)
        diagonal[j] = sum(energies) / step**2
    return block, diagonal, min_gap


def calculate(job):
    start = perf_counter()
    keys = {"kind", "molecule", "coordinates", "stepBohr", "toleranceHaBohr2", "reuseDensity", "threads",
            "cartesianSymmetry", "reuseGradientIntegrals", "reuseSymmetryPoints", "maxRefinements"}
    _require(type(job) is dict and job.get("kind") == "mp2Derivatives" and set(job) <= keys,
             "Use a conventional mp2Derivatives job with supported options.")
    spec = job.get("molecule")
    _require(type(spec) is dict and "atoms" in spec and
             set(spec) <= {"atoms", "basis", "charge", "multiplicity", "atomBasis", "elementBasis"},
             "Provide an Aether molecule in angstrom.")
    mult = spec.get("multiplicity", 1)
    _require(type(mult) is int and mult == 1, "Only closed-shell singlets are supported.")
    step = job.get("stepBohr", .01)
    tol = job.get("toleranceHaBohr2", 1e-4)
    reuse = job.get("reuseDensity", True)
    cache = job.get("reuseGradientIntegrals", True)
    _require(type(cache) is bool, "reuseGradientIntegrals must be boolean.")
    points = job.get("reuseSymmetryPoints", False)
    _require(type(points) is bool, "reuseSymmetryPoints must be boolean.")
    symmetry = job.get("cartesianSymmetry", points)
    _require(type(symmetry) is bool, "cartesianSymmetry must be boolean.")
    _require(not points or (symmetry and reuse), "Point reuse requires cartesianSymmetry and reuseDensity.")
    threads = job.get("threads", 1)
    _require(type(step) in (int, float) and .0001 <= step <= .1, "stepBohr must be 0.0001–0.1.")
    refinements = job.get("maxRefinements", 0)
    _require(type(refinements) is int and 0 <= refinements <= 4, "maxRefinements must be an integer from 0 to 4.")
    _require(type(tol) in (int, float) and math.isfinite(tol) and tol > 0,
             "toleranceHaBohr2 must be finite and positive.")
    _require(type(reuse) is bool, "reuseDensity must be boolean.")
    _require(type(threads) is int and 1 <= threads <= 64, "threads must be an integer from 1 to 64.")

    Molecule = _molecule_type()
    molecule = Molecule(**{k:v for k,v in spec.items() if k != "multiplicity"})
    coords, ids = _selection(job, len(molecule.xyz))
    k = len(ids)
    work = dict(gradientEvaluations=0, scfCycles=0, seededSCF=0, freshRetries=0, maxResponseResidual=0.,
                fullGradientEvaluations=1+4*(3*len(molecule.xyz)), energyStencilPoints=1+4*k*k)
    with lib.with_omp_threads(threads):
        mol = molecule.build(1)
        _require(0 < mol.nelectron//2 < mol.nao, "MP2 needs occupied and virtual orbitals.")
        integrals = _GradientIntegrals(mol, work) if cache and mol.natm>=6 else None
        energy, grad, dm, gap = _point(mol, None, "center", work, integrals=integrals)
        strict_step = max(.0001, step / 2**refinements)
        images = _GradientImages(molecule, mol, dm, grad, tol, strict_step, work, points) if symmetry else None
        seed = dm if reuse else None
        coarse, diag1, gap1 = _stencil(mol, ids, step, seed, energy, work, images, integrals)
        for i in range(refinements + 1):
            fine, diag2, gap2 = _stencil(mol, ids, step/2, seed, energy, work, images, integrals)
            # Audit unsymmetrized blocks before accepting any refinement.
            rich = (4*fine - coarse) / 3
            energy_diag = (4*diag2 - diag1) / 3
            delta = float(np.max(np.abs(coarse - fine)))
            asym = float(np.max(np.abs(rich - rich.T)))
            disagreement = float(np.max(np.abs(energy_diag - np.diag(rich))))
            ok = max(delta, asym, disagreement) <= tol
            if refinements:
                work.setdefault("stepChecks", []).append(dict(
                    stepBohr=step, maxChangeHaBohr2=delta, maxAsymmetryHaBohr2=asym,
                    maxDiagonalErrorHaBohr2=disagreement, minGapHa=min(gap, gap1, gap2), passed=ok))
            # Only a truncation failure warrants a smaller step. Do not
            # try to shrink away inconsistent electronic states or noise.
            if (ok or i == refinements or step/2 < .0001 or max(asym, disagreement) > tol
                    or (i and delta >= work["stepChecks"][-2]["maxChangeHaBohr2"])):
                break
            step /= 2
            coarse, diag1, gap1 = fine, diag2, gap2
        if refinements:
            work["fullGradientEvaluations"] += i*6*mol.natm
            work["energyStencilPoints"] += i*2*k*k
    warnings = ["Numerical derivative checks do not establish basis convergence or RHF state stability."]
    if points and images.audit["reused"]:
        warnings.append("Exact symmetry images share MP2 energies and gradients. Target RHF states passed a fresh Fock check. Equivalent displacements are not independent checks.")
    elif symmetry and images.stats["reusedGradients"]:
        warnings.append("Symmetry-related gradients share a response calculation. Each displaced RHF state and MP2 energy was computed independently.")
    if k < 3*mol.natm:
        warnings.append("Selected Cartesian block with other coordinates fixed. No full vibrational spectrum.")
    if not ok:
        warnings.append("Derivative checks exceed tolerance. Inspect steps, electronic state and precision.")
    work["seconds"] = perf_counter() - start
    return dict(format="aether.mp2-derivatives.v1", kind="mp2Derivatives",
                engine="PySCF · RHF-MP2", pyscf=pyscf.__version__, settings=job,
                summary=f"MP2 · {k} Cartesian coordinates · {work['gradientEvaluations']} gradients · "
                        f"{'converged' if ok else 'unresolved'}",
                status="converged" if ok else "unresolved", warnings=warnings, converged=ok,
                physicalConvergence="unresolved", energyHa=energy, gradientHaBohr=grad.tolist(),
                coordinates=coords, hessianHaBohr2=((rich + rich.T)/2).tolist(), work=work,
                convergence=dict(stepsBohr=[step, step/2], toleranceHaBohr2=tol, maxChangeHaBohr2=delta,
                                 maxAsymmetryHaBohr2=asym, maxDiagonalErrorHaBohr2=disagreement,
                                 energyDiagonalHaBohr2=energy_diag.tolist(), minGapHa=min(gap, gap1, gap2)))


if __name__ == "__main__":
    try:
        result = calculate(json.load(sys.stdin))
        print(json.dumps(result, allow_nan=False))
        sys.exit(0 if result["converged"] else 1)
    except Exception as exc:
        print(json.dumps(dict(status="error", error=str(exc))))
        sys.exit(2)
