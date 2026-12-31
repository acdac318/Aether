"""Shared fitted-integral core for molecular HF and DFT.

numpy plus the integral, grid and functional libraries that PySCF already installs. Nothing to compile. When the small
library of rust/fitted is present (native.py), it takes over the three-centre integrals and their derivatives, orbital
values, grid weights and the densities, potentials and forces on the grid.

    mf, field = solve(mf)             # any RHF, UHF, RKS or UKS object of PySCF, replaces mf.kernel()
    g = gradient(mf, field)           # analytic nuclear gradient
    optimise(mf)                      # minimum of the accurate surface with one or two accurate gradients

1. One tensor B(mn,Q), with (mn|kl) = sum_Q B(mn,Q) B(kl,Q), replaces the four-index integrals. Its rows are the
   significant AO pairs, so the packed and screened tensor goes straight into matrix products. FP64 while it fits in
   memory, then FP32.
2. Iterate on that cheap operator with a coarse grid. Evaluate the accurate operator (large fitting set, requested grid,
   FP64) once, keep the difference fixed and finish on the cheap operator. The remaining error is quadratic in the
   later density change and proportional to the difference between the two operators.
3. The accurate operator is needed only in the rows of the occupied orbitals, so its cost follows the electrons.
"""
import contextlib, functools, os, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import scipy.linalg as sl
from pyscf import df, dft, gto, lib, scf
from pyscf.scf import _vhf
from . import native

SMALL, LARGE = "def2-universal-jkfit", "accurate"
F4 = np.float32


def _blas():
    """Thread setter of the OpenBLAS that numpy loaded, or None for another library."""
    import ctypes, glob
    root = os.path.dirname(np.__file__)
    for path in glob.glob(root+"/../numpy.libs/*openblas*")+glob.glob(root+"/.dylibs/*openblas*"):
        f = ctypes.CDLL(path)
        for name in ("scipy_openblas_set_num_threads64_", "scipy_openblas_set_num_threads", "openblas_set_num_threads64_", "openblas_set_num_threads"):
            if hasattr(f, name):
                return getattr(f, name)


BLAS, POOL, ATOMS, TEAM = _blas(), {}, {}, [0]


def cores():
    return TEAM[0] or lib.num_threads()


@contextlib.contextmanager
def team(n):
    """Matrices of small molecules (n < 200) stay on one BLAS and OpenMP thread, where waiting for other threads costs
    more than the work. Grid tiles and the native kernels still use every core."""
    if n >= 200 or TEAM[0] or BLAS is None or lib.num_threads() == 1:
        yield
        return
    TEAM[0] = k = lib.num_threads()
    BLAS(1); lib.num_threads(1)
    try:
        yield
    finally:
        TEAM[0] = 0; BLAS(k); lib.num_threads(k)


def small_alone(f):
    @functools.wraps(f)
    def run(mf, *a, **k):
        with team(mf.mol.nao):
            return f(mf, *a, **k)
    return run


def each(work, n):
    """work(slice) over range(n) on all cores, with one BLAS thread each."""
    k = lib.num_threads()
    if BLAS is None or k == 1:                               # also for small molecules, see team
        return [work(slice(0, n))]
    pool = POOL.setdefault(k, ThreadPoolExecutor(k))
    cut = np.unique(np.linspace(0, n, min(n, 4*k)+1).astype(int))
    BLAS(1)
    try:
        return list(pool.map(work, [slice(a, b) for a, b in zip(cut[:-1], cut[1:])]))
    finally:
        BLAS(k)


def spread(work, n):
    """[work(0), ..., work(n-1)] on all cores, one BLAS and one OpenMP thread each."""
    threads, inside = cores(), lib.num_threads()
    if BLAS is None or threads == 1:
        return [work(k) for k in range(n)]
    def alone(k):
        lib.num_threads(1)                                   # affects this Python thread only
        return work(k)
    BLAS(1)
    try:
        return list(POOL.setdefault(threads, ThreadPoolExecutor(threads)).map(alone, range(n)))
    finally:
        BLAS(inside); lib.num_threads(inside)


def ladder(shells, beta, top):
    """Even-tempered fitting shells l <= top that cover the products of the orbital shells of one element.
    Tight core s functions matter only for l = 0: the higher shells stop at four times the largest p, d, f exponent.
    p and d shells are kept even on atoms with s functions only, where they describe the bonds."""
    low, high, out = {}, {}, []
    for l, *rows in shells:
        e = [r[0] for r in rows if not isinstance(r, int)]
        low[l], high[l] = min(low.get(l, 1e99), min(e)), max(high.get(l, 0.), max(e))
    outer = 4*max((e for l, e in high.items() if l), default=1.)
    for l in range(min(top, max(2, 2*max(low)))+1):
        pairs = [(a, b) for a in low for b in low if abs(a-b) <= l <= a+b]
        a = min((low[a]+low[b] for a, b in pairs), default=2*min(low.values()))
        b = max((high[a]+high[b] for a, b in pairs), default=outer)
        b = max(min(b, outer) if l else b, 1.01*a)
        out += [[l, [a*beta**k, 1.]] for k in range(int(np.ceil(np.log(b/a)/np.log(beta)))+1)]
    return out


@functools.lru_cache(None)
def library(name, element):
    """Fitting shells of a named set, or None."""
    try:
        return gto.basis.load(name, element)
    except Exception:
        return None


def auxiliary(mol, name):
    """Fitting set by name. "accurate" joins an even-tempered s, p, d ladder of ratio 1.8 (it fits the density) with the
    f and higher shells of cc-pVQZ-JKFIT (they fit exchange). Elements a set lacks get an even-tempered set."""
    basis = {}
    for i in range(mol.natm):
        el = mol.atom_symbol(i)
        if el in basis:
            continue
        own, known = mol._basis[el], library("cc-pvqz-jkfit" if name == "accurate" else name, mol.atom_pure_symbol(i))
        if known is None:
            basis[el] = ladder(own, 1.8, 6)
        else:
            basis[el] = ladder(own, 1.8, 2)+[s for s in known if s[0] > 2] if name == "accurate" else known
    return df.addons.make_auxmol(mol, basis)


class Fitted:
    """Fitted integrals of the kernel a/r + b erf(w r)/r.
    keep=True stores B. Otherwise every pass streams raw (mn|Q) in FP64 and the metric acts on occupied pairs."""
    def __init__(self, mol, name=SMALL, kernel=(1., 0., 0.), keep=True, cut=1e-10):
        self.mol, self.aux, self.kernel, self.n = mol, auxiliary(mol, name), kernel, mol.nao
        self.q, self.b, self.buffer, loc = self.aux.nao, None, None, mol.ao_loc_nr()
        # significant AO pairs m >= n, and for every AO the rows of its pairs
        bound = _vhf._VHFOpt(mol, "int2e", "CVHFnrs8_prescreen", "CVHFnr_int2e_q_cond").q_cond
        shell = np.repeat(np.arange(mol.nbas), np.diff(loc))
        big = bound[shell[:, None], shell] > cut
        self.i, self.j = np.nonzero(np.tril(big | big.T))
        self.low = sl.cholesky(self.integrals(lambda m, x: x.intor("int2c2e")), lower=True, overwrite_a=True, check_finite=False)
        self.fast = native.Kernels(mol, self.aux, kernel, cores()) if native.supports(mol, self.aux) else None
        if self.fast:
            self.pairs = self.fast.pairs(self.i, self.j)     # whole shell pairs, in the order of the kernel
            self.i, self.j = self.fast.index(self.pairs)
            use = self.i >= self.j
            self.i, self.j = self.i[use], self.j[use]
        self.set_rows()
        if keep:
            self.b, k = np.empty((len(self.i), self.q), float if 8e-6*len(self.i)*self.q < .3*mol.max_memory else F4), 0
            for t in (self.chunks(1.5e8) if self.fast else (t for _, _, t in self.shells(loc))):
                sl.blas.dtrsm(1., self.low, t.T, lower=1, overwrite_b=1)
                self.b[k:k+len(t)] = t; k += len(t)

    def set_rows(self):
        n = self.n
        place = np.full((n, n), -1); place[self.i, self.j] = place[self.j, self.i] = np.arange(len(self.i))
        self.row = [np.flatnonzero(p >= 0) for p in place]
        self.at = [p[r] for p, r in zip(place, self.row)]

    def chunks(self, room):
        """Raw (mn|Q) for consecutive groups of shell pairs, all Q, rows m >= n only (native kernel)."""
        size = np.concatenate(([0], np.cumsum(self.fast.size(self.pairs))))
        s = 0
        while s < len(self.pairs):
            e = max(s+1, int(np.searchsorted(size, size[s]+room/(8*self.q), "right"))-1)
            i, j, t = self.fast.integrals(self.pairs[s:e])
            yield t if (i >= j).all() else t[i >= j]
            s = e

    def integrals(self, f):
        a, b, w = self.kernel
        out = f(self.mol, self.aux) if a == 1 else a*f(self.mol, self.aux) if a else 0
        if b:
            with self.mol.with_range_coulomb(w), self.aux.with_range_coulomb(w):
                out = out+b*f(self.mol, self.aux)
        return out

    def raw(self, p, r, s, e, a, b):
        return self.integrals(lambda m, x: df.incore.aux_e2(m, x, "int3c2e", aosym="s1", shls_slice=(p, r, s, e, a, b)))

    def shells(self, loc):
        """Raw (mn|Q) in FP64 for consecutive rows m of the pair list, all Q."""
        nb, s = self.mol.nbas, 0
        room = max(8, int(4e8/(8*self.n*self.q)))
        for e in range(1, nb+1):
            if e == nb or loc[e+1]-loc[s] > room:
                x = self.raw(0, e, s, e, 0, self.aux.nbas).transpose(2, 1, 0)    # [Q, m, n], C order
                a, b = np.searchsorted(self.i, (loc[s], loc[e]))
                flat, at = x.reshape(self.q, -1), (self.i[a:b]-loc[s])*loc[e]+self.j[a:b]
                t = np.empty((b-a, self.q))
                each(lambda k: np.copyto(t[k], flat[:, at[k]].T), b-a)
                yield a, b, t
                s = e

    def fits(self):
        """Raw (mn|Q) in FP64 for blocks of Q, all pairs."""
        nb, loc, s = self.mol.nbas, self.aux.ao_loc_nr(), 0
        room = max(16, min(384, int(6e8//(8*self.n**2))))
        tri = self.i*(self.i+1)//2+self.j
        for e in range(1, len(loc)):
            if e == len(loc)-1 or loc[e+1]-loc[s] > room:
                x = self.integrals(lambda m, y: df.incore.aux_e2(m, y, "int3c2e", aosym="s2ij", shls_slice=(0, nb, 0, nb, s, e))).T
                t = np.empty((len(tri), loc[e]-loc[s]))
                each(lambda k: np.copyto(t[k], x[:, tri[k]].T), len(tri))
                yield loc[s], loc[e], t
                s = e

    def half(self, c, memo=None):
        """(n i|Q) for the columns i of c, as [n, i, Q]. With a memo only the change of c is transformed and added in
        FP64, so the rounding of an FP32 tensor fades as the orbitals settle."""
        if self.b is not None and self.b.dtype == float:
            x = self.buffer if self.buffer is not None and self.buffer.shape[1] == c.shape[1] else np.empty((self.n, c.shape[1], self.q))
            def work(k):
                for m in range(k.start, k.stop):
                    np.matmul(c[self.row[m]].T, self.b[self.at[m]], out=x[m])
            each(work, self.n)
            self.buffer = x
            return x
        old = memo.get("c") if memo else None
        more = old is not None and old.shape == c.shape
        x = memo["x"] if more else np.zeros((self.n, c.shape[1], self.q))
        def add(t, d, p, r):
            d = d.astype(t.dtype)
            def work(k):
                for m in range(k.start, k.stop):
                    x[m, :, p:r] += d[self.row[m]].T @ t[self.at[m]]
            each(work, self.n)
        if self.b is not None:
            add(self.b, c-old if more else c, 0, self.q)
        elif self.fast:
            k = 0
            for t in self.chunks(2.5e8):
                i, j = self.i[k:k+len(t)], self.j[k:k+len(t)]; k += len(t)
                off = np.flatnonzero(i != j)
                own, mate, row = np.concatenate((i, j[off])), np.concatenate((j, i[off])), np.concatenate((np.arange(len(t)), off))
                order = np.argsort(own, kind="stable"); own, mate, row = own[order], mate[order], row[order]
                cut = np.searchsorted(own, np.arange(self.n+1))
                def work(k):
                    for m in range(k.start, k.stop):
                        q = slice(cut[m], cut[m+1])
                        if q.stop > q.start:
                            x[m] += c[mate[q]].T @ t[row[q]]
                each(work, self.n)
        else:
            for p, r, t in self.fits():
                add(t, c, p, r)
        if memo is not None:
            memo.update(c=c.copy(), x=x)
        return x

    def metric(self, y):
        """Apply the inverse metric to raw integrals y[..., Q]."""
        return sl.cho_solve((self.low, True), y.reshape(-1, self.q).T, check_finite=False).T.reshape(y.shape)

    def coulomb(self, d, memo):
        """J of the density d from B, updated from the previous density so that rounding fades."""
        old = memo.get("d")
        step = d if old is None else d-old
        v = self.b @ ((step[self.i, self.j]*(2.-(self.i == self.j))).astype(self.b.dtype) @ self.b)
        j = np.zeros_like(d); j[self.i, self.j] = j[self.j, self.i] = v
        memo.update(d=d, j=j if old is None else memo["j"]+j)
        return memo["j"]


def points(mol, like, level=None):
    """PySCF grid with the settings of `like`, its weights evaluated tile by tile on all cores."""
    g = like.__class__(mol)
    for k in ("atom_grid", "radi_method", "becke_scheme", "atomic_radii", "radii_adjust", "prune", "level"):
        setattr(g, k, getattr(like, k))
    if level is not None:
        g.level = level
    if not native.LIB or g.becke_scheme is not dft.gen_grid.original_becke:
        return g.build()
    c = Cells(g)
    w = c.v*native.partition(c.x, c.far, c.shift, c.r, c.home, cores())
    keep = np.flatnonzero(np.abs(w) > 1e-14)                 # neighbouring points stay together
    box = np.floor((c.r[keep]-c.r.min(0))/2.5).astype(np.int64); m = box.max(0)+1
    keep = keep[np.argsort((box[:, 0]*m[1]+box[:, 1])*m[2]+box[:, 2], kind="stable")]
    g.coords, g.weights, g.cells, g.order = c.r[keep], w[keep], c, keep
    return g


class Functional:
    """Exchange-correlation energy and matrix on one grid. keep=True holds the AO values."""
    def __init__(self, mf, grids, keep):
        self.mol, self.ni, self.xc, self.grids = mf.mol, mf._numint, mf.xc, grids
        self.kind = self.ni._xc_type(mf.xc)
        self.nv = {"HF": 0, "LDA": 1, "GGA": 4, "MGGA": 5}[self.kind]
        self.size, self.tiles = 2048, {} if keep and self.nv else None
        self.fast = native.Kernels(self.mol, threads=cores()) if native.supports(self.mol) else None
        self.whole = native.Grid(self.fast, grids.coords, int(self.nv > 1) if keep else -1) if self.fast and self.nv else None

    def tile(self, k, deriv=None, xyz=None):
        """AO values (and derivatives) [component, function, point] of the functions that matter on tile k."""
        if self.tiles is not None and k in self.tiles:
            return self.tiles[k]
        p = slice(k*self.size, (k+1)*self.size)
        deriv = int(self.nv > 1) if deriv is None else deriv
        xyz, weights = (self.grids.coords[p], self.grids.weights[p]) if xyz is None else (xyz, None)
        if self.fast:
            at, ao = self.fast.values(xyz, deriv)
        else:
            ao = self.ni.eval_ao(self.mol, xyz, deriv=deriv, cutoff=1e-12)
            ao = np.swapaxes(ao.reshape(-1, *ao.shape[-2:]), 1, 2)
            at = np.flatnonzero(np.abs(ao[0]).max(axis=1) > 1e-10)
            ao = ao[:, at]
        out = at, ao, weights
        if self.tiles is not None:
            self.tiles[k] = out
        return out

    def run(self, work, n=None):
        """work(k) for every tile, the results in order."""
        return spread(work, n or -(-self.grids.weights.size//self.size))

    def density(self, ao, cs, occ):
        """rho, its gradient and tau per spin from the occupied orbitals."""
        m = min(4, self.nv)
        rho = np.zeros((len(cs), self.nv, ao.shape[2]))
        for s, (c, n) in enumerate(zip(cs, occ)):
            p = [(c*np.sqrt(n)).T @ ao[a] for a in range(m)]
            rho[s, 0] = np.einsum("ig,ig->g", p[0], p[0])
            for a in range(1, m):
                rho[s, a] = 2*np.einsum("ig,ig->g", p[a], p[0])
                if self.nv > 4:
                    rho[s, 4] += .5*np.einsum("ig,ig->g", p[a], p[a])
        return rho

    def weights(self, rho, wt):
        """Energy and weighted potential."""
        with lib.with_omp_threads(cores() if len(wt) > 20000 else 1):
            e, u = self.ni.eval_xc_eff(self.xc, rho if len(rho) > 1 else rho[0], deriv=1, xctype=self.kind)[:2]
        return float(np.dot(rho[:, 0].sum(0)*wt, e)), (u*wt).reshape(rho.shape)

    def __call__(self, cs, occ):
        n = len(cs[0])
        if not self.nv:
            return 0., [np.zeros((n, n)) for _ in cs]
        if self.whole:
            e, u = self.weights(self.whole.density(self.nv, cs, occ), self.grids.weights)
            return e, self.whole.potential(u)
        def work(k):
            at, ao, wt = self.tile(k)
            exc, u = self.weights(self.density(ao, [c[at] for c in cs], occ), wt)
            out = []
            for u in u:
                b = ao[0]*(.5*u[0])
                for a in range(1, min(4, self.nv)):
                    b += ao[a]*u[a]
                q = ao[0] @ b.T
                if self.nv > 4:
                    for a in (1, 2, 3):
                        q += ao[a] @ (ao[a]*(.25*u[4])).T
                out.append(q+q.T)
            return at, exc, out
        total, v = 0., [np.zeros((n, n)) for _ in cs]
        for at, exc, out in self.run(work):
            total += exc
            for a, q in zip(v, out):
                a[np.ix_(at, at)] += q
        return total, v


def blend(s, c, r):
    """Symmetric matrix whose rows along the orbitals c equal r and whose remaining block is zero."""
    p, e = s @ c, r @ c
    a = p @ (r-.25*(e+e.T) @ p.T)
    return a+a.T


class Field:
    """Everything a method needs for one molecule: integrals, grids, exchange fractions."""
    def __init__(self, mf, small=SMALL, coarse=0):
        mol, self.mf, self.s, self.h = mf.mol, mf, mf.get_ovlp(), mf.get_hcore()
        self.rks, self.ks = isinstance(mf, (scf.hf.RHF, dft.rks.RKS)), isinstance(mf, dft.rks.KohnShamDFT)
        self.ne, self.w = ([mol.nelectron//2], 2.) if self.rks else (list(mol.nelec), 1.)
        self.a, self.kernel = 1., (1., 0., 0.)
        self.cheap = self.fine = lambda cs, occ: (0., [0.]*len(cs))
        if self.ks:
            w, alpha, hyb = mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=mol.spin)
            self.a, self.kernel = (1., (hyb, alpha-hyb, w)) if w else (hyb, self.kernel)
            if mf.grids.coords is None:
                mf.grids = points(mol, mf.grids)
            self.cheap, self.fine = Functional(mf, points(mol, mf.grids, coarse), True), Functional(mf, mf.grids, False)
        self.coul = Fitted(mol, small)
        self.exch = self.coul if not self.kernel[1] else Fitted(mol, small, self.kernel)
        self.memo = [{}, {}, {}]

    def split(self, name):
        """Fitted sets for J and for K, streamed."""
        j = Fitted(self.mf.mol, name, keep=False)
        return j, j if not self.kernel[1] else Fitted(self.mf.mol, name, self.kernel, False)

    def fock(self, cs, occ, dens):
        """J, exchange matrices (with their fraction) and energies of the cheap operator."""
        j = self.coul.coulomb(sum(dens), self.memo[2])
        k, ek = [0.*j for _ in cs], 0.
        for s, (c, n) in enumerate(zip(cs, occ)):
            if self.a and len(n):
                x = self.exch.half(c*np.sqrt(n/self.w), self.memo[s] if self.exch.b.dtype == F4 else None).reshape(len(c), -1)
                k[s] = -self.a*(x @ x.T)
                ek += .5*np.sum(k[s]*dens[s])
        return j, k, .5*np.sum(j*sum(dens)), ek

    def rows(self, name, cs, occ, whole=False):
        """J + K of the accurate operator with its energies: rows C^T F of the occupied orbitals, or whole matrices
        (needed when virtual orbitals must be accurate as well)."""
        coul, exch = self.split(name)
        fit, ek, half, out = 0., 0., [], []
        for c, n in zip(cs, occ):
            o, k = len(n), 0.
            for t in {id(q): q for q in (coul,)+((exch,) if self.a else ())}.values():
                x = t.half(c)
                y = c.T @ x.reshape(len(c), -1)                                # (i j|Q)
                z = None
                if t is exch and self.a:
                    z = t.metric(y.reshape(o, o, -1))
                    ek -= .5*self.a*self.w*np.einsum("ijq,ijq,i,j->", y.reshape(z.shape), z, n/self.w, n/self.w, optimize=True)
                    if not whole:
                        k = -self.a*(z*(n/self.w)[:, None]).reshape(o, -1) @ x.reshape(len(c), -1).T
                if t is coul:
                    fit = fit+(np.einsum("iiq,i->q", z, n) if z is not None else t.metric(np.einsum("iiq,i->q", y.reshape(o, o, -1), n)))
                    if not whole:
                        half.append(x)
                if whole and t is exch and self.a:
                    x = (x*np.sqrt(n/self.w)[:, None]).reshape(-1, t.q)
                    x = sl.blas.dtrsm(1., t.low, x.T, lower=1, overwrite_b=1).T.reshape(len(c), -1)
                    k = -self.a*(x @ x.T)
                del x
            out.append(k)
        if whole:
            j, v, k = np.zeros((len(cs[0]),)*2), [], 0
            for t in coul.chunks(2.5e8) if coul.fast else (t for _, _, t in ()):
                v.append(t @ fit)
            if coul.fast:
                v = np.concatenate(v)
            else:
                v = sum(t @ fit[p:r] for p, r, t in coul.fits())
            j[coul.i, coul.j] = j[coul.j, coul.i] = v
            dens = sum((c*n) @ c.T for c, n in zip(cs, occ))
            return [j+a for a in out], .5*np.sum(j*dens), ek
        j = [(x @ fit).T for x in half]
        ej = .5*sum(np.einsum("im,mi,i->", a, c, n) for a, c, n in zip(j, cs, occ))
        return [a+b for a, b in zip(j, out)], ej, ek


def start(field, dm):
    """Natural orbitals of a guess density."""
    e, u = np.linalg.eigh(field.s)
    keep = e > 1e-7*e[-1]
    x, half = u[:, keep]/np.sqrt(e[keep]), (u*np.sqrt(np.maximum(e, 0))) @ u.T
    cs, occ = [], []
    for d in ([dm] if field.rks else dm):
        n, v = np.linalg.eigh(half @ d @ half)
        cs.append(x @ (x.T @ half @ v[:, n > 1e-4])); occ.append(n[n > 1e-4])
    return x, cs, occ


@small_alone
def solve(mf, dm0=None, tight=True, tol=1e-5, cycles=80, coarse=0, small=SMALL, large=LARGE, switch=2e-3, moved=None, virtuals=False, log=None, *, energy_tol=None):
    """Converge mf. tight=True removes the fitting error of the small set. Kohn-Sham always ends on mf.grids.
    virtuals=True makes the unoccupied levels as accurate as the occupied ones (MP2, coupled cluster).
    moved is the density change after which the grid correction is taken again. Meta-GGA potentials differ so much between
    grids that a stale correction shifts M06-L gradients by 1e-4 Ha/bohr, so theirs always belongs to the final density."""
    t0 = time.perf_counter()
    note = (lambda *a: print(f"{time.perf_counter()-t0:7.2f} s", *a, flush=True)) if log else (lambda *a: None)
    field = Field(mf, small, coarse)
    if moved is None:
        moved = 0. if field.ks and field.fine.nv > 4 else 5e-3
    s, h, nuc, ne, w = field.s, field.h, mf.energy_nuc(), field.ne, field.w
    note(f"integrals, {len(field.coul.i)} pairs x {field.coul.q}, {field.coul.b.nbytes/1e6:.0f} MB")
    x, cs, occ = start(field, mf.get_init_guess() if dm0 is None else np.asarray(dm0))
    sx, fresh = s @ x, False
    note("guess")
    single = field.coul.b.dtype == F4                        # an FP32 tensor needs one FP64 pass for the energy
    zero, stage, history, seen, trace = [0.*h for _ in cs], not (tight or field.ks or single), [], None, []
    fit, grid = (zero, 0.), (zero, 0.)                       # corrections (matrices, constant) of the integrals and the grid
    along = lambda a: float(sum(np.sum(p*q) for p, q in zip(a, dens)))
    def regrid():
        e, u = field.fine(cs, occ)
        u = [p-q for p, q in zip(u, v)]
        return u, e-exc-along(u)
    for it in range(cycles):
        dens = [(c*n) @ c.T for c, n in zip(cs, occ)]
        j, k, ej, ek = field.fock(cs, occ, dens)
        exc, v = field.cheap(cs, occ)
        fock = [h+j+a+b for a, b in zip(k, v)]
        cost = lambda: nuc+float(np.sum(sum(dens)*h))+ej+ek+exc+along(fit[0])+fit[1]+along(grid[0])+grid[1]
        error = lambda: max(np.abs(g-g.T).max() for g in (x.T @ ((f+a+b) @ (d @ sx)) for f, a, b, d in zip(fock, fit[0], grid[0], dens)))
        big = error()
        note(f"cycle {it+1:2d}  E {cost():.10f}  error {big:.1e}")
        if not stage and it and big < switch:
            # one evaluation of the accurate operator, then only its difference from the cheap one is kept
            if tight or single:
                r, gj, gk = field.rows(large if tight else small, cs, occ, virtuals)
                u = [p-j-q for p, q in zip(r, k)] if virtuals else [blend(s, c, p-c.T @ (j+q)) for c, p, q in zip(cs, r, k)]
                fit = u, gj+gk-ej-ek-along(u)
            if field.ks:
                grid, seen = regrid(), dens
            stage, fresh, big, was = True, True, error(), nuc+float(np.sum(sum(dens)*h))+ej+ek+exc
            trace = [e+cost()-was for e in trace]
            note(f"accurate operator, E {cost():.10f}  error {big:.1e}")
        elif seen is not None and big < tol and max(np.abs(sx.T @ (a-b) @ sx).max() for a, b in zip(dens, seen)) > moved:
            # the density has moved too far for the first grid correction
            grid, seen, fresh = regrid(), dens, True
            big = error()
            note(f"grid correction repeated, E {cost():.10f}  error {big:.1e}")
        trace.append(cost())
        # A residual alone does not certify the user-requested energy tolerance.
        if it and big < tol and stage and (energy_tol is None or abs(trace[-1]-trace[-2]) < energy_tol):
            break
        history = history[-7:]+[[fock, dens, None]]
        for q in history if fresh else history[-1:]:
            g = [x.T @ ((f+a+b) @ (d @ sx)) for f, a, b, d in zip(q[0], fit[0], grid[0], q[1])]
            q[2] = np.concatenate([(a-a.T).ravel() for a in g])
        com, m, fresh = np.array([q[2] for q in history]), len(history), False
        # A zero commutator may still require one more energy check.
        scale = float(com[-1] @ com[-1])
        if scale == 0.:
            continue
        b = np.ones((m+1, m+1)); b[m, m] = 0; b[:m, :m] = com @ com.T/scale
        co = np.linalg.lstsq(b, np.eye(m+1)[m], rcond=1e-14)[0][:m]
        for i, n in enumerate(ne):
            f = sum(a*q[0][i] for a, q in zip(co, history))+fit[0][i]+grid[0][i]
            c = x @ np.linalg.eigh(x.T @ f @ x)[1][:, :n]
            if single and len(occ[i]) == n:                  # the rotation closest to the previous orbitals
                p, _, q = np.linalg.svd(c.T @ s @ cs[i]); c = c @ (p @ q)
            cs[i], occ[i] = c, np.full(n, w)
    else:
        raise RuntimeError("Fitted SCF did not converge")
    out = []
    for f, a, b, n in zip(fock, fit[0], grid[0], ne):
        e, v = np.linalg.eigh(x.T @ (f+a+b) @ x)
        out.append((e, x @ v, np.where(np.arange(len(e)) < n, w, 0.)))
    mf.mo_energy, mf.mo_coeff, mf.mo_occ = (q[0] if field.rks else np.array(q) for q in zip(*out))
    mf.converged, mf.e_tot, mf.cycles, field.trace = True, cost(), it+1, trace
    note("done")
    return mf, field


@small_alone
def gradient(mf, field, name=None):
    """Nuclear gradient of the fitted energy on mf.grids, with the response of the grid weights.
    name: a fitting set other than that of the field, streamed."""
    mol, n, w = mf.mol, mf.mol.nao, field.w
    c, e, o = ([np.asarray(a)] if field.rks else list(a) for a in (mf.mo_coeff, mf.mo_energy, mf.mo_occ))
    occ = [b[b > 0] for b in o]
    cs = [a[:, b > 0] for a, b in zip(c, o)]
    dens = [(a*b) @ a.T for a, b in zip(cs, occ)]
    weighted = sum((a*b*q[r > 0]) @ a.T for a, b, q, r in zip(cs, occ, e, o))
    owner = np.repeat(np.arange(mol.natm), np.diff(mol.aoslice_by_atom()[:, 2:]).ravel())
    g = mf.nuc_grad_method().grad_nuc(mol)
    def add(f):                                              # f[x, function], derivative with respect to its centre
        for x in range(3):
            g[:, x] += np.bincount(owner, f[x], mol.natm)
    # one-electron part
    core, d = mf.nuc_grad_method().hcore_generator(mol), sum(dens)
    for a in range(mol.natm):
        g[a] += np.einsum("xmn,mn->x", core(a), d)
    add(2*np.einsum("xmn,mn->xm", mol.intor("int1e_ipovlp", comp=3), weighted))
    # two-electron part: three-index and two-index densities
    coul, exch = (field.coul, field.exch) if name is None else field.split(name)
    for t in {id(q): q for q in (coul,)+((exch,) if field.a else ())}.values():
        fit, two, z = np.zeros(t.q), np.zeros((t.q, t.q)), []
        for a, b in zip(cs, occ):
            q = a*np.sqrt(b/w)
            y = (q.T @ t.half(q).reshape(n, -1)).reshape(-1, t.q).T
            y = sl.solve_triangular(t.low, y, lower=True, trans=1) if t.b is not None else sl.cho_solve((t.low, True), y)
            if t is coul:
                fit += w*np.trace(y.reshape(t.q, q.shape[1], -1), axis1=1, axis2=2)
            if t is exch and field.a:
                two += .5*field.a*w*(y @ y.T)
                z.append((q, y))
        two -= .5*np.outer(fit, fit)
        atom = np.repeat(np.arange(mol.natm), np.diff(t.aux.aoslice_by_atom()[:, 2:]).ravel())
        f = -2*np.einsum("xpq,pq->xp", t.integrals(lambda m, x: x.intor("int2c2e_ip1", comp=3)), two)
        for x in range(3):
            g[:, x] += np.bincount(atom, f[x], mol.natm)
        if t.fast:
            g += t.fast.derivatives(t.pairs, d, fit, [(q, y.T.reshape(q.shape[1], q.shape[1], -1), -field.a*w) for q, y in z])
            continue
        z = [(q, np.matmul(q, y.reshape(t.q, q.shape[1], -1))) for q, y in z]                                                # (Q|n j)
        for a, (s, r, p, q) in enumerate(t.aux.aoslice_by_atom()):
            size, at = max(8, int(2.5e8//(24*n*n))), t.aux.ao_loc_nr()
            while s < r:
                u = s+1
                while u < r and at[u+1]-at[s] <= size:
                    u += 1
                i3 = t.integrals(lambda m, x: df.incore.aux_e2(m, x, "int3c2e_ip1", aosym="s1", comp=3, shls_slice=(0, m.nbas, 0, m.nbas, s, u)))
                k = slice(at[s], at[u])
                part = np.zeros((3, n))
                def work(h):
                    h = slice(k.start+h.start, k.start+h.stop)
                    den = fit[h, None, None]*d
                    for v, y in z:
                        den = den-field.a*w*(y[h] @ v.T)
                    b = i3[:, :, :, h.start-k.start:h.stop-k.start]
                    return np.array([np.einsum("mnq,qnm->m", b[x], den) for x in range(3)])
                for v in each(work, k.stop-k.start):
                    part += v
                add(-2*part); g[a] += 2*part.sum(1)
                s = u
    if field.ks and field.fine.nv and field.fine.whole and hasattr(mf.grids, "order"):
        fx, grid = field.fine, mf.grids
        rho = fx.whole.density(fx.nv, cs, occ)
        with lib.with_omp_threads(cores()):
            en, v = fx.ni.eval_xc_eff(fx.xc, rho if len(rho) > 1 else rho[0], deriv=1, xctype=fx.kind)[:2]
        c, e = grid.cells, np.zeros(len(grid.cells.r))
        e[grid.order] = en*rho[:, 0].sum(0)*grid.weights
        g += fx.whole.force((v*grid.weights).reshape(rho.shape), cs, occ, c.home[grid.order])
        g += native.partition(c.x, c.far, c.shift, c.r, c.home, cores(), e)
    elif field.ks and field.fine.nv:
        fx = Functional(mf, mf.grids, False)
        cells, second = getattr(fx.grids, "cells", None) or Cells(fx.grids), ((4, 5, 6), (5, 7, 8), (6, 8, 9))
        def work(k):
            a, xyz, wt, response = cells.tile(k, fx.size)
            at, ao, _ = fx.tile(k, 1 if fx.nv == 1 else 2, xyz)
            small = [q[at] for q in cs]
            rho = fx.density(ao, small, occ)
            en, v = fx.ni.eval_xc_eff(fx.xc, rho if len(rho) > 1 else rho[0], deriv=1, xctype=fx.kind)[:2]
            f = np.zeros((3, n))
            for q, m, v in zip(small, occ, (v*wt).reshape(rho.shape)):
                psi = [q.T @ ao[x] for x in range(min(4, fx.nv))]
                h = (q*m) @ sum(p*u for p, u in zip(psi, v))
                for x in range(3):
                    f[x, at] -= 2*np.einsum("mg,mg->m", ao[x+1], h)
                for y in range(1, len(psi)):
                    h = (q*m) @ (psi[0]*v[y]+(.5*psi[y]*v[4] if fx.nv > 4 else 0.))
                    for x in range(3):
                        f[x, at] -= 2*np.einsum("mg,mg->m", ao[second[x][y-1]], h)
            r = response(en*rho[:, 0].sum(0)*wt)
            r[a] -= f.sum(1)                                 # the points of atom a move with it
            return f, r
        for f, r in fx.run(work, cells.tiles(fx.size)):
            add(f); g += r
    return g


class Cells:
    """Becke cells of a PySCF grid and the derivative of their weights."""
    def __init__(self, grids):
        mol = grids.mol
        table = {}
        for i in range(mol.natm):
            el = mol.atom_symbol(i)
            key = el, mol.atom_nelec_core(i), grids.level, str(grids.atom_grid), grids.radi_method, grids.prune
            if key not in ATOMS:
                ATOMS[key] = grids.gen_atomic_grids(mol, grids.atom_grid, grids.radi_method, grids.level, grids.prune)[el]
            table[el] = ATOMS[key]
        self.x = mol.atom_coords()
        parts = [table[mol.atom_symbol(i)] for i in range(mol.natm)]
        self.home = np.repeat(np.arange(mol.natm, dtype=np.uint32), [len(p[1]) for p in parts])
        self.r, self.v = np.concatenate([p[0]+x for p, x in zip(parts, self.x)]), np.concatenate([p[1] for p in parts])
        self.cut = np.concatenate(([0], np.flatnonzero(np.diff(self.home))+1, [len(self.home)]))
        n, move = mol.natm, grids.radii_adjust
        move = move(mol, grids.atomic_radii) if move else None
        self.shift = np.array([[move(i, j, 0.) if move and i != j else 0. for j in range(n)] for i in range(n)], float)
        d = self.x[:, None]-self.x
        self.d, self.dist = d, np.linalg.norm(d, axis=2)+np.eye(n)
        self.far = 1/self.dist

    def tiles(self, size):
        self.at = [(a, p, min(p+size, r)) for a, (s, r) in enumerate(zip(self.cut[:-1], self.cut[1:])) for p in range(s, r, size)]
        return len(self.at)

    def tile(self, k, size):
        a, s, e = self.at[k]
        if native.LIB:
            r = np.ascontiguousarray(self.r[s:e].T)
            return a, self.r[s:e], self.v[s:e]*native.cells(self.x, self.far, self.shift, a, r), lambda e: native.cells(self.x, self.far, self.shift, a, r, np.ascontiguousarray(e))
        r, n, one = self.r[s:e], len(self.x), np.eye(len(self.x), dtype=bool)
        u = r[None]-self.x[:, None]                          # [atom, point, 3]
        l = np.linalg.norm(u, axis=2)
        mu = (l[:, None]-l)/self.dist[:, :, None]
        c = self.shift[:, :, None]
        p0 = mu+c*(1-mu*mu)
        p1 = .5*(3-p0*p0)*p0; p2 = .5*(3-p1*p1)*p1; p3 = .5*(3-p2*p2)*p2
        cell = .5*(1-p3); cell[one] = 1.
        whole = cell.prod(axis=1); total = whole.sum(0)
        def response(e):
            """sum over points of e times d(ln w)/dR for every atom, the points moving with their own atom."""
            t = -.5*3.375*(1-p2*p2)*(1-p1*p1)*(1-p0*p0)*(1-2*c*mu)
            t = np.where(cell > 1e-13, t/np.where(cell > 1e-13, cell, 1.), 0.); t[one] = 0.
            q = -whole/total; q[a] += 1.
            t *= (q*e)[:, None]                              # weight of d mu[b, c]
            f = np.einsum("bcg,bcg->bc", t, mu)/self.dist**2
            g = -np.einsum("bc,bcx->bx", f, self.d)+np.einsum("cb,cbx->bx", f, self.d)
            t /= self.dist[:, :, None]
            z = (t.sum(1)-t.sum(0))/np.maximum(l, 1e-12)     # coefficient of the unit vector towards every atom
            h = np.einsum("bg,bgx->bx", z, u)
            g -= h; g[a] += h.sum(0)
            return g
        return a, r, self.v[s:e]*whole[a]/total, response


class Surface:
    """x (bohr) -> energy and gradient of a PySCF solver, following the occupied orbitals from point to point.
    level is the grid of the cheap surface. accurate(x) is the reference: large fitting set, the grid of the solver."""
    def __init__(self, mf, level=None, small=SMALL, large=LARGE):
        self.mf, self.level, self.small, self.large = mf, level, small, large
        self.orbitals, self.calls, self.checks, self.cycles, self.tol, self.last, self.field = None, 0, 0, 0, 1e-5, None, None

    def solver(self, x):
        mol = self.mf.mol.set_geom_(np.asarray(x).reshape(-1, 3), unit="Bohr", inplace=False)
        mf = self.mf.__class__(mol)
        for k in ("verbose", "max_memory", "conv_tol", "init_guess", "chkfile"):
            setattr(mf, k, getattr(self.mf, k))
        if isinstance(mf, dft.rks.KohnShamDFT):
            mf.xc = self.mf.xc
        return mf

    def point(self, x, tight):
        mf = self.solver(x)
        if isinstance(mf, dft.rks.KohnShamDFT):
            mf.grids = points(mf.mol, self.mf.grids, None if tight else self.level)
        dm = None
        if self.orbitals is not None:                        # occupied orbitals, orthonormal in the new overlap
            s, dm = mf.get_ovlp(), []
            for c, n in self.orbitals:
                e, u = np.linalg.eigh(c.T @ s @ c)
                c = c @ (u/np.sqrt(e)) @ u.T
                dm.append((c*n) @ c.T)
            dm = dm[0] if len(dm) == 1 else np.array(dm)
        _, field = solve(mf, dm, tight=tight, tol=self.tol, small=self.small, large=self.large)
        c, o = (([mf.mo_coeff], [mf.mo_occ]) if field.rks else (mf.mo_coeff, mf.mo_occ))
        self.orbitals = [(a[:, b > 0], b[b > 0]) for a, b in zip(c, o)]
        self.cycles += mf.cycles; self.last, self.field = mf, field
        g = gradient(mf, field, self.large if tight else None)
        self.tol = float(np.clip(2e-3*np.abs(g).max(), 2e-6, 1e-5))              # no tighter than the step needs
        return mf.e_tot, g

    def __call__(self, x):
        self.calls += 1
        return self.point(x, False)

    def accurate(self, x):
        self.checks += 1; self.tol = 2e-6
        return self.point(x, True)


def inner(x, g):
    """Gradient without its rigid translations and rotations. A finite grid is not exactly rotation invariant."""
    y = x-x.mean(0)
    r = np.array([np.tile(e, (len(x), 1)) for e in np.eye(3)]+[np.cross(e, y) for e in np.eye(3)]).reshape(6, -1)
    u, w, v = np.linalg.svd(r, full_matrices=False)
    v = v[w > 1e-8*w[0]]
    return g-(v.T @ (v @ g.ravel())).reshape(g.shape)


@small_alone
def optimise(mf, gmax=3e-5, maxiter=200, callback=None, log=None):
    """Minimum of the accurate surface. The cheap surface carries the steps, large molecules start on a coarse grid.
    At its minimum the accurate gradient is evaluated once, and the difference is added to the cheap surface as a
    constant force until both agree. Returns the solver at the minimum, its energy and gradient, the surface and the path
    [(x, energy)], whose energies are all on the scale of the accurate surface. The gradient leaves out the net torque of
    the finite grid where that alone exceeds gmax, 1.5e-4 Ha/bohr for M06-L on grid level 3."""
    # The direct Python API and the Aether worker share one coordinate solver.
    if "." in __package__:
        from ..internal_opt import minimise
    else:
        from internal_opt import minimise
    mol, f = mf.mol, Surface(mf)
    symbols, x = [mol.atom_pure_symbol(i) for i in range(mol.natm)], mol.atom_coords()
    pull, base, state, path = 0., x, {}, []
    note = (lambda *a: print(*a, flush=True)) if log else (lambda *a: None)
    def surface(y):
        e, g = f(y)
        g = inner(y, g+pull)
        note(f"  cheap {f.calls:3d}  E {e:.8f}  max|g| {abs(g).max():.1e}  {f.last.cycles} cycles")
        return e+np.sum(pull*(y-base)), g
    def step(y, e, g):
        if path and np.array_equal(path[-1][0], y):          # the same point on another surface: move the earlier energies
            path[:] = [(z, f+e-path[-1][1]) for z, f in path[:-1]]+[(path[-1][0], float(e))]
            return
        path.append((np.array(y), float(e)))
        if callback:
            callback(len(path)-1, e, g)
    if isinstance(mf, dft.rks.KohnShamDFT) and mf.grids.level > 1 and mol.natm > 9:
        f.level = 1                                          # far from the minimum a coarse grid is enough
        x = minimise(symbols, x, surface, gmax=2e-3, maxiter=maxiter, callback=step, state=state)[0]
        f.level = None
    for _ in range(6):
        x, _, g, _, ok = minimise(symbols, x, surface, gmax=.7*gmax, maxiter=maxiter, callback=step, state=state)
        if not ok:
            raise RuntimeError("Geometry optimization did not converge")
        e, exact = f.accurate(x)
        note(f"accurate   E {e:.8f}  max|g| {abs(exact).max():.1e}")
        step(x, e, exact)
        if abs(exact).max() >= gmax:
            exact = inner(x, exact)
        if abs(exact).max() < gmax:
            return f.last, e, exact, f, path
        pull, base = pull+inner(x, exact)-g, x
    raise RuntimeError("The cheap and accurate surfaces do not agree")


def supported(mf):
    """Whether this core reproduces the PySCF solver: plain molecular HF or Kohn-Sham, all-electron or with an ECP."""
    if type(mf) not in (scf.hf.RHF, scf.uhf.UHF, dft.rks.RKS, dft.uks.UKS) or type(mf.mol) is not gto.Mole or mf.mol.cart or min(mf.mol.nelec) < 1:
        return False
    if isinstance(mf, dft.rks.KohnShamDFT):
        ni = mf._numint
        if mf.do_nlc() or getattr(mf, "do_disp", lambda: False)() or ni._xc_type(mf.xc) not in ("HF", "LDA", "GGA", "MGGA"):
            return False
    n, o = mf.mol.nao, max(mf.mol.nelec)
    return 4e-6*(.5*n*n+6*n*o)*5*n < .7*mf.mol.max_memory    # FP32 tensor and transforms with about 5 n fitting functions
