"""aether_core: one numerical core for every molecular method in Aether.

    core = Core(mol)                      # all-electron molecules with spherical s to f shells
    core.jk(dm)                           # J and K of any real matrices
    core.transform(c1, c2, c3, c4)        # (pq|rs)
    core.gradient(j=[(d, 1)], k=[(d, .25)], pt=d, pv=d, w=w)   # derivatives of any density
    core.xc("pbe0", dm)                   # energy, electron count, potential
    core.run("pbe0"), core.run("mp2"), core.run("cis", roots=5, state=1), Core(mol, quantum=[2], isotopes=["D"]).neo()
    accelerate(mf)                        # give an existing PySCF solver, and everything built on it, this core

Experimental local API. Set AETHER_CORE_LIBRARY to the absolute path of a
trusted build from rust/core/lib.rs. Create separate instances for concurrent
workers. Use only the geometry and basis passed to the constructor.
"""
import ctypes as ct, math, os, weakref
from functools import lru_cache, wraps
from threading import RLock
from pathlib import Path
import numpy as np

P, Z, D = ct.c_void_p, ct.c_size_t, ct.c_double
class Mol(ct.Structure):
    _fields_ = [(k, Z) for k in ("ncen", "nat", "nshell", "nao")]+[(k, P) for k in ("xyz", "q", "shell", "func", "exps", "coef")]+[("threads", Z), ("cut", D), ("prim", D)]

@lru_cache(maxsize=1)
def _library():
    path = Path(os.environ.get("AETHER_CORE_LIBRARY", ""))
    if not path.is_absolute() or str(path).startswith(("//", "\\")) or not path.is_file():
        raise RuntimeError("Set AETHER_CORE_LIBRARY to an absolute local Rust core library path")
    lib = ct.CDLL(str(path.resolve()))
    for name, res, args in (("core_open", P, [P]), ("core_close", None, [P]), ("core_store", ct.c_ssize_t, [P, D]), ("core_stored", Z, [P]), ("core_pairs", Z, [P]),
                            ("core_eri", Z, [P, P]), ("core_one", None, [P, P]), ("core_jk", None, [P, Z, P, ct.c_uint32, P, P]), ("core_transform", None, [P, P, P, P]),
                            ("core_gradient", None, [P, P, P, P, Z, P, P, Z, P, P, P, D, P]), ("core_nuclear", D, [P, P]), ("core_xc", None, [P, Z, P, P, P, P]),
                            ("core_run", ct.c_int, [P, Z, Z, Z, P, P, P]), ("core_neo", ct.c_int, [P, Z, Z, P, P, D, Z, ct.c_int, D, P])):
        f = getattr(lib, name); f.restype, f.argtypes = res, args
    return lib


def _real(value, shape=None):
    if np.iscomplexobj(value):
        raise ValueError("A real FP64 buffer is required")
    array = np.require(value, dtype=np.float64, requirements=["C", "A"])
    if (shape is not None and array.shape != shape) or not np.isfinite(array).all():
        raise ValueError(f"Expected a finite real array of shape {shape}, got {array.shape}")
    return array


def _count(n, lower, upper):
    if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or not lower <= n <= upper:
        raise ValueError(f"Expected an integer in [{lower}, {upper}]")
    return int(n)


def _positive(*values):
    if any(not math.isfinite(x) or x <= 0 for x in values):
        raise ValueError("Expected finite positive convergence criteria")


ptr = lambda a: a.ctypes.data
# exact exchange, Slater, VWN5, VWN-RPA, B88, LYP, PBE exchange, PBE correlation
MIX = dict(lda=[0, 1, 0, 0, 0, 0, 0, 0], svwn=[0, 1, 1, 0, 0, 0, 0, 0], blyp=[0, 0, 0, 0, 1, 1, 0, 0], pbe=[0]*6+[1, 1], pbe0=[.25]+[0]*5+[.75, 1], b3lyp=[.2, .08, 0, .19, .72, .81, 0, 0])
MASS = dict(H=1836.152673426, D=3670.482967655)
PB4D = {0: [1.957, 8.734, 16.010, 31.997], 1: [9.438, 13.795, 24.028], 2: [10.524, 19.016]}  # J. Chem. Phys. 152, 244123 (2020)

def _norm(l, e):
    return np.sqrt(2*(2*e)**(l+1.5)/math.gamma(l+1.5))

def _records(mol, sites=(), nuclear=PB4D, mass=()):
    if mol.cart or mol._ecp or mol._pseudo or not mol.nbas or getattr(mol, "dimension", 0):
        raise ValueError("Only nonperiodic all-electron spherical bases are supported")
    loc, groups, order = mol.ao_loc_nr(), {}, []
    for ib in range(mol.nbas):
        l, e = mol.bas_angular(ib), mol.bas_exp(ib)
        if l > 3: raise ValueError("f functions at most")
        c = mol.bas_ctr_coeff(ib)*_norm(l, e)[:, None]
        g = groups.setdefault((mol.bas_atom(ib), tuple(e), 0), [])
        for k in range(c.shape[1]):
            slot = next((s for s in g if l < 2 and l not in s["l"] and 2 not in s["l"]), None)  # s and p of one exponent set merge
            if slot is None: slot = dict(l=set(), f=[]); g.append(slot)
            slot["l"].add(l if l < 2 else 2)
            slot["f"] += [(loc[ib]+k*(2*l+1)+m, l, m, c[:, k]) for m in range(2*l+1)]
    n = mol.nao
    for s, (ia, m) in enumerate(zip(sites, mass), 1):  # uncontracted nuclear functions, exponents scaled with the square root of the mass
        for l in sorted(nuclear):
            for a in nuclear[l]:
                e = np.array([a*math.sqrt(m/MASS["H"])])
                groups[(ia, tuple(e), s, l)] = [dict(l={l}, f=[(n+k, l, k, _norm(l, e)) for k in range(2*l+1)])]; n += 2*l+1
    rec, fun, exps, coef = [], [], [], []
    for key, g in groups.items():
        for s in g:
            rec.append((key[0], len(key[1]), len(exps), len(s["f"]), len(fun), key[2])); exps += key[1]
            for ao, l, m, c in s["f"]: fun.append((ao, l, m, len(coef))); coef += list(c)
    return np.array(rec, np.int32), np.array(fun, np.int32), np.array(exps), np.array(coef), n

def _exclusive(method):
    # ctypes releases the GIL. A handle owns non-thread-safe Rust field caches.
    @wraps(method)
    def call(self, *args, **kwargs):
        with self._lock:
            return method(self, *args, **kwargs)
    return call


class Core:
    def __init__(self, mol, threads=None, cut=1e-12, prim=1e-13, charges=None, quantum=(), isotopes=(), nuclear=PB4D):
        """charges: rows x, y, z (bohr), q. quantum: atom indices treated as quantum nuclei, isotopes: their labels."""
        self.mol = mol = mol.copy()
        self.quantum = [_count(q, 0, mol.natm-1) for q in quantum]
        if len(set(self.quantum)) != len(self.quantum) or any(mol.atom_charge(q) != 1 for q in self.quantum):
            raise ValueError("Quantum sites must be distinct hydrogen atom indices")
        if len(isotopes) not in (0, len(self.quantum)) or any(i not in MASS for i in isotopes):
            raise ValueError("Expected one H or D label per quantum site")
        if self.quantum:
            if not nuclear: raise ValueError("Missing nuclear basis")
            for l, ex in nuclear.items():
                _count(l, 0, 3)
                if not len(ex) or _real(ex).ndim != 1 or min(ex) <= 0:
                    raise ValueError("Expected positive nuclear exponents")
        if any(not math.isfinite(x) or x < 0 for x in (cut, prim)):
            raise ValueError("Invalid integral threshold")
        if threads is None:
            threads = int(os.environ.get("OMP_NUM_THREADS", 0)) or os.cpu_count() or 1
        _count(threads, 1, 1024)
        self.mass = np.array([MASS[i] for i in (isotopes if len(isotopes) else ["H"]*len(self.quantum))])
        rec, fun, exps, coef, self.nao = _records(mol, self.quantum, nuclear, self.mass)
        self.electrons = mol.nao
        x, q = np.array(mol.atom_coords()), mol.atom_charges().astype(float)
        q[self.quantum] = 0
        if charges is not None:
            charges = _real(charges)
            if charges.ndim != 2 or charges.shape[1] != 4:
                raise ValueError("Expected point charges with rows [x,y,z,q]")
            x, q = np.vstack((x, charges[:, :3])), np.append(q, charges[:, 3])
        self.nc = len(q)
        x = _real(x, (self.nc, 3))
        if len(set(map(tuple, x))) != self.nc:
            raise ValueError("Coincident point charges or atoms")
        if np.any(exps <= 0) or not np.isfinite(exps).all() or not np.isfinite(coef).all():
            raise ValueError("Invalid Gaussian shell")
        self._lock = RLock()
        self._lib = _library()
        m = Mol(self.nc, mol.natm, len(rec), self.nao, ptr(x), ptr(q), ptr(rec), ptr(fun), ptr(exps), ptr(coef), threads, cut, prim)
        self.h = self._lib.core_open(ct.byref(m))
        if not self.h:
            raise MemoryError("Could not open Rust core")
        self._end = weakref.finalize(self, self._lib.core_close, self.h)
        self.vectors = 0
    @_exclusive
    def store(self, tol=0.):
        """tol > 0: Cholesky vectors to that accuracy. tol < 0: store nothing. 0: packed integrals."""
        if not math.isfinite(tol): raise ValueError("Invalid integral storage tolerance")
        if tol and self.quantum:
            raise ValueError("NEO-HF requires packed coupled integrals")
        self.vectors = self._lib.core_store(self.h, tol)
        if self.vectors < 0: raise RuntimeError("integral compression failed")
        return self
    @property
    @_exclusive
    def bytes(self): return self._lib.core_stored(self.h)
    @_exclusive
    def eri(self):
        p = self._lib.core_pairs(self.h); o = np.zeros(p*(p+1)//2); self._lib.core_eri(self.h, ptr(o)); return o
    @_exclusive
    def one(self):
        o = np.zeros((6, self.nao, self.nao)); self._lib.core_one(self.h, ptr(o)); return dict(s=o[0], t=o[1], v=o[2], r=o[3:])
    @_exclusive
    def jk(self, dm, symmetric=None, exchange=True):
        if self.quantum: raise ValueError("Use neo() with quantum nuclei")
        d = _real(dm)
        shape = d.shape
        if not d.size or shape[-2:] != (self.nao, self.nao):
            raise ValueError("Invalid AO density shape")
        d = d.reshape(-1, self.nao, self.nao)
        if symmetric is None: symmetric = np.array_equal(d, d.transpose(0, 2, 1))
        j, k = np.zeros_like(d), np.zeros_like(d)
        self._lib.core_jk(self.h, len(d), ptr(d), int(symmetric) | 2*int(exchange), ptr(j), ptr(k))
        return j.reshape(shape), (k.reshape(shape) if exchange else None)
    @_exclusive
    def transform(self, *c):
        """Orbitals in columns, as in PySCF."""
        if self.quantum: raise ValueError("Orbital transforms require a single species")
        c = [_real(a) for a in c]
        if len(c) != 4 or any(a.ndim != 2 or a.shape[0] != self.nao or not a.shape[1] for a in c):
            raise ValueError("Expected four AO by orbital matrices")
        n = np.array([a.shape[1] for a in c], np.uintp); b = np.concatenate([np.ascontiguousarray(a.T).ravel() for a in c]); o = np.zeros(n)
        self._lib.core_transform(self.h, ptr(n), ptr(b), ptr(o)); return o
    @_exclusive
    def gradient(self, pt, pv, w, j=(), k=(), ns=None, tol=1e-10, nuclear=True):
        _positive(tol)
        n = self.nao
        g = np.zeros((self.nc, 3))
        a = [_real(x, (n, n)) for x in (pt, pv, w)]
        if ns is not None:
            pairs = self._lib.core_pairs(self.h)
            ns = _real(ns, (pairs*(pairs+1)//2,))
        def pack(t):
            weights = _real([y for _, y in t], (len(t),))
            matrices = _real([x for x, _ in t], (len(t), n, n)) if t else np.zeros((0, n, n))
            return weights, matrices
        (wj, xj), (wk, xk) = pack(list(j)), pack(list(k))
        self._lib.core_gradient(self.h, *map(ptr, a), len(wj), ptr(wj), ptr(xj), len(wk), ptr(wk), ptr(xk), None if ns is None else ptr(ns), tol, ptr(g))
        if nuclear: self._lib.core_nuclear(self.h, ptr(g))
        return g
    def _grid(self, level):
        _count(level, 0, 4)
        if self.quantum or any(z < 1 or z > 36 for z in self.mol.atom_charges()):
            raise ValueError("DFT grids are available for ordinary H through Kr nuclei only")

    @_exclusive
    def xc(self, name, dm, level=3):
        self._grid(level)
        mix = _real(MIX[name] if isinstance(name, str) else name, (8,))
        d = _real(dm, (self.nao, self.nao))
        v, o = np.zeros_like(d), np.zeros(2)
        self._lib.core_xc(self.h, level, ptr(mix), ptr(d), ptr(v), ptr(o)); return o[0], o[1], v
    @_exclusive
    def run(self, method="hf", guess=None, orbitals=None, grid=3, start=0, conv=1e-8, etol=1e-10, cycles=80, gradient=True, tol=1e-10, roots=0, triplet=False, state=0, unrestricted=None):
        n, m = self.nao, self.mol
        uhf = bool(m.spin) if unrestricted is None else unrestricted
        ns = 2 if uhf else 1; na, nb = m.nelec
        _positive(conv, etol, tol)
        _count(cycles, 1, 100000)
        if self.quantum or method not in (*MIX, "hf", "mp2", "scs-mp2", "cis"):
            raise ValueError("Unsupported electronic method or quantum nuclei in Core.run")
        if (na != nb and not uhf) or (uhf and method != "hf") or not (0 <= nb <= na <= n and na):
            raise ValueError("Incompatible electron counts or spin for requested method")
        if self.vectors and method in ("cis", "mp2", "scs-mp2"):
            raise ValueError("Post-HF methods require uncompressed integrals")
        if method in MIX:
            self._grid(grid)
            _count(start, -1, 4)
        if method == "cis":
            _count(roots, 1, na*(n-na))
            _count(state, 0, roots)
        elif roots or state or triplet:
            raise ValueError("Excited-state settings require CIS")
        if guess is not None and orbitals is not None:
            raise ValueError("Specify a density or orbitals, not both")
        mix = MIX.get(method); scale = dict(mp2=(1., 1.)).get(method, (0., 0.)) if method != "scs-mp2" else (1.2, 1/3)
        if guess is None and orbitals is None:
            guess = m.UHF().get_init_guess() if uhf else m.RHF().get_init_guess()
        g = _real(orbitals if orbitals is not None else guess)
        if g.shape != (ns,n,n) and not (ns == 1 and g.shape == (n,n)):
            raise ValueError("Expected an AO square matrix per spin")
        g = g.reshape(ns,n,n)
        roots = roots if method == "cis" else 0
        o = np.array([conv, etol, cycles, gradient, orbitals is not None, tol, grid if mix else -1, start if mix else -1, *(mix or [0]*8), *scale, roots, triplet, state], float)
        out = np.zeros(4+3*self.nc+ns*(2*n*n+n)+6*n*n+7+4*roots)
        rc = self._lib.core_run(self.h, ns, na, nb, ptr(g), ptr(o), ptr(out))
        if rc: raise RuntimeError(("", "SCF did not converge", "orbital response did not converge", "excited states did not converge")[rc])
        if not np.isfinite(out).all():
            raise RuntimeError("Non-finite Rust core output")
        r, k = dict(e=out[0], cycles=int(out[1]), error=out[2], checks=int(out[3])), 4
        def take(*s):
            nonlocal k
            z = int(np.prod(s)); a = out[k:k+z].reshape(s).copy(); k += z; return a
        g = take(self.nc, 3)
        r["g"] = g if gradient else None
        r["dm"], r["orbitals"], r["levels"] = [], [], []
        for _ in range(ns): r["dm"].append(take(n, n)); r["orbitals"].append(take(n, n)); r["levels"].append(take(n))
        k += 6*n*n
        r["reference"], r["os"], r["ss"] = take(3); r["dipole"] = take(3); r["bytes"] = int(take(1)[0])
        if roots: s = take(roots, 4); r["states"], r["transition"] = s[:, 0], s[:, 1:]
        return r
    @_exclusive
    def neo(self, guess=None, conv=1e-8, cycles=100, gradient=True, tol=1e-10):
        ne, nq = self.electrons, len(self.quantum); size = [ne]+[sum(self._species() == s) for s in range(1, nq+1)]
        _positive(conv, tol)
        _count(cycles, 1, 100000)
        if not nq or self.mol.spin or not 0 < self.mol.nelectron <= 2*ne:
            raise ValueError("NEO-HF requires quantum sites and a closed shell")
        guess = _real(self.mol.RHF().get_init_guess() if guess is None else guess, (ne, ne))
        out = np.zeros(4+3*self.nc+sum(2*k*k+k for k in size))
        if self._lib.core_neo(self.h, self.mol.nelectron//2, nq, ptr(self.mass), ptr(guess), conv, cycles, int(gradient), tol, ptr(out)): raise RuntimeError("NEO-HF did not converge")
        if not np.isfinite(out).all():
            raise RuntimeError("Non-finite Rust core output")
        r, k = dict(e=out[0], cycles=int(out[1]), error=out[2], g=out[4:4+3*self.nc].reshape(-1, 3).copy() if gradient else None, dm=[], levels=[]), 4+3*self.nc
        for m in size: r["dm"].append(out[k:k+m*m].reshape(m, m).copy()); r["levels"].append(out[k+2*m*m:k+2*m*m+m].copy()); k += 2*m*m+m
        return r
    def _species(self):
        s = np.zeros(self.nao, int); n = self.electrons; per = (self.nao-n)//max(1, len(self.quantum))
        for i in range(len(self.quantum)): s[n+i*per:n+(i+1)*per] = i+1
        return s

def accelerate(mf, threads=None, store=0.):
    """Route get_jk of a molecular PySCF solver through the core. Response, stability, TDA/TDHF, CPHF, NMR and
    post-SCF code that asks the solver for J and K then use it unchanged. Unsupported requests keep the original path."""
    original, cores = mf.get_jk, {}
    def core(mol):
        key = (mol._atm.tobytes(), mol._bas.tobytes(), mol._env.tobytes())
        if key not in cores:
            cores.clear(); cores[key] = Core(mol, threads=threads).store(store)
        return cores[key]
    def get_jk(mol=None, dm=None, hermi=1, with_j=True, with_k=True, omega=None, **kw):
        mol = mf.mol if mol is None else mol
        dm = mf.make_rdm1() if dm is None else dm
        if omega or mol.cart or mol._ecp or mol._pseudo or getattr(mol, "dimension", 0) or np.iscomplexobj(dm) or max((mol.bas_angular(i) for i in range(mol.nbas)), default=0) > 3:
            return original(mol, dm, hermi, with_j, with_k, omega, **kw)
        j, k = core(mol).jk(np.asarray(dm), symmetric=hermi == 1, exchange=with_k)
        return (j if with_j else None), k
    mf.get_jk = get_jk
    mf.core = core
    return mf

def method_for(mf, correlation=None):
    """Candidate method for standard PySCF settings. Check against the original solver before use."""
    from pyscf import dft, gto, scf
    m = mf.mol
    if (type(m) is not gto.Mole or m.cart or m._ecp or m._pseudo or m.symmetry or any(m.bas_angular(i) > 3 for i in range(m.nbas))
            or type(mf) not in (scf.hf.RHF, scf.uhf.UHF, dft.rks.RKS) or getattr(mf, "with_df", None) is not None or 30*m.nao**3 > .5e6*m.max_memory):
        return None
    if correlation is not None:
        return correlation if correlation in ("mp2", "scs-mp2") and type(mf) is scf.hf.RHF and m.nao**4 < .5e6*m.max_memory else None
    if not isinstance(mf, dft.rks.RKS):
        return "hf"
    name = {"PBE": "pbe", "PBE0": "pbe0", "B3LYP": "b3lyp", "BLYP": "blyp", "SLATER,VWN5": "svwn", "LDA,VWN5": "svwn"}.get(mf.xc.upper().replace(" ", ""))
    return name if name and 0 <= mf.grids.level < 5 and not mf.grids.atom_grid and all(0 < z < 37 for z in m.atom_charges()) and not mf.nlc and not mf.do_disp() else None

def surface(mol, method="hf", threads=None, conv=1e-6, tol=1e-9, **options):
    """x (bohr) -> energy, gradient for any method of the core, following the occupied orbitals between calls.
    quantum=[...] gives the NEO-HF surface, roots and state an excited-state surface."""
    if not options.get("gradient", True): raise ValueError("A surface requires gradients")
    memory, neo = {}, {k: options.pop(k) for k in ("quantum", "isotopes", "nuclear") if k in options}
    pairs = mol.nao*(mol.nao+1)//2
    large = method not in ("mp2", "scs-mp2", "cis") and not neo and pairs*(pairs+1)*4*(1+bool(mol.spin)) > min(.4e6*mol.max_memory, 1.5e9)
    def value(x):
        m = mol.set_geom_(np.asarray(x).reshape(-1, 3), unit="Bohr", inplace=False)
        core = Core(m, threads=threads, **neo)
        if neo:
            if method != "hf": raise ValueError("Only NEO-HF is supported")
            r = core.neo(conv=conv, tol=tol, **options)
        else:
            if large: core.store(-1.)
            r = core.run(method, conv=conv, etol=1e-9, tol=tol, guess=None if memory else mol.RHF().get_init_guess() if not mol.spin else None, orbitals=memory.get("orbitals"), **options)
            memory["orbitals"] = np.array(r["orbitals"])
        memory["last"] = r
        return r["e"], r["g"][:mol.natm]
    value.memory = memory
    return value
