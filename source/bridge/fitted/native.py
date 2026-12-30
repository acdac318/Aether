"""Optional native kernels of the fitted core (rust/fitted/lib.rs). Without the library every caller uses libcint and PySCF."""
import ctypes as ct, os, platform
import numpy as np
from pyscf import gto, lib

HERE = os.path.dirname(os.path.abspath(__file__))
PATHS = [os.environ.get("AETHER_FITTED_LIBRARY", "")]+[os.path.join(HERE, n) for n in ("libaether_fitted.so", "aether_fitted.dll", "libaether_fitted.dylib")]


def runnable():
    """The x86-64 build needs AVX2 and FMA. NumPy already knows what this processor or emulator offers."""
    if platform.machine().lower() not in ("x86_64", "amd64"):
        return True
    try:
        from numpy._core._multiarray_umath import __cpu_features__ as has
    except ImportError:
        return True
    return bool(has.get("AVX2", True) and has.get("FMA3", True))


LIB = next((ct.CDLL(p) for p in PATHS if p and os.path.exists(p)), None) if os.environ.get("AETHER_FITTED") != "off" and runnable() else None
P, Z = ct.c_void_p, ct.c_size_t


class Input(ct.Structure):
    _fields_ = [(k, Z) for k in ("natm", "nshell", "nao", "naux", "nq", "nf", "threads")]+[(k, P) for k in ("col", "weight", "xyz", "shell", "exps", "coef", "aux", "auxe", "harm")]+[("kernel", ct.c_double*3)]


if LIB:
    for name, res, args in (("fitted_open", P, [P]), ("fitted_close", None, [P]), ("fitted_lanes", Z, []), ("fitted_integrals", None, [P, Z, P, P, P]),
                            ("fitted_derivatives", None, [P, Z, P, P, P, Z, P, P, P, P, P, P]), ("fitted_select", Z, [P, Z, P, ct.c_double, P]),
                            ("fitted_values", None, [P, Z, P, Z, P, Z, P]), ("fitted_cells", None, [Z, P, P, P, Z, Z, P, P, P]),
                            ("fitted_grid_open", P, [P, Z, P, ct.c_ssize_t]), ("fitted_grid_close", None, [P]), ("fitted_density", None, [P, Z, Z, P, P, P]),
                            ("fitted_potential", None, [P, Z, Z, P, P]), ("fitted_force", None, [P, Z, Z, P, P, P, P, P]),
                            ("fitted_partition", None, [Z, P, P, P, Z, P, P, P, Z, P])):
        f = getattr(LIB, name); f.restype, f.argtypes = res, args
ptr = lambda a: a.ctypes.data


def harmonics():
    out = [np.array([[0.28209479177387814]]), np.eye(3)*0.4886025119029199]+[np.asarray(gto.mole.cart2sph(l)) for l in range(2, 7)]
    return np.concatenate([np.ascontiguousarray(h).ravel() for h in out])


def rows(mol):
    """Atom, l, first AO, primitives, offset of every contraction."""
    shell, e, c, ao = [], [], [], 0
    for b in mol._bas:
        l, n, m = b[gto.ANG_OF], b[gto.NPRIM_OF], b[gto.NCTR_OF]
        x, w = mol._env[b[gto.PTR_EXP]:][:n], mol._env[b[gto.PTR_COEFF]:][:n*m].reshape(m, n)
        for k in range(m):
            shell.append((b[gto.ATOM_OF], l, ao, n, len(e))); e += list(x); c += list(w[k]); ao += 2*l+1
    return np.array(shell, np.int32).reshape(-1, 5), np.array(e, float), np.array(c, float)


def supports(mol, aux=None):
    top = lambda m: max((m.bas_angular(i) for i in range(m.nbas)), default=0)
    return LIB is not None and not mol.cart and top(mol) <= 4 and (aux is None or top(aux) <= 6 and 2*top(mol)+top(aux) <= 12)


class Kernels:
    def __init__(self, mol, aux=None, kernel=(1., 0., 0.), threads=None):
        shell, e, c = rows(mol)
        self.shell, self.nao = shell, mol.nao
        self.of = np.repeat(np.arange(len(shell)), 2*shell[:, 1]+1)               # contraction of every AO
        table, lanes = [], LIB.fitted_lanes()
        if aux is not None:
            s, x, w = rows(aux)
            for l in sorted(set(s[:, 1])):
                g = [(a, l, x[o+k], w[o+k], f) for a, m, f, n, o in s if m == l for k in range(n)]
                table.append(g+[(0, l, 1., 0., 0)]*(-len(g) % lanes))
        col, weight = [], []                                                       # primitive column -> fitting function
        for g in table:
            for m in range(2*g[0][1]+1):
                col += [r[4]+m for r in g]; weight += [r[3] for r in g]
        flat = [r for g in table for r in g]
        self.col, self.weight = np.array(col, np.uint32), np.array(weight, float)
        a, ae = np.array([r[:2] for r in flat], np.int32).reshape(-1, 2), np.array([r[2] for r in flat], float)
        h, xyz = harmonics(), np.ascontiguousarray(mol.atom_coords())
        self.nf, self.natm = aux.nao if aux is not None else 0, mol.natm
        i = Input(mol.natm, len(shell), mol.nao, len(flat), len(col), self.nf, threads or lib.num_threads(), ptr(self.col), ptr(self.weight), ptr(xyz), ptr(shell), ptr(e), ptr(c), ptr(a), ptr(ae), ptr(h), (ct.c_double*3)(*kernel))
        self.h = LIB.fitted_open(ct.byref(i))

    def __del__(self):
        if getattr(self, "h", None):
            LIB.fitted_close(self.h)

    def pairs(self, i, j):
        """Contraction pairs that contain the AO pairs i >= j."""
        n = len(self.shell)
        k = np.unique(self.of[i].astype(np.int64)*n+self.of[j])
        return np.stack((k//n, k % n), axis=1).astype(np.uint32)

    def size(self, pairs):
        l = self.shell[:, 1].astype(np.int64)
        return (2*l[pairs[:, 0]]+1)*(2*l[pairs[:, 1]]+1)

    def index(self, pairs):
        """AO indices of the rows of whole pairs."""
        s, size = self.shell.astype(np.int64), self.size(pairs)
        k = np.arange(size.sum())-np.repeat(np.cumsum(size)-size, size)
        w = np.repeat(2*s[pairs[:, 1], 1]+1, size)
        return np.repeat(s[pairs[:, 0], 2], size)+k//w, np.repeat(s[pairs[:, 1], 2], size)+k % w

    def integrals(self, pairs):
        """Raw (mn|Q) rows of whole pairs, with the AO indices of every row."""
        first = np.concatenate(([0], np.cumsum(self.size(pairs)))).astype(np.uintp)
        out = np.empty((int(first[-1]), self.nf))
        LIB.fitted_integrals(self.h, len(pairs), ptr(pairs), ptr(first), ptr(out))
        return (*self.index(pairs), out)

    def derivatives(self, pairs, d, fit, exchange=(), hess=False):
        """Derivatives of sum G(mn,Q)(mn|Q), G = d fit + sum w c z c^T, for exchange parts (c [n, o], z [o, o, Q], w)."""
        g, h = np.zeros((self.natm, 3)), np.zeros((self.natm, 3, self.natm, 3)) if hess else None
        d, f = np.ascontiguousarray(d, float), np.ascontiguousarray(fit[self.col]*self.weight)
        m, c, o, w = [], [], [], []
        for a, z, x in exchange:
            k = z.shape[0]
            y = (a @ (z[:, :, self.col]*self.weight).reshape(k, -1)).reshape(-1, len(self.col))
            m.append(np.ascontiguousarray(y)); c.append(np.ascontiguousarray(a, float)); o.append(k); w.append(x)
        A = lambda q: (P*len(q))(*[ptr(x) for x in q])
        o, w, am, ac = np.array(o, np.uintp), np.array(w, float), A(m), A(c)
        LIB.fitted_derivatives(self.h, len(pairs), ptr(pairs), ptr(d), ptr(f), len(m), am, ac, ptr(o), ptr(w), ptr(g), ptr(h) if hess else None)
        return (g, h) if hess else g

    def values(self, xyz, deriv, cut=1e-11):
        """AO values [component, function, point] of the functions that matter on the points, and their indices."""
        x = np.ascontiguousarray(xyz.T); n = x.shape[1]
        keep = np.zeros(len(self.shell), np.uint8)
        k = LIB.fitted_select(self.h, n, ptr(x), cut, ptr(keep))
        out = np.empty(((1, 4, 10, 20)[deriv], k, n))
        LIB.fitted_values(self.h, n, ptr(x), deriv, ptr(keep), k, ptr(out))
        return np.flatnonzero(keep[self.of]), out


def cells(x, far, shift, home, r, energy=None):
    """Becke weight of atom home on the points r[3, n], or the nuclear derivative of sum energy ln(weight)."""
    out = np.empty(r.shape[1] if energy is None else (len(x), 3))
    LIB.fitted_cells(len(x), ptr(x), ptr(far), ptr(shift), home, r.shape[1], ptr(r), None if energy is None else ptr(energy), ptr(out))
    return out


def partition(x, far, shift, r, home, threads, energy=None):
    """Becke weights of the points r[n, 3] of the atoms home[n], or the nuclear derivative of sum energy ln(weight)."""
    out = np.empty(len(r) if energy is None else (len(x), 3))
    LIB.fitted_partition(len(x), ptr(x), ptr(far), ptr(shift), len(r), ptr(r), ptr(home), None if energy is None else ptr(energy), threads, ptr(out))
    return out


class Grid:
    """Densities, potentials and forces on fixed points. held: derivative order whose orbital values stay in memory."""
    def __init__(self, kernels, xyz, held=-1):
        x = np.ascontiguousarray(xyz.T)
        self.k, self.n = kernels, len(xyz)                   # the kernels must outlive the grid
        self.h = LIB.fitted_grid_open(kernels.h, self.n, ptr(x), held)

    def __del__(self):
        if getattr(self, "h", None):
            LIB.fitted_grid_close(self.h)

    @staticmethod
    def orbitals(cs, occ):
        c = [np.ascontiguousarray(a*np.sqrt(n)) for a, n in zip(cs, occ)]
        return c, (P*len(c))(*[ptr(a) for a in c]), np.array([a.shape[1] for a in c], np.uintp)

    def density(self, nv, cs, occ):
        c, a, o = self.orbitals(cs, occ)
        rho = np.empty((len(c), nv, self.n))
        LIB.fitted_density(self.h, nv, len(c), a, ptr(o), ptr(rho))
        return rho

    def potential(self, u):
        s, nv, _ = u.shape; u = np.ascontiguousarray(u)
        v = np.empty((s, self.k.nao, self.k.nao))
        LIB.fitted_potential(self.h, nv, s, ptr(u), ptr(v))
        return list(v)

    def force(self, u, cs, occ, home):
        c, a, o = self.orbitals(cs, occ); u = np.ascontiguousarray(u)
        g = np.empty((self.k.natm, 3))
        LIB.fitted_force(self.h, u.shape[1], len(c), a, ptr(o), ptr(u), ptr(home), ptr(g))
        return g
