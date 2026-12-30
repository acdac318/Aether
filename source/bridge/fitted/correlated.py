"""Second-order correlation energies on the shared fitted core.

    mf = settle(scf.RHF(mol))         # reference with accurate virtual orbitals
    energy, opposite, same = mp2(mf)  # closed or open shell
"""
import numpy as np
from pyscf import lib
from . import core as fitted


def settle(mf, **options):
    """Fitted SCF with accurate virtual orbitals."""
    return fitted.solve(mf, virtuals=True, tol=2e-6, **options)[0]


def orbitals(mf):
    closed = np.ndim(mf.mo_occ) == 1
    c, e, o = ([np.asarray(a)] if closed else list(a) for a in (mf.mo_coeff, mf.mo_energy, mf.mo_occ))
    return closed, c, e, [int((a > 0).sum()) for a in o]


def tensor(mol, c, frozen, name="accurate", dtype=float):
    """B(ia,Q) for every spin."""
    t, out = fitted.Fitted(mol, name, keep=False), []
    for a, o in c:
        x = t.half(a[:, frozen:o])
        y = (a[:, o:].T @ x.reshape(len(a), -1)).reshape(-1, t.q)                # [a i, Q]
        y = fitted.sl.blas.dtrsm(1., t.low, y.T, lower=1, overwrite_b=1).T
        out.append(np.ascontiguousarray(y.reshape(a.shape[1]-o, o-frozen, t.q).transpose(1, 0, 2), dtype))
    return out


def pair_energies(b, e, o, frozen):
    """Opposite-spin and same-spin MP2 energies from B(ia,Q)."""
    closed, total = len(b) == 1, np.zeros(2)
    for s, r in ((0, 0),) if closed else ((0, 1), (0, 0), (1, 1)):
        x, y = b[s], b[r]
        ei, ej, ea, eb = e[s][frozen:o[s]], e[r][frozen:o[r]], e[s][o[s]:], e[r][o[r]:]
        def work(k):
            out = np.zeros(2)
            for i in range(k.start, k.stop):
                for j in range(len(ej) if s != r else i+1):
                    v = x[i] @ y[j].T
                    w = v/(ei[i]+ej[j]-ea[:, None]-eb)
                    direct = np.vdot(w, v)
                    if s != r:
                        out[0] += direct; continue
                    f = 1. if i == j else 2.
                    swap = np.vdot(w, v.T)
                    if closed:
                        out += f*np.array([direct, direct-swap])
                    else:
                        out[1] += .5*f*(direct-swap)
            return out
        # i of equal work: long and short rows alternate
        n = len(ei); order = np.argsort(np.arange(n) % (2*lib.num_threads()), kind="stable")
        def mixed(k):
            return sum(work(slice(i, i+1)) for i in order[k])
        total += sum(fitted.each(mixed, n))
    return total


def mp2(mf, frozen=0, same=1., opposite=1., name="accurate"):
    """RI-MP2 on a converged reference (see settle). Returns the correlation energy and its two spin parts."""
    closed, c, e, o = orbitals(mf)
    os, ss = pair_energies(tensor(mf.mol, list(zip(c, o)), frozen, name), e, o, frozen)
    return opposite*os+same*ss, os, ss
