"""Analytic nuclear Hessian on the shared fitted core: HF, LDA, GGA and hybrids, closed or open shell.

    mf, field = solve(mf)
    h = hessian(mf, field)            # [atom, atom, 3, 3] in hartree/bohr^2, as PySCF returns it

First-order quantities with the virtual rotation still frozen (integral derivatives plus the occupied overlap shift) are
built once for all nuclei. The orbital response then enters through the stationary form
    -2w (U^y.b^x + U^x.b^y - U^x.(A+B)U^y),
whose error is second order in U, so the response equations may stop early and iterate on a coarse grid.
"""
import numpy as np
import scipy.linalg as sl
from pyscf import df
from . import core as fitted
from .response import Response, Kernel


@fitted.small_alone
def hessian(mf, field, level=1, tol=1e-3, matrix=2):
    """level: grid of the final response product, whose iterations use grid 0. matrix: grid of the first-order matrix
    elements. Every other term uses the grid of the solver."""
    mol, n, w, natm = mf.mol, mf.mol.nao, field.w, mf.mol.natm
    res = Response(mf, field)
    cs, no, es = res.c, res.o, res.e
    occ = [c[:, :o] for c, o in zip(cs, no)]
    dens = sum(w*c @ c.T for c in occ)
    weighted = sum(w*(c*e[:o]) @ c.T for c, e, o in zip(occ, es, no))
    atoms = [slice(p, q) for p, q in mol.aoslice_by_atom()[:, 2:]]
    H = np.zeros((natm, 3, natm, 3))
    def both(m):                                             # derivatives on the first index of a matrix, all centres
        out = np.zeros((natm, 3, n, n))
        for a, p in enumerate(atoms):
            out[a][:, p] -= m[:, p]; out[a][:, :, p] -= m[:, p].transpose(0, 2, 1)
        return out
    def mo(m):                                               # [.., n, n] -> [.., p, i] for every spin
        return [np.matmul(c.T, m @ o) for c, o in zip(cs, occ)]

    # overlap and core Hamiltonian
    S = mo(both(mol.intor("int1e_ipovlp", comp=3)))
    core = mf.nuc_grad_method().hcore_generator(mol)
    F = mo(np.array([core(a) for a in range(natm)]))         # skeleton Fock derivatives
    aa, ab = (mol.intor(k, comp=9).reshape(3, 3, n, n) for k in ("int1e_ipipovlp", "int1e_ipovlpip"))
    h2 = mf.Hessian().hcore_generator(mol)
    for a, p in enumerate(atoms):
        H[a, :, a] -= 2*np.einsum("xymn,mn->xy", aa[:, :, p], weighted[p])
        for b, q in enumerate(atoms):
            H[a, :, b] -= 2*np.einsum("xymn,mn->xy", ab[:, :, p, q], weighted[p, q])
            if b <= a:
                t = np.einsum("xymn,mn->xy", h2(a, b), dens)
                H[a, :, b] += t
                if a != b:
                    H[b, :, a] += t.T
    H += mf.Hessian().hess_nuc(mol).transpose(0, 2, 1, 3)
    Soo = [s[:, :, :o] for s, o in zip(S, no)]
    more = [np.zeros_like(f) for f in F]                     # what the first-order fit and the grid kernel add to F
    for t in {id(q): q for q in (field.coul,)+((field.exch,) if field.a else ())}.values():
        fitted_part(mol, t, t is field.coul, field.a if t is field.exch else 0., w, cs, no, dens, atoms, Soo, H, F, more, mo, both)
    if field.ks and field.fine.nv:
        grid_part(field, cs, no, atoms, Soo, H, F, more, mo, both, matrix)
        if level and level < mf.grids.level:
            res.fine = Kernel(field, fitted.Functional(mf, fitted.points(mol, mf.grids, level), False), cs, no)
    rhs = []
    for f, g, s, e, o in zip(F, more, S, es, no):
        H -= w*(q := np.einsum("byij,axij->axby", s[:, :, :o], f[:, :, :o], optimize=True))+w*q.transpose(2, 3, 0, 1)
        H += 2*w*np.einsum("axij,byij,j->axby", s[:, :, :o], s[:, :, :o], e[:o], optimize=True)
        rhs.append((-(f+g)[:, :, o:]+s[:, :, o:]*e[:o]).reshape(3*natm, -1, o).transpose(0, 2, 1))
    b = res.flat(rhs)
    u, au = res.solve(rhs, tol=tol, fine=level > 0)
    H -= 2*w*(u @ b.T+b @ u.T-u @ au.T).reshape(H.shape)
    H = H.reshape(3*natm, -1)
    return (.5*(H+H.T)).reshape(natm, 3, natm, 3).transpose(0, 2, 1, 3)


def fitted_part(mol, t, J, K, w, cs, no, dens, atoms, Soo, H, F, more, mo, both):
    """Coulomb (J) and exchange (fraction K) of one fitted kernel."""
    n, nq, natm = mol.nao, t.q, mol.natm
    occ = [c[:, :o] for c, o in zip(cs, no)]
    aux = [slice(p, q) for p, q in t.aux.aoslice_by_atom()[:, 2:]]
    B = [(c.T @ t.half(o).reshape(n, -1)).reshape(c.shape[1], o.shape[1], nq) for c, o in zip(cs, occ)]     # (p i|Q), orthonormal
    z = [sl.blas.dtrsm(1., t.low, b[:o].reshape(-1, nq).T, lower=1, trans_a=1).reshape(nq, o, o, order="F").transpose(0, 2, 1).copy() for b, o in zip(B, no)]
    fit = sum(w*np.trace(q, axis1=1, axis2=2) for q in z)*J                                                 # z = metric^-1 (Q|ij)
    v1 = t.integrals(lambda m, x: x.intor("int2c2e_ip1", comp=3))
    two = -.5*np.outer(fit, fit)+.5*K*w*sum(q.reshape(nq, -1) @ q.reshape(nq, -1).T for q in z)
    p2, p11 = (t.integrals(lambda m, x: x.intor(k, comp=9)).reshape(3, 3, nq, nq) for k in ("int2c2e_ipip1", "int2c2e_ip1ip2"))
    for a, p in enumerate(aux):
        H[a, :, a] += 2*np.einsum("xypq,pq->xy", p2[:, :, p], two[p])
        for b, q in enumerate(aux):
            H[a, :, b] += 2*np.einsum("xypq,pq->xy", p11[:, :, p, q], two[p, q])
    del p2, p11
    # (D|Q)^x and the pairs (ij|Q)^x, i >= j
    d1, tri = np.zeros((natm, 3, nq)), [np.tril_indices(o) for o in no]
    y1 = [np.zeros((natm, 3, len(i), nq)) for i, _ in tri] if K else []
    if t.fast:                                               # second derivatives of (mn|Q), contracted
        H += t.fast.derivatives(t.pairs, dens, fit, [(o, q.transpose(1, 2, 0), -K*w) for o, q in zip(occ, z)] if K else (), hess=True)[1]
    Jm, nb, owner = np.zeros((3, n, n)), mol.nbas, np.repeat(np.arange(natm), [p.stop-p.start for p in atoms])
    into = np.zeros((natm, n)); into[owner, np.arange(n)] = 1
    for b, (s, r, q0, q1) in enumerate(t.aux.aoslice_by_atom()):
        q = slice(q0, q1)
        def three(name, comp):                               # [component, Q, n, m], derivatives on m first
            return t.integrals(lambda m, x: df.incore.aux_e2(m, x, name, aosym="s1", comp=comp, shls_slice=(0, nb, 0, nb, s, r))).transpose(0, 3, 2, 1)
        i1 = three("int3c2e_ip1", 3)
        if J:
            g = np.einsum("xqnm,nm->xqm", i1, dens)
            for a, p in enumerate(atoms):
                d1[a][:, q] -= 2*g[:, :, p].sum(2)
            d1[b][:, q] += 2*g.sum(2)
            jb = np.einsum("xqnm,q->xmn", i1, fit[q])
            Jm += jb
            for f, v in zip(F, mo(jb+jb.transpose(0, 2, 1))):
                f[b] += v
        for f, y, c, o, zz, (i, j) in zip(F, y1, cs, occ, z, tri) if K else ():
            zz = zz[q]
            M = np.matmul(o.T, i1).transpose(0, 3, 1, 2)      # [x, m, Q, j] = sum_n (dm n|Q) c_nj
            R = np.tensordot(M, zz, ((2, 3), (0, 1)))         # [x, m, i]
            total = [np.zeros((3, n, o.shape[1])), np.zeros((3, q1-q0, len(i)))]
            def work(k):
                add = [np.zeros_like(v) for v in total]
                for a in range(k.start, k.stop):
                    p = atoms[a]
                    m = np.tensordot(M[:, p], o[p], (1, 0))   # [x, Q, j, i]
                    m = (m+m.transpose(0, 1, 3, 2))[:, :, i, j]
                    y[a][:, :, q] -= m.transpose(0, 2, 1); add[1] += m
                    T = np.tensordot(np.matmul(i1[:, :, :, p], o[p]), zz, ((1, 3), (0, 1)))                 # [x, n, i]
                    f[a] += K*(np.matmul(c[p].T, R[:, p])+np.matmul(c.T, T)); add[0] += T
                return add
            for v in fitted.each(work, natm):
                total[0] += v[0]; total[1] += v[1]
            y[b][:, :, q] += total[1].transpose(0, 2, 1)
            f[b] -= K*np.matmul(c.T, R+total[0])
        if t.fast:
            continue
        G = fit[q, None, None]*dens
        for o, zz in zip(occ, z) if K else ():
            G = G-K*w*np.matmul(np.matmul(o, zz[q]), o.T)
        A1 = 2*np.einsum("xqnm,qnm->xm", three("int3c2e_ipip1", 9), G).reshape(3, 3, n)
        A2 = 2*np.einsum("xqnm,qnm->xmn", three("int3c2e_ipvip1", 9), G).reshape(3, 3, n, n)
        own, cross = np.einsum("xym,am->axy", A1, into), np.einsum("xymn,am,cn->axcy", A2, into, into, optimize=True)
        side = own+cross.sum(2)
        for a in range(natm):
            H[a, :, a] += own[a]
        H += cross
        H[:, :, b] -= side; H[b] -= side.transpose(2, 0, 1); H[b, :, b] += side.sum(0)
    if J:
        for f, v in zip(F, mo(both(Jm))):
            f += v
        # first-order fit: (D|Q)^x + occupied shift - V^x fit, orthonormal representation
        vf = np.einsum("xpq,q->xp", v1, fit)
        for a, p in enumerate(aux):
            d1[a][:, p] += vf[:, p]; d1[a] += np.einsum("xpq,p->xq", v1[:, p], fit[p])
        e = sl.solve_triangular(t.low, d1.reshape(-1, nq).T, lower=True).T.reshape(natm, 3, nq)
        e = e-w*sum(np.tensordot(s, b[:o], ((2, 3), (0, 1))) for s, b, o in zip(Soo, B, no))
        H += np.tensordot(e, e, (2, 2))
        for g, b in zip(more, B):
            g += np.tensordot(e, b, (2, 2))
    for g, y, b, s, zz, o, (i, j) in zip(more, y1, B, Soo, z, no, tri) if K else ():
        pack = zz[:, i, j]
        vz = np.tensordot(v1, pack, (2, 0)).transpose(0, 2, 1)
        for a, p in enumerate(aux):
            y[a][:, :, p] += vz[:, :, p]; y[a] += np.tensordot(v1[:, p], pack[p], (1, 0)).transpose(0, 2, 1)
        e = sl.blas.dtrsm(1., t.low, y.reshape(-1, nq).T, lower=1, overwrite_b=1).T.reshape(3*natm, len(i), nq)   # in place
        s = s.reshape(3*natm, o, o); g = g.reshape(3*natm, -1, o)
        v = e.reshape(3*natm, -1); d = np.repeat(np.where(i == j, 1., 2.), nq)
        h = np.zeros((3*natm, 3*natm))
        for k in range(0, v.shape[1], 65536):
            h += (v[:, k:k+65536]*d[k:k+65536]) @ v[:, k:k+65536].T
        # occupied shift of the contracted orbital: K^x(p i) = (p j|Q)[e(j i) - S(j k)(k i|Q)]
        cube = np.tensordot(b, b[:o], (2, 2))                # (p j|k i)
        g += K*np.tensordot(s, cube, ((1, 2), (1, 2)))
        full = np.zeros((o, o), int); full[i, j] = full[j, i] = np.arange(len(i))
        part = np.zeros((3*natm, o, o))
        def work(k):
            for a in range(k.start, k.stop):
                x = e[a][full].reshape(o, -1)                # [i, (j, Q)]
                g[a] -= K*(b.reshape(-1, o*nq) @ x.T)
                part[a] = b[:o].reshape(o, -1) @ x.T         # sum_jQ (k j|Q) e(i j)
        fitted.each(work, 3*natm)
        q = np.einsum("aik,bki->ab", s, part)
        h += -q-q.T+np.einsum("ajl,bjl->ab", np.tensordot(s, cube[:o], ((1, 2), (3, 0))), s)
        H -= K*w*h.reshape(H.shape)


def grid_part(field, cs, no, atoms, Soo, H, F, more, mo, both, coarse=2):
    """Exchange-correlation terms."""
    w, natm, n = field.w, len(atoms), len(cs[0])
    if field.fine.nv > 4:
        raise NotImplementedError("meta-GGA: use gradient differences")
    occ = [np.full(o, w) for o in no]
    second, third = ((4, 5, 6), (5, 7, 8), (6, 8, 9)), {}
    for i, k in enumerate(((0, 0, 0), (0, 0, 1), (0, 0, 2), (0, 1, 1), (0, 1, 2), (0, 2, 2), (1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2))):
        third[k] = 10+i
    def skeleton(k):
        fx = field.fine; m = min(4, fx.nv)
        at, ao, wt = fx.tile(k, 2 if m == 1 else 3)
        small = [c[at][:, :o] for c, o in zip(cs, no)]
        rho = fx.density(ao, small, occ)
        v = (fx.ni.eval_xc_eff(fx.xc, rho if len(rho) > 1 else rho[0], deriv=1, xctype=fx.kind)[1]*wt).reshape(rho.shape)
        diag, X, N = np.zeros((3, 3, n)), [], []
        for c, v in zip(small, v):
            g = [w*c @ (c.T @ ao[a]) for a in range(m)]
            mix = sum(g[a]*v[a] for a in range(m))
            for x in range(3):
                for y in range(x, 3):
                    d = np.einsum("mg,mg->m", ao[second[x][y]], mix)
                    for q in range(1, m):
                        d += np.einsum("mg,mg->m", ao[third[tuple(sorted((x, y, q-1)))]], g[0]*v[q])
                    diag[x, y, at] += 2*d
                    if x != y:
                        diag[y, x, at] += 2*d
            tail = sum(ao[a]*v[a] for a in range(1, m)) if m > 1 else None
            X.append(np.array([(ao[x+1]*v[0]+sum(ao[second[x][q-1]]*v[q] for q in range(1, m))) @ ao[0].T+(ao[x+1] @ tail.T if m > 1 else 0.) for x in range(3)]))
            half = [.5*v[0]*ao[x+1]+sum(ao[second[x][q-1]]*v[q] for q in range(1, m)) for x in range(3)]
            N.append(np.array([[a @ ao[y+1].T for y in range(3)] for a in half]))
        return at, diag, X, N
    first, cross, diag = [np.zeros((3, n, n)) for _ in cs], [np.zeros((3, 3, n, n)) for _ in cs], np.zeros((3, 3, n))
    for at, d, X, N in field.fine.run(skeleton):
        diag += d; grid = np.ix_(range(3), at, at)
        for f, c, x, q in zip(first, cross, X, N):
            f[grid] += x; c[np.ix_(range(3), range(3), at, at)] += q
    for a, p in enumerate(atoms):
        H[a, :, a] += diag[:, :, p].sum(2)
    for i, (f, q, c, o) in enumerate(zip(first, cross, cs, no)):
        F[i] += np.matmul(c.T, both(f) @ c[:, :o])
        q = 2*(q+q.transpose(1, 0, 3, 2))*(w*c[:, :o] @ c[:, :o].T)
        for a, p in enumerate(atoms):
            for b, r in enumerate(atoms):
                H[a, :, b] += q[:, :, p, r].sum((2, 3))
    # kernel: first-order density with the virtual rotation frozen
    def kernel(k, fx, matrix):
        m = min(4, fx.nv)
        at, ao, wt = fx.tile(k, 1 if m == 1 else 2)
        first = np.searchsorted(at, [p.start for p in atoms]); here = np.flatnonzero(np.diff(np.append(first, len(at))) > 0)
        small = [c[at] for c in cs]
        rho = fx.density(ao, [c[:, :o] for c, o in zip(small, no)], occ)
        fxc = (fx.ni.eval_xc_eff(fx.xc, rho if len(rho) > 1 else rho[0], deriv=2, xctype=fx.kind)[2]*wt).reshape(len(cs), fx.nv, len(cs), fx.nv, -1)
        psi = [np.array([c.T @ ao[a] for a in range(m)]) for c in small]
        r1 = np.zeros((len(cs), fx.nv, natm, 3, len(wt)))
        for r, c, p, s, o in zip(r1, small, psi, Soo, no):
            g = [w*c[:, :o] @ p[a, :o] for a in range(m)]
            for x in range(3):
                for q in range(m):
                    d = ao[x+1]*g[q]
                    if q:
                        d += ao[second[x][q-1]]*g[0]
                    r[q, here, x] -= 2*np.add.reduceat(d, first[here], axis=0)
            y = np.matmul(s, p[0, :o])                       # [atom, x, i, point]
            r[0] -= w*np.einsum("axig,ig->axg", y, p[0, :o])
            for q in range(1, m):
                r[q] -= 2*w*np.einsum("axig,ig->axg", y, p[q, :o])
        v = np.einsum("sqtrg,traxg->sqaxg", fxc, r1, optimize=True)
        if not matrix:
            v = v.reshape(-1, 3*natm, len(wt))
            return sum(a @ b.T for a, b in zip(v, r1.reshape(v.shape))).reshape(H.shape)
        out = []
        for u, p, o in zip(v, psi, no):
            u = u.reshape(fx.nv, 3*natm, 1, -1); f, step = np.zeros((3*natm, o, p.shape[1]-o)), max(1, 2000000//(o*len(wt)))
            seen = np.flatnonzero(np.abs(u).max(axis=(0, 2, 3)) > 1e-10)           # nuclei that reach this tile
            for k in range(0, len(seen), step):              # <a|v|i> for a batch of nuclei
                w0 = u[:, seen[k:k+step]]
                b = p[0, :o]*w0[0]
                for q in range(1, m):
                    b += p[q, :o]*w0[q]
                r = b.reshape(-1, len(wt)) @ p[0, o:].T
                for q in range(1, m):
                    r += (p[0, :o]*w0[q]).reshape(-1, len(wt)) @ p[q, o:].T
                f[seen[k:k+step]] = r.reshape(-1, o, p.shape[1]-o)
            out.append(f)
        return out
    # core densities make the energy term sensitive to the grid. Its matrix elements between i and a are not
    for h in field.fine.run(lambda k: kernel(k, field.fine, False)):
        H += h
    fx = field.fine if coarse >= field.mf.grids.level else fitted.Functional(field.mf, fitted.points(field.mf.mol, field.mf.grids, coarse), False)
    for out in fx.run(lambda k: kernel(k, fx, True)):
        for g, f, o in zip(more, out, no):
            g[:, :, o:] += f.transpose(0, 2, 1).reshape(natm, 3, -1, o)


@fitted.small_alone
def differences(mf, step=5e-3):
    """Hessian from central differences of analytic gradients."""
    x, surface = mf.mol.atom_coords(), fitted.Surface(mf)
    surface(x); start, rows = surface.orbitals, []
    for k in range(x.size):
        d = np.zeros(x.size); d[k] = step
        side = []
        for y in (x+d.reshape(x.shape), x-d.reshape(x.shape)):
            surface.orbitals, surface.tol = start, 1e-6
            side.append(surface(y)[1])
        rows.append((side[0]-side[1]).ravel()/(2*step))
    h = np.array(rows)
    return (.5*(h+h.T)).reshape(len(x), 3, len(x), 3).transpose(0, 2, 1, 3)
