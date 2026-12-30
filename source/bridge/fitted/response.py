"""Linear response on the shared fitted core: excitation energies and coupled-perturbed orbitals.

    mf, field = solve(mf)
    r = Response(mf, field)
    r.excite(5)                       # TDA singlets (spin-conserving states of an open shell)
    r.excite(5, tda=False)            # full TDDFT / TDHF
    r.solve(rhs)                      # coupled-perturbed equations for many right-hand sides at once

One contraction with (ia|Q), (ij|Q), (ab|Q) and orbital values on a grid serves all of them. Iterations run on a coarse
grid. The converged vectors are then evaluated once with the requested grid, which is second order in their error.
"""
import numpy as np
from pyscf.data.nist import HARTREE2EV
from . import core as fitted


class Kernel:
    """Orbital values and the second functional derivative on one grid."""
    def __init__(self, field, functional, orbitals, occupied):
        self.f, self.c, self.o, self.tiles, f = functional, orbitals, occupied, [], functional
        self.m = min(4, f.nv)
        occ = [np.full(o, field.w) for o in occupied]
        def work(k):
            at, ao, wt = f.tile(k)
            psi = [np.array([c[at].T @ ao[a] for a in range(self.m)]) for c in orbitals]
            rho = f.density(ao, [c[at][:, :o] for c, o in zip(orbitals, occupied)], occ)
            fxc = f.ni.eval_xc_eff(f.xc, rho if len(rho) > 1 else rho[0], deriv=2, xctype=f.kind)[2]
            s = len(orbitals)
            return psi, (fxc*wt).reshape(s, f.nv, s, f.nv, -1)
        self.work = work

    def __call__(self, xs, keep):
        """xs[s] = [vector, i, a]. Returns the same shapes: matrix elements of the response potential."""
        f, nv, n, m = self.f, self.f.nv, len(xs[0]), self.m
        if keep and not self.tiles:
            self.tiles = f.run(self.work)
        def work(k):
            psi, fxc = self.tiles[k] if keep else self.work(k)
            g = fxc.shape[-1]
            rho = np.zeros((n, len(xs), nv, g))
            for s, (x, p, o) in enumerate(zip(xs, psi, self.o)):
                # y[a] = sum_a X(i,a) psi_a, for the value and the gradient components
                y = np.array([np.matmul(x, p[a, o:]) for a in range(m)])       # [component, vector, i, point]
                rho[:, s, 0] = 2*np.einsum("ig,vig->vg", p[0, :o], y[0])
                for a in range(1, m):
                    rho[:, s, a] = 2*(np.einsum("ig,vig->vg", p[a, :o], y[0])+np.einsum("ig,vig->vg", p[0, :o], y[a]))
                    if nv > 4:
                        rho[:, s, 4] += np.einsum("ig,vig->vg", p[a, :o], y[a])
            v = np.einsum("satbg,vtbg->vsag", fxc, rho)
            out = []
            for s, (p, o) in enumerate(zip(psi, self.o)):
                a = v[:, s]
                r = np.zeros((n, o, p.shape[1]-o))
                for q in range(n):
                    b = p[0, :o]*a[q, 0]
                    for t in range(1, m):
                        b = b+p[t, :o]*a[q, t]
                    r[q] = b @ p[0, o:].T
                    for t in range(1, m):
                        b = p[0, :o]*a[q, t]
                        if nv > 4:
                            b = b+.5*p[t, :o]*a[q, 4]
                        r[q] += b @ p[t, o:].T
                out.append(r)
            return out
        total = [np.zeros_like(x) for x in xs]
        for out in f.run(work):
            for t, r in zip(total, out):
                t += r
        return total


class Response:
    def __init__(self, mf, field, level=0):
        self.mf, self.field, w = mf, field, field.w
        c, o, e = ([np.asarray(a)] if field.rks else list(a) for a in (mf.mo_coeff, mf.mo_occ, mf.mo_energy))
        self.c, self.o, self.e = c, [int((a > 0).sum()) for a in o], e
        self.gap = [b[None, k:]-b[:k, None] for b, k in zip(e, self.o)]
        self.scale = w                                       # both spins of a closed shell respond together
        self.ov, self.oo, self.vv = [], [], []
        for a, k in zip(c, self.o):
            t = field.coul
            self.ov.append(self.block(t, a[:, :k], a[:, k:]))
            if field.a:
                t = field.exch
                self.oo.append(self.block(t, a[:, :k], a[:, :k])); self.vv.append(self.block(t, a[:, k:], a[:, k:]))
        self.xov = self.ov if field.exch is field.coul or not field.a else [self.block(field.exch, a[:, :k], a[:, k:]) for a, k in zip(c, self.o)]
        single = lambda blocks: [b.astype(np.float32) for b in blocks]            # exchange products run in FP32
        self.oo, self.vv, self.xov = single(self.oo), single(self.vv), single(self.xov) if field.a else self.xov
        self.vo = [b.transpose(1, 0, 2).copy() for b in self.xov] if field.a else []
        self.coarse = self.fine = None; self.level = level-1
        if field.ks and field.fine.nv:
            self.fine = Kernel(field, field.fine, c, self.o)
            self.refine()

    def refine(self):
        """Move the iterations to the next finer grid."""
        self.level += 1
        g = fitted.points(self.mf.mol, self.mf.grids, self.level)
        self.coarse = Kernel(self.field, fitted.Functional(self.mf, g, True), self.c, self.o)

    @staticmethod
    def block(t, a, b):
        """(p q|Q) as [p, q, Q]."""
        x = t.half(b).reshape(len(a), -1)
        return (a.T @ x).reshape(a.shape[1], b.shape[1], -1)

    def product(self, xs, sign=0, fine=False):
        """A X for sign 0, (A + B) X or (A - B) X for sign 1 or -1. xs[s] = [vector, i, a]."""
        n, out = len(xs[0]), [x*g for x, g in zip(xs, self.gap)]
        if sign >= 0:
            d = (1+sign)*sum(self.scale*np.tensordot(x, b, 2) for x, b in zip(xs, self.ov))
            k = self.fine if fine else self.coarse
            v = k([x*(self.scale/2) for x in xs], not fine) if k else [0.]*len(xs)
            for r, b, u in zip(out, self.ov, v):
                r += np.tensordot(d, b, (1, 2))+(1+sign)*u
        if self.field.a:
            for x, r, ij, ab, ia, ai in zip(xs, out, self.oo, self.vv, self.xov, self.vo):
                o, v, _ = ia.shape; x = x.astype(np.float32)
                def work(k):
                    for m in range(k.start, k.stop):
                        y = np.matmul(x[m].T, ij)                              # [i, b, Q] = sum_j (ij|Q) X_jb
                        r[m] -= self.field.a*(y.reshape(o, -1) @ ab.reshape(v, -1).T)
                        if sign:
                            y = np.matmul(x[m], ia)                            # [i, j, Q] = sum_b (ib|Q) X_jb
                            r[m] -= sign*self.field.a*(y.reshape(o, -1) @ ai.reshape(v, -1).T)
                fitted.each(work, n)
        return out

    # amplitudes of all spins as one row
    def flat(self, xs): return np.concatenate([x.reshape(len(x), -1) for x in xs], axis=1)
    def split(self, y):
        cut = np.cumsum([0]+[g.size for g in self.gap])
        return [y[:, a:b].reshape(-1, *g.shape) for a, b, g in zip(cut[:-1], cut[1:], self.gap)]
    def act(self, y, sign, fine=False): return self.flat(self.product(self.split(y), sign, fine))

    def reduced(self, b, p, m):
        """Lowest solutions of the paired problem in the span of b. Returns w, right (X+Y) and left (X-Y) coefficients."""
        p, m = b @ p.T, b @ m.T
        e, u = np.linalg.eigh(.5*(m+m.T))
        root = (u*np.sqrt(np.maximum(e, 1e-12))) @ u.T
        w2, t = np.linalg.eigh(root @ (.5*(p+p.T)) @ root)
        w = np.sqrt(np.maximum(w2, 1e-12))
        r = (root @ t)/np.sqrt(w)
        return w, r.T, ((p @ r)/w).T

    def excite(self, roots=5, tda=True, tol=1e-5, cycles=60, polish=True, first=None):
        """Lowest excitation energies (eV), oscillator strengths, transition dipoles and amplitudes."""
        gap = np.concatenate([g.ravel() for g in self.gap]); size = len(gap); roots = min(roots, size)
        if first is None:
            low = np.argsort(gap)[:min(size, max(2*roots, roots+4))]
            b = np.zeros((len(low), size)); b[np.arange(len(low)), low] = 1
        else:
            b = np.linalg.qr(first.T)[0].T
        signs = (0,) if tda else (1, -1)
        acts = [self.act(b, s) for s in signs]
        for it in range(cycles):
            if tda:
                w, u = np.linalg.eigh(b @ acts[0].T); w, u = w[:roots], u.T[:roots]
                r = [u @ acts[0]-w[:, None]*(u @ b)]
            else:
                w, right, left = self.reduced(b, *acts); w, right, left = w[:roots], right[:roots], left[:roots]
                r = [right @ acts[0]-w[:, None]*(left @ b), left @ acts[1]-w[:, None]*(right @ b)]
            size_r = np.array([np.linalg.norm(q, axis=1) for q in r])
            if size_r.max() < tol:
                break
            new = np.concatenate([q[s > tol]/np.where(abs(d := w[s > tol, None]-gap) < 1e-3, 1e-3, d) for q, s in zip(r, size_r)])
            for _ in range(2):
                new -= (new @ b.T) @ b
                e, v = np.linalg.eigh(new @ new.T); k = e > 1e-10*max(e[-1], 1e-300)
                new = (v[:, k]/np.sqrt(e[k])).T @ new
            b = np.concatenate((b, new)); acts = [np.concatenate((a, self.act(new, s))) for a, s in zip(acts, signs)]
        else:
            raise RuntimeError("Excited states did not converge")
        self.cycles, self.vectors = it+1, len(b)*len(signs)
        if tda:
            x, y = u @ b, None
            if polish and self.fine:                         # Rayleigh-Ritz with the requested grid
                z = self.act(x, 0, True); w, v = np.linalg.eigh(x @ z.T); x = v.T @ x
                left_over = np.linalg.norm(v.T @ z-w[:, None]*x, axis=1).max()
            total = x
        else:
            total, diff = right @ b, left @ b
            if polish and self.fine:
                q, _ = np.linalg.qr(np.concatenate((total, diff)).T); q = q.T
                p, m = self.act(q, 1, True), self.act(q, -1, True)
                w, right, left = self.reduced(q, p, m); w, right, left = w[:roots], right[:roots], left[:roots]
                total, diff = right @ q, left @ q
                left_over = np.linalg.norm(right @ p-w[:, None]*diff, axis=1).max()
            x, y = .5*(total+diff), .5*(total-diff)
        if polish and self.fine and left_over > 2e-3 and self.level < self.field.fine.grids.level:
            self.refine()                                    # the coarse kernel was too poor for this functional
            return self.excite(roots, tda, tol, cycles, polish, total if tda else np.concatenate((total, diff)))
        with self.mf.mol.with_common_orig((0, 0, 0)):
            r = self.mf.mol.intor_symmetric("int1e_r", comp=3)
        dip = np.concatenate([np.array([c[:, :o].T @ q @ c[:, o:] for q in r]).reshape(3, -1) for c, o in zip(self.c, self.o)], axis=1)
        moment = np.sqrt(self.scale)*total @ dip.T
        return dict(energy=w*HARTREE2EV, strength=2/3*w*np.sum(moment**2, axis=1), dipole=moment, x=x, y=y)

    def solve(self, rhs, tol=1e-3, cycles=30, fine=True):
        """U and (A + B) U for (A + B) U = rhs, one shared subspace for all right-hand sides. Iterations stop early and
        use the coarse grid: with the returned accurate products the stationary form 2 U.r - U.(A+B)U is second order."""
        gap, r = np.concatenate([g.ravel() for g in self.gap]), self.flat(rhs)
        scale = np.maximum(np.linalg.norm(r, axis=1), 1e-8)
        def basis(new, b):
            for _ in range(2):
                if b is not None:
                    new = new-(new @ b.T) @ b
                e, v = np.linalg.eigh(new @ new.T); k = e > 1e-8*max(e[-1], 1e-300)
                new = (v[:, k]/np.sqrt(e[k])).T @ new
            return new
        b = basis(r/scale[:, None]/gap, None); a = self.act(b, 1)
        for it in range(cycles):
            y = np.linalg.solve(b @ a.T, b @ r.T).T
            left = r-y @ a
            error = np.linalg.norm(left, axis=1)/scale
            if error.max() < tol:
                break
            new = basis((left/scale[:, None]/gap)[error > tol], b)
            b, a = np.concatenate((b, new)), np.concatenate((a, self.act(new, 1)))
        else:
            raise RuntimeError("Orbital response did not converge")
        self.cycles, self.vectors = it+1, len(b)
        u = y @ b
        return u, self.act(u, 1, True) if fine and self.fine else y @ a
