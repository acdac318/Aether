"""Quasi-Newton minimiser in redundant internal coordinates (bohr, hartree).
Lindh model Hessian, rational-function step, trust radius, BFGS history. numpy only."""
import numpy as np

COV = dict(H=.31, He=.28, Li=1.28, Be=.96, B=.84, C=.76, N=.71, O=.66, F=.57, Ne=.58, Na=1.66, Mg=1.41, Al=1.21, Si=1.11,
           P=1.07, S=1.05, Cl=1.02, Ar=1.06, K=2.03, Ca=1.76, Sc=1.70, Ti=1.60, V=1.53, Cr=1.39, Mn=1.50, Fe=1.42, Co=1.38,
           Ni=1.24, Cu=1.32, Zn=1.22, Ga=1.22, Ge=1.20, As=1.19, Se=1.20, Br=1.20, Kr=1.16, I=1.39)
BOHR = .529177210903
ROW = lambda s: 0 if s in ("H", "He") else 1 if s in ("Li", "Be", "B", "C", "N", "O", "F", "Ne") else 2
ALPHA = np.array([[1., .3949, .3949], [.3949, .28, .28], [.3949, .28, .28]])
RREF = np.array([[1.35, 2.10, 2.53], [2.10, 2.87, 3.40], [2.53, 3.40, 3.40]])


class InvalidChart(Exception):
    """No reliable full internal chart. Continue from the accepted geometry."""


def _eigh(a):
    try:
        return np.linalg.eigh(a)
    except np.linalg.LinAlgError as error:
        raise InvalidChart from error


def _cross3(a, b):
    """Only 3-component vectors occur in the internal-coordinate Jacobian."""
    return np.array((a[1]*b[2] - a[2]*b[1],
                     a[2]*b[0] - a[0]*b[2],
                     a[0]*b[1] - a[1]*b[0]))


class Internals:
    """Bonds, angles, linear bends, proper torsions and out-of-plane coordinates."""
    def __init__(self, symbols, x):
        self.sym, n = symbols, len(symbols)
        r = np.linalg.norm(x[:, None]-x[None], axis=2)
        cov = np.array([COV.get(s, 1.4) for s in symbols])/BOHR
        bond = (r < 1.3*(cov[:, None]+cov[None])) & ~np.eye(n, dtype=bool)
        # Only connected, lightly coordinated molecules are supported.
        # Do not invent bonds between fragments, or allocate dense, high-rank
        # coordinate spaces on congested contact graphs.
        if (np.any(r + np.eye(n)*10 < .72*(cov[:, None]+cov[None]))
                or np.max(bond.sum(axis=1)) > 4):
            raise InvalidChart
        connected = np.arange(n) == 0
        for _ in range(n):
            connected |= bond[connected].any(axis=0)
        if not connected.all():
            raise InvalidChart
        self.nb = [list(np.where(b)[0]) for b in bond]
        self.build(x)

    def build(self, x):
        nb, n, c = self.nb, len(self.sym), []
        for i in range(n):
            c += [("r", i, j) for j in nb[i] if j > i]
        ang = lambda i, j, k: self.angle(x, i, j, k)[0]
        for j in range(n):
            for u, i in enumerate(nb[j]):
                for k in nb[j][u+1:]:
                    c += [("a", i, j, k)] if ang(i, j, k) < 2.97 else [("l", i, j, k, 0), ("l", i, j, k, 1)]
        for j in range(n):
            for k in nb[j]:
                if k <= j:
                    continue
                for i in nb[j]:
                    for l in nb[k]:
                        if i != k and l != j and i != l and .17 < ang(i, j, k) < 2.97 and .17 < ang(j, k, l) < 2.97:
                            c.append(("t", i, j, k, l))
        for j in range(n):
            if len(nb[j]) == 3:
                i, k, l = nb[j]
                if ang(i, j, k)+ang(k, j, l)+ang(i, j, l) > 6.0:  # nearly planar centre
                    c += [("o", j, i, k, l), ("o", j, k, l, i), ("o", j, l, i, k)]
        self.c = c
        self.axes = {}
        for q in c:
            if q[0] == "l":
                i, j, k = q[1:4]
                u = (x[k]-x[i])/np.linalg.norm(x[k]-x[i])
                e = np.eye(3)[np.argmin(abs(u))]
                a = _cross3(u, e); a /= np.linalg.norm(a)
                self.axes[q] = a if q[4] == 0 else _cross3(u, a)

    @staticmethod
    def angle(x, i, j, k):
        u, v = x[i]-x[j], x[k]-x[j]
        a, b = np.linalg.norm(u), np.linalg.norm(v)
        u, v = u/a, v/b
        co = np.clip(u @ v, -1, 1); si = max(np.sqrt(1-co*co), 1e-8)
        gi, gk = (co*u-v)/(a*si), (co*v-u)/(b*si)
        return np.arccos(co), gi, -gi-gk, gk

    def eval(self, x):
        q, B = np.zeros(len(self.c)), np.zeros((len(self.c), x.size))
        for m, c in enumerate(self.c):
            row = B[m].reshape(-1, 3)
            if c[0] == "r":
                _, i, j = c
                d = x[i]-x[j]; r = np.linalg.norm(d)
                q[m] = r; row[i] = d/r; row[j] = -d/r
            elif c[0] == "a":
                _, i, j, k = c
                q[m], row[i], row[j], row[k] = self.angle(x, i, j, k)
            elif c[0] == "l":
                _, i, j, k, _ = c
                w = self.axes[c]
                u, v = x[i]-x[j], x[k]-x[j]
                a, b = np.linalg.norm(u), np.linalg.norm(v)
                q[m] = w @ (u/a+v/b)
                row[i] = (w-(w @ u)*u/a**2)/a; row[k] = (w-(w @ v)*v/b**2)/b; row[j] = -row[i]-row[k]
            elif c[0] == "t":
                _, i, j, k, l = c
                b1, b2, b3 = x[j]-x[i], x[k]-x[j], x[l]-x[k]
                n1, n2, r2 = _cross3(b1, b2), _cross3(b2, b3), np.linalg.norm(b2)
                q[m] = np.arctan2(r2*(b1 @ n2), n1 @ n2)
                gi, gl = -r2*n1/(n1 @ n1), r2*n2/(n2 @ n2)
                s, t = (b1 @ b2)/r2**2, (b3 @ b2)/r2**2
                row[i], row[l] = gi, gl
                row[j] = -gi*(1+s)+gl*t
                row[k] = -gl*(1+t)+gi*s
            else:  # sine of the out-of-plane angle, with its exact Jacobian
                _, j, i, k, l = c
                vectors = x[[i,k,l]] - x[j]
                lengths = np.linalg.norm(vectors, axis=1)
                unit = vectors/lengths[:,None]
                w = _cross3(unit[1], unit[2])
                norm = np.linalg.norm(w)
                if norm < 1e-8:
                    raise InvalidChart
                normal = w/norm
                q[m] = unit[0] @ normal
                tangent = (unit[0] - q[m]*normal)/norm
                deriv = np.array([normal, _cross3(unit[2], tangent),
                                  _cross3(tangent, unit[1])])
                deriv -= (deriv*unit).sum(axis=1)[:,None]*unit
                row[[i,k,l]] = deriv/lengths[:,None]
                row[j] = -row[[i,k,l]].sum(axis=0)
        if not np.isfinite(B).all() or not np.isfinite(q).all():
            raise InvalidChart
        return q, B

    def diff(self, a, b):
        d = a-b
        for m, c in enumerate(self.c):
            if c[0] == "t":
                d[m] -= 2*np.pi*np.round(d[m]/(2*np.pi))
        return d

    def hessian(self, x):
        def rho(i, j):
            a, b = ROW(self.sym[i]), ROW(self.sym[j])
            return np.exp(ALPHA[a, b]*(RREF[a, b]**2-np.sum((x[i]-x[j])**2)))
        h = []
        for c in self.c:
            if c[0] == "r":
                h.append(.45*rho(c[1], c[2]))
            elif c[0] in "al":
                h.append(.15*rho(c[1], c[2])*rho(c[2], c[3]))
            elif c[0] == "t":
                h.append(.005*rho(c[1], c[2])*rho(c[2], c[3])*rho(c[3], c[4]))
            else:
                h.append(.045)
        return np.maximum(np.array(h), .002)


def minimise(symbols, x, fun, gmax=3e-5, maxiter=200, trust=.3, callback=None, hess=None, state=None,
             trial_ok=None, trial_feasible=None):
    """fun(x[natm,3] bohr) -> energy, gradient. Returns the last accepted point and the trace.

    Optional trial_feasible(z) can veto a proposal before the electronic
    solve. It cannot approve a step or bypass the subsequent state checks.
    Optional trial_ok() inspects the just-solved electronic state. A veto
    shortens the step without updating the geometry, Hessian or callback.
    """
    x = np.array(x, float)
    ic = Internals(symbols, x) if state is None or "ic" not in state else state["ic"]
    e, g = fun(x)
    trace = [(e, abs(g).max())]
    if callback:
        callback(x, e, g)
    H = None if state is None else state.get("H")
    rebuilt = 0
    # Reuse only the accepted geometry's chart, within this invocation.
    # A rejected trial must never advance the BFGS reference.
    accepted = None
    for it in range(maxiter):
        if state is not None:
            state.update(ic=ic, H=H)
        if abs(g).max() <= gmax:
            return x, e, g, trace, True
        if accepted is None or not np.array_equal(x, accepted[0]):
            q, B = ic.eval(x)
            G = B @ B.T
            w, u = _eigh(G)
            k = w > 1e-7*w[-1]
        else:
            _, q, B, G, w, u, k = accepted
            accepted = None
        if np.count_nonzero(k) < x.size-6:
            raise InvalidChart
        Gi = (u[:, k]/w[k]) @ u[:, k].T
        P = G @ Gi
        gq = Gi @ (B @ g.ravel())
        if H is None:
            H = np.diag(ic.hessian(x)) if hess is None else Gi @ B @ hess @ B.T @ Gi
        # rational function step in the non-redundant space
        V = u[:, k]
        h, y = V.T @ H @ V, V.T @ gq
        ew, ev = _eigh(h)
        gy = ev.T @ y
        lam = 0.
        for _ in range(60):
            new = np.sum(gy*gy/(lam-ew)) if lam < min(ew[0], 0)-1e-14 or ew[0] > 0 else None
            if new is None:
                lam = min(ew[0], 0)-1e-3; continue
            if abs(new-lam) < 1e-14:
                break
            lam = new if new < min(ew[0], 0.) or ew[0] > 0 and new <= 0 else .5*(lam+min(ew[0], 0.)-1e-4)
        step = -gy/(ew-lam)
        size = np.linalg.norm(step)
        if size > trust:
            lo, hi = 0., 1.
            shift = lambda s: -gy/(ew-lam+s)
            while np.linalg.norm(shift(hi)) > trust:
                hi *= 2
            for _ in range(60):
                mid = .5*(lo+hi)
                lo, hi = (mid, hi) if np.linalg.norm(shift(mid)) > trust else (lo, mid)
            step = shift(hi)
        dq = V @ (ev @ step)
        for attempt in range(12):
            # back transformation to Cartesians
            z, best = x, np.inf
            for iteration in range(30):
                if iteration == 0:
                    # Every attempt starts at x. Preserve the order of the
                    # two projections rather than using a rounded inverse.
                    Bz, wz, uz, kz = B, w, u, k
                    left = P @ dq
                else:
                    qz, Bz = ic.eval(z)
                    left = P @ (dq-ic.diff(qz, q))
                    wz, uz = _eigh(Bz @ Bz.T)
                    kz = wz > 1e-7*wz[-1]
                dx = Bz.T @ ((uz[:, kz]/wz[kz]) @ (uz[:, kz].T @ left))
                z = z+dx.reshape(-1, 3)
                if abs(dx).max() < 1e-9:
                    break
                displacement = np.linalg.norm(dx)
                if displacement > 4*best:
                    z = x+(B.T @ (Gi @ dq)).reshape(-1, 3); break
                best = min(best, displacement)
            qn, Bn = ic.eval(z)
            real = ic.diff(qn, q)
            predicted = gq @ real+.5*real @ H @ real
            if (np.linalg.norm(z-x,axis=1).max() <= .5
                    and (trial_feasible is None or trial_feasible(z))):
                # Let SCF, resource and cancellation errors reach the caller.
                trial = z.copy()
                en, gn = fun(z)
                if ((en < e or (en == e and abs(gn).max() < abs(g).max()))
                        and (trial_ok is None or trial_ok())):
                    break
            dq *= .35
            trust = max(np.linalg.norm(dq), 1e-3)*.5
        else:
            return x, e, g, trace, False
        ratio = (en-e)/predicted if predicted < 0 else 1.
        size = np.linalg.norm(dq)
        if ratio > .75 and size > .8*trust:
            trust = min(2*trust, 1.0)
        elif ratio < .25:
            trust = max(.5*size, 1e-3)
        if not np.array_equal(z, trial):
            qn, Bn = ic.eval(z)
            trial = z.copy()
        Gn = Bn @ Bn.T
        wn, un = _eigh(Gn); kn = wn > 1e-7*wn[-1]
        gqn = (un[:, kn]/wn[kn]) @ (un[:, kn].T @ (Bn @ gn.ravel()))
        s, y = ic.diff(qn, q), gqn-gq
        sy, Hs = s @ y, H @ s
        sHs = s @ Hs
        if sHs > 0:
            if sy < .2*sHs:  # Powell damping keeps the matrix positive definite
                th = .8*sHs/(sHs-sy); y = th*y+(1-th)*Hs; sy = s @ y
            H = H+np.outer(y, y)/sy-np.outer(Hs, Hs)/sHs
        x, e, g = z, en, gn
        trace.append((e, abs(g).max()))
        if callback:
            callback(x, e, g)
        # angles that opened to 180 degrees need another coordinate set
        bad = any((c[0] == "a" and qn[m] > 3.05) for m, c in enumerate(ic.c))
        if bad and rebuilt < 3:
            ic.build(x); H = None; rebuilt += 1
            accepted = None
        else:
            accepted = trial, qn, Bn, Gn, wn, un, kn
    return x, e, g, trace, abs(g).max() <= gmax
