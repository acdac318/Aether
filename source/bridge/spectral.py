"""Hermitian subspace solvers for the orthonormal representation, in hartree."""
import numpy as np
from scipy.linalg import eigh, ldl, qr


def _check(h, n):
    if (h.ndim != 2 or h.shape[0] != h.shape[1] or not 0 < n < h.shape[0]
            or not np.isfinite(h).all() or not np.allclose(h, h.T.conj(), rtol=0, atol=1e-11)):
        raise ValueError('Expected a finite Hermitian matrix and a nonempty occupied and vacant space')


def _inertia(h, shift):
    """LDL* count. Include the two-by-two pivots of indefinite factorizations."""
    # If none of the Gershgorin intervals crosses the shift, continuity
    # from the diagonal proves the count without an O(N^3) factorization.
    diag = h.diagonal().real
    radius = np.sum(abs(h), axis=1)-abs(diag)
    if np.min(abs(diag-shift)-radius) > 1e-10*max(1.,np.max(abs(diag))+np.max(radius)):
        return np.count_nonzero(diag < shift)
    a = h.copy(order='F')
    a.flat[::len(h)+1] = diag
    a.flat[::len(h)+1] -= shift
    _, d, _ = ldl(a, overwrite_a=True, check_finite=False)
    diag = d.diagonal().real.copy()
    j = np.flatnonzero(d.diagonal(1))
    if len(j):
        pairs = j[:, None] + np.array([0, 1])
        block = d[pairs[:, :, None], pairs[:, None, :]]
        diag[pairs] = np.linalg.eigvalsh(block)
    if np.min(abs(diag)) <= 1e-10 * max(1, abs(shift)):
        return None
    return np.count_nonzero(diag < 0)


def _ritz(h, y):
    q = qr(y, mode='economic', check_finite=False)[0]
    hq = h @ q
    w, u = np.linalg.eigh(q.T.conj() @ hq)
    return w, q @ u, hq @ u


def _certify(h, n, w, q, hq):
    # A missing lower mode can have exactly zero residual in a wrong subspace.
    r = np.linalg.norm(hq[:, :n] - q[:, :n]*w[:n])
    sep = .5 * (w[n]-w[n-1])
    return (np.isfinite(r) and sep > 1e-9 and r < min(1e-11, 5e-11*sep)
            and _inertia(h, w[n-1]+sep) == n)


def _bounds(h):
    diag = h.diagonal().real
    radius = np.sum(abs(h), axis=1)-abs(diag)
    return np.min(diag-radius), np.max(diag+radius)


def purified_density(h, occupied, tolerance=1e-10, max_steps=80):
    """Trace-correcting SP2, per-spin orthogonal projector. Exact fallback."""
    h = np.asarray(h, dtype=np.complex128 if np.iscomplexobj(h) else np.float64)
    _check(h, occupied)
    if not 0 < tolerance <= 1e-6 or not 0 < max_steps:
        raise ValueError('Invalid precision or iteration count')
    lo, hi = _bounds(h)
    n = len(h)
    it = 0
    if hi-lo > 1e-10:
        p = -h/(hi-lo)
        p.flat[::n+1] += hi/(hi-lo)
        for it in range(1, max_steps+1):
            p2 = p @ p
            err = np.linalg.norm(p-p2)
            tr = p.trace().real
            if not np.isfinite(err) or err > n:
                break
            if err < tolerance and abs(tr-occupied) < tolerance:
                # Check that rounding has not swapped occupied and virtual sectors.
                identity = np.eye(n)
                occ = qr(p, pivoting=True, check_finite=False)[0][:, :occupied]
                unocc = qr(identity-p, pivoting=True, check_finite=False)[0][:, :n-occupied]
                top = np.linalg.eigvalsh(occ.T.conj() @ (h @ occ))[-1]
                bot = np.linalg.eigvalsh(unocc.T.conj() @ (h @ unocc))[0]
                gap = bot-top
                res = np.linalg.norm(h@occ - occ@(occ.T.conj()@(h@occ)))
                if (gap > 1e-9 and res < min(tolerance*gap/4, 1e-11)
                        and _inertia(h, (top+bot)*.5) == occupied):
                    return occ@occ.T.conj(), dict(mode='sp2', steps=it, residual=float(res))
                break
            p = p2 if tr >= occupied else 2*p-p2
            p = (p+p.T.conj())*.5
    w, v = np.linalg.eigh(h)
    if w[occupied]-w[occupied-1] <= 1e-10:
        raise ValueError('Degenerate frontier. Supply a physical occupation rule.')
    q = v[:, :occupied]
    return q@q.T.conj(), dict(mode='dense-fallback', steps=it)


def _filter_step(h, q, low, high, degree):
    # Map the high-energy interval to [-1,1]. Orthogonalize between short
    # polynomials so that slowly converging occupied directions survive.
    c, scale = .5*(high+low), 2/(high-low)
    z = ((h @ q)-c*q)*scale
    for _ in range(1, degree):
        q, z = z, (2*scale)*((h @ z)-c*z)-q
    return z


def filtered(f, edge, previous, stats):
    result = []
    for i, h in enumerate(f):
        basis = None
        # The extra column estimates the cutoff; it is not used for density.
        if previous is not None and previous[i].shape == (len(h), edge+1):
            try:
                _, high = _bounds(h)
                op = h
                if len(h) >= 128 and np.count_nonzero(h) < h.size*.15:
                    from scipy.sparse import csr_matrix
                    op = csr_matrix(h)
                w, q, hq = _ritz(op, previous[i])
                for step in range(9):
                    if _certify(h, edge, w, q, hq):
                        basis = q
                        stats['accepted'] += 1
                        stats['polynomialSteps'] = stats.get('polynomialSteps', 0)+step
                        break
                    if step == 8 or high-w[edge] <= 1e-12 or w[edge]-w[edge-1] <= 1e-9:
                        break
                    z = _filter_step(op, q, w[edge], high, 6)
                    if not np.isfinite(z).all():
                        break
                    w, q, hq = _ritz(op, z)
            except np.linalg.LinAlgError:
                basis = None
            if basis is None:
                stats['fallbacks'] += 1
        if basis is None:
            basis = eigh(h, subset_by_index=(0, edge), driver='evr')[1]
            stats['subsetSolves'] += 1
        result.append(basis)
    return None, np.asarray(result)

