"""Residual-checked matrix cross interpolation for many static perturbations.

Only the perturbation matrix is compressed. The electronic Hessian is applied
without forming it. No tensor-train factorization and no response fitting.
"""
import numpy as np


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _real(a):
    _check(not np.iscomplexobj(a), 'Expected a real array')
    a = np.asarray(a, dtype=float)
    _check(np.isfinite(a).all(), 'Nonfinite response data')
    return a


def _cross(b, diagonal, tol, limit, check):
    """Complete-pivot adaptive cross approximation, with column rescaling."""
    scaled = b / np.sqrt(diagonal[:, None])
    scale = np.linalg.norm(scaled, axis=0)
    scale[scale == 0] = 1.
    scaled /= scale
    work = scaled.copy()
    rows, cols = [], []
    while len(cols) < limit and np.max(np.linalg.norm(work, axis=0)) > tol:
        check()
        i, j = np.unravel_index(np.argmax(abs(work)), work.shape)
        if abs(work[i, j]) <= 64*np.finfo(float).eps:
            break
        rows.append(int(i))
        cols.append(int(j))
        work -= work[:, j, None] * (work[i] / work[i, j])
        work[i] = 0.
        work[:, j] = 0.
    if not cols:
        return [], [], None
    # Stable refit on the sampled rows. The full response residual remains
    # the acceptance test even if the interpolation is ill conditioned.
    coeff = np.linalg.lstsq(scaled[rows][:,cols], scaled[rows], rcond=1e-13)[0]
    coeff *= scale / scale[cols,None]
    coeff[:,cols] = np.eye(len(cols))
    return rows, cols, coeff


def solve(action, rhs, diagonal, *, tolerance=1e-9, cross_tolerance=None,
          rank_limit=None, batch=16, max_steps=100, check=lambda: None):
    """Solve a real SPD system with columns of independent perturbations.

    action(X) takes (dimension, vectors) arrays. diagonal is a positive
    preconditioner. rank_limit=0 disables cross interpolation. Unverified
    columns are retried independently, with failure reported explicitly.
    """
    b, d = _real(rhs), _real(diagonal)
    _check(b.ndim == 2 and min(b.shape) > 0 and d.shape == (len(b),)
           and np.min(d) > 0, 'Invalid perturbations or diagonal')
    n, m = b.shape
    if cross_tolerance is None:
        cross_tolerance = .1*tolerance
    if rank_limit is None:
        rank_limit = min(n,m)
    _check(type(rank_limit) is int and rank_limit >= 0 and type(batch) is int
           and batch >= 1 and type(max_steps) is int and max_steps >= 1,
           'Invalid rank, batch or iteration count')
    _check(0 < tolerance <= 1e-3 and 0 < cross_tolerance <= 1,
           'Invalid solver tolerance')
    diag = dict(actionCalls=0, actionColumns=0, maxIterations=0, corrections=0)
    lengths = np.linalg.norm(b, axis=0)
    _check(np.isfinite(lengths).all() and not np.any(b[:,lengths == 0]),
           'Response perturbations outside numerical range')
    bound = lengths*tolerance
    def apply(x):
        check()
        diag['actionCalls'] += 1
        diag['actionColumns'] += x.shape[1]
        hx = _real(action(x))
        _check(hx.shape == x.shape, 'Invalid action dimensions')
        return hx

    def cg(ids):
        # Independent step lengths and early exits within one batched action.
        z = np.zeros((n,len(ids)))
        active = np.arange(len(ids))
        r = b[:,ids].copy()
        p = r / d[:,None]
        rz = np.sum(p*r, axis=0)
        for it in range(max_steps):
            diag['maxIterations'] = max(diag['maxIterations'], it+1)
            hp = apply(p)
            curvature = np.sum(p*hp, axis=0)
            _check(np.all(curvature > 0), 'Nonpositive curvature. Check the electronic reference.')
            step = rz/curvature
            z[:,active] += p*step
            r -= hp*step
            live = np.linalg.norm(r, axis=0) > .05*bound[ids[active]]
            if not np.any(live):
                break
            active = active[live]
            r = r[:,live]
            u = r / d[:,None]
            next_rz = np.sum(r*u, axis=0)
            p = u + p[:,live]*(next_rz/rz[live])
            rz = next_rz
        return z

    x = np.zeros_like(b)
    def batches(ids):
        for start in range(0,len(ids),batch):
            yield np.asarray(ids[start:start+batch],dtype=int)
    def verify(ids):
        res = np.zeros(m)
        for block in batches(ids):
            res[block] = np.linalg.norm(apply(x[:,block])-b[:,block], axis=0)
        return res

    live = np.flatnonzero(lengths > 0)
    rows, cols, coeff = ([],[],None)
    if rank_limit and len(live)>1:
        rows,cols,coeff = _cross(b,d,cross_tolerance,min(n,m,rank_limit),check)
    compressed = 0 < len(cols) < len(live)
    selected = cols if compressed else live
    for block in batches(selected):
        x[:,block] = cg(block)
    if compressed:
        x = x[:,cols] @ coeff
        x[:,lengths == 0] = 0.
    residual = verify(live)
    bad = np.flatnonzero(residual > bound)
    if len(bad) and compressed:
        diag['corrections'] = len(bad)
        for block in batches(bad):
            x[:,block] = cg(block)
        residual[bad] = verify(bad)[bad]
    _check(np.isfinite(x).all() and np.all(residual <= bound),
           'Full response residual failed. Increase max_steps or review stability.')
    diag.update(dimension=n, perturbations=m, selected=len(selected), compressed=compressed,
                correctedColumns=bad.tolist(), crossTolerance=cross_tolerance,
                pivotRows=rows, pivotColumns=cols, tolerance=tolerance,
                maxRelativeResidual=float(np.max(residual[live]/lengths[live], initial=0.)))
    return x, diag


def rhf_response(mf, probes_bohr=None, **options):
    """Clamped-nuclei static electronic response for canonical molecular RHF.

    Default perturbations are the three dipole components. Optional probe
    coordinates are external unit point charges in bohr. Probe outputs are
    the diagonal relaxation susceptibilities, excluding fixed nuclear terms.
    """
    from pyscf import scf
    from pyscf.scf import _response_functions  # installs gen_response
    _check(isinstance(mf, scf.hf.RHF) and not hasattr(mf,'xc') and mf.converged
           and mf.mol.spin == 0 and not getattr(mf,'with_solvent',None)
           and not hasattr(mf.mol,'pbc_intor'), 'Require a converged molecular RHF reference')
    coeff, energy = _real(mf.mo_coeff), _real(mf.mo_energy)
    filled = mf.mo_occ == 2
    empty = mf.mo_occ == 0
    _check(np.all(filled | empty) and filled.any() and empty.any(),
           'Require closed-shell occupations with virtuals')
    o, v = coeff[:,filled], coeff[:,empty]
    gap = (energy[empty]-energy[filled,None]).ravel()
    _check(np.min(gap) > 1e-9, 'Unresolved orbital gap')
    mol = mf.mol
    gram = coeff.T @ mf.get_ovlp() @ coeff
    canonical = coeff.T @ mf.get_fock(dm=mf.make_rdm1()) @ coeff
    _check(np.max(abs(gram-np.eye(len(energy)))) < 1e-8 and
           np.max(abs(canonical-np.diag(energy))) < 1e-6,
           'Reference orbitals must be orthonormal and canonical. Tighten SCF convergence.')
    potential = mf.gen_response(hermi=1)
    def action(x):
        r = x.T.reshape(-1,o.shape[1],v.shape[1])
        half = 2*(o @ r @ v.T)
        f1 = potential(half + half.transpose(0,2,1))
        return gap[:,None]*x + (o.T @ f1 @ v).reshape(len(r),-1).T
    if probes_bohr is None:
        b = (o.T @ mol.intor_symmetric('int1e_r',comp=3) @ v).reshape(3,-1).T
    else:
        points = _real(probes_bohr)
        _check(points.ndim == 2 and len(points)>0 and points.shape[1]==3,
               'Expected probe coordinates (n,3) in bohr')
        b = np.empty((len(gap),len(points)))
        for j,point in enumerate(points):
            if 'check' in options:
                options['check']()
            with mol.with_rinv_origin(point):
                b[:,j] = (o.T @ mol.intor_symmetric('int1e_rinv') @ v).ravel()
    x, diag = solve(action,b,gap,**options)
    result = dict(format='aether.response-cross.v1', diagnostics=diag,
                  method='Molecular RHF static singlet response')
    if probes_bohr is None:
        alpha = 4*b.T@x
        result.update(polarizabilityBohr3=alpha.tolist(),
                      reciprocityErrorBohr3=float(np.max(abs(alpha-alpha.T))))
    else:
        result.update(probesBohr=points.tolist(),relaxationHa=(4*np.sum(b*x, axis=0)).tolist())
    return result

