"""An opt-in NEO-DFT predictor for a closed-shell EPC17 product.

Only the electronic Fock is extrapolated. Each nuclear orbital follows the
electrons through energy-lowering tangent steps at the current density.
The standard multicomponent driver independently rechecks the proposal.
"""
import numpy as np
from scipy.linalg import eigh


def _inverse_root(metric):
    e, c = np.linalg.eigh(metric)
    if e[0] <= 1e-8:
        raise np.linalg.LinAlgError("Poorly conditioned orbital metric")
    return c / np.sqrt(e)


def _minimize(h, y, phi, w, rho, fn, evaluate):
    """Shift the tangent Hessian until positive and backtrack before accepting."""
    n = len(y)
    # Within this line search phi, rho, fn and the field are fixed.
    # An accepted normalized trial is exactly the next orbital. Retain
    # that trial's grid values only until the next step of this solve.
    amp = phi @ y
    arg = rho * amp**2
    value, derivative = evaluate(arg, functional=fn)
    for iteration in range(24):
        weighted = w * derivative
        f = h @ y + phi.T @ (weighted * rho * amp)
        residual = f - (y @ f) * y
        if np.linalg.norm(residual) < 1e-12:
            return y, amp, float(w @ value), weighted, iteration
        _, curvature = evaluate(arg, curvature=True, functional=fn)
        tangent = np.linalg.qr(y[:, None], mode="complete")[0][:, 1:]
        hes = h - np.eye(n) * (y @ f) + phi.T @ ((w * rho * curvature)[:, None] * phi)
        eig, vec = np.linalg.eigh(tangent.T @ hes @ tangent)
        positive = eig + max(0., max(1e-8, .001 * np.max(abs(eig))) - eig[0])
        axes = tangent @ vec
        direction = axes @ ((axes.T @ residual) / positive)
        direction /= max(1., 2 * np.linalg.norm(direction))
        current = y @ h @ y + w @ value
        for _ in range(16):
            trial = y - direction
            trial /= np.linalg.norm(trial)
            trial_amp = phi @ trial
            trial_arg = rho * trial_amp**2
            v, dv = evaluate(trial_arg, functional=fn)
            if trial @ h @ trial + w @ v <= current + 8e-15 * max(1., abs(current)):
                y, amp, arg = trial, trial_amp, trial_arg
                value, derivative = v, dv
                break
            direction *= .5
        else:
            return None
    return None


def _xc_cache(mf, grids):
    """Store AO values and gradients in bounded tiles on the actual RKS grid."""
    ni = mf._numint
    size = mf.mol.nao
    tiles = []
    for start in range(0, len(grids.weights), 2048):
        cut = slice(start, start + 2048)
        ao = ni.eval_ao(mf.mol, grids.coords[cut], deriv=1)
        tiles.append((np.ascontiguousarray(ao.transpose(0, 2, 1)), grids.weights[cut]))

    # Only the pointwise GGA call is grouped. The AO projections,
    # reduction lengths and order of tile accumulation remain unchanged.
    width = 4 if mf.max_memory >= 512 else 1
    groups = [tiles[i:i+width] for i in range(0, len(tiles), width)]
    def apply(density):
        xcmat = np.zeros((size, size))
        energy = 0.
        for block in groups:
            batch = np.empty((4, sum(len(w) for _, w in block)))
            for i, (ao, weight) in enumerate(block):
                section = slice(2048*i, 2048*i+len(weight))
                projected = density @ ao[0]
                rho = np.einsum("kij,ij->kj", ao, projected)
                rho[1:] *= 2.
                batch[:, section] = rho
            exc, deriv = ni.eval_xc_eff(mf.xc, batch, deriv=1, xctype="GGA", spin=0)[:2]
            for i, (ao, weight) in enumerate(block):
                section = slice(2048*i, 2048*i+len(weight))
                energy += (weight * batch[0, section]) @ exc[section]
                coeff = deriv[:, section] * weight
                coeff[0] *= .5
                xcmat += ao[0] @ np.einsum("kij,kj->ij", ao, coeff).T
        return energy, xcmat + xcmat.T

    return apply


def predict(mf, reference, core, e0, ps, repulsion, grids, functions, de, dp,
            limit, *, left, nuclear_fields, epc_functional):
    """Return a provisional product or None for a cold, ordinary nested solve."""
    mol = mf.mol
    nocc = mol.nelectron // 2
    g = reference.grids
    if (reference.mol is not mol or not reference.converged or reference.xc != mf.xc
            or g.level != 3 or g.coords is None or reference.small_rho_cutoff > 1e-20
            or reference._eri is None or reference.mo_coeff.shape != (mol.nao, mol.nao)
            or mf.xc not in ("pbe0", "b3lyp") or not 0 < nocc < mol.nao):
        return None
    # Reserve room for the original grids, matrices and the independent final SCF.
    required = 8 * (4 * mol.nao * len(g.weights) +
                    sum(p.shape[0] * p.shape[1] for _, _, p in grids))
    if required > min(256e6, .16 * mf.max_memory * 1e6):
        return None
    overlap = mf.get_ovlp()
    x = _inverse_root(overlap)
    start = reference.mo_coeff[:, :nocc]
    occupied = start
    hyb = mf._numint.rsh_and_hybrid_coeff(mf.xc, spin=0)[2]
    xc = _xc_cache(mf, g)
    sites = []
    for p, d, (w, el, nuc), fn in zip(ps, dp, grids, functions):
        transform = _inverse_root(p["s"])
        y = np.linalg.eigh(d)[1][:, -1]
        y = transform.T @ p["s"] @ y
        sites.append((transform, y / np.linalg.norm(y), w, el, nuc @ transform, fn))
    history = []
    inner_steps = 0
    for step in range(1, limit + 1):
        epc = 0.
        ve = np.zeros_like(core)
        update = []
        previous_fields = nuclear_fields(ps, repulsion, de, dp)
        for field, (t, y, w, el, phi, fn) in zip(previous_fields, sites):
            projected = el @ occupied
            rho = 2 * np.einsum("ij,ij->i", projected, projected)
            result = _minimize(t.T @ field @ t, y, phi, w, rho, fn, epc_functional)
            if result is None:
                return None
            optimum, amp, contribution, weighted, count = result
            y[:] = optimum
            inner_steps += count
            orbital = t @ y
            update.append(np.outer(orbital, orbital))
            epc += contribution
            ve += el.T @ ((weighted * amp**2)[:, None] * el)
        dp = update
        h = core - sum(left(p["eri"], d) for p, d in zip(ps, dp))
        j, k = reference.get_jk(mol, de, hermi=1)
        exc, vxc = xc(de)
        exchange = .5 * hyb * k
        f = h + j - exchange + vxc + ve
        product = f @ de @ overlap
        residual = (x.T @ (product - product.T) @ x).ravel()
        norm = np.linalg.norm(residual)
        if not np.isfinite(norm):
            return None
        if step >= 2 and norm < 2e-10:
            # The nuclear step used the previous neighbours. Measure the error
            # against the updated product before spending a full SCF on it.
            fields = nuclear_fields(ps, repulsion, de, dp)
            if all(np.linalg.norm(a - b) < 1e-10 for a, b in zip(fields, previous_fields)):
                energy = e0 + np.sum(de * (h + .5 * (j - exchange))) + exc + epc
                energy += sum(np.sum(p["h"] * d) for p, d in zip(ps, dp))
                energy += sum(np.sum(left(v, dp[jj]) * dp[ii])
                              for (ii, jj), v in repulsion.items())
                return de, dp, dict(iteration=1, stage="epc-predictor", energyHa=float(energy),
                                    electronicCommutator=float(norm), electronicSteps=step,
                                    nuclearSteps=inner_steps, nuclearUpdate="tangent-newton",
                                    cachedAOBytes=4 * mol.nao * len(g.weights) * 8)
        # DIIS with a least-squares solve on differences to avoid normal equations.
        if history:
            diffs = np.column_stack([err - residual for err, _ in history])
            coeff = np.linalg.lstsq(diffs, -residual, rcond=1e-10)[0]
            if np.linalg.norm(coeff, 1) > 20:
                history.clear()
                mixed = f
            else:
                mixed = f + sum(c * (old - f) for c, (_, old) in zip(coeff, history))
        else:
            mixed = f
        history.append((residual, f))
        del history[:-7]
        levels, vectors = eigh(x.T @ mixed @ x)
        if levels[nocc] - levels[nocc-1] < .01:
            return None
        occupied = x @ vectors[:, :nocc]
        if np.linalg.svd(start.T @ overlap @ occupied, compute_uv=False)[-1] < .98:
            return None
        de = 2 * occupied @ occupied.T
    return None
