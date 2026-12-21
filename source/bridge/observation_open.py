"""Finite-dimensional driven Lindblad dynamics and Lüders observations.

Use eV, fs, Debye, V/Å, mol/L. A rate is in fs^-1, perMolar is in
fs^-1 per mol/L. The model supplies physical data, not a solvent force field.
See docs/observation-open.md for sampling conventions and scope.
"""
import math
from collections import defaultdict

import numpy as np
from scipy import constants
from scipy.linalg import expm

HBAR = constants.hbar / constants.electron_volt * 1e15
DEBYE = (1e-21 / constants.c) / (constants.elementary_charge * 1e-10)
TOL = 1e-11


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _number(x, name):
    _check(isinstance(x, (int, float, np.integer, np.floating)) and not isinstance(x, bool)
           and math.isfinite(x), "Invalid " + name)
    return float(x)


def _index(x, n):
    _check(isinstance(x, (int, np.integer)) and not isinstance(x, bool) and 0 <= x < n,
           "Invalid state index")
    return int(x)


def _matrix(x, label, n=None, hermitian=True):
    if isinstance(x, dict):
        a, b = np.asarray(x["real"], float), np.asarray(x["imag"], float)
        _check(a.shape == b.shape, "Real and imaginary entries must have identical shapes")
        x = a + 1j*b
    a = np.asarray(x, dtype=np.complex128)
    _check(a.ndim == 2 and a.shape[0] == a.shape[1] > 0 and n in (None, a.shape[0])
           and np.isfinite(a).all(), "Invalid matrix for " + label)
    if hermitian:
        _check(np.max(abs(a-a.conj().T)) < TOL, label + " must be Hermitian")
    return a


def _initial(spec, n):
    _check(len(spec) == 1, "Specify an initial state index or density matrix")
    if "state" in spec:
        result = np.zeros((n, n), dtype=complex)
        i = _index(spec["state"], n)
        result[i, i] = 1.
        return result
    rho = _matrix(spec["density"], "density", n)
    _check(abs(np.trace(rho)-1) < TOL and np.linalg.eigvalsh(rho)[0] >= -TOL,
           "Initial density must be positive semidefinite with unit trace")
    return rho


def _axis(v):
    a = np.asarray(v, dtype=float)
    _check(a.shape == (3,) and np.isfinite(a).all() and np.linalg.norm(a) > 0,
           "Use a finite nonzero 3-vector for a polarization direction")
    return a/np.linalg.norm(a)


def _fields(light):
    pulses, edges = [], []
    for p in (light or {}).get("pulses", []):
        mode = p.get("polarization", "linear")
        _check(mode in ("linear", "elliptical", "circular"), "Unknown polarization")
        shape = p.get("shape", "gaussian")
        _check(shape in ("gaussian", "rectangular"), "Unknown pulse shape")
        eta = _number(p.get("ellipticity", 1 if mode == "circular" else 0), "ellipticity")
        _check((mode == "linear" and eta == 0) or (mode == "circular" and abs(eta) == 1)
               or (mode == "elliptical" and 0 < abs(eta) < 1), "Ellipticity conflicts with polarization")
        u = _axis(p.get("axis", [1., 0., 0.]))
        v = np.zeros(3)
        if eta:
            if "secondary" in p:
                v = _axis(p["secondary"])
                _check(abs(np.dot(u, v)) < TOL, "Polarization axes must be orthogonal")
            else:
                a = np.eye(3)[np.argmin(abs(u))]
                v = _axis(a-np.dot(a, u)*u)
        center = _number(p["center"], "center") + _number(p.get("delay", 0), "delay")
        fwhm = _number(p["fwhm"], "fwhm")
        omega = _number(p["energy"], "photon energy")/HBAR
        _check(fwhm > 0 and omega >= 0, "Invalid pulse duration or photon energy")
        if shape == "rectangular":
            edges.extend((center-fwhm/2, center+fwhm/2))
        pulses.append((_number(p["amplitude"], "amplitude"), u, eta*v, center, fwhm, omega, shape,
                       _number(p.get("phase", 0), "phase"), _number(p.get("chirp", 0), "chirp")))

    def field(t):
        if isinstance(t, np.ndarray):
            # All quadrature midpoints in one block, including event splits.
            result = np.zeros((len(t),3))
            for peak, u, v, center, width, omega, shape, phase, chirp in pulses:
                s = t-center
                if shape == "rectangular":
                    amp = peak*((-width/2 <= s) & (s < width/2))
                else:
                    amp = peak*np.exp(-4*math.log(2)*(s/width)**2)
                angle = phase + omega*s + chirp*s*s/2
                result += amp[:,None]*(np.cos(angle)[:,None]*u + np.sin(angle)[:,None]*v)
            return result
        result = np.zeros(3)
        for peak, u, v, center, width, omega, shape, phase, chirp in pulses:
            s = t-center
            if shape == "rectangular":
                if not -width/2 <= s < width/2:
                    continue
                amp = peak
            else:
                amp = peak*math.exp(-4*math.log(2)*(s/width)**2)
            angle = phase + omega*s + chirp*s*s/2
            result += amp*(u*math.cos(angle) + v*math.sin(angle))
        return result
    field.supports_array = True
    return field, edges, pulses


def _jumps(specs, sample, n):
    if not specs:
        return {}, None
    rates, operators = {}, []
    for p in specs:
        name = p["name"]
        _check(isinstance(name, str) and name.strip() and name not in rates,
               "Give each jump a unique name")
        rate = _number(p.get("rate", 0.), "jump rate")
        slope = _number(p.get("perMolar", 0.), "concentration rate coefficient")
        if "species" in p:
            c = sample.get("concentrationsM", {}).get(p["species"])
        else:
            c = sample.get("concentrationM", 0. if slope == 0 else None)
        c = _number(c, "concentration")
        _check(min(rate, slope, c) >= 0 and math.isfinite(rate + slope*c),
               "Rates and concentrations must be nonnegative and finite")
        rates[name] = rate + slope*c
        if "operator" in p:
            _check("from" not in p and "to" not in p, "Choose jump matrix or from/to indices")
            op = _matrix(p["operator"], name, n, hermitian=False)
        else:
            op = np.zeros((n, n), dtype=complex)
            op[_index(p["to"], n), _index(p["from"], n)] = 1
        operators.append(math.sqrt(rates[name])*op)

    # Column-vectorization: vec(A rho B) = (B^T tensor A) vec(rho).
    # Append dN_k/dt = tr(L_k† L_k rho) so the same exponential integrates
    # expected event counts. Counts need not be probabilities.
    length = n*n
    g = np.zeros((length+len(operators),)*2, dtype=complex)
    one = np.eye(n)
    for i, op in enumerate(operators):
        q = op.conj().T @ op
        g[:length, :length] += (np.kron(op.conj(), op)
                                - .5*(np.kron(one, q) + np.kron(q.T, one)))
        g[length+i, :length] = q.ravel(order="C")
    return rates, g


def _instrument(event, observables, n):
    """The Lüders instrument is fixed explicitly: one positive root per effect."""
    _check(("observable" in event) != ("effects" in event), "Supply one observable or a complete POVM")
    eigenvalues = {}
    if "observable" in event:
        _check(event["observable"] in observables, "Unknown observable")
        e, u = np.linalg.eigh(observables[event["observable"]])
        effects = {}
        for val, v in zip(e, u.T):
            if not eigenvalues or abs(val-eigenvalues[key]) > TOL*max(1., abs(val)):
                key = str(len(eigenvalues))
                eigenvalues[key] = float(val)
                effects[key] = np.zeros((n, n), dtype=complex)
            effects[key] += np.outer(v, v.conj())
    else:
        effects = event["effects"]
    roots, total = {}, np.zeros((n, n), dtype=complex)
    for label, x in effects.items():
        _check(isinstance(label, str) and label, "Invalid POVM outcome label")
        a = _matrix(x, label, n)
        vals, vecs = np.linalg.eigh(a)
        _check(vals[0] >= -TOL and vals[-1] <= 1+TOL, "POVM effects must lie between zero and identity")
        roots[label] = (vecs*np.sqrt(np.maximum(vals, 0))) @ vecs.conj().T
        total += a
    _check(np.max(abs(total-np.eye(n))) < TOL, "The POVM effects must sum to identity")
    selected = event.get("outcome")
    _check(selected is None or selected in roots, "Unknown postselected outcome")
    return roots, selected, eigenvalues


def _observe(rho, instrument):
    roots, selected, values = instrument
    probabilities = {}
    state = np.zeros_like(rho)
    for k, op in roots.items():
        branch = op @ rho @ op.conj().T
        probabilities[k] = float(np.trace(branch).real)
        if selected is None or selected == k:
            state += branch
    if selected is not None:
        p = probabilities[selected]
        _check(p > TOL, "Selected outcome has zero or numerically unresolved probability")
        state /= p
    record = dict(probabilities=probabilities, outcome=selected, eigenvalues=values,
                  populationsBefore=rho.diagonal().real.tolist(), populationsAfter=state.diagonal().real.tolist())
    return state, record


def _doublet_steps(h, angle):
    """Analytic exp(-i angle H) for a block of Hermitian 2x2 matrices."""
    # Subtract half the trace. The remaining matrix squares to |d|^2 I.
    # Evaluate sin(x)/x continuously at a crossing.
    center = .5*(h[:, 0, 0].real + h[:, 1, 1].real)
    diagonal = .5*(h[:, 0, 0].real - h[:, 1, 1].real)
    phase = angle*np.hypot(diagonal, np.abs(h[:, 0, 1]))
    scalar = np.exp(-1j*angle*center)
    cosine = scalar*np.cos(phase)
    sine = np.divide(np.sin(phase),phase,out=np.ones_like(phase),where=phase!=0)
    factor = -1j*scalar*angle*sine
    out = np.empty_like(h)
    out[:, 0, 0] = cosine + factor*diagonal
    out[:, 1, 1] = cosine - factor*diagonal
    out[:, 0, 1] = factor*h[:, 0, 1]
    out[:, 1, 0] = factor*h[:, 1, 0]
    return out


def _rotations(times, dt, tol, field, pulses, base, mu, half, static):
    """Prepare independent midpoint propagators, preserving all event splits."""
    hermitian = (pulses and len(base) <= 12 and np.array_equal(base, base.conj().T)
                 and np.array_equal(mu, mu.conj().swapaxes(-1,-2)))
    doublet = hermitian and len(base) == 2
    if hermitian and len(base) >= 3 and not (base.imag.any() or mu.imag.any()):
        # Preserve float64 for real symmetric eigenproblems. Phases stay complex128.
        base, mu = np.ascontiguousarray(base.real), np.ascontiguousarray(mu.real)
    divisor = (2 if half else 1)*HBAR
    for offset in range(0, len(times)-1, 256):
        end = min(offset+256, len(times)-1)
        t = np.asarray(times[offset:end+1])
        h = np.diff(t)
        regular = np.abs(h-dt) < tol
        h[regular] = dt
        rotations = [static]*len(h)
        if pulses:
            midpoint = (t[:-1]+t[1:])*.5
            electric = (field(midpoint) if getattr(field, 'supports_array', False)
                        else np.array([field(float(time)) for time in midpoint]))
            active = np.flatnonzero(~regular | electric.any(axis=1))
        else:
            active = np.flatnonzero(~regular)
        if len(active):
            if doublet:
                ham = base - DEBYE*np.einsum("bi,ijk->bjk",electric[active],mu)
                matrices = _doublet_steps(ham,h[active]/divisor)
                for j,u in zip(active,matrices):
                    rotations[j] = u
            elif hermitian and len(base) >= 3:
                # One batch of small Hermitian eigenproblems for the field-dependent propagators.
                ham = base - DEBYE*np.einsum('bi,ijk->bjk',electric[active],mu)
                values,vectors=np.linalg.eigh(ham)
                phases=np.exp((-1j/divisor)*h[active,None]*values)
                block=(vectors*phases[:,None,:])@vectors.conj().swapaxes(-1,-2)
                for j,u in zip(active,block):rotations[j]=u
            else:
                for j in active:
                    ham = base - DEBYE*np.einsum("i,ijk->jk",electric[j],mu) if pulses else base
                    rotations[j] = expm((-1j*(h[j]/divisor))*ham)
        yield from zip(rotations,h,regular)


def evolve(model, light=None, sample=None):
    """Evolve a driven density matrix with optional exact-time observations.

    The coherent midpoint rotation wraps an exact dissipative semigroup step.
    Both maps are completely positive and trace preserving before conditioning.
    Rectangular pulse edges and observations split steps at their actual times.
    """
    base = _matrix(model["hamiltonian"], "Hamiltonian")
    n = len(base)
    rho = _initial(model["initial"], n)
    duration, dt = _number(model["duration"], "duration"), _number(model["dt"], "dt")
    stride = model.get("stride", 1)
    _check(duration > 0 and dt > 0 and type(stride) is int and stride > 0, "Invalid propagation times")
    steps = max(1, math.ceil(duration/dt - 1e-12))
    dt = duration/steps
    observables = {k: _matrix(a, k, n) for k, a in model.get("observables", {}).items()}
    dipoles = model.get("dipoles", {})
    _check(set(dipoles) <= {"x", "y", "z"}, "Dipole components must be x, y or z")
    mu = np.array([_matrix(dipoles[k], k, n) if k in dipoles else np.zeros((n, n))
                   for k in ("x", "y", "z")])
    field, edges, pulses = _fields(light)
    _check(not pulses or dipoles, "Optical propagation requires dipole components")
    rates, generator = _jumps(model.get("jumps", []), sample or {}, n)
    counts = np.zeros(len(rates))
    scheduled = defaultdict(list)

    def snapped(t):
        j = round(t/dt)
        return j*dt if abs(t-j*dt) <= 16*np.finfo(float).eps*duration else t

    for e in model.get("observations", []):
        t = _number(e["time"], "observation time")
        _check(0 <= t <= duration, "Observation outside the simulation window")
        scheduled[snapped(t)].append((e.get("name", e.get("observable", "POVM")),
                                      _instrument(e, observables, n)))
    checkpoints = {i*dt for i in range(0, steps, stride)} | {steps*dt} | set(scheduled)
    timeline = sorted({i*dt for i in range(steps+1)} | set(scheduled)
                      | {snapped(t) for t in edges if 0 < t < duration})
    # Cache only the full-width static steps. Partial event steps are rare.
    dissipative = expm(dt*generator)[:, :n*n] if generator is not None else None
    scale = dt/(2*HBAR) if dissipative is not None else dt/HBAR
    static = expm(-1j*scale*base)
    rotations = _rotations(timeline, dt, 16*np.finfo(float).eps*duration, field, pulses, base, mu,
                           dissipative is not None, static)
    diagnostics = dict(maxTraceError=0., maxHermiticityError=0., minEigenvalue=1.)
    trace, measurements, log_prob = [], [], 0.

    # Preserve the check at every step. Keep at most 1 MiB of small states,
    # flushing before and after each observation to validate conditioning.
    pending = []
    capacity = max(1,min(256,(1 << 20)//rho.nbytes))
    def inspect(flush):
        pending.append(rho)
        if len(pending)<capacity and not flush:
            return
        block = np.asarray(pending)
        pending.clear()
        tr = float(np.max(abs(np.trace(block,axis1=-2,axis2=-1)-1)))
        asymmetry = float(np.max(abs(block-block.conj().swapaxes(-1,-2))))
        least = float(np.min(np.linalg.eigvalsh(block)[:,0]))
        _check(tr < 1e-8 and asymmetry < 1e-8 and least > -1e-8, "Density matrix lost normalization or positivity")
        diagnostics["maxTraceError"] = max(diagnostics["maxTraceError"], tr)
        diagnostics["maxHermiticityError"] = max(diagnostics["maxHermiticityError"], asymmetry)
        diagnostics["minEigenvalue"] = min(diagnostics["minEigenvalue"], least)

    for i, t in enumerate(timeline):
        if i:
            u,h,regular = next(rotations)
            rho = u @ rho @ u.conj().T
            if dissipative is not None:
                decay = dissipative if regular else expm(h*generator)[:, :n*n]
                result = decay @ rho.ravel(order="F")
                counts += result[n*n:].real
                rho = result[:n*n].reshape((n, n), order="F")
                rho = u @ rho @ u.conj().T
        inspect(t in scheduled or i==len(timeline)-1)
        for name, instrument in scheduled.get(t, ()):
            rho, record = _observe(rho, instrument)
            inspect(True)
            selected = record["outcome"]
            if selected is not None:
                log_prob += math.log(record["probabilities"][selected])
            measurements.append(dict(time=t, name=name, **record))
        if t in checkpoints:
            expected = {name: float(np.einsum("ij,ji->", rho, op).real) for name, op in observables.items()}
            trace.append(dict(time=t, field=field(t).tolist(), populations=rho.diagonal().real.tolist(),
                              observables=expected, jumpCounts=dict(zip(rates, map(float, counts)))))
    metadata = dict(method="lindblad-strang-midpoint", dt=dt, steps=len(timeline)-1, rates=rates,
                    postselectionProbability=math.exp(log_prob), logPostselectionProbability=log_prob,
                    **diagnostics)
    return dict(trace=trace, observations=measurements, populations=trace[-1]["populations"],
                observables=trace[-1]["observables"], jumpCounts=trace[-1]["jumpCounts"],
                density=dict(real=rho.real.tolist(), imag=rho.imag.tolist()), metadata=metadata)


def convergence(model, light=None, sample=None):
    """Compare dt and dt/2 on the same recorded times, including observations."""
    a = evolve(model, light, sample)
    b = evolve(dict(model, dt=a["metadata"]["dt"]/2, stride=2*model.get("stride", 1)), light, sample)
    _check(len(a["trace"]) == len(b["trace"]), "Time grids differ")
    deltas = dict(populations=0., jumpCounts=0., observables=0., probabilities=0.)
    for x, y in zip(a["trace"], b["trace"]):
        _check(math.isclose(x["time"], y["time"], abs_tol=1e-13), "Checkpoint mismatch")
        deltas["populations"] = max(deltas["populations"], max(abs(i-j) for i, j in zip(x["populations"], y["populations"])))
        for key in ("jumpCounts", "observables"):
            for name in x[key]:
                deltas[key] = max(deltas[key], abs(x[key][name]-y[key][name]))
    for x, y in zip(a["observations"], b["observations"]):
        for name, p in x["probabilities"].items():
            deltas["probabilities"] = max(deltas["probabilities"], abs(p-y["probabilities"][name]))
    difference = _matrix(a["density"], "coarse") - _matrix(b["density"], "fine")
    return dict(maxAbsDelta=deltas, finalTraceDistance=float(np.sum(abs(np.linalg.eigvalsh(difference)))/2),
                coarseDt=a["metadata"]["dt"], refined=b)
