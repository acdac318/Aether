"""Finite-dimensional driven Lindblad dynamics and Lüders observations.

Use eV, fs, Debye, V/Å, mol/L. A rate is in fs^-1, perMolar is in
fs^-1 per mol/L. The model supplies physical data, not a solvent force field.
See docs/observation-open.md for sampling conventions and scope.
"""
import ctypes
import math
from collections import defaultdict

import numpy as np

try:
    if __package__:
        from .observation_native import library as _library, pool as _pool
    else:
        # Isolated desktop Python starts the study via run_path.
        from pathlib import Path
        import importlib.util
        import sys
        _path = Path(__file__).with_name("observation_native.py").resolve()
        _key = "_aether_observation_" + str(_path)
        _existing = sys.modules.get("observation_native")
        if _existing and getattr(_existing, "__file__", "") == str(_path):
            sys.modules.setdefault(_key, _existing)
        if _key not in sys.modules:
            if not _path.is_file():
                raise ImportError("No local observation kernels")
            _spec = importlib.util.spec_from_file_location(_key, _path)
            _native = importlib.util.module_from_spec(_spec)
            _spec.loader.exec_module(_native)
            sys.modules.setdefault(_key, _native)
        _library = sys.modules[_key].library
        _pool = sys.modules[_key].pool
except ImportError:  # Standalone use without the optional compiled module.
    def _library():
        return None
    def _pool(count, cores):
        return None

# Exact SI definitions of h, e and c. Keep the operation order used by
# scipy.constants so native pulse jobs need not initialize SciPy.
HBAR = (6.62607015e-34 / (2 * math.pi)) / 1.602176634e-19 * 1e15
DEBYE = (1e-21 / 299792458.) / (1.602176634e-19 * 1e-10)
TOL = 1e-11


def expm(matrix):
    from scipy.linalg import expm as matrix_exp
    return matrix_exp(matrix)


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


def _matrix_data(x):
    if isinstance(x, dict):
        a, b = np.asarray(x["real"], float), np.asarray(x["imag"], float)
        _check(a.shape == b.shape, "Real and imaginary entries must have identical shapes")
        x = a + 1j*b
    return np.asarray(x, dtype=np.complex128)


def _matrix(x, label, n=None, hermitian=True):
    a = _matrix_data(x)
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


def _jump_operators(specs, sample, n):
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
    return rates, operators


def _generator(operators, n):
    if not operators:
        return None
    # Column-vectorization: vec(A rho B) = (B^T tensor A) vec(rho).
    # Append dN_k/dt = tr(L_k† L_k rho) so the same exponential integrates
    # expected event counts. Counts need not be probabilities.
    length = n*n
    g = np.zeros((length+len(operators),)*2, dtype=complex)
    one = np.eye(n)
    for i, op in enumerate(operators):
        if n > 3:
            # Populate exactly the same column-vectorized entries for
            # single transitions and diagonal dephasing without forming
            # three dense Kronecker products for each sparse operator.
            dest, src = np.nonzero(op)
            if len(src) == 1 and src[0] != dest[0]:
                a, b = src[0], dest[0]
                z = op[b, a]
                rate = z.real*z.real + z.imag*z.imag
                row, col = a + n*np.arange(n), n*a + np.arange(n)
                g[row, row] -= .5*rate
                g[col, col] -= .5*rate
                g[b*(n+1), a*(n+1)] += rate
                g[length+i, a*(n+1)] = rate
                continue
            if np.array_equal(dest, src):
                d = op.diagonal()
                cross = d.imag[:, None]*d.real
                damping = -.5*abs(d[:, None]-d)**2 + 1j*(cross-cross.T)
                ids = np.arange(length)
                g[ids, ids] += damping.ravel(order="F")
                g[length+i, :length:n+1] = abs(d)**2
                continue
        q = op.conj().T @ op
        g[:length, :length] += (np.kron(op.conj(), op)
                                - .5*(np.kron(one, q) + np.kron(q.T, one)))
        g[length+i, :length] = q.ravel(order="C")
    return g


def _free_evolution(base, rho, operators):
    """Exact field-free evolution for isolated systems or independent decay channels.

    A population source cannot receive population. Diagonal Lindblad operators
    may add dephasing. More general networks use the split integrator below.
    No small matrix element is discarded to qualify for this path.
    """
    if not np.array_equal(base, base.conj().T) or not np.array_equal(rho, rho.conj().T):
        return None
    n = len(base)
    energy = base.diagonal().real
    if not np.array_equal(base, np.diag(energy)):
        if operators:
            return None
        # Remove a common energy before diagonalization. Only differences matter.
        energy, u = np.linalg.eigh(base - energy[0]*np.eye(n))
        adjoint = u.conj().T
        initial = adjoint @ rho @ u

        def isolated(t):
            phase = np.exp((-1j/HBAR)*t[:, None]*energy)
            states = u @ (phase[:, :, None]*initial*phase[:, None, :].conj()) @ adjoint
            if t[0] == 0:
                states[0] = rho
            return states, np.empty((len(t), 0))
        return isolated

    exponent = (-1j/HBAR)*(energy[:, None]-energy)
    jumps, dephasing = [], []
    loss = np.zeros(n)
    for index, op in enumerate(operators):
        d = op.diagonal()
        if np.array_equal(op, np.diag(d)):
            # Equivalent to d_i conj(d_j) - (|d_i|²+|d_j|²)/2, without
            # subtracting large nearly equal numbers for weak dephasing.
            exponent -= .5*np.abs(d[:, None]-d)**2
            cross = d.imag[:, None]*d.real
            exponent.imag += cross-cross.T
            dephasing.append((index, np.abs(d)**2))
        else:
            dest, src = np.nonzero(op)
            if len(src) != 1:
                return None
            a, b = src[0], dest[0]
            rate = float(abs(op[b, a])**2)
            loss[a] += rate
            jumps.append((index, a, b, rate))
    if any(loss[b] > 0 or loss[a] == 0 for _, a, b, _ in jumps):
        return None
    exponent -= .5*(loss[:, None]+loss)
    populations = rho.diagonal().real

    def channels(t):
        states = np.exp(t[:, None, None]*exponent)*rho
        counts = np.empty((len(t), len(operators)))
        if dephasing:
            integrated = t[:, None]*populations
        for index, a, b, rate in jumps:
            share = populations[a]*(rate/loss[a])
            x = loss[a]*t
            transferred = -share*np.expm1(-x)
            states[:, b, b] += transferred
            counts[:, index] = transferred
            if dephasing:
                # Integral of 1-exp(-k t), including the short-time limit.
                residence = share*t-transferred/loss[a]
                small = x < .001
                z = x[small]
                residence[small] = share*t[small]*z*(.5-z*(1/6-z*(1/24-z*(1/120-z/720))))
                integrated[:, b] += residence
        if dephasing:
            for a in np.flatnonzero(loss):
                integrated[:, a] = -populations[a]*np.expm1(-loss[a]*t)/loss[a]
            for index, weights in dephasing:
                counts[:, index] = integrated @ weights
        return states, counts
    return channels


def _instrument(event, observables, n, cache=None):
    """The Lüders instrument is fixed explicitly: one positive root per effect."""
    _check(("observable" in event) != ("effects" in event), "Supply one observable or a complete POVM")
    eigenvalues = {}
    if "observable" in event:
        _check(event["observable"] in observables, "Unknown observable")
        cache_key = ("observable", event["observable"])
    else:
        # Only reuse a previously validated instrument when every label,
        # shape and complex128 entry agrees exactly, in insertion order.
        effects = {label: _matrix_data(x) for label, x in event["effects"].items()}
        cache_key = ("effects", tuple((k, a.shape, a.tobytes()) for k, a in effects.items()))
    selected = event.get("outcome")
    if cache is not None and cache_key in cache:
        roots, eigenvalues = cache[cache_key]
        _check(selected is None or selected in roots, "Unknown postselected outcome")
        return roots, selected, eigenvalues.copy()
    if "observable" in event:
        e, u = np.linalg.eigh(observables[event["observable"]])
        effects = {}
        for val, v in zip(e, u.T):
            if not eigenvalues or abs(val-eigenvalues[key]) > TOL*max(1., abs(val)):
                key = str(len(eigenvalues))
                eigenvalues[key] = float(val)
                effects[key] = np.zeros((n, n), dtype=complex)
            effects[key] += np.outer(v, v.conj())
    roots, total = {}, np.zeros((n, n), dtype=complex)
    for label, x in effects.items():
        _check(isinstance(label, str) and label, "Invalid POVM outcome label")
        a = _matrix(x, label, n)
        vals, vecs = np.linalg.eigh(a)
        _check(vals[0] >= -TOL and vals[-1] <= 1+TOL, "POVM effects must lie between zero and identity")
        # A spectral projector is its own positive root. Taking square
        # roots of roundoff-sized null eigenvalues leaks O(sqrt(eps))
        # coherences into a nominally projective measurement.
        roots[label] = a if "observable" in event else (vecs*np.sqrt(np.maximum(vals, 0))) @ vecs.conj().T
        total += a
    _check(np.max(abs(total-np.eye(n))) < TOL, "The POVM effects must sum to identity")
    _check(selected is None or selected in roots, "Unknown postselected outcome")
    if cache is not None and len(cache) < 64:
        cache[cache_key] = roots, eigenvalues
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
                widths = h[active]
                if np.all(widths == widths[0]) and np.all(ham == ham[0]):
                    # Constant plateaus need only one exponential. This
                    # also avoids accumulating the same eigenvector
                    # reconstruction error at every step of a DC pulse.
                    u = expm((-1j*widths[0]/divisor)*ham[0])
                    for j in active:
                        rotations[j] = u
                else:
                    values, vectors = np.linalg.eigh(ham)
                    phases = np.exp((-1j/divisor)*widths[:, None]*values)
                    block = (vectors*phases[:, None, :]) @ vectors.conj().swapaxes(-1, -2)
                    for j, u in zip(active, block):
                        rotations[j] = u
            else:
                for j in active:
                    ham = base - DEBYE*np.einsum("i,ijk->jk",electric[j],mu) if pulses else base
                    rotations[j] = expm((-1j*(h[j]/divisor))*ham)
        yield from zip(rotations,h,regular)


def _expm1_matrix(a):
    """Compute a small matrix increment without loss at weak coupling."""
    if np.linalg.norm(a, ord=1) <= .5:
        # Form the small difference directly, without subtracting unit
        # diagonal entries. The norm of the neglected tail is < 3e-20.
        delta = term = a
        for i in range(2, 17):
            term = (term @ a)/i
            delta = delta + term
        return delta
    return expm(a) - np.eye(len(a))


def _decay_increment(generator, h, n):
    """exp(h*G)-I in row-major density order, including count increments."""
    # In cascades with pure dephasing the coherences evolve independently.
    # Only split out a scalar if every off-diagonal entry of its generator
    # row AND column vanishes exactly, including the jump-count rows.
    active = None
    if n > 3:
        row, col = np.nonzero(generator)
        coupling = row != col
        active = np.union1d(row[coupling], col[coupling])
    if active is not None and len(active) < len(generator):
        delta = np.diag(np.expm1(h*generator.diagonal()))
        if len(active):
            block = np.ix_(active, active)
            delta[block] = _expm1_matrix(h*generator[block])
    else:
        delta = _expm1_matrix(h*generator)
    perm = np.arange(n*n).reshape(n, n).T.ravel()
    rows = np.r_[perm, np.arange(n*n, len(generator))]
    return delta[np.ix_(rows, perm)]


def _native_evolution(base, mu, rho, generator, steps, stride, dt, tol, field, edges,
                      scheduled, observables, rates, diagnostics, trace, measurements):
    """Optional contiguous small-system loop. Return None to use NumPy."""
    n, jumps = len(base), len(rates)
    if not 2 <= n <= 12 or not np.array_equal(base, base.conj().T) or not np.array_equal(
            mu, mu.conj().swapaxes(-1, -2)):
        return None
    wide = n > 3
    lib = _library()
    if lib is None:
        return None
    # Each simultaneous trial has a private ctypes signature and callback.
    try:
        kernel = lib["aether_open_wide_v1" if wide else "aether_open_steps_v1"]
    except AttributeError:
        return None
    types = [ctypes.c_int, ctypes.c_int, ctypes.c_int64, ctypes.c_int64,
             *([ctypes.c_void_p]*15), ctypes.c_double]

    # Keep absolute times, including both pulse edges and observation times.
    times = dt*np.arange(steps+1)
    saved = np.r_[np.arange(0, steps, min(stride, steps)), steps]
    probes = sorted(scheduled)
    if probes or edges:
        checkpoints = np.union1d(times[saved], probes)
        times = np.union1d(times, probes+edges)
        saved = np.searchsorted(times, checkpoints)
    saved = np.ascontiguousarray(saved, dtype=np.int64)
    widths = np.diff(times)
    regular = abs(widths-dt) < tol
    widths[regular] = dt
    electric = field((times[:-1]+times[1:])*.5)*DEBYE
    angles = widths/((2 if jumps else 1)*HBAR)
    slots = decay = np.empty(0)
    if jumps:
        partial = np.flatnonzero(~regular)
        slots = np.zeros(len(widths), dtype=np.int64)
        unique = [dt]
        if len(partial):
            cuts, indices = np.unique(widths[partial], return_inverse=True)
            slots[partial] = indices+1
            unique.extend(cuts)
        # Unusual models with many distinct split durations can use the
        # streaming NumPy implementation instead of a large decay table.
        if len(unique)*n*n*(n*n+jumps)*16 > (32 << 20):
            return None
        decay = np.ascontiguousarray([_decay_increment(generator, h, n) for h in unique])

    events, roots, records = [], [], []
    for j, t in zip(np.searchsorted(times, probes), probes):
        for name, (ops, outcome, eigenvalues) in scheduled[t]:
            keys = tuple(ops)
            events.append((j, len(ops), -1 if outcome is None else keys.index(outcome)))
            roots.extend(ops.values())
            records.append((t, name, keys, outcome, eigenvalues))
    events = np.asarray(events, dtype=np.int64)
    roots = np.asarray(roots, dtype=np.complex128)
    states = np.empty((len(saved), n, n), dtype=np.complex128)
    states[0] = rho
    totals = np.empty((len(saved), jumps))
    count = np.zeros(2*jumps)
    probabilities = np.empty(len(roots))
    populations = np.empty((len(records), 2, n))
    diag = np.array([0., 0., 1.])
    extra, errors = (), []
    if wide:
        # Keep the full LAPACK per-state positivity check for larger
        # systems, including the state before and after each observation.
        # The native loop returns batches of at most 256 matrices here.
        history = np.empty((256, n, n), dtype=np.complex128)
        callback = ctypes.CFUNCTYPE(ctypes.c_int, ctypes.c_int)

        @callback
        def inspect_spectrum(size):
            try:
                least = float(np.min(np.linalg.eigvalsh(history[:size])[:, 0]))
                diag[2] = min(diag[2], least)
                return int(not least > -1e-8)
            except BaseException as error:
                # Never let ctypes swallow an exception at a C callback.
                errors.append(error)
                return 1

        rows = columns = np.empty(0, dtype=np.int64)
        if jumps:
            # Preserve every nonzero coefficient of every distinct step,
            # including coherences and expected jump-count increments.
            dense = decay.reshape(-1, n*n)
            row, col = np.nonzero(dense)
            rows = np.zeros(len(dense)+1, dtype=np.int64)
            np.cumsum(np.bincount(row, minlength=len(dense)), out=rows[1:])
            columns = np.ascontiguousarray(col, dtype=np.int64)
            decay = dense[row, col]
        real = not (base.imag.any() or mu.imag.any())
        types += [ctypes.c_int, ctypes.c_int, ctypes.c_void_p, callback, ctypes.c_void_p, ctypes.c_void_p]
        extra = (real, len(history), history.ctypes.data, inspect_spectrum, rows.ctypes.data, columns.ctypes.data)
    kernel.argtypes = types
    kernel.restype = ctypes.c_int
    arrays = (np.ascontiguousarray(base), np.ascontiguousarray(mu, dtype=np.complex128), electric, angles,
              slots, decay, events, roots, saved, states, totals, count,
              probabilities, populations, diag)
    status = kernel(n, jumps, len(widths), len(records), *(a.ctypes.data for a in arrays), TOL, *extra)
    if errors:
        raise errors[0]
    if status == 3:
        return None
    _check(status != 2, "Selected outcome has zero or numerically unresolved probability")
    _check(status == 0, "Density matrix lost normalization or positivity")
    diagnostics.update(maxTraceError=float(diag[0]), maxHermiticityError=float(diag[1]),
                       minEigenvalue=float(diag[2]))

    log_prob = 0.
    values = iter(probabilities.tolist())
    for (t, name, keys, outcome, eigenvalues), (before, after) in zip(records, populations.tolist()):
        p = dict(zip(keys, values))
        measurements.append(dict(time=t, name=name, probabilities=p, outcome=outcome,
                                 eigenvalues=eigenvalues, populationsBefore=before, populationsAfter=after))
        if outcome is not None:
            log_prob += math.log(p[outcome])

    t = times[saved]
    fields = field(t).tolist()
    pops = states.diagonal(axis1=1, axis2=2).real.tolist()
    if observables:
        ops = np.asarray(list(observables.values()))
        expected = np.einsum("tij,kji->tk", states, ops).real.tolist()
    else:
        expected = [()] * len(t)
    for time, drive, pop, means, counts in zip(t.tolist(), fields, pops, expected, totals.tolist()):
        trace.append(dict(time=time, field=drive, populations=pop, observables=dict(zip(observables, means)),
                          jumpCounts=dict(zip(rates, counts))))
    return log_prob, len(widths), states[-1]


def time_grid(duration, dt):
    steps = max(1, math.ceil(duration/dt - 1e-12))
    return steps, duration/steps


def evolve(model, light=None, sample=None):
    """Evolve a driven density matrix with optional exact-time observations.

    For stationary isolated or independent decay systems, evaluate the solution
    directly. Otherwise a midpoint rotation wraps a dissipative semigroup step.
    Both maps are completely positive and trace preserving before conditioning.
    Rectangular pulse edges and observations split steps at their actual times.
    """
    base = _matrix(model["hamiltonian"], "Hamiltonian")
    n = len(base)
    rho = _initial(model["initial"], n)
    duration, dt = _number(model["duration"], "duration"), _number(model["dt"], "dt")
    stride = model.get("stride", 1)
    _check(duration > 0 and dt > 0 and type(stride) is int and stride > 0, "Invalid propagation times")
    steps, dt = time_grid(duration, dt)
    observables = {k: _matrix(a, k, n) for k, a in model.get("observables", {}).items()}
    dipoles = model.get("dipoles", {})
    _check(set(dipoles) <= {"x", "y", "z"}, "Dipole components must be x, y or z")
    mu = np.array([_matrix(dipoles[k], k, n) if k in dipoles else np.zeros((n, n))
                   for k in ("x", "y", "z")])
    field, edges, pulses = _fields(light)
    _check(not pulses or dipoles, "Optical propagation requires dipole components")
    rates, operators = _jump_operators(model.get("jumps", []), sample or {}, n)
    counts = np.zeros(len(rates))
    scheduled = defaultdict(list)

    snap_tolerance = 16*np.finfo(float).eps*duration
    def snapped(t):
        j = round(t/dt)
        return j*dt if abs(t-j*dt) <= snap_tolerance else t

    instruments = {}
    for e in model.get("observations", []):
        t = _number(e["time"], "observation time")
        _check(0 <= t <= duration, "Observation outside the simulation window")
        scheduled[snapped(t)].append((e.get("name", e.get("observable", "POVM")),
                                      _instrument(e, observables, n, instruments)))
    diagnostics = dict(maxTraceError=0., maxHermiticityError=0., minEigenvalue=1.)
    trace, measurements, log_prob = [], [], 0.
    capacity = max(1, min(256, (1 << 20)//rho.nbytes))

    def inspect_block(block):
        tr = float(np.max(abs(np.trace(block,axis1=-2,axis2=-1)-1)))
        asymmetry = float(np.max(abs(block-block.conj().swapaxes(-1,-2))))
        least = float(np.min(np.linalg.eigvalsh(block)[:,0]))
        _check(tr < 1e-8 and asymmetry < 1e-8 and least > -1e-8, "Density matrix lost normalization or positivity")
        diagnostics["maxTraceError"] = max(diagnostics["maxTraceError"], tr)
        diagnostics["maxHermiticityError"] = max(diagnostics["maxHermiticityError"], asymmetry)
        diagnostics["minEigenvalue"] = min(diagnostics["minEigenvalue"], least)

    def record_state(t, state, totals):
        expected = {name: float(np.einsum("ij,ji->", state, op).real) for name, op in observables.items()}
        trace.append(dict(time=t, field=field(t).tolist(), populations=state.diagonal().real.tolist(),
                          observables=expected, jumpCounts=dict(zip(rates, map(float, totals)))))

    def finish(method, intervals, state):
        metadata = dict(method=method, dt=dt, steps=intervals, rates=rates,
                        postselectionProbability=math.exp(log_prob), logPostselectionProbability=log_prob,
                        **diagnostics)
        return dict(trace=trace, observations=measurements, populations=trace[-1]["populations"],
                    observables=trace[-1]["observables"], jumpCounts=trace[-1]["jumpCounts"],
                    density=dict(real=state.real.tolist(), imag=state.imag.tolist()), metadata=metadata)

    if not pulses and not scheduled:
        solution = _free_evolution(base, rho, operators)
        if solution is not None:
            # Evaluate each state from t=0 to avoid cumulative phase and norm drift.
            # Observe only the requested times, but validate every internal state.
            for first in range(0, steps+1, capacity):
                end = min(steps+1, first+capacity)
                states, totals = solution(dt*np.arange(first, end))
                inspect_block(states)
                for i in range(first+(-first % stride), end, stride):
                    record_state(i*dt, states[i-first], totals[i-first])
            if steps % stride:
                record_state(steps*dt, states[-1], totals[-1])
            return finish("field-free-exact", steps, states[-1])

    # Cancel common energies before adding the field. A weak diagonal drive
    # can otherwise disappear when the model uses a large absolute energy.
    base = base - base[0, 0].real*np.eye(n)
    generator = _generator(operators, n)
    edges = [snapped(t) for t in edges if 0 < t < duration]
    tol = 16*np.finfo(float).eps*duration
    native = _native_evolution(base, mu, rho, generator, steps, stride, dt, tol, field, edges,
                               scheduled, observables, rates, diagnostics, trace, measurements)
    if native is not None:
        log_prob, intervals, rho = native
        return finish("lindblad-strang-midpoint", intervals, rho)
    checkpoints = {i*dt for i in range(0, steps, stride)} | {steps*dt} | set(scheduled)
    timeline = sorted({i*dt for i in range(steps+1)} | set(scheduled) | set(edges))
    # Cache only the full-width static steps. Partial event steps are rare.
    dissipative = expm(dt*generator)[:, :n*n] if generator is not None else None
    scale = dt/(2*HBAR) if dissipative is not None else dt/HBAR
    static = expm(-1j*scale*base)
    rotations = _rotations(timeline, dt, tol, field, pulses, base, mu,
                           dissipative is not None, static)
    # Preserve the check at every step. Keep at most 1 MiB of small states,
    # flushing before and after each observation to validate conditioning.
    pending = []
    def inspect(flush):
        pending.append(rho)
        if len(pending)<capacity and not flush:
            return
        block = np.asarray(pending)
        pending.clear()
        inspect_block(block)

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
            record_state(t, rho, counts)
    return finish("lindblad-strang-midpoint", len(timeline)-1, rho)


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
