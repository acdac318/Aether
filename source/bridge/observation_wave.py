"""Coupled diabatic wavepackets on a product grid, in eV, fs, Å and u.

Each axis is uniform on [min, max). The FFT kinetic operator assumes orthogonal
coordinates and diagonal, constant effective masses. potential and dipole are
Hermitian electronic matrices with shape (*grid, states, states) or (states,
states) for constant matrices. A final single electronic index denotes diagonal
surfaces. For one state a scalar or an array of grid values suffices. The
off-diagonal potential couples diabatic states. Do not supply adiabatic energies
alone and expect transitions from derivative couplings.

A pulse specifies amplitude (V/Å), energy (eV), center and field-amplitude fwhm
(fs), phase (rad). The dipole in Debye is projected along the polarization.
Each product is a diagonal outgoing complex absorbing potential (CAP) -i W,
not a prescribed branching ratio. Product yields are fractions of the initial
ensemble, including unexcited molecules. branches are conditional on absorption
at the boundaries, not quantum yields per absorbed photon.
"""
import math
from itertools import islice, product

import numpy as np
from scipy import constants, fft

HBAR = constants.hbar / constants.electron_volt * 1e15
KB = constants.Boltzmann / constants.electron_volt
KINETIC = constants.hbar**2 / (2 * constants.atomic_mass * constants.electron_volt) * 1e20
DEBYE = (1e-21 / constants.c) / (constants.elementary_charge * 1e-10)


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _real(value, name):
    _require(isinstance(value, (int, float, np.integer, np.floating))
             and not isinstance(value, bool) and math.isfinite(value), f"Invalid {name}")
    return float(value)


def _int(value, minimum, name):
    _require(isinstance(value, (int, np.integer)) and not isinstance(value, bool)
             and value >= minimum, f"Invalid {name}")
    return int(value)


def _vector(value, dim, name):
    data = np.asarray(value, dtype=float)
    _require(data.shape == (dim,) and np.isfinite(data).all(), f"Invalid {name}")
    return data


def _matrix(value, shape, n, name):
    a = np.asarray(value, dtype=np.complex128)
    _require(np.isfinite(a).all(), f"Nonfinite {name}")
    if a.shape in ((n, n), shape + (n, n)):
        _require(np.allclose(a, a.conj().swapaxes(-1, -2), atol=1e-12, rtol=0),
                 f"{name} must be Hermitian")
        return a
    if n == 1 and a.shape in ((), shape):
        a = a[..., None]
    _require(a.shape in ((n,), shape + (n,)) and not np.any(a.imag),
             f"Invalid {name} shape or complex diagonal")
    return a[..., None, :] * np.eye(n)


def _unitary(h, scale):
    """exp(-i scale h) at each cell. The two-state formula is regular at crossings."""
    n = h.shape[-1]
    if n == 1:
        return np.exp(-1j * scale * h)
    if n == 2:
        mid = (h[..., 0, 0].real + h[..., 1, 1].real) / 2
        # Form the four entries directly. This avoids allocating a full
        # grid of identity matrices and of traceless Hamiltonians each step.
        upper = h[..., 0, 0] - mid
        r = scale * np.hypot(upper.real, np.abs(h[..., 0, 1]))
        phase = np.exp(-1j * scale * mid)
        cosine = np.cos(r)
        coeff = 1j * scale * np.sinc(r / np.pi)
        u = np.empty(h.shape,dtype=np.complex128)
        u[...,0,0] = phase * (cosine - coeff*upper)
        u[...,1,1] = phase * (cosine - coeff*(h[...,1,1]-mid))
        u[...,0,1] = phase * (-coeff*h[...,0,1])
        u[...,1,0] = phase * (-coeff*h[...,1,0])
        return u
    e, u = np.linalg.eigh(h)
    return (u * np.exp(-1j * scale * e)[..., None, :]) @ u.conj().swapaxes(-1, -2)


def _pulse_train(light):
    pulses = []
    for p in (light or {}).get("pulses", []):
        amp = _real(p["amplitude"], "amplitude")
        omega = _real(p["energy"], "photon energy") / HBAR
        center = _real(p["center"], "pulse center")
        width = _real(p["fwhm"], "pulse width")
        phase = _real(p.get("phase", 0), "phase")
        _require(omega >= 0 and width > 0, "Invalid photon energy or pulse width")
        pulses.append((amp, omega, center, width, phase))

    def field(t):
        return sum(amp * math.exp(-4 * math.log(2) * ((t - center) / width)**2)
                   * math.cos(omega * (t - center) + phase)
                   for amp, omega, center, width, phase in pulses)
    return field, pulses


def _ensemble(initial, temperature, masses):
    """Finite incoherent preparations, or a separable harmonic thermal ensemble."""
    dim = len(masses)
    omitted = None
    if "forceConstants" in initial:
        _require("components" not in initial and "wavefunction" not in initial,
                 "Specify either harmonic preparation or a list of prepared packets")
        # k in eV/Å². Both the oscillator length and the level spacing
        # respond to the replacement of the masses in sample.
        k = _vector(initial["forceConstants"], dim, "force constants")
        _require(np.all(k > 0), "Force constants must be positive")
        spacing = np.sqrt(2 * KINETIC * k / masses)
        sigma = np.sqrt(KINETIC / (masses * spacing))
        tolerance = _real(initial.get("thermalTolerance", 1e-8), "thermalTolerance")
        _require(0 < tolerance < 1, "Use a thermalTolerance between 0 and 1")
        if temperature > 0:
            beta_eps = spacing / (KB * temperature)
            counts = [max(1, math.ceil(math.log(dim / tolerance) / b)) for b in beta_eps]
            omitted = float(1 - np.prod(-np.expm1(-beta_eps * counts)))
        else:
            counts, omitted = [1] * dim, 0.
        ground_weight = float(np.prod(-np.expm1(-beta_eps)) / (1 - omitted)) if temperature > 0 else 1.
        packets = (dict(initial, sigma=sigma, levels=levels,
                        weight=ground_weight * (math.exp(-float(beta_eps @ levels)) if temperature > 0 else 1.))
                   for levels in product(*(range(n) for n in counts)))
        return packets, math.prod(counts), "harmonic", omitted
    if "components" in initial:
        packets = initial["components"]
        _require(isinstance(packets, list) and packets, "Empty initial ensemble")
        common = {k: v for k, v in initial.items() if k != "components"}
        packets = [dict(common, **p) for p in packets]
        _require(all("energy" in p for p in packets) or all("energy" not in p for p in packets),
                 "Supply energies for every component or none")
        return packets, len(packets), "boltzmann" if "energy" in packets[0] else "fixed", omitted
    return [initial], 1, "pure", omitted


def _packet(p, axes, n):
    """Normalized in the grid-site convention, including sqrt(cell volume)."""
    dim = len(axes)
    shape = tuple(len(x) for x in axes)
    if "wavefunction" in p:
        psi = np.asarray(p["wavefunction"], dtype=np.complex128)
        if n == 1 and psi.shape == shape:
            psi = psi[..., None]
        _require(psi.shape == shape + (n,), "Invalid initial wavefunction shape")
    else:
        center = _vector(p["center"], dim, "initial center")
        sigma = _vector(p["sigma"], dim, "initial sigma")
        wave_number = _vector(p.get("momentum", np.zeros(dim)), dim, "initial momentum")
        _require(np.all(sigma > 0), "sigma is a positive position standard deviation")
        levels = p.get("levels", [0] * dim)
        _require(len(levels) == dim, "Missing oscillator levels")
        envelope = 1.
        for j, x in enumerate(axes):
            _require(x[0] <= center[j] < x[0] + len(x) * (x[1] - x[0]), "Initial center outside grid")
            z = (x - center[j]) / sigma[j]
            prev, phi = 0., np.exp(-z*z/4 + 1j * wave_number[j] * (x - center[j]))
            for k in range(_int(levels[j], 0, "oscillator level")):
                prev, phi = phi, (z * phi - math.sqrt(k) * prev) / math.sqrt(k + 1)
            envelope = np.multiply.outer(envelope, phi)
        if "amplitudes" in p:
            a = np.asarray(p["amplitudes"], dtype=np.complex128)
            _require(a.shape == (n,), "Invalid electronic amplitudes")
        else:
            state = _int(p.get("state", 0), 0, "initial state")
            _require(state < n, "Unknown initial state")
            a = np.eye(n)[state]
        psi = envelope[..., None] * a
    norm = np.sum(np.abs(psi)**2)
    _require(np.isfinite(norm) and norm > 0, "Initial packet is not normalizable")
    return psi / math.sqrt(norm)


def _sinks(products, axes, n, dt):
    """Exact channel-resolved loss for a half CAP step, including overlaps."""
    shape = tuple(len(x) for x in axes)
    width = np.zeros(shape + (n,))
    channels = {}
    for p in products:
        _require(p.keys() <= {"name", "axis", "side", "start", "strength", "power", "state"},
                 "A product is an absorbing boundary. Do not supply branching ratios.")
        name = p["name"]
        _require(isinstance(name, str) and name.strip() and name not in channels,
                 "Each product needs a unique name")
        j = _int(p["axis"], 0, "product axis")
        _require(j < len(axes) and p["side"] in ("left", "right"), "Invalid absorbing boundary")
        x = axes[j]
        start = _real(p["start"], "absorber start")
        edge = x[0] if p["side"] == "left" else x[-1] + x[1] - x[0]
        power = _real(p.get("power", 2), "absorber power")
        strength = _real(p["strength"], "absorber strength")
        _require(x[0] < start < x[-1] and power >= 1 and strength > 0, "Invalid absorber extent or strength")
        line = strength * np.maximum((x - start) / (edge - start), 0.)**power
        w = line.reshape(tuple(len(x) if i == j else 1 for i in range(len(axes) + 1)))
        if "state" in p:
            state = _int(p["state"], 0, "product state")
            _require(state < n, "Unknown product state")
            w = w * np.eye(n)[state]
        channels[name] = w
        width += w
    # Loss from exp(-W dt / (2 hbar)) is 1-exp(-W dt / hbar).
    # All channels act at once. Never assign the same loss twice at corners.
    scale = np.divide(-np.expm1(-width * dt / HBAR), width, out=np.zeros_like(width), where=width > 0)
    return channels, width, scale, np.exp(-width * dt / (2 * HBAR))


def _prepared(initial, temperature, masses):
    packets, size, kind, omitted = _ensemble(initial, temperature, masses)
    if kind == "harmonic":
        return packets, size, kind, omitted
    weights = np.array([_real(p.get("weight", 1.), "component weight") for p in packets])
    _require(np.all(weights >= 0) and weights.sum() > 0, "Invalid component weights")
    if kind == "boltzmann":
        e = np.array([_real(p["energy"], "component energy") for p in packets])
        e -= e[weights > 0].min()
        e[weights == 0] = 0.
        weights *= np.exp(-e/(KB*temperature)) if temperature > 0 else (e == 0)
    weights /= weights.sum()
    return (dict(p, weight=w) for p, w in zip(packets, weights)), size, kind, omitted


def _geometry(model, sample):
    specs = model["axes"]
    _require(isinstance(specs, (list, tuple)) and specs, "Supply at least one axis")
    masses = sample.get("masses")
    if masses is None:
        masses = [s["mass"] for s in specs]
    masses = _vector(masses, len(specs), "axis masses")
    _require(np.all(masses > 0), "All masses must be positive")
    axes = []
    for s in specs:
        lo, hi = _real(s["min"], "axis lower bound"), _real(s["max"], "axis upper bound")
        _require(hi > lo, "Invalid axis bounds")
        axes.append(np.linspace(lo, hi, _int(s["points"], 4, "axis points"), endpoint=False))
    return axes, masses


def _detectors(model, axes, n):
    detectors = {}
    for spec in model.get("detectors", []):
        name = spec["name"]
        _require(isinstance(name, str) and name.strip() and name not in detectors,
                 "Each detector needs a unique name")
        j = _int(spec["axis"], 0, "detector axis")
        _require(j < len(axes), "Unknown detector axis")
        weights = _vector(spec["weights"], len(axes[j]), "detector response")
        _require(np.all(weights >= 0), "Detector weights cannot be negative")
        state = spec.get("state")
        if state is not None:
            _require(_int(state, 0, "detector state") < n, "Unknown detector state")
        detectors[name] = (j, state, weights)
    return detectors


def propagate(model, light=None, sample=None):
    """Propagate a normalized ensemble. All outputs are JSON serializable.

    model.axes: [{min, max, points, mass}, ...], states: integer, potential
    (eV), optional dipole (D), dt and duration (fs), optional stride.
    initial: {state, center, sigma, momentum} with position standard deviations
    in Å and wave numbers in Å^-1. A supplied complex wavefunction overrides
    the Gaussian. components may specify energies (eV) and degeneracy weights
    for Boltzmann mixing, or fixed weights alone. Alternatively forceConstants
    (eV/Å²) prepare thermal harmonic eigenstates of the specified oscillators.
    sample.masses and sample.temperature (K) set isotope masses and temperature.
    Product entries specify name, axis, side (left/right), start (Å), positive
    strength (eV), optional polynomial power and zero-based electronic state.
    detectors entries specify name, axis, optional state, and nonnegative
    weights at all sites of that axis. These passive expectations are relative
    to the initial ensemble and cause no additional back-action or loss.

    Midpoint Strang splitting: CAP/2, local Hamiltonian/2, kinetic energy,
    local Hamiltonian/2, CAP/2. Traces are interval averages for the flux
    (probability per fs), instantaneous for populations and cumulative yields.
    No normalization is applied after time zero.
    """
    sample = sample or {}
    axes, masses = _geometry(model, sample)
    dim, shape = len(axes), tuple(len(x) for x in axes)
    n = _int(model["states"], 1, "states")
    duration, dt = _real(model["duration"], "duration"), _real(model["dt"], "dt")
    stride = _int(model.get("stride", 1), 1, "stride")
    temperature = _real(sample.get("temperature", 0), "temperature")
    _require(duration > 0 and dt > 0 and temperature >= 0, "Invalid propagation time or temperature")
    steps = max(1, math.ceil(duration / dt - 1e-12))
    dt = duration / steps
    v = _matrix(model["potential"], shape, n, "potential")
    field, pulses = _pulse_train(light)
    dipole = _matrix(model["dipole"], shape, n, "dipole") if "dipole" in model else None
    _require(not pulses or dipole is not None, "A pulsed experiment requires a dipole matrix")
    angle = dt/(2 * HBAR)
    local = _unitary(v, angle)
    no_local = v.ndim == 2 and not np.any(v)
    # On a spatially uniform doublet, the field-dependent rotation is common
    # to every grid point and preparation. Batch it across adjacent steps.
    uniform_pulse = bool(pulses and n == 2 and v.ndim == 2 and dipole.ndim == 2)
    channels, width, scale, attenuation = _sinks(model.get("products", []), axes, n, dt)
    detectors = _detectors(model, axes, n)
    preparations, size, kind, omitted = _prepared(model["initial"], temperature, masses)
    # Work in batches, never construct a grid-by-grid density matrix.
    target = max(1, (32 * 2**20) // (16 * n * math.prod(shape)))
    batch = _int(model.get("batchSize", target), 1, "batchSize")
    spatial = tuple(range(1, dim + 1))
    kinetic = np.zeros(shape)
    edge = np.zeros(shape, dtype=bool)
    high_k = np.zeros(shape, dtype=bool)
    for j, (x, mass) in enumerate(zip(axes, masses)):
        line = tuple(len(x) if i == j else 1 for i in range(dim))
        k = 2*np.pi*fft.fftfreq(len(x), d=x[1]-x[0])
        kinetic += KINETIC / mass * k.reshape(line)**2
        high_k |= np.abs(k.reshape(line)) >= .8*np.pi/(x[1]-x[0])
        edge |= ((x == x[0]) | (x == x[-1])).reshape(line)
    kinetic = np.exp(-1j*dt/HBAR * kinetic)[..., None]
    # Flatten the static masks only once. Indexing the original arrays with
    # boolean masks searched the entire grid twice at every time step.
    edge_sites, tail_sites = np.flatnonzero(edge), np.flatnonzero(high_k)
    checkpoints = list(range(0, steps, stride)) + [steps]
    populations = np.zeros((len(checkpoints), n))
    means = np.zeros((len(checkpoints), dim))
    seconds = np.zeros_like(means)
    yields = np.zeros((len(checkpoints), len(channels)))
    signals = np.zeros((len(checkpoints), len(detectors)))
    boundary = np.zeros(steps + 1)
    initial_flux = np.zeros(len(channels))
    tail = np.zeros(steps)
    initial_sink = 0.
    weights = []

    for chunk in iter(lambda: list(islice(preparations, batch)), []):
        psi = np.empty((len(chunk),) + shape + (n,), dtype=np.complex128)
        for i, p in enumerate(chunk):
            w = float(p["weight"])
            if len(weights) < 128:
                weights.append(w)
            psi[i] = math.sqrt(w) * _packet(p, axes, n)
        lost = np.zeros(len(channels))
        flat = (len(chunk),math.prod(shape),n)
        if channels:
            probability = np.empty(shape+(n,))
            partial = np.empty_like(probability)

        def absorb():
            if len(chunk)==1:
                np.abs(psi[0],out=probability)
                np.square(probability,out=probability)
            else:
                np.sum(np.abs(psi)**2, axis=0, out=probability)
            np.multiply(probability,scale,out=probability)
            for i, w in enumerate(channels.values()):
                lost[i] += np.multiply(probability,w,out=partial).sum()
            np.multiply(psi,attenuation,out=psi)

        def record(i):
            density = np.sum(np.abs(psi)**2, axis=0)
            populations[i] += density.sum(axis=tuple(range(dim)))
            nuclear = density.sum(axis=-1)
            for j, x in enumerate(axes):
                marginal = np.moveaxis(nuclear, j, 0).reshape(len(x), -1).sum(axis=1)
                means[i, j] += np.dot(x, marginal)
                seconds[i, j] += np.dot(x*x, marginal)
            for k, (j, state, response) in enumerate(detectors.values()):
                data = nuclear if state is None else density[..., state]
                marginal = np.moveaxis(data, j, 0).reshape(len(response), -1).sum(axis=1)
                signals[i, k] += np.dot(response, marginal)
            yields[i] += lost
            return density

        rho = record(0)
        boundary[0] += rho[edge].sum()
        initial_sink += float(rho[width > 0].sum())
        for i, w in enumerate(channels.values()):
            initial_flux[i] += 2/HBAR * np.sum(rho * w)
        idx = 1
        for step in range(1, steps + 1):
            if uniform_pulse:
                if (step-1)%256==0:
                    block = np.array([field((s-.5)*dt) for s in range(step,min(step+256,steps+1))])
                    ops = _unitary(v-DEBYE*block[:,None,None]*dipole,angle)
                u = ops[(step-1)%256]
            else:
                strength = field((step-.5) * dt) if pulses else 0
                u = _unitary(v - DEBYE * strength * dipole,angle) if strength else local
            if channels:
                absorb()
            if u is not local or not no_local:
                psi = np.einsum("...ij,b...j->b...i", u, psi)
            if dim==1:
                psi = fft.fft(psi, axis=1, norm="ortho", workers=1, overwrite_x=True)
            else:
                psi = fft.fftn(psi, axes=spatial, norm="ortho", workers=1, overwrite_x=True)
            tail[step - 1] += (np.abs(psi.reshape(flat)[:, tail_sites, :])**2).sum()
            psi *= kinetic
            if dim==1:
                psi = fft.ifft(psi, axis=1, norm="ortho", workers=1, overwrite_x=True)
            else:
                psi = fft.ifftn(psi, axes=spatial, norm="ortho", workers=1, overwrite_x=True)
            if u is not local or not no_local:
                psi = np.einsum("...ij,b...j->b...i", u, psi)
            if channels:
                absorb()
            boundary[step] += (np.abs(psi.reshape(flat)[:, edge_sites, :])**2).sum()
            if step == checkpoints[idx]:
                record(idx)
                idx += 1

    def by_product(values):
        return dict(zip(channels, map(float, values)))

    trace = []
    for i, step in enumerate(checkpoints):
        remaining = float(populations[i].sum())
        flux = ((yields[i] - yields[i-1]) / ((step-checkpoints[i-1])*dt) if i else initial_flux)
        balance = remaining + float(yields[i].sum()) - 1
        _require(math.isfinite(balance) and abs(balance) < 1e-7, "Wavepacket probability balance lost")
        center = spread = None
        if remaining > 0:
            mean = means[i] / remaining
            center = mean.tolist()
            spread = np.sqrt(np.maximum(seconds[i]/remaining - mean**2, 0.)).tolist()
        trace.append(dict(time=step*dt, field=field(step*dt), populations=populations[i].tolist(),
                          survival=remaining, products=by_product(yields[i]), flux=by_product(flux),
                          detectors=dict(zip(detectors, map(float, signals[i]))),
                          meanPosition=center, positionStd=spread,
                          balanceError=balance))
    total = float(yields[-1].sum())
    floor = 100 * np.finfo(float).eps
    branches = by_product(yields[-1]/total) if total > floor else dict.fromkeys(channels)
    metadata = dict(method="diabatic-split-operator-cap", steps=steps, dt=dt, stride=stride,
                    dx=[float(x[1]-x[0]) for x in axes], shape=list(shape), states=n,
                    masses=masses.tolist(), temperature=temperature, ensemble=kind,
                    components=size, weights=weights if size <= 128 else None,
                    omittedThermalWeight=omitted, initialAbsorberPopulation=initial_sink,
                    maxEdgePopulation=float(boundary.max()), maxHighKPopulation=float(tail.max()),
                    maxBalanceError=max(abs(row["balanceError"]) for row in trace),
                    normalization="initial ensemble", fluxUnit="fs^-1", branchFloor=float(floor))
    return dict(products=trace[-1]["products"], branches=branches, survival=trace[-1]["survival"],
                populations=trace[-1]["populations"], balanceError=trace[-1]["balanceError"],
                trace=trace, metadata=metadata)


def convergence(model, light, sample, refined):
    """Check time and grid refinement separately and together.

    Supply an independently sampled double-density model on the same intervals.
    No interpolation of the electronic surfaces is used. Deltas are absolute
    changes, not rigorous error bounds. Absorber and domain tests remain separate.
    """
    a, ma = _geometry(model, sample or {})
    b, mb = _geometry(refined, sample or {})
    _require(len(a) == len(b) and all(len(y) == 2*len(x) and np.allclose(x, y[::2], atol=1e-12, rtol=0)
                                     for x, y in zip(a, b)) and np.array_equal(ma, mb),
             "Refine each axis by two on identical intervals and masses")
    for key in ("states", "products", "duration"):
        _require(model.get(key) == refined.get(key), f"Refinement changed {key}")
    n = model["states"]
    sensors, refined_sensors = _detectors(model, a, n), _detectors(refined, b, n)
    _require(sensors.keys() == refined_sensors.keys(), "Refinement changed detector names")
    for key, (j, state, w) in sensors.items():
        i, s, v = refined_sensors[key]
        _require((j, state) == (i, s) and np.allclose(v[::2], w, rtol=1e-10, atol=1e-12),
                 "Refinement changed detector response")
    temperature = (sample or {}).get("temperature", 0)
    left, count_a, *_ = _prepared(model["initial"], temperature, ma)
    right, count_b, *_ = _prepared(refined["initial"], temperature, mb)
    _require(count_a == count_b, "Refinement changed the ensemble size")
    subset = (slice(None, None, 2),)*len(b)
    for p, q in zip(left, right):
        x, y = _packet(p, a, n), _packet(q, b, n)[subset]
        # Restriction to shared grid sites changes normalization. Global
        # phase has no significance for an incoherent mixture component.
        norm = np.linalg.norm(y)
        _require(math.isclose(p["weight"], q["weight"], abs_tol=1e-14)
                 and norm > 0 and abs(np.vdot(x, y))/norm > 1-1e-12,
                 "Refinement changed the initial wavefunction or thermal mixture")
    for key in ("potential", "dipole"):
        if key not in model and key not in refined:
            continue
        def values(m, axes):
            shape = tuple(map(len, axes))
            return np.broadcast_to(_matrix(m[key], shape, n, key), shape + (n, n))
        _require(np.allclose(values(model, a), values(refined, b)[subset],
                             rtol=1e-10, atol=1e-12), f"Refinement changed {key} at shared points")
    coarse = propagate(model, light, sample)
    half = coarse["metadata"]["dt"]/2

    def run(m, dt):
        stride = coarse["metadata"]["stride"]*(2 if dt == half else 1)
        return propagate(dict(m, dt=dt, stride=stride), light, sample)

    time, grid, both = run(model, half), run(refined, 2*half), run(refined, half)

    def difference(x, y):
        p = {k: abs(v-y["products"][k]) for k, v in x["products"].items()}
        s = abs(x["survival"] - y["survival"])
        e = [abs(i-j) for i, j in zip(x["populations"], y["populations"])]
        sx, sy = x["trace"][-1]["detectors"], y["trace"][-1]["detectors"]
        _require(len(x["trace"]) == len(y["trace"]), "Refinement changed observation times")
        return dict(products=p, survival=s, populations=e, maxAbsDelta=max([s, *p.values(), *e]),
                    detectors={k: abs(v-sy[k]) for k, v in sx.items()},
                    detectorMaxAbsDelta={k: max(abs(a["detectors"][k]-b["detectors"][k])
                                                for a, b in zip(x["trace"], y["trace"])) for k in sx})

    return dict(time=difference(coarse, time), grid=difference(coarse, grid),
                combined=difference(coarse, both), fineTime=difference(grid, both),
                fineGrid=difference(time, both), refined=both)
