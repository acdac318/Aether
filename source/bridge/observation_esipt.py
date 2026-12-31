"""Photoinduced H/D transfer on a vertical electronic cut with a finite vibrational bath.

Units are eV, fs, angstrom and u. The proton is quantum, the other internal
coordinates follow the Ehrenfest force. No fitted decay rate or absorbing wall.
"""
import math
from functools import lru_cache

import numpy as np
from scipy import constants
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal

HBAR = constants.hbar / constants.electron_volt * 1e15
U = constants.atomic_mass / constants.electron_volt * 1e10  # eV fs² / Å² per u
KB = constants.k / constants.electron_volt
EH = constants.physical_constants['Hartree energy in eV'][0]
MASS = {'H': 1.00782503223, 'D': 2.01410177812}


@lru_cache(maxsize=1)
def _backend_path():
    from pathlib import Path
    return Path(__file__).with_name('observation_native.py').resolve()


def _backend():
    if __package__:
        from . import observation_native
        return observation_native
    # Isolated Python and run_path do not always put bridge on sys.path.
    import sys
    import importlib.util
    path = _backend_path()
    existing = sys.modules.get('observation_native')
    if existing and getattr(existing, '__file__', '') == str(path):
        return existing
    if not path.is_file():
        return None
    key = '_aether_observation_' + str(path)
    if key in sys.modules:
        return sys.modules[key]
    spec = importlib.util.spec_from_file_location(key, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return sys.modules.setdefault(key, mod)


def check(valid, message):
    if not valid:
        raise ValueError(message)


def array(x, shape, label):
    a = np.asarray(x)
    check(a.shape == shape and a.dtype.kind in 'iuf' and np.isfinite(a).all(),
          f'Need finite {label} of shape {shape}')
    return a.astype(float, copy=False)


def bath(masses, xyz, hessian, gradients):
    """Remove the 6 spectator rigid motions. The transfer atom is already excluded.

    The same body-fixed frame must be used at every point. The Cartesian force
    constants are in eV/Å² and the excited-state energy derivatives in eV/Å.
    """
    n = len(masses)
    m = array(masses, (n,), 'spectator masses in u')
    xyz = array(xyz, (n, 3), 'spectator positions')
    h = array(hessian, (3*n, 3*n), 'spectator Hessian')
    f = array(gradients, (len(gradients), n, 3), 'excited gradients')
    check(n >= 3 and np.all(m > 0), 'Use a nonlinear skeleton with positive masses')
    check(np.allclose(h, h.T, atol=1e-7, rtol=1e-7), 'Check Hessian symmetry and ordering')
    d = xyz - np.average(xyz, axis=0, weights=m)
    root = np.sqrt(np.repeat(m*U, 3))
    rigid = np.stack([np.tile(e, n) for e in np.eye(3)]
                     + [np.cross(e, d).ravel() for e in np.eye(3)], axis=1)*root[:, None]
    check(np.linalg.matrix_rank(rigid) == 6, 'Linear or degenerate spectator geometry')
    internal = np.linalg.qr(rigid, mode='complete')[0][:, 6:] / root[:, None]
    lam, vectors = np.linalg.eigh(internal.T @ ((h+h.T)*.5) @ internal)
    check(lam[0] > 0, 'Unstable spectator mode. Reoptimize and recheck the Hessian')
    modes = internal @ vectors
    return dict(omegaPerFs=np.sqrt(lam).tolist(),
                gradients=(f.reshape(len(f), -1) @ modes).tolist())


def moving_bath(masses, xyz, hessian, positions, gradients, donor, acceptor):
    """The last atom follows the local O/N frame. Neglect cross kinetic terms.

    At fixed transfer coordinate x the Cartesian displacement of the mobile
    atom is (1-s) u_D + s u_A. Pull back both the Hessian at x=0 and the
    excited gradients at x via the chain rule. The spectator mass metric is
    the leading heavy-atom approximation, common to both isotopes.
    """
    n = len(masses)
    xyz = array(xyz, (n+1,3), 'reference coordinates, transfer atom last')
    h = array(hessian, (3*n+3,3*n+3), 'full Cartesian Hessian')
    x = array(positions, (len(positions),), 'gradient positions')
    g = array(gradients, (len(x), n+1, 3), 'gradients including transfer atom')
    check(type(donor) is int and type(acceptor) is int and donor != acceptor
          and 0 <= donor < n and 0 <= acceptor < n, 'Choose distinct spectator anchors')
    d = xyz[acceptor] - xyz[donor]
    length = np.linalg.norm(d)
    check(length > 0., 'Coincident transfer centers')
    initial = (xyz[-1]-xyz[donor]) @ (d/length)
    check(0 < initial < length*.5, 'Expected the initial proton on the donor side')

    def jacobian(offset):
        s = (initial+offset)/length
        a = np.eye(3*n+3, 3*n)
        for i, weight in ((donor,1-s), (acceptor,s)):
            a[-3:,3*i:3*i+3] = weight*np.eye(3)
        return a

    a = jacobian(0.)
    pulled = [(gi.ravel() @ jacobian(xi)).reshape(n,3) for xi,gi in zip(x,g)]
    return dict(xA=x.tolist(), **bath(masses, xyz[:-1], a.T@h@a, pulled))


def kernel(omega, derivative, mass, times):
    """Local mass-normalized memory and its triangular average. No continuum limit."""
    return _memory_kernels(omega, derivative, (mass,), times)[0]


def _memory_kernels(omega, derivative, masses, times):
    """Evaluate the bath phases once per tile, with separate mass-weighted sums."""
    times = np.atleast_1d(times)
    strength = (derivative/omega)**2
    weights = [strength / (mass*U) for mass in masses]
    dtype = np.result_type(times, *weights)
    out = [(np.empty(len(times), dtype), np.empty(len(times), dtype)) for _ in masses]
    # Bound temporary storage even at 100001 observations and 1024 modes.
    rows = max(1, 32768 // max(1, len(omega)))
    for start in range(0, len(times), rows):
        block = slice(start, start+rows)
        u = np.outer(times[block], omega)
        phase = np.cos(u)
        for w, (memory, _) in zip(weights, out):
            memory[block] = phase @ w
        # Retain sinc² to avoid cancellation in the small-frequency limit.
        window = np.sinc(u/(2*np.pi))**2
        for w, (_, drag) in zip(weights, out):
            drag[block] = times[block]*.5*(window @ w)
    return out


def _isotope(g0, dx, mass):
    grid = len(g0)
    t = HBAR**2/(2*mass*U*dx**2)
    _, vec = eigh_tridiagonal(2*t+g0, np.full(grid-1,-t), select='i', select_range=(0,0))
    kinetic = 4*t*np.sin(np.pi*np.arange(1,grid+1)/(2*(grid+1)))**2
    return dict(psi=vec[:,0], kinetic=kinetic, mass=mass)


def prepare(data, mass, grid, closed=False):
    n = len(data['xA'])
    x = array(data['xA'], (n,), 'positions in Å')
    v0 = array(data['groundEV'], (n,), 'ground energies')
    v1 = array(data['excitedEV'], (n,), 'excited energies on the same zero')
    osc = array(data['oscillatorStrength'], (n,), 'absorption oscillator strengths')
    split = data['dividingSurfaceA']
    check(type(split) in (int,float) and 9 <= n <= 1025 and np.all(np.diff(x) > 0) and
          x[0] < 0 < split < x[-1], 'Need ordered points spanning initial and transfer regions')
    check(0 < v0.argmin() < n-1 and np.all(v1 > v0) and np.all(osc >= 0),
          'Check ground minimum, excitation gaps and oscillator strengths')
    b = data['bath']
    nm = len(b['omegaPerFs'])
    w = array(b['omegaPerFs'], (nm,), 'angular frequencies in radians/fs')
    check(1 <= nm <= 1024 and (w > 0).all(), 'Invalid bath')
    check(set(b)=={'xA','omegaPerFs','gradients'}, 'Only explicit vibrational modes are supported')
    fx = array(b['xA'], (len(b['xA']),), 'gradient positions')
    check(len(fx) >= 3 and np.all(np.diff(fx) > 0) and fx[0] <= x[0] and fx[-1] >= x[-1],
          'Cover the entire potential cut with gradients. Extrapolation is disabled')
    f = array(b['gradients'], (len(fx), nm), 'mass-weighted gradient rows')
    spline = CubicSpline(fx, f, extrapolate=False)
    z = np.linspace(x[0], x[-1], grid+2)[1:-1]
    dx = (x[-1] - x[0])/(grid+1)
    acceptor = np.clip((z-split)/dx+.5, 0, 1)
    # Both electronic cuts use the same knots and boundary conditions.
    # Solve the spline system once with two right-hand sides.
    g0, g1 = CubicSpline(x, np.column_stack((v0, v1))-v0.min())(z).T
    # Vacuum Einstein A, nondegenerate singlet, weak-emission limit.
    gap = (g1-g0)/EH
    check(np.all(gap > 0), 'Interpolation crossed the ground state')
    a = 2*constants.alpha**3 * gap**2 * np.interp(z, x, osc) * EH/HBAR
    edge = (z < x[0]+.05*(x[-1]-x[0])) | (z > x[-1]-.05*(x[-1]-x[0]))
    obs = np.column_stack((acceptor, (1-acceptor)*a, acceptor*a, z, edge))
    return dict(**_isotope(g0,dx,mass), ground=g0, dx=dx, v=g1-g1.min(), w=w, obs=obs,
                f=np.zeros((grid,nm)) if closed else spline(z),
                derivative=spline(0, 1)*int(not closed))


def sample(omega, count, temperature, seed):
    if count == 0:
        return np.zeros((2, 1, len(omega)))
    # Factorized harmonic Wigner bath. The transferred particle starts in v=0.
    variance = HBAR/(2*omega)
    if temperature:
        variance /= np.tanh(HBAR*omega/(2*KB*temperature))
    q, p = np.random.default_rng(seed).normal(size=(count, 2, len(omega))).transpose(1,0,2)
    return q*np.sqrt(variance), p*np.sqrt(variance)*omega


def _force_lag(u, dt):
    """Double time integral of the oscillator response, (u - sin u)/omega³."""
    # Direct subtraction loses digits for slow bath modes. Sum the series
    # through u^12 for |u| <= 1/2, with next term bounded by (1/2)^14/17!.
    small = np.abs(u) <= .5
    x = -u[small]**2
    lag = np.empty_like(u)
    value = 1/math.factorial(15)
    for k in range(13, 2, -2):
        value = 1/math.factorial(k) + x*value
    lag[small] = value
    y = u[~small]
    lag[~small] = (y - np.sin(y))/y**3
    return dt**3*lag


def evolve(prepared, initial, dt, steps, stride, *, fuse=True):
    """Symmetric K/2, (V+coupling+bath), K/2. Batched replicas are independent."""
    from scipy.fft import dst
    psi0, k, v, w, f, obs = (prepared[key] for key in ('psi','kinetic','v','w','f','obs'))
    q, p = initial
    psi = np.tile(psi0.astype(complex), (len(q),1))
    kinetic_half = np.exp(-.5j*dt/HBAR*k)
    kinetic_full = np.exp(-1j*dt/HBAR*k)
    co = np.cos(w*dt)
    si = np.sin(w*dt)/w
    down = .5*dt**2*np.sinc(w*dt/(2*np.pi))**2
    lag = _force_lag(w*dt, dt)
    restoring = w*w*si
    ff = np.ascontiguousarray(f.T)
    scaled = -dt*v/HBAR
    generator = ff*(-1./HBAR)
    phase = np.empty_like(psi)
    traces = np.empty((1+steps//stride, len(q), obs.shape[1]))
    norm_drift = energy_drift = 0.

    def density(z):
        return z.real*z.real + z.imag*z.imag

    # DST-I squared = 2*(n+1)*I. Apply that inverse factor once per
    # round trip instead of rounding two square roots at every step.
    # Momentum amplitudes are raw DST coefficients, including in measure().
    energy_k = k/(2*(len(k)+1))

    def transform(state, overwrite=False):
        return dst(state, type=1, norm='backward', overwrite_x=overwrite)

    def inverse(state, overwrite=False):
        return dst(state, type=1, norm='forward', overwrite_x=overwrite)

    def measure(i, state, momentum):
        nonlocal energy_drift, norm_drift
        prob = density(state)
        traces[i] = prob @ obs
        norm_drift = max(norm_drift, float(np.max(np.abs(prob.sum(axis=1)-1))))
        energy = (density(momentum) @ energy_k + prob @ v
                  + ((prob @ f)*q+.5*(p*p+(w*q)**2)).sum(axis=1))
        if i:
            energy_drift = max(energy_drift, float(np.max(np.abs(energy-e0))))
        return energy

    momentum = transform(psi)
    e0 = measure(0, psi, momentum)
    if fuse:
        momentum *= kinetic_half
        psi = inverse(momentum, True)
    for i in range(steps):
        if not fuse:
            psi = inverse(transform(psi)*kinetic_half)
        # |psi|² is constant on this substep. Integrate each driven oscillator
        # AND its contribution to the proton phase analytically.
        force = density(psi) @ f
        area = q*si + p*down - force*lag
        q, p = q*co + p*si - force*down, p*co - q*restoring - force*si
        if fuse:
            angle = area @ generator
            angle += scaled
            np.cos(angle, out=phase.real)
            np.sin(angle, out=phase.imag)
            psi *= phase
        else:
            psi *= np.exp((-1j/HBAR)*(dt*v + area @ ff))
        record = (i+1) % stride == 0
        if fuse:
            # Sample a half-step copy in the sine basis. The trajectory always
            # takes a full kinetic step between potentials, regardless of stride.
            momentum = transform(psi, True)
            if record:
                sampled = momentum*kinetic_half
                measure((i+1)//stride, inverse(sampled), sampled)
            if i+1 < steps:
                momentum *= kinetic_full
                psi = inverse(momentum, True)
        else:
            psi = inverse(transform(psi)*kinetic_half)
            if record:
                measure((i+1)//stride, psi, transform(psi))
    return traces, norm_drift, energy_drift


def crossing(time, signal, level):
    signal = np.asarray(signal)
    hit = np.flatnonzero(signal >= level)
    if not len(hit) or hit[0] == 0:
        return None
    i = hit[0]
    return float(time[i-1]+(time[i]-time[i-1])*(level-signal[i-1])/(signal[i]-signal[i-1]))


def summarize(times, traces, norm, energy, prepared, *, memory=None):
    try:
        from numpy import trapezoid
    except ImportError:  # NumPy 1.x
        from scipy.integrate import trapezoid
    population, enol, keto, mean_x, edge = traces.mean(axis=1).T
    check(np.isfinite(traces).all() and enol[0] > 0, 'Invalid propagation or dark initial enol')
    initial = population[0]
    check(initial < .5, 'Initial state is not localized on the donor side')
    scaled = (population-initial)/(1-initial)
    n = traces.shape[1]
    sem = traces[:,:,0].std(axis=1, ddof=1)/math.sqrt(n) if n > 1 else None
    gamma, window = (memory if memory is not None else
                     kernel(prepared['w'], prepared['derivative'], prepared['mass'], times))
    columns = ['fs','acceptorPopulation','enolEmissionPerFs','ketoEmissionPerFs',
               'meanXA','edgeProbability','memoryPerFs2','windowDragPerFs']
    series = [times, population, enol, keto, mean_x, edge, gamma, window]
    if sem is not None:
        columns.append('populationSE')
        series.append(sem)
    fluorescence = float(trapezoid(enol+keto, times))
    return dict(columns=columns, trace=np.column_stack(series).tolist(),
                initialPopulation=float(initial), finalPopulation=float(population[-1]),
                maxPopulation=float(population.max()),
                transfer63Fs=crossing(times, scaled, 1-1/math.e),
                halfTransferFs=crossing(times, scaled, .5),
                enolDecayFs=crossing(times, 1-enol/enol[0], 1-1/math.e),
                maxEdgeProbability=float(edge.max()), normDrift=norm, energyDriftEV=energy,
                maxPopulationSE=float(sem.max()) if sem is not None else None,
                memory0PerFs2=float(gamma[0]), windowDragPerFs=float(window[-1]),
                weakEmissionProbability=fluorescence,
                weakKetoEmissionProbability=float(trapezoid(keto, times)), transferQuantumYield=None)


def _spline_factors(m, bath_data):
    from scipy.interpolate import make_interp_spline, BSpline
    n, modes = m['f'].shape
    knots = len(bath_data['xA'])
    try:
        spl = make_interp_spline(bath_data['xA'], bath_data['gradients'])
        b = BSpline.design_matrix(m['obs'][:,3], spl.t, spl.k, extrapolate=False)
    except (TypeError, ValueError, np.linalg.LinAlgError):
        return None
    c = spl.c
    if (c.shape != (knots, modes) or b.nnz != 4*n or
            np.max(np.abs(c)) > 16*np.max(np.abs(m['f'])) or
            not np.allclose(b @ c, m['f'], atol=2e-15, rtol=2e-14)):
        return None
    return c, np.column_stack((b.indices[::4], b.data.reshape(n,4)))


def _native_evolve(m, initial, dt, steps, stride, bath_data, *, pending=False, cores=None,
                   shared=None):
    """Use the four nonzero weights of the same not-a-knot interpolant.

    Force = (density @ B) @ C, phase = B @ (C @ integrated_displacements).
    No SVD cutoff. Ill-conditioned interpolants stay on the dense path.
    """
    n, modes = m['f'].shape
    knots = len(bath_data['xA'])
    if n not in (31,63,127,255,511,1023,2047) or not 4 <= knots <= min(128,n) or modes < 4:
        return None
    wide = n > 255
    paired = shared is not None
    if shared is None:
        shared = {}
    try:
        if 'backend' not in shared:
            shared['backend'] = _backend()
        native = shared['backend']
        lib = native.library()
        function = lib.aether_esipt_wide_v1 if wide else lib.aether_esipt_v1
    except (ImportError, AttributeError):
        return None
    import ctypes as ct
    # Shared only within one paired H/D call, never reused across jobs.
    if 'factors' not in shared:
        shared['factors'] = _spline_factors(m, bath_data)
    if shared['factors'] is None:
        return None
    c, weights = shared['factors']
    w, k = m['w'], m['kinetic']
    q, p = initial
    count = len(q)
    check(q.shape == p.shape == (count, modes) and w.shape == (modes,)
          and k.shape == m['v'].shape == m['psi'].shape == (n,)
          and m['obs'].shape == (n,5), 'Invalid propagation arrays')
    if 'tables' not in shared:
        si = np.sin(w*dt)/w
        rotations = np.zeros(n+1)
        size = 2
        while size*2 <= n+1:
            angle = (np.arange(size//2)+.5)*(np.pi/(2*size))
            rotations[size:2*size:2] = np.cos(angle)
            rotations[size+1:2*size:2] = np.sin(angle)
            size *= 2
        shared['tables'] = [np.ascontiguousarray(x, dtype=np.float64) for x in (
            np.cos(w*dt), si, .5*dt**2*np.sinc(w*dt/(2*np.pi))**2, _force_lag(w*dt,dt),
            w*w*si, -dt*m['v']/HBAR, c.T*(-1./HBAR), rotations)]
    buffers = [np.ascontiguousarray(x, dtype=np.complex128 if i in (9,10) else np.float64)
               for i,x in enumerate((m['psi'], k, m['v'], w, c, m['obs'], weights, q, p,
                          np.exp(-.5j*dt/HBAR*k), np.exp(-1j*dt/HBAR*k)))]
    buffers.extend(shared['tables'])
    ptr = ct.c_void_p
    address = (ptr*len(buffers))(*(b.ctypes.data for b in buffers))
    function.argtypes = [ct.c_int]*8 + [ct.POINTER(ptr),ptr,ptr] + ([ptr,ct.c_int] if wide else [])
    function.restype = ct.c_int
    traces = np.empty((1+steps//stride,count,5))
    drift = np.empty((count,2))

    def run(bounds, owners=buffers):
        first, end = bounds
        if wide:
            # Allocate only when a worker starts. Never share mutable scratch
            # between concurrent trajectories or reserve it for queued work.
            scratch = np.empty(21*(n+1), dtype=np.float64)
            return function(n,modes,knots,count,first,end,steps,stride,address,
                            traces.ctypes.data,drift.ctypes.data,scratch.ctypes.data,scratch.size)
        # ctypes.data carries no reference. Keep all input owners alive even
        # if a pending batch outlives the call that submitted it.
        return function(n,modes,knots,count,first,end,steps,stride,address,
                        traces.ctypes.data,drift.ctypes.data)

    # Both isotopes use the same bounded pool, including one-trajectory runs.
    capacity = 2*count if paired and pending else count
    pool = native.pool(capacity, cores) if steps*count >= 512 else None
    jobs = (pool.map(run, ((i,i+1) for i in range(count))) if pool else [run((0,count))])

    def finish():
        if max(jobs):
            return None
        return traces, float(drift[:,0].max()), float(drift[:,1].max())
    return finish if pending else finish()


def _trajectory(data, m, initial, q, *, native=True, reference=False, cores=None, shared=None,
                times=None):
    opts = q['dtFs'], q['steps'], q['stride']
    if times is None:
        times = np.arange(1+q['steps']//q['stride'])*(q['dtFs']*q['stride'])
    if native:
        task = _native_evolve(m, initial, *opts, data['bath'], pending=True, cores=cores, shared=shared)
        if task is not None:
            def finish(memory=None):
                result = task()
                if result is None:
                    return _trajectory(data,m,initial,q,native=False,times=times)(memory)
                return summarize(times, *result, m, memory=memory)
            return finish
    batches, norm, energy = [], 0., 0.
    batch = 1 if reference else 32
    for i in range(0, len(initial[0]), batch):
        z, dn, de = evolve(m, tuple(a[i:i+batch] for a in initial), *opts, fuse=not reference)
        batches.append(z)
        norm, energy = max(norm, dn), max(energy, de)

    def finish(memory=None):
        return summarize(times, np.concatenate(batches, axis=1), norm, energy, m, memory=memory)

    return finish


def propagate(data, label, q, *, closed=False, reference=False):
    m = prepare(data, MASS[label], q['grid'], closed)
    initial = sample(m['w'], q['replicas'], q['temperatureK'], q['seed'])
    return _trajectory(data, m, initial, q, native=not (closed or reference), reference=reference)()


def compute(job):
    """Study entry. No experimental values or user-supplied relaxation constants."""
    check(not any(k in job for k in ('light', 'sample','productCounts','jumps','detector')),
          'This impulse model does not accept additional light, sample, decay or detection settings')
    q = job['settings']
    check(set(q) == {'grid','dtFs','steps','stride','replicas','temperatureK','seed'},
          'Specify grid, dtFs, steps, stride, replicas, temperatureK and seed')
    check(all(type(q[k]) is int for k in ('grid','steps','stride','replicas','seed'))
          and 31 <= q['grid'] <= 2047 and 2 <= q['steps'] <= 100000
          and 1 <= q['stride'] <= q['steps']//2 and q['steps'] % q['stride'] == 0
          and 0 <= q['seed'] and 0 <= q['replicas'] <= 2048 and q['replicas'] != 1
          and (q['steps']//q['stride']+1)*max(q['replicas'],1) <= 2000000,
          'Use a bounded grid, complete output intervals and zero or at least two Wigner replicas')
    check(all(type(q[key]) in (float,int) and math.isfinite(q[key]) for key in ('dtFs','temperatureK'))
          and 0 < q['dtFs'] <= 1 and 0 <= q['temperatureK'] and (q['replicas'] or not q['temperatureK']),
          'Need positive step in fs, nonnegative temperature and replicas for a thermal bath')
    cores = job.get('cores')
    check(cores is None or type(cores) is int and cores >= 1, 'Invalid CPU budget')
    data = job['model']
    m = prepare(data, MASS['H'], q['grid'])
    initial = sample(m['w'], q['replicas'], q['temperatureK'], q['seed'])
    # Only the ground eigenvector and the kinetic propagator are mass-dependent.
    # Both isotopes read the same seeded bath. Each trajectory owns its q,p.
    shared = {}
    times = np.arange(1+q['steps']//q['stride'])*(q['dtFs']*q['stride'])
    h_job = _trajectory(data, m, initial, q, cores=cores, shared=shared, times=times)
    md = dict(m, **_isotope(m['ground'], m['dx'], MASS['D']))
    d_job = _trajectory(data, md, initial, q, cores=cores, shared=shared, times=times)
    hm, dm = _memory_kernels(m['w'], m['derivative'], (m['mass'], md['mass']), times)
    out = {'H':h_job(hm), 'D':d_job(dm)}
    h, d = out['H'], out['D']
    out.update(converged=None, balanceError=max(h['normDrift'],d['normDrift']),
               transferTimeRatioDoverH=d['transfer63Fs']/h['transfer63Fs']
               if h['transfer63Fs'] and d['transfer63Fs'] else None,
               modelScope='Vertical excited-state cut, v=0, instantaneous Condon excitation, finite harmonic Ehrenfest bath',
               warnings=['Check grid, time, electronic surface, sampling and boundary convergence separately.',
                         'Finite-time acceptor population allows recrossing. No asymptotic quantum yield.',
                         'Weak spontaneous emission omits nonradiative channels and solvent.'])
    return out
