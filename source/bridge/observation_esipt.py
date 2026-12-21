"""Photoinduced H/D transfer on a vertical electronic cut with a finite vibrational bath.

Units are eV, fs, angstrom and u. The proton is quantum, the other internal
coordinates follow the Ehrenfest force. No fitted decay rate or absorbing wall.
"""
import math

import numpy as np
from scipy import constants
from scipy.fft import dst
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal

HBAR = constants.hbar / constants.electron_volt * 1e15
U = constants.atomic_mass / constants.electron_volt * 1e10  # eV fs² / Å² per u
KB = constants.k / constants.electron_volt
EH = constants.physical_constants['Hartree energy in eV'][0]
MASS = {'H': 1.00782503223, 'D': 2.01410177812}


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
    weights = (derivative/omega)**2 / (mass*U)
    u = np.outer(times, omega)
    return np.cos(u) @ weights, times*.5*(np.sinc(u/(2*np.pi))**2 @ weights)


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
    g0 = CubicSpline(x, v0-v0.min())(z)
    g1 = CubicSpline(x, v1-v0.min())(z)
    # Vacuum Einstein A, nondegenerate singlet, weak-emission limit.
    gap = (g1-g0)/EH
    check(np.all(gap > 0), 'Interpolation crossed the ground state')
    a = 2*constants.alpha**3 * gap**2 * np.interp(z, x, osc) * EH/HBAR
    t = HBAR**2/(2*mass*U*dx**2)
    _, vec = eigh_tridiagonal(2*t+g0, np.full(grid-1,-t), select='i', select_range=(0,0))
    kinetic = 4*t*np.sin(np.pi*np.arange(1,grid+1)/(2*(grid+1)))**2
    edge = (z < x[0]+.05*(x[-1]-x[0])) | (z > x[-1]-.05*(x[-1]-x[0]))
    obs = np.column_stack((acceptor, (1-acceptor)*a, acceptor*a, z, edge))
    return dict(psi=vec[:,0], kinetic=kinetic, v=g1-g1.min(), w=w, obs=obs,
                f=np.zeros((grid,nm)) if closed else spline(z),
                derivative=spline(0, 1)*int(not closed), mass=mass)


def sample(omega, count, temperature, seed):
    if count == 0:
        return np.zeros((2, 1, len(omega)))
    # Factorized harmonic Wigner bath. The transferred particle starts in v=0.
    variance = HBAR/(2*omega)
    if temperature:
        variance /= np.tanh(HBAR*omega/(2*KB*temperature))
    q, p = np.random.default_rng(seed).normal(size=(count, 2, len(omega))).transpose(1,0,2)
    return q*np.sqrt(variance), p*np.sqrt(variance)*omega


def evolve(prepared, initial, dt, steps, stride, *, fuse=True):
    """Symmetric K/2, (V+coupling+bath), K/2. Batched replicas are independent."""
    psi0, k, v, w, f, obs = (prepared[key] for key in ('psi','kinetic','v','w','f','obs'))
    q, p = initial
    psi = np.tile(psi0.astype(complex), (len(q),1))
    kinetic_half = np.exp(-.5j*dt/HBAR*k)
    kinetic_full = kinetic_half**2
    co = np.cos(w*dt)
    si = np.sin(w*dt)/w
    down = .5*dt**2*np.sinc(w*dt/(2*np.pi))**2
    u = w*dt
    lag = np.where(np.abs(u)<1e-3, dt**3*(1/6-u**2/120+u**4/5040), (dt-si)/(w*w))
    ff = np.ascontiguousarray(f.T)
    scaled = -dt*v/HBAR
    generator = ff*(-1./HBAR)
    phase = np.empty_like(psi)
    traces = np.empty((1+steps//stride, len(q), obs.shape[1]))
    norm_drift = energy_drift = 0.

    def density(z):
        return z.real*z.real + z.imag*z.imag

    def kinetic(e):
        work = dst(psi, type=1, norm='ortho', overwrite_x=fuse)
        work *= e
        return dst(work, type=1, norm='ortho', overwrite_x=fuse)

    def measure(i):
        nonlocal energy_drift, norm_drift
        prob = density(psi)
        traces[i] = prob @ obs
        norm_drift = max(norm_drift, float(np.max(np.abs(prob.sum(axis=1)-1))))
        energy = (density(dst(psi, type=1, norm='ortho')) @ k + prob @ v
                  + ((prob @ f)*q+.5*(p*p+(w*q)**2)).sum(axis=1))
        if i:
            energy_drift = max(energy_drift, float(np.max(np.abs(energy-e0))))
        return energy

    e0 = measure(0)
    for i in range(steps):
        if not fuse or not i % stride:
            psi = kinetic(kinetic_half)
        # |psi|² is constant on this substep. Integrate each driven oscillator
        # AND its contribution to the proton phase analytically.
        force = density(psi) @ f
        area = q*si + p*down - force*lag
        q, p = q*co + p*si - force*down, p*co - q*(w*w*si) - force*si
        if fuse:
            angle = area @ generator
            angle += scaled
            np.cos(angle, out=phase.real)
            np.sin(angle, out=phase.imag)
            psi *= phase
        else:
            psi *= np.exp((-1j/HBAR)*(dt*v + area @ ff))
        record = (i+1) % stride == 0
        psi = kinetic(kinetic_half if record or not fuse else kinetic_full)
        if record:
            measure((i+1)//stride)
    return traces, norm_drift, energy_drift


def crossing(time, signal, level):
    signal = np.asarray(signal)
    hit = np.flatnonzero(signal >= level)
    if not len(hit) or hit[0] == 0:
        return None
    i = hit[0]
    return float(time[i-1]+(time[i]-time[i-1])*(level-signal[i-1])/(signal[i]-signal[i-1]))


def summarize(times, traces, norm, energy, prepared):
    from scipy.integrate import trapezoid
    population, enol, keto, mean_x, edge = traces.mean(axis=1).T
    check(np.isfinite(traces).all() and enol[0] > 0, 'Invalid propagation or dark initial enol')
    initial = population[0]
    check(initial < .5, 'Initial state is not localized on the donor side')
    scaled = (population-initial)/(1-initial)
    n = traces.shape[1]
    sem = traces[:,:,0].std(axis=1, ddof=1)/math.sqrt(n) if n > 1 else None
    gamma, window = kernel(prepared['w'], prepared['derivative'], prepared['mass'], times)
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


def propagate(data, label, q, *, closed=False, reference=False):
    m = prepare(data, MASS[label], q['grid'], closed)
    initial = sample(m['w'], q['replicas'], q['temperatureK'], q['seed'])
    opts = q['dtFs'], q['steps'], q['stride']
    batches, norm, energy = [], 0., 0.
    batch = 1 if reference else 32
    for i in range(0, len(initial[0]), batch):
        z, dn, de = evolve(m, tuple(a[i:i+batch] for a in initial), *opts, fuse=not reference)
        batches.append(z)
        norm, energy = max(norm, dn), max(energy, de)
    times = np.arange(1+q['steps']//q['stride'])*(q['dtFs']*q['stride'])
    return summarize(times, np.concatenate(batches, axis=1), norm, energy, m)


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
    out = {label:propagate(job['model'], label, q) for label in MASS}
    h, d = out['H'], out['D']
    out.update(converged=None, balanceError=max(h['normDrift'],d['normDrift']),
               transferTimeRatioDoverH=d['transfer63Fs']/h['transfer63Fs']
               if h['transfer63Fs'] and d['transfer63Fs'] else None,
               modelScope='Vertical excited-state cut, v=0, instantaneous Condon excitation, finite harmonic Ehrenfest bath',
               warnings=['Check grid, time, electronic surface, sampling and boundary convergence separately.',
                         'Finite-time acceptor population allows recrossing. No asymptotic quantum yield.',
                         'Weak spontaneous emission omits nonradiative channels and solvent.'])
    return out
