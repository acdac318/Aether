"""Fixed-endpoint Euclidean action on a coupled double-well model in Å, eV, u, fs."""
import time

import numpy as np
from scipy.fft import dst
from scipy.linalg import cholesky_banded, cho_solve_banded, solve_banded
from scipy.optimize import minimize


HBAR = 0.6582119569       # eV fs
U = 103.64269653          # u in eV fs² / Å²
DEUTERIUM = 2.014102      # neutral isotope mass in u


def check(condition, message):
    if not condition:
        raise ValueError(message)


def number(value, name, lo, hi, integer=False):
    check(type(value) in ((int,) if integer else (int, float)) and lo <= value <= hi,
          f'Expected {name} in [{lo}, {hi}]')
    return value


class Surface:
    """Dimensionless double wells x, with moving harmonic centers r(x)."""

    def __init__(self, coordinates, couplings):
        check(type(coordinates) is list and len(coordinates) >= 2, 'Supply at least two coordinates')
        self.labels = []
        transfer, modes = [], []
        common = {'label', 'startA', 'endA', 'massU', 'deuterate', 'group'}
        for i, c in enumerate(coordinates):
            check(type(c) is dict and {'label', 'startA', 'endA', 'massU'} <= set(c),
                  'Supply label, startA, endA and massU for each coordinate')
            for name in ('label', 'group'):
                if name in c:
                    check(type(c[name]) is str and 1 <= len(c[name].strip()) <= 64, 'Invalid label or group')
            check(c['label'] not in self.labels, 'Coordinate labels must be unique')
            self.labels.append(c['label'])
            number(c['massU'], 'massU', .1, 10000)
            for key in ('startA', 'endA'):
                number(c[key], key, -1000, 1000)
            check(type(c.get('deuterate', False)) is bool, 'deuterate must be boolean')
            if c.get('deuterate'):
                check(.99 <= c['massU'] <= 1.02, 'Only label H coordinates for deuteration')
            if 'barrierEV' in c:
                check(set(c) <= common | {'barrierEV'}, 'Unknown transfer field')
                number(c['barrierEV'], 'barrierEV', 1e-6, 100)
                check(abs(c['startA'] - c['endA']) >= .001, 'Transfer endpoints must differ')
                transfer.append(i)
            else:
                check(set(c) <= common | {'forceEVPerA2', 'shiftsA'}, 'Unknown mode field')
                number(c.get('forceEVPerA2'), 'forceEVPerA2', 1e-6, 1e4)
                modes.append(i)
        check(transfer, 'At least one transfer coordinate requires barrierEV')
        self.t, self.m = np.array(transfer, int), np.array(modes, int)
        self.start = np.array([c['startA'] for c in coordinates], float)
        self.end = np.array([c['endA'] for c in coordinates], float)
        self.center = (self.start + self.end) / 2
        span = (self.end - self.start) / 2
        self.scale = span[self.t]
        self.drift = span[self.m] / len(transfer)
        self.barrier = np.array([coordinates[i]['barrierEV'] for i in transfer], float)
        self.force = np.array([coordinates[i]['forceEVPerA2'] for i in modes], float)
        self.mass = np.array([c['massU'] for c in coordinates], float)
        self.deuterate = np.array([c.get('deuterate', False) for c in coordinates])
        self.groups = [c.get('group', c['label']) for c in coordinates]
        names = {self.labels[i]: k for k, i in enumerate(transfer)}
        self.shifts = np.zeros((len(transfer), len(modes)))
        for k, i in enumerate(modes):
            shifts = coordinates[i].get('shiftsA', {})
            check(type(shifts) is dict and shifts.keys() <= names.keys(), 'shiftsA must name transfer coordinates')
            for name, value in shifts.items():
                self.shifts[names[name], k] = number(value, 'shift', -100, 100)
        self.laplacian = np.zeros((len(transfer), len(transfer)))
        check(type(couplings) is list and len(couplings) <= len(transfer)*(len(transfer)-1)//2,
              'Invalid number of couplings')
        for pair in couplings:
            check(type(pair) is dict and set(pair) == {'a', 'b', 'strengthEV'} and
                  all(type(pair[k]) is str and pair[k] in names for k in ('a', 'b')),
                  'Specify a, b transfer labels and strengthEV for each coupling')
            a, b = names[pair['a']], names[pair['b']]
            check(a != b and not self.laplacian[a, b], 'Duplicate pair or self coupling')
            k = number(pair['strengthEV'], 'strengthEV', 1e-8, 100)
            self.laplacian[a, a] += k
            self.laplacian[b, b] += k
            self.laplacian[a, b] = self.laplacian[b, a] = -k

    def centers(self, x):
        return self.center[self.m] + x.sum(axis=-1, keepdims=True)*self.drift + (1-x*x) @ self.shifts

    def evaluate(self, q):
        """Return V and its analytic gradient for a batch of coordinate vectors."""
        x = (q[:, self.t] - self.center[self.t]) / self.scale
        pairs = x @ self.laplacian
        v = ((1-x*x)**2*self.barrier + .5*x*pairs).sum(axis=1)
        dx = 4*self.barrier*x*(x*x-1) + pairs
        grad = np.empty_like(q, dtype=float)
        if self.m.size:
            r = q[:, self.m] - self.centers(x)
            g = r*self.force
            v += .5*(r*g).sum(axis=1)
            grad[:, self.m] = g
            dx += 2*x*(g @ self.shifts.T) - (g*self.drift).sum(axis=1, keepdims=True)
        grad[:, self.t] = dx / self.scale
        return v, grad

    def hessian(self, q):
        """Single-point Hessian in eV/Å², including curvature of the mode centers."""
        return self.hessians(q[None,:])[0]

    def hessians(self, q):
        # Preserve the individual vector products. A single GEMM across
        # beads can change the last bits of the soft translation mode.
        x = np.ascontiguousarray((q[:, self.t] - self.center[self.t]) / self.scale)
        g = np.ascontiguousarray((q[:, self.m] - self.centers(x[:, None, :])[:, 0])*self.force)
        jac = (self.drift - 2*x[:, :, None]*self.shifts) / self.scale[:, None]
        shift = (2*self.shifts @ g[:, :, None])[:, :, 0]
        diagonal = (4*self.barrier*(3*x*x-1) + shift) / self.scale**2
        tt = self.laplacian / self.scale[:, None] / self.scale + (jac*self.force) @ jac.swapaxes(1,2)
        diag = np.arange(self.t.size)
        tt[:,diag,diag] += diagonal
        h = np.zeros((*q.shape, q.shape[1]))
        h[:,self.t[:,None],self.t] = tt
        cross = -jac*self.force
        h[:,self.t[:,None],self.m] = cross
        h[:,self.m[:,None],self.t] = cross.swapaxes(1,2)
        h[:,self.m,self.m] = self.force
        return h


def inputs(job):
    defaults = dict(durationFs=60., beadCounts=[33, 65, 129], couplings=[], maxIterations=600,
                    gradientToleranceEVPerA=1e-6, actionTolerance=0.01, cores=1,
                    maxSeconds=300, memoryMB=1024)
    check(type(job) is dict and job.get('kind') == 'instanton', 'Expected instanton')
    check(set(job) <= set(defaults) | {'kind', 'coordinates', 'initialPathA', 'seedOffsetsFs',
                                        'fluctuations','splittingLogTolerance','spectralCheck'},
          'Unknown instanton setting')
    j = {**defaults, **job}
    check(type(j.get('fluctuations',False)) is bool,'fluctuations must be boolean')
    if j.get('fluctuations'):
        number(j.setdefault('splittingLogTolerance',.01),'splittingLogTolerance',1.e-8,.1)
    else:
        check('splittingLogTolerance' not in j,'Enable fluctuations for splittingLogTolerance')
    for name, lo, hi in [('cores', 1, 64), ('memoryMB', 256, 65536), ('maxSeconds', 1, 2**53-1),
                         ('maxIterations', 1, 5000)]:
        number(j[name], name, lo, hi, True)
    duration = number(j['durationFs'], 'durationFs', .1, 1e4)
    number(j['gradientToleranceEVPerA'], 'gradientToleranceEVPerA', 1e-10, .01)
    number(j['actionTolerance'], 'actionTolerance', 1e-8, 1.)
    counts = j['beadCounts']
    check(type(counts) is list and 2 <= len(counts) <= 8, 'Supply 2–8 bead counts including both endpoints')
    for n in counts:
        number(n, 'bead count', 5, 1025, True)
    check(all(b-1 >= 1.5*(a-1) for a, b in zip(counts, counts[1:])),
          'Increase intervals by at least 1.5× at each refinement')
    check(type(j.get('coordinates')) is list, 'Specify coordinates')
    d = len(j['coordinates'])
    # Dense per-bead blocks, lower bands with factorization workspace, L-BFGS and result arrays.
    check((4*d + 128)*8*d*counts[-1] < j['memoryMB']*1024**2,
          'Reduce coordinates or bead count, or increase memoryMB')
    surface = Surface(j['coordinates'], j['couplings'])
    if 'spectralCheck' in j:
        check(type(j['spectralCheck']) is bool,'spectralCheck must be boolean')
    if j.get('spectralCheck'):
        check(j.get('fluctuations') and surface.t.size==surface.m.size==1 and surface.drift[0]==0,
              'The spectral check needs fluctuations, one transfer and one even spectator without drift')
    if j.get('fluctuations'):
        check(not np.any((surface.drift != 0.) & np.any(surface.shifts != 0.,axis=0)),
              'The symmetric splitting requires spectator modes with either drift or shifts, not both')
        # Independent transfers would have separate translation modes.
        # Connected positive springs guarantee just two zero-energy minima.
        connected = {0}
        for _ in surface.t:
            connected.update(np.flatnonzero(np.any(surface.laplacian[list(connected)]<0,axis=0)))
            if len(connected)==len(surface.t):
                break
        check(len(connected)==len(surface.t),'Connect transfer coordinates by positive couplings for a doublet')
    if 'initialPathA' in j:
        path = j['initialPathA']
        check(type(path) is list and 2 <= len(path) <= counts[0], 'Supply 2 to first bead count initialPathA rows')
        for row in path:
            check(type(row) is list and len(row) == d, 'Invalid initialPathA width')
            for value in row:
                number(value, 'initialPathA value', -1e4, 1e4)
        check(np.array_equal(path[0], surface.start) and np.array_equal(path[-1], surface.end),
              'initialPathA must include the specified endpoints')
    seeds = j.setdefault('seedOffsetsFs', [] if 'initialPathA' in j else [{}])
    check(type(seeds) is list and 1 <= len(seeds) + ('initialPathA' in j) <= 8, 'Supply 1–8 initial paths')
    for offsets in seeds:
        check(type(offsets) is dict and offsets.keys() <= {surface.labels[i] for i in surface.t},
              'seedOffsetsFs must map transfer labels to offsets')
        for offset in offsets.values():
            number(offset, 'offset', -.49*duration, .49*duration)
    return j, surface


def initial_paths(surface, masses, j):
    if 'initialPathA' in j:
        yield 'initialPathA', np.array(j['initialPathA'], float)
    times = np.linspace(-.5, .5, j['beadCounts'][0])[:, None]*j['durationFs']
    width = np.abs(surface.scale)*np.sqrt(masses[surface.t]/(2*surface.barrier))
    for i, offsets in enumerate(j['seedOffsetsFs']):
        centers = np.array([offsets.get(surface.labels[t], 0.) for t in surface.t])
        x = np.tanh((times - centers)/width)
        x = 2*(x-x[0])/(x[-1]-x[0])-1
        path = np.empty((len(times), masses.size))
        path[:, surface.t] = surface.center[surface.t] + surface.scale*x
        path[:, surface.m] = surface.centers(x)
        yield f'seedOffsetsFs[{i}]', path


def action(surface, path, masses, dt):
    """Trapezoidal S/ħ and interior derivative, scaled by ħ/dt to eV/Å."""
    v, g = surface.evaluate(path)
    increments = np.diff(path, axis=0)
    kinetic = .5*masses*(increments**2).sum(axis=0)/dt**2
    potential = v[1:-1].sum() + .5*(v[0]+v[-1])
    gradient = g[1:-1] - masses*np.diff(increments, axis=0)/dt**2
    return float((kinetic.sum()+potential)*dt/HBAR), gradient, kinetic*dt/HBAR, v


def _fill_bands(bands, surface, interior, weighted=None, deadline=None):
    """Write lower Hessian blocks in bounded batches for both factorizations."""
    d = interior.shape[1]
    row, col = np.tril_indices(d)
    batch = min(512, max(1, 65536//(d*d)))
    for i in range(0, len(interior), batch):
        if deadline is not None:
            check(time.perf_counter()<deadline,'Instanton deadline exceeded')
        h = surface.hessians(interior[i:i+batch])
        if weighted is not None:
            h *= weighted
        offsets = (i+np.arange(len(h)))[:,None]*d
        bands[row-col, offsets+col] = h[:,row,col]


def _hessian_bands(surface, path, masses, dt, shift=0.):
    """Block-tridiagonal interior Hessian in LAPACK lower band storage."""
    d = masses.size
    diagonal = 2*masses/dt**2 + shift
    bands = np.zeros((d+1, d*(len(path)-2)), order='F')
    _fill_bands(bands, surface, path[1:-1])
    bands[0].reshape(-1, d)[:] += diagonal
    bands[d, :-d].reshape(-1, d)[:] = -masses/dt**2
    return bands


def factor_hessian(surface, path, masses, dt, shift=0.):
    """Cholesky of the block-tridiagonal interior Hessian in lower band storage."""
    bands = _hessian_bands(surface, path, masses, dt, shift)
    return cholesky_banded(bands, lower=True, overwrite_ab=True)


def _continue_path(surface, masses, seed, initial, dt, tolerance, check_time):
    """Try local Newton steps only on refinement of a stationary coarser grid.

    Interpolation can make the near-zero translation mode slightly negative.
    Permit a pivoted band solve for the proposal only. The usual curvature
    test on the full, unconstrained interior is mandatory before acceptance.
    """
    q, state = seed, initial
    d = masses.size
    for steps in range(6):
        check_time()
        value, gradient, _, _ = state
        residual = np.max(np.abs(gradient))
        if residual <= min(1.e-10, .1*tolerance):
            try:
                factor_hessian(surface, q, masses, dt)
            except np.linalg.LinAlgError:
                factor_hessian(surface, q, masses, dt, shift=1.e-8)
            return q, state, steps
        if steps == 5:
            return
        lower = _hessian_bands(surface, q, masses, dt)
        try:
            factor = cholesky_banded(lower, lower=True)
            delta = cho_solve_banded((factor, True), gradient.ravel())
            del factor
        except np.linalg.LinAlgError:
            # Bound the extra general-band LU work arrays for wide paths.
            if d > 16:
                return
            bands = np.zeros((2*d+1, lower.shape[1]), order='F')
            bands[d:] = lower
            for i in range(1, d+1):
                bands[d-i, i:] = lower[i, :-i]
            delta = solve_banded((d, d), bands, gradient.ravel())
            del bands
        del lower
        if not np.isfinite(delta).all():
            return
        trial = q.copy()
        trial[1:-1] -= delta.reshape(gradient.shape)
        # Bound cumulative motion from the interpolant, including small wells.
        displacement = trial - seed
        if (np.max(np.abs(displacement)) > .02 or
                np.max(np.abs(displacement[:, surface.t]/surface.scale)) > .05):
            return
        proposed = action(surface, trial, masses, dt)
        if (not proposed[0] <= value + 1.e-13*max(1., value)
                or not np.max(np.abs(proposed[1])) < residual):
            return
        q, state = trial, proposed


def refine(surface, masses, path, n, j, deadline, *, continuation=False):
    """Minimize after diagonal scaling of the fixed-endpoint sine modes."""
    def check_time():
        check(time.perf_counter() < deadline, 'Instanton deadline exceeded')

    dt = j['durationFs']/(n-1)
    grid = np.linspace(0., 1., n)
    old = np.linspace(0., 1., len(path))
    seed = np.column_stack([np.interp(grid, old, column) for column in path.T])
    seed[0], seed[-1] = surface.start, surface.end
    initial = action(surface, seed, masses, dt)
    start_action = initial[0]
    if continuation and len(path) < n and masses.size <= 36 and j['maxIterations'] >= 32:
        try:
            fast = _continue_path(surface, masses, seed, initial, dt, j['gradientToleranceEVPerA'], check_time)
        except np.linalg.LinAlgError:
            fast = None
        if fast is not None:
            check_time()
            path, (value, gradient, kinetic, v), steps = fast
            residual = float(np.abs(gradient).max())
            check(np.isfinite(value) and np.isfinite(residual), 'Nonfinite path solution')
            info = dict(beads=n, dtFs=dt, initialActionOverHbar=start_action, actionOverHbar=value,
                        maxResidualEVPerA=residual, curvatureOK=True, optimizerMessage='Banded Newton continuation',
                        iterations=steps, newtonSteps=steps, stationary=True)
            return info, path, kinetic, v
    spring = 4*np.sin(.5*np.pi*np.arange(1, n-1)[:, None]/(n-1))**2 * masses/dt**2
    curvature = np.empty_like(masses)
    curvature[surface.t] = 4*surface.barrier/surface.scale**2
    curvature[surface.m] = surface.force
    scale = np.sqrt(HBAR / (dt*(spring+curvature)))

    def transform(values):
        return dst(values, type=1, axis=0, norm='ortho')

    def coordinates(z):
        q = seed.copy()
        q[1:-1] += transform(z.reshape(scale.shape)*scale)
        return q

    last_z = np.zeros(scale.size)
    last_path, last_state = seed, initial

    def objective(z):
        nonlocal last_z, last_path, last_state
        check_time()
        if last_path is not seed or not np.array_equal(z, last_z):
            last_z = z.copy()
            last_path = coordinates(z)
            last_state = action(surface, last_path, masses, dt)
        value, grad, _, _ = last_state
        return value, (transform(grad)*scale*(dt/HBAR)).ravel()

    opt = minimize(objective, np.zeros(scale.size), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=j['maxIterations'], ftol=1.e-15, gtol=1.e-11))
    if np.array_equal(opt.x, last_z):
        path = last_path
        value, gradient, kinetic, v = last_state
    else:
        path = coordinates(opt.x)
        value, gradient, kinetic, v = action(surface, path, masses, dt)
    # Relative function changes can stall before the physical force tolerance.
    # For a long path the translation mode is nearly flat. Small residuals
    # can therefore make an otherwise converged path appear weakly unstable.
    steps = 0
    for _ in range(3):
        check_time()
        try:
            factor = factor_hessian(surface, path, masses, dt)
            curvature_ok = True
        except np.linalg.LinAlgError:
            try:
                factor_hessian(surface, path, masses, dt, shift=1.e-8)
                curvature_ok = True
                break
            except np.linalg.LinAlgError:
                curvature_ok = False
            # Use damping ONLY to propose a corrective step. The acceptance
            # test above is repeated from scratch after every accepted step.
            if np.abs(gradient).max() > j['gradientToleranceEVPerA']:
                break
            try:
                factor = factor_hessian(surface, path, masses, dt, shift=1.e-5)
            except np.linalg.LinAlgError:
                break
        if ((curvature_ok and np.abs(gradient).max() <= j['gradientToleranceEVPerA']*.1) or steps == 2
                or opt.nit + steps >= j['maxIterations']):
            break
        trial = path.copy()
        trial[1:-1] -= cho_solve_banded((factor, True), gradient.ravel()).reshape(gradient.shape)
        next_value, residual, kin, potential = action(surface, trial, masses, dt)
        if next_value > value + 1.e-13*max(1., value) or np.abs(residual).max() >= np.abs(gradient).max():
            break
        path, value, gradient, kinetic, v = trial, next_value, residual, kin, potential
        steps += 1
    check_time()
    residual = float(np.abs(gradient).max())
    check(np.isfinite(value) and np.isfinite(residual), 'Nonfinite path solution')
    converged = residual <= j['gradientToleranceEVPerA'] and curvature_ok
    info = dict(beads=n, dtFs=dt, initialActionOverHbar=start_action, actionOverHbar=value,
                maxResidualEVPerA=residual, curvatureOK=curvature_ok, optimizerMessage=str(opt.message),
                iterations=int(opt.nit)+steps, newtonSteps=steps, stationary=converged)
    return info, path, kinetic, v


def progress(surface, path):
    t = surface.t
    return (path[:, t] - surface.start[t]) / (surface.end[t] - surface.start[t])


def synchronicity(surface, path, dt):
    p = progress(surface, path)
    crossings = {}
    recrossings = {}
    for index, values in zip(surface.t, p.T):
        label = surface.labels[index]
        i = int(np.flatnonzero(values >= .5)[0])
        crossings[label] = float((i-1 + (.5-values[i-1])/(values[i]-values[i-1]))*dt)
        recrossings[label] = int(np.count_nonzero(np.diff(values >= .5))) - 1
    times = list(crossings.values())
    return dict(firstHalfCrossingFs=crossings, recrossings=recrossings,
                spreadFs=max(times)-min(times) if len(times) > 1 else None,
                maxProgressSpread=float(np.ptp(p, axis=1).max()) if len(times) > 1 else None)


def _fluctuation_logdet(bands, tangent, scale):
    """Log determinant on the mass-weighted tangent complement.

    Use one principal minor C instead of dividing by a near-zero eigenvalue.
    In a basis with the pin first, H=[[a,b.T],[b,C]]. For a unit tangent
    (u,v), its quadratic form in adj(H) equals the restricted determinant.
    A second nearly null direction must never be silently removed.
    """
    tangent = tangent.ravel()
    tangent = tangent/np.linalg.norm(tangent)
    p = int(np.argmax(np.abs(tangent)))
    width = bands.shape[0]-1
    rhs = np.zeros((len(tangent),2))
    rhs[:,1] = tangent
    rhs[p,1] = 0.
    a = bands[0,p]
    for k in range(1,width+1):
        if p+k<len(tangent):
            rhs[p+k,0] = bands[k,p]
            bands[k,p] = 0.
        if p>=k:
            rhs[p-k,0] = bands[k,p-k]
            bands[k,p-k] = 0.
    bands[0,p] = 1.
    factor = cholesky_banded(bands,lower=True)
    sol = cho_solve_banded((factor,True),rhs)
    b,u = rhs.T
    y,z = sol.T
    schur = a-b@y
    norm2 = 1.+y@y
    projection = tangent[p]-u@y
    multiplier = projection**2 + schur*(u@z)
    if not multiplier>0:
        raise np.linalg.LinAlgError('Non-positive transverse fluctuation determinant')
    logdet = 2*np.log(factor[0]).sum()+np.log(multiplier)
    del factor
    # Interlacing bounds the second eigenvalue from below by min eig(C).
    # Reject a second soft mode or a poor separation from translation.
    floor = max(1.e-7*scale,20*abs(schur/norm2),128*np.finfo(float).eps*np.max(bands[0]))
    bands[0] -= floor
    bands[0,p] = 1.
    cholesky_banded(bands,lower=True,overwrite_ab=True)
    return (float(logdet),
            float(schur/norm2),float(projection**2/norm2),float(floor))


def _fluctuation(surface, masses, path, info, deadline):
    """One-loop single-path splitting for degenerate wells, no symmetry multiplier."""
    n,d = path.shape
    dt = info['dtFs']
    w = 1./np.sqrt(masses)
    weighted = np.outer(w,w)
    omega2 = np.linalg.eigvalsh(surface.hessian(surface.start)*weighted)
    check(omega2[0]>0.,'Endpoint curvature must be positive definite')
    spring = 4*np.sin(.5*np.pi*np.arange(1,n-1)/(n-1))**2/dt**2
    reference = np.log(spring[:,None]+omega2).sum()
    bands = np.zeros((d+1,d*(n-2)),order='F')
    _fill_bands(bands, surface, path[1:-1], weighted, deadline)
    bands[0] += 2./dt**2
    bands[d,:-d] = -1./dt**2
    tangent = (path[2:]-path[:-2])/w
    det,curvature,overlap,floor = _fluctuation_logdet(bands,tangent,omega2[0])
    action_value = info['actionOverHbar']
    log_pref = np.log(2*HBAR)+.5*(np.log(action_value/(2*np.pi))+reference-det)
    log_split = log_pref-action_value
    return dict(beads=n,durationFs=float(dt*(n-1)),actionOverHbar=action_value,
                logDetRatioFsMinus2=float(reference-det),logPrefactorEV=float(log_pref),
                logSplittingEV=float(log_split),translationCurvatureFsMinus2=curvature,
                translationOverlapSquared=overlap,secondCurvatureFloorFsMinus2=floor,
                isolated=bool(abs(curvature)<.001*omega2[0] and overlap>.999))


def _splitting(surface,masses,path,previous,best,j,deadline):
    """Cross-check bead count and independently reoptimize a shorter duration."""
    out = dict(converged=False,approximation='single-path, one-loop, ground doublet',checks=[])
    if not best['converged'] or any(best['synchronicity']['recrossings'].values()):
        return dict(out,reason='Resolve the action and remove recrossings before estimating a splitting')
    n = len(path)
    cut = max(1,round(.10*(n-1)))
    duration = (n-1-2*cut)*j['durationFs']/(n-1)
    shorter = dict(j,durationFs=duration)
    test,q,_,_ = refine(surface,masses,path[cut:-cut],n-2*cut,shorter,deadline)
    if not test['stationary'] or np.abs(np.diff(progress(surface,q),axis=0)).max()>.25:
        return dict(out,reason='Shorter-duration path is not resolved')
    if any(synchronicity(surface,q,test['dtFs'])['recrossings'].values()):
        return dict(out,reason='Shorter-duration path has recrossings')
    try:
        for p,info in [(previous,best['refinements'][-2]),(path,best['refinements'][-1]),(q,test)]:
            out['checks'].append(_fluctuation(surface,masses,p,info,deadline))
    except np.linalg.LinAlgError:
        return dict(out,reason='Additional soft or negative curvature in the constrained Hessian')
    if not all(s['isolated'] for s in out['checks']):
        return dict(out,reason='Translation is not an isolated near-zero mode. Increase duration and refine beads')
    coarse,fine,short = out['checks']
    change = abs(coarse['logSplittingEV']-fine['logSplittingEV'])
    duration_change = abs(short['logSplittingEV']-fine['logSplittingEV'])
    out.update(beadLogChange=change,durationLogChange=duration_change)
    if max(change,duration_change)>j['splittingLogTolerance']:
        return dict(out,reason='Log splitting is sensitive to bead count or duration')
    log_ev = fine['logSplittingEV']
    log_hz = log_ev-np.log(2*np.pi*HBAR*1.e-15)
    def finite(x):
        return float(np.exp(x)) if -744<x<709 else None
    return dict(out,converged=True,prefactorEV=finite(fine['logPrefactorEV']),
                splittingEV=finite(log_ev),splittingHz=finite(log_hz),
                log10SplittingHz=float(log_hz/np.log(10.)))


def solve(surface, masses_u, j, deadline):
    masses = masses_u*U
    attempts = []
    for name, path in initial_paths(surface, masses, j):
        refinements = []
        for n in j['beadCounts']:
            previous = path
            info, path, kinetic, v = refine(surface, masses, path, n, j, deadline,
                continuation=bool(refinements and refinements[-1]['stationary']
                                  and refinements[-1]['maxProgressStep'] <= .25))
            info['maxProgressStep'] = float(np.abs(np.diff(progress(surface, path), axis=0)).max())
            if refinements:
                info['actionChange'] = abs(info['actionOverHbar']-refinements[-1]['actionOverHbar'])
            refinements.append(info)
        stable = (info['actionChange'] <= j['actionTolerance'] and info['maxProgressStep'] <= .25
                  and all(r['stationary'] for r in refinements[-2:]))
        attempt = dict(seed=name, refinements=refinements, actionOverHbar=info['actionOverHbar'],
                       converged=stable, synchronicity=synchronicity(surface, path, info['dtFs']))
        attempts.append((attempt, path, kinetic, v, previous if j.get('fluctuations') else None))
    best, path, kinetic, v, previous = min(attempts, key=lambda a: (not a[0]['converged'], a[0]['actionOverHbar']))
    lower_unresolved = any(a['actionOverHbar'] < best['actionOverHbar']-j['actionTolerance']
                           for a, *_ in attempts)
    contributions = []
    grouped = {}
    for i, label in enumerate(surface.labels):
        share = float(kinetic[i]/kinetic.sum())
        contributions.append(dict(label=label, group=surface.groups[i], kineticFraction=share,
                                  kineticActionOverHbar=float(kinetic[i]),
                                  rangeA=float(np.ptp(path[:, i]))))
        grouped[surface.groups[i]] = grouped.get(surface.groups[i], 0.) + share
    result = dict(best, converged=best['converged'] and not lower_unresolved, lowerUnresolved=lower_unresolved,
                massesU=masses_u.tolist(), pathA=path.tolist(), potentialEV=v.tolist(),
                sampledPathBarrierEV=float(v.max()-v[0]), kineticActionOverHbar=float(kinetic.sum()),
                potentialActionOverHbar=float(best['actionOverHbar']-kinetic.sum()),
                contributions=contributions, groupKineticFractions=grouped,
                attempts=[a[0] for a in attempts])
    if j.get('fluctuations'):
        result['fluctuations'] = _splitting(surface,masses,path,previous,result,j,deadline)
    return result


def calculate(job):
    start = time.perf_counter()
    j, surface = inputs(job)
    deadline = start + j['maxSeconds']
    results = {'H': solve(surface, surface.mass, j, deadline)}
    if surface.deuterate.any():
        masses_d = np.where(surface.deuterate, DEUTERIUM, surface.mass)
        results['D'] = solve(surface, masses_d, j, deadline)
    warnings = [
        'Finite imaginary-time, fixed-endpoint model. Check duration, starting paths and surface fidelity separately.',
        'S/ħ controls the exponential only. No fluctuation prefactor, absolute splitting, thermal rate or KIE is computed.',
        'The sampled barrier is the highest bead potential above the start, not a transition-state search.'
    ]
    converged = all(r['converged'] for r in results.values())
    scope = 'stationarity, local curvature and final bead refinement only'
    if j.get('fluctuations'):
        warnings[1] = ('Single-path semiclassical splitting for symmetric model wells. '
                       'No equivalent-path multiplicity, electronic PES, thermal rate or KIE is inferred.')
        scope = 'stationarity, local curvature, bead count, translation mode and local duration sensitivity'
        for isotope,r in results.items():
            if not r['fluctuations']['converged']:
                converged = False
                warnings.append(isotope+' splitting unresolved. '+r['fluctuations']['reason'])
            if r['actionOverHbar']<5.:
                warnings.append(isotope+' action is small. Semiclassical accuracy may be poor.')
    if j.get('spectralCheck'):
        for isotope,r in results.items():
            ref = spectral_doublet(surface,r['massesU'],deadline)
            r['spectralCheck'] = ref
            approximate = r['fluctuations'].get('splittingEV')
            if not ref['converged']:
                converged = False
                warnings.append(isotope+' unresolved doublet. Check basis, parity ordering and numerical precision.')
            elif approximate is not None:
                ref['relativeInstantonError'] = approximate/ref['splittingEV']-1
        scope += ', independent product-basis convergence for the same 2D potential'
        warnings.append('The spectral reference tests the semiclassical approximation on the supplied model only.')
    log_ratio = None
    if 'D' in results and converged:
        log_ratio = results['D']['actionOverHbar']-results['H']['actionOverHbar']
        if log_ratio < -j['actionTolerance']:
            warnings.append('Deuteration lowered the optimized action. Compare additional seeds and finer grids.')
            converged = False
            log_ratio = None
    if not converged:
        warnings.append('Numerical convergence unresolved. Check residuals, curvature, progress steps and refinement changes.')
    rows, curves = [], []
    for isotope, r in results.items():
        if any(r['synchronicity']['recrossings'].values()):
            warnings.append(f'{isotope} crosses a midpoint repeatedly. First crossings alone can be misleading.')
        for grid in r['refinements']:
            rows.append([isotope, grid['beads'], grid['actionOverHbar'], grid.get('actionChange'),
                         grid['maxResidualEVPerA'], grid['curvatureOK']])
        curves.append(dict(label=isotope, values=r['potentialEV']))
    times = np.linspace(0., j['durationFs'], j['beadCounts'][-1]).tolist()
    check(time.perf_counter() < deadline, 'Instanton deadline exceeded')
    return dict(kind='instanton', format='aether.instanton.v1', settings=j, engine='Aether · Euclidean path',
                summary=f"Fixed endpoints · {len(surface.labels)} coordinates · {j['durationFs']:g} fs",
                labels=surface.labels, imaginaryTimeFs=times, logAmplitudeRatioHD=log_ratio, **results,
                converged=converged, convergenceScope=scope,
                physicalConvergence='unresolved', warnings=warnings,
                table=dict(columns=['Isotope', 'Beads', 'S/ħ', '|ΔS|/ħ', 'Residual (eV/Å)', 'Curvature OK'], rows=rows),
                chart=dict(x=times, xLabel='Imaginary time (fs)', yLabel='Potential (eV)', series=curves),
                elapsedSeconds=time.perf_counter()-start)


def _doublet_terms(surface, masses_u, nx, ny):
    """Exact oscillator diagonals. Keep the excursion through levels nx and nx+1."""
    a = abs(float(surface.scale[0]))
    B = float(surface.barrier[0])
    b = float(surface.shifts[0,0])
    k = float(surface.force[0])
    m = masses_u[surface.t[0]]*U
    M = masses_u[surface.m[0]]*U
    omega = np.sqrt(2*B/(m*a*a))
    nu = np.sqrt(k/M)
    # x changes n by one, f = 1 - x² by zero or two. Square f before
    # projection, including the upper edge contribution to the diagonal.
    i = np.arange(nx)
    q = np.sqrt(np.arange(1,nx+2))*np.sqrt(HBAR/(2*m*omega))/a
    x2 = q[:nx]**2
    x2[1:] += q[:nx-1]**2
    f0 = 1.-x2
    f2 = -q[:-1]*q[1:]
    square = f0*f0 + f2*f2
    square[2:] += f2[:-2]**2
    c = B+.5*k*b*b
    t = .5*m*omega**2*a**2
    h0 = HBAR*omega*(i+.5) - t*x2 + c*square
    h2 = t*f2[:-2] + c*f2[:-2]*(f0[:-2]+f0[2:])
    h4 = c*f2[:-4]*f2[2:-2]
    hy = HBAR*nu*(np.arange(ny)+.5)
    coupling = -k*b*np.sqrt(np.arange(1,ny))*np.sqrt(HBAR/(2*M*nu))
    return h0,h2,h4,f0,f2,hy,coupling,(HBAR*omega,B,b*np.sqrt(.5*k))


def _doublet_band(terms,nx,ny,parity):
    """Symmetric lower bands in transfer-major, spectator-minor order."""
    h0,h2,h4,f0,f2,hy,coupling,_ = terms
    n = nx//2
    p = slice(parity,nx,2)
    bands = np.zeros((2*ny+1,n*ny),order='F')
    bands[0].reshape(n,ny)[:] = h0[p,None]+hy[None,:ny]
    bands[ny].reshape(n,ny)[:-1] = h2[p][:n-1,None]
    bands[2*ny].reshape(n,ny)[:-2] = h4[p][:n-2,None]
    y = coupling[None,:ny-1]
    bands[1].reshape(n,ny)[:,:-1] = f0[p,None]*y
    cross = f2[p][:n-1,None]*y
    bands[ny+1].reshape(n,ny)[:-1,:-1] = cross
    bands[ny-1].reshape(n,ny)[:-1,1:] = cross
    return bands


def _doublet_energy(terms,parity,psi):
    """Rayleigh quotient as positive squares, before taking a small parity gap."""
    _,_,_,f0,f2,hy,_,(hw,B,shift) = terms
    n,ny = psi.shape
    p = slice(parity,2*n,2)
    levels = np.arange(parity,2*n,2)
    # Transfer momentum in the opposite parity basis. Include the
    # oscillator level above the truncated expansion in both squares.
    momentum = np.zeros((n+1,ny))
    momentum[:-1] = np.sqrt(levels)[:,None]*psi
    momentum[1:] -= np.sqrt(levels+1)[:,None]*psi
    f = np.zeros_like(momentum)
    f[:-1] = f0[p,None]*psi
    f[1:] += f2[p,None]*psi
    f[:n-1] += f2[p][:-1,None]*psi[1:]
    # Complete the displaced harmonic oscillator with its lowering
    # operator. Only its zero-point term is independent of the state.
    lowering = -shift*f
    lowering[:-1,:-1] += np.sqrt(2*hy[0]*np.arange(1,ny))*psi[:,1:]
    return hy[0]+(.25*hw*np.sum(momentum**2)+B*np.sum(f**2)
                  +np.sum(lowering**2))/np.sum(psi**2)


def _doublet_roots(terms,nx,ny,parity):
    from scipy.linalg.blas import dsbmv
    h0,h2,h4,_,_,hy,coupling,_ = terms
    if not coupling[0]:
        # Separable tensor sum. The second level may be a spectator
        # excitation, even below the odd transfer ground state.
        from scipy.linalg import eig_banded
        n = nx//2
        p = slice(parity,nx,2)
        bands = np.zeros((3,n),order='F')
        bands[0] = h0[p]
        bands[1,:-1] = h2[p][:n-1]
        bands[2,:-2] = h4[p][:n-2]
        val,vec = eig_banded(bands,lower=True,select='i',select_range=(0,1))
        # The coupled-coordinate residual reduces exactly to that of
        # the transfer root when the spectator is an oscillator eigenstate.
        energies = np.array([_doublet_energy(terms,parity,v[:,None]) for v in vec.T])
        val = energies-hy[0]
        modes = (0,1)
        if val[0]+hy[1] < energies[1]:
            energies[1] = val[0]+hy[1]
            modes = (0,0)
        residual = max(np.linalg.norm(dsbmv(2,1.,bands,vec[:,i],lower=1)-vec[:,i]*val[i])
                       for i in modes)
        return energies,float(residual)
    from scipy.sparse.linalg import LinearOperator,eigsh
    bands = _doublet_band(terms,nx,ny,parity)
    n = bands.shape[1]
    sigma = -1.e-7
    shifted = bands.copy(order='F')
    shifted[0] -= sigma
    fac = cholesky_banded(shifted,lower=True,overwrite_ab=True,check_finite=False)
    op = LinearOperator((n,n),dtype=float,
                        matvec=lambda x: dsbmv(2*ny,1.,bands,x,lower=1))
    from scipy.linalg.lapack import dpbtrs
    def invert(x):
        solved,info = dpbtrs(fac,x.reshape(n,1),lower=1)
        if info:
            raise np.linalg.LinAlgError('Banded oscillator solve failed')
        return solved[:,0]
    inv = LinearOperator((n,n),dtype=float,matvec=invert)
    val,vec = eigsh(op,k=2,sigma=sigma,which='LM',OPinv=inv,tol=1e-13,
                    v0=np.random.default_rng(48).normal(size=n))
    val = np.array([_doublet_energy(terms,parity,v.reshape(nx//2,ny)) for v in vec.T])
    residual = max(np.linalg.norm(dsbmv(len(bands)-1,1.,bands,v,lower=1)-v*e)
                   for e,v in zip(val,vec.T))
    return val,float(residual)


def spectral_doublet(surface, masses_u, deadline):
    """Independent parity-resolved Galerkin check for the two-coordinate model."""
    terms = _doublet_terms(surface,masses_u,80,20)
    records = []
    for nx,ny in ((32,8),(48,12),(64,16),(80,20)):
        roots, residuals = [], []
        for parity in (0,1):
            check(time.perf_counter()<deadline,'Spectral reference deadline exceeded')
            val,residual = _doublet_roots(terms,nx,ny,parity)
            residuals.append(residual)
            roots.append(val)
        split = float(roots[1][0]-roots[0][0])
        records.append(dict(basis=[nx,ny],evenEV=float(roots[0][0]),oddEV=float(roots[1][0]),
                            nextEV=float(min(roots[0][1],roots[1][1])),
                            splittingEV=split,residualEV=max(residuals)))
    end = records[-1]
    change = max(abs(end['splittingEV']-row['splittingEV']) for row in records[-3:-1])
    gap = end['splittingEV']
    # A small difference of poorly resolved eigenvalues cannot certify a doublet.
    ok = (gap>0 and end['nextEV']>end['oddEV'] and change<gap*1e-4 and
          max(row['residualEV'] for row in records[-3:])<gap*1e-6 and
          max(abs(end[k]-records[-2][k]) for k in ('evenEV','oddEV'))<gap*1e-4)
    return dict(method='2D parity-resolved oscillator basis', refinements=records,
                converged=ok, splittingEV=gap if ok else None, lastThreeSpreadEV=change)
