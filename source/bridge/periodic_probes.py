"""Local periodic probes. Lattice vectors are rows, Cartesian positions in Å.

No change to the primary band or periodic NEO job validators. Numerical
differentiation remains an explicit request. Only trusted Python callbacks
are callable; no strings are evaluated or opened as user-supplied paths.
"""
from copy import deepcopy
from functools import lru_cache
import hashlib
import json
import math
from pathlib import Path
import re
import runpy
import time

import numpy as np

BOHR_A = 0.529177210903
HA_EV = 27.211386245981
HA_A3_GPA = HA_EV * 160.2176634


def _check(ok, reason):
    if not ok:
        raise ValueError(reason)


@lru_cache(None)
def _local(module):
    return runpy.run_path(str(Path(__file__).with_name(module + '.py')))


def _array(a, shape):
    x = np.asarray(a)
    _check(x.shape == shape and x.dtype.kind in 'iuf' and np.isfinite(x).all(),
           f'Expected a finite real array of shape {shape}')
    return x.astype(float, copy=False)


def _positive(x):
    return isinstance(x, (float, int, np.floating, np.integer)) and not isinstance(x, bool) and 0 < x < math.inf


def axis_profile(density, axis, bounds_A, *, origin_A=(0., 0., 0.), intervals=128,
                 derivatives=None):
    """Line cut through a 3D density in Å⁻³. Refine sign-changing stationary points.

    density(points_A) evaluates an (n,3) array. Optional derivatives(points_A,
    unit_axis) returns the two directional derivatives in Å⁻⁴ and Å⁻⁵.
    Endpoints are excluded from the list of interior extrema.
    """
    from scipy.optimize import brentq
    v = _array(axis, (3,))
    norm = np.linalg.norm(v)
    _check(_positive(norm), 'Nonzero finite axis required')
    v = v / norm
    p = _array(origin_A, (3,))
    lo, hi = _array(bounds_A, (2,))
    _check(hi > lo and type(intervals) is int and 8 <= intervals <= 65536,
           'Use increasing axis bounds and 8–65536 intervals')
    step = (hi - lo) / intervals
    _check(_positive(step) and step > 16*np.spacing(max(abs(lo),abs(hi))),
           'Axis spacing is not numerically resolved')
    def values(r):
        y = _array(density(r), (len(r),))
        _check(np.min(y) >= 0, 'Density must be nonnegative')
        return y
    def jet(r):
        if derivatives is not None:
            a, b = derivatives(r, v)
            return _array(a, (len(r),)), _array(b, (len(r),))
        h = step/4
        a,b,c,d,e = (values(r + i*h*v) for i in (-2,-1,0,1,2))
        return (a-8*b+8*d-e)/(12*h), (-a+16*b-30*c+16*d-e)/(12*h*h)
    t = np.linspace(lo, hi, intervals+1)
    pts = p + t[:,None]*v
    y = values(pts)
    g, k = jet(pts)
    _check(np.isfinite(g).all() and np.isfinite(k).all(), 'Nonfinite derivatives')
    extrema = []
    for i in range(intervals):
        if i and g[i] == 0 and np.sign(g[i-1]) * np.sign(g[i+1]) == -1:
            x = t[i]
        elif np.sign(g[i]) * np.sign(g[i+1]) == -1:
            x = brentq(lambda u: jet((p + u*v)[None,:])[0][0], t[i], t[i+1])
        else:
            continue
        r = (p + x*v)[None,:]
        curv = jet(r)[1][0]
        extrema.append(dict(offsetA=float(x), pointA=r[0].tolist(), densityA3Inv=float(values(r)[0]),
                            curvatureA5Inv=float(curv), kind='maximum' if g[i-1 if g[i]==0 else i]>0 else 'minimum'))
    return dict(axis=v.tolist(), originA=p.tolist(), offsetA=t.tolist(), densityA3Inv=y.tolist(),
                derivativeA4Inv=g.tolist(), curvatureA5Inv=k.tolist(), spacingA=float(step),
                derivativeSource='provided' if derivatives is not None else 'five-point',
                extrema=extrema)


def nuclear_profile(result, isotope, atom, axis, bounds_A, *, intervals=128, offset_A=(0.,0.,0.)):
    """Density relative to a one-based atom, for the localized orbital on that site."""
    _check(result.get('converged') is True and isotope in ('H','D') and type(atom) is int and atom>0,
           'Choose a converged periodic NEO result, H or D, and one-based atom')
    sites = [site for site in result[isotope]['sites'] if site['atom']==atom]
    _check(len(sites)==1, 'Expected exactly one matching quantum site')
    p = result['settings']
    _check(not p.get('translationRepeat'), 'Use the original unfolded geometry')
    exp = np.asarray(p['exponents'],float)
    if p.get('angular'):
        basis = _local('angular_nuclei')['Angular']({'s':p['exponents'],**p['angular']})
        c = _array(sites[0]['coefficients'], (basis.nao,))
        norm = c @ basis.s @ c
        def jet(r,v):
            ao = basis.mol.eval_gto('GTOval_sph_deriv2', r/BOHR_A) @ c
            g = v @ ao[1:4]
            xx,xy,xz,yy,yz,zz = ao[4:10]
            x,y,z = v
            k = x*x*xx + y*y*yy + z*z*zz + 2*(x*y*xy+x*z*xz+y*z*yz)
            return 2*ao[0]*g/BOHR_A**4, 2*(g*g+ao[0]*k)/BOHR_A**5
        def rho(r):
            return (basis.eval(r/BOHR_A) @ c)**2/BOHR_A**3
    else:
        c = _array(sites[0]['coefficients'], exp.shape)
        _check(exp.ndim==1 and 0 < len(exp) <= 28 and np.all(exp>0) and np.isfinite(exp).all(),
               'Invalid radial basis')
        overlap = (2*np.sqrt(exp[:,None]*exp)/(exp[:,None]+exp))**1.5
        norm = c @ overlap @ c
        a = exp/BOHR_A**2
        b = c*(2*a/np.pi)**.75
        def primitives(r):
            return np.exp(-np.sum(r*r,axis=1)[:,None]*a)*b
        def jet(r,v):
            w = primitives(r)
            fac = -2*(r@v)[:,None]*a
            f, g, k = w.sum(1), (fac*w).sum(1), ((fac*fac-2*a)*w).sum(1)
            return 2*f*g, 2*(g*g+f*k)
        def rho(r):
            return primitives(r).sum(1)**2
    _check(abs(norm-1)<1.e-8, 'Nuclear coefficients are not normalized')
    line = axis_profile(rho, axis, bounds_A, origin_A=offset_A, intervals=intervals, derivatives=jet)
    return dict(line, atom=atom, isotope=isotope, normalization=float(norm), frame='site-relative')


def metallic_dos(result, state, energies_eV, sigma_eV):
    """Gaussian DOS per cell, including both spins; input is the unfolded mesh."""
    _check(result.get('converged') and result.get('occupationModel')=='fermi-dirac' and _positive(sigma_eV),
           'Require a converged finite-width result and a positive DOS width in eV')
    e = np.asarray(energies_eV)
    _check(e.ndim==1 and 2<=len(e)<=1000000 and e.dtype.kind in 'iuf' and np.isfinite(e).all()
           and np.all(e[1:]>e[:-1]), 'Supply increasing eV samples')
    n = math.prod(result['mesh'])
    if state=='electronic' and 'energiesEV' in result:
        s = result
        points = [dict(energiesEV=e,occupations=o,representativeIndex=i)
                  for i,(e,o) in enumerate(zip(result['energiesEV'],result['occupations']))]
    else:
        s = result[state]
        points = s['points']
    _check(n==len(points)>0, 'Full mesh required')
    w = _array(result['kWeights'], (len(result['kWeights']),))
    indices = [r['representativeIndex'] for r in points]
    _check(all(type(i) is int and 0<=i<len(w) for i in indices)
           and np.allclose(np.bincount(indices,minlength=len(w))/n,w,rtol=0,atol=1.e-12),
           'Inconsistent time-reversal weights')
    rank = len(points[0]['energiesEV'])
    pop = 0.
    dos = np.zeros(len(e))
    occupied = dos.copy()
    for r in points:
        values = _array(r['energiesEV'], (rank,))
        occ = _array(r['occupations'], (rank,))
        _check(np.all((occ>=0)&(occ<=2)), 'Invalid occupation')
        pop += float(occ.sum())/n
        for x,f in zip(values,occ):
            peak = np.exp(-.5*((e-x)/sigma_eV)**2)/(math.sqrt(2*math.pi)*sigma_eV*n)
            dos += 2*peak
            occupied += f*peak
    _check(abs(pop-result['electronCount'])<1.e-8, 'Occupation does not close')
    return dict(energyEV=e.tolist(), statesPerEVCell=dos.tolist(), occupiedPerEVCell=occupied.tolist(),
                integratedAllStates=2*rank, integratedAllElectrons=pop, chemicalPotentialEV=s['chemicalPotentialHa']*HA_EV,
                gaussianSigmaEV=float(sigma_eV), spinMultiplicity=2, fullKPoints=n)


def _move(job, delta=None, deformation=None):
    q = deepcopy(job)
    b = q['bands'] if q.get('kind')=='periodicNEO' else q
    xyz = np.array([[a[c] for c in 'xyz'] for a in b['atoms']],float)
    if deformation is not None:
        xyz = xyz @ deformation
        b['cell'] = (np.asarray(b['cell']) @ deformation).tolist()
    if delta is not None:
        xyz += delta
    for a, row in zip(b['atoms'], xyz.tolist()):
        a.update(zip('xyz', row))
    return q


class _Stencil:
    """Guard resource limits and collect the trace of completed finite differences."""
    def __init__(self, job, solver, states, max_seconds, max_solves):
        self.start = time.perf_counter()
        self.job = deepcopy(job)
        self.neo = self.job.get('kind')=='periodicNEO'
        self.bands = self.job['bands'] if self.neo else self.job
        self.states = tuple(states)
        _check(self.states and len(set(self.states))==len(self.states) and
               all(isinstance(k,str) and k for k in self.states), 'Specify distinct state names')
        self.key = 'freeEnergyHa' if 'smearingHa' in self.job else 'energyHa'
        self.lattice = _array(self.bands['cell'], (3,3))
        self.volume = float(np.linalg.det(self.lattice))
        _check(_positive(self.volume), 'Use a right-handed cell')
        _check(not (job.get('gradient') or job.get('optimization') or job.get('translationRepeat')
                    or job.get('symmetry','time-reversal')!='time-reversal' or job.get('experimentalFFT')),
               'Use physical single points without folding, symmetry constraints or experimental FFT')
        _check(_positive(max_seconds) and type(max_solves) is int and 1<=max_solves<=100000,
               'Set positive max_seconds and max_solves (at most 100000)')
        self.limit = max_solves
        self.deadline = self.start + max_seconds
        if solver is None:
            _check(self.neo, 'Pass a trusted local solver for other cell types')
            solver = _local('periodic_neo')['calculate']
        self.solver = solver
        self.trace = []
        self.mesh = None
        self.sampling = None
        self.current = None

    def evaluate(self, label, delta=None, deformation=None):
        self.current = label
        _check(len(self.trace)<self.limit, 'max_solves exhausted')
        remaining = self.deadline-time.perf_counter()
        if remaining<=0:
            raise TimeoutError('Shared stencil deadline reached')
        q = _move(self.job, delta, deformation)
        if self.neo or 'maxSeconds' in q:
            q['maxSeconds'] = min(q.get('maxSeconds',720),math.ceil(remaining))
        t = time.perf_counter()
        r = self.solver(q)
        info = dict(probe=label,seconds=time.perf_counter()-t)
        _check(r.get('converged') is True, f'Unconverged probe {label}')
        if self.neo or 'fftMesh' in r:
            grid = tuple(r['fftMesh'])
            if self.sampling is None:
                self.sampling = tuple(self.bands.get('mesh',r['mesh']))
            _check(len(grid)==3 and tuple(r['mesh'])==self.sampling,
                   'Different electronic mesh between probes')
            if self.mesh is None:
                self.mesh = grid
                if self.neo:
                    self.job['fftMesh'] = list(grid)
            _check(self.mesh==grid,'FFT grid changed. Select a common sufficiently large mesh')
            info.update(fftMesh=list(grid),mesh=r['mesh'])
        if self.neo or 'occupationModel' in r:
            _check((r.get('occupationModel')=='fermi-dirac') == (self.key=='freeEnergyHa'),
                   'Specify the same electronic smearing in the input and solver')
        values = []
        for k in self.states:
            state = r if not self.neo and k=='electronic' else r[k]
            val = state[self.key]
            if self.neo and self.key=='freeEnergyHa':
                _check(abs(state['electrons']-r['electronCount'])<=.002
                       and abs(state['occupationElectrons']-r['electronCount'])<1.e-8
                       and abs(val-(state['energyHa']-self.job['smearingHa']*state['entropyKb']))<1.e-10,
                       'Check occupations, charge and entropy in free-energy probe')
            values.append(float(val))
        _check(np.isfinite(values).all(),'Nonfinite surface value')
        info[self.key] = dict(zip(self.states, values))
        info['cycles'] = {k:len(r[k]['trace']) for k in self.states if k in r and 'trace' in r[k]}
        self.trace.append(info)
        if time.perf_counter()>self.deadline:
            raise TimeoutError('Solver overran shared deadline')
        return np.asarray(values)

    def report(self):
        return dict(surface=self.key, states=list(self.states), probes=self.trace, geometrySolves=len(self.trace),
                    elapsedSeconds=time.perf_counter()-self.start, physicalConvergence='unresolved')


def derivatives(job, *, displacements=(), strains=(), states=('clamped','H','D'), solver=None,
                step_A=.002, strain_step=.001, max_seconds=600, max_solves=256, partial=False):
    """Two-step directional forces and tensile stresses at fixed fractional sites.

    Supply arrays of shape (nprobe,natom,3) and/or (nprobe,3,3) or 'all'.
    Directions are not renormalized. Name a crystal solver's top-level energy
    state 'electronic'. The default solver is Aether periodic NEO.
    """
    z = _Stencil(job,solver,states,max_seconds,max_solves)
    n = len(z.bands['atoms'])
    _check(_positive(step_A) and _positive(strain_step) and strain_step<=.02, 'Invalid step')
    full = isinstance(displacements,str) and displacements=='all'
    allstress = isinstance(strains,str) and strains=='all'
    nd, ns = 3*n if full else len(displacements), 6 if allstress else len(strains)
    _check(0<nd+ns and 1+4*(nd+ns)<=max_solves, 'Empty or over-budget derivative stencil')
    def probes():
        for j in range(nd):
            if full:
                a = np.zeros((n,3))
                a.flat[j] = 1.
            else:
                a = _array(displacements[j], (n,3))
            _check(np.any(a),'Empty displacement')
            yield 'force', j, a, step_A
        for j in range(ns):
            if allstress:
                a = np.zeros((3,3))
                u,v = [(0,0),(1,1),(2,2),(1,2),(0,2),(0,1)][j]
                a[u,v] += .5
                a[v,u] += .5
            else:
                a = _array(strains[j], (3,3))
            _check(np.array_equal(a,a.T) and 0 < np.linalg.norm(a)*strain_step<.1,
                   'Use small symmetric strain directions')
            yield 'stress', j, a, strain_step
    for _ in probes():  # reject invalid directions before paying for SCF
        pass
    out = dict(force=[], stress=[])
    try:
        z.evaluate('center')
        for kind, index, direction, h in probes():
            estimates = []
            for step in (h,h/2):
                pair = []
                for sign in (-1,1):
                    shift = sign*step*direction
                    opts = dict(delta=shift) if kind=='force' else dict(deformation=np.eye(3)+shift)
                    pair.append(z.evaluate((kind,index,sign,step), **opts))
                prefactor = -1 if kind=='force' else HA_A3_GPA/z.volume
                estimates.append(prefactor*(pair[1]-pair[0])/(2*step))
            a,b = estimates
            out[kind].append(dict(direction=None if kind=='force' and full else direction.tolist(),
                                  step=h, unit='Ha/angstrom' if kind=='force' else 'GPa',
                                  coarse=dict(zip(z.states,a.tolist())),fine=dict(zip(z.states,b.tolist())),
                                  spread=dict(zip(z.states,abs(b-a).tolist()))))
    except (TimeoutError, ValueError, RuntimeError, ArithmeticError) as e:
        if not partial:
            raise
        return dict(z.report(), **out, complete=False, failedProbe=z.current, error=str(e))
    if full:
        forces = {k:np.array([p['fine'][k] for p in out['force']]).reshape(-1,3) for k in z.states}
        out['forcesHaPerA'] = {k:f.tolist() for k,f in forces.items()}
        out['forceSumHaPerA'] = {k:f.sum(axis=0).tolist() for k,f in forces.items()}
    if allstress:
        out['stressOrder'] = ['xx','yy','zz','yz','xz','xy']
        out['pressureGPa'] = {k:-sum(p['fine'][k] for p in out['stress'][:3])/3 for k in z.states}
    return dict(z.report(), **out, complete=True)


def pressure_root(job, target_GPa, scale_bounds, *, state='H', solver=None, tolerance_GPa=.2,
                  strain_step=.001, max_seconds=600, max_solves=256):
    """Find an isotropic fixed-fractional-coordinate root of -dF/dV=P_ext."""
    from scipy.optimize import brentq
    _check(math.isfinite(target_GPa) and _positive(tolerance_GPa) and _positive(strain_step)
           and strain_step<=.02,'Invalid target, tolerance or strain')
    lo, hi = _array(scale_bounds,(2,))
    _check(0<lo<hi,'Specify positive ordered scale bounds')
    z = _Stencil(job,solver,[state],max_seconds,max_solves)
    points = {}
    z.evaluate('center')
    def pressure(x):
        if x not in points:
            values = []
            for h in (strain_step,strain_step/2):
                e1,e2 = [z.evaluate(('isotropic',float(x),sign,h), deformation=np.eye(3)*x*(1+sign*h))[0]
                         for sign in (-1,1)]
                values.append(float((e1-e2)*HA_A3_GPA/(z.volume*x**3*((1+h)**3-(1-h)**3))))
            points[x] = values
        return points[x][1]-target_GPa
    _check(pressure(lo)>=0 and pressure(hi)<=0, 'Bracket a pressure decreasing through the target')
    x = brentq(pressure,lo,hi,xtol=1.e-10,maxiter=max_solves)
    diff = pressure(x)
    coarse, fine = points[x]
    spread = abs(fine-coarse)
    return dict(z.report(),scale=x,targetGPa=target_GPa,pressureGPa=fine,residualGPa=diff,spreadGPa=spread,
                toleranceGPa=tolerance_GPa, converged=abs(diff)+spread<=tolerance_GPa,
                cellA=(z.lattice*x).tolist(), volumeA3=z.volume*x**3, fixedFractionalSites=True)


def _elements(job, basis, pseudo, charge, spin, neutralization, *, fractional=False):
    from pyscf.gto import basis as lib
    from pyscf.pbc.gto import pseudo as pp
    from pyscf.pbc import gto
    b = _local('bands')
    # Reuse the full geometry/mesh/resource checks. Element-level inputs are
    # resolved separately. There is no fallback from a missing element.
    selectors = (job.get('basis','gth-szv') if basis is None else basis,
                 job.get('pseudo','gth-pade') if pseudo is None else pseudo)
    p = b['validate'](dict(job,basis='gth-szv',pseudo='gth-pade'))
    _check(type(charge) is int and type(spin) is int and spin>=0,
           'Specify integer charge and nonnegative Nalpha-Nbeta')
    _check((charge==0 and neutralization in (None,'none')) or
           (charge!=0 and neutralization=='uniform-background'),
           'A charged cell needs explicit uniform-background acknowledgment')
    symbols = {a['el'] for a in p['atoms']}
    result = {}
    for k, table, aliases, load in (('basis',selectors[0],lib.GTH_ALIAS,lib.load),
                                    ('pseudo',selectors[1],pp.ALIAS,pp.load)):
        if isinstance(table,str):
            table = dict.fromkeys(symbols, table)
        _check(type(table) is dict and set(table)==symbols,
               f'Specify {k} for exactly {sorted(symbols)}')
        for el in sorted(symbols):
            name = table[el]
            _check(isinstance(name,str) and 1<=len(name)<=128 and re.fullmatch('[A-Za-z0-9-]+',name),
                   f'Use an installed periodic {k} for {el}')
            tag = name.replace('-','').lower()
            if k=='pseudo':
                tag = re.sub(r'q[0-9]+$','',tag)
            is_molopt = k=='basis' and re.fullmatch(
                r'[A-Z0-9]+-MOLOPT-(?:SR-)?GTH(?:-q[0-9]+)?',name)
            _check((tag in aliases and name.lower().startswith('gth-')) or is_molopt,
                   f'Unregistered {k} {name} for {el}')
            try:
                # Force installed tables. Never pass a selector that resolves
                # to a file in the caller's working directory.
                if k=='basis' and not is_molopt:
                    section = lib.GTH_ALIAS[tag]
                    if not isinstance(section,str) or not section.endswith('.dat'):
                        raise ValueError('Expected an installed GTH table')
                    data = lib.parse_cp2k.load(str(Path(lib._GTH_BASIS_DIR)/section),el)
                else:
                    if Path(name).is_file():
                        raise ValueError('Element selector collides with local file')
                    data = load(name,el)
            except (LookupError,ValueError,RuntimeError,OSError) as exc:
                raise ValueError(f'Cannot resolve {k} {name} for {el}. Choose an installed element section') from exc
            _check(bool(data), f'Missing {k} {name} for {el}')
            canonical = json.dumps(data,separators=(',',':'),allow_nan=False)
            result.setdefault(el,{})[k] = dict(name=name,definition=data,
                sha256=hashlib.sha256(canonical.encode()).hexdigest())
        p[k] = dict(table)
    for el, data in result.items():
        valence = sum(data['pseudo']['definition'][0])
        for key in ('basis','pseudo'):
            q = re.search(r'-q([0-9]+)$',data[key]['name'],re.I)
            _check(not q or int(q[1])==valence, f'Inconsistent valence for {el}')
    expected = sum(sum(result[a['el']]['pseudo']['definition'][0]) for a in p['atoms'])-charge
    if fractional:
        spin = expected % 2  # Cell bookkeeping only. No spin-polarized sectors.
    _check(expected>=spin and (expected-spin)%2==0 and expected>0,'Invalid cell charge/spin parity')
    sites = [(a['el'],[a[k] for k in 'xyz']) for a in p['atoms']]
    cell = gto.Cell(atom=sites,a=p['cell'],unit='Angstrom',precision=p['precision'],
                    basis={s:v['basis']['definition'] for s,v in result.items()},
                    pseudo={s:v['pseudo']['definition'] for s,v in result.items()},
                    spin=spin,charge=charge,max_memory=p['memoryMB'],verbose=0)
    cell.build()
    counts = np.diff(cell.aoslice_by_atom()[:,2:4],axis=1).ravel()
    _check(np.all(counts>0) and cell.nelectron==expected,'Missing AO or inconsistent electron count')
    meta = dict(elements=result, valenceElectrons=int(cell.nelectron), aoPerSite=counts.tolist(),
                charge=charge, spin=spin, neutralization=neutralization or 'none', settings=p)
    return cell,meta


def element_cell(job, *, basis=None, pseudo=None, charge=0, spin=0, neutralization=None):
    """Build a PySCF periodic cell and resolved parameter fingerprints, without SCF."""
    return _elements(job,basis,pseudo,charge,spin,neutralization)


def ks_probe(job, *, basis=None, pseudo=None, charge=0, neutralization=None, fft_mesh=None,
             export=False, dm0=None, tolerance_Ha=None, progress=None):
    """Scalar restricted FFT-KRKS single point with explicit local matrix export.

    'export' returns complex NumPy arrays in memory, not serialized JSON.
    Timeout is cooperative at SCF boundaries; no unconverged final energy.
    """
    from pyscf import lib
    from pyscf.pbc import dft
    from scipy.linalg import eigh
    t0 = time.perf_counter()
    inputs = dict(job)
    width = inputs.pop('smearingHa',None)
    if 'smearingHa' in job:
        _check(_positive(width), 'Use a positive electronic kBT in Hartree')
    cell,meta = _elements(inputs,basis,pseudo,charge,0,neutralization,fractional=width is not None)
    if width is not None:
        meta.update(smearingHa=width,spinTreatment='spin-degenerate',bookkeepingSpin=meta.pop('spin'))
    p = meta['settings']
    _check(p['integration']=='fft' and not p['path'], 'ks_probe supports FFT mesh only')
    if fft_mesh is not None:
        _check(len(fft_mesh)==3 and all(type(k) is int and k%2 and k>=m for k,m in zip(fft_mesh,cell.mesh)),
               f'Use odd FFT mesh at least {cell.mesh.tolist()}')
        cell.mesh = np.asarray(fft_mesh)
    grid = [int(k) for k in cell.mesh]
    b = _local('bands')
    nb = cell.nao_nr()
    plan = b['plan'](p,nb,cell.mesh)
    _check(plan['fits'], ' '.join(plan['blockers']))
    tol = min(1.e-7,p['precision']/10) if tolerance_Ha is None else tolerance_Ha
    _check(_positive(tol) and tol<=1.e-6,'Use positive SCF tolerance <= 1e-6 Ha')
    out = dict(parameters=meta, toleranceHa=tol, fftMesh=grid, mesh=p['mesh'], converged=False,
               estimatedMiB=plan['estimatedMiB'], trace=[], warmStart=dm0 is not None)
    thermal = {}
    def checkpoint(stage):
        elapsed = time.perf_counter()-t0
        out.update(elapsedSeconds=elapsed,stage=stage)
        if elapsed > p['maxSeconds']:
            raise Deadline
    def callback(env):
        energy = float(env['e_tot'])
        entry = dict(cycle=int(env['cycle'])+1, energyHa=energy,
                     deltaHa=energy-float(env['last_hf_e']), densityChange=float(env['norm_ddm']),
                     orbitalResidual=float(env['norm_gorb']))
        _check(all(math.isfinite(x) for x in entry.values()), 'Invalid periodic SCF iteration')
        if width is not None:
            entry.update(freeEnergyHa=energy-width*thermal['entropyKb'],**thermal)
        out['trace'].append(entry)
        if progress is not None:
            progress(entry.copy())
        checkpoint('SCF')
    class Deadline(Exception):
        pass
    with lib.with_omp_threads(p['cores']):
        try:
            checkpoint('setup')
            k = cell.make_kpts(p['mesh'],wrap_around=True)
            mf = dft.KRKS(cell,kpts=k,xc=p['xc'])
            mf.verbose, mf.chkfile, mf.max_cycle, mf.conv_tol = 0, None, p['maxCycles'], tol
            mf.callback = callback
            if width is not None:
                fill = _local('periodic_fermi')['fermi_occupations']
                count = int(cell.nelectron)
                _check(0<count<2*nb,'Need electrons and virtual capacity for fractional occupations')
                def occupations(mo_energy, mo_coeff=None):
                    occ, mu, entropy = fill(mo_energy,count,width)
                    thermal.update(chemicalPotentialHa=float(mu),entropyKb=float(entropy))
                    return occ
                def fixed_point(coeff, occ, fock):
                    # Conventional occupied-virtual gradients miss all
                    # partially filled pairs. Test f(F[D]) - D in an
                    # orthonormal frame including population residuals.
                    c = np.asarray(coeff)
                    levels, u = np.linalg.eigh(c.swapaxes(-1,-2).conj() @ fock @ c)
                    f = fill(levels,count,width)[0]
                    return (u*f[:,None,:]) @ u.swapaxes(-1,-2).conj() - np.eye(nb)*occ[:,None,:]
                previous = []
                def check(env):
                    free = float(env['e_tot'])-width*thermal['entropyKb']
                    good = bool(previous and abs(free-previous[0])<tol
                                and abs(env['e_tot']-env['last_hf_e'])<tol
                                and env['norm_gorb']<math.sqrt(tol))
                    previous[:] = [free]
                    return good
                mf.get_occ, mf.get_grad, mf.check_convergence = occupations, fixed_point, check
            if dm0 is not None:
                dm0 = np.asarray(dm0)
                _check(dm0.shape==(len(k),nb,nb) and dm0.dtype.kind in 'fc' and np.isfinite(dm0).all()
                       and np.allclose(dm0,dm0.conj().swapaxes(1,2),atol=1.e-10,rtol=0),
                       'Initial density needs Hermitian matrices on this ordered k mesh')
            with b['_fixed_cell_ao'](cell,p['memoryMB'],spare_mb=p['memoryMB']-plan['estimatedMiB'],
                                     enabled=p['xc'] in ('lda,vwn','pbe')):
                total = float(mf.kernel(dm0=dm0))
                checkpoint('SCF')
                if not mf.converged:
                    return dict(out,reason='iteration-limit')
                _check(math.isfinite(total), 'Nonfinite KRKS total')
                occ = np.asarray(mf.mo_occ)
                _check(abs(occ.sum()/len(k)-cell.nelectron)<1.e-8,'Check band occupations')
                if width is not None:
                    thermal.update(occupationModel='fermi-dirac',electronCount=count,
                                   freeEnergyHa=total-width*thermal['entropyKb'])
                if export:
                    density = np.asarray(mf.make_rdm1())
                    s = np.asarray(mf.get_ovlp())
                    f = np.asarray(mf.get_fock(dm=density))
                    eps = np.asarray([eigh(fi,si,eigvals_only=True) for fi,si in zip(f,s)])
                    diff = float(abs(eps-np.asarray(mf.mo_energy)).max())*HA_EV
                    checkpoint('AO export')
                    out.update(fockHa=f,overlap=s,density=density,coefficients=np.asarray(mf.mo_coeff),
                               eigenResidualEV=diff,aoLabels=cell.ao_labels(),aoSlices=cell.aoslice_by_atom(),
                               gauge='PySCF spherical real AO order, Bloch exp(+i k·T), C† S C=I; no inter-k phase fixing')
                return dict(out,**thermal,stage='done',converged=True,energyHa=total,occupations=occ,
                            kFractional=cell.get_scaled_kpts(k), kWeights=[1./len(k)]*len(k),
                            energiesEV=np.asarray(mf.mo_energy)*HA_EV)
        except Deadline:
            return dict(out,reason='deadline')
