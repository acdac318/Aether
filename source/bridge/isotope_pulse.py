"""Vibrational photoexcitation of oriented neutral diatomics, J=0 radial model.

One clamped-nuclei potential and signed molecular dipole for both isotopes.
No fitting, adiabatic correction, electronic excitation or NEO energy addition.
"""
import hashlib
import json
import math
from pathlib import Path
import runpy
from functools import lru_cache


def require(ok, message):
    if not ok:
        raise ValueError(message)


def number(x):
    return type(x) in (float, int) and math.isfinite(x)


def scan(q):
    """Generate identical electronic inputs when only isotope, drive or bath changes."""
    fields = {'partner', 'partnerMassU', 'massesU', 'basis', 'rMinA', 'rMaxA', 'points',
              'grid', 'levels', 'durationFs', 'dtFs', 'pulse', 'relaxationPerFs',
              'dephasingPerFs', 'populationTolerance', 'frequencyToleranceCm'}
    require(type(q) is dict and set(q) == fields, 'Specify the fields in examples/hd-pulse.json')
    require(q['partner'] in ('F', 'Li', 'Cl', 'Na') and isinstance(q['basis'], str)
            and q['basis'].strip(), 'Use a closed-shell HF, LiH, HCl or NaH scan and an explicit RHF basis')
    require(all(number(q[k]) and q[k] > 0 for k in fields - {
        'partner', 'basis', 'massesU', 'pulse', 'relaxationPerFs', 'dephasingPerFs'}),
            'Positive finite masses, grid, times and tolerances required')
    intervals = dict(F=(16, 22), Li=(5, 9), Cl=(32, 39), Na=(20, 26))
    lo, hi = intervals[q['partner']]
    masses = q['massesU']
    require(lo < q['partnerMassU'] < hi and type(masses) is dict and set(masses) == {'H','D'}
            and all(number(m) for m in masses.values()) and .9 < masses['H'] < 1.1
            and 1.9 < masses['D'] < 2.1, 'Check isotope labels and masses in u')
    n = q['points']
    require(type(n) is int and 13 <= n <= 257 and n % 2 and q['rMinA'] < q['rMaxA'],
            'Use an odd 13–257 points in increasing bond length (angstrom)')
    require(type(q['grid']) is int and 64 <= q['grid'] <= 16384 and type(q['levels']) is int
            and 4 <= q['levels'] <= 12, 'Use 64–16384 interior points and 4–12 vibrational levels')
    p = q['pulse']
    require(type(p) is dict and set(p) == {'energy', 'amplitude', 'center', 'fwhm'}
            and all(number(x) for x in p.values()) and p['energy'] > 0 and p['amplitude'] >= 0
            and p['fwhm'] > 0 and 0 <= p['center'] <= q['durationFs'],
            'Specify energy (eV), peak amplitude (V/angstrom), center and field FWHM (fs)')
    require(2 <= q['durationFs']/q['dtFs'] <= 50000
            and q['dtFs'] <= min(p['fwhm']/4, .5/p['energy']),
            'Resolve the carrier and envelope in 2–50000 steps before time refinement')
    require(all(number(q[k]) and q[k] >= 0 for k in ('relaxationPerFs','dephasingPerFs')),
            'Specify nonnegative bath rates in inverse fs')
    return [dict(id=f'point{i}', skill='rhf', input=dict(
        kind='pyscf', method='rhf', task='sp', basis=q['basis'], charge=0, multiplicity=1,
        cores=1, memoryMB=1024, atoms=[
            dict(el=q['partner'], x=0., y=0., z=0.),
            dict(el='H', x=0., y=0., z=q['rMinA']+(q['rMaxA']-q['rMinA'])*i/(n-1))]))
            for i in range(n)]


def model(q, table, isotope, grid, levels, bath=True):
    import numpy as np
    from scipy import constants as c
    from scipy.interpolate import CubicSpline
    from scipy.linalg import eigh_tridiagonal

    r, energy, dipole = np.asarray(table, dtype=float).T
    mass = q['massesU'][isotope]
    reduced = 1/(1/mass+1/q['partnerMassU'])
    x = np.linspace(r[0], r[-1], grid+2)[1:-1]
    dx = (r[-1]-r[0])/(grid+1)
    t = c.hbar**2/(2*reduced*c.atomic_mass*(dx*1e-10)**2*c.electron_volt)
    v = (energy-energy.min())*c.physical_constants['Hartree energy in eV'][0]
    a = CubicSpline(r, v, extrapolate=False)(x)
    mu = CubicSpline(r, dipole, extrapolate=False)(x)
    # Interior points, zero at the two physical endpoints. The discrete eigenvectors
    # already have unit Euclidean norm, so no extra integration factor is needed.
    e, u = eigh_tridiagonal(a+2*t, np.full(grid-1, -t), select='i', select_range=(0,levels-1))
    projection = u.T @ (mu[:,None]*u)
    projection = .5*(projection+projection.T)
    jumps = []
    if bath and q['relaxationPerFs']:
        jumps = [{'name': f'decay{i}', 'from': i, 'to': i-1, 'rate': i*q['relaxationPerFs']}
                 for i in range(1, levels)]
    if bath and q['dephasingPerFs']:
        jumps.append(dict(name='phase', operator=np.diag(np.arange(levels)).tolist(),
                          rate=2*q['dephasingPerFs']))
    stride = max(1, math.ceil(q['durationFs']/q['dtFs']/100))
    spec = dict(hamiltonian=np.diag(e-e[0]).tolist(), initial=dict(state=0), jumps=jumps,
                dipoles={'z': projection.tolist()}, duration=q['durationFs'], dt=q['dtFs'], stride=stride)
    margin = max(1, grid//20)
    weights = (u[:margin]**2+u[-margin:]**2).sum(axis=0)
    info = dict(reducedMassU=reduced, fundamentalCm=float((e[1]-e[0])*c.electron_volt/(100*c.h*c.c)),
                dipole01AbsD=float(abs(projection[0,1])), edgeProbability=weights.tolist(),
                boundAboveGroundEV=float(min(v[0],v[-1])-e[0]), levelsEV=(e-e[0]).tolist())
    return spec, info


@lru_cache(maxsize=1)
def _solver():
    return runpy.run_path(str(Path(__file__).with_name('observation_open.py')))


def compute(job):
    """One engine evaluation includes all numerical controls and both masses."""
    q, table = job['settings'], job['table']
    expected = scan(q)
    require(isinstance(table,list) and len(table)==len(expected) and
            all(isinstance(p,list) and len(p)==3 and all(number(x) for x in p)
                and p[0]==j['input']['atoms'][1]['z'] for p,j in zip(table,expected)),
            'Need ordered, finite [r in angstrom, energy in Ha, signed axial dipole in D] for every point')
    require(min(r[1] for r in table) < min(table[0][1],table[-1][1]),
            'No interior minimum. Check the scan range or dissociation.')
    solver = _solver()
    evolve = solver['evolve']
    light = dict(pulses=[dict(**q['pulse'], axis=[0,0,1])])
    grid, levels = q['grid'], q['levels']
    warnings = []
    out = {}
    cores = job.get('cores')
    require(cores is None or type(cores) is int and cores >= 1, 'Invalid CPU budget')
    steps, dt = solver['time_grid'](q['durationFs'], q['dtFs'])
    pool = solver['_pool'](14, cores) if steps >= 256 and solver['_library']() else None
    jobs = {}
    def submit(label, key, spec, drive, info):
        result = pool.submit(evolve, spec, drive) if pool else evolve(spec, drive)
        jobs[label, key] = (result, info)

    def collect(label, key):
        result, info = jobs.pop((label, key))
        return (result.result() if pool else result), info

    for label in ('H','D'):
        base, info = model(q, table, label, grid, levels)
        fine = dict(base, dt=dt/2, stride=2*base['stride'])
        submit(label, 'ref', fine, light, info)
        submit(label, 'closed', dict(fine, jumps=[]), light, info)
        submit(label, 'dark', fine, None, info)
        submit(label, 'time', base, light, info)
        for key, data, n, size in [('grid', table, 2*grid+1, levels),
                                  ('samples', table[::2], grid, levels),
                                  ('levels', table, grid, levels-2)]:
            other, levels_info = model(q, data, label, n, size)
            submit(label, key, dict(other, dt=fine['dt'], stride=fine['stride']), light, levels_info)
    for label in ('H','D'):
        ref, info = collect(label, 'ref')
        closed, _ = collect(label, 'closed')
        dark, _ = collect(label, 'dark')
        controls = {key:collect(label,key) for key in ('time','grid','samples','levels')}
        differences = {}
        for key, (test, aux) in controls.items():
            pairs = list(zip(ref['trace'],test['trace'],strict=True))
            require(all(abs(x['time']-y['time']) < 1.e-9 for x,y in pairs), 'Unmatched time grids')
            differences[key] = dict(maxExcitedChange=max(abs(x['populations'][0]-y['populations'][0])
                                                        for x,y in pairs),
                                    frequencyChangeCm=abs(aux['fundamentalCm']-info['fundamentalCm']))
            if (differences[key]['maxExcitedChange'] > q['populationTolerance']
                or differences[key]['frequencyChangeCm'] > q['frequencyToleranceCm']):
                warnings.append(label+' refine '+key)
        for key, t in [('reference', ref), ('dark', dark), ('closed', closed)] + [
                (key,t) for key,(t,_) in controls.items()]:
            m = t['metadata']
            if max(m['maxTraceError'],m['maxHermiticityError'],-m['minEigenvalue']) > 1e-8:
                warnings.append(label+' invalid density '+key)
        trace = [dict(timeFs=x['time'], excitedFraction=1-x['populations'][0],
                      closed=1-y['populations'][0], field=x['field'][2])
                 for x,y in zip(ref['trace'],closed['trace'],strict=True)]
        occupied = [i for i in range(levels) if i < 2 or max(
            x['populations'][i] for t in (ref,closed) for x in t['trace']) > q['populationTolerance']]
        if any(info['levelsEV'][i] >= info['boundAboveGroundEV'] or
               info['edgeProbability'][i] > 1.e-5 for i in occupied):
            warnings.append(label+' widen the radial domain for populated levels')
        if levels-1 in occupied:
            warnings.append(label+' increase the level count')
        if max(abs(1-x['populations'][0]) for x in dark['trace']) > 1e-8:
            warnings.append(label+' unexpected dark excitation')
        out[label] = dict(**info, excitedFraction=trace[-1]['excitedFraction'],
                          dark=1-dark['populations'][0], closed=trace[-1]['closed'],
                          trace=trace, controls=differences, diagnostics=ref['metadata'])
    return dict(**out, deltaDminusH=out['D']['excitedFraction']-out['H']['excitedFraction'],
                converged=not warnings, warnings=warnings, physicalConvergence='unresolved',
                scope='Aligned radial model, v=0 initial state, common RHF potential and dipole, '
                      'specified zero-temperature relaxation and pure dephasing. No orientational '
                      'average, rotations, electronic excitation, reaction rate or photoproduct yield.')


def run(study, spec, plan, options):
    """The scan and propagation share a budget. A changed pulse reuses the curve only."""
    wf = study.workflow(dict(goal=plan['goal'], steps=plan['steps']), **options)
    q = spec['job']
    signature = hashlib.sha256(json.dumps(q,sort_keys=True,allow_nan=False).encode()).hexdigest()
    reply = {k:v for k,v in plan.items() if k!='steps'}
    reply.update(state=wf['state'], scanWorkflow=wf['workflow'], settings=q, settingsHash=signature,
                 physicalConvergence='unresolved', totalJobs=len(plan['steps'])+1)
    if not options['max_new']:
        return dict(**reply, estimate=dict(scan=wf['estimate'], propagation=dict(cores=1,memoryMB=1024)))
    rows = wf['results']
    reply.update(points=len(rows), reusedPoints=sum(v['reused'] for v in rows.values()),
                 remaining=[*wf['remaining'],'propagation'], sources={k:v['id'] for k,v in rows.items()})
    if reply['state']=='complete':
        table, digests = [], []
        for step in plan['steps']:
            d = study.get(rows[step['id']]['id'])
            r = d['result']
            require(r.get('converged') is True and r.get('energyUnit')=='Ha' and r.get('dipoleUnit')=='D'
                    and len(r.get('dipole',[]))==3, 'Missing converged curve or dipole')
            table.append([d['input']['atoms'][1]['z'],d['metrics']['energyHa'],r['dipole'][2]])
            digests.append(d['digest'])
        job = dict(kind='quantumObservation',engine='isotope-pulse',settings=q,table=table,
                   sourceDigests=digests,cores=1,memoryMB=1024)
        budget = options['max_new'] - (len(rows)-reply['reusedPoints'])
        if budget:
            key = study.plan([job]).ids[0]
            reply['reusedPropagation'] = study.get(key)['status']=='complete'
            study.resume([key], **dict(options,max_new=1))
            d = study.get(key)
            reply.update(id=key,digest=d['digest'],remaining=[])
            if d['status']=='complete':
                r = d['result']
                reply['measurement']=dict(status='matched', unit='1', timeFs=q['durationFs'],
                    deltaDminusH=r['deltaDminusH'], scope=r['scope'], **{
                        k:{a:b for a,b in r[k].items() if a!='trace'} for k in ('H','D')})
            else:
                reply.update(state='needs-review',reason=d['error'],warnings=d['result'].get('warnings',[]))
        else:
            reply['state']='paused'
    if reply['state']=='blocked':
        reply['errors']={k:v['warnings'] for k,v in rows.items() if v['status']!='complete'}
    study.note('goal-result',reply)
    return reply
