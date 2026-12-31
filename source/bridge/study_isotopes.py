"""Static molecular H/D energy pairs. No model selection, network or agent dependency."""
import contextlib
import math
import re
import time
from pathlib import Path

# Same conversion as bands.py. All differences have the sign D minus H.
MEV_HA = 27211.386245981
ELEMENTS = 'H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split()


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def read_xyz(path):
    """Only for the trusted local Python caller. Stored requests contain coordinates."""
    with Path(path).open('r', encoding='utf-8-sig') as stream:
        text = stream.read(65537)
    rows = text.splitlines()
    require(len(text) <= 65536 and len(rows) >= 4 and rows[0].strip().isdigit()
            and int(rows[0]) == len(rows)-2, 'Use one XYZ frame in angstrom with a comment line')
    out = []
    for row in rows[2:]:
        fields = row.split()
        require(len(fields) == 4, 'Expected element x y z')
        out.append(dict(el=fields[0], **dict(zip('xyz', map(float, fields[1:])))))
    return out


def controls(q, theory):
    require(set(q) <= {'kind','atoms','sites','model','method','epc','basis','charge',
                        'cores','memoryMB','maxCycle','reuse','maxSeconds'} and q['kind']=='neoPair',
            'Unknown static isotope-pair setting')
    model = q['model']
    atoms, sites = q['atoms'], q['sites']
    require(model in ('NEO-HF','NEO-DFT') and type(q['reuse']) is bool, 'Specify NEO-HF or NEO-DFT and boolean reuse')
    require(isinstance(atoms,list) and 2 <= len(atoms) <= 48 and all(
        isinstance(a,dict) and set(a)=={'el','x','y','z'} and a['el'] in ELEMENTS and
        all(type(a[c]) in (int,float) and abs(a[c])<10000 for c in 'xyz') for a in atoms),
        'Use 2–48 H through Ar atoms in angstrom. Select D by its H site number')
    require(isinstance(sites,list) and 0<len(sites)<len(atoms) and
            all(type(i) is int and 1<=i<=len(atoms) and atoms[i-1]['el']=='H' for i in sites)
            and len(set(sites))==len(sites), 'Select distinct one-based H sites and leave a clamped anchor')
    require(type(q.get('charge',0)) is int, 'Integer charge required')
    n = sum(ELEMENTS.index(a['el'])+1 for a in atoms)-q.get('charge',0)
    require(n>0 and n%2==0, 'A closed-shell singlet requires a positive even electron count')
    points = [tuple(a[c] for c in 'xyz') for a in atoms]
    require(all(math.dist(a,b)>.45*.529177210903 for i,a in enumerate(points) for b in points[:i]),
            'Check overlapping atoms in angstrom')
    require(isinstance(q.get('basis'),str) and isinstance(q.get('method'),str),
            'Specify electronic basis and reference method')
    if model == 'NEO-DFT':
        require(q.get('epc') in ('none','mass-epc17-2'), 'D requires explicit epc=none or experimental mass-epc17-2')
    else:
        require('epc' not in q, 'NEO-HF has no EPC functional')
    base = {k:v for k,v in q.items() if k not in ('model','sites','reuse','kind')}
    pair = {}
    for tag in ('H','D'):
        job = dict(base, kind=model, nuclei=[dict(atom=i,isotope=tag) for i in sites])
        theory['validate_input'](job,advanced=True)
        pair[tag] = job
    return pair


def calculate(q, theory):
    pair = controls(q,theory)
    if q['reuse']:
        states = theory['calculate'](pair['H'],advanced=True,_paired=True)
    else:
        states = {t:theory['calculate'](v,advanced=True) for t,v in pair.items()}
    delta = states['D']['energyHa']-states['H']['energyHa']
    result = dict(kind='neoPair',format='aether.neo-pair.v1',method=q['model'],
                  basis=q['basis'],sites=q['sites'],converged=True,sharedClampedReference=q['reuse'],
                  deltaEnergyMeV=delta*MEV_HA,deltaEnergyHa=delta,physicalConvergence='unresolved',
                  warnings=list(dict.fromkeys(w for state in states.values() for w in state['warnings'])),**states)
    verify(q,result)
    return result


def verify(q,r):
    require(r['kind']=='neoPair' and r['method']==q['model'] and r['sites']==q['sites']
            and r['basis']==q['basis'] and r['sharedClampedReference'] is q['reuse'],
            'Pair result does not match the requested model, basis, sites or reuse')
    for tag in ('H','D'):
        state = r[tag]
        require(isinstance(state['trace'],list) and state['trace'],'Missing coupled SCF trace')
        require(state['converged'] is True and state['method']==q['model'] and state['nuclearBasis']=='PB4-D'
                and state.get('epFunctional')==q.get('epc'), 'Isotope method or convergence mismatch')
        require([(a['atom'],a['isotope']) for a in state['nuclei']]==[(i,tag) for i in q['sites']]
                and all(abs(a['normalization']-1)<1e-8 for a in state['nuclei']),
                'Mismatch in nuclear site, isotope or normalization')
        energy = state['energyHa']
        require(type(energy) in (float,int) and math.isfinite(energy)
                and abs(sum(state['components'].values())-energy)<1e-8, 'Invalid NEO energy decomposition')
    delta = r['D']['energyHa']-r['H']['energyHa']
    require(r['converged'] is True and abs(delta-r['deltaEnergyHa'])<1e-12
            and abs(delta*MEV_HA-r['deltaEnergyMeV'])<1e-9, 'Inconsistent D minus H shift')


def tolerance(value):
    if value is None:
        return None
    match = re.fullmatch(r'\s*(\d+(?:\.\d*)?|\.\d+)([eE][+-]?\d+)?\s*(meV|eV|Ha)\s*',str(value))
    require(match, 'Specify a positive tolerance including units, e.g. 0.1 meV')
    v = float(match[1]+(match[2] or ''))*{'meV':1.,'eV':1000.,'Ha':MEV_HA}[match[3]]
    require(0<v<math.inf, 'Expected a finite positive tolerance')
    return v


def compare(study, *, molecule, sites, method, basis, isotopes=('H','D'), observable='energy_difference',
            functional=None, epc=None, charge=0, target_accuracy=None, auto_recovery=False, reuse=None,
            max_seconds=None, cores=1, memory_mb=512, max_new=0, max_cycle=100, reuse_worker=True):
    """Execute a caller-selected series in order. Only count newly started pairs."""
    start = time.monotonic()
    require(isotopes in (('H','D'),['H','D']) and observable=='energy_difference',
            'Only static molecular energy_difference, D minus H, is supported')
    if reuse is None:
        reuse = isinstance(basis,list) and len(basis)>1
    require(type(auto_recovery) is bool and type(reuse) is bool and type(max_new) is int and max_new>=0,
            'Use boolean auto_recovery/reuse and nonnegative integer max_new')
    require(max_seconds is None or type(max_seconds) is int and max_seconds>0, 'Use positive integer seconds')
    require(type(reuse_worker) is bool,'Use a boolean reuse_worker')
    require(isinstance(molecule,list), 'Provide atoms in angstrom. No file paths over MCP or CLI')
    # XYZ parses all coordinates as floats. Canonicalize JSON integers to
    # the identical float representation before hashing. Never round a
    # coordinate or coerce strings/booleans into a valid number.
    require(all(isinstance(a,dict) and set(a)=={'el','x','y','z'} and
                all(type(a[k]) in (float,int) and abs(a[k])<10000 for k in 'xyz')
                for a in molecule), 'Use explicit element and finite angstrom coordinates')
    molecule = [dict(el=a['el'], **{k:float(a[k]) if a[k] else 0.0 for k in 'xyz'}) for a in molecule]
    limit = tolerance(target_accuracy)
    bases = [basis] if isinstance(basis,str) else basis
    require(isinstance(bases,list) and 1<=len(bases)<=16 and all(isinstance(b,str) for b in bases)
            and len(set(b.lower() for b in bases))==len(bases),'Specify a basis or an ordered list of distinct bases')
    require(functional is None if method=='NEO-HF' else functional in ('pbe0','b3lyp'),
            'Select pbe0 or b3lyp for NEO-DFT only')
    base = dict(kind='neoPair',model=method,sites=sites,atoms=molecule,method=functional or 'rhf',
                charge=charge,maxCycle=max_cycle,cores=cores,memoryMB=memory_mb,reuse=reuse)
    if epc is not None:
        base['epc'] = epc
    requests = [dict(base,basis=b.lower()) for b in bases]
    for check in study.preflight(requests):
        if check['status']=='invalid':
            raise ValueError(check['error'])
    bounds = study._limits(1,None,None)
    if bounds:
        study._workflow_limits([dict(id='pair',input=requests[0])],1,None,None)
    report = dict(format='aether.static-shift.v1',method=method,observable=observable,unit='meV',
                  sharedClampedReference=reuse,referenceMethod=base['method'],epc=epc,
                  sign='D-H',sites=sites,targetMeV=limit,started=0,samples=[],attempts=[],
                  state='complete',physicalConvergence='unresolved',sampledControlsPass=None,
                  scope='Fixed geometry, PB4-D nuclear basis. Electronic basis sensitivity only. No vibrational ZPE, rate, free energy or experimental accuracy bound.')
    if epc=='mass-epc17-2':
        report['experimentalModel']=True
    deadline = None if max_seconds is None else start+max_seconds
    enabled = reuse and reuse_worker and len(requests)>1 and max_new>1
    with contextlib.closing(study._pair_worker()) if enabled else contextlib.nullcontext() as worker:
        _run(study,requests,report,worker,bounds,max_new,deadline,auto_recovery,max_cycle)
    _summarize(report,bases,limit)
    report['seconds']=time.monotonic()-start
    study.note('static-isotopes',report)
    return report


def _run(study,requests,report,worker,bounds,max_new,deadline,auto_recovery,max_cycle):
    for q in requests:
        key = study.plan([q],_retain_failure=True).ids[0]
        for retry in range(2):
            remaining = None if deadline is None else deadline-time.monotonic()
            launched = False
            if report['started']<max_new and (remaining is None or remaining>0):
                job=study._claim(key,bounds)
                if isinstance(job,dict):
                    report['started']+=1
                    launched=True
                    study._run_claim(job,series=worker,deadline=deadline)
            row=study.get(key)
            report['attempts'].append(dict(id=key,status=row['status'],startedHere=launched,
                 basis=q['basis'],maxCycle=row['input']['maxCycle'],error=row['error'],
                 failureClass=row.get('failureClass'),seconds=row.get('wallSeconds')))
            if row['status']=='complete':
                result=row['result']
                verify(row['input'],result)
                report['samples'].append(dict(id=key,digest=row['digest'],basis=q['basis'],
                    energyHa={t:result[t]['energyHa'] for t in ('H','D')},
                    deltaMeV=result['deltaEnergyMeV'],warnings=result['warnings']))
                break
            if (not retry and auto_recovery and row['status']=='failed' and row.get('failureClass')=='numerical'
                    and 'coupled neo densities did not converge' in row['error'].lower() and max_cycle<200):
                key=study.plan([dict(q,maxCycle=min(max_cycle*2,200))],_retry_of=key).ids[0]
                continue
            report['state']=('planned' if not max_new else 'paused') if row['status'] in ('running','pending') else 'failed'
            break
        if report['state']!='complete':
            break


def _summarize(report,bases,limit):
    report['requestedBases']=bases
    report['remainingBases']=bases[len(report['samples']):]
    if len(report['samples'])>=2:
        values=[s['deltaMeV'] for s in report['samples']]
        report['sampledSpreadMeV']=max(values)-min(values)
        report['lastChangeMeV']=abs(values[-1]-values[-2])
        if report['state']=='complete' and limit is not None:
            report['sampledControlsPass']=report['sampledSpreadMeV']<=limit
    report['next']=({'failed':'Inspect the failing record before changing the model or solver.',
                     'planned':'Authorize new pairs with max_new.', 'paused':'Inspect budget and retry the same request.'}
                    .get(report['state'],'Test additional bases or model dependence before interpreting the shift.'))
