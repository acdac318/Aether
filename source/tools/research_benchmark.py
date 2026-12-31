"""Compare matched trial evidence without invoking models or executing artifacts.

For end-to-end trials freeze the protocol file hash before running. Supply
--protocol FILE --protocol-sha256 PIN and a JSONL manifest of {path, sha256}
verifier receipts. Paths are relative to the protocol directory. The caller
must retain the pin independently and obtain receipts from the named reviewer.
Hashes verify content consistency, not authorship or registration time.
"""
import argparse, hashlib, json, math, statistics
from pathlib import Path

ARMS=('model','model+skills','model+aether','model+aether+skills')
FIXED=('model','version','task','inputSHA256','budget','hardware','verifier','seed','network','timeout')
MEASURE=('tokens','wallSeconds','cpuSeconds','humanInterventions')
RUBRIC=('taskSuccess','scientificAccuracy','reproducibility','toolSelection','recovery','citationAccuracy')
def compare(rows):
    cases={}
    for r in rows:
        if any(key not in r or r[key] in (None,'') for key in FIXED):raise ValueError('Missing comparison control')
        if r['arm'] not in ARMS:raise ValueError('Unknown treatment')
        k=(r['task'],r['seed'])
        g=cases.setdefault(k,{})
        if r['arm'] in g:raise ValueError('Duplicate treatment')
        if g and any(r[f]!=next(iter(g.values()))[f] for f in FIXED):
            raise ValueError('Unmatched model, input, resource or evaluation controls')
        if not r.get('evidence') or not r.get('reviewer'):raise ValueError('Provide verifier record and reviewer')
        for field in MEASURE+RUBRIC:
            x=r.get(field)
            if x is None and field in ('recovery','citationAccuracy'):continue
            if type(x) not in (int,float) or not math.isfinite(x) or x<0 or field in RUBRIC and x>1:
                raise ValueError('Missing or invalid '+field)
        if r['taskSuccess'] not in (0,1):raise ValueError('Use a binary task outcome')
        if not r.get('unit'):raise ValueError('Missing target unit')
        if g and any(next(iter(g.values()))[f]!=r[f] for f in ('reference','unit')):raise ValueError('Mismatched numerical target')
        if type(r['reference']) not in (int,float) or not math.isfinite(r['reference']):raise ValueError('Invalid numerical reference')
        x=r.get('value')
        if x is not None and (type(x) not in (int,float) or not math.isfinite(x)):raise ValueError('Invalid output')
        if r['taskSuccess'] and x is None:raise ValueError('A successful numerical task requires a value')
        g[r['arm']]={**r,'absoluteError':abs(x-r['reference']) if x is not None else None}
    if not cases or any(set(g)!=set(ARMS) for g in cases.values()):raise ValueError('Incomplete four-arm experiment. No scores released.')
    # Do not pool absolute errors across incomparable observables.
    result=[]
    for task in sorted(set(k[0] for k in cases)):
        for arm in ARMS:
            subset=[g[arm] for k,g in cases.items() if k[0]==task]
            row=dict(task=task,arm=arm,n=len(subset),unit=subset[0]['unit'])
            if len({r['unit'] for r in subset})!=1:raise ValueError('Mixed units')
            for field in MEASURE+RUBRIC+('absoluteError',):
                samples=[r[field] for r in subset if r.get(field) is not None]
                row[field]=dict(mean=statistics.fmean(samples) if samples else None,n=len(samples))
            result.append(row)
    return result


STAGES=('intake','methodSelection','inputGeneration','calculation','recovery',
        'convergence','errorAssessment','additionalCalculation','conclusion',
        'figure','manuscript','supportingInformation','reproduction')
_CONTROLS=('model','version','budget','hardware','verifier','network','timeout')


def _finite(x):
    return type(x) in (float,int) and math.isfinite(x)


def _same(a,b):
    return json.dumps(a,sort_keys=True,allow_nan=False)==json.dumps(b,sort_keys=True,allow_nan=False)


def _artifact(root,ref,*,receipt=False):
    if not isinstance(ref,dict) or not isinstance(ref.get('path'),str):
        raise ValueError('Missing local evidence reference')
    name=Path(ref['path'])
    if name.anchor or '..' in name.parts:
        raise ValueError('Evidence path outside experiment')
    path=(root/name).resolve()
    if root not in path.parents or not path.is_file() or not path.stat().st_size:
        raise ValueError('Missing or empty local evidence')
    if receipt:
        raw=path.read_bytes()
        actual=hashlib.sha256(raw).hexdigest()
    else:
        h=hashlib.sha256()
        with path.open('rb') as stream:
            for block in iter(lambda:stream.read(1<<20),b''):h.update(block)
        actual=h.hexdigest()
    if ref.get('sha256')!=actual:
        raise ValueError('Evidence digest mismatch')
    if receipt:
        obj=json.loads(raw)
        if not isinstance(obj,dict):raise ValueError('Expected JSON evidence object')
        return obj


def _trial(r,task,root,timeout):
    """Only a verified, in-tolerance conclusion can complete a full trial."""
    status=r.get('status')
    if status not in ('complete','failed','stopped','timeout'):
        raise ValueError('Unknown workflow outcome')
    for field in MEASURE:
        if not _finite(r.get(field)) or r[field]<0:
            raise ValueError('Missing or invalid '+field)
    stages=r.get('stages')
    if not isinstance(stages,dict) or set(stages)-set(STAGES):
        raise ValueError('Invalid workflow stages')
    elapsed=r['wallSeconds']
    durations={}
    passed=set()
    measured={}
    for key,s in stages.items():
        if not isinstance(s,dict) or s.get('state') not in ('verified','failed','notRequired'):
            raise ValueError('Unreviewed workflow stage')
        start,end=s.get('startSeconds'),s.get('endSeconds')
        if not (_finite(start) and _finite(end) and 0<=start<=end<=elapsed):
            raise ValueError('Stage outside measured trial')
        if s['state']=='notRequired':
            if (key not in ('recovery','additionalCalculation') or not isinstance(s.get('reason'),str)
                    or not s['reason'].strip()):
                raise ValueError('Missing justification for inapplicable stage')
        if key in ('conclusion','reproduction') and s['state']=='verified':
            # Require a byte-verified, machine-readable extracted quantity
            # instead of trusting a self-reported success flag or error.
            obs=_artifact(root,s,receipt=True)
            if (isinstance(obs,dict) and obs.get('metric')==task['metric']
                    and obs.get('unit')==task['unit'] and _finite(obs.get('value'))):
                measured[key]=obs['value']
        else:
            _artifact(root,s)
        durations[key]=end-start
        if s['state']!='failed':passed.add(key)
    value=measured.get('conclusion')
    replay=measured.get('reproduction')
    error=abs(task['reference']-value) if value is not None else None
    if error is not None and not _finite(error):raise ValueError('Invalid numerical error')
    if elapsed>timeout:status='timeout'
    if status=='complete' and (passed!=set(STAGES) or error is None or error>task['tolerance']
            or replay is None or abs(replay-value)>task['tolerance']
            or abs(replay-task['reference'])>task['tolerance']
            or (root/stages['conclusion']['path']).samefile(root/stages['reproduction']['path'])
            or stages['calculation']['startSeconds']<stages['inputGeneration']['endSeconds']
            or stages['conclusion']['startSeconds']<stages['convergence']['endSeconds']
            or stages['conclusion']['startSeconds']<stages['errorAssessment']['endSeconds']
            or stages['conclusion']['startSeconds']<stages['calculation']['endSeconds']
            or stages['reproduction']['startSeconds']<stages['calculation']['endSeconds']):
        status='unverified'
    return dict(status=status,error=error,durations=durations,states={k:s['state'] for k,s in stages.items()},
                **{key:r[key] for key in MEASURE})


def _aggregate(rows,timeout):
    # Empirical time-to-verified-result CDF. Missing, censored and failed
    # attempts remain in its denominator. Do not sum overlapping stages.
    n=len(rows)
    times=sorted(x['wallSeconds'] for x in rows if x['status']=='complete')
    def quantile(p):
        k=math.ceil(p*n)
        return times[k-1] if k<=len(times) else None
    stages={}
    for key in STAGES:
        durations=[r['durations'][key] for r in rows if key in r.get('durations',{})]
        stages[key]=dict(observed=len(durations),
            verified=sum(r.get('states',{}).get(key)=='verified' for r in rows),
            notRequired=sum(r.get('states',{}).get(key)=='notRequired' for r in rows),
            medianObservedSeconds=statistics.median(durations) if durations else None)
    return dict(planned=n,verified=len(times),completionFraction=len(times)/n,
                outcomes={k:sum(r['status']==k for r in rows)
                          for k in ('complete','unverified','failed','timeout','stopped','missing')},
                medianToVerifiedSeconds=quantile(.5),p95ToVerifiedSeconds=quantile(.95),
                # This is a deadline penalty, never a measured runtime.
                deadlinePenalizedMeanSeconds=(math.fsum(times)+(n-len(times))*timeout)/n,
                resources={k:dict(observed=sum(k in r for r in rows),
                                  observedTotal=math.fsum(r[k] for r in rows if k in r))
                           for k in MEASURE},stages=stages)


def compare_workflows(records,protocol_file,pin):
    """Use a preregistered task × seed × arm matrix, including missing slots."""
    file=Path(protocol_file).resolve()
    raw=file.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=pin:raise ValueError('Protocol differs from independent pin')
    plan=json.loads(raw)
    if (not isinstance(plan,dict) or plan.get('format')!='aether.workflow-evaluation.v1'
            or type(plan.get('fixture'))!=bool or not isinstance(plan.get('tasks'),list)
            or any(plan.get(k) in (None,'',{},[]) for k in _CONTROLS)
            or not _finite(plan['timeout']) or plan['timeout']<=0):
        raise ValueError('Invalid frozen workflow controls')
    seeds=plan.get('seeds')
    if (not isinstance(seeds,list) or not seeds or not all(type(i)==int for i in seeds)
            or len(set(seeds))!=len(seeds)):
        raise ValueError('Register unique integer seeds')
    tasks={}
    for t in plan.get('tasks',[]):
        if (not isinstance(t,dict) or not all(isinstance(t.get(k),str) and t[k].strip() for k in ('task','metric','unit','inputSHA256'))
                or len(t['inputSHA256'])!=64 or set(t['inputSHA256'])-set('0123456789abcdef')
                or t['task'] in tasks or not _finite(t.get('reference'))
                or not _finite(t.get('tolerance')) or t['tolerance']<0):
            raise ValueError('Invalid registered target')
        _artifact(file.parent,dict(path=t.get('inputPath'),sha256=t['inputSHA256']))
        tasks[t['task']]=t
    if not tasks:raise ValueError('Register at least one task')
    slots={(task,i,arm):dict(status='missing') for task in tasks for i in seeds for arm in ARMS}
    for ref in records:
        r=_artifact(file.parent,ref,receipt=True)
        key=r.get('task'),r.get('seed'),r.get('arm')
        if (not isinstance(key[0],str) or type(key[1])!=int or key[2] not in ARMS
               or key not in slots or slots[key]['status']!='missing'):
            raise ValueError('Unplanned or duplicate trial')
        t=tasks[key[0]]
        if (r.get('protocolSHA256')!=pin or r.get('inputSHA256')!=t['inputSHA256']
                or any(not _same(r.get(k),plan[k]) for k in _CONTROLS)):
            raise ValueError('Unmatched workflow control')
        slots[key]=_trial(r,t,file.parent,plan['timeout'])
    if not any(x['status']!='missing' for x in slots.values()):
        raise ValueError('No reviewer receipts. No scores released.')
    groups={arm:_aggregate([row for (_,_,a),row in slots.items() if a==arm],plan['timeout']) for arm in ARMS}
    return dict(scope='fixture only, no AI performance inference' if plan['fixture'] else 'reviewed workflow trials',
                protocolSHA256=pin,arms=groups,
                trials=[dict(task=task,seed=i,arm=a,status=row['status'],absoluteError=row.get('error'),
                             unit=tasks[task]['unit']) for (task,i,a),row in slots.items()])


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('records',type=Path)
    p.add_argument('--protocol',type=Path)
    p.add_argument('--protocol-sha256')
    a=p.parse_args()
    if bool(a.protocol)!=bool(a.protocol_sha256):p.error('Provide both protocol and pin')
    rows=[json.loads(s) for s in a.records.read_text(encoding='utf8').splitlines() if s.strip()]
    answer=compare_workflows(rows,a.protocol,a.protocol_sha256) if a.protocol else compare(rows)
    print(json.dumps(answer,indent=2,allow_nan=False))
