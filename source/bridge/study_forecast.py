"""Optional local, bounded Study forecast. Never selects a solver or authorizes work."""
import math
from collections import Counter

WINDOW=128
K=24
MIN_OBSERVATIONS=3


def _descriptor(q,checks,digest):
    # Charge, spin, solver, resource limits, basis and all explicit numerical
    # options are strata, not tunable features. Only geometry may differ.
    if q.get('kind')!='pyscf':
        return None
    s=checks['molecular_spec'](q)
    opts=s['pyscf']
    if (opts.get('device','cpu')!='cpu' or opts.get('customBases') or opts.get('basisMap')
        or opts.get('ecpMap') or opts.get('ecp') not in (None,'none')):
        return None
    s.pop('name',None)
    atoms=s.pop('atoms')
    counts=Counter(a['el'] for a in atoms)
    elements=checks['_library']('jobs')['ALL_ELEMENTS']
    electrons=sum((elements.index(el)+1)*n for el,n in counts.items())-s['charge']
    if electrons<1 or not atoms:
        return None
    return digest(s),counts,len(atoms),electrons


def _distance(a,b):
    # Atom and electron counts are size proxies, not AO dimensions. Refuse
    # extrapolation outside a local neighborhood, even with many samples.
    if a[0]!=b[0]:
        return None
    ratios=[max(x,y)/min(x,y) for x,y in zip(a[2:],b[2:])]
    if max(ratios)>1.5:
        return None
    different=sum(abs(a[1][el]-b[1][el]) for el in a[1].keys()|b[1].keys())
    return sum(math.log(r) for r in ratios)+different/(a[2]+b[2])


def _number(x):
    return type(x) in (float,int) and 0<x<1.e30


def _upper(values,p,n):
    # Unknown time to a usable result after a failure is treated as unbounded.
    # Do not report a successful-only percentile if the tail is unidentified.
    i=math.ceil(n*p)-1
    return sorted(values)[i] if 0<=i<len(values) else None


def _summary(neighbors,deadline):
    selected=sorted(neighbors,key=lambda item:item[0])[:K]
    n=len(selected)
    times=[dt for _,_,ok,dt,_,_ in selected if ok and _number(dt) and dt<=deadline]
    peaks=[peak for _,_,_,_,peak,_ in selected if _number(peak)]
    success=len(times)
    result=dict(model='local-neighbors-v1',scope='PySCF CPU single-worker launches, same calculation settings and versions',
        historyWindow=WINDOW,neighbors=n,successesInTime=success,
        failuresOrExclusions=sum(not ok for _,_,ok,_,_,_ in selected),
        budgetOrTimeout=sum(censored for *_,censored in selected),
        deadlineSeconds=deadline,ids=[x[1] for x in selected],medianSeconds=None,p90Seconds=None,
        peakSampleCount=len(peaks),p90PeakMiB=None,observedSuccessRate=None,confidence='insufficient',
        rule='One attempt. Failures, deadlines and missing timings count as no usable result. Unidentified quantiles are null.')
    if n<MIN_OBSERVATIONS:
        result['reason']='Fewer than three comparable attempts. Run a local pilot under the requested settings.'
        return result
    result.update(medianSeconds=_upper(times,.5,n),p90Seconds=_upper(times,.9,n),
        observedSuccessRate=success/n,p90PeakMiB=_upper(peaks,.9,n),
        confidence='descriptive only',maxDistance=selected[-1][0],
        reason='Nearest atom counts, electron counts and compositions. Execution history is not a calibrated probability.')
    return result


def forecasts(queries,records,env,timeout,checks,digest):
    """Consume a verified row iterator once. Keep descriptors, never wavefunctions."""
    targets=[]
    for q in queries:
        try:
            if q.get('kind')=='pyscf':
                checks['preflight'](q)
            target=_descriptor(q,checks,digest)
            deadline=q.get('maxSeconds',timeout)
            if type(deadline)!=int or not 0<deadline<=timeout:
                raise ValueError('Check requested timeout')
        except (TypeError,KeyError,ValueError,IndexError,AttributeError,OverflowError):
            targets.append(dict(confidence='unavailable',reason='Check molecular inputs or timeout with preflight.'))
            continue
        if target is None:
            targets.append(dict(confidence='unavailable',reason='Only standard PySCF CPU jobs are supported.'))
        else:
            targets.append((target,deadline))
    keys={x[0][0] for x in targets if type(x) is tuple}
    samples=[]
    if keys:
        for row in records:
            if (row['versions']!=env or 'workerPoint' in row or row.get('failureClass')=='input'
                or row['status'] not in ('complete','failed','excluded')):
                continue
            try:
                desc=_descriptor(row['input'],checks,digest)
            except (TypeError,ValueError,KeyError,AttributeError,IndexError,OverflowError):
                continue
            if desc is None or desc[0] not in keys:
                continue
            ok=(row['status']=='complete' and not checks['rejection'](row['input'],row['result']))
            budget=row.get('failureClass')=='budget' or checks['classify'](row.get('error',''))=='budget'
            peak=(row.get('timing') or {}).get('peakMiB')
            samples.append((desc,row['id'],ok,row.get('wallSeconds'),peak,budget))
    out=[]
    for item in targets:
        if type(item) is dict:
            out.append(item)
            continue
        target,deadline=item
        near=[]
        for desc,*values in samples:
            distance=_distance(target,desc)
            if distance is not None:
                near.append((distance,*values))
        out.append(_summary(near,deadline))
    return out
