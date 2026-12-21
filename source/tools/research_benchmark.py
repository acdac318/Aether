"""Compare completed trials. No model API invocation and no inferred scores."""
import argparse, json, math, statistics, csv, sys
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
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('records',type=Path)
    a=p.parse_args()
    print(json.dumps(compare([json.loads(s) for s in a.records.read_text(encoding='utf8').splitlines() if s.strip()]),indent=2,allow_nan=False))
