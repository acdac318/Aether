"""Enumerate labelled H/D patterns and recompute stationary Euclidean paths."""
import itertools
from math import comb
from pathlib import Path
import runpy
import time

import numpy as np

_path = runpy.run_path(str(Path(__file__).with_name('instanton.py')))
check = _path['check']


def _permutations(spec, j, s, sites, waters):
    """Only use permutations preserving the actual potential and initial conditions."""
    labels = [s.labels[i] for i in sites]
    moves = spec.get('permutations', [])
    check(type(moves) is list, 'permutations must be an array')
    result = []
    for image in moves:
        check(type(image) is list and all(type(k) is str for k in image)
              and sorted(image) == sorted(labels), 'Expected images of all isotope labels')
        rename = dict(zip(labels, image))
        swap = lambda k: rename.get(k, k)
        def params(c):
            return {k:v for k,v in c.items() if k not in ('label', 'group', 'shiftsA')}
        coords = {c['label']:c for c in j['coordinates']}
        for name, c in coords.items():
            other = coords[swap(name)]
            check(params(c) == params(other) and
                  {swap(k):v for k,v in c.get('shiftsA', {}).items()} == other.get('shiftsA', {}),
                  'Permutation changes potential or mass')
        edges = {tuple(sorted((c['a'], c['b']))):c['strengthEV'] for c in j['couplings']}
        check({tuple(sorted((swap(a),swap(b)))):v for (a,b),v in edges.items()} == edges,
              'Permutation changes coupling')
        check('initialPathA' not in j and
              all({swap(k):v for k,v in row.items()} == row for row in j['seedOffsetsFs']),
              'Symmetry reduction requires invariant seeds')
        check({frozenset(map(swap,p)) for p in waters} == {frozenset(p) for p in waters},
              'Permutation changes water pairings')
        result.append(tuple(labels.index(k) for k in image))
    return result


def _isotope_masks(n,limit):
    """Zero-suppressed decision diagram for subsets of size at most limit.

    The state (remaining sites, D budget) uniquely indexes a suffix family.
    High edges take a D and spend one unit. At zero budget the remaining
    high branches are impossible and all remaining labels are H.
    """
    if n==limit:
        yield from range(1<<n)
        return
    stack=[(n,limit,0)]
    while stack:
        left,k,mask=stack.pop()
        if not k:
            yield mask
        elif left<=k:
            yield from range(mask,mask+(1<<left))
        else:
            bit=1<<(left-1)
            stack.append((left-1,k-1,mask|bit))
            stack.append((left-1,k,mask))


def calculate(job):
    start=time.perf_counter()
    check(type(job) is dict and job.get('kind')=='isotopeSweep' and type(job.get('surface')) is dict
          and set(job)<={'kind','surface','waterPairs','permutations','maxDeuteriums','maxSeconds','memoryMB','cores'},
          'Expected isotopeSweep with an instanton surface')
    j,s=_path['inputs']({**job['surface'],**{k:job[k] for k in ('maxSeconds','cores','memoryMB') if k in job}})
    sites=np.flatnonzero(s.deuterate)
    labels=[s.labels[i] for i in sites]
    n=len(sites)
    check(n>0,'Mark hydrogen coordinates with deuterate')
    limit=job.get('maxDeuteriums',n)
    check(type(limit) is int and 1<=limit<=n,'maxDeuteriums must be between 1 and the number of labelled H sites')
    count=sum(comb(n,k) for k in range(limit+1)) if limit<n else 1<<n
    # Reserve a path solve plus the retained per-orbit diagnostics and full table.
    d=len(s.labels)
    working=(4*d+128)*8*d*j['beadCounts'][-1]
    retained=count*(6144+320*d+1408*len(j['beadCounts']))
    check(working+retained<=j['memoryMB']*1024**2,
          'Pattern list exceeds memory budget. Select fewer sites or increase memoryMB.')
    waters=job.get('waterPairs',[])
    check(type(waters) is list and all(type(w) is list and len(w)==2 and all(k in labels for k in w) for w in waters)
          and len(set(itertools.chain.from_iterable(waters)))==2*len(waters),
          'Water pairs need two distinct labelled sites each')
    moves=_permutations(job,j,s,sites,waters)
    deadline=start+j['maxSeconds']
    entries={}
    representatives=[]
    water_pairs=[(labels.index(a),labels.index(b)) for a,b in waters]
    letters=str.maketrans('01','HD')
    for mask in _isotope_masks(n,limit):
        pattern=format(mask,'0%db'%n).translate(letters)
        if pattern in entries:continue
        seen={pattern}
        stack=[pattern]
        while stack:
            if time.perf_counter()>deadline:raise TimeoutError('Isotope search exceeded maxSeconds')
            cur=stack.pop()
            for p in moves:
                key=''.join(cur[i] for i in p)
                if key not in seen:
                    stack.append(key)
                    seen.add(key)
        mass=s.mass.copy()
        for i,b in zip(sites,pattern):
            if b=='D':mass[i]=_path['DEUTERIUM']
        sol=_path['solve'](s,mass,j,deadline)
        representatives.append(dict(pattern=pattern,multiplicity=len(seen),seed=sol['seed'],
                                    converged=sol['converged'],refinements=sol['refinements'],
                                    synchronicity=sol['synchronicity']))
        for key in sorted(seen):
            if time.perf_counter()>deadline:raise TimeoutError('Isotope expansion exceeded maxSeconds')
            hdo=sum(key[i]!=key[j] for i,j in water_pairs)
            entries[key]=dict(pattern=key,representative=pattern,deuteriums=key.count('D'),
                              hdo=hdo if waters else None,actionOverHbar=sol['actionOverHbar'],
                              converged=sol['converged'])
    # Increasing a mass only adds nonnegative kinetic action to any fixed path.
    # A lighter pattern can therefore not have a larger *minimum*. Compare
    # every resolved subset in O(n 2^n) using a running subset maximum.
    strongest={}
    inversions=[]
    for key,entry in entries.items():
        if entry['converged']:strongest[key]=key
    for i in range(n):
        if time.perf_counter()>deadline:raise TimeoutError('Isotope checks exceeded maxSeconds')
        for key in entries:
            if key[i]!='D':continue
            other=strongest.get(key[:i]+'H'+key[i+1:])
            if other and (key not in strongest or entries[other]['actionOverHbar']>entries[strongest[key]]['actionOverHbar']):
                strongest[key]=other
    for key,other in strongest.items():
        if entries[key]['converged'] and entries[other]['actionOverHbar']>entries[key]['actionOverHbar']+j['actionTolerance']:
            inversions.append([other,key])
    for a,b in inversions:
        entries[a]['converged']=entries[b]['converged']=False
    rows=[]
    reference=entries['H'*n]
    singles=[entries['H'*k+'D'+'H'*(n-k-1)] for k in range(n)]
    for key,entry in sorted(entries.items(),key=lambda item:(item[1]['deuteriums'],item[0])):
        if time.perf_counter()>deadline:raise TimeoutError('Isotope table exceeded maxSeconds')
        delta=nonadditive=None
        if reference['converged'] and entry['converged']:
            delta=entry['actionOverHbar']-reference['actionOverHbar']
            chosen=[one for one,b in zip(singles,key) if b=='D']
            if all(o['converged'] for o in chosen):
                nonadditive=delta-sum(o['actionOverHbar']-reference['actionOverHbar'] for o in chosen)
        entry.update(deltaAction=delta,nonadditiveAction=nonadditive)
        rows.append([key,entry['deuteriums'],entry['hdo'],entry['actionOverHbar'],delta,
                     nonadditive,entry['converged'],entry['representative']])
    groups=[]
    for d in range(limit+1):
        if time.perf_counter()>deadline:raise TimeoutError('Isotope ranges exceeded maxSeconds')
        valid=[r for r in rows if r[1]==d and r[6]]
        if not valid:continue
        low=min(valid,key=lambda r:r[3])
        high=max(valid,key=lambda r:r[3])
        groups.append(dict(deuteriums=d,lowest=low[0],highest=high[0],minAction=low[3],
                           maxAction=high[3],spread=high[3]-low[3],resolved=len(valid)))
    converged=all(r[6] for r in rows)
    chart=None
    if converged:
        chart=dict(x=list(range(limit+1)),xLabel='Number of D sites',yLabel='Action / ħ',
                   series=[dict(label=k,values=[g[k] for g in groups]) for k in ('minAction','maxAction')])
    warnings=['Model coordinates and supplied permutations. The action alone gives neither a splitting nor a rate.']
    if limit<n:warnings.append('Only configurations with at most %d D sites were requested. Full D was not evaluated.'%limit)
    if inversions:warnings.append('Minimum action decreased after increasing masses. Check competing paths in massInversions.')
    if not converged:warnings.append('Unresolved paths excluded from ranges. Increase bead resolution or check starting paths.')
    return dict(kind='isotopeSweep',format='aether.isotope-sweep.v1',settings=job,engine='Aether · H/D',
                summary=f'{count} H/D patterns · {len(representatives)} path calculations',
                siteLabels=labels,patterns=count,solves=len(representatives),representatives=representatives,
                groups=groups,massInversions=inversions,converged=converged,physicalConvergence='unresolved',warnings=warnings,
                fullDActionChange=entries['D'*n]['deltaAction'] if limit==n else None,
                table=dict(columns=['H/D','D','HDO','S / ħ','ΔS / ħ','Nonadditive','Resolved','Representative'],rows=rows),
                chart=chart)

