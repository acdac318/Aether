"""Screen supplied numerical evidence. No engine calls, submissions or external I/O."""
import math
from statistics import median

METRICS=('population','energyKJMol')


def check(ok, why):
    if not ok:
        raise ValueError(why)


def schema(data, required, optional=()):
    check(type(data) is dict and set(required)<=data.keys()<=set(required)|set(optional),
          'Expected '+', '.join(required)+' with optional '+', '.join(optional))


def num(value):
    check(type(value) in (float,int) and math.isfinite(value) and abs(value)<1e16,'Expected a finite physical number')
    return float(value)


def integer(value, hi=1000000):
    check(type(value) is int and 1<=value<=hi,f'Expected an integer between 1 and {hi}')
    return value


def sequence(data, lo, hi):
    check(type(data) is list and lo<=len(data)<=hi,f'Expected a list of length {lo}–{hi}')
    return data


def vector(values, n=None):
    return [num(x) for x in sequence(values,n or 1,n or 1024)]


def name(value):
    check(isinstance(value,str) and 0<len(value.strip())<=500,'Expected a nonempty identifier')
    return value


def report(warnings, **values):
    return dict(status='unresolved' if warnings else 'screened',warnings=warnings,**values)


def observables(spec, tol):
    import numpy as np
    schema(spec,('gradientHaBohr','hessianHaBohr2','sensitivities'))
    g=np.array(vector(spec['gradientHaBohr']))
    n=len(g)
    h=np.array([vector(row,n) for row in sequence(spec['hessianHaBohr2'],n,n)])
    d=spec['sensitivities']
    check(type(d) is dict and d and d.keys()<=tol.keys(),'Supply metric derivatives per bohr')
    deriv={k:np.array(vector(v,n)) for k,v in d.items()}
    check(np.allclose(h,h.T,atol=1e-12,rtol=1e-9),'Hessian must be symmetric')
    h=(h+h.T)*.5
    lam,q=np.linalg.eigh(h)
    info=dict(minCurvatureHaBohr2=float(lam[0]),maxCurvatureHaBohr2=float(lam[-1]),
              gradientNormHaBohr=float(np.linalg.norm(g)))
    if lam[0]<=max(1e-10,1e-9*lam[-1]):
        return report(['Hessian is not reliably positive definite in the supplied subspace. '
                       'Project constrained and rigid modes or investigate instability.'],**info)
    # H dx = -g/2. This estimates a true residual change at the current
    # geometry, not the effect of merely editing an optimizer threshold.
    dx=q@((q.T@g)*(-.5/lam))
    flags=[]
    if float(np.linalg.norm(dx))>.1:
        flags.append('Half-gradient displacement exceeds 0.1 bohr. Check the linearization at a new geometry.')
    change={}
    for metric,a in deriv.items():
        delta=float(a@dx)
        change[metric]=dict(halfChange=delta,toStationaryChange=2*delta,
                            halfWithinTolerance=abs(delta)<=tol[metric],
                            stationaryWithinTolerance=abs(2*delta)<=tol[metric],
                            tolerance=tol[metric])
        if abs(2*delta)>tol[metric]:
            flags.append(metric+' may still change beyond tolerance before stationarity.')
    return report(flags,**info,halfDisplacementBohr=dx.tolist(),
                  halfGradientNormHaBohr=float(np.linalg.norm(g+h@dx)),
                  halfQuadraticEnergyChangeKJMol=float(g@dx+.5*dx@h@dx)*2625.49963948,
                  changes=change)


def regions(spec,tol):
    schema(spec,('protocol','regions'))
    protocol=name(spec['protocol'])
    rows=sequence(spec['regions'],2,128)
    table=[]
    names=set()
    for row in rows:
        schema(row,('name','atomIds',*METRICS))
        ids=sequence(row['atomIds'],1,100000)
        atoms={integer(i,1000000000) for i in ids}
        label=name(row['name'])
        check(label not in names and len(ids)==len(atoms),'Duplicate region name or QM atom')
        names.add(label)
        table.append((atoms,label,{k:num(row[k]) for k in METRICS}))
    table.sort(key=lambda t:len(t[0]))
    check(all(a[0]<b[0] for a,b in zip(table,table[1:])),'Expected strictly nested QM atom sets')
    low=table[-1][2].copy()
    high=low.copy()
    result=[]
    chosen=None
    for ids,label,vals in reversed(table):
        for k in METRICS:
            low[k]=min(low[k],vals[k])
            high[k]=max(high[k],vals[k])
        spread={k:high[k]-low[k] for k in METRICS}
        ok=bool(result) and all(spread[k]<=tol[k] for k in METRICS)
        if ok:
            chosen=label
        result.append(dict(name=label,atoms=len(ids),differenceFromLargest={k:vals[k]-table[-1][2][k] for k in METRICS},
                           envelope=spread,withinTolerance=ok))
    return report([] if chosen else ['No smaller tested region is within tolerance across all larger regions.'],
                  protocol=protocol,smallest=chosen,reference=table[-1][1],comparison=result[::-1])


def families(spec,tol):
    import numpy as np
    from scipy.optimize import linear_sum_assignment
    defaults=dict(minOverlap=.8,maxSpinChange=.2,maxChargeChange=.1,ambiguity=.02)
    schema(spec,('steps',),defaults)
    limits={k:num(spec.get(k,v)) for k,v in defaults.items()}
    check(min(limits.values())>=0 and 0<limits['minOverlap']<=1 and limits['ambiguity']<=1,
          'Invalid tracking thresholds')
    flags=[]
    branches=[]
    events=[]
    last=None
    direction=0
    size=None
    for index,step in enumerate(sequence(spec['steps'],2,512)):
        schema(step,('coordinate','states')+(('overlaps',) if index else ()))
        coord=num(step['coordinate'])
        states=sequence(step['states'],1,16)
        current=[]
        labels=set()
        for state in states:
            schema(state,('id','converged','energyKJMol','spin','charge'))
            label=name(state['id'])
            check(label not in labels and type(state['converged']) is bool,'Check state labels and convergence flags')
            labels.add(label)
            spin=vector(state['spin'],size)
            size=len(spin)
            current.append(dict(id=label,energyKJMol=num(state['energyKJMol']),spin=spin,
                                charge=vector(state['charge'],size),converged=state['converged']))
        good=[j for j,s in enumerate(current) if s['converged']]
        if len(good)<len(current):
            flags.append(f'Step {index} contains incomplete SCF solutions. Excluded from matching.')
        order=sorted(good,key=lambda j:current[j]['energyKJMol'])
        if len(order)>1 and current[order[1]]['energyKJMol']-current[order[0]]['energyKJMol']<=tol['energyKJMol']:
            flags.append(f'Step {index} has unresolved lowest-state ordering.')
        tracked={}
        links=[]
        ambiguous=False
        if index:
            delta=coord-last
            direction=direction or delta
            check(delta*direction>0,'Scan coordinates must be strictly monotone')
            n,m=len(previous),len(states)
            overlaps=[vector(row,m) for row in sequence(step['overlaps'],n,n)]
            # Enough dummy assignments to leave any number of roots unmatched.
            # Each eligible edge earns a bonus larger than all possible overlap gains.
            score=np.zeros((n,m+n))
            details={}
            for i,a in enumerate(previous):
                for j,b in enumerate(current):
                    ov=abs(overlaps[i][j])
                    check(ov<=1+1e-10,'Normalized overlaps required')
                    ds,dc=(max(abs(x-y) for x,y in zip(a[k],b[k])) for k in ('spin','charge'))
                    if i in old and j in good and ov>=limits['minOverlap'] and ds<=limits['maxSpinChange'] and dc<=limits['maxChargeChange']:
                        score[i,j]=n+1+ov
                        details[i,j]=dict(source=a['id'],target=b['id'],overlap=ov,maxSpinChange=ds,maxChargeChange=dc)
            rows,cols=linear_sum_assignment(-score)
            best=float(score[rows,cols].sum())
            for i,j in zip(rows.tolist(),cols.tolist()):
                if not score[i,j]:
                    continue
                alternate=score.copy()
                alternate[i,j]=0
                rr,cc=linear_sum_assignment(-alternate)
                margin=best-float(alternate[rr,cc].sum())
                certain=margin>limits['ambiguity']+1e-12
                links.append(dict(**details[i,j],assignmentMargin=margin,accepted=certain))
                if certain:
                    tracked[j]=old[i]
                else:
                    ambiguous=True
            if ambiguous:
                flags.append(f'Step {index} has competing overlap assignments. Uncertain links were split.')
            if len(tracked)<max(len(old),len(good)):
                flags.append(f'Step {index} has a missing or newly appearing SCF branch.')
        for j in good:
            if j not in tracked:
                tracked[j]=len(branches)+1
                branches.append(dict(branch=tracked[j],points=[]))
            branches[tracked[j]-1]['points'].append(dict(step=index,coordinate=coord,**current[j]))
        ground=tracked[order[0]] if order else None
        changed=bool(index and ground and previous_ground and ground!=previous_ground)
        events.append(dict(coordinate=coord,lowestBranch=ground,lowestBranchChanged=changed,links=links))
        previous,previous_ground,old,last=current,ground,tracked,coord
    return report(flags,branches=branches,steps=events,thresholds=limits)



def resources(spec,_tol):
    schema(spec,('jobs','totalCores','maxCPUHours','profiles'),('totalMemoryMB',))
    count=integer(spec['jobs'],256)
    cpu=integer(spec['totalCores'])
    memory=integer(spec.get('totalMemoryMB',1),1000000000)
    budget=num(spec['maxCPUHours'])*3600
    check(budget>0,'Expected positive CPU-hour budget')
    options=[]
    profiles=[]
    for row in sequence(spec['profiles'],1,16):
        schema(row,('cores','seconds')+(('memoryMB',) if 'totalMemoryMB' in spec else ()))
        c=integer(row['cores'])
        samples=vector(row['seconds'])
        check(min(samples)>0,'Expected positive measured run times')
        capacity=cpu//c
        if 'totalMemoryMB' in spec:
            capacity=min(capacity,memory//integer(row['memoryMB'],1000000000))
        sec=max(samples)
        profiles.append(dict(cores=c,capacity=capacity,observations=len(samples),medianSeconds=median(samples),
                             planningSeconds=sec,estimatedJobsPerHour=capacity*3600/sec))
        for width in range(1,min(capacity,count)+1):
            options.append((width,width*c*sec,sec,c,len(profiles)-1))
    # Pareto frontier over total reserved core-seconds and wall seconds.
    # This applies to homogeneous jobs and synchronized waves only.
    states=[[(0.,0.,None)]]
    for k in range(1,count+1):
        candidates=[]
        for width,cost,sec,c,profile in options:
            if width>k:
                continue
            for spent,wall,back in states[k-width]:
                if spent+cost>budget:
                    break
                candidates.append((spent+cost,wall+sec,(back,profile,width)))
                check(len(candidates)<=250000,'Split this large scheduling problem into smaller batches')
        frontier=[]
        for pair in sorted(candidates,key=lambda x:x[:2]):
            if not frontier or pair[1]<frontier[-1][1]:
                frontier.append(pair)
        states.append(frontier)
        if not frontier:
            return report(['Requested jobs do not fit measured CPU-time or capacity limits.'],
                          affordableJobs=k-1,profiles=profiles,waves=[])
    spent,wall,cursor=states[count][-1]
    waves=[]
    while cursor:
        cursor,profile,width=cursor
        p=profiles[profile]
        waves.append(dict(profile=profile,jobs=width,coresPerJob=p['cores'],seconds=p['planningSeconds']))
    waves.sort(key=lambda v:-v['jobs'])
    return report([],profiles=profiles,waves=waves,estimatedWallSeconds=wall,estimatedCPUHours=spent/3600,
                  remainingCPUHours=(budget-spent)/3600,requestedJobs=count)


def evaluate(evidence, accuracy):
    """Return JSON-native results for supplied sections. Malformed input raises ValueError."""
    routes=dict(observables=observables,qmRegions=regions,scfFamilies=families,resources=resources)
    schema(evidence,(),routes)
    schema(accuracy,METRICS)
    tol={key:num(accuracy[key]) for key in METRICS}
    check(min(tol.values())>0,'Positive tolerances required')
    results={}
    flags=[]
    for key,handler in routes.items():
        if key in evidence:
            results[key]=handler(evidence[key],tol)
            flags.extend(key+' · '+reason for reason in results[key]['warnings'])
    if not results:
        flags.append('No independent evidence supplied.')
    return report(flags,format='aether.research-evidence.v1',accuracy=tol,**results)

