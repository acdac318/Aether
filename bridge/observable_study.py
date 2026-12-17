"""Adaptive fixed-metric nuclear grid and adversarial audits for a population contrast."""
from pathlib import Path
import math
import time
import runpy
import hashlib
import json
import numpy as np
from scipy.linalg import eigh,cho_factor,cho_solve
from scipy.special import logsumexp

KBT=8.617333262145e-5
HB2=0.00209007964  # hbar²/(2u), eV Å²
KJMOL=96.48533212


def load(name):
    return runpy.run_path(str(Path(__file__).with_name(name+'.py')))


def check(ok,why):
    if not ok:raise ValueError(why)


def scalar(x,lo,hi):
    return type(x) in (float,int) and lo<=x<=hi


def kinetic(shape,steps,g):
    # Constant inverse metric including mixed derivatives. Exterior Dirichlet nodes.
    ops=[];first=[]
    for i,(n,dx) in enumerate(zip(shape,steps)):
        plus=np.diag(np.ones(n-1),1)
        def spread(x):
            if len(shape)==1:return x
            return np.kron(x,np.eye(shape[1])) if not i else np.kron(np.eye(shape[0]),x)
        ops.append(spread((2*np.eye(n)-plus-plus.T)/dx**2))
        first.append(spread((plus-plus.T)/(2*dx)))
    t=sum(g[i,i]*a for i,a in enumerate(ops))
    if len(shape)==2:t-=2*g[0,1]*first[0]@first[1]
    return HB2*t


def solve(t,v,indicator,kt):
    h=t+np.diag(v)
    e,u=eigh(h,driver='evd')
    weights=-(e-e[0])/kt
    p=np.exp(weights-logsumexp(weights))
    density=(u*u)@p
    pop=float(density@indicator)
    # Frechet derivative of the normalized thermal trace, with coincident levels.
    delta=e[:,None]-e
    slope=np.divide(p[:,None]-p,delta,out=-(p[:,None]+p)/(2*kt),where=abs(delta)>1e-10*kt)
    a=u.T@(indicator[:,None]*u)
    deriv=np.sum((u@(slope*a))*u,axis=1)+density*pop/kt
    return dict(population=pop,splittingMeV=float(1000*(e[1]-e[0])),
                density=density,derivative=deriv,groundEV=float(e[0]))


def select_records(condition,n):
    check(set(condition)<={'name','branch','records','baselineEV','costCPUHours','auditEV','pointCostsCPUHours'},'Unknown surface field')
    target=condition['branch']
    seen={};rejected=[];alternatives=[];conflicts=[]
    for i,r in enumerate(condition['records']):
        check(type(r.get('index')) is int and 0<=r['index']<n,'Point index outside grid')
        if r.get('scfConverged') is not True or not r.get('branch') or not scalar(r.get('energyEV'),-1e8,1e8):
            rejected.append(i);continue
        if r['branch']!=target:alternatives.append(i);continue
        # A rejected optimization step with a converged, labelled SCF is still useful.
        ix=r['index']
        if ix in seen and abs(seen[ix]-r['energyEV'])>1e-7:conflicts.append(ix)
        seen[ix]=r['energyEV']
    for ix in conflicts:seen.pop(ix,None)
    check(len(seen)>=3,'Need at least three consistent labelled observations per surface')
    return seen,dict(excluded=rejected,otherBranches=alternatives,conflictingIndices=sorted(set(conflicts)))


def posterior(k,base,seen,noise):
    ids=sorted(seen)
    factor=cho_factor(k[np.ix_(ids,ids)]+noise**2*np.eye(len(ids)))
    cross=k[:,ids]
    dc=np.array([seen[i]-base[i] for i in ids])
    mean=base+cross@cho_solve(factor,dc)
    cov=k-cross@cho_solve(factor,cross.T)
    return mean,(cov+cov.T)/2



def mixture(kernels,base,seen,noise):
    # Recompute evidence only from actually observed labels on this branch.
    if len(kernels)==1:
        v,cov=posterior(kernels[0],base,seen,noise)
        return v,cov,[1.],0.
    ids=sorted(seen)
    delta=np.array([seen[i]-base[i] for i in ids])
    means=[];covariances=[];logs=[]
    for k in kernels:
        f=cho_factor(k[np.ix_(ids,ids)]+noise**2*np.eye(len(ids)))
        x=cho_solve(f,delta)
        logs.append(-.5*(delta@x)-np.log(np.diag(f[0])).sum())
        cross=k[:,ids]
        means.append(base+cross@x)
        covariances.append(k-cross@cho_solve(f,cross.T))
    weights=np.exp(np.array(logs)-logsumexp(logs))
    mean=weights@np.asarray(means)
    residual=np.asarray(means)-mean
    disagreement=residual.T@(weights[:,None]*residual)
    cov=sum(w*m for w,m in zip(weights,covariances))+disagreement
    return mean,(cov+cov.T)/2,weights.tolist(),float(np.sqrt(disagreement.diagonal().max()))


def diversify(candidates,contexts,j,budget):
    # Gaussian conditioning with a frozen thermal derivative. No hypothetical label is fitted.
    selected=[]
    for _ in range(j['batchSize']):
        for idx,(cov,d,rho) in enumerate(contexts):
            diag=np.maximum(np.diag(cov),0.)
            gain=(cov@d)**2/(diag+j['noiseEV']**2)
            # Preserve edge coverage even when thermal probability is negligible.
            energy_gain=diag**2/(diag+j['noiseEV']**2)
            utility=gain/j['populationTolerance']**2+energy_gain*(KJMOL/j['energyToleranceKJMol'])**2*(1+rho)
            for key,point in candidates[idx].items():
                point.update(score=float(utility[key]/point['costCPUHours']),populationVarianceGain=float(gain[key]))
        best=max((p for group in candidates for p in group.values() if p['costCPUHours']<=budget+1e-12),
                 key=lambda p:p['score'],default=None)
        if best is None or best['score']<=0:break
        selected.append(best);budget-=best['costCPUHours']
        a=best['surface'];ix=best['index']
        del candidates[a][ix]
        cov=contexts[a][0];col=cov[:,ix].copy()
        cov-=np.outer(col,col)/(max(0.,col[ix])+j['noiseEV']**2)
    return selected


def calculate(job):
    start=time.perf_counter()
    defaults=dict(cores=1,memoryMB=1024,maxSeconds=600,temperatureK=300,massesU=[1.007825,2.014102],
        populationTolerance=.01,energyToleranceKJMol=.2,noiseEV=.00001,priorSigmaEV=.025,budgetCPUHours=10.,
        batchSize=4,maxRounds=8,kernelScales=[1.],diverseBatch=False,encoding={},evidence={},cutA=0.,controls=[])
    check(job.get('kind')=='observableStudy' and set(job)<=set(defaults)|{'kind','axesA','lengthsA','metric','question','surfaces','synthetic','replay'},
          'Check observableStudy settings')
    j={**defaults,**job}
    for key,lo,hi in [('cores',1,32),('memoryMB',256,65536),('maxSeconds',1,2**53-1),('batchSize',1,48),('maxRounds',1,64)]:
        check(type(j[key]) is int and lo<=j[key]<=hi,'Check '+key)
    for key,lo,hi in [('temperatureK',1,3000),('noiseEV',1e-9,.1),('priorSigmaEV',1e-6,10),('budgetCPUHours',0,1e8),
                       ('populationTolerance',1e-7,1),('energyToleranceKJMol',1e-6,1e4),('cutA',-100,100)]:
        check(scalar(j[key],lo,hi),'Check '+key)
    check(type(j.get('synthetic',False)) is bool and type(j.get('replay',False)) is bool and type(j['encoding']) is dict,'Check mode and encoding')
    axes=j['axesA']
    check(type(axes) is list and len(axes) in (1,2) and len(axes)==len(j['lengthsA']),'Use q or q,R axes and kernel lengths')
    for axis,scale in zip(axes,j['lengthsA']):
        check(type(axis) is list and 3<=len(axis)<=401 and all(scalar(x,-100,100) for x in axis) and
              np.diff(axis).min()>1e-5 and np.ptp(np.diff(axis))<1e-9 and scalar(scale,1e-5,30),'Use uniform increasing axes in angstrom')
    shape=tuple(map(len,axes))
    n=math.prod(shape)
    check(n<=441 and type(j['surfaces']) is list and len(j['surfaces'])==2,'Use at most 441 points and two surfaces A, B')
    check(len(j['massesU'])==2 and all(scalar(x,.1,500) for x in j['massesU']) and j['massesU'][1]>j['massesU'][0],'Enter increasing light and heavy masses')
    coords=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(n,-1)
    x=coords[:,0]-j['cutA']
    side=np.where(abs(x)<1e-10,.5,(x>0).astype(float))
    check(side.min()==0 and side.max()==1,'The partition must cut the grid')
    scale=np.array(j['lengthsA'])
    scales=j['kernelScales']
    check(type(j['diverseBatch']) is bool and type(scales) is list and 1<=len(scales)<=6 and
          all(scalar(z,.1,10) for z in scales) and len(set(scales))==len(scales),'Use 1–6 distinct positive kernel multipliers and a boolean batch policy')
    radius2=np.sum(((coords[:,None]-coords)/scale)**2,axis=2)
    kernels=[j['priorSigmaEV']**2*np.exp(-.5*radius2/(z*z)) for z in scales]
    kt=KBT*j['temperatureK']
    masses=[];ts=[]
    check(j['metric'].get('isotopeAtom') is not None,'Specify the isotope substitution index')
    for m in j['massesU']:
        metric=load('coordinate_metric')['metric'](j['metric'],m)
        check(len(metric['inverseMass'])==len(axes),'Grid and coordinate dimension disagree')
        masses.append(metric)
        ts.append(kinetic(shape,[a[1]-a[0] for a in axes],np.array(metric['inverseMass'])))
    warnings=['Finite uniform grid, local constant mass metric and hard walls. Repeat with wider and finer grids.',
              'Kernel uncertainty is a local linear estimate. A fit or a small residual does not certify physical accuracy.']
    if j.get('replay'):
        check(all('auditEV' in a for a in j['surfaces']),'Replay requires complete reference grids')
        warnings.append('Adaptive replay of archived reference grids. Point counts indicate potential savings. No new electronic jobs launched.')
    if j.get('synthetic'):warnings.insert(0,'Synthetic controls, no PSII structure or measured energies. Costs are illustrative.')
    surfaces=[];spent=0.;rounds=[];priorities=[];audit=[]
    for a in j['surfaces']:
        seen,diagnostics=select_records(a,n)
        check(scalar(a['costCPUHours'],1e-10,1e8),'Provide a measured or estimated marginal cost')
        if 'pointCostsCPUHours' in a:
            costs=a['pointCostsCPUHours']
            check(type(costs) is list and len(costs)==n and all(scalar(z,1e-10,1e8) for z in costs),'Invalid per-point CPU hours')
        for k in ['baselineEV','auditEV']:
            if k not in a:continue
            check(len(a[k])==n and all(scalar(z,-1e8,1e8) for z in a[k]),'Check surface dimensions and units')
        surfaces.append((seen,diagnostics,np.array(a['baselineEV'])))
        if diagnostics['conflictingIndices']:warnings.append('Multiple geometries or energies at the same coordinate. Separate the branches.')
    def check_time():
        if time.perf_counter()-start>j['maxSeconds']:raise TimeoutError('Observable study deadline exceeded')
    for step in range(j['maxRounds']+1):
        estimates=[];unseen=[];contexts=[];fits=[];var=0.;worst=0.
        for idx,(seen,diagnostics,base) in enumerate(surfaces):
            check_time()
            a=j['surfaces'][idx]
            v,cov,weights,spread=mixture(kernels,base,seen,j['noiseEV'])
            fits.append(dict(weights=weights,maxBetweenModelSDEV=spread))
            results=[solve(t,v,side,kt) for t in ts]
            d=results[0]['derivative']-results[1]['derivative']
            var+=max(0.,float(d@cov@d))
            diag=np.maximum(np.diag(cov),0.)
            worst=max(worst,float(np.sqrt(diag.max()))*KJMOL)
            contexts.append((cov,d,results[0]['density']+results[1]['density']))
            change=cov@d
            score=(change**2/(diag+j['noiseEV']**2)/j['populationTolerance']**2+
                diag*(KJMOL/j['energyToleranceKJMol'])**2*(results[0]['density']+results[1]['density']))/a['costCPUHours']
            for ix in range(n):
                if ix not in seen and ix not in diagnostics['conflictingIndices']:
                    cost=a['pointCostsCPUHours'][ix] if 'pointCostsCPUHours' in a else a['costCPUHours']
                    unseen.append(dict(surface=idx,index=ix,pointA=coords[ix].tolist(),score=float(score[ix]*a['costCPUHours']/cost),
                        probabilityWeight=float(results[0]['density'][ix]+results[1]['density'][ix])/2,
                        costCPUHours=cost,branch=a['branch']))
            estimates.append((v,results))
        delta=[r[0]['population']-r[1]['population'] for _,r in estimates]
        contrast=delta[1]-delta[0]
        rounds.append(dict(round=step,points=sum(len(s[0]) for s in surfaces),costCPUHours=spent,
                           contrast=contrast,kernelFits=fits,linearizedSD=math.sqrt(var),maxEnergySDKJMol=worst))
        priorities=[];budget=j['budgetCPUHours']-spent
        if j['diverseBatch']:
            groups=[{u['index']:u for u in unseen if u['surface']==idx} for idx in range(2)]
            priorities=diversify(groups,contexts,j,budget)
        else:
            for item in sorted(unseen,key=lambda q:-q['score']):
                if len(priorities)>=j['batchSize']:break
                if item['costCPUHours']<=budget+1e-12:
                    priorities.append(item);budget-=item['costCPUHours']
        # Active replay reveals only selected grid entries. Real requests return the next batch for review.
        if (step==j['maxRounds'] or not priorities or not (j.get('synthetic') or j.get('replay')) or
            not all('auditEV' in a for a in j['surfaces']) or
            (2*math.sqrt(var)<j['populationTolerance'] and 2*worst<j['energyToleranceKJMol'])):break
        for item in priorities:
            i=item['surface'];ix=item['index']
            surfaces[i][0][ix]=j['surfaces'][i]['auditEV'][ix]
            spent+=item['costCPUHours']
        rounds[-1]['selected']=priorities
    encoding=load('nuclear_encoding')['encode']
    details=[];rows=[];curves=[]
    for i,(v,results) in enumerate(estimates):
        a=j['surfaces'][i];seen,diag,_=surfaces[i]
        one=dict(name=a['name'],branch=a['branch'],diagnostics=diag,observations=len(seen),posteriorEV=v.tolist(),isotopes=[])
        if 'auditEV' in a:
            ref=np.array(a['auditEV'])
            held=[ix for ix in range(n) if ix not in seen]
            check(max(abs(ref[ix]-y) for ix,y in seen.items())<=1e-6,'Reference conflicts with labelled observations')
            audit.append(dict(referenceDelta=float(solve(ts[0],ref,side,kt)['population']-solve(ts[1],ref,side,kt)['population']),
                              heldOut=len(held),maxErrorKJMol=float(abs(ref[held]-v[held]).max())*KJMOL if held else None))
        for b,r in enumerate(results):
            check_time()
            label=('AB'[i]+' · '+str(j['massesU'][b])+' u')
            encoded=encoding(ts[b]+np.diag(v),side,j['temperatureK'],j['populationTolerance']/8,j['encoding'])
            marginal=r['density'].reshape(shape).reshape(shape[0],-1).sum(axis=1)
            curves.append(dict(label=label,values=marginal.tolist()))
            boundary=np.zeros(shape,bool)
            for axis in range(len(shape)):
                tmp=np.swapaxes(boundary,0,axis)
                tmp[[0,-1]]=True
            leak=float(r['density'][boundary.ravel()].sum())
            if leak>.005:warnings.append(label+' · non-negligible probability at the grid edge.')
            rows.append([label,r['population'],r['splittingMeV'],leak,encoded['qubits'],encoded['status']])
            one['isotopes'].append(dict(**{k:v.tolist() if isinstance(v,np.ndarray) else v for k,v in r.items()},encoding=encoded,boundaryProbability=leak))
        details.append(one)
    reference=audit[1]['referenceDelta']-audit[0]['referenceDelta'] if len(audit)==2 else None
    evidence=load('research_evidence')['evaluate'](j['evidence'],dict(population=j['populationTolerance'],energyKJMol=j['energyToleranceKJMol'])) if j['evidence'] else None
    if evidence:warnings.extend(evidence['warnings'])
    tests=[]
    for q in j['controls']:
        # Expected information for two normal likelihoods with shared noise, in nats per CPU hour.
        check(set(q)=={'name','predictionA','predictionB','sigma','costCPUHours'} and all(scalar(q[k],-1e6,1e6) for k in ('predictionA','predictionB'))
              and scalar(q['sigma'],1e-10,1e5) and scalar(q['costCPUHours'],1e-10,1e7),'Invalid alternative mechanism test')
        tests.append(dict(**q,informationPerCPUHour=(q['predictionA']-q['predictionB'])**2/(2*q['sigma']**2*q['costCPUHours'])))
    tests.sort(key=lambda t:-t['informationPerCPUHour'])
    summary=('Synthetic · ' if j.get('synthetic') else 'Replay · ' if j.get('replay') else '')+f'ΔΔP = {contrast:+.5f} · unresolved'
    return dict(kind='observableStudy',format='aether.observable-study.v1',settings=j,engine='Aether · adaptive nuclear grid',
                summary=summary,converged=True,convergenceScope='finite matrix solves only',physicalConvergence='unresolved',
                contrast=contrast,referenceContrast=reference,error=None if reference is None else abs(reference-contrast),
                metrics=masses,surfaces=details,history=rounds,nextBatch=priorities,spentCPUHours=spent,availableGridPoints=n*2,
                experimentalDesign=tests,evidence=evidence,gridAudit=audit,warnings=warnings,elapsedSeconds=time.perf_counter()-start,
                inputSHA256=hashlib.sha256(json.dumps(job,sort_keys=True,allow_nan=False).encode()).hexdigest(),
                chart=dict(x=axes[0],xLabel='q (Å)',yLabel='Probability per grid point',series=curves),
                table=dict(columns=['Surface','P (q > cut)','Δ₀₁ (meV)','Edge','Qubits','Truncation'],rows=rows))

