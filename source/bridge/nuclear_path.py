"""One-dimensional, anharmonic quantum nuclei and user-defined PCET scans."""
from pathlib import Path
from functools import lru_cache
import math
import time
import runpy
import numpy as np
from scipy.linalg import eigh_tridiagonal

KB=8.617333262145e-5   # eV/K
HBAR=.6582119569       # eV fs
MASS=103.64269653      # u to eV fs^2 / angstrom^2


def check(ok,message):
    if not ok:raise ValueError(message)


def _grid(c,m,radius,n):
    x=np.linspace(-radius,radius,n+2)[1:-1]
    dx=x[1]-x[0]
    t=HBAR**2/(2*m*dx**2)
    v=np.polynomial.polynomial.polyval(x,c)
    e,u=eigh_tridiagonal(v+2*t,np.full(n-1,-t),select='i',select_range=(0,min(n-1,79)))
    density=u**2
    for array in (x,e,density):array.flags.writeable=False
    return x,e,density


# Only cache the two production grids (at most 9 MiB). Temperature and
# sampling settings are deliberately absent from the Hamiltonian.
_cached_grid=lru_cache(maxsize=12)(_grid)


def reference(c,m,kt,radius,n):
    solve=_cached_grid if n in (600,1201) else _grid
    x,e,density=solve(tuple(c),m,radius,n)
    prob=np.exp(-(e-e[0])/kt)
    check(prob[-1]<1e-8,'Too many thermally occupied states. Lower the temperature or tighten the potential.')
    p=density@(prob/prob.sum())
    check(p[abs(x)>.92*radius].sum()<1e-7,'Increase extentA. Probability at box boundary is too large.')
    return x.copy(),p,dict(energyEV=float(prob@e/prob.sum()),rmsA=float(np.sqrt(p@(x*x))),
               meanA=float(p@x),groundEV=float(e[0]),splittingMeV=float(1000*(e[1]-e[0])),
               levelsEV=e[:8].tolist())


def _blocking(history,base,count,dt):
    """Uncertainty from nonoverlapping time blocks, separately per replica."""
    size,replicas,_=history.shape
    rows=[]
    width=1
    while size//width>=8:
        blocks=size//width
        prefix=history[:blocks*width]
        estimates=prefix.reshape(blocks,width,replicas,2).mean(axis=1) if width>1 else prefix
        variance=estimates.var(axis=0,ddof=1).mean(axis=0)
        se=np.sqrt(variance/(replicas*blocks))
        rows.append(dict(blockFrames=width*base,blocksPerReplica=blocks,
                         excludedFramesPerReplica=count-blocks*width*base,
                         energySEEV=float(se[0]),centroidSEA=float(se[1])))
        width*=2
    return dict(frameSpacingFs=4*dt,withinReplica=rows)


def _harmonic_beads(c,quantum,kt,beads,energy):
    # Closed form of the finite-ring normal mode sum. Keep the offset
    # separate so that a large energy zero cannot erase the bead bias.
    shift=-c[1]/(2*c[2])
    minimum=c[0]-c[1]**2/(4*c[2])
    z=quantum/(2*kt*beads)
    thermal=.5*quantum/(math.hypot(1,z)*math.tanh(beads*math.asinh(z)))
    return dict(energyEV=minimum+thermal,meanA=shift,
                rmsA=math.hypot(shift,math.sqrt(thermal/(2*c[2]))),
                discretizationEV=thermal-.5*quantum/math.tanh(.5*quantum/kt),
                sampledMinusFiniteEV=(energy-minimum)-thermal)


def sample(c,m,kt,j,bins,rng,deadline):
    # Classical ring-polymer Hamiltonian at P*T, exact free spring evolution.
    n,r,h=j['beads'],j['replicas'],j['dtFs']
    omega=2*n*kt/HBAR*np.sin(np.pi*np.fft.rfftfreq(n))
    s=np.sinc(omega*h/np.pi)*h
    cos=np.cos(omega*h)
    damp=np.exp(-np.maximum(2*omega,1/j['frictionFs'])*h)
    thermal=np.sqrt((1-damp**2)*n*kt/m)
    x0=0. if c[2]>=0 else math.sqrt(-c[2]/(2*c[4]))
    x=np.ones((r,n))*np.where(np.arange(r)%2,-x0,x0)[:,None]
    v=rng.normal(size=x.shape)*np.sqrt(n*kt/m)
    f1,f2,f3,f4=-c[1],2*c[2],3*c[3],4*c[4]
    if f3==0 and f4==0:
        def force(x):return f1-f2*x
    else:
        def force(x):return f1-x*(f2+x*(f3+f4*x))
    means=np.zeros((r,3))
    hist=np.zeros(len(bins)-1)
    # Retain the estimator's frame order while reducing dispatch overhead.
    expected=(j['burnIn']+j['steps']+3)//4-(j['burnIn']+3)//4
    # At most 16 MiB, independent of trajectory length. Pre-average only
    # the diagnostics for long jobs. All samples enter the raw statistics.
    base=1
    while (expected//base)*r>1048576:base*=2
    history=np.empty((expected//base,r,2))
    block=base*max(1,min(64,16384//(n*r))//base)
    frames=np.empty((block,r,n))
    gradients=np.empty_like(frames)
    filled=0
    def observe(q,gradient):
        center=q.mean(axis=2)
        pot=c[0]+q*(c[1]+q*(c[2]+q*(c[3]+q*c[4])))
        virial=.5*kt+(pot-.5*(q-center[:,:,None])*gradient).mean(axis=2)
        start=(count-len(q))//base
        length=len(q)//base
        for col,values in enumerate((virial,center)):
            history[start:start+length,:,col]=(values if base==1 else
                values[:length*base].reshape(length,base,r).mean(axis=1))
        for i,values in enumerate((virial,(q*q).mean(axis=2),center)):
            values[0]+=means[:,i]
            np.add.accumulate(values,axis=0,out=values)
            means[:,i]=values[-1]
        hist[:]+=np.histogram(q,bins)[0]
    if n>1:
        phase=np.empty((3,r,n))
        modes=np.empty((2,r,len(omega)),complex)
        restoring=omega**2*s
    kick=.5*h/m
    count=0
    f=force(x)
    for it in range(j['steps']+j['burnIn']):
        if it%200==0:
            check(time.perf_counter()<deadline,'PIMD deadline exceeded')
            check(np.max(abs(x))<10*bins[-1],'PIMD instability. Reduce dtFs.')
        v+=f*kick
        if n==1:
            v=v*damp+thermal*rng.normal(size=x.shape)
            x+=s*v
        else:
            phase[0]=x
            phase[1]=v
            rng.standard_normal(out=phase[2])
            a,b,noise=np.fft.rfft(phase,axis=-1)
            b=b*damp+thermal*noise
            modes[0]=a*cos+s*b
            modes[1]=b*cos-restoring*a
            x,v=np.fft.irfft(modes,n=n,axis=-1)
        f=force(x)
        v+=f*kick
        if it>=j['burnIn'] and it%4==0:
            frames[filled]=x
            gradients[filled]=f
            filled+=1
            count+=1
            if filled==block:
                observe(frames,gradients)
                filled=0
    if filled:
        observe(frames[:filled],gradients[:filled])
    means/=count
    check(hist.sum()>=.999*count*r*n and np.isfinite(means).all(),'Sample outside box. Reduce dtFs or increase extentA.')
    energy,var,center=means.mean(axis=0)
    return hist/(hist.sum()*np.diff(bins)),dict(energyEV=float(energy),rmsA=math.sqrt(var),meanA=float(center),
        energySE=float(means[:,0].std(ddof=1)/math.sqrt(r)),replicaMeansA=means[:,2].tolist(),framesPerReplica=count,
        blocking=_blocking(history,base,count,h))


def calculate(job):
    start=time.perf_counter()
    check(job.get('kind')=='nuclearPath','Expected nuclearPath')
    def limit(name,low,high,integer=True):
        v=j[name]
        check((type(v) is int or (not integer and type(v) is float)) and low<=v<=high, f'Invalid {name}')
    base=dict(maxSeconds=300,memoryMB=1024,cores=1)
    j={**base,**job}
    for key,lo,hi in [('cores',1,32),('maxSeconds',1,2**53-1),('memoryMB',256,65536)]:limit(key,lo,hi)
    deadline=start+j['maxSeconds']
    out=dict(kind='nuclearPath',format='aether.nuclear-path.v1',settings=j,physicalConvergence='unresolved',warnings=[])
    if j.get('mode')=='pcetScan':
        check(set(j)<=set(base)|{'kind','mode','values','parameter','pcet'},'Unexpected scan field')
        f=runpy.run_path(str(Path(__file__).with_name('isotope_pcet.py')))['pcet_rate']
        x=j['values']; key=j['parameter']
        check(isinstance(x,list) and 2<=len(x)<=151 and key in j['pcet'],'Choose a PCET parameter and 2–151 values')
        rows=[]
        for a in x:
            check(time.perf_counter()<deadline,'Scan deadline exceeded')
            q=f({**j['pcet'],key:a})
            rows.append([a,q['H']['log10Rate'],q['D']['log10Rate'],q['kie'],q['converged']])
        return dict(out,engine='Aether · PCET',summary=f'PCET · {len(x)} samples',converged=all(r[-1] for r in rows),
            table=dict(columns=[key,'log10 H','log10 D','KIE','Stable'],rows=rows),
            chart=dict(x=x,xLabel=key,yLabel='log₁₀ k (s⁻¹)',series=[dict(label=k,values=[r[i] for r in rows]) for i,k in enumerate(['H','D'],1)]))
    opts=dict(mode='pimd',temperatureK=300,extentA=1.6,beads=32,replicas=12,steps=6000,burnIn=1200,dtFs=.15,frictionFs=8,seed=919,
              massesU=[1.007825,2.014102],potentialEV=[.099225,0,-1.575,0,6.25])
    check(set(j)<=set(base)|set(opts)|{'kind'},'Unknown path integral setting')
    for k,v in opts.items():j.setdefault(k,v)
    check(j['mode']=='pimd','Use pimd or pcetScan')
    for key,a,b in [('temperatureK',5,2000),('extentA',.15,10),('dtFs',.001,1),('frictionFs',.05,500)]:limit(key,a,b,False)
    for key,a,b in [('seed',0,2**32-1),('beads',1,512),('replicas',2,128),('steps',200,200000),('burnIn',10,50000)]:limit(key,a,b)
    c=j['potentialEV']
    check(type(c) is list and len(c)==5 and all(type(v) in (float,int) and abs(v)<=1000 for v in c)
          and (c[4]>0 or (c[4]==0 and c[3]==0 and c[2]>0)),'Use a confining quartic or harmonic potential')
    masses=j['massesU']
    check(type(masses) is list and 1<=len(masses)<=10 and all(type(m) in (float,int) and .1<m<500 for m in masses),'Check masses in u')
    check((j['burnIn']+j['steps'])*j['replicas']*j['beads']*len(masses)<=500000000,'Reduce bead or trajectory budget')
    bins=np.linspace(-j['extentA'],j['extentA'],122)
    rows=[];curves=[];states=[];kt=KB*j['temperatureK']
    out['warnings']=['Equilibrium of one supplied coordinate. No real-time rate, solid-state gap or molecular force field is inferred.',
        'Compare bead count, timestep, independent seeds and box size. Replica errors can miss trapped trajectories.']
    for i,m in enumerate(masses):
        _,_,coarse=reference(c,m*MASS,kt,j['extentA'],600)
        x,p,ref=reference(c,m*MASS,kt,j['extentA'],1201)
        ref['gridEnergyChangeEV']=abs(coarse['energyEV']-ref['energyEV'])
        # The mean energy can look converged even when a small doublet
        # splitting is grid-sensitive. Report the change in the gap itself.
        ref['gridSplittingChangeMeV']=abs(coarse['splittingMeV']-ref['splittingMeV'])
        # 600 and 1201 interior points give a spacing ratio of exactly 2.
        # Cancel the leading h² term of the centered stencil. This is an
        # optional estimate on the same box, never the convergence test.
        def estimate(key):
            return ref[key]+(ref[key]-coarse[key])/3
        gap=estimate('splittingMeV')
        resolved=(gap>0 and coarse['splittingMeV']>0 and
                  ref['gridSplittingChangeMeV']<ref['splittingMeV'])
        ref['gridExtrapolation']=dict(method='Richardson',assumedOrder=2,
            interiorPoints=[600,1201],energyEV=estimate('energyEV'),
            splittingMeV=gap if resolved else None,orderVerified=False)
        if c[4]==0:
            # Unbounded harmonic well, including any linear displacement.
            quantum=HBAR*math.sqrt(2*c[2]/(m*MASS))
            minimum=c[0]-c[1]**2/(4*c[2])
            ref['harmonicLimitEV']=minimum+.5*quantum/math.tanh(.5*quantum/kt)
            ref['harmonicSpacingMeV']=1000*quantum
        hist,r=sample(c,m*MASS,kt,j,bins,np.random.default_rng(j['seed']+i),deadline)
        truth=np.histogram(x,bins,weights=p)[0]/np.diff(bins)
        label=f'{m:.4g} u'
        rawTV=float(.5*np.abs(hist-truth)@np.diff(bins))
        if c[1]==0 and c[3]==0:
            # Rao–Blackwellization over the exact parity orbit, no trajectory modification.
            r['unsymmetrizedDensity']=hist.tolist()
            hist=(hist+hist[::-1])/2
            r['inversionAveraged']=True
            if rawTV>.05:out['warnings'].append(label+' · raw distribution is asymmetric. Symmetry averaging can hide slow barrier crossings.')
        err=r['energyEV']-ref['energyEV']
        tv=float(.5*np.abs(hist-truth)@np.diff(bins))
        states.append(dict(massU=m,reference=ref,pimd=r,rawTotalVariation=rawTV,totalVariation=tv,energyErrorEV=err))
        if c[4]==0:
            states[-1]['harmonicBeads']=_harmonic_beads(c,quantum,kt,j['beads'],r['energyEV'])
        rows.append([m,1000*r['energyEV'],1000*ref['energyEV'],1000*r['energySE'],r['rmsA'],ref['splittingMeV'],tv])
        curves.extend([dict(label=label,values=hist.tolist()),dict(label=f'Ref {i+1}',values=truth.tolist())])
        if tv>.05 or abs(err)>max(.001,3*r['energySE']) or ref['gridEnergyChangeEV']>1e-4:
            out['warnings'].append(label+' · check sampling and discretization against the grid reference.')
    return dict(out,engine='Aether · ring polymer and Schrödinger grid',converged=True,convergenceScope='trajectory finished only',
                states=states,summary=f"PIMD · {j['beads']} beads · {j['temperatureK']} K",
                table=dict(columns=['u','E (meV)','Grid E','SE (meV)','RMS (Å)','E₁−E₀ (meV)','TV'],rows=rows),
                chart=dict(x=((bins[1:]+bins[:-1])/2).tolist(),xLabel='Coordinate (Å)',yLabel='Probability density (Å⁻¹)',series=curves),
                elapsedSeconds=time.perf_counter()-start)

