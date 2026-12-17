"""One-dimensional, anharmonic quantum nuclei and user-defined PCET scans."""
from pathlib import Path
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


def reference(c,m,kt,radius,n):
    x=np.linspace(-radius,radius,n+2)[1:-1]
    dx=x[1]-x[0]
    t=HBAR**2/(2*m*dx**2)
    v=np.polynomial.polynomial.polyval(x,c)
    e,u=eigh_tridiagonal(v+2*t,np.full(n-1,-t),select='i',select_range=(0,min(n-1,79)))
    prob=np.exp(-(e-e[0])/kt)
    check(prob[-1]<1e-8,'Too many thermally occupied states. Lower the temperature or tighten the potential.')
    p=u**2@(prob/prob.sum())
    check(p[abs(x)>.92*radius].sum()<1e-7,'Increase extentA. Probability at box boundary is too large.')
    return x,p,dict(energyEV=float(prob@e/prob.sum()),rmsA=float(np.sqrt(p@(x*x))),
               meanA=float(p@x),groundEV=float(e[0]),splittingMeV=float(1000*(e[1]-e[0])),
               levelsEV=e[:8].tolist())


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
    def force(x):return -c[1]-x*(2*c[2]+x*(3*c[3]+4*c[4]*x))
    means=np.zeros((r,3))
    hist=np.zeros(len(bins)-1)
    count=0
    f=force(x)
    for it in range(j['steps']+j['burnIn']):
        if it%200==0:
            check(time.perf_counter()<deadline,'PIMD deadline exceeded')
            check(np.max(abs(x))<10*bins[-1],'PIMD instability. Reduce dtFs.')
        v+=f*(.5*h/m)
        a,b,noise=np.fft.rfft(np.stack((x,v,rng.normal(size=x.shape))),axis=-1)
        b=b*damp+thermal*noise
        x,v=np.fft.irfft(np.stack((a*cos+s*b,b*cos-omega**2*s*a)),n=n,axis=-1)
        f=force(x)
        v+=f*(.5*h/m)
        if it>=j['burnIn'] and it%4==0:
            centroid=x.mean(axis=1)
            potential=c[0]+x*(c[1]+x*(c[2]+x*(c[3]+x*c[4])))
            virial=.5*kt+(potential-.5*(x-centroid[:,None])*f).mean(axis=1)
            means+=np.stack((virial,(x*x).mean(axis=1),centroid),axis=1)
            hist+=np.histogram(x,bins)[0]
            count+=1
    means/=count
    check(hist.sum()>=.999*count*r*n and np.isfinite(means).all(),'Sample outside box. Reduce dtFs or increase extentA.')
    energy,var,center=means.mean(axis=0)
    return hist/(hist.sum()*np.diff(bins)),dict(energyEV=float(energy),rmsA=math.sqrt(var),meanA=float(center),
        energySE=float(means[:,0].std(ddof=1)/math.sqrt(r)),replicaMeansA=means[:,2].tolist(),framesPerReplica=count)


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
        rows.append([m,1000*r['energyEV'],1000*ref['energyEV'],1000*r['energySE'],r['rmsA'],ref['splittingMeV'],tv])
        curves.extend([dict(label=label,values=hist.tolist()),dict(label=f'Ref {i+1}',values=truth.tolist())])
        if tv>.05 or abs(err)>max(.001,3*r['energySE']) or ref['gridEnergyChangeEV']>1e-4:
            out['warnings'].append(label+' · check sampling and discretization against the grid reference.')
    return dict(out,engine='Aether · ring polymer and Schrödinger grid',converged=True,convergenceScope='trajectory finished only',
                states=states,summary=f"PIMD · {j['beads']} beads · {j['temperatureK']} K",
                table=dict(columns=['u','E (meV)','Grid E','SE (meV)','RMS (Å)','E₁−E₀ (meV)','TV'],rows=rows),
                chart=dict(x=((bins[1:]+bins[:-1])/2).tolist(),xLabel='Coordinate (Å)',yLabel='Probability density (Å⁻¹)',series=curves),
                elapsedSeconds=time.perf_counter()-start)

