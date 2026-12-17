"""Post-process measured or computed material responses in explicit units.

The selected task operates on one independent data set. No opaque lookups or
external execution. All vectors use a common Cartesian laboratory frame.
"""
import json
import math
import sys

import numpy as np

K_B=1.380649e-23
E=1.602176634e-19
H=6.62607015e-34


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def fields(d,*names):
    check(type(d) is dict and set(d)==set(names),'Expected exactly '+', '.join(names))


def scalar(x,lo,hi,name):
    check(type(x) in (float,int) and lo<=x<=hi,f'Invalid {name}. Expected [{lo},{hi}].')
    return float(x)


def arr(a,name,lo,hi,ndim=1,count=200000):
    v=np.asarray(a)
    check(v.ndim==ndim and 1<=v.size<=count and v.dtype.kind in 'iuf' and
          (v>=lo).all() and (v<=hi).all(),f'Check shape and range for {name}.')
    return v.astype(float)


def vector(a,name,lo,hi):
    x=arr(a,name,lo,hi)
    check(len(x)>=2 and (np.diff(x)>0).all(),f'Use increasing {name}.')
    return x


def output(title,label,x,ylabel,curves,details,warnings):
    x=np.asarray(x,float).tolist()
    check(len(x)<=4096,'Reduce result length to 4096 samples')
    vals=[dict(label=k,values=np.asarray(v,float).tolist()) for k,v in curves.items()]
    return dict(summary=title,engine='Aether · response analysis',details=details,warnings=warnings,
                chart=dict(x=x,xLabel=label,yLabel=ylabel,series=vals),
                table=dict(columns=[label]+list(curves),rows=[list(row) for row in zip(x,*[v['values'] for v in vals])]))


def elastic(d):
    fields(d,'samples')
    rows=d['samples']
    check(type(rows) is list and 7<=len(rows)<=4096,'Use 7–4096 stress and strain pairs.')
    for row in rows:
        fields(row,'strain','stressGPa')
    x=arr([r['strain'] for r in rows],'engineering strain',-.2,.2,2)
    y=arr([r['stressGPa'] for r in rows],'stress (GPa)',-1e5,1e5,2)
    check(x.shape==y.shape==(len(rows),6),'Expected six components in Voigt order')
    # Enforce major symmetry in the fit, not by symmetrizing the answer.
    mat=np.zeros((len(rows),6,27))
    mat[:,:,:6]=np.eye(6)
    for k,(i,j) in enumerate(zip(*np.triu_indices(6)),6):
        mat[:,i,k]=x[:,j]
        mat[:,j,k]=x[:,i]
    b,_,rank,s=np.linalg.lstsq(mat.reshape(-1,27),y.ravel(),rcond=1e-12)
    check(rank==27 and s[0]/s[-1]<1e9,'Include independent strain samples along every axis.')
    c=np.empty((6,6))
    c[np.triu_indices(6)]=b[6:]
    c[np.tril_indices(6,-1)]=c.T[np.tril_indices(6,-1)]
    vals=np.linalg.eigvalsh(c)
    diff=y-mat@b
    details=dict(stiffnessGPa=c.tolist(),offsetGPa=b[:6].tolist(),eigenvaluesGPa=vals.tolist(),
                 rmsGPa=float(np.sqrt((diff**2).mean())),maxErrorGPa=float(np.max(abs(diff))),
                 positiveDefinite=bool(vals[0]>max(1e-10,vals[-1]*1e-10)))
    warnings=['Engineering shear Voigt order xx yy zz yz xz xy. Check the linear regime, residual stress and convergence.']
    if not details['positiveDefinite']:
        title='Stiffness is not positive definite'
        warnings.append('No isotropic averages. Recheck signs, strains and stability.')
    else:
        def parts(a):
            first=a[:3,:3]
            return first.trace(),np.triu(first,1).sum(),a[3:,3:].trace()
        a,h,m=parts(c)
        kv=(a+2*h)/9
        gv=(a-h+3*m)/15
        a,h,m=parts(np.linalg.inv(c))
        kr=1/(a+2*h)
        gr=15/(4*(a-h)+3*m)
        bulk=(kv+kr)/2; shear=(gv+gr)/2
        details.update(bulkVoigtGPa=float(kv),bulkReussGPa=float(kr),shearVoigtGPa=float(gv),
                       shearReussGPa=float(gr),bulkHillGPa=float(bulk),shearHillGPa=float(shear),
                       youngHillGPa=float(9*bulk*shear/(3*bulk+shear)),
                       poissonHill=float((3*bulk-2*shear)/(6*bulk+2*shear)))
        title=f'Bulk {bulk:.3g} GPa · shear {shear:.3g} GPa'
    return output(title,'Eigenvalue index',np.arange(1,7),'Stiffness (GPa)',{'Stiffness (GPa)':vals},details,warnings)


def ionic(d):
    direct='msd' in d
    names=['msd'] if direct else ['timesPs','unwrappedA']
    fields(d,'volumeA3','temperatureK','chargeE','carriers','windowPs',*names)
    volume=scalar(d['volumeA3'],1,1e12,'volume')*1e-30
    temperature=scalar(d['temperatureK'],1,1e5,'temperature')
    n=d['carriers']
    charge=scalar(d['chargeE'],-20,20,'ion charge')*E
    check(type(n) is int and 1<=n<=10000000 and charge!=0,'Check carrier count and charge')
    warnings=['One species, 3D tracer MSD. Nernst–Einstein neglects correlated motion. Verify host drift and the diffusion window.']
    collective=None
    if direct:
        msd=arr(d['msd'],'time and MSD',0,1e12,2)
        check(msd.shape[1]==2,'Provide [ps, Å²] rows')
        t=vector(msd[:,0],'time (ps)',0,1e12)
        y=msd[:,1]
    else:
        t=vector(d['timesPs'],'time (ps)',0,1e12)
        u=arr(d['unwrappedA'],'unwrapped trajectory',-1e7,1e7,3,2000000)
        check(u.shape==(len(t),n,3) and np.allclose(np.diff(t),t[1]-t[0],rtol=1e-7,atol=1e-12),
              'Use uniform timesteps, one Cartesian vector per carrier per frame')
        # Multiple time origins. Zero-padded FFT for the autocorrelation.
        def displacement(coords):
            z=coords-coords.mean(axis=0)
            ft=np.fft.rfft(z,n=2*len(z),axis=0)
            ac=np.fft.irfft(np.einsum('ijk,ijk->i',ft,ft.conj()).real,n=2*len(z))[:len(z)]
            sq=np.r_[0,np.cumsum(np.einsum('ijk,ijk->i',z,z))]
            m=len(z)-np.arange(len(z))
            curve=(sq[-1]-sq[:-1]+sq[m]-2*ac)/(m*n)
            curve[0]=0
            return np.maximum(curve,0)
        y=displacement(u)
        collective=displacement(u.sum(axis=1,keepdims=True))
        t=t-t[0]
    window=arr(d['windowPs'],'fit interval',0,1e12)
    check(window.size==2 and window[1]>window[0] and window[0]>=t[0] and window[1]<=t[-1],
          'Choose fit interval inside the lag-time range')
    mask=(t>=window[0])&(t<=window[1])
    check(mask.sum()>=5,'Use at least five time points in the fit')
    def fit(series):
        a,b=np.polyfit(t[mask],series[mask],1)
        var=np.var(series[mask])
        quality=1-np.mean((a*t[mask]+b-series[mask])**2)/var if var>0 else None
        return float(a),float(b),float(quality) if var>0 else None
    slope,offset,r2=fit(y)
    check(slope>0 and r2 is not None,'No positive tracer diffusion slope')
    D=slope*1e-8/6
    factor=n*charge**2/(volume*K_B*temperature)
    details=dict(tracerM2S=D,nernstEinsteinSm=D*factor,rSquared=r2,windowPs=window.tolist())
    if r2<.95:
        warnings.append('The fit is weak. Diffusion is unresolved.')
    curves={'Tracer (Å²)':y,'Fit in window (Å²)':slope*np.clip(t,*window)+offset}
    if collective is not None:
        a,_,r=fit(collective)
        details.update(collectiveSm=a*factor*1e-8/6 if a>0 else None,collectiveRSquared=r)
        curves['Collective (Å²)']=collective
        if a<=0 or r is None or r<.95:
            warnings.append('Collective transport is unresolved. Check independent trajectories.')
    return output(f'D {D:.3g} m²/s · σ NE {D*factor:.3g} S/m','Lag (ps)',t[mask],'MSD (Å²)',
                  {k:v[mask] for k,v in curves.items()},details,warnings)


def thermal(d):
    fields(d,'temperaturesK','modes','volumeA3')
    volume=scalar(d['volumeA3'],1,1e12,'primitive volume')*1e-30
    T=vector(d['temperaturesK'],'temperature (K)',1,1e5)
    modes=d['modes']
    check(type(modes) is list and 1<=len(modes)<=20000 and len(modes)*len(T)<=1_000_000 and len(T)<=512,
          'Reduce temperatures or mode count')
    vel=[]; energy=[]; tau=[]; weights=[]
    for m in modes:
        fields(m,'frequencyTHz','velocityMS','lifetimePs','weight')
        v=arr(m['velocityMS'],'group velocity',-1e7,1e7)
        check(len(v)==3,'Enter three Cartesian velocities')
        vel.append(v)
        energy.append(scalar(m['frequencyTHz'],0,1e6,'phonon frequency')*1e12*H/K_B)
        weights.append(scalar(m['weight'],1e-15,1,'q weight'))
        life=m['lifetimePs']
        a=arr(life if type(life) is list else [life]*len(T),'phonon lifetime',0,1e12)
        check(len(a)==len(T),'Enter lifetime at each temperature')
        tau.append(a*1e-12)
    total=sum(weights)
    check(abs(total-3*round(total/3))<1e-6 and total>=2.999999,'Mode weights must sum to 3 × atoms per primitive cell')
    x=np.asarray(energy)[:,None]/T
    # Analytic zero-frequency limit and underflow-safe high-frequency tail.
    ratio=np.divide(x,-np.expm1(-x),out=np.ones_like(x),where=x!=0)
    heat=K_B*ratio**2*np.exp(-x)
    k=np.einsum('mt,m,mi,mj->tij',heat*np.asarray(tau),weights,vel,vel,optimize=True)/volume
    avg=k.trace(axis1=1,axis2=2)/3
    return output(f'κ {avg[-1]:.3g} W/(m K) at {T[-1]:g} K','Temperature (K)',T,'κ (W/m K)',
                  {a+' (W/m K)':k[:,i,i] for i,a in enumerate(['xx','yy','zz'])}|{'Mean (W/m K)':avg},
                  dict(tensorWmK=k.tolist(),weightedModes=total),
                  ['Single-mode relaxation time approximation. Supply converged phonons, q weights, velocities and lifetimes. Electronic and radiative terms omitted.'])


def superconducting(d):
    fields(d,'spectrum','muStar')
    spec=arr(d['spectrum'],'phonon energy (meV) and α²F',0,1e6,2)
    check(spec.shape[1]==2 and len(spec)>=3,'Provide at least three [meV, α²F] pairs')
    e=vector(spec[:,0],'phonon energy (meV)',1e-12,1e6)
    mu=vector(d['muStar'],'Coulomb pseudopotential',0,1)
    w=spec[:,1]*(np.r_[0,np.diff(e)]+np.r_[np.diff(e),0])/e
    coupling=w.sum()
    check(0<coupling<=100,'Check integral of α²F/E')
    w/=coupling
    log=math.exp(w@np.log(e))
    rms=math.sqrt(w@(e**2))
    ratio=rms/log
    den=coupling-mu*(1+.62*coupling)
    check(np.all(den>1e-10),'Nonpositive Allen–Dynes denominator. No Tc reported.')
    f1=(1+(coupling/(2.46*(1+3.8*mu)))**1.5)**(1/3)
    f2=1+(ratio-1)*coupling**2/(coupling**2+(1.82*(1+6.3*mu)*ratio)**2)
    logtc=np.log(f1*f2*log*E*1e-3/(1.2*K_B))-1.04*(1+coupling)/den
    check((logtc>-700).all(),'Tc below numerical resolution')
    tc=np.exp(logtc)
    warnings=['Isotropic Allen–Dynes estimate from supplied α²F. Vary μ*, energy spacing and cutoffs. No demonstration of superconductivity.']
    if spec[0,1] or spec[-1,1]:
        warnings.append('α²F is nonzero at an endpoint. Check missing spectral weight.')
    return output(f'λ {coupling:.3g} · Tc {tc.min():.3g}–{tc.max():.3g} K','μ*',mu,'Tc (K)',{'Tc (K)':tc},
                  dict(lambdaEP=float(coupling),logEnergyMeV=log,rmsEnergyMeV=rms),warnings)


TASKS=dict(elastic=elastic,ionic=ionic,thermal=thermal,superconducting=superconducting)


def calculate(job):
    check(type(job) is dict and job.get('kind')=='materialResponse','Use kind materialResponse')
    task=job.get('task')
    check(type(task) is str and task in TASKS and task in job,'Choose a task and supply its data')
    check(not set(job)-set(TASKS)-{'kind','task','cores','memoryMB','maxSeconds'},'Unknown setting')
    result=TASKS[task](job[task])
    result.update(kind='materialResponse',task=task,format='aether.material-response.v1')
    return result


if __name__=='__main__':
    print(json.dumps(calculate(json.loads(sys.stdin.buffer.read(8388609).decode('utf-8-sig'))),allow_nan=False))

