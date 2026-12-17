"""Directional polar modes and single-state retarded Fan-Migdal spectra in 3D."""
import os
if __name__=='__main__':
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ[key]='1'

import json
from pathlib import Path
import runpy
import sys
import time

import numpy as np
from scipy.special import expit
from scipy.constants import hbar, atomic_mass, elementary_charge, epsilon_0

sp=runpy.run_path(str(Path(__file__).with_name('solid_properties.py')))
check,num,integer,schema=[sp[n] for n in ('check','num','integer','schema')]
KB=sp['KB']
# hbar^2 in eV u Å² and e² / (4 pi epsilon_0) in eV Å.
C=hbar**2*1e20/(atomic_mass*elementary_charge)
E2=elementary_charge*1e10/(4*np.pi*epsilon_0)
EV_THz=sp['HBAR']*2*np.pi*1e12
TWOPI=2j*np.pi


def arr(v,shape,name,limit=1e5):
    x=np.asarray(v)
    check(x.shape==shape and x.dtype.kind in 'fiu' and np.all(np.abs(x.astype(float))<=limit),
          f'Invalid {name}. Expected finite values with shape {shape}')
    return x.astype(float)


def vec(v):
    check(type(v)==list and len(v)==3 and all(type(x)==int and abs(x)<=10000 for x in v),
          'Use three integers for a lattice translation')
    return tuple(v)


def quadrature(n,levels):
    """Split the eight cells touching Γ at each level, preserving total weight."""
    t=(np.arange(n)+.5)/n-.5
    q=np.stack(np.meshgrid(t,t,t,indexing='ij'),axis=-1).reshape(-1,3)
    w=np.full(len(q),1./n**3)
    for level in range(levels):
        step=1./(n*2**level)
        near=np.max(abs(q),axis=1)<.75*step
        offsets=(np.indices((2,2,2)).reshape(3,-1).T-.5)*step/2
        q=np.vstack((q[~near],(q[near,None,:]+offsets).reshape(-1,3)))
        w=np.r_[w[~near],np.repeat(w[near]/8,8)]
    return q,w


class Model:
    def __init__(self,j):
        schema(j,'kind latticeA fractional massesU forceConstants hrText derivatives occupied polar '
                 'temperatureK kPoint band qMesh refinement kMesh direction broadeningEV spanEV points')
        check(j.get('kind')=='wannierEph','Use kind=wannierEph')
        self.a=arr(j['latticeA'],(3,3),'latticeA',100)
        check(np.linalg.det(self.a)>1 and np.linalg.svd(self.a,compute_uv=False).min()>.5,'Invalid cell')
        self.b=2*np.pi*np.linalg.inv(self.a).T
        self.prefactor=4*np.pi*E2/np.linalg.det(self.a)
        masses=j['massesU']
        check(isinstance(masses,list) and 2<=len(masses)<=12,'Use 2–12 atoms')
        self.n=len(masses)
        self.d=3*self.n
        self.m=np.repeat(arr(masses,(self.n,),'massesU',400),3)
        check(min(self.m)>.4,'Use positive masses in u')
        self.tau=arr(j['fractional'],(self.n,3),'fractional',20)@self.a
        self.hr=sp['_hr'](j['hrText'])
        self.nb=self.hr[1].shape[-1]
        self.occ=integer(j['occupied'],'occupied',1,self.nb-1)
        self.k=arr(j.get('kPoint',[0,0,0]),(3,),'kPoint',1.)
        self.band=integer(j.get('band',self.occ+1),'band',1,self.nb)-1
        self.direction=arr(j.get('direction',[1,0,0]),(3,),'direction',100)
        check(np.linalg.norm(self.direction)>1e-8,'Choose a nonzero Cartesian direction')
        self.direction/=np.linalg.norm(self.direction)
        self.km=integer(j.get('kMesh',16),'kMesh',2,64)
        self.qm=integer(j.get('qMesh',10),'qMesh',2,48)
        check(self.qm%2==0,'Use an even qMesh so midpoint cells avoid the pole at Γ')
        self.refine=integer(j.get('refinement',2),'refinement',0,8)
        self.temp=num(j.get('temperatureK',300),'temperatureK',0,5000)
        check(self.temp==0 or self.temp>=1.e-4,'Temperature must be zero or at least 0.0001 K')
        self.eta=num(j.get('broadeningEV',.012),'broadeningEV',1e-5,1.)
        self.span=num(j.get('spanEV',.3),'spanEV',.001,10.)
        self.count=integer(j.get('points',161),'points',11,801)
        check(self.count%2==1,'Use an odd energy point count')
        self.polar='polar' in j
        if self.polar:
            p=j['polar']
            schema(p,'born epsilonInf centers cutoffAInv shortRangeModel')
            check(p['shortRangeModel']=='g0-taper-v1','Subtract the same long-range term from both short-range inputs')
            self.z=arr(p['born'],(self.n,3,3),'born',100)
            check(abs(self.z.sum(axis=0)).max()<1e-6,'Born effective charges must sum to zero')
            self.eps=arr(p['epsilonInf'],(3,3),'epsilonInf',1e4)
            check(abs(self.eps-self.eps.T).max()<1e-8 and np.linalg.eigvalsh(self.eps).min()>1e-3,
                  'Supply a symmetric positive definite electronic dielectric tensor')
            self.centers=arr(p['centers'],(self.nb,3),'centers',20)@self.a
            self.cut=num(p['cutoffAInv'],'cutoffAInv',1e-4,np.pi/np.linalg.norm(self.a,axis=1).max())
        force=j['forceConstants']
        check(isinstance(force,list) and 1<=len(force)<=12000,'Use 1–12000 IFC blocks')
        blocks={}
        for i,k,r,block in force:
            a=3*(integer(i,'atom',1,self.n)-1)
            b=3*(integer(k,'atom',1,self.n)-1)
            key=(a,b,vec(r))
            check(key not in blocks,'Repeated force constant')
            blocks[key]=arr(block,(3,3),'IFC')
        asr=np.zeros((self.d,3))
        for (a,b,r),v in blocks.items():
            reverse=blocks.get((b,a,tuple(-x for x in r)))
            check(reverse is not None and abs(reverse.T-v).max()<1e-7,'IFC transpose pair missing or inconsistent')
            asr[a:a+3]+=v
        check(abs(asr).max()<1e-6,'Force constants violate the acoustic sum rule')
        self.blocks=blocks
        derivatives=j.get('derivatives',[])
        check(isinstance(derivatives,list) and len(derivatives)<=12000 and (derivatives or self.polar),
              'Provide polar data or short-range derivatives')
        terms={}
        for atom,r,s,i,k,x,y in derivatives:
            key=(3*(integer(atom,'atom',1,self.n)-1),vec(r),vec(s),
                 integer(i,'orbital',1,self.nb)-1,integer(k,'orbital',1,self.nb)-1)
            check(key not in terms,'Repeated hopping derivative')
            terms[key]=arr(x,(3,),'real')+1j*arr(y,(3,),'imag')
        sums={}
        for (a,r,s,i,k),v in terms.items():
            partner=terms.get((a,tuple(-x for x in r),tuple(y-x for x,y in zip(r,s)),k,i))
            check(partner is not None and abs(v-partner.conj()).max()<1e-7,'Inconsistent derivative conjugate pair')
            sums[r,i,k]=sums.get((r,i,k),0)+v
        check(all(abs(x).max()<1e-6 for x in sums.values()),'Co-moving hopping derivatives must sum to zero')
        self.terms=terms
        nq=self.qm**3+56*self.refine
        check(nq*(len(terms)+len(blocks))<8000000 and nq*self.d*self.nb*self.count<130000000 and
              nq*self.d**3<120000000 and self.km**3*self.nb**2<3000000,'Reduce qMesh, points or band window')
        self.e0,self.u=sp['_eigen'](self.hr,self.k[None,:])
        self.u=self.u[0,:,self.band]
        self.e0=self.e0[0]
        self.bare=self.e0[self.band]
        check(np.sum(abs(self.bare-self.e0)<1e-6)==1,'Isolate the target band. Degenerate self-energies require a matrix.')

    def modes(self,q,direction=None):
        """Return signed energies in eV and harmonic polarization vectors."""
        h=np.zeros((len(q),self.d,self.d),complex)
        for (i,k,r),v in self.blocks.items():
            h[:,i:i+3,k:k+3]+=np.exp(TWOPI*(q@r))[:,None,None]*v
        p=None
        if self.polar:
            g=q@self.b
            if direction is not None:
                g=np.broadcast_to(direction,g.shape)
                phase=np.ones((len(q),self.n))
                taper=1.
            else:
                phase=np.exp(1j*g@self.tau.T)
                taper=np.maximum(0.,1.-np.sum(g*g,axis=1)/self.cut**2)**2
            denom=np.einsum('bi,ij,bj->b',g,self.eps,g)
            factor=self.prefactor*taper/np.where(denom>0,denom,np.inf)
            proj=(g@self.z.transpose(1,0,2).reshape(3,-1))*np.repeat(phase,3,axis=1)
            h+=factor[:,None,None]*proj[:,:,None]*proj[:,None,:].conj()
            p=1j*factor[:,None]*proj.conj()
        dyn=h*C/np.sqrt(self.m[:,None]*self.m[None,:])
        vals,u=np.linalg.eigh(dyn)
        return np.sign(vals)*np.sqrt(abs(vals)),u,p

    def vertices(self,q):
        w,ev,p=self.modes(q)
        check(w.min()>1e-8,'Unstable or unresolved mode away from Γ. Check acoustic sum rules and IFCs.')
        e,u=sp['_eigen'](self.hr,self.k+q)
        v=np.zeros((len(q),self.nb,self.d),complex)
        for (a,r,s,i,k),x in self.terms.items():
            v[:,i,a:a+3]+=self.u[k]*np.exp(TWOPI*(self.k@r+q@s))[:,None]*x
        if p is not None:
            v+=(np.exp(1j*(q@self.b)@self.centers.T)*self.u)[:,:,None]*p[:,None,:]
        g=(u.conj().transpose(0,2,1)@v)@(ev*np.sqrt(C/(2*self.m[:,None]*w[:,None,:])))
        return e,w,abs(g)**2


def calculate(job):
    started=time.perf_counter()
    m=Model(job)
    grid=np.indices((m.km,)*3).reshape(3,-1).T/m.km
    bands=sp['_eigen'](m.hr,grid)[0]
    vbm=bands[:,m.occ-1].max()
    cbm=bands[:,m.occ].min()
    check(cbm-vbm>1e-6,'Require a sampled insulating gap')
    mu=(vbm+cbm)*.5
    check(m.e0[m.occ-1]<mu<m.e0[m.occ],'Filling differs at the requested k')
    gam=m.modes(np.zeros((1,3)))[0][0]
    lo=m.modes(np.zeros((1,3)),m.direction)[0][0]
    for modes in (gam,lo):
        check(abs(modes[:3]).max()<1e-6 and modes[3]>1e-6,'Unstable Γ optical mode or acoustic sum-rule problem')
        modes[:3]=0.
    q,wt=quadrature(m.qm,m.refine)
    axis=m.bare+np.linspace(-m.span,m.span,m.count)
    middle=len(axis)//2
    sigma=np.zeros_like(axis,dtype=complex)
    branches=np.zeros(m.d,complex)
    half=0j
    thermal=KB*m.temp
    wmin,wmax=np.full(m.d,np.inf),np.zeros(m.d)
    for start in range(0,len(q),192):
        check(time.perf_counter()-started<180,'Calculation exceeded time limit')
        batch=slice(start,start+192)
        e,w,g2=m.vertices(q[batch])
        check(e[:,m.occ-1].max()<mu<e[:,m.occ].min(),'Filling differs on k+q points. Refine kMesh.')
        f=expit((mu-e)/thermal) if thermal else (e<mu).astype(float)
        bose=1/np.expm1(np.minimum(w/thermal,700)) if thermal else np.zeros_like(w)
        wmin=np.minimum(w.min(axis=0),wmin)
        wmax=np.maximum(w.max(axis=0),wmax)
        g2*=wt[batch,None,None]
        for sign,occ in ((1,1.-f),(-1,f)):
            poles=e[:,:,None]+sign*w[:,None,:]
            weights=g2*(bose[:,None,:]+occ[:,:,None])
            branches+=np.sum(weights/(m.bare+1j*m.eta-poles),axis=(0,1))
            half+=np.sum(weights/(m.bare+.5j*m.eta-poles))
            use=weights>0
            x=poles[use]
            y=weights[use]
            for first in range(0,len(x),8192):
                block=slice(first,first+8192)
                for off in range(0,len(axis),48):
                    s=slice(off,off+48)
                    sigma[s]+=np.sum(y[block]/(axis[s,None]+1j*m.eta-x[block]),axis=1)
    check(abs(sigma[middle]-sum(branches))<1e-8*(1+abs(sigma[middle])),'Inconsistent mode sum')
    check(np.all(np.isfinite(sigma)) and max(sigma.imag)<=1e-12,'Invalid retarded self-energy')
    spectrum=-(1./(axis-m.bare+1j*m.eta-sigma)).imag/np.pi
    weight=float(np.sum(spectrum[:-1]+spectrum[1:])*(axis[1]-axis[0])*.5)
    peak=int(np.argmax(spectrum))
    fm=sigma[middle]
    warnings=['Diagonal retarded Fan–Migdal only. No Debye–Waller term, vertex corrections, self-consistent Dyson updates or transport lifetime.',
              'Uses the Wannier90 periodic gauge without wsvec pair translations. Validate band window, k/q meshes, polar separation and broadening.']
    if m.polar:
        warnings.append('Bulk dipolar G=0 model with compact taper and point Wannier centers. Supply matched short-range IFCs and derivatives.')
    if abs(half-fm)>.1*max(abs(fm),1.e-6):warnings.append('Halving η changes the on-shell self-energy by over 10%.')
    if weight<.95 or weight>1.05 or peak in (0,m.count-1):
        warnings.append('Check spectral window and resolution. A peak may be outside the sampled interval.')
    if thermal>.1*(cbm-vbm):warnings.append('Thermal occupancy is significant. The chemical potential is fixed at the sampled midgap.')
    table=[[i+1,low/EV_THz,high/EV_THz,b.real*1000,-2*b.imag*1000]
           for i,(low,high,b) in enumerate(zip(wmin,wmax,branches))]
    return dict(kind='wannierEph',format='aether.wannier-eph.v1',settings=job,
        summary=f'Fan · band {m.band+1} · {fm.real*1000:+.3g} meV · {len(q):,} q points',
        chart=dict(xLabel='Energy relative to bare state (eV)',yLabel='A (1/eV)',x=(axis-m.bare).tolist(),
                   series=[dict(label='Spectral function',values=spectrum.tolist())]),
        table=dict(columns=['Mode','Min (THz)','Max (THz)','Fan (meV)','Width (meV)'],rows=table),
        warnings=warnings,physicalConvergence='unresolved',kCount=len(grid),qCount=len(q),chemicalPotentialEV=float(mu),
        gapEV=float(cbm-vbm),referenceGammaTHz=(gam/EV_THz).tolist(),directionalGammaTHz=(lo/EV_THz).tolist(),
        cartesianDirection=m.direction.tolist(),bareEV=float(m.bare),peakEV=float(axis[peak]),integratedWeight=weight,
        shiftMeV=float(fm.real*1000),linewidthMeV=float(-2000*fm.imag),
        halfWidth=dict(shiftMeV=float(half.real*1000),linewidthMeV=float(-2000*half.imag)),
        energyEV=axis.tolist(),sigmaRealEV=sigma.real.tolist(),sigmaImagEV=sigma.imag.tolist(),
        elapsedSeconds=time.perf_counter()-started)


if __name__=='__main__':
    try:
        raw=sys.stdin.buffer.read(8388609)
        check(len(raw)<=8388608,'Request exceeds 8 MiB')
        print(json.dumps(calculate(json.loads(raw.decode('utf-8-sig'))),allow_nan=False))
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)
