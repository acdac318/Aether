"""Local-potential, plane-wave DFT/DFPT and diagonal AHC/SERTA for small insulators."""
import os
import sys
import time
import math
import contextlib
import json
import itertools

if __name__ == '__main__':
    for k in ('MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ[k] = '1'

import numpy as np
from scipy import fft
from scipy.special import erfc, expit
from scipy.linalg import eigh

HA = 27.211386245981
BOHR = .529177210903
AMU = 1822.888486209
THZ = 6579.683920502
KB = 8.617333262145e-5 / HA
HBAR_FS = .0241888432659
V_M_S = 2187691.26364
E_C = 1.602176634e-19
DEFAULT = dict(kind='latticeResponse', mesh=[1,1,1], cutoffHa=7., broadeningEV=.02,
               cores=1, memoryMB=1024, maxSeconds=600, phononsOnly=False,
               temperaturesK=[0,100,200,300,500], toleranceHa=1e-8, maxCycles=70)


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def number(x, a, b):
    return type(x) in (float,int) and a <= x <= b


def validate(job):
    check(type(job)==dict and job.get('kind')=='latticeResponse' and
          job.keys()<=set(DEFAULT)|{'atoms','cell','massesU','chemicalPotentialEV'}, 'Invalid latticeResponse input')
    p={**DEFAULT,**job}
    for key,lo,hi in [('cores',1,16),('maxCycles',4,180),('memoryMB',256,8192),('maxSeconds',1,2**53-1)]:
        check(type(p[key]) is int and lo<=p[key]<=hi, 'Check '+key)
    for key,lo,hi in [('broadeningEV',.0001,.25),('cutoffHa',.3,80),('toleranceHa',1e-10,1e-6)]:
        check(number(p[key],lo,hi),'Check '+key)
    if 'chemicalPotentialEV' in p:
        check(number(p['chemicalPotentialEV'],-1e3,1e3),'Check chemicalPotentialEV')
    check(type(p['phononsOnly'])==bool,'Use true/false for phononsOnly')
    mesh=p['mesh']
    check(type(mesh)==list and len(mesh)==3 and all(type(i)==int and 1<=i<=12 for i in mesh)
          and math.prod(mesh)<=64,'Use a full k and q grid with at most 64 points')
    temps=p['temperaturesK']
    check(type(temps)==list and 1<=len(temps)<=32 and all(number(t,0,5000) and (t==0 or t>=1e-4) for t in temps)
          and temps==sorted(set(temps)), 'Temperatures in K must be increasing')
    cell=p.get('cell')
    check(type(cell)==list and len(cell)==3 and all(type(v)==list and len(v)==3 and
          all(number(x,-20,20) for x in v) for v in cell), 'Specify three lattice rows in angstrom')
    check(np.linalg.det(cell)>1 and np.linalg.svd(cell,compute_uv=False).min()>1.1,'Invalid or skewed cell')
    atoms=p.get('atoms')
    check(type(atoms)==list and 2<=len(atoms)<=8,'Use 2 to 8 atoms')
    for atom in atoms:
        check(type(atom)==dict and set(atom)=={'el','x','y','z'} and atom['el'] in ('H','He','Li','Be')
              and all(number(atom[k],-100,100) for k in 'xyz'),
              'Only local GTH-PADE H, He, Li and Be potentials are supported')
    masses=p.get('massesU')
    check(type(masses)==list and len(masses)==len(atoms) and all(number(m,.5,400) for m in masses),
          'Supply a mass per atom in u')
    return p


def grid(n):
    return np.array(list(itertools.product(*[range(-m,m+1) for m in n])),dtype=int)


def indices(x, shape):
    return np.ravel_multi_index(tuple(np.moveaxis(x,-1,0)), shape, mode='wrap')


def coul(v):
    s=np.einsum('ij,ij->i',v,v)
    return 4*np.pi/np.where(s>1e-16,s,np.inf)


def mixing(history, trial, residual):
    history.append((trial,residual))
    if len(history)>9:
        history.pop(0)
    if len(history)==1:return trial-.45*residual
    u=np.array([v.ravel() for _,v in history])
    m=(u@u.T.conj()).real
    x=np.linalg.solve(m+np.eye(len(history))*max(1e-28,m.max()*1e-13),np.ones(len(history)))
    x/=x.sum()
    if abs(x).max()>25:
        return trial-.6*residual
    return np.einsum('i,i...->...',x,np.array([a-.12*b for a,b in history]))


class PW:
    def __init__(self,p):
        from pyscf.pbc import gto
        from pyscf.dft import libxc
        self.libxc=libxc
        self.p=p
        self.start=time.perf_counter()
        self.a=np.array(p['cell'])/BOHR
        self.b=2*np.pi*np.linalg.inv(self.a).T
        self.vol=np.linalg.det(self.a)
        self.n=len(p['atoms'])
        self.masses=np.array(p['massesU'])*AMU
        self.xyz=(np.array([[v[k] for k in 'xyz'] for v in p['atoms']])/BOHR@np.linalg.inv(self.a)%1)@self.a
        self.pp=[gto.pseudo.load('gth-pade',v['el']) for v in p['atoms']]
        check(all(x[4]==0 for x in self.pp),'The specified potential has nonlocal projectors')
        self.z=np.array([sum(x[0]) for x in self.pp])
        check(self.z.sum()%2==0,'Use an even valence electron count')
        self.no=int(self.z.sum()//2)
        self.mesh=np.array(p['mesh'])
        self.kidx=np.indices(self.mesh).reshape(3,-1).T
        self.frac=(self.kidx/self.mesh+.5)%1-.5
        self.nk=len(self.frac)
        self.k=self.frac@self.b
        ecut=p['cutoffHa']
        limit=math.sqrt(2*ecut)
        check(limit**3*self.vol/(6*np.pi**2)<650,'The requested energy sphere exceeds the small-cell PW limit')
        n=np.ceil(limit*np.linalg.norm(self.a,axis=1)/(2*np.pi)+.5).astype(int)
        check(np.prod(n*2+1)<50000, 'PW index box too large')
        trial=grid(n)
        self.ig=[];self.kin=[];self.gs=[]
        for k in self.k:
            g=trial@self.b+k
            e=.5*(g*g).sum(axis=1)
            mask=e<=ecut+1e-10
            check(self.no+2<=mask.sum()<=700,'Expected virtual states and no more than 700 plane waves per k point')
            self.ig.append(trial[mask]);self.kin.append(e[mask]);self.gs.append(g[mask])
        sizes=np.array([len(g) for g in self.ig])
        check(self.nk**2*max(sizes)**2*3*self.n<=60_000_000,'Reduce k grid or cutoff for this reference solver')
        bounds=np.ceil((limit*2*np.linalg.norm(self.a,axis=1)/(2*np.pi))+.5).astype(int)+1
        self.shape=tuple(int(i) for i in 2*bounds+1)
        self.ng=math.prod(self.shape)
        mem=16*(int(np.sum(sizes**2))*6+max(sizes)**2*3*self.n*4+self.ng*(34*3*self.n+50))
        check(mem<p['memoryMB']*2**20*.75,'Reduce cutoff or increase memoryMB')
        self.g=np.indices(self.shape).reshape(3,-1).T
        self.g=((self.g+bounds)%self.shape-bounds)@self.b
        self.ij=[indices(g[:,None]-g[None,:],self.shape) for g in self.ig]
        self.local=self.ionic(self.g)
        self.nper=2/self.vol/self.nk
        self._ewald()
        self._coul=coul(self.g)

    def deadline(self):
        if time.perf_counter()-self.start>self.p['maxSeconds']:
            raise TimeoutError('Lattice response time budget exceeded')

    def transform(self,v,inverse=False):
        a=v.reshape(v.shape[:-1]+self.shape)
        if inverse:y=fft.ifftn(a,axes=(-3,-2,-1),norm='forward')
        else:y=fft.fftn(a,axes=(-3,-2,-1),norm='forward')
        return y.reshape(v.shape)

    def ionic(self,G):
        # GTH local parameter convention as distributed in PySCF. G=0 uses
        # the finite remainder after cancellation of the Hartree singularity.
        s=np.einsum('gi,gi->g',G,G)
        v=[]
        for z,r,pp in zip(self.z,self.xyz,self.pp):
            a=pp[1];t=s*a*a
            poly=[1,3-t,15-10*t+t*t,105-105*t+21*t*t-t**3]
            c=sum(coef*f for coef,f in zip(pp[3],poly))
            w=np.where(s<1e-16,2*np.pi*z*a*a,-z*coul(G))
            v.append((w+(2*np.pi)**1.5*a**3*c)*np.exp(-.5*t-1j*G@r)/self.vol)
        return np.asarray(v)

    def _ewald(self):
        """Ewald energy and analytic harmonic force constants with 3D periodicity."""
        a=self.a; v=self.vol; g=self.b
        eta=math.sqrt(np.pi)/v**(1/3)
        real_cut=7/eta
        n=np.ceil(real_cut*np.linalg.norm(np.linalg.inv(a),axis=0)+1).astype(int)
        m=np.ceil(14*eta*np.linalg.norm(a,axis=1)/(2*np.pi)+1).astype(int)
        check(max(np.prod(2*n+1),np.prod(2*m+1))<100000,'Ewald sum too large')
        cells=grid(n)@a
        self.recip=grid(m)@g
        self.recip=self.recip[np.linalg.norm(self.recip,axis=1)<14*eta+np.linalg.norm(g,axis=1).sum()*.5]
        self.eta=eta
        energy=-np.pi*self.z.sum()**2/(2*eta**2*v)-eta/np.sqrt(np.pi)*np.dot(self.z,self.z)
        G=self.recip
        w=coul(G)*np.exp(-np.sum(G*G,axis=1)/(4*eta**2))/v
        s=np.exp(1j*self.xyz@G.T)
        energy+=.5*np.dot(w,abs(self.z@s)**2)
        self.real=[]
        self.force=np.zeros((self.n,3))
        for i in range(self.n):
            zi=s[i]*(self.z@s).conj()
            self.force[i]+=self.z[i]*(zi.imag*w)@G
            for j in range(self.n):
                x=self.xyz[i]-self.xyz[j]-cells
                r=np.linalg.norm(x,axis=1)
                if i!=j:check(r.min()>.6,'Periodic sites overlap')
                mask=(r>1e-9)&(r<real_cut)
                r=r[mask];x=x[mask]
                charge=self.z[i]*self.z[j]
                u=erfc(eta*r)/r
                energy+=.5*charge*sum(u)
                f=2*eta/math.sqrt(np.pi)*np.exp(-(eta*r)**2)
                b=(u+f)/r**2
                self.force[i]+=charge*b@x
                h=(3*b+2*eta**2*f)[:,None,None]*(x[:,:,None]*x[:,None,:]/r[:,None,None]**2)-b[:,None,None]*np.eye(3)
                self.real.append((i,j,cells[mask],charge*h))
        self.ion_energy=energy
        self.self_term=-self.ion_pairs(np.zeros(3)).sum(axis=2)

    def ion_pairs(self,q):
        g=self.recip+q
        f=coul(g)*np.exp(-np.sum(g*g,axis=1)/(4*self.eta**2))/self.vol
        v=(self.z[:,None]*np.exp(1j*self.xyz@g.T)*np.sqrt(f))[:,None,:]*g.T[None,:,:]
        v=v.reshape(3*self.n,-1)
        h=(v@v.conj().T).reshape(self.n,3,self.n,3)
        for i,j,c,r in self.real:
            h[i,:,j,:]-=np.einsum('l,lij->ij',np.exp(1j*c@q),r)
        return h

    def ground(self):
        vext=self.local.sum(axis=0)
        # Start from broad neutralizing valence clouds.
        v=vext+self._coul*(self.z@np.exp(-1j*self.xyz@self.g.T))*np.exp(-.5*(self.g*self.g).sum(axis=1))/self.vol
        history=[]
        for step in range(1,self.p['maxCycles']+1):
            self.deadline()
            self.e=[];self.c=[]
            rho=np.zeros(self.ng,dtype=complex)
            ke=0.
            for ij,t in zip(self.ij,self.kin):
                e,c=eigh(v[ij]+np.diag(t),driver='evd')
                self.e.append(e);self.c.append(c)
                occ=c[:,:self.no]
                d=occ@occ.conj().T
                rho+=self.nper*collect(d,ij,self.ng)
                ke+=2/self.nk*t@d.diagonal().real
            real=self.transform(rho,True).real
            check(real.min()>-1e-9 and abs(rho[0].real*self.vol-2*self.no)<1e-9,'Density normalization failed')
            exc,vxc,fxc,_=self.libxc.eval_xc('lda,vwn',np.maximum(real,1e-14),deriv=2)
            vnew=vext+self._coul*rho+self.transform(vxc[0])
            dv=vnew-v
            residual=float(np.max(abs(dv)))
            if residual<self.p['toleranceHa']:break
            v=mixing(history,vnew,dv)
        else:raise ValueError('SCF did not converge')
        self.energy=ke+self.vol*(np.vdot(rho,vext+.5*rho*self._coul).real+np.mean(real*exc))+self.ion_energy
        self.rho=rho;self.fxc=fxc[0];self.scfCycles=step;self.scfResidual=residual
        self.e2=np.array([e[self.no-1:self.no+1] for e in self.e])
        self.gap=self.e2[:,1].min()-self.e2[:,0].max()
        check(self.gap>1e-5,'A sampled insulating ground state is required')
        self.bare0=(-1j*self.g.T[None,:,:]*self.local[:,None,:]).reshape(3*self.n,-1)
        self.force-=self.vol*(self.bare0@rho.conj()).real.reshape(self.n,3)
        self.onsite=-self.vol*np.einsum('g,ig,ga,gb->iab',rho.conj(),self.local,self.g,self.g,optimize=True).real
        return self

    def response(self,idx):
        # Periodic component of exp(i q.r) times a periodic perturbation.
        q=self.k[idx]
        g=self.g+q
        ker=coul(g)
        bare=(-1j*g.T[None,:,:]*self.ionic(g)[:,None,:]).reshape(3*self.n,-1)
        targets=indices(self.kidx+self.kidx[idx],self.mesh)
        maps=[]
        for i,j in enumerate(targets):
            w=np.rint(self.frac[j]-self.frac[i]-self.frac[idx]).astype(int)
            maps.append(indices(self.ig[j][:,None]-self.ig[i][None,:]+w,self.shape))
        v=bare
        history=[]
        for step in range(1,self.p['maxCycles']+1):
            self.deadline()
            rho=np.zeros_like(bare)
            for i,j in enumerate(targets):
                # Full virtual sum solves the projected Sternheimer equation.
                o=self.c[i][:,:self.no];u=self.c[j][:,self.no:]
                de=self.e[i][None,:self.no]-self.e[j][self.no:,None]
                dc=u@((u.conj().T@(v[:,maps[i]]@o))/de)
                dp=dc@o.conj().T
                # Bra and ket response are equal after time reversal.
                for a,d in enumerate(dp):
                    rho[a]+=(2*self.nper)*collect(d,maps[i],self.ng)
            xc=self.transform(self.transform(rho,True)*self.fxc)
            vnew=bare+rho*ker+xc
            dv=vnew-v
            err=float(np.max(abs(dv)))
            if err<self.p['toleranceHa']:break
            v=mixing(history,vnew,dv)
        else:raise ValueError('DFPT response did not converge')
        h=self.ion_pairs(q)
        for a in range(self.n):h[a,:,a,:]+=self.self_term[a]+self.onsite[a]
        h=h.reshape(3*self.n,-1)+self.vol*bare.conj()@rho.T
        anti=float(np.max(abs(h-h.T.conj())))
        check(anti<max(2e-6,self.p['toleranceHa']*300),'Non-Hermitian force constants. Tighten tolerance.')
        h=(h+h.T.conj())*.5
        asr=0.
        if idx==0:
            projector=np.kron(np.eye(self.n)-np.ones((self.n,self.n))/self.n,np.eye(3))
            asr=float(np.max(abs(h-projector@h@projector)))
            h=projector@h@projector
        ms=np.repeat(self.masses**-.5,3)
        dyn=h*ms[:,None]*ms[None,:]
        w2,modes=eigh(dyn)
        if idx==0:
            acoustic=np.argsort(abs(w2))[:3]
            check(max(abs(w2[acoustic]))<1e-14,'Acoustic projection failed')
            w2[acoustic]=0.
        omega=np.sign(w2)*np.sqrt(abs(w2))
        return dict(q=self.frac[idx].tolist(),cycles=step,residualHaPerBohr=err,
                    asrCorrection=asr,hermitianError=anti,
                    forceConstantsReal=(h.real*HA/BOHR**2).tolist(),forceConstantsImag=(h.imag*HA/BOHR**2).tolist(),
                    frequencyTHz=(omega*THZ).tolist()), omega,modes*ms[:,None],v,maps,targets


def collect(d,idx,n):
    i=idx.ravel()
    return np.bincount(i,d.real.ravel(),minlength=n)+1j*np.bincount(i,d.imag.ravel(),minlength=n)


def occupations(E,mu,t):
    return expit((mu-E)/(KB*t)) if t else (E<mu).astype(float)


def bose(omega,t):
    return 1/np.expm1(np.minimum(omega/(KB*t),700)) if t else np.zeros_like(omega)


def dw_tensor(deriv,energies,band):
    """Rigid-ion sum-rule reconstruction of the atom-diagonal *half* Hessian."""
    d=energies[band]-energies
    valid=np.arange(len(d))!=band
    if np.min(abs(d[valid]))<1e-7:return None
    local=deriv[:,:,valid]
    block=-np.einsum('iam,bm,m->iab',local.conj(),local.sum(axis=0),1/d[valid],optimize=True).real
    return (block+block.transpose(0,2,1))*.5


def fan_terms(d,g2,omega,f,b,eta,self_band=None):
    # g2 shape (mode, final band). d = initial energy minus final energy.
    shift=rate=half=0.
    for de,factor in ((d-omega[:,None],1-f+b[:,None]), (d+omega[:,None],f+b[:,None])):
        scale=g2*factor
        shift+=np.sum(scale*de/(de*de+eta**2))
        # An identical initial and final state at Gamma cannot scatter
        # by a finite-energy phonon. Avoid artificial broadening tails here.
        if self_band is not None:scale[:,self_band]=0.
        rate+=np.sum(scale*np.exp(-.5*(de/eta)**2))
        half+=np.sum(scale*np.exp(-2.*(de/eta)**2))
    factor=np.sqrt(2*np.pi)/eta/HBAR_FS
    return shift,rate*factor,half*factor*2


def transport(energies,vel,mu,t,rate,band,vol):
    # Spin restricted. One near-edge band per carrier type.
    if not t:return None
    x=(energies-mu)/(KB*t)
    pop=expit(-x if band else x)
    derivative=expit(x)*expit(-x)
    active=derivative>1e-9*max(derivative)
    if not np.any(active) or pop.sum()<1e-250:return None
    if np.min(rate[active])<1e-12:return None
    density=2*pop.mean()/(vol*(BOHR*1e-10)**3)
    v=vel[active]
    sigma=2*E_C/(vol*(BOHR*1e-10)**3*len(rate))*np.einsum(
        'ia,ib,i->ab',v,v,derivative[active]/rate[active])*1e-15/(KB*HA*t)
    mobility=sigma/(E_C*density)*1e4
    return dict(mobilityCm2Vs=mobility.tolist(),sigmaSm=sigma.tolist(),
                concentrationCm3=float(density*1e-6),activeK=int(active.sum()))


class Energies:
    def __init__(self,solver):
        self.p=p=solver
        self.mu=solver.p.get('chemicalPotentialEV',.5*HA*(p.e2[:,1].min()+p.e2[:,0].max()))/HA
        self.temps=p.p['temperaturesK'];self.eta=p.p['broadeningEV']/HA
        self.vel=np.array([abs(c[:,p.no-1:p.no+1].T)**2@g for c,g in zip(p.c,p.gs)])*V_M_S
        self.dw={}
        self.good=np.ones((p.nk,2),dtype=bool)
        self.sum=np.zeros((len(self.temps),p.nk,2,4))
        self.oppositeK=indices(-p.kidx,p.mesh)
        self.edges=[int(p.e2[:,0].argmax()),int(p.e2[:,1].argmin())]

    def accumulate(self,q,omega,u,v,maps,targets,paired):
        p=self.p
        take=omega>1e-9
        w=omega[take]
        displacements=u[:,take]/np.sqrt(2*w)
        temperatures=[bose(w,t) for t in self.temps]
        d=displacements.reshape(p.n,3,-1)
        cm=np.zeros((2,2,len(w)))
        for i,j in enumerate(targets):
            for band in range(2):
                k=p.no-1+band
                coeff=p.c[i][:,k]
                # Response operator at q for the two initial near-edge bands.
                h=(v[:,maps[i]]@coeff)@p.c[j].conj()
                if q==0:
                    dw=dw_tensor(h.reshape(p.n,3,-1),p.e[i],k)
                    self.dw[i,band]=dw
                    self.good[i,band]=dw is not None
                if not self.good[i,band]:continue
                g=displacements.T@h
                g2=abs(g)**2
                if i==self.edges[band]:
                    cm[0,band]=np.sqrt(g2.sum(axis=1))*HA*1000
                if paired and self.oppositeK[i]==self.edges[band]:
                    cm[1,band]=np.sqrt(g2.sum(axis=1))*HA*1000
                second=np.einsum('iav,ibv,iab->v',d.conj(),d,self.dw[i,band]).real
                delta=p.e[i][k]-p.e[j]
                for ix,t in enumerate(self.temps):
                    f=occupations(p.e[j],self.mu,t)
                    b=temperatures[ix]
                    shift,rate,half=fan_terms(delta,g2,w,f,b,self.eta,k if i==j else None)
                    add=np.array([shift,second@(2*b+1),rate,half])/p.nk
                    self.sum[ix,i,band]+=add
                    # Time reversal maps (k,q) to (-k,-q) for this real,
                    # non-magnetic local Hamiltonian. This saves one DFPT solve.
                    if paired:self.sum[ix,self.oppositeK[i],band]+=add
        return cm.tolist()

    def evaluate(self):
        p=self.p;rows=[];results=[]
        for t,block in zip(self.temps,self.sum):
            terms=block[:,:,:2]*1000*HA
            shifted=p.e2*HA+terms.sum(axis=2)*.001
            i,j=shifted[:,0].argmax(),shifted[:,1].argmin()
            fan,dw=terms[j,1]-terms[i,0]
            gap=shifted[j,1]-shifted[i,0]
            shift=(gap-p.gap*HA)*1000
            stats=[]
            for band in range(2):
                s=block[:,band,2:]
                times=[None if a<1e-12 or not self.good[l,band] else 1/float(a) for l,a in enumerate(s[:,0])]
                stats.append(dict(lifetimeFs=times,ratePerFs=s[:,0].tolist(),halfWidthRatePerFs=s[:,1].tolist()))
                if min(p.mesh)<3 or not t or not self.good[:,band].all():continue
                for m,label in enumerate(('transport','halfWidthTransport')):
                    item=transport(p.e2[:,band],self.vel[:,band],self.mu,t,s[:,m],band,p.vol)
                    if item:stats[-1][label]=item
                x=stats[-1]
                x['broadeningCheck']='unresolved'
                if 'transport' in x and 'halfWidthTransport' in x:
                    full=np.asarray(x['transport']['mobilityCm2Vs'])
                    half=np.asarray(x['halfWidthTransport']['mobilityCm2Vs'])
                    norm=max(np.linalg.norm(full),np.linalg.norm(half))
                    if norm>0:
                        change=float(np.linalg.norm(half-full)/norm)
                        x['mobilityRelativeChange']=change
                        x['broadeningCheck']='sensitive' if change>.2 else 'passes-width-only'
            moved=(i!=self.edges[0] or j!=self.edges[1])
            rows.append([t,float(fan),float(dw),float(shift),float(gap)])
            results.append(dict(temperatureK=t,gapEV=float(gap),shiftMeV=float(shift),fanAtNewEdgesMeV=float(fan),
                dwAtNewEdgesMeV=float(dw),edgeChanged=bool(moved),newEdges=[int(i),int(j)],
                fanMeV=terms[:,:,0].tolist(),dwMeV=terms[:,:,1].tolist(),holes=stats[0],electrons=stats[1]))
        return rows,results


def calculate(job):
    from pyscf import lib
    spec=validate(job)
    with lib.with_omp_threads(spec['cores']):
        p=PW(spec).ground()
        return report(p)


def report(p):
    settings=p.p
    data=Energies(p)
    max_force=float(abs(p.force).max())*HA/BOHR
    warnings=[
        'Plane-wave LDA/VWN, local GTH-PADE. Test cutoff, k/q mesh and the equilibrium geometry independently.',
        'Only the requested commensurate q points. No long-range polar, LO–TO, SOC or thermal expansion corrections.']
    if min(p.mesh)<3:
        warnings.append('Fewer than three points along a reciprocal axis. No mobility estimate.')
    blocked=[]
    if settings['phononsOnly']:blocked.append('phononsOnly requested')
    if max_force>.01:
        blocked.append('Residual force component exceeds 0.01 eV/Å. Relax at the chosen cutoff and mesh.')
    phonons=[None]*p.nk
    for q in range(p.nk):
        opposite=int(data.oppositeK[q])
        if opposite<q:continue
        row,w,u,v,maps,targets=p.response(q)
        paired=opposite!=q
        if row['asrCorrection']>5e-5:
            blocked.append('Large acoustic sum-rule correction at Γ. Tighten SCF and response tolerance.')
        if np.min(w)<-1e-9:blocked.append('Imaginary mode at q index '+str(q))
        if (abs(w)<1e-9).sum()>(3 if q==0 else 0):blocked.append('Unresolved soft mode at q index '+str(q))
        if not blocked:
            cm,cm_other=data.accumulate(q,w,u,v,maps,targets,paired)
            row['modeCouplingNormMeV']=cm
            if not data.good.all():blocked.append('Degenerate edge band. Diagonal corrections withheld.')
        phonons[q]=row
        if paired:
            mate={**row,'q':p.frac[opposite].tolist(),'timeReversedFrom':q,
                  'forceConstantsImag':(-np.array(row['forceConstantsImag'])).tolist()}
            if 'modeCouplingNormMeV' in row:mate['modeCouplingNormMeV']=cm_other
            phonons[opposite]=mate
    p.deadline()
    if 'chemicalPotentialEV' in settings:
        warnings.append('The chemical potential changes thermal occupations only. The SCF and DFPT reference stays neutral.')
        if not (p.e2[:,0].max()<data.mu<p.e2[:,1].min()):
            blocked.append('Chemical potential outside the gap of the neutral insulating reference.')
    if blocked:
        for record in phonons:record.pop('modeCouplingNormMeV',None)
        columns=['Mode']+['q'+str(i)+' (THz)' for i in range(p.nk)]
        freqs=[r['frequencyTHz'] for r in phonons]
        rows=[[i+1]+list(v) for i,v in enumerate(zip(*freqs))]
        summary=f'DFPT · {p.nk} q · {3*p.n} modes'
        chart=dict(xLabel='Mode',yLabel='Frequency (THz)',x=list(range(1,3*p.n+1)),
                   series=[dict(label='q'+str(i),values=v) for i,v in enumerate(freqs)])
        warnings.extend(blocked)
        curve=[]
    else:
        columns=['T (K)','Fan (meV)','DW (meV)','ΔEg (meV)','Eg (eV)']
        rows,curve=data.evaluate()
        summary=f"DFPT · ΔEg {rows[0][3]:+.4g} meV at {rows[0][0]:g} K"
        chart=dict(xLabel='T (K)',yLabel='Shift (meV)',x=settings['temperaturesK'],series=[
                   dict(label=n,values=[a[j] for a in rows]) for j,n in enumerate(['Fan','DW','Total'],1)])
        warnings.extend(['Diagonal on-shell Fan and rigid-ion Debye–Waller. Only the VBM and CBM bands are shifted.',
                         'Microscopic linewidths use Gaussian broadening. Test the half-width values. Sparse phase space can strongly bias lifetimes and mobility.'])
        if not any('transport' in r[b] for r in curve for b in ('holes','electrons')):
            warnings.append('No resolved mobility. Require positive temperature, a 3D mesh and nonzero rates in the active window.')
        elif any(r[b].get('broadeningCheck') in ('sensitive','unresolved') for r in curve for b in ('holes','electrons')):
            warnings.append('Mobility is unresolved or changes by over 20% when the width is halved for some carriers. Inspect broadeningCheck before using any tensor.')
        if any(r['edgeChanged'] for r in curve):
            warnings.append('Band edges moved. The total includes the change of uncorrected energies at the new extrema.')
        if min(r['gapEV'] for r in curve)<=0:
            warnings.append('The correction closes the insulating gap. The perturbative model may have failed.')
    return dict(format='aether.lattice-response.v1',kind='latticeResponse',settings=settings,
                engine='Aether PW LDA DFPT',converged=True,convergenceScope='SCF and DFPT residuals only',
                physicalConvergence='unresolved',summary=summary,chart=chart,table=dict(columns=columns,rows=rows),
                scfCycles=p.scfCycles,scfResidualHa=p.scfResidual,energyHa=float(p.energy),gapEV=float(p.gap*HA),
                forcesEVPerA=(p.force*HA/BOHR).tolist(),maxForceEVPerA=max_force,
                chemicalPotentialEV=float(data.mu*HA),kpoints=p.frac.tolist(),planeWaves=[len(a) for a in p.ig],
                fftMesh=list(p.shape),phonons=phonons,curve=curve,edgeBandsEV=(p.e2*HA).tolist(),
                velocitiesMS=data.vel.tolist(),withheld=blocked,warnings=warnings,elapsedSeconds=time.perf_counter()-p.start)


if __name__=='__main__':
    try:
        raw=sys.stdin.buffer.read(131073)
        check(len(raw)<=131072,'Use a smaller input')
        with contextlib.redirect_stdout(sys.stderr):
            result=calculate(json.loads(raw.decode('utf-8-sig')))
        print(json.dumps(result,allow_nan=False,separators=(',',':')))
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)
