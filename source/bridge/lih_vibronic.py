"""Self-consistent static phonon response of rocksalt LiH/D at Γ, X and L.

The calculation tracks the trace of the three folded X valleys under a
commensurate frozen displacement. It is an alternative to a smeared-ion
mean field. Never add its zero-point shift to a periodic NEO gap.
"""
import json
import itertools
import math
import os
from pathlib import Path
import runpy
import time

if __name__=='__main__':
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ[key]='1'

import numpy as np
from scipy import fft
from scipy.linalg import qr

lr=runpy.run_path(str(Path(__file__).with_name('lattice_response.py')))
HA,THZ,AMU,BOHR,PW,check=[lr[k] for k in ('HA','THZ','AMU','BOHR','PW','check')]
MASS={'H':1.007825,'D':2.014102}
# Integer supercell rows in the fcc primitive basis. X=(0,1/2,1/2),
# L=(1/2,1/2,1/2). Each added primitive cell reverses displacement.
TRANSFORMS={'G':np.eye(3,dtype=int),'X':np.array([[-1,1,1],[1,0,0],[0,1,-1]]),
            'L':np.array([[1,-1,0],[0,1,-1],[0,1,1]])}
DIRECTIONS={'G':[(1,0,0)],'X':[(1,0,0),(0,1,0)],'L':[(1,1,1),(1,-1,0)]}


def fold(tag,n):
    t=TRANSFORMS[tag]
    result={}
    for k in np.indices((n,)*3).reshape(3,-1).T:
        x=(k@t.T)%n
        x=tuple(int(i) for i in x)
        valley=(np.count_nonzero(k==n//2)==2 and np.count_nonzero(k)==2)
        result[x]=result.get(x,0)+int(valley)
    assert len(result)*round(np.linalg.det(t))==n**3 and sum(result.values())==3
    for v,m in result.items():
        w=tuple((-np.asarray(v))%n)
        if v>w:continue
        yield (np.array(v)/n+.5)%1-.5,m,(1 if v==w else 2)/len(result)


class Crystal:
    ionic=PW.ionic
    _ewald=PW._ewald
    ion_pairs=PW.ion_pairs

    def __init__(self,lattice,tag,mode,ul,uh,basis,n,cut):
        from pyscf.pbc import gto
        primitive=lattice/(2*BOHR)*(1-np.eye(3))
        self.a=TRANSFORMS[tag]@primitive
        self.b=2*np.pi*np.linalg.inv(self.a).T
        self.vol=np.linalg.det(self.a)
        self.ncells=round(np.linalg.det(TRANSFORMS[tag]))
        self.n=2*self.ncells
        self.no=self.n
        self.tag=tag
        d=np.asarray(DIRECTIONS[tag][mode])
        d=d/np.linalg.norm(d)
        h=np.array([lattice/(2*BOHR),0,0])
        coords=[ul*d,h+uh*d]
        if tag!='G':
            t=primitive[1] if tag=='X' else -2*h
            coords.extend([t-ul*d,t+h-uh*d])
        self.xyz=np.asarray(coords)
        self.z=np.array([3,1]*self.ncells)
        self.pp=[gto.pseudo.load('gth-pade',s) for s in ('Li','H')]*self.ncells
        check(all(p[4]==0 and sum(p[0])==z for p,z in zip(self.pp,self.z)),
              'Only the three-electron Li and one-electron H local potentials are supported')
        self._ewald()
        self.c=gto.M(atom=list(zip(['Li','H']*self.ncells,self.xyz)),a=self.a,
                    basis=basis,pseudo={'Li':self.pp[0],'H':self.pp[1]},
                    unit='Bohr',precision=1e-8,verbose=0)
        self.cut=cut
        r=np.sqrt(2*cut)
        self.shape=tuple(fft.next_fast_len(math.floor(x*4*r/(2*np.pi))+1) for x in np.linalg.norm(self.a,axis=1))
        self.ng=math.prod(self.shape)
        v=np.indices(self.shape,dtype=int).reshape(3,-1).T
        self.index=(v+np.array(self.shape)//2)%self.shape-np.array(self.shape)//2
        self.g=self.index@self.b
        self.coul=lr['coul'](self.g)
        self.local=self.ionic(self.g)
        self.ext=self.local.sum(axis=0)
        self.klist=list(fold(tag,n))
        self.nk=n**3//self.ncells
        self.mesh=n

    def symmetry(self):
        # Little group of the actual distorted cell. Include translations
        # swapping the two primitive cells and the phase of each operation.
        # Work only inside the alias-free product sphere |G| <= 2 sqrt(2 E).
        inv=np.linalg.inv(self.a)
        used=np.flatnonzero(np.sum(self.g**2,axis=1)<=8*self.cut+1e-9)
        offsets=[]
        phases=[]
        transforms=[]
        fixed_origin=self.tag=='G' and not self.xyz[0].any()
        for perm in itertools.permutations(range(3)):
            for signs in itertools.product((-1,1),repeat=3):
                rot=np.eye(3)[list(perm)]*signs
                op=self.a@rot@inv
                if np.max(abs(op-op.round()))>1e-9:continue
                op=op.round().astype(int)
                transform=self.xyz@rot
                for t in self.xyz[::2]-transform[0]:
                    d=(transform[:,None]+t-self.xyz[None,:])@inv
                    match=(np.max(abs(d-d.round()),axis=-1)<1e-9)&(self.z[:,None]==self.z)
                    if not match.any(axis=1).all():continue
                    transforms.append(np.linalg.inv(op).T.round().astype(int))
                    offsets.append(lr['indices'](self.index[used]@op.T,self.shape))
                    if not fixed_origin:
                        phases.append(np.exp(-1j*(self.g[used]@t)))
        offsets=np.asarray(offsets)
        phases=np.asarray(phases)
        def sym(rho):
            out=np.zeros_like(rho)
            # At Γ with the sole Li at the origin all translations vanish.
            terms=rho[offsets]
            if phases.size:
                terms*=phases
            out[used]=terms.mean(axis=0)
            return out
        reps={}
        for k,m,weight in self.klist:
            images=np.asarray([k@o for o in transforms])
            # n is even. Each representative has a fixed number of X valleys
            # unless a translation-preserving symmetry is broken.
            images=np.rint(np.vstack((images,-images))*self.mesh).astype(int)%self.mesh
            key=min(map(tuple,images))
            if key not in reps:reps[key]=[k,m,weight]
            else:
                check((reps[key][1]>0)==(m>0),'Incompatible X star')
                reps[key][1]+=m
                reps[key][2]+=weight
        return list(reps.values()),sym

    def to_real(self,v):
        return fft.ifftn(v.reshape(self.shape),norm='forward').real.ravel()

    def rec(self,v):
        return fft.fftn(v.reshape(self.shape),norm='forward').ravel()

    def make_orbitals(self,k,fast,offset=None):
        # Direct orthonormalization of Fourier columns avoids ill-conditioned
        # normal equations. On TRIM k points exploit conjugate G+k pairs.
        from pyscf.gto.ft_ao import ft_ao
        g=self.g+k@self.b
        energy=.5*np.einsum('ij,ij->i',g,g)
        use=energy<=self.cut+1e-10
        if offset is not None:
            # Differentiate at fixed reciprocal indices, avoiding spurious
            # jumps when a plane wave enters the kinetic-energy sphere.
            check(not fast,'The k derivative needs complex Bloch functions')
            g+=offset
            energy=.5*np.einsum('ij,ij->i',g,g)
        idx=np.flatnonzero(use)
        real=fast and np.array_equal(np.rint(2*k),2*k)
        if real:
            reverse=lr['indices'](-self.index[idx]-np.rint(2*k).astype(int),self.shape)
            check(use[reverse].all(),'Incomplete reciprocal pairs')
            positive=idx[idx<reverse]
            negative=reverse[idx<reverse]
            single=idx[idx==reverse]
            co=ft_ao(self.c,g[np.r_[single,positive]])
            s=len(single)
            x=np.vstack((co[:s].real,np.sqrt(2.)*co[s:].real,np.sqrt(2.)*co[s:].imag))
            t=energy[np.r_[single,positive,negative]]
        else:
            x=ft_ao(self.c,g[idx])
            t=energy[idx]
        check(x.shape[0]>=x.shape[1],'Insufficient plane waves')
        x,R=qr(x,mode='economic',check_finite=False)
        sv=np.linalg.svd(R,compute_uv=False)
        check(sv[-1]>1e-11*sv[0],'Nearly dependent Bloch columns')
        kinetic=(x.conj().T*t)@x
        c=np.zeros((len(R),self.ng),complex)
        if real:
            stop=s+len(positive)
            c[:,single]=x[:s].T
            c[:,positive]=(x[s:stop]+1j*x[stop:]).T/np.sqrt(2.)
            c[:,negative]=c[:,positive].conj()
        else:
            c[:,idx]=x.T
        a=fft.ifftn(c.reshape(-1,*self.shape),axes=(1,2,3),norm='ortho',overwrite_x=True).reshape(len(R),-1)
        if real:
            # exp(i k·r) makes these Bloch orbitals real. Its common phase
            # cancels from every local density and Hamiltonian matrix.
            a*=np.exp(2j*np.pi*(self.index@(k/np.array(self.shape))))[None,:]
            check(abs(a.imag).max()<1e-10,'Broken time reversal')
            a=a.real
        return np.ascontiguousarray(a.T),kinetic,float(sv[-1]/sv[0])

    def solve(self,fast=True,tol=1e-10,symmetry=True,initial=None,*,keep_occupied=False):
        from pyscf.dft import libxc
        start=time.perf_counter()
        blocks=[]
        klist,project=self.symmetry() if symmetry else (self.klist,None)
        # Optional short-lived handoff to the Γ polarization derivative.
        # Retain just the occupied space of the last SCF iteration.
        self.occupied={}
        self.field_grid=(klist,project) if keep_occupied else None
        keep_occupied=keep_occupied and self.ng*self.no*len(klist)*16<=64*2**20
        check(self.ng*self.c.nao_nr()*(len(klist)+5)*16<1.6e9,
              'Reduce cutoff, basis or k grid for the local memory limit')
        for k,m,weight in klist:
            a,t,sv=self.make_orbitals(k,fast)
            if fast and np.iscomplexobj(a):
                # Store separate real blocks once, without a conjugate copy.
                a=(np.ascontiguousarray(a.real),np.ascontiguousarray(a.imag))
            blocks.append((a,t,sv,m,weight))
        orbital_seconds=time.perf_counter()-start
        if initial is None:
            v=self.ext+self.coul*(self.z@np.exp(-1j*self.xyz@self.g.T))*np.exp(-.5*np.sum(self.g**2,axis=1))/self.vol
        else:
            v=self.ext+initial
        history=[]
        for step in range(60):
            potential=self.to_real(v)
            density=np.zeros(self.ng)
            ke=0.
            xgap=0.
            vbm=-np.inf
            cbm=np.inf
            separation=np.inf
            for j,(a,t,_,m,w) in enumerate(blocks):
                if isinstance(a,tuple):
                    # A=R+iI. For a real diagonal V, IᵀVR=(RᵀVI)ᵀ.
                    # Evaluate A†VA with three real products.
                    re,im=a
                    wi=im*potential[:,None]
                    mix=re.T@wi
                    h=t+(re.T@(re*potential[:,None])+im.T@wi+1j*(mix-mix.T))
                    del wi
                else:
                    h=t+a.conj().T@(a*potential[:,None])
                e,c=np.linalg.eigh(h)
                no=self.no
                occ=c[:,:no]
                if isinstance(a,tuple):
                    cr,ci=occ.real.copy(),occ.imag.copy()
                    psi=(re@cr-im@ci)+1j*(re@ci+im@cr)
                else:
                    psi=a@occ
                if keep_occupied:
                    self.occupied[tuple(klist[j][0])]=psi
                if fast:
                    components=psi.view(float)
                    density+=2*w*np.einsum('ij,ij->i',components,components)
                else:
                    density+=2*w*np.sum(abs(psi)**2,axis=1)
                ke+=2*w*np.sum(occ.conj()*(t@occ)).real
                vbm=max(vbm,e[no-1])
                cbm=min(cbm,e[no])
                if m:
                    repeats=round(w*self.nk)
                    check(m%repeats==0,'Inconsistent valley multiplicity')
                    nband=round(m/repeats)
                    # At q=X, two X valleys fold to one supercell k. Trace
                    # their split manifold rather than selecting a lower cusp.
                    xgap+=repeats*np.sum(e[no:no+nband]-e[no-nband:no])/3
                    separation=min(separation,e[no+nband]-e[no+nband-1],e[no-nband]-e[no-nband-1])
            check(abs(density.sum()-2*self.no)<1e-9,'Wrong electron count')
            rho=self.rec(density*self.ng/self.vol)
            if project:
                rho=project(rho)
                density=self.to_real(rho)*self.vol/self.ng
            exc,vxc=libxc.eval_xc('lda,vwn',np.maximum(density*self.ng/self.vol,1e-15),deriv=1)[:2]
            new=self.ext+self.coul*rho+self.rec(vxc[0])
            dv=new-v
            err=abs(dv).max()
            if err<tol:break
            v=lr['mixing'](history,new,dv)
        else:raise ValueError('Frozen phonon SCF did not converge')
        check(cbm-vbm>1e-4 and separation>1e-4,'Unresolved X manifold')
        energy=(ke+self.vol*np.vdot(rho,self.ext+.5*self.coul*rho).real+density@exc+self.ion_energy)/self.ncells
        self.rho=rho
        self.potential=potential
        return dict(xGapEV=xgap*HA,sampledGapEV=(cbm-vbm)*HA,nearestOtherBandEV=separation*HA,
                    energyHa=energy,residualHa=err,cycles=step+1,fft=list(self.shape),nK=len(blocks),
                    minRatio=min(x[2] for x in blocks),orbitals=len(blocks[0][1]),orbitalSeconds=orbital_seconds,
                    seconds=time.perf_counter()-start)


def points(settings,tag):
    lattice,n,basis,cut,dx=[settings[k] for k in ('latticeA','kMesh','basis','cutoffHa','stepA')]
    u=dx/BOHR
    c=Crystal(lattice,tag,0,0.,0.,basis,n,cut)
    def run(crystal,initial=None):
        return crystal.solve(fast=settings['realTRIM'],symmetry=settings['symmetry'],tol=settings['toleranceHa'],
                             initial=initial)
    base=run(c)
    points={}
    for mode in range(len(DIRECTIONS[tag])):
        # A domain translation (or inversion at Gamma) relates opposite
        # signs. At L, site inversion forbids mixed Li-H terms.
        directions=['H'] if tag=='G' else (['H','Li'] if tag=='L' else ['H','Li','both'])
        for key in directions:
            trial=Crystal(lattice,tag,mode,u if key!='H' else 0.,u if key!='Li' else 0.,basis,n,cut)
            p=run(trial,c.rec(c.potential)-c.ext if settings.get('reuse') else None)
            p['frozenHaBohr2']=2*(trial.ion_energy-c.ion_energy+
                c.vol*np.vdot(c.rho,trial.ext-c.ext).real)/c.ncells/u**2
            p['screenedHaBohr2']=2*(p['energyHa']-base['energyHa'])/u**2
            p['gapEVBohr2']=2*(p['xGapEV']-base['xGapEV'])/u**2
            points[str(mode)+key]=p
    return dict(tag=tag,base=base,points=points)


LI_MASS=7.016004
DEGENERACIES={'G':[3],'X':[3,6],'L':[4,8]}


def phonon_matrix(tag,mode,table,key):
    """Harmonic block in sublattice order [Li,H]."""
    def val(kind):return table[str(mode)+kind][key]
    b=val('H')
    a=b if tag=='G' else val('Li')
    mix={'G':-b,'L':0.}.get(tag)
    if tag=='X':mix=(val('both')-a-b)/2
    return np.array([[a,mix],[mix,b]])


def harmonic(data):
    """Adiabatic trace gap, bare analytic Γ (short-circuit) and X,L."""
    results={}
    for iso,m in MASS.items():
        ml,mh=np.array([LI_MASS,m])*AMU
        root=np.diag([ml**-.5,mh**-.5])
        total=var=0.
        modes=[]
        stable=True
        for tag,counts in DEGENERACIES.items():
            for i,g in enumerate(counts):
                table=data[tag]['points']
                phi=phonon_matrix(tag,i,table,'screenedHaBohr2')
                gap=phonon_matrix(tag,i,table,'gapEVBohr2')
                if tag=='G':
                    mu=ml*mh/(ml+mh)
                    us=np.array([[-mh,ml]])/(ml+mh)/np.sqrt(mu)
                    ws=[phi[1,1]/mu]
                else:
                    ws,u=np.linalg.eigh(root@phi@root)
                    us=(root@u).T
                for w2,u in zip(ws,us):
                    w=np.sign(w2)*np.sqrt(abs(w2))
                    delta=None
                    if w>0:
                        delta=g*(u@gap@u)/(4*8*w)
                        total+=delta
                        var+=g*u[1]**2/(2*8*w)
                    else:stable=False
                    modes.append(dict(tag=tag,direction=i,multiplicity=g,frequencyTHz=w*THZ,shiftEV=delta))
        results[iso]=dict(modes=modes,rmsA=np.sqrt(var)*BOHR if stable else None,
                          correctionEV=total if stable else None)
    stable=all(r['correctionEV'] is not None for r in results.values())
    results.update(status='sampled' if stable else 'unstable',physicalConvergence='unresolved',
                   shiftDminusHmeV=(results['D']['correctionEV']-results['H']['correctionEV'])*1000 if stable else None)
    return results


def frohlich(p,ng=48):
    """Continuum Fan term with dynamic LO denominator and ellipsoidal masses."""
    eps=p['epsilonInfinity']
    k=p['forceHaBohr2']
    check(eps>1 and k>0,'Need real stable insulating polar response')
    k_lo=k+4*np.pi*p['effectiveChargeH']**2/(eps*p['volumeBohr3'])
    eps0=eps*k_lo/k
    x,w=np.polynomial.legendre.leggauss(ng)
    carriers={}
    for name in ('electron','hole'):
        masses=p['massElectronUnits']
        ml=masses['longitudinal'][name]
        mt=masses['transverse'][name]
        check(ml>0 and mt>0,'Positive mass magnitudes required')
        inv=x*x/ml+(1-x*x)/mt
        carriers[name]=.5*np.sum(w/np.sqrt(inv))
    ans={}
    for iso,m in MASS.items():
        mu=m*LI_MASS/(m+LI_MASS)*AMU
        omega=np.sqrt(k_lo/mu)
        alpha={c:(1/eps-1/eps0)*sr/np.sqrt(2*omega) for c,sr in carriers.items()}
        ans[iso]=dict(toTHz=np.sqrt(k/mu)*THZ,loTHz=omega*THZ,alpha=alpha,
                      correctionEV=-sum(alpha.values())*omega*HA)
    ans.update(epsilonStatic=eps0,shiftDminusHmeV=1000*(ans['D']['correctionEV']-ans['H']['correctionEV']),
               quadratureOrder=ng,physicalConvergence='unresolved')
    return ans



def polar_response(settings,dk=.002):
    """Γ electric response, field along x. No experimental inputs."""
    from pyscf.dft import libxc
    start=time.perf_counter()
    x=settings
    h=x['stepA']/BOHR
    axis=np.array([1.,0.,0.])
    def make(u,initial=None,keep=False):
        c=Crystal(x['latticeA'],'G',0,0.,u,x['basis'],x['kMesh'],x['cutoffHa'])
        result=c.solve(x['realTRIM'],x['toleranceHa'],x['symmetry'],initial=initial,keep_occupied=keep)
        return c,result
    c,r=make(0.)
    seed=c.rec(c.potential)-c.ext if x.get('reuse') else None
    invert=x.get('inversion')
    plus,rp=make(h,initial=seed,keep=invert)
    if invert:
        reverse=lr['indices'](-c.index,c.shape)
        rm=dict(energyHa=rp['energyHa'],source='inverted positive displacement')
    else:
        minus,rm=make(-h,initial=seed)
    force=(rp['energyHa']+rm['energyHa']-2*r['energyHa'])/h**2
    check(force>0,'Imaginary TO mode: refine k basis and grid')
    def bands(cell,k,dq=None,count=None):
        a,t,_=cell.make_orbitals(k,False,dq)
        e,u=np.linalg.eigh(t+a.conj().T@(cell.potential[:,None]*a))
        return e,a@u[:,:count] if count!=0 else None
    # The field transforms as a displacement along x. Reduce on its
    # little group only. This retains both longitudinal and transverse k.
    ks,project=plus.field_grid if invert else (plus.symmetry() if x['symmetry'] else (plus.klist,None))
    kx=np.array([0.,-.5,-.5])
    edge=None
    blocks=[]
    z=1.
    for k,_,w in ks:
        e,psi=bands(c,k)
        if np.array_equal(k,kx):
            edge=e
        no=c.no
        occ=psi[:,:no]
        def projected(wf):
            return wf@(wf.conj().T@occ)
        # dP/dk and dP/du are independent of eigensolver phase and any
        # unitary rotation of the occupied states.
        position=1j*(projected(bands(c,k,dk*axis,no)[1])-projected(bands(c,k,-dk*axis,no)[1]))/(2*dk)
        positive=plus.occupied.pop(tuple(k),None)
        if positive is None:
            positive=bands(plus,k,count=no)[1]
        elif np.isrealobj(positive):
            # Undo the Bloch phase that made the TRIM columns real.
            positive=positive*np.exp(-2j*np.pi*(c.index@(k/np.array(c.shape))))[:,None]
        # Inversion through Li swaps ±h and reverses k. Time reversal
        # restores k, giving u_{-h,k}(r)=conj(u_{+h,k}(-r)) up to an
        # occupied-space unitary. The projector removes this gauge.
        negative=positive[reverse].conj() if invert else bands(minus,k,count=no)[1]
        du=(projected(positive)-projected(negative))/(2*h)
        z-=4*w*np.vdot(position,du).real
        blocks.append((psi,psi[:,no:].conj().T@position,
                       e[no:,None]-e[None,:no],w))
    fxc=libxc.eval_xc('lda,vwn',np.maximum(c.to_real(c.rho),1e-15),deriv=2)[2][0]
    history=[]
    dv=np.zeros(c.ng)
    for it in range(60):
        alpha=0.
        dn=np.zeros_like(dv)
        for psi,r_cv,de,w in blocks:
            o,v=psi[:,:no],psi[:,no:]
            coeff=-(r_cv+v.conj().T@(dv[:,None]*o))/de
            alpha-=4*w*np.vdot(r_cv,coeff).real
            dn+=4*w*np.sum((v@coeff)*o.conj(),axis=1).real
        dn*=c.ng/c.vol
        rho=c.rec(dn)
        if project:
            rho=project(rho)
            dn=c.to_real(rho)
        new=c.to_real(c.coul*rho)+dn*fxc
        if it==0:independent=1+4*np.pi*alpha/c.vol
        err=abs(new-dv).max()
        if err<1e-8:break
        dv=lr['mixing'](history,new,new-dv)
    else:raise ValueError('Electronic dielectric response failed to converge')
    eps=1+4*np.pi*alpha/c.vol
    check(eps>1,'Invalid clamped dielectric response')
    if edge is None:
        edge=bands(c,kx,count=0)[0]
    masses={}
    for name,d in [('longitudinal',axis),('transverse',np.roll(axis,1))]:
        curv=(bands(c,kx,dk*d,0)[0]+bands(c,kx,-dk*d,0)[0]-2*edge)/dk**2
        check(curv[no]>0 and curv[no-1]<0,'X is not an extremum')
        masses[name]=dict(electron=1/curv[no],hole=-1/curv[no-1])
    del blocks
    return dict(base=r,positive=rp,negative=rm,stepInverseBohr=dk,volumeBohr3=c.vol,
                forceHaBohr2=force,effectiveChargeH=z,epsilonInfinity=eps,
                independentEpsilon=independent,massElectronUnits=masses,fieldIterations=it+1,
                fieldResidual=err,seconds=time.perf_counter()-start)


def calculate(method='polar',mesh=4,cutoff=32.,basis='gth-dzvp',step=.01,lattice=4.08,dk=.002,
              reference=False,reuse=True):
    """Return one isolated model. These approximations must not be added."""
    check(method in ('polar','phonon'),'Use polar or phonon')
    check(type(mesh) is int and mesh in (2,4,6,8,10,12),'Use an even k mesh from 2 to 12')
    check(basis in ('gth-dzvp','gth-tzvp','gth-tzv2p'),'Use a registered GTH basis')
    for val,lo,hi in ((step,.002,.025),(cutoff,10,65),(lattice,3.95,4.2),(dk,.0002,.005)):
        check(lr['number'](val,lo,hi),f'Expected a value between {lo} and {hi}')
    check(type(reference) is bool and type(reuse) is bool,'Boolean flags required')
    opt=not reference
    settings=dict(latticeA=lattice,kMesh=mesh,basis=basis,cutoffHa=cutoff,stepA=step,realTRIM=opt,
                  symmetry=opt,reuse=reuse and opt,inversion=reuse and opt,toleranceHa=1e-10)
    result=dict(format='aether.lih-vibronic.v1',settings=settings,method=method,
                massesU=dict(Li=LI_MASS,**MASS),physicalConvergence='unresolved',
                warnings=['Alternative diagnostics. Do not add these to each other or to a periodic NEO result.',
                          'Fixed lattice. No temperature, anharmonic or excitonic corrections.'])
    if method=='polar':
        result['polar']=p=polar_response(settings,dk)
        result['frohlich']=frohlich(p)
        result['warnings'].append('Continuum, second order, long wavelength only. Not a total isotope shift.')
    else:
        result['warnings'].append('Adiabatic folded X trace at just eight q points. No nonanalytic LO field.')
        for tag in DEGENERACIES:result[tag]=points(settings,tag)
        result['harmonic']=harmonic(result)
    return result


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__,allow_abbrev=False)
    parser.add_argument('method',choices=('polar','phonon'))
    parser.add_argument('--mesh',type=int,default=4,help='even electronic k mesh, 2 to 12')
    parser.add_argument('--cutoff',type=float,default=32.,help='Fourier cutoff in Ha, 10 to 65')
    parser.add_argument('--basis',choices=('gth-dzvp','gth-tzvp','gth-tzv2p'),default='gth-dzvp')
    parser.add_argument('--step',type=float,default=.01,help='relative displacement in Å')
    parser.add_argument('--lattice',type=float,default=4.08,help='conventional fcc parameter in Å')
    parser.add_argument('--dk',type=float,default=.002,help='electronic derivative step in inverse bohr')
    parser.add_argument('--reference',action='store_true',help='complex time-reversal pairs only')
    parser.add_argument('--no-reuse',dest='reuse',action='store_false',
                        help='cold SCFs and both Γ displacement signs for polar')
    try:
        print(json.dumps(calculate(**vars(parser.parse_args())),indent=2,allow_nan=False))
    except (ArithmeticError,ValueError) as err:
        parser.error(str(err))

