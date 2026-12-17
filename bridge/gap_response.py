"""Cubic Bloch bands and the GLLB-SC exchange discontinuity (PRB 82, 115106).
Closed-shell diamond-type and rocksalt crystals. No reference energies enter the solver.
"""
from pathlib import Path
import math
import runpy
import time

import numpy as np
from scipy import fft
from scipy.linalg import eigh, qr

EV = 27.211386245981
KX = 8*math.sqrt(2)/(3*math.pi**2)
A = np.ones((3,3), dtype=int)-np.eye(3,dtype=int)
BASE = Path(__file__).parent
NEO = runpy.run_path(str(BASE/'periodic_neo.py'))
CELLS={'diamond':('C','C',3.567),'Si':('Si','Si',5.431),'LiH':('Li','H',4.08),
       'LiF':('Li','F',4.027),'MgO':('Mg','O',4.212),'NaCl':('Na','Cl',5.64)}


def settings(spec):
    if not isinstance(spec,dict) or spec.get('kind')!='gapResponse' or type(spec.get('crystal'))!=str or spec['crystal'] not in CELLS:
        raise ValueError('Choose gapResponse for '+', '.join(CELLS))
    el1,el2,edge=CELLS[spec['crystal']]
    c=el1==el2
    defaults = dict(kind='gapResponse',crystal=spec['crystal'],lattice=edge,
        method='GLLB-SC',basis='gth-dzvp',pseudo='gth-pbe',mesh=4,fft={'diamond':40,'LiH':48,'Si':40}.get(spec['crystal'],64),
        isotopes=spec['crystal']=='LiH',edgeSteps=12 if c else 0,toleranceHa=1e-8,maxCycles=80,cores=1,
        memoryMB=2048,maxSeconds=600)
    if set(spec)-defaults.keys():
        raise ValueError('Unrecognized gapResponse option')
    p={**defaults,**spec}
    if p['method'] not in ('LDA','PBE','PBEsol','GLLB-SC','PBE+Δx','PBEsol+Δx') or p['pseudo'] not in ('gth-pade','gth-pbe'):
        raise ValueError('Unsupported potential')
    if p['basis'] not in ['gth-'+b for b in ('szv','dzvp','tzvp','tzv2p','qzv2p','qzv3p')]:
        raise ValueError('Choose a supported GTH orbital basis')
    for key,lo,hi in [('mesh',2,14),('fft',24,88),('maxCycles',3,250),('edgeSteps',0,80),
                      ('cores',1,16),('maxSeconds',1,2**53-1),('memoryMB',256,8192)]:
        if type(p[key])!=int or not lo<=p[key]<=hi:
            raise ValueError(f'Check {key} ({lo} to {hi})')
    for key,lo,hi in [('lattice',3.,6.5),('toleranceHa',1e-11,1e-6)]:
        if type(p[key]) not in (int,float) or not lo<=p[key]<=hi:
            raise ValueError('Check '+key)
    if type(p['isotopes'])!=bool or (spec['crystal']!='LiH' and p['isotopes']) or (not c and p['edgeSteps']):
        raise ValueError('Use H/D for LiH and the Γ–X line scan for C or Si')
    if p['mesh']%2 or p['fft']%4:
        raise ValueError('Use an even k mesh containing X, and an FFT size divisible by 4')
    return p


def groups(n,h,diamond):
    """Average nonsymmorphic stars of real space and calculate k-point weights."""
    import itertools
    xyz=np.indices((n,)*3,dtype=np.int32).reshape(3,-1).T
    k=np.indices((h,)*3,dtype=np.int32).reshape(3,-1).T
    def keys(m):return np.full(m**3,m**3,dtype=np.int32)
    real,recip=keys(n),keys(h)
    for perm in itertools.permutations(range(3)):
        for signs in itertools.product([-1,1],repeat=3):
            t=np.eye(3,dtype=int)[list(perm)]*signs
            matrix=(A@t@(np.ones((3,3),int)-2*np.eye(3,dtype=int))//2).astype(np.int32)
            shift=n//4 if diamond and math.prod(signs)<0 else 0
            for key,points,op,m,offset in [(real,xyz,matrix,n,shift),(recip,k,matrix.T,h,0)]:
                i,j,l=((points@op+offset)%m).T
                np.minimum(key,(i*m+j)*m+l,out=key)
    _,inv,counts=np.unique(real,return_inverse=True,return_counts=True)
    rep,w=np.unique(recip,return_counts=True)
    return inv,counts,((k[rep]+h//2)%h-h//2)/h,w/h**3


class OrbitDerivatives:
    """Exact pullback of a periodic FFT gradient onto density orbits.

    Each signed permutation maps the three fcc axes into one of four
    unoriented triples of the six <110> rays. Evaluate all four triples,
    including Nyquist behavior, instead of assuming exact isotropy at a
    single point. The discrete divergence is the weighted adjoint.
    """
    def __init__(self,n,group,counts,cell):
        import itertools
        from scipy.sparse import csr_matrix
        axes=[]
        frames=[]
        for signs in [(1,i,j) for i,j in itertools.product([-1,1],repeat=2)]:
            indices=[]
            for row in A*np.array(signs):
                sign=int(row[np.flatnonzero(row)[0]])
                direction=tuple(row*sign)
                if direction not in axes:axes.append(direction)
                indices.append((axes.index(direction),sign))
            frames.append(indices)
        coeff=np.zeros((4,3,6))
        for i,frame in enumerate(frames):
            for j,(r,s) in enumerate(frame):coeff[i,j,r]=s
        self.transforms=cell.reciprocal_vectors().T@coeff
        pos=np.unravel_index(np.unique(group,return_index=True)[1],(n,)*3)
        reps=np.column_stack(pos)
        self.counts=counts
        freq=fft.fftfreq(n)*n
        freq[n//2]=0
        row=fft.ifft(1j*freq).real[(-np.arange(n))%n]
        self.diff=[]
        for axis in (np.array(axes)@(np.ones((3,3),int)-2*np.eye(3,dtype=int))//2):
            ind=((reps[:,None,:]+axis*np.arange(n)[None,:,None])%n)@[n*n,n,1]
            d=csr_matrix((np.tile(row,len(reps)),group[ind.ravel()],np.arange(len(reps)+1)*n),
                         shape=(len(reps),len(reps)))
            d.sum_duplicates()
            self.diff.append(d)

    def evaluate(self,libxc,method,den,response):
        slopes=np.asarray([d@den for d in self.diff])
        grad=self.transforms@slopes
        arg=np.empty((4,4,len(den)))
        arg[0]=den
        arg[1:]=grad.transpose(1,0,2)
        arg=arg.reshape(4,-1)
        if method=='GLLB-SC':
            ex=libxc.eval_xc('GGA_X_PBE_SOL',arg,deriv=0)[0].reshape(4,-1).mean(axis=0)
            vx=2*ex+response/den
            xc='GGA_C_PBE_SOL'
        else:
            vx=0.
            xc='PBE,PBE' if method=='PBE' else 'GGA_X_PBE_SOL,GGA_C_PBE_SOL'
        vr,vs=libxc.eval_xc(xc,arg,deriv=1)[1][:2]
        flux=grad*(vs.reshape(4,1,-1)*self.counts)*.5
        adj=(self.transforms.transpose(0,2,1)@flux).sum(axis=0)
        div=sum(d.T@v for d,v in zip(self.diff,adj))/self.counts
        return vx+vr.reshape(4,-1).mean(axis=0)+div


class Response:
    def __init__(self,p):
        from pyscf import lib
        from pyscf.dft import libxc
        from pyscf.pbc import gto
        self.start=time.perf_counter()
        self.p=p
        el1,el2,_=CELLS[p['crystal']]
        self.c=el1==el2
        self.libxc=libxc
        a=p['lattice']
        self.n=n=p['fft']
        self.shape=(n,)*3
        self.ng=n**3
        sites=[(el1,[0]*3),(el2,[a/4]*3 if self.c else [a/2,0,0])]
        self.cell=cell=gto.M(atom=sites,a=A*(a/2),unit='Angstrom',basis=p['basis'],pseudo=p['pseudo'],
                             verbose=0,precision=1e-7,max_memory=p['memoryMB'])
        cell.mesh=np.array(self.shape)
        self.nb=nb=cell.nao_nr()
        self.no=cell.nelectron//2
        if nb<=self.no or (self.c and (cell.nelectron!=8 or nb%2)) or cell.nelectron%2:
            raise ValueError('Check the valence configuration and orbital basis')
        self.dv=cell.vol/self.ng
        self.group,self.counts,self.frac,self.w=groups(n,p['mesh'],self.c)
        self.k=cell.get_abs_kpts(self.frac)
        self.nu=len(self.counts)
        self.tri=np.triu_indices(nb)
        self.multi=np.where(self.tri[0]==self.tri[1],1.,2.)
        self.nk=len(self.k)
        self.info=NEO['bloch']['reciprocal_grid'](cell,self.k,self.shape,p['memoryMB'])
        if self.info is None:raise ValueError('Insufficient memory for the AO transforms')
        self.peak=(8*self.nu*(self.nk+2)*len(self.multi)+self.ng*(103+nb*7)*8+
                   len(self.info[0])*(124+48*nb))
        if self.peak>p['memoryMB']*2**20*.83:
            raise ValueError(f'Reduce grid/basis, or allow at least {math.ceil(self.peak/2**20/.83)} MiB')
        self.order=[]
        order=np.argsort(self.group,kind='stable')
        offsets=np.cumsum(self.counts)-self.counts
        for num in np.unique(self.counts):
            rows=np.flatnonzero(self.counts==num)
            for block in np.array_split(rows,1+len(rows)*num//8192):
                self.order.append((block,order[offsets[block,None]+np.arange(num)]))
        G=cell.get_Gv()
        self.g2=np.einsum('ij,ij->i',G,G)
        self.coul=4*np.pi/np.where(self.g2>1.e-16,self.g2,np.inf)
        local=-gto.pseudo.get_vlocG(cell)*cell.get_SI()
        self.local=self.reduce(self.back(local.sum(axis=0))/self.dv)
        if p['isotopes']:
            self.rad=NEO['radial_basis']([2,4,8,16,32,64,128])
            s,T,s2,matrix,weights=self.rad
            self.const,self.pair=NEO['ion_terms'](cell.lattice_vectors(),cell.atom_coords(),cell.atom_charges(),[1],s2)
            self.delta=np.array([self.reduce(self.back(local[1]*np.expm1(-.5*v*self.g2)))/self.dv for v in s2])
        freq=np.rint(fft.fftfreq(n)*n)
        freq[n//2]=0
        self.deriv=1j*np.stack(np.meshgrid(freq,freq,freq,indexing='ij'),axis=-1).reshape(-1,3)@cell.reciprocal_vectors()
        self.orbitXC=OrbitDerivatives(n,self.group,self.counts,cell) if p['method']!='LDA' else None
        self.minRatio=1.
        self.gridError=0.
        self.phase=np.repeat([1j**cell.bas_angular(i) for i in range(cell.nbas)],np.diff(cell.ao_loc_nr()))
        self.center=cell.atom_coords()[cell._bas[:,0]].repeat(np.diff(cell.ao_loc_nr()),axis=0)
        self.kin=np.empty((self.nk,nb,nb))
        self.pairs=np.empty((self.nk,len(self.multi),self.nu))
        for i,k in enumerate(self.k):
            self.kin[i],self.pairs[i]=self.panel(k)
        self.fixed=self.kin+self.unpack(self.pairs@(self.local*self.dv))
        self.setup=time.perf_counter()-self.start

    def check(self):
        if time.perf_counter()>getattr(self,'deadline',self.start+self.p['maxSeconds']):
            raise TimeoutError('Exceeded the gap response time budget')

    def reduce(self,x):
        return np.bincount(self.group,weights=x)/self.counts

    def unpack(self,y):
        m=np.empty(y.shape[:-1]+(self.nb,self.nb))
        i,j=self.tri
        m[...,i,j]=m[...,j,i]=y
        return m

    def panel(self,k,local=None):
        """Real inversion gauge, stable QR, analytic GTH nonlocal projector."""
        from pyscf.gto.ft_ao import ft_ao
        self.check()
        gv,ix,r2,ng=self.info
        g=gv+k
        norm=np.einsum('ij,ij->i',g,g)
        keep=norm<=r2
        q=g[keep]
        f=ft_ao(self.cell,q)
        if self.c:
            # Even/odd combinations of inversion partners are the real and
            # imaginary parts of the same column about the bond midpoint.
            mid=self.cell.atom_coords()[1]/2
            cols=f[:,:self.nb//2]*np.exp(1j*q@mid)[:,None]
            x=np.column_stack([cols.real,cols.imag])
        else:
            f*=self.phase*np.exp(1j*(self.center@k))
            if abs(f.imag).max()>1e-9:raise ValueError('Invalid inversion gauge')
            x=f.real
        x,r=qr(x,mode='economic',check_finite=False)
        sv=np.linalg.svd(r,compute_uv=False)
        if len(sv)!=self.nb or not sv[-1]>1e-11*sv[0]:raise ValueError('AO rank lost in reciprocal space')
        self.minRatio=min(self.minRatio,float(sv[-1]/sv[0]))
        h=(x.T*(.5*norm[keep]))@x
        mid=self.cell.atom_coords()[1]/2 if self.c else np.zeros(3)
        if self.p['crystal']=='diamond':
            pp=self.cell._pseudo['C']
            if [b[1] for b in pp[5:]]!=[1,0]:raise ValueError('Expected a single radial C s projector')
            width,_,coeff=pp[5]
            v=(4*np.pi*width**2)**.75*np.exp(-.5*width**2*norm[keep]+1j*(q@mid))
            y=x.T@v
            h+=2*coeff[0][0]/self.cell.vol*np.outer(y.conj(),y).real
        elif self.p['crystal']!='LiH':
            # Real Cartesian addition theorem for the s and p channels.
            # Sum all (possibly off-diagonal) radial projector couplings.
            from pyscf.pbc.gto.pseudo.pp import projG_li
            length=np.sqrt(norm[keep])
            for atom,pos in enumerate(self.cell.atom_coords()):
                phase=np.exp(1j*(q@(pos-mid)))
                pp=self.cell._pseudo[self.cell.atom_symbol(atom)]
                for l,(width,nproj,coeff) in enumerate(pp[5:]):
                    if not nproj:continue
                    if l>1:raise ValueError('Expected s/p nonlocal channels')
                    radial=np.array([projG_li(length,l,i,width) for i in range(nproj)])
                    radial=radial*phase*np.sqrt((2*l+1)/(4*np.pi))
                    directions=[1.] if l==0 else q.T/np.where(length>0,length,1.)
                    for direction in directions:
                        y=(radial*direction)@x
                        h+=(y.conj().T@coeff@y).real/self.cell.vol
        ids=ix[keep]
        if self.c:
            x=x*np.exp(-1j*(q@mid))[:,None]
        data=np.zeros((self.nb,ng),complex)
        for out,col in zip(data,x.T):
            out.real=np.bincount(ids,weights=col.real,minlength=ng)
            if self.c:out.imag=np.bincount(ids,weights=col.imag,minlength=ng)
        u=fft.ifftn(data.reshape(-1,*self.shape),axes=(1,2,3),norm='forward',overwrite_x=True).reshape(self.nb,-1)
        if local is not None:
            # At a one-shot band point the potential is already known. Avoid
            # assembling all AO pair densities, retaining just two matrices.
            gram=np.zeros_like(h)
            for i in range(0,ng,4096):
                a=u[:,i:i+4096]
                v=local[self.group[i:i+4096]]/ng
                for part in (a.real,a.imag):
                    b=np.ascontiguousarray(part)
                    gram+=b@b.T
                    h+=(b*v)@b.T
            self.check_grid(abs(gram/ng-np.eye(self.nb)).max())
            return h,u
        u=np.ascontiguousarray(u.T).view(float).reshape(ng,self.nb,2)
        pair=np.empty((len(self.multi),self.nu))
        for rows,index in self.order:
            block=u[index].transpose(0,1,3,2).reshape(len(rows),-1,self.nb)
            gram=block.transpose(0,2,1)@block
            pair[:,rows]=gram[:,self.tri[0],self.tri[1]].T/self.cell.vol
        err=abs(pair.sum(axis=1)*self.dv-(self.multi==1)).max()
        self.check_grid(err)
        return h,pair

    def check_grid(self,err):
        self.gridError=max(self.gridError,float(err))
        if not err<5e-6:raise ValueError(f'FFT grid under-resolved ({err:.1e}). Increase fft.')

    def back(self,a):
        return fft.ifftn(a.reshape(self.shape)).real.ravel()

    def forward(self,a):
        return fft.fftn(a.reshape(self.shape)).ravel()

    def state_density(self,c,weights):
        d=(c*weights[:,None,:])@c.swapaxes(1,2)
        r=d[:,self.tri[0],self.tri[1]]*self.multi
        return np.einsum('kp,kpu->u',r,self.pairs)/self.counts

    def xc(self,den,response):
        method=self.p['method'].split('+')[0]
        if method=='LDA':
            return self.libxc.eval_xc('LDA,VWN',den,deriv=1)[1][0]
        if self.orbitXC is not None:
            return self.orbitXC.evaluate(self.libxc,method,den,response)
        rho=den[self.group]
        g=self.forward(rho)
        grad=np.array([self.back(g*v) for v in self.deriv.T])
        arg=np.vstack((rho,grad))
        if self.p['method']=='GLLB-SC':
            ex=self.libxc.eval_xc('GGA_X_PBE_SOL',arg,deriv=0)[0]
            vx=2*ex+(response/den)[self.group]
            xc='GGA_C_PBE_SOL'
        else:
            vx=0.
            xc='PBE,PBE' if method=='PBE' else 'GGA_X_PBE_SOL,GGA_C_PBE_SOL'
        vr,vs=self.libxc.eval_xc(xc,arg,deriv=1)[1][:2]
        flux=sum(self.forward(2*vs*d)*v for d,v in zip(grad,self.deriv.T))
        return self.reduce(vx+vr-self.back(flux))

    def nuclear(self,den,iso):
        s,t,var,matrix,weights=self.rad
        u=self.delta@(den*self.dv*self.counts)+self.const[0]
        z=np.zeros_like(u)
        for _ in range(50):
            field=t/NEO['MASS'][iso]+matrix(u+self.pair[0,0]@z)
            c=eigh(field,s)[1][:,0]
            nz=weights(c)
            if abs(self.pair[0,0]@(nz-z)).max()<1.e-12:break
            z=nz
        else:raise ValueError('Radial orbital failed')
        return nz@self.delta,float(np.sqrt(nz@var)*NEO['BOHR_A'])

    def solve(self,iso,initial):
        f=initial.copy()
        fs=[];errors=[];trace=[]
        radius=None
        for it in range(self.p['maxCycles']):
            self.check()
            e,c=np.linalg.eigh(f)
            occ=c[:,:,:self.no]
            eo=e[:,:self.no]
            vbm=eo.max()
            den=self.state_density(occ,2*self.w[:,None])
            if not den.min()>1e-14 or abs(self.dv*(den@self.counts)-self.cell.nelectron)>5e-5:
                raise ValueError('Insufficient charge resolution')
            w=2*KX*self.w[:,None]*np.sqrt(np.maximum(vbm-eo,0))
            response=self.state_density(occ,w) if self.p['method']=='GLLB-SC' else 0
            pot=self.reduce(self.back(self.forward(den[self.group])*self.coul))+self.xc(den,response)
            if iso!='clamped':
                vn,radius=self.nuclear(den,iso)
                pot+=vn
            out=self.fixed+self.unpack(self.pairs@(pot*self.dv))
            diff=out-f
            err=float(abs(diff).max())
            trace.append(err)
            if err<=self.p['toleranceHa']:break
            fs.append(out);errors.append(diff.ravel())
            if len(fs)>7:del fs[0],errors[0]
            m=len(fs)
            r=np.array(errors)
            g=r@r.T
            scale=max(np.diag(g))
            coef=np.linalg.solve(g+np.eye(m)*max(1e-32,scale*1e-13),np.ones(m))
            coef/=coef.sum()
            f=.7*np.einsum('t,tijk->ijk',coef,np.asarray(fs))+.3*f
        else:raise ValueError(f'{iso} response did not converge. Last residual {err:g} Ha')
        iv=eo[:,-1].argmax()
        ic=e[:,self.no].argmin()
        if e[ic,self.no]<=vbm:raise ValueError('A positive insulating gap is required')
        return dict(iso=iso,den=den,pot=pot,eo=eo,occ=occ,vbm=vbm,vk=self.frac[iv],cb=e[ic,self.no],
                    ck=self.frac[ic],cp=self.band_density(self.pairs[ic],c[ic,:,self.no]),
                    radius=radius,trace=trace),f

    def band_density(self,pair,c):
        return ((c[self.tri[0]]*c[self.tri[1]]*self.multi)@pair)/self.counts

    def finish(self,state):
        x=state
        gap=x['cb']-x['vbm']
        jump=0.
        # A one-shot diagnostic on PBE/PBEsol orbitals must leave the
        # input density and KS spectrum unchanged. No gap reference enters.
        if self.p['method']=='GLLB-SC' or self.p['method'].endswith('+Δx'):
            de=x['vbm']-x['eo']
            w=2*KX*self.w[:,None]*(np.sqrt(de+gap)-np.sqrt(de))
            jump=(self.state_density(x['occ'],w)/x['den'])@(x['cp']*self.counts)*self.dv
        return dict(ksEV=float(gap*EV), discontinuityEV=float(jump*EV),gapEV=float((gap+jump)*EV),
                    vbmK=x['vk'].tolist(),cbmK=x['ck'].tolist(),rmsAxisAngstrom=x['radius'],
                    iterations=len(x['trace']),residualHa=x['trace'][-1])

    def run(self,*,reuse_path=True):
        results={}
        clamped,f=self.solve('clamped',self.fixed)
        scf=time.perf_counter()-self.start-self.setup
        path=[]
        if self.p['edgeSteps']:
            orbital=self.no
            def scan(q):
                frac=np.array([0,q,q])
                k=self.cell.get_abs_kpts(frac)
                pot=self.local+clamped['pot']
                direct=False
                # Γ-X meshes contain symmetry-equivalent copies of the path.
                # A rotated CBM state has identical star-averaged density.
                m=q*self.p['mesh']
                if reuse_path and abs(m-round(m))<1e-12:
                    row=np.flatnonzero(np.max(np.abs(np.sort(self.frac if q<.5 else -self.frac,axis=1)-frac),axis=1)<1e-12)
                else:
                    row=[]
                if len(row):
                    i=row[0]
                    b=self.pairs[i]
                    h=self.kin[i]+self.unpack(b@(pot*self.dv))
                elif reuse_path:
                    h,b=self.panel(k,pot)
                    direct=True
                else:
                    h,b=self.panel(k)
                    h+=self.unpack(b@(pot*self.dv))
                e,c=np.linalg.eigh(h)
                if e[orbital-1]>clamped['vbm']+1e-6:
                    raise ValueError('Higher valence state on Γ–X. Refine the SCF mesh.')
                path.append([float(q*2),float((e[orbital-1]-clamped['vbm'])*EV),float((e[orbital]-clamped['vbm'])*EV)])
                if e[orbital]<clamped['cb']:
                    cp=(self.reduce(abs(c[:,orbital]@b)**2)/self.cell.vol if direct
                        else self.band_density(b,c[:,orbital]))
                    clamped.update(cb=e[orbital],ck=frac,cp=cp)
            for q in np.linspace(0,.5,self.p['edgeSteps']+1):scan(q)
        results['clamped']=self.finish(clamped)
        if self.p['isotopes']:
            for iso in ['H','D']:
                state,_=self.solve(iso,f)
                results[iso]=self.finish(state)
        shift=1000*(results['D']['gapEV']-results['H']['gapEV']) if 'D' in results else None
        values=list(results.values())
        return dict(kind='gapResponse',format='aether.gap-response.v1',settings=self.p,
                    engine='Aether / PySCF GTH / Libxc',converged=True,physicalConvergence='unresolved',
                    elapsedSeconds=time.perf_counter()-self.start,setupSeconds=self.setup,scfSeconds=scf,
                    symmetryK=self.nk,fullK=self.p['mesh']**3,gridOrbits=self.nu,nb=self.nb,
                    minRankRatio=self.minRatio,quadratureError=self.gridError,estMemoryMB=self.peak/2**20,
                    states=results,path=path,deltaGapMeV=shift,
                    summary=(f'D − H  {shift:+.4f} meV' if shift is not None else f"Gap  {results['clamped']['gapEV']:.6f} eV"),
                    table=dict(columns=['State','KS (eV)','Δx (eV)','Gap (eV)'],
                               rows=[[key,row['ksEV'],row['discontinuityEV'],row['gapEV']] for key,row in results.items()]),
                    chart=dict(x=[i[0] for i in path],xLabel='Γ → X',yLabel='KS E − VBM (eV)',
                               series=[dict(label=name,values=[r[i] for r in path]) for i,name in [(1,'VB'),(2,'CB')]]) if path else
                          dict(x=list(range(len(values))),xLabel='0 fixed · 1 H · 2 D',yLabel='Gap (eV)',
                               series=[dict(label=name,values=[r[k] for r in values]) for k,name in [('ksEV','KS'),('gapEV','Gap')]]),
                    warnings=['Sampled electronic gap. No finite-temperature, exciton or full electron–phonon corrections.',
                              'H/D uses a localized, mean-field nuclear orbital. Li remains fixed.'][:1+int(self.p['isotopes'])]+
                             (['Experimental one-shot exchange jump on semilocal orbitals. This is not self-consistent GLLB-SC.']
                              if self.p['method'].endswith('+Δx') else []))


def compare_methods(spec, methods):
    """Reuse exact geometry-dependent transforms within one resource budget."""
    from pyscf import lib
    start=time.perf_counter()
    if 'method' in spec:
        raise ValueError('List each method only in methods')
    if not isinstance(methods,list) or not 1<=len(methods)<=6 or not all(type(m)==str for m in methods) or len(set(methods))!=len(methods):
        raise ValueError('Use one to six distinct methods')
    plans=[settings(dict(spec,method=m)) for m in methods]
    first=next((p for p in plans if p['method']!='LDA'),plans[0])
    rows=[]
    with lib.with_omp_threads(first['cores']):
        solver=Response(first)
        setup=solver.setup
        for i,p in enumerate(plans):
            solver.p=p
            if i:
                solver.setup=0.
                solver.start=time.perf_counter()
            solver.deadline=start+first['maxSeconds']
            x=solver.run()
            solver.check()
            x['reusedSetup']=bool(i)
            rows.append(x)
    return dict(format='aether.gap-series.v1',elapsedSeconds=time.perf_counter()-start,
                sharedSetupSeconds=setup,results=rows)


def calculate(spec):
    from pyscf import lib
    p=settings(spec)
    with lib.with_omp_threads(p['cores']):
        return Response(p).run()

