"""Periodic localized-nucleus mean field, Bloch LDA and radial quantum H/D orbitals."""
import os
import sys
import math
import time
import json
import runpy
import functools
import contextlib
from functools import lru_cache
from pathlib import Path

if __name__ == '__main__':
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ[key]='1'

import numpy as np
from scipy import fft
from scipy.linalg import eigh
from scipy.special import erfc

bands=runpy.run_path(str(Path(__file__).with_name('bands.py')))
bloch=runpy.run_path(str(Path(__file__).with_name("bloch_grid.py")))
require=bands['require']
_reached=runpy.run_path(str(Path(__file__).with_name('scf_control.py')))['reached']
MASS={'H':1836.15267343,'D':3670.48296788}
HA_EV=bands['HA_EV']
BOHR_A=bands['BOHR_A']


@functools.lru_cache(maxsize=2)
def _gamma_module(name):
    # These two numerical libraries have no calculation-specific globals.
    # Retain their definitions, never cell objects, numerical buffers or DLLs.
    return runpy.run_path(str(Path(__file__).with_name(name)))


def validate(job):
    require(isinstance(job,dict) and job.get('kind')=='periodicNEO','Expected periodicNEO')
    params=dict(bareHydrogen=False,epcResponse=.08,epcMassDamping=.35,symmetry='time-reversal',fftMesh=None,epc='none',epcGrid='standard',angular=None,gradient=False,optimization=None,device='cpu',aoMode='auto',radialMode='auto',cores=2,memoryMB=1024,maxCycles=80,maxSeconds=720,toleranceHa=1e-8,
                exponents=[2,4,8,16,32,64,128],pairMode='auto',electronicSolver='auto',gammaKernel='auto')
    if job.get('electronicSolver') in ('fragment','dc'):
        params.update(fragmentSize=24,fragmentBuffer=8,fragmentTolerance=1e-11)
        if job['electronicSolver']=='fragment':params.update(fragmentExtra=1)
    require(not set(job)-set(params)-{'kind','sites','bands','edgeMesh','experimentalFFT','translationRepeat','gridReductions','strictPanels','localBatches'},'Unexpected NEO setting')
    require(type(job.get('localBatches',False)) is bool,'localBatches must be boolean')
    if job.get('localBatches'):
        require((job.get('gammaKernel')=='stream' and job.get('electronicSolver','full')=='full'
                and not job.get('strictPanels') and job.get('gridReductions','separate')=='separate'),
                'Use localBatches with gammaKernel stream, electronicSolver full and separate reductions')
    require(type(job.get('strictPanels',False)) is bool,'strictPanels must be boolean')
    require(job.get('gridReductions','separate') in ('separate','paired'),
            'Choose gridReductions separate or paired')
    p={**params,**job}
    require(type(p['bareHydrogen']) is bool,'Specify a boolean bareHydrogen')
    if p['bareHydrogen']:
        require(not (p['gradient'] or p['optimization'] or p['angular'] or 'translationRepeat' in job)
                and p['aoMode']!='separable' and p['epc']=='none',
                'Bare H requires a radial single point without EPC, translation folding or separable AO mode')
    for key,lo in [('cores',1),('maxSeconds',1),('memoryMB',256),('maxCycles',3)]:
        require(type(p[key]) is int and lo<=p[key]<=sys.maxsize, f'Invalid {key}')
    require(p['pairMode'] in ('auto','dense','sparse') and not (p['angular'] and p['pairMode']=='sparse'),
            'Choose pairMode auto, dense or sparse. Angular nuclei require dense pairs.')
    require(p['electronicSolver'] in ('auto','full','subset','iterative','fragment','chebyshev','dc'),
            'Choose auto, full, subset, iterative, fragment, dc or chebyshev')
    if p['electronicSolver'] in ('fragment','dc'):
        for key,lo in [('fragmentSize',1),('fragmentBuffer',0),('fragmentExtra',0)]:
            if key not in p:continue
            require(type(p[key]) is int and lo<=p[key]<=sys.maxsize,'Invalid '+key)
        require(type(p['fragmentTolerance']) in (int,float) and 0<p['fragmentTolerance']<=1e-6,
                'Check fragmentTolerance')
    budget=p['memoryMB']*1024**2
    require(type(p['toleranceHa']) in (int,float) and 1e-11<=p['toleranceHa']<=1e-5,'Check SCF tolerance')
    require(p['aoMode'] in ('auto','direct','reciprocal','separable'),'Choose auto, direct, reciprocal or separable')
    require(p['gammaKernel'] in ('auto','reference','stream'),'Choose gammaKernel auto, stream or reference')
    require(type(p.get('experimentalFFT',False)) is bool and
            (not p.get('experimentalFFT') or (p['fftMesh'] is not None and p['aoMode']=='separable')),
            'An experimental quadrature requires an explicit fftMesh and separable Gamma AOs')
    require(p['radialMode'] in ('auto','dense','stream') and not (p['angular'] and p['radialMode']=='stream'),
            'Choose radialMode auto, dense or stream. Angular nuclei require dense fields.')
    for key,lo,hi in [('epcResponse',-.9,2.),('epcMassDamping',0.,4.)]:
        require(type(p[key]) in (int,float) and lo<=p[key]<=hi,'Check '+key)
        require(p['epc']=='aether-epc-x' or p[key]==params[key],key+' applies only to aether-epc-x')
    require(p['epc'] in ('epc17-1','epc17-2','aether-epc-x','none') and p['epcGrid'] in ('standard','fine'),'Invalid EPC model or grid')
    require(type(p['gradient'])==bool and p['device'] in ('cpu','opencl'),'Invalid gradient or device')
    require(p['angular'] is None or (type(p['angular']) is dict and p['angular'] and set(p['angular'])<={'p','d','f'}),'Specify p, d or f exponents under angular')
    mesh=p['fftMesh']
    require(mesh is None or (type(mesh)==list and len(mesh)==3 and all(type(i)==int and 3<=i and i%2 for i in mesh)
            and math.prod(mesh)*96<=budget),'fftMesh requires three odd sizes ≥3 within memoryMB')
    b=p.get('bands')
    require(isinstance(b,dict) and not set(b)-{'kind','atoms','cell','basis','pseudo','xc','mesh','precision','path','integration'},
            'Specify cell, atoms, mesh, basis and precision under bands. Put SCF and resource limits at the top level.')
    # The independent solver stores time-reversal representatives only.
    require(p['symmetry'] in ('time-reversal','rocksalt'),'Choose time-reversal or rocksalt')
    cubic=p['symmetry']=='rocksalt'
    require(not cubic or (p['angular'] is None and not p['gradient'] and not p['optimization']),
            'Cubic symmetry requires a radial single point')
    mesh=b.get('mesh',[2,2,2])
    require(type(mesh)==list and len(mesh)==3 and all(type(i)==int and i>=1 for i in mesh)
            and math.prod(mesh)*1024<=budget,'Specify three positive SCF mesh sizes within memoryMB')
    if 'edgeMesh' in p:
        em=p['edgeMesh']
        require(type(em) is list and len(em)==3 and all(type(i) is int and i>=1 and i%n==0
                for i,n in zip(em,mesh)) and (not cubic or len(set(em))==1) and math.prod(em)*1024<=budget,
                'edgeMesh must contain the SCF mesh, be isotropic in rocksalt mode and fit in memoryMB')
        require(p['optimization'] is None,'Use edgeMesh on a single geometry')
    b=bands['validate']({**b,'pdos':False,'mesh':[1,1,1]})
    b['mesh']=mesh
    if p.get('strictPanels'):
        require(p['toleranceHa']<1e-10 and mesh==[1,1,1] and p['symmetry']=='time-reversal'
                and p['device']=='cpu' and p['epc']=='none' and p['electronicSolver'] in ('auto','full')
                and p['aoMode'] in ('auto','separable') and p['gammaKernel']!='reference'
                and not (p['gradient'] or p['optimization'] or p.get('translationRepeat')),
                'strictPanels requires tight CPU Gamma single points, full diagonalization and no EPC')
    if p['aoMode']=='separable':
        require(mesh==[1,1,1] and p['symmetry']=='time-reversal' and p['device']=='cpu'
                and not (p['gradient'] or p['optimization'] or p['angular'] or 'edgeMesh' in p)
                and p['radialMode']!='dense' and b['basis']=='gth-szv'
                and all(a['el']=='H' for a in b['atoms']),
                'Separable mode requires a CPU Gamma single point, radial H sites, GTH-SZV, streamed fields and no edgeMesh')
    require(not b['path'] and b['xc']=='lda,vwn' and b['pseudo']=='gth-pade' and b['integration']=='fft',
            'Periodic NEO requires GTH-PADE, LDA/VWN, FFT and mesh only')
    sites=p.get('sites')
    require(isinstance(sites,list) and sites and all(type(i) is int and
            1<=i<=len(b['atoms']) and b['atoms'][i-1]['el']=='H' for i in sites)
            and len(set(sites))==len(sites),'Select distinct H atoms using one-based indices')
    a=p['exponents']
    if 'translationRepeat' in p:
        rep=p['translationRepeat']
        require(type(rep) is list and len(rep)==3 and all(type(n) is int and n>0 for n in rep)
                and 1<math.prod(rep)<=len(sites) and len(b['atoms'])%math.prod(rep)==0
                and len(sites)%math.prod(rep)==0,
                'translationRepeat must exactly tile the atoms and quantum sites')
        require(p['aoMode']!='separable' and p['symmetry']=='time-reversal' and p['device']=='cpu'
                and not (p['gradient'] or p['optimization'] or p['angular'] or p['fftMesh'] or 'edgeMesh' in p)
                and p['epc']=='none',
                'Translation folding requires a CPU radial single point, no EPC, automatic FFT grid and time reversal')
    require(isinstance(a,list) and 2<=len(a) and len(a)**4*64<budget and all(type(x) in (float,int) and 1<=x<=1000 for x in a)
            and all(y>x for x,y in zip(a,a[1:])), 'Use increasing s exponents between 1 and 1000 bohr⁻² within memoryMB')
    return p,b


def radial_basis(exponents):
    # Unique primitive pairs. Each product equals S_ij times a normalized
    # Gaussian probability with Cartesian variance 1/(2*(a_i+a_j)).
    a=np.asarray(exponents,dtype=float)
    ab=a[:,None]*a[None,:]
    d=a[:,None]+a[None,:]
    s=(2*np.sqrt(ab)/d)**1.5
    require(np.linalg.eigvalsh(s)[0]>1e-8,'Nuclear overlap is ill-conditioned')
    kinetic=3*ab/d*s
    pair=np.triu_indices(len(a))
    sigma2=.5/d[pair]
    def matrix(v):
        h=np.zeros_like(s)
        h[pair]=v*s[pair]
        h[pair[::-1]]=h[pair]
        return h
    def weights(c):
        return np.outer(c,c)[pair]*s[pair]*np.where(pair[0]==pair[1],1.,2.)
    return s,kinetic,sigma2,matrix,weights


class RadialField:
    """Exact finite-grid radial contraction without site x pair x mesh storage.

    The correction to a point site in reciprocal space factorizes into a
    site phase times a function only of |G|² and the Gaussian pair variance.
    Gather equal *floating-point* norms. Do not bin nearby frequencies.
    """
    def __init__(self,grid,dv,ids,s2,g2,si,ionic,check,half=False,comm=None):
        self.grid=grid
        self.dv=dv
        self.ids=ids
        self.si=si
        self.ionic=ionic
        self.check=check
        self.comm=comm
        self.half=half
        if half:
            require(grid[-1]%2==1,'Hermitian reduction requires an odd last dimension')
            self.shape=(*grid[:2],grid[-1]//2+1)
            g2=g2.reshape(grid)[:,:,:self.shape[2]].ravel()
        self.g2,self.which=np.unique(g2,return_inverse=True)
        self.which=self.which.ravel()
        self.widths=-.5*np.asarray(s2)
        self.batch=max(1,(8*1024**2)//(8*len(s2)))
        self.table=None
        if len(self.g2)<=self.batch:
            self.table=np.expm1(self.g2[:,None]*self.widths)

    def _blocks(self):
        if self.table is not None:
            yield slice(None),self.table
            return
        for start in range(0,len(self.g2),self.batch):
            self.check()
            j=slice(start,start+self.batch)
            yield j,np.expm1(self.g2[j,None]*self.widths)

    def project(self,rho,spectrum=None):
        # ifft = conjugate(fft)/N for a real density. This implements the
        # adjoint of potential(), including the correct cell-volume factors.
        if self.half:
            # A real density has conjugate coefficients at ±G. Count each
            # positive kz twice and retain the whole kz=0 plane just once.
            fg=(fft.rfftn(rho.reshape(self.grid),norm='forward').conj()
                if spectrum is None else spectrum.conj()/rho.size)
            fg[:,:,1:]*=2
            fg=fg.ravel()
        else:
            fg=fft.ifftn(rho.reshape(self.grid)).ravel()
        n=len(self.g2)
        out=np.zeros((len(self.ids),len(self.widths)))
        for i,j in enumerate(self.ids):
            if self.comm and i%self.comm.Get_size()!=self.comm.Get_rank():continue
            self.check()
            shell=np.bincount(self.which,weights=(fg*self.si[j]).real*self.ionic[j],minlength=n)
            for block,tab in self._blocks():
                out[i]+=shell[block]@tab
        return _sum_grid(self.comm,out)

    def potential(self,z):
        vg=np.zeros(len(self.which),complex)
        shell=np.empty_like(self.g2)
        for i,j in enumerate(self.ids):
            if self.comm and i%self.comm.Get_size()!=self.comm.Get_rank():continue
            self.check()
            for block,tab in self._blocks():
                shell[block]=tab@z[i]
            vg+=self.si[j]*(self.ionic[j]*shell[self.which])
        vg=_sum_grid(self.comm,vg)
        if self.half:
            return fft.irfftn(vg.reshape(self.shape),s=self.grid,overwrite_x=True).ravel()/self.dv
        return fft.ifftn(vg.reshape(self.grid),overwrite_x=True).real.ravel()/self.dv


class _GammaPairs:
    """Project both linear fields exactly into the real Gamma AO-pair space.

    Intended for few orbitals on expensive grids. With q = n(n+1)/2
    symmetric products B, rho = B @ d where d doubles the off-diagonals.
    J=B.T @ W @ Coulomb @ B and U=delta @ W @ B are independent of the
    current electronic density, isotope and nuclear coefficients. The
    forward and backward electron-nuclear maps are U and its transpose.
    No singular values, Fourier modes or quadrature samples are dropped.
    """
    def __init__(self,ao,grid,dv,coul,radial,ns,nterms,check,factors=None,transform=None):
        ng,nb=ao.shape
        self.idx=np.triu_indices(nb)
        self.repeat=np.where(self.idx[0]==self.idx[1],1.,2.)
        q=len(self.repeat)
        self.b=np.empty((q,ng))
        self.u=np.empty((q,ns,nterms))
        self.dv=dv
        self.nb=nb
        shape=(*grid[:2],grid[2]//2+1)
        self.transform=transform
        products=np.empty((q,math.prod(shape)),complex)
        for l,(i,j) in enumerate(zip(*self.idx)):
            check()
            np.multiply(ao[:,i],ao[:,j],out=self.b[l])
            if factors is not None:
                # The discrete transform of a product of separable AOs is
                # a sum of outer products of one-dimensional transforms.
                # Form the pointwise products *before* transforming, so the
                # full discrete aliasing convention remains unchanged.
                x,y,z=factors.x,factors.y,factors.z
                a=fft.fft((x[:,i,:,None]*x[:,j,None,:]).reshape(grid[0],-1),axis=0)
                b=fft.fft((y[i,:,:,None]*y[j,:,None,:]).reshape(grid[1],-1),axis=0)
                c=fft.rfft((z[i,:,None,:]*z[j,None,:,:]).reshape(-1,grid[2]),axis=1)
                fg=((a[:,None,:]*b[None,:,:]).reshape(grid[0]*grid[1],-1)@c).reshape(shape)
            else:
                fg=fft.rfftn(self.b[l].reshape(grid))
            products[l]=fg.ravel()
            self.u[l]=radial.project(None,fg)
        # Parseval's identity. Each positive z frequency has a negative
        # partner. The kz=0 plane already includes both signs of x and y.
        w=coul.reshape(shape).copy()
        w[:,:,1:]*=2.
        w*=dv/ng
        self.j=np.zeros((q,q))
        # Accumulate a small Gram matrix in L2-sized frequency tiles.
        for i in range(0,products.shape[1],4096):
            sl=slice(i,i+4096)
            part=products[:,sl].view(np.float64)
            self.j+=(part*np.repeat(w.ravel()[sl],2))@part.T
        self.j=(self.j+self.j.T)*.5
        self.u=self.u.reshape(q,-1)

    def evaluate(self,dm,xc,quantum):
        if self.transform is not None:dm=self.transform@dm@self.transform.T
        d=dm[self.idx]*self.repeat
        rho=d@self.b
        exc,vrho=_lda_fields(rho,xc)
        vj=self.j@d
        potential=vj+(self.b@vrho)*self.dv
        field=.5*(d@vj)+self.dv*(rho@exc)
        return rho,potential,field,(d@self.u if quantum else None)

    def matrix(self,potential):
        a=np.empty((self.nb,self.nb))
        a[self.idx]=a[self.idx[::-1]]=potential
        if self.transform is not None:return self.transform.T@a@self.transform
        return a


def _gamma_ao(cell,grid,info,check):
    """Block the Fourier transform by atom, reuse only integer mesh translations.

    At Gamma the periodic basis is real. Translation of a center by an
    integer number of FFT steps permutes samples even in the presence of
    folded high-frequency coefficients. Never shift or interpolate a grid
    for an incommensurate center.
    """
    from pyscf.gto.ft_ao import ft_ao
    gv,index,r2,ng=info
    inside=np.einsum('ij,ij->i',gv,gv)<=r2
    q=gv[inside];ids=index[inside]
    samples=cell.atom_coords()@np.linalg.inv(cell.lattice_vectors())*grid
    ao=np.empty((cell.nao_nr(),ng),float)
    representatives={}
    repeated=0
    for i,(l,r,lo,hi) in enumerate(cell.aoslice_by_atom()):
        check()
        key=(cell.atom_symbol(i),hi-lo,*(np.rint((samples[i]%1)*1e9).astype(int)%10**9))
        if key in representatives:
            j,first=representatives[key]
            move=samples[i]-samples[j]
            if np.max(abs(move-np.rint(move)))<=2e-13:
                grid_ao=ao[first:first+hi-lo].reshape(-1,*grid)
                shifted=np.roll(grid_ao,np.rint(move).astype(int),axis=(1,2,3))
                ao[lo:hi]=shifted.reshape(-1,ng)
                repeated+=hi-lo
                continue
        representatives[key]=(i,lo)
        for offset,z in enumerate(ft_ao(cell,q,shls_slice=(int(l),int(r))).T):
            v=np.empty(ng,complex)
            v.real=np.bincount(ids,weights=z.real,minlength=ng)
            v.imag=np.bincount(ids,weights=z.imag,minlength=ng)
            a=fft.ifftn(v.reshape(grid),overwrite_x=True).ravel()*(ng/cell.vol)
            require(np.max(abs(a.imag))<1e-10,'Unexpected complex Gamma orbital')
            ao[lo+offset]=a.real
    return ao.T,repeated


def _slab_planes(grid,slab):
    # MPI ownership need not align with an x plane. At most two boundary
    # planes are replicated, and only the owned points enter any integral.
    start,end,_=slab.indices(math.prod(grid))
    plane=grid[1]*grid[2]
    first=start//plane
    return first,(end+plane-1)//plane,slice(start-first*plane,end-first*plane)


def _separable_gamma(cell,grid,check,slab=slice(None)):
    """Evaluate periodic contracted s Gaussians as products of 1D sums."""
    lattice=cell.lattice_vectors()
    length=np.linalg.norm(lattice,axis=1)
    axes=lattice/length[:,None]
    require(np.max(abs(axes@axes.T-np.eye(3)))<1e-13,
            'Separable Gamma AOs require an orthogonal cell')
    centers=cell.atom_coords()@axes.T
    require(cell.nbas==cell.nao_nr()==len(centers) and
            all(cell.bas_angular(i)==0 and cell.bas_atom(i)==i for i in range(len(centers))),
            'Expected one contracted s orbital per site')
    first,last,owned=_slab_planes(grid,slab)
    ao=np.empty((len(centers),last-first,*grid[1:]))
    for i,center in enumerate(centers):
        check()
        ao[i].fill(0.)
        for alpha,c in zip(cell.bas_exp(i),cell.bas_ctr_coeff(i)[:,0]):
            line=[]
            for n,L,r in zip(grid,length,center):
                shifts=math.ceil(math.sqrt(54/alpha)/L+.5)
                d=np.arange(n)/n-r/L
                d-=np.rint(d)
                line.append(np.sum(np.exp(-alpha*(L*(d[:,None]+np.arange(-shifts,shifts+1)))**2),axis=1))
            line[0]=line[0][first:last]
            ao[i]+=c*(2*alpha/np.pi)**.75*np.einsum('i,j,k->ijk',*line)
    return ao.reshape(len(centers),-1).T[owned]


def _sum_grid(comm,local):
    if comm is None:return local
    result=np.empty_like(local)
    comm.Allreduce(local,result)
    return result


def _grid_pair(comm, local_count, local_energy, electrons, check=False):
    """Reduce independent FP64 sums together using mpi4py's object SUM.

    The two components are never multiplied or mixed. The first real
    reduction is checked against both scalar operations on this MPI build.
    Only screened trial steps can use this path.
    """
    total=comm.allreduce(complex(local_count,local_energy))
    if check:
        count=comm.allreduce(local_count)
        energy=comm.allreduce(local_energy)
        require(total.real==count and total.imag==energy,
                'Paired grid reduction differs from separate sums. Use gridReductions separate.')
    require(abs(total.real-electrons)<.002,'Quadrature electron count mismatch')
    return total.imag


def _gamma_density(a,occ):
    """Block the real AO × occupied transform, keeping the temporary in cache."""
    count=max(1,(8<<20)//(8*occ.shape[1]))
    rho=np.empty(len(a))
    for i in range(0,len(a),count):
        y=a[i:i+count]@occ
        np.einsum('ij,ij->i',y,y,out=rho[i:i+count])
    rho*=2.
    return rho


def _gamma_weight(a,values,gram):
    """Form A.T diag(v) A with one symmetric update per block.

    Shift the potential to one sign, then use the measured quadrature Gram
    (not a unit overlap) to restore the shift. Split the two signs instead
    if the shift would greatly exceed the typical matrix scale.
    """
    from scipy.linalg.blas import dsyrk
    lo=min(float(values.min()),0.)
    hi=max(float(values.max()),0.)
    sign,c=(1.,lo) if -lo<=hi else (-1.,hi)
    split=abs(c)>2*np.mean(np.abs(values))
    n=a.shape[1]
    block=max(1,(16<<20)//(8*n))
    f=np.zeros((n,n),order='F')
    for i in range(0,len(a),block):
        x=a[i:i+block]
        v=values[i:i+block]
        if split:
            for factor,mask in ((1.,v>0),(-1.,v<0)):
                if not mask.any():continue
                y=x[mask]
                y*=np.sqrt(np.abs(v[mask]))[:,None]
                f=dsyrk(factor,y.T,beta=1.,c=f,overwrite_c=1)
        else:
            y=x*np.sqrt(sign*(v-c))[:,None]
            f=dsyrk(sign,y.T,beta=1.,c=f,overwrite_c=1)
    lower=np.tril_indices(n,-1)
    f[lower]=f[lower[::-1]]
    if not split and c:f+=gram*c
    return f


def _same_filling(op,projector,edge):
    """Check stationarity and filling, including an explicit gap guard."""
    vals,vec=np.linalg.eigh(op)
    if vals[edge]-vals[edge-1]<1e-8:return False
    occ=vec[:,:edge]
    return np.max(abs(2*(occ@occ.T)-projector))<1e-12


def _occupied_invariant(f,vals,edge,old_dm,dm):
    """Can the original occupied subspace represent this eigensolution?

    A unitary rotation within an isolated occupied cluster does not change
    the density. Check both the projector from a fresh diagonalization and
    the backward error of the retained projector at roundoff scale.
    """
    gap=vals[edge]-vals[edge-1]
    # The backward error must be tiny even relative to the gap.
    eps=32*np.finfo(float).eps
    diff=np.linalg.norm(dm-old_dm,ord='fro')
    if not (gap>1.e-8 and diff<=eps):return None
    product=f@old_dm
    residual=np.linalg.norm(product-product.T,ord='fro')
    if not residual<=eps*min(gap,1.):return None
    return float(diff),float(residual)


def _image_correction(s2,allowance):
    """Reuse erfc for repeated *exact* widths and image distances.

    Neither the order of the images nor any positive contribution changes.
    Keep only a small table in the common short-basis case. Large shell sets
    and small sparse budgets keep the original memory-bounded path.
    """
    if not 6<=len(s2)<=128 or allowance<4*1024**2:return None
    widths=s2[:,None]+s2[None,:]
    values,index=np.unique(widths.ravel(),return_inverse=True)
    widths=np.sqrt(2*values)
    @functools.lru_cache(maxsize=min(256,1024**2//widths.nbytes))
    def slab(r):
        return erfc(r/widths)/r
    def correction(dist):
        total=np.zeros(len(widths))
        for r in dist:
            total-=slab(r)
        return total[index].reshape(len(s2),len(s2))
    return correction


def sparse_ions(lattice,centers,charges,ids,s2,budget,check):
    """Same radial Ewald correction as ion_terms, with only nonempty blocks.

    The largest singular value of the inverse lattice bounds the fractional
    displacement for every Cartesian neighbor inside the nine-sigma radius.
    Explicit image distances still decide all inclusions, including self images.
    """
    from scipy.spatial import cKDTree
    from scipy.sparse import bsr_matrix
    inv=np.linalg.inv(lattice)
    frac=centers@inv
    R=9*math.sqrt(2*max(s2))
    bounds=np.ceil(R*np.linalg.norm(inv,axis=0)+.5).astype(int)
    m=len(s2)
    images=math.prod(int(x) for x in bounds*2+1)
    require(images*128<=budget,'Nuclear image sum exceeds the memory budget')
    shift=np.indices(tuple(bounds*2+1)).reshape(3,-1).T-bounds
    origin=~shift.any(axis=1)
    qidx={j:i for i,j in enumerate(ids)}
    frac01=np.minimum(frac%1.,np.nextafter(1.,0.))
    tree=cKDTree(frac01,boxsize=1.)
    radius=max(R,.8)*np.linalg.norm(inv,2)*(1+1e-12)
    def neighbors(i,clamped):
        j=np.asarray(tree.query_ball_point(frac01[ids[i]],radius),int)
        if not clamped:j=np.array([a for a in j if int(a) in qidx],int)
        # Bound scratch independently of the size of the environment.
        batch=max(1,(2**18)//images)
        for start in range(0,len(j),batch):
            a=j[start:start+batch]
            d=frac[ids[i]]-frac[a]
            r=np.linalg.norm((shift+(d-np.rint(d))[:,None,:])@lattice,axis=-1)
            r[np.ix_(a==ids[i],origin)]=np.inf
            require(r.min()>.8,'Coincident or very close ions')
            for idx in np.flatnonzero((r<R).any(axis=1)):
                yield int(a[idx]),r[idx,r[idx]<R]
    const=np.ones((len(ids),m))*s2*(2*np.pi*charges.sum()/abs(np.linalg.det(lattice)))
    widths=np.sqrt(2*s2)
    combined=np.sqrt(2*(s2[:,None]+s2[None,:]))
    def correction(dist,width):
        block=np.zeros_like(width)
        for r in dist:block-=erfc(r/width)/r
        return block
    # Two passes avoid a duplicate list of dense interaction blocks.
    ptr=[0]
    for i in range(len(ids)):
        check()
        n=0
        for j,r in neighbors(i,True):
            if j in qidx:n+=1
            else:const[i]+=charges[j]*correction(r,widths)
        ptr.append(ptr[-1]+n)
    size=ptr[-1]*(m*m*8+8)+len(ptr)*8
    require(size<=budget,f'Sparse ion pairs need {math.ceil(size/2**20)} additional MiB. Increase memoryMB.')
    data=np.empty((ptr[-1],m,m));cols=np.empty(ptr[-1],dtype=np.int64)
    image_term=_image_correction(s2,budget-size-images*128)
    for i in range(len(ids)):
        check()
        for k,(j,r) in enumerate(neighbors(i,False),ptr[i]):
            cols[k]=qidx[j]
            data[k]=image_term(r) if image_term is not None else correction(r,combined)
    n=m*len(ids)
    return const,bsr_matrix((data,cols,np.asarray(ptr)),shape=(n,n)),size


def _orbitals(f,edge,method,previous,stats):
    """Solve only for occupied orbitals on intermediate steps.

    A warm-started block solve is checked against the inertia at the putative
    gap via a pivoted LDL decomposition. A residual alone cannot distinguish
    a low-energy subspace from a different invariant subspace.
    """
    if method=='full':
        vals,vec=np.linalg.eigh(f)
        return vals,vec[:,:,:edge]
    out=[]
    for i,op in enumerate(f):
        basis=None
        if method=='iterative' and previous is not None and 5*(edge+1)<len(op):
            from scipy.sparse.linalg import lobpcg
            import warnings
            with warnings.catch_warnings(record=True) as flags:
                w,v=lobpcg(op,previous[i],largest=False,tol=1e-12,maxiter=60)
            pivot=(w[-1]+w[-2])/2
            if not flags and w[-1]-w[-2]>1e-8 and np.max(np.linalg.norm(op@v-v*w,axis=0))<1e-12:
                from scipy.linalg import ldl
                _,d,_=ldl(op-pivot*np.eye(len(op)))
                diagonal=d.diagonal().real.copy()
                for j in np.flatnonzero(d.diagonal(1)):
                    diagonal[j:j+2]=np.linalg.eigvalsh(d[j:j+2,j:j+2])
                if np.count_nonzero(diagonal<0)==edge and np.min(abs(diagonal))>1e-10:
                    basis=v
                    stats['accepted']+=1
            if basis is None:stats['fallbacks']+=1
        if basis is None:
            basis=eigh(op,subset_by_index=(0,edge),driver='evr')[1]
            stats['subsetSolves']+=1
        out.append(basis)
    return None,np.asarray(out)


def ion_terms(lattice,centers,charges,ids,s2):
    # Difference from the point-ion Ewald sum. Remove the entire intra-site,
    # same-cell interaction, retaining all other periodic copies. The uniform
    # compensator is required by the zero-average periodic Coulomb kernel.
    vol=abs(np.linalg.det(lattice))
    inv=np.linalg.inv(lattice)
    frac=centers@inv
    R=9*math.sqrt(2*max(s2))
    bounds=np.ceil(R*np.linalg.norm(inv,axis=0)+.5).astype(int)
    require(np.prod(bounds*2+1)<=50000,'Cell too skewed for image sum')
    t=np.stack(np.meshgrid(*[np.arange(-n,n+1) for n in bounds]),axis=-1).reshape(-1,3)
    const=np.full((len(ids),len(s2)),1.)*s2*(2*np.pi*charges.sum()/vol)
    pair=np.zeros((len(ids),len(ids),len(s2),len(s2)))
    image_term=_image_correction(s2,4<<20) if len(ids)>1 else None
    qidx={site:i for i,site in enumerate(ids)}
    def diff(distance,var):
        x=distance[:,None]/np.sqrt(2*var.ravel()[None,:])
        return -np.sum(erfc(x)/distance[:,None],axis=0).reshape(var.shape)
    for i,site in enumerate(ids):
        for j,q in enumerate(charges):
            d=frac[site]-frac[j]
            dist=np.linalg.norm((t+(d-np.rint(d)))@lattice,axis=1)
            if j==site:dist=dist[np.any(t!=0,axis=1)]
            require(np.min(dist)>0.8,'Coincident or very close ions')
            dist=dist[dist<R]
            if not len(dist):continue
            if j in qidx:
                pair[i,qidx[j]]=image_term(dist) if image_term is not None else diff(dist,s2[:,None]+s2[None,:])
            else:
                const[i]+=q*diff(dist,s2)
    return const,pair


def mix(fs,errors,comm=None):
    if len(fs)==1:return fs[-1]-.35*errors[-1]
    u=np.array([v.ravel() for v in errors])
    a=(u@u.T.conj()).real
    if comm is not None:a=comm.allreduce(a)
    a+=np.eye(len(fs))*max(np.max(np.diag(a))*1e-13,1e-27)
    x=np.linalg.solve(a,np.ones(len(fs)))
    x/=x.sum()
    if np.max(abs(x))>40:return fs[-1]-.5*errors[-1]
    return np.einsum('i,ikab->kab',x,np.asarray(fs))


def _edge_mesh(cell, p, grid, edge, scf_frac, potentials, local_only, check_time,packed=None):
    """Sample three fixed potentials on one common mesh, storing only edge levels.

    The SCF mesh must be nested. Keep both sets of k points at identical
    final-potential precision by re-diagonalizing the final SCF matrices.
    No extra density updates or occupation changes are performed.
    """
    from pyscf.pbc import dft
    start=time.perf_counter()
    mesh=p['edgeMesh']
    kpts=cell.make_kpts(mesh,wrap_around=True)
    scaled=cell.get_scaled_kpts(kpts)
    scaled[abs(scaled)<1e-12]=0.
    m=np.asarray(mesh)
    def stars(f):
        u=np.rint(f*m).astype(int)
        # Exact integer maps on an isotropic mesh of a validated cubic cell.
        keys=np.ravel_multi_index((u%m).T,m)
        for transform in transforms:
            v=(u@transform)%m
            np.minimum(keys,np.ravel_multi_index(v.T,m),out=keys)
        return keys
    transforms=[-np.eye(3,dtype=int)]
    if p['symmetry']=='rocksalt':
        cubic=runpy.run_path(str(Path(__file__).with_name('cubic_grid.py')))
        transforms=cubic['group'](cell.lattice_vectors(),cell.atom_coords()).transpose(0,2,1)
    keys=stars(scaled)
    old=stars(scf_frac)
    source={int(a):i for i,a in enumerate(old)}
    require(len(source)==len(old),'Incompatible k-point reduction')
    distinct,reps=np.unique(keys,return_index=True)
    reuse=[(i,source[a]) for i,a in enumerate(distinct) if a in source]
    require(len(reuse)==len(source),'The finer mesh does not contain all original points')
    take,old_index=np.asarray(reuse).T
    pending=[i for i,a in enumerate(distinct) if a not in source]
    names=('clamped','H','D')
    levels=np.empty((3,len(reps),2))
    for i,name in enumerate(names):
        _,vals=potentials[name]
        levels[i,take]=vals[old_index]
    dv=cell.vol/math.prod(grid)
    peak=0.
    if pending:
        add=kpts[reps[pending]]
        info=None if p['aoMode']=='direct' else bloch['reciprocal_grid'](cell,add,grid,p['memoryMB'])
        require(info is not None or p['aoMode']!='reciprocal','Reciprocal edge evaluation exceeds its memory budget')
        if packed:
            require(info is not None,'Insufficient memory for cubic edge evaluation')
            packed.info=info
            v=np.asarray([packed.reduce(potentials[name][0]) for name in names])
            for idx,q in zip(pending,add):
                check_time()
                kinetic,pairs=packed.build(q)
                w=kinetic+packed.unpack(v@pairs)
                levels[:,idx]=np.linalg.eigvalsh(w)[:,edge-1:edge+1]*HA_EV
            peak=packed.error
            add=[]
        # An AO block is consumed once across all three potentials. Stream the
        # grid at one k point at a time even on the direct fallback path.
        coords=cell.get_uniform_grids() if info is None else None
        for start_index in range(0,len(add),12):
            check_time()
            k=add[start_index:start_index+12]
            core=dft.KRKS(cell,kpts=k,xc='lda,vwn')
            h=np.asarray(cell.pbc_intor('int1e_kin',hermi=1,kpts=k) if local_only else core.get_hcore())
            ovlp=np.asarray(core.get_ovlp())
            aos=(bloch['evaluate'](cell,k,grid,info) if info is not None else
                 (cell.pbc_eval_gto('GTOval',coords,kpt=q) for q in k))
            for j,a in enumerate(aos):
                check_time()
                e,c=eigh(ovlp[j])
                require(e[0]>1e-7,'Near-dependent electronic basis on edge mesh')
                x=c/np.sqrt(e)
                a=a@x
                ht=x.conj().T@h[j]@x
                peak=max(peak,float(abs(a.conj().T@a*dv-np.eye(len(e))).max()))
                require(peak<5e-4,'Electronic quadrature under-resolved at additional k point')
                for i,name in enumerate(names):
                    v=potentials[name][0]
                    w=ht+a.conj().T@(a*v[:,None])
                    levels[i,pending[start_index+j]]=np.linalg.eigvalsh((w+w.conj().T)*.5)[edge-1:edge+1]*HA_EV
    summaries={}
    for i,name in enumerate(names):
        # The two local entries are the last occupied and first empty level.
        points=[dict(k=scaled[r].tolist(),energiesEV=pair.tolist()) for r,pair in zip(reps,levels[i])]
        summary=bands['explain'](points,1)
        matched=bands['explain']([points[j] for j in take],1)
        summary.update(frozenCoarseGapEV=matched['signedGapEV'],
                       samplingChangeMeV=1000*(summary['signedGapEV']-matched['signedGapEV']))
        summaries[name]=summary
    overlap=any(r['metallic'] for r in summaries.values())
    shift=None if overlap else 1000*(summaries['D']['gapEV']-summaries['H']['gapEV'])
    check_time()
    return dict(mesh=mesh,mode='frozen-potential',inequivalentK=len(reps),reusedK=len(take),
                additionalK=len(pending),gridOverlapError=peak,deltaGapMeV=shift,
                physicalConvergence='unresolved',status='band-overlap' if overlap else 'sampled',
                elapsedSeconds=time.perf_counter()-start,**summaries)


def _translation_cell(p,b):
    """Prove that every folded primitive site has exactly one copy in each tile."""
    from scipy.spatial import cKDTree
    rep=np.asarray(p['translationRepeat'])
    n=math.prod(rep.tolist())
    a=np.asarray(b['cell'])/rep[:,None]
    xyz=np.array([[atom[k] for k in 'xyz'] for atom in b['atoms']])
    frac=xyz@np.linalg.inv(a)
    frac=np.mod(frac,1.)
    frac[frac>=1]=0.
    # An Å tolerance controls Cartesian error even for oblique lattices.
    radius=2e-9*np.linalg.norm(np.linalg.inv(a),2)
    require(radius<.01,'Ill-conditioned translation lattice')
    tree=cKDTree(frac,boxsize=1.)
    sites=set(p['sites'])
    mapped=np.full(len(xyz),-1)
    atoms=[]
    primitive_sites=[]
    worst=0.
    for i,r in enumerate(frac):
        if mapped[i]>=0:continue
        group=np.asarray(tree.query_ball_point(r,radius),dtype=int)
        require(len(group)==n and np.all(mapped[group]<0),
                'Every primitive site must repeat in all tiles')
        offset=(xyz[group]-xyz[i])@np.linalg.inv(a)
        delta=(offset-np.rint(offset))@a
        worst=max(worst,float(np.max(np.linalg.norm(delta,axis=1))))
        tiles=np.rint(offset).astype(np.int64)%rep
        require(worst<=1e-9 and len(np.unique(tiles,axis=0))==n,
                'Atoms do not match exact supercell translations')
        symbol=b['atoms'][i]['el']
        require(all(b['atoms'][j]['el']==symbol and ((j+1 in sites)==(i+1 in sites)) for j in group),
                'Translations must preserve elements and quantum-site assignments')
        mapped[group]=len(atoms)
        atoms.append(dict(el=symbol,**dict(zip('xyz',(r@a).tolist()))))
        if i+1 in sites:primitive_sites.append(len(atoms))
    reduced={**p,'sites':primitive_sites,'bands':{**p['bands'],'cell':a.tolist(),'atoms':atoms,
                     'mesh':(rep*np.asarray(b['mesh'])).tolist()}}
    del reduced['translationRepeat']
    return reduced,mapped,worst


def _translation_solve(p,b,comm):
    start=time.perf_counter()
    reduced,mapped,error=_translation_cell(p,b)
    count=math.prod(p['translationRepeat'])
    reduced,primitive=validate(reduced)
    # Extensive total energy convergence must hold at the original cell size.
    reduced['toleranceHa']/=count
    require(reduced['toleranceHa']>=1e-13,
            'Requested supercell energy tolerance exceeds this floating-point reduction')
    data=_solve(reduced,primitive,start=start,comm=comm)
    mesh=np.asarray(b['mesh'])
    summaries={}
    for name in ('clamped','H','D'):
        state=data[name]
        grouped={}
        for point in state['points']:
            idx=np.rint(np.asarray(point['k'])*primitive['mesh']).astype(int)%mesh
            grouped.setdefault(tuple(idx),[]).extend(point['energiesEV'])
        require(len(grouped)==math.prod(mesh.tolist()) and all(
                len(row)==count*len(state['points'][0]['energiesEV']) for row in grouped.values()),
                'Incomplete folding of the supercell mesh')
        summaries[name]={k:state[k] for k in ('vbmK','cbmK','gapEV','directGapEV','indirect')}
        state['points']=[dict(k=(((np.asarray(q)/mesh+.5)%1.)-.5).tolist(),energiesEV=sorted(w))
                         for q,w in sorted(grouped.items())]
        for key in ('energyHa','electrons','densityChangeL1','epcEnergyHa'):
            if key in state:state[key]*=count
        state.update(bands['explain'](state['points'],round(state['electrons']/2)))
        require(abs(state['gapEV']-summaries[name]['gapEV'])<1e-9,
                'Changed insulating filling on the folded mesh')
        for row in state['trace']:
            row['energyHa']*=count
            if 'deltaEnergyHa' in row:row['deltaEnergyHa']*=count
        if name!='clamped':
            lookup={v['atom']:v for v in state['sites']}
            state['sites']=[dict(lookup[mapped[j-1]+1],atom=j) for j in p['sites']]
    stats=data['acceleration']['solverStats']
    if 'finalEnergyDifferenceHa' in stats:stats['finalEnergyDifferenceHa']*=count
    data['translationReduction']=dict(repeat=p['translationRepeat'],copies=count,
             primitiveMesh=primitive['mesh'],primitiveFftMesh=data['fftMesh'],
             primitiveAtoms=len(primitive['atoms']),independentNuclei=len(reduced['sites']),
             primitiveToleranceHa=reduced['toleranceHa'],maxMismatchA=error,primitiveBands=summaries)
    data['warnings'].append('Translation symmetry enforced. Only one nuclear orbital per equivalent group is independent. '
                            'The reported FFT mesh and irreducible k counts refer to the primitive cell. '
                            'Supercell folding can change apparent directness. Check primitiveBands.')
    data.update(settings=p,mesh=b['mesh'],elapsedSeconds=time.perf_counter()-start)
    return data


def calculate(job,comm=None):
    p,b=validate(job)
    bands['compute_threads'](p['cores'])
    require(comm is None or 'edgeMesh' not in p,'edgeMesh currently requires a single rank')
    require(comm is None or (p['optimization'] is None and not p['gradient'] and p['device']=='cpu'),
            'MPI currently supports CPU single-point calculations only')
    from pyscf import lib
    # Let the tiled kernels own the parallelism on their Gamma route.
    parallel_gamma=(os.environ.get('AETHER_RUST_LIBRARY') and
                    int(os.environ.get('AETHER_RUST_THREADS','1'))>1 and
                    math.prod(b['mesh'])==1 and p['gammaKernel']!='reference')
    with lib.with_omp_threads(1 if parallel_gamma else p['cores']):
        if 'translationRepeat' in p:return _translation_solve(p,b,comm)
        if p['optimization'] is not None:
            return runpy.run_path(str(Path(__file__).with_name('periodic_gradient.py')))['optimize'](p,b,_solve,BOHR_A)
        return _solve(p,b,comm=comm)


@lru_cache(maxsize=4)
def _vwn_backend(evaluate, cfg):
    path=Path(__file__).with_name('desktop_native.py')
    if not path.is_file():
        return None
    loader=runpy.run_path(str(path)).get('vwn_functions')
    return loader(evaluate,cfg) if loader else None


def _lda_fields(rho,evaluate):
    """Unpolarized local energy per particle and derivative on a flat grid."""
    if (rho.size>=2048 and rho.ndim==1 and rho.dtype==np.float64
            and os.environ.get('AETHER_RUST_XC','').lower() not in ('off','false','0')
            and getattr(evaluate,'__module__',None)=='pyscf.dft.libxc'):
        cfg=(os.environ.get('AETHER_RUST_LIBRARY'),os.environ.get('AETHER_RUST'))
        funcs=_vwn_backend(evaluate,cfg)
        if funcs is not None:
            result=funcs(rho)
            if result is not None:
                return result
    exc,vxc=evaluate('lda,vwn',rho,spin=0,deriv=1)[:2]
    return exc,vxc[0]


def _gamma_xc(rho, hartree, evaluate, batch=131072, lanes=1):
    """Bound LibXC scratch. Keep the original operation order and one full dot."""
    potential=np.empty_like(hartree)
    def block(start):
        sl=slice(start,start+batch)
        exc,vxc=_lda_fields(rho[sl],evaluate)
        np.add(hartree[sl],vxc,out=potential[sl])
        hartree[sl]*=.5
        hartree[sl]+=exc
    # Warm up the functional once on the caller thread. Thereafter each
    # worker writes disjoint slices, with no partial energy reductions.
    if lanes>1 and len(rho)>3*batch:
        from concurrent.futures import ThreadPoolExecutor
        block(0)
        with ThreadPoolExecutor(lanes) as pool:
            list(pool.map(block,range(batch,len(rho),batch)))
    else:
        for start in range(0,len(rho),batch):
            block(start)
    return potential,np.dot(hartree,rho)


def _primitive_product_plan(raw, reflect):
    """Complete Gamma quadrature, factoring each primitive pair in z, y, x order.

    Two primitives must have identical factors to share a contraction. In
    particular, neither the potential nor the density has to be symmetric.
    A nonzero off-diagonal primitive product within one AO has multiplicity 2.
    """
    nx,ny,nz=raw.grid
    n=raw.nb
    if not reflect or not nz%2 or raw.x.shape[2]>8:
        return None
    x=raw.x.transpose(1,2,0).reshape(-1,nx)
    y=raw.y.transpose(0,2,1).reshape(-1,ny)
    z=raw.z.reshape(-1,nz)
    # Discard only literal zero padding in the primitive factor table.
    active=np.flatnonzero(x.any(axis=1)&y.any(axis=1)&z.any(axis=1))
    if not len(active) or len(active)>160:
        return None
    i,j=np.tril_indices(len(active))
    i,j=active[i],active[j]
    ao=np.arange(len(x))//raw.x.shape[2]
    out=ao[i]*n+ao[j]
    twice=(ao[i]==ao[j])&(i!=j)

    def labels(v):
        u,key=np.unique(v,axis=0,return_inverse=True)
        key=key.ravel()
        keys=np.minimum(key[i],key[j])*len(u)+np.maximum(key[i],key[j])
        pair,idx=np.unique(keys,return_inverse=True)
        return u[pair//len(u)]*u[pair%len(u)],idx.ravel()

    Z,iz=labels(z)
    Y,iy=labels(y)
    if len(Z)>720:
        return None
    yz,terms=np.unique(iz*len(Y)+iy,return_inverse=True)
    terms=terms.ravel()
    group=np.bincount(yz//len(Y))
    if group.max()>32 or len(yz)>6400:
        return None
    X=x[i]*x[j]
    X[twice]*=2.
    # Only fold rows if centers lie on reflection planes and every sampled
    # product has the predicted parity up to FP64 roundoff. Sum and difference
    # channels retain *all* potential samples, including asymmetric components.
    half=nz//2
    amplitude=np.max(abs(Z),axis=1)
    mirror=Z[:,(-np.arange(nz))%nz]
    odd=np.einsum('ij,ij->i',Z,mirror)<0
    defect=np.max(abs(Z-np.where(odd[:,None],-mirror,mirror)),axis=1)
    if not np.all(defect<=128*np.finfo(float).eps*amplitude):
        return None

    # Batch compatible numbers of y children into small dense products.
    # A global padded table would force every row to pay for the widest group.
    packs=[]
    for parity in (False,True):
        low=0
        for high in (4,8,12,16,24,32):
            rows=np.flatnonzero((odd==parity)&(group>low)&(group<=high))
            low=high
            if not len(rows):
                continue
            take=np.flatnonzero(np.isin(yz//len(Y),rows))
            counts=group[rows]
            width=int(max(counts))
            offsets=np.arange(len(rows))*width-(counts.cumsum()-counts)
            loc=np.arange(len(take))+np.repeat(offsets,counts)
            table=np.zeros((len(rows)*width,ny))
            table[loc]=Y[yz[take]%len(Y)]
            mapping=np.full(len(yz),-1)
            mapping[take]=loc
            dst=mapping[terms]
            subset=np.flatnonzero(dst>=0)
            order=subset[dst[subset].argsort(kind='stable')]
            packs.append((parity,np.ascontiguousarray(Z[rows,int(parity):half+1]),
                          table.reshape(len(rows),width,ny),X[order],dst[order],out[order]))

    def project(values):
        v=values.reshape(nx*ny,nz)
        positive,negative=v[:,1:half+1],v[:,:half:-1]
        even=np.empty((len(v),half+1))
        even[:,0]=v[:,0]
        np.add(positive,negative,out=even[:,1:])
        views=(even,positive-negative)
        mat=np.zeros(n*n)
        for parity,ztable,ytable,xtable,index,dest in packs:
            buf=np.empty((len(ztable),ytable.shape[1],nx))
            for begin in range(0,len(ztable),128):
                raw.check()
                sl=slice(begin,begin+128)
                mid=(ztable[sl]@views[parity].T).reshape(-1,nx,ny)
                np.matmul(ytable[sl],mid.transpose(0,2,1),out=buf[sl])
            dots=np.einsum('ij,ij->i',xtable,buf.reshape(-1,nx)[index])
            mat+=np.bincount(dest,weights=dots,minlength=n*n)
        mat=mat.reshape(n,n)
        return mat+np.tril(mat,-1).T
    return project,dict(primitivePairs=len(out),distinctYZ=len(yz),distinctZ=len(Z))


def _solve(p,b,start=None,comm=None):
    import pyscf
    from pyscf.pbc import gto,dft
    from pyscf.pbc.gto import pseudo
    from pyscf.dft import libxc
    if start is None:start=time.perf_counter()
    def check_time():
        if time.perf_counter()-start>p['maxSeconds']:
            raise TimeoutError('Periodic NEO exceeded maxSeconds')
    def progress(label):
        if os.environ.get('AETHER_NEO_TRACE')=='1' and (comm is None or comm.Get_rank()==0):
            print(f'{time.perf_counter()-start:.3f}s {label}',file=sys.stderr,flush=True)
    ids=[i-1 for i in p['sites']]
    ns=len(ids)
    s,T,s2,matrix,weights=radial_basis(p['exponents'])
    angular=None
    npair=len(s2)
    if p['angular'] is not None:
        angular=runpy.run_path(str(Path(__file__).with_name('angular_nuclei.py')))['Angular']({'s':p['exponents'],**p['angular']})
        s,T,matrix,weights,npair=angular.s,angular.T,angular.matrix,angular.weights,angular.npair
    atoms=[(r['el'],[r[k] for k in 'xyz']) for r in b['atoms']]
    # A missing element in the PySCF pseudo map uses the bare nuclear
    # Coulomb kernel. H has no core electrons. Keep the explicit AO basis
    # to allow paired comparisons with a GAPW constrained-nucleus run.
    pseudos=({el:b['pseudo'] for el,_ in atoms if el!='H'} if p['bareHydrogen'] else b['pseudo'])
    cell=gto.Cell(atom=atoms,a=b['cell'],unit='Angstrom',precision=b['precision'],basis=b['basis'],
                  pseudo=pseudos,max_memory=p['memoryMB'],verbose=0)
    cell.build()
    if p['bareHydrogen']:
        require('H' not in cell._pseudo,'Bare hydrogen cannot have a pseudopotential')
    else:
        require(cell._pseudo['H'][4]==0,'H must have a purely local pseudopotential')
    grid=tuple(int(x) for x in cell.mesh)
    if p['fftMesh'] is not None:
        require(p.get('experimentalFFT') or all(a>=b for a,b in zip(p['fftMesh'],grid)),
                f'fftMesh must be at least {grid} for this precision')
        grid=tuple(p['fftMesh'])
        cell.mesh=np.asarray(grid)
    budget=p['memoryMB']*1024**2
    nb=cell.nao_nr()
    ng=math.prod(grid)
    nk_full=math.prod(b['mesh'])
    overhead=nk_full*(1024+nb*3*48)+math.prod(p.get('edgeMesh',[0]))*1024
    # A distributed FFT can split both real and reciprocal arrays. Check
    # feasibility again below against the actual selected storage layout.
    lanes=(min(comm.Get_size(),min(grid[:2])) if comm is not None and nk_full==1
           and p['epc']=='none' and p['gammaKernel']!='reference' else 1)
    local_ng=max(math.ceil(grid[0]/lanes)*grid[1],math.ceil(grid[1]/lanes)*grid[0])*grid[2]
    # Only a preflight lower bound. The selected storage layout is checked
    # again before any AO construction, including exact radial shells.
    preflight=176 if nk_full==1 and p['gammaKernel']!='reference' and p['device']=='cpu' else 320
    require(overhead+local_ng*preflight+16*nb**2*24<=budget*.8,
            'Cell, mesh or output exceeds the memory budget before AO construction')
    # Exact time reversal in this nonmagnetic, spin-restricted model.
    all_k=cell.make_kpts(b['mesh'],wrap_around=True)
    full_frac=cell.get_scaled_kpts(all_k)
    full_frac[abs(full_frac)<1e-12]=0.
    projection=None
    if p['symmetry']=='rocksalt':
        cubic=runpy.run_path(str(Path(__file__).with_name('cubic_grid.py')))
        keys,projection=cubic['projectors'](cell,grid,full_frac,b['mesh'])
    lookup={};keep=[];mapping=[]
    for i,vec in enumerate(np.rint(full_frac*b['mesh']).astype(int)):
        key=min(tuple(vec%b['mesh']),tuple((-vec)%b['mesh']))
        if projection:key=keys[i]
        if key not in lookup:
            lookup[key]=len(keep);keep.append(i)
        mapping.append(lookup[key])
    kw=np.bincount(mapping)/len(all_k)
    ranks=1
    total_k=len(keep)
    grid_comm=None
    slab=slice(None)
    def worst(val):return max(comm.allgather(val)) if comm is not None else val
    if comm is not None:
        ranks=comm.Get_size()
        if total_k==1 and ranks>1:
            require(not projection and ranks<=ng,'Use time-reversal for Gamma-grid MPI and one rank per grid point or fewer')
            grid_comm=comm
            i=comm.Get_rank()
            slab=slice(i*ng//ranks,(i+1)*ng//ranks)
        else:
            require(ranks<=total_k,'More MPI ranks than inequivalent k points')
            lane=np.array_split(np.arange(total_k),ranks)[comm.Get_rank()]
            keep=np.asarray(keep)[lane]
            kw=kw[lane]
    nk=len(keep)
    edge=cell.nelectron//2
    require(cell.nelectron%2==0 and 0<edge<nb,'Require closed-shell insulating filling with virtual bands')
    solver=p['electronicSolver']
    if solver=='auto':solver='subset' if nb>=64 and 2*edge<=nb else 'full'
    solver_stats=dict(accepted=0,fallbacks=0,subsetSolves=0)
    guarded=solver in ('fragment','dc','chebyshev')
    if guarded:
        solver_stats.update(finalChecks=0,finalProjectorError=0.,finalEnergyDifferenceHa=0.)
    if solver=='chebyshev':
        filtered=runpy.run_path(str(Path(__file__).with_name('spectral.py')))['filtered']
    if solver in ('fragment','dc'):
        fragments=runpy.run_path(str(Path(__file__).with_name('fragment_solver.py')))['solve']
        solver_stats.update(fragments=0,maxRank=0,maxResidualHa=0.,maxSubspaceBound=0.,
                            bufferOrbitals=0,guards={},fallbackReasons={},
                            toleranceHa=min(p['fragmentTolerance'],.1*p['toleranceHa']))
        def fragment_space(fock):
            spaces=[]
            for op in fock:
                _,vec,audit=fragments(op,edge,core_size=p['fragmentSize'],buffer=p['fragmentBuffer'],
                                      extra=p.get('fragmentExtra',0),mode=solver,tolerance=solver_stats['toleranceHa'],
                                      memory_mb=p['memoryMB'],check=check_time)
                spaces.append(vec)
                stats=solver_stats
                stats['accepted' if audit['accepted'] else 'fallbacks']+=1
                stats['fragments']=max(stats['fragments'],audit['fragments'])
                stats['bufferOrbitals']=max(stats['bufferOrbitals'],audit['bufferOrbitals'])
                stats['maxRank']=max(stats['maxRank'],audit['rank'])
                stats['maxResidualHa']=max(stats['maxResidualHa'],audit['residual'])
                stats['maxSubspaceBound']=max(stats['maxSubspaceBound'],audit.get('subspaceBound',0.))
                if solver=='dc':
                    stats['maxInterfaceMismatch']=max(stats.get('maxInterfaceMismatch',0.),audit.get('interfaceMismatch',0.))
                    stats['maxCoreCountError']=max(stats.get('maxCoreCountError',0.),audit.get('coreCountError',0.))
                for name,key in [('guards','guard'),('fallbackReasons','reason')]:
                    if key in audit:
                        counts=stats[name]
                        counts[audit[key]]=counts.get(audit[key],0)+1
            return None,np.asarray(spaces)
    translated=0
    # Avoid an ns x npair x ng dense array for large radial problems.
    # Reserve the retained phase, pseudopotential and shell-index grids.
    stream=angular is None and (p['aoMode']=='separable' or p['radialMode']=='stream' or
              (p['gammaKernel']=='stream' and p['radialMode']=='auto') or
              (p['radialMode']=='auto' and ns>=3 and (ns>=8 or ns*npair*ng>=8000000)))
    half=stream and grid[-1]%2==1 and not p['gradient']
    sparse=angular is None and (p['pairMode']=='sparse' or (p['pairMode']=='auto' and ns>=8))
    field_memory=ng*8*((ns+4 if half else 3*cell.natm)+82)+(8*1024**2 if stream else 8*ng*npair*ns)
    field_memory+=overhead+16*nb**2*(10+25*nk)
    if guarded:field_memory+=16*nb**2*(16+nk)
    if not sparse:field_memory+=8*(npair*ns)**2
    required=ng*16*nk*nb*2.7+field_memory
    if p['aoMode']=='separable':
        first,last,_=_slab_planes(grid,slab)
        required=((last-first)*grid[1]*grid[2]+len(range(*slab.indices(ng))))*8*nb+field_memory
    local_only=all(q[4]==0 for q in cell._pseudo.values())
    # At Gamma, separate spatial moments instead of tabulating every
    # AO over every G on every MPI rank. All thresholds below are dispatch
    # decisions, never changes to the requested integration mesh or SCF.
    axes=cell.lattice_vectors()
    axes=axes/np.linalg.norm(axes,axis=1)[:,None]
    separable=(stream and half and all(n%2 for n in grid) and total_k==1 and not np.any(all_k)
               and p['device']=='cpu' and not cell.cart and p['aoMode'] in ('auto','separable')
               and 'edgeMesh' not in p and not p['gradient'] and not projection
               and p['gammaKernel']!='reference' and np.max(abs(axes@axes.T-np.eye(3)))<1e-13
               and all(cell.bas_angular(i)<=2 for i in range(cell.nbas)))
    bounded=p['gammaKernel']=='stream'
    require(not bounded or separable,'Streaming requires a radial CPU Gamma point with orthogonal s/p/d orbitals and no edgeMesh')
    fused=None
    tiled=None
    split=None
    use_fields=False
    prepared_mesh=None
    if separable and (nb>=32 or bounded):
        tiled=_gamma_module('separable_ao.py')
        gf=_gamma_module('gamma_fields.py')
        fused=gf['kernel']()
        can_split=(grid_comm is not None and ranks<=min(grid[:2]) and p['epc']=='none')
        if can_split:
            plane=grid[1]*grid[2]
            rank=comm.Get_rank()
            slab=slice(rank*grid[0]//ranks*plane,(rank+1)*grid[0]//ranks*plane)
        first,last,_=_slab_planes(grid,slab)
        storage=((last-first)*grid[1]*grid[2]+len(range(*slab.indices(ng))))*8*nb
        reduced=math.prod((*grid[:2],grid[2]//2+1))
        # No shell binning. An exactly diagonal reciprocal lattice permits
        # a sign reduction when bounding the size of the radial table.
        mesh_work=local_ng if can_split else ng
        shells=math.ceil(grid[1]/ranks)*grid[0]*(grid[2]//2+1) if can_split else reduced
        if np.array_equal(axes,np.eye(3)):
            shells=min(shells,math.prod(n//2+1 for n in grid))
        if (grid_comm is None and np.array_equal(axes,np.eye(3)) and
                8*ns*shells>=(256<<20) and (bounded or storage>budget*.8)):
            # Use exactly the existing FP64 grouping, never bin by a tolerance.
            prepared_mesh=gf['prepare_gamma_mesh'](cell,grid)
            shells=len(prepared_mesh[0])
        streamed=overhead+16*nb**2*46+mesh_work*176+8*ns*shells+(160<<20)
        if os.environ.get('AETHER_RUST_LIBRARY'):
            workers=int(os.environ.get('AETHER_RUST_THREADS','1'))
            require(1<=workers<=(os.cpu_count() or 1),'Invalid AETHER_RUST_THREADS')
            # Per worker: 24 MiB tile, worker-private scratch, output and weights.
            streamed+=workers*((32<<20)+8*nb*nb)
        if not local_only:streamed+=8*cell.natm**2*700
        if guarded:streamed+=16*nb**2*(16+nk)
        if not sparse:streamed+=8*(npair*ns)**2
        if worst(storage+streamed)>budget*.8 and p['aoMode']=='auto':bounded=True
        if can_split:
            split=gf['SlabFFT'](grid,grid_comm,p['cores'])
        use_fields=bool(bounded or fused is not None or split or not local_only)
        if use_fields:
            required=streamed+((100<<20) if bounded else storage)
        else:
            required=field_memory+storage
    paired_grid=p.get('gridReductions')=='paired'
    require(not paired_grid or split is not None,
            'Paired grid reductions require distributed Gamma FFT slabs')
    packed=None
    # Cubic projection already restricts the model to invariant densities.
    # Store orbit sums rather than all k-resolved three-dimensional AOs.
    epc_memory=ns*(100 if p['epcGrid']=='fine' else 26)*1024**2 if p['epc']!='none' else 0
    if projection and local_only and p['aoMode']=='auto' and p['device']=='cpu':
        info=bloch['reciprocal_grid'](cell,all_k[keep],grid,p['memoryMB'])
        compressed=math.inf
        if info is not None:
            compressed=(8*nk*len(projection.counts)*(nb*(nb+1)//2)+
                        field_memory+8*ng*(10+8*nb)+len(info[0])*(96+32*nb))
        # Ranks can own different numbers of k points. Agree on the branch
        # before any rank enters a route-specific collective.
        if worst(compressed+epc_memory)<=p['memoryMB']*1024**2*.8:
            required=compressed
            packed=cubic['CubicPairs'](cell,grid,projection,info)
        else:
            del info
    required+=epc_memory
    # A projected solve replaces ns*npair inverse FFTs and the repeated
    # Hartree / site transforms by a single FFT per AO product. Its working
    # set grows quadratically in nb, so retain grid streaming for large cells.
    q=nb*(nb+1)//2
    pair_bytes=8*ng*(2*q+12)+16*q*(q+ns*npair)+(64<<20)
    compact=(not stream and angular is None and not projection and not guarded
             and p['gammaKernel']=='auto' and p['aoMode']=='auto' and p['radialMode']=='auto'
             and p['device']=='cpu' and p['epc']=='none' and not p['gradient']
             and 'edgeMesh' not in p and comm is None and nk==1 and not np.any(all_k)
             and all(n%2 for n in grid) and q<=min(36,ns*npair+12)
             and required+pair_bytes<=budget*.8)
    if compact:required+=pair_bytes
    if 'edgeMesh' in p:required+=ng*8*3
    if p.get('localBatches'):required+=8*nb*(8*8*16*5+6*nb+4*sum(grid))
    if p['gradient']:required+=ng*nb*16*5
    if p['device']=='opencl':required+=ng*nb*nk*16
    required=worst(required)
    require(required<=budget*.8,f'Periodic NEO needs an estimated {math.ceil(required/.8/2**20)} MiB per rank. Increase memoryMB or review mesh, cell or basis.')
    lat=cell.lattice_vectors()
    centers=cell.atom_coords()
    charges=cell.atom_charges()
    blocks=ns*ns
    if sparse:
        const,pair,used=sparse_ions(lat,centers,charges,ids,s2,int(.8*budget-required),check_time)
        blocks=len(pair.indices)
        required+=used
    k=all_k[keep]
    progress(f'{ns} sites {nb} AOs {grid} {ranks} ranks')
    core=dft.KRKS(cell,kpts=k,xc=b['xc'])
    require(not p['gradient'] or local_only,'Gradients require purely local GTH pseudopotentials')
    gamma=False
    compact_factors=None
    compact_transform=None
    batch_policy={}
    local_grid=None
    use_local=False
    axial=None
    adjoint=False
    panels=False
    cached_blocks=None
    undamped=0
    if packed:
        t0=time.perf_counter()
        h=np.empty((nk,nb,nb))
        pair_grid=np.empty((nk,packed.size,len(packed.mult)))
        for i,q in enumerate(k):
            check_time()
            h[i],pair_grid[i]=packed.build(q)
        ao=None
        err=packed.error
    else:
        if local_only or use_fields:
            h=np.asarray(cell.pbc_intor('int1e_kin',hermi=1,kpts=k))
            if not local_only:
                pp=runpy.run_path(str(Path(__file__).with_name('ice_nonlocal.py')))
                h[0]+=pp['nonlocal_pp'](cell,check_time)
                local_only=True
        else:
            h=np.asarray(core.get_hcore())
        ovlp=np.asarray(core.get_ovlp())
        check_time()
        x=[]
        for o in ovlp:
            e,c=eigh(o)
            require(e[0]>1e-7,'Near-dependent electronic basis')
            # Symmetric Löwdin orthogonalization keeps the AO labels for
            # fragment cores. The canonical S eigenvectors need not be local.
            x.append((c/np.sqrt(e))@c.conj().T if solver in ('fragment','dc') else c/np.sqrt(e))
        x=np.array(x)
        h=(x.conj().transpose(0,2,1)@h@x).astype(complex)
        t0=time.perf_counter()
        if compact and all(cell.bas_angular(i)<=2 for i in range(cell.nbas)) and np.max(abs(axes@axes.T-np.eye(3)))<1e-13:
            tiled=_gamma_module('separable_ao.py')
            translated=0
        info=None if tiled or p['aoMode'] in ('direct','separable') else bloch['reciprocal_grid'](cell,k,grid,p['memoryMB'])
        require(info is not None or p['aoMode']!='reciprocal','Reciprocal evaluation exceeds its memory budget')
        if bounded:
            require(np.max(abs(h.imag))<1e-12 and np.max(abs(x.imag))<1e-12,'Expected real Gamma AOs')
            ao=None
            progress('Building streamed quadrature')
            raw=tiled['Blocks'](cell,grid,check_time,slab)
            transform=np.ascontiguousarray(x[0].real)
            h=h.real.copy()
            from scipy.linalg.blas import dsyrk
            if p.get('localBatches'):
                require(not worst(bool(raw.start%(grid[1]*grid[2]) or raw.stop%(grid[1]*grid[2]) or raw.start>=raw.stop)),
                        'Local batch quadrature requires whole x planes on each rank')
                local_grid=runpy.run_path(str(Path(__file__).with_name('local_batches.py')))['GammaBatches'](
                    raw,min(1e-14,p['toleranceHa']*1e-3/nb))
                trial_fraction=worst(local_grid.estimate())
                # Prefer axial factorization where the local basis remains dense.
                batch_policy={'batchPairEstimate':trial_fraction,'batchDecision':
                              'dense fallback' if trial_fraction>=.58 else 'local trials'}
                if trial_fraction>=.58:local_grid=None
            gram0=raw.sampled_gram()
            complement=(solver=='full' and edge*2>nb)
            if gram0 is not None:
                # At tight convergence keep every distinct FP64 vector
                # even during trial SCF updates. Final checks use the full
                # table in either mode, including all radial tails.
                options={'keep_distinct':True} if p.get('strictPanels') else {}
                axial=tiled['axial_plan'](raw,getattr(fused,'axial',None),**options)
            # Use one route throughout the communicator, including ranks
            # with a partial plane or an over-budget factor table.
            if worst(axial is None):axial=None
            product=None
            # Reserve all tables and transient batch products in addition to
            # the original streamed route. Other geometries keep that route.
            allowance=128<<20
            if (axial is not None and comm is None and p['cores']==1
                    and local_grid is None and solver=='full' and edge*2<=nb
                    and 48<=nb<=128 and max(grid)<=96 and min(grid)>=49
                    and axial.m<=38 and p['epc']=='none'
                    and p['toleranceHa']>=1e-10 and not p.get('strictPanels')
                    and required+allowance+32*ng<=budget*.8
                    and not (os.environ.get('AETHER_RUST_XC')=='off'
                             and os.environ.get('AETHER_STATIONARY_GAMMA')=='off')
                    and os.environ.get('AETHER_GAMMA_PRODUCT_DAG','auto')!='off'):
                d=centers@axes[2]/np.linalg.norm(lat[2])
                reflect=np.array_equal(2*d,np.rint(2*d))
                if reflect and grid[2]%2:
                    plan=_primitive_product_plan(raw,reflect)
                    if plan is not None:
                        product,batch_policy['productDAG']=plan
                        required+=allowance
            full_density=None
            if axial is not None and complement:
                adjoint=not worst(not axial.use_adjoint(nb-edge))
            if adjoint:
                density_bound=axial.density_bound(transform)
                panels=not worst(axial.panels is None) and p['epc']=='none' and local_grid is None
                if panels:
                    # Deep convergence or a reduced supercell may require
                    # every individual factor even for the initial updates.
                    if worst(axial.panels.factorError>0.) and p['toleranceHa']<1e-10:
                        panels=False
                    if worst(axial.ranges is None):
                        axial.ranges=None
            elif complement:
                full_density=(axial.density(transform) if axial is not None else
                              np.empty(len(range(*slab.indices(ng)))))
            # With a separable Gram, fuse the complete-basis density into
            # the already required local potential pass over the orbitals.
            fused_density=complement and gram0 is not None
            if gram0 is None:
                gram0=np.zeros_like(h[0],order='F')
                for index,a in raw:
                    gram0=dsyrk(1.,a,beta=1.,trans=1,c=gram0,overwrite_c=1)
                    if complement:full_density[index]=_gamma_density(a,transform)
            lower=np.tril_indices(nb,-1)
            gram0[lower]=gram0[lower[::-1]]
            gram=np.asarray([transform.T@gram0@transform])
            # Only retain unmodified small, non-axial AO tiles when there
            # is room *after* reserving the isotope field and SCF scratch.
            # A larger calculation keeps streaming without partial copies.
            tile_bytes=8*ng*nb
            if (axial is None and local_grid is None and comm is None
                    and tile_bytes<=24<<20 and required+tile_bytes+32*ng<budget*.8):
                cached_blocks=list(raw)
                required+=tile_bytes
            def sample_blocks():
                if cached_blocks is None:
                    yield from raw
                else:
                    for item in cached_blocks:
                        check_time()
                        yield item
            def integrate(values,prepare=False):
                if use_local and not prepare:
                    return transform.T@local_grid.potential(values)@transform
                if product is not None:
                    return transform.T@product(values)@transform
                if axial is not None:
                    return transform.T@axial.potential(values)@transform
                lo,hi=min(0.,float(values.min())),max(0.,float(values.max()))
                sign,c=(1.,lo) if -lo<=hi else (-1.,hi)
                work=np.zeros((nb,nb),order='F')
                for index,a in sample_blocks():
                    if prepare and fused_density:
                        full_density[index]=_gamma_density(a,transform)
                    scale=np.sqrt(sign*(values[index]-c))[:,None]
                    if cached_blocks is None:
                        a*=scale
                    else:
                        a=np.multiply(a,scale,order='F')
                    work=dsyrk(sign,a,beta=1.,trans=1,c=work,overwrite_c=1)
                lower=np.tril_indices(nb,-1)
                work[lower]=work[lower[::-1]]
                return transform.T@(work+c*gram0)@transform
        elif tiled:
            require(np.max(abs(h.imag))<1e-12 and np.max(abs(x.imag))<1e-12,'Expected real Gamma AOs')
            base=tiled['evaluate'](cell,grid,check_time,slab)
            ao=(base@np.ascontiguousarray(x[0].real))[None]
            if (compact and max(grid)>=48 and max(cell.bas_nprim(j) for j in range(cell.nbas))<=4
                    and max(cell.bas_angular(j) for j in range(cell.nbas))<=1 and grid[2]>=33):
                factors=tiled['Blocks'](cell,grid,check_time)
                if factors.x.shape[2]<=4:
                    compact_factors=factors
                    compact_transform=np.ascontiguousarray(x[0].real)
                    compact_basis=base
            h=h.real.copy()
            del base
        elif p['aoMode']=='separable':
            require(np.max(abs(h.imag))<1e-12 and np.max(abs(x.imag))<1e-12,'Expected real Gamma AOs')
            base=_separable_gamma(cell,grid,check_time,slab)
            ao=(base@np.asarray(x[0].real,order='C'))[None]
            h=h.real.copy()
            del base
        elif (info is not None and p['aoMode']=='auto' and stream and p['device']=='cpu' and not p['gradient'] and nk==1
                and not np.any(k) and np.max(abs(h.imag))<1e-12 and np.max(abs(x.imag))<1e-12):
            base,translated=_gamma_ao(cell,grid,info,check_time)
            ao=(base[slab]@np.asarray(x[0].real,order='C'))[None]
            h=h.real.copy()
            del base
        elif info is not None:
            ao=np.empty((nk,ng,nb),complex)
            for i,a in enumerate(bloch['evaluate'](cell,k,grid,info)):
                check_time()
                ao[i]=a@x[i]
        else:
            ao=np.asarray(cell.pbc_eval_gto('GTOval',cell.get_uniform_grids(),kpts=k))@x
        # A nonmagnetic Γ-only density and its operators can stay in FP64.
        # Keep the complex path for derivatives, GPU seeds and other k points.
        if (np.iscomplexobj(ao) and stream and p['device']=='cpu' and not p['gradient'] and nk==1 and
                not np.any(k) and np.max(abs(ao.imag))<1e-12 and np.max(abs(h.imag))<1e-12):
            ao=np.ascontiguousarray(ao.real)
            h=h.real.copy()
        if compact:
            require(np.max(abs(ao.imag))<1e-12 and np.max(abs(h.imag))<1e-12,'Expected real Gamma samples')
            ao=np.asfortranarray(ao.real)
            h=h.real.copy()
        if not bounded and grid_comm is not None and ao.shape[1]==ng:
            ao=ao[:,slab,:].copy()
        gamma=bounded or (p['gammaKernel']=='auto' and stream and half and all(n%2 for n in grid) and nb>=32 and
               p['device']=='cpu' and nk==total_k==1 and not np.any(k) and np.isrealobj(ao))
        if not bounded:gram=ao.conj().transpose(0,2,1)@ao
        err=abs(_sum_grid(grid_comm,gram)*(cell.vol/ng)-np.eye(nb)).max()
        if not p['gradient']:del x,ovlp
    progress('AO overlap complete')
    enuc=cell.energy_nuc()
    require(not p['gradient'] or info is not None,'Gradients require reciprocal AO evaluation')
    ao_seconds=worst(time.perf_counter()-t0)
    dv=cell.vol/ng
    err=worst(err)
    require(err<5e-4,'Electronic quadrature under-resolved. Tighten precision.')
    factored=use_fields
    # Keep the requested FFT layout. PocketFFT can change its vector
    # reduction order when its worker count follows the Rust tile count.
    workers=p['cores'] if gamma else 1
    # Parallel tile scratch is budgeted for the single-rank native route.
    # Require single-thread OpenMP workers to avoid nested parallel teams.
    xc_lanes=1
    if (factored and gamma and grid_comm is None and os.environ.get('AETHER_RUST_LIBRARY')
            and os.environ.get('OMP_NUM_THREADS')=='1'):
        xc_lanes=min(workers,int(os.environ.get('AETHER_RUST_THREADS','1')))
    xc_lanes=1 if ng<=3*131072 else min(xc_lanes,(ng-1)//131072)
    if compact:
        gf=_gamma_module('gamma_fields.py')
        radial,half_coul,local=gf['fields'](cell,grid,ids,s2,local_only,check_time,None,None,1)
    elif factored:
        radial,half_coul,local=gf['fields'](cell,grid,ids,s2,local_only,check_time,grid_comm,fused,workers,split,prepared_mesh)
        prepared_mesh=None
    else:
        gv=cell.get_Gv()
        g2=np.einsum('ij,ij->i',gv,gv)
        coul=4*np.pi/np.where(g2>1e-15,g2,np.inf)
    def back(x):
        return fft.ifftn(x.reshape(grid)).real.ravel()
    if half and not factored:
        # A local GTH form factor is identical on sites of a given element.
        # Keep phases only for quantum nuclei, and only over the rFFT domain.
        si,ionic={},{}
        idx=set(ids)
        if gamma:
            shape=(*grid[:2],grid[-1]//2+1)
            half_coul=coul.reshape(grid)[:,:,:shape[-1]]
            # Build phase factors directly in the real FFT domain. All
            # odd grid dimensions share the same +/- frequency convention.
            freqs=[g[:n] for g,n in zip(cell.get_Gv_weights(grid)[1],shape)]
            proj=centers@cell.reciprocal_vectors().T
        static=np.zeros(math.prod(shape) if gamma else ng,complex) if local_only else None
        one=cell.copy()
        for el in set(a[0] for a in atoms):
            reps=[i for i,a in enumerate(atoms) if a[0]==el]
            if not local_only and el!='H':continue
            one._atom=[cell._atom[reps[0]]]
            one._atm=cell._atm[reps[:1]]
            kernel=-pseudo.get_vlocG(one,gv)[0]
            reduced=kernel.reshape(grid)[:,:,:grid[-1]//2+1].flatten()
            for i in reps:
                check_time()
                if not local_only and i not in idx:continue
                if gamma:
                    u,v,w=[np.exp(-1j*q*g) for q,g in zip(proj[i],freqs)]
                    phase=(u[:,None,None]*v[None,:,None]*w[None,None,:]).ravel()
                    if local_only:static+=phase*reduced
                else:
                    phase=cell.get_SI(atmlst=[i])[0]
                    if local_only:static+=phase*kernel
                if i in idx:
                    si[i]=phase if gamma else phase.reshape(grid)[:,:,:grid[-1]//2+1].flatten()
                    ionic[i]=reduced
        if local_only:
            local=fft.irfftn(static.reshape(shape),s=grid).ravel() if gamma else back(static)
        del phase,kernel,static,one
    elif not factored and not compact:
        si=cell.get_SI()
        ionic=-pseudo.get_vlocG(cell)
        if local_only:local=back((ionic*si).sum(axis=0))
    progress('Reciprocal fields ready')
    if local_only:
        if packed:
            h+=packed.unpack(packed.reduce(local)@pair_grid)
        elif bounded:
            h[0]+=_sum_grid(grid_comm,integrate(local if split else local[slab],prepare=True))
        elif gamma:
            h[0]+=_sum_grid(grid_comm,_gamma_weight(ao[0],local if split else local[slab],gram[0]))
        else:
            for a,w in zip(ao,h):
                w+=_sum_grid(grid_comm,a.conj().T@(a*local[slab,None]))
        if factored:del local
    if not factored and not compact:radial=None
    projected=None
    if angular is None:
        if not sparse:const,pair=ion_terms(lat,centers,charges,ids,s2)
        if compact:
            projected=_GammaPairs(ao[0] if compact_factors is None else compact_basis,grid,dv,
                                  half_coul,radial,ns,npair,check_time,compact_factors,compact_transform)
            if compact_factors is not None:del compact_basis
            del ao,radial,half_coul
            delta=None
        elif stream:
            if not factored:radial=RadialField(grid,dv,ids,s2,g2,si,ionic,check_time,half=half,comm=grid_comm)
            delta=None
        else:
            delta=np.empty((ns*len(s2),ng))
            for i,j in enumerate(ids):
                check_time()
                v=si[j]*ionic[j]
                for l,var in enumerate(s2):
                    delta[i*len(s2)+l]=back(v*np.expm1(-.5*var*g2))/dv
    else:
        const,pair=angular.ion_terms(lat,centers,charges,ids,check_time=check_time)
        delta=angular.delta(gv,grid,dv,si,ionic,ids,check_time=check_time)
    epc=None
    if p['epc']!='none':
        epc=runpy.run_path(str(Path(__file__).with_name('periodic_epc.py')))['EPC'](
            lat,centers[ids],grid,dv,p['exponents'],angular,s,p['epc'],p['epcGrid'],check_time)
    check_time()
    def field_action(z):
        if sparse:return (pair@z.ravel()).reshape(z.shape)
        return np.einsum('ijab,jb->ia',pair,z)
    def project_density(rho,spectrum):
        if factored and gamma and grid_comm is None and stream:
            return radial.project(rho,spectrum,consume=True)+const
        return (radial.project(rho,spectrum) if stream else (delta@rho*dv).reshape(ns,-1))+const

    def nuclear(rho,iso,prev,u,*,defer=False):
        z=np.zeros_like(u) if prev is None else np.array([weights(c) for c in prev])
        if epc:epc.begin(rho,dict(ratio=MASS[iso]/MASS['H'],response=p['epcResponse'],mass_damping=p['epcMassDamping']))
        for sweep in range(60):
            other=field_action(z)
            co=[]
            stationarity=0.
            for i in range(ns):
                field=T/MASS[iso]+matrix(u[i]+other[i])
                if epc:
                    c,errp=epc.minimize(i,field,prev[i] if prev is not None else None)
                    stationarity=max(stationarity,errp)
                else:
                    _,v=eigh(field,s)
                    c=v[:,0]
                co.append(c)
            updated=np.array([weights(c) for c in co])
            converged=abs(field_action(updated-z)).max()<1e-11
            z=updated
            if converged:break
            prev=co
        else:raise ValueError('Nuclear lattice field failed to converge')
        # Re-evaluate the field at the returned orbitals, including periodic
        # self images. Without EPC report the actual generalized eigenproblem
        # residual instead of the zero initialization of the EPC optimizer.
        other=field_action(z)
        if not epc:
            for i,c in enumerate(co):
                applied=(T/MASS[iso]+matrix(u[i]+other[i]))@c
                overlap=s@c
                lagrange=(c@applied)/(c@overlap)
                stationarity=max(stationarity,float(np.linalg.norm(applied-lagrange*overlap)))
            require(stationarity<1e-8,'Nuclear generalized eigenproblem residual is too large')
        energy=sum(c@T@c for c in co)/MASS[iso]+np.sum((u+.5*other)*z)
        corr=0.
        if defer:v=None
        elif projected is not None:v=projected.u@z.ravel()
        else:v=radial.potential(z) if stream else z.ravel()@delta
        if epc:
            corr,ve,_=epc.finish(co)
            v+=ve
            energy+=corr
        return energy,v,z,co,corr,stationarity
    predictor=None
    if p['device']=='opencl':
        predictor=runpy.run_path(str(Path(__file__).with_name('opencl_seed.py')))['Predictor'](ao,kw,edge)
    seeds=min(3,p['maxCycles']-2) if predictor else 0
    # Each grid point has exactly one owner. Gather once instead of reducing
    # rank-sized arrays of zeros. The global Hartree FFT still needs all rho.
    distributed=gamma and grid_comm is not None
    local_xc=distributed and 'edgeMesh' not in p
    if distributed:
        offsets=[i*ng//ranks for i in range(ranks+1)]
        gather=([b-a for a,b in zip(offsets,offsets[1:])],offsets[:-1])
    # The first isotope steps start at precisely the same *electronic*
    # operator. Reuse its map once, only for identical occupied densities.
    # No isotope-labelled potential, nuclear state or DIIS history is shared.
    # The D seed needs the field, its energy and the nuclear projection.
    # Only an EPC update reads the grid density on the first, non-final step.
    keep_seed_density=bool(epc or not factored)
    seed_bytes=(16 if keep_seed_density else 8)*(worst(len(range(*slab.indices(ng)))) if split else ng)+8*(nb*nb+ns*npair)
    reuse=(gamma or compact) and not guarded and required+seed_bytes<=budget*.8
    if reuse:required+=seed_bytes
    shared=None
    reused=0
    # For small insulating cells, symmetry can fix the occupied space for
    # every isotope. Only one immutable electronic map can be retained.
    # The anchor never moves with the iterates, so errors cannot accumulate.
    anchor_bytes=8*(ng+nb*nb+ns*npair+(nb*nb if compact else ng))
    stationary=(reuse and comm is None and (factored or compact) and nb<=16
                and solver=='full' and not epc and not panels and local_grid is None
                and p['toleranceHa']>=1e-10 and 'edgeMesh' not in p
                and required+anchor_bytes<=budget*.8
                and os.environ.get('AETHER_STATIONARY_GAMMA','auto')!='off')
    if stationary:required+=anchor_bytes
    # Linearity permits a single inverse transform for Hartree and isotope
    # fields. Keep the first (shared H/D) electronic map isotope independent.
    joint_steps=0
    joint=(gamma and factored and stream and comm is None and not epc
           and p['toleranceHa']>=1e-10 and not p.get('strictPanels') and not panels
           and 'edgeMesh' not in p and not p['gradient'] and radial.table is not None
           and required+16*half_coul.size<=budget*.8
           and os.environ.get('AETHER_GAMMA_JOINT')=='on'
           and os.environ.get('AETHER_RUST_XC')!='off')
    if joint:required+=16*half_coul.size
    invariant=None
    invariant_stats=dict(hits=0,maxProjectorError=0.,maxCommutatorHa=0.)
    potentials={}
    def integral(r):
        value=float(r.sum())*dv
        return grid_comm.allreduce(value) if split else value
    paired_steps=0
    # Keep the independent operator path and the derivative, device and
    # distributed references on LibXC. Only the scalar, unpolarized LDA
    # response is eligible for the validated local kernel.
    local_lda=(comm is None and not p['gradient'] and p['device']=='cpu'
               and p['gammaKernel']!='reference')
    strict_panels=p.get('strictPanels',False)
    require(not strict_panels or panels,
            'strictPanels needs eligible streamed Gamma panels and the native mapped kernel')
    require(not paired_grid or panels,
            'Paired grid reductions require screened Gamma panels')
    def solve(iso,initial):
        nonlocal undamped,shared,reused,paired_steps,use_local,invariant,joint_steps
        co=None
        corr=stationarity=0.
        f=initial.copy()
        old=None
        trace=[];fs=[];errors=[]
        c=None
        reference=None
        dense=False
        # A screened step may propose convergence but only a full evaluation
        # can accept it. Repeat at the very same operator and nuclear input,
        # without counting a physical iteration or changing the DIIS history.
        replayed=False
        for attempt in range(p['maxCycles']+int(guarded)+int(panels or local_grid is not None)):
            # Drop the old grid *before* allocating the next one. References
            # belonging to the clamped solution or isotope seed stay alive.
            rho=potential=local_rho=combined=None
            combined_nuclei=None
            cycle=attempt-int(replayed)
            check_time()
            if panels:
                # Preserve the initial clamped operator that decides whether
                # the tight run can take the first undamped step.
                anchor=strict_panels and not iso and not trace
                axial.screen=(not replayed and not anchor and
                              (not trace or trace[-1]['residualHa']>64*p['toleranceHa']))
                previous_co=co
            use_local=(local_grid is not None and bool(trace) and not replayed
                       and trace[-1]['residualHa']>max(1e-3,1024*p['toleranceHa']))
            if use_local:previous_co=co
            if cycle>=p['maxCycles'] and not dense:
                raise ValueError('Periodic SCF did not converge for '+(iso or 'clamped'))
            if bounded and complement:
                vals,vectors=np.linalg.eigh(f)
                c=vectors[:,:,:edge]
            elif dense:
                vals,c=_orbitals(f,edge,'full',None,solver_stats)
            elif solver in ('fragment','dc'):
                vals,c=fragment_space(f)
            elif solver=='chebyshev':
                vals,c=filtered(f,edge,c,solver_stats)
            else:
                vals,c=_orbitals(f,edge,solver,c,solver_stats)
            occ=c[:,:,:edge]
            dm=2*(occ@occ.conj().transpose(0,2,1))
            hit=False
            electron_count=None
            if reuse and iso=='D' and cycle==0 and shared is not None:
                hit=np.array_equal(dm,shared[0])
                if distributed:hit=all(grid_comm.allgather(hit))
            capture=stationary and iso is None and cycle==0
            certificate=None
            if invariant is not None:
                certificate=_occupied_invariant(f[0],vals[0],edge,invariant[0][0],dm[0])
                if certificate is None:
                    invariant=None
            if certificate is not None:
                _,rho,potential,electronic,u=invariant
                if iso:
                    potential=potential.copy()
                    if iso=='D' and cycle==0:reused+=1
                invariant_stats['hits']+=1
                for label,metric in zip(('maxProjectorError','maxCommutatorHa'),certificate):
                    invariant_stats[label]=max(invariant_stats[label],metric)
            elif hit:
                _,rho,potential,electronic,u=shared
                shared=None
                reused+=1
            elif compact:
                rho,potential,energy,proj=projected.evaluate(dm[0],libxc.eval_xc,iso or capture)
                require(abs(integral(rho)-cell.nelectron)<.002,'Quadrature electron count mismatch')
                electronic=np.sum(dm[0]*h[0])+energy+enuc
                if iso or capture:
                    u=proj.reshape(ns,-1)+const
                    if reuse and cycle==0 and iso=='H':
                        shared=(dm,rho,potential.copy(),electronic,u)
            else:
                if cycle<seeds:
                    rho=predictor.evaluate(occ)
                elif gamma:
                    if use_local:
                        local_rho=local_grid.density(transform@occ[0])
                    elif adjoint:
                        local_rho=axial.occupied_density(transform@occ[0],density_bound)
                    elif bounded:
                        coeff=transform@(vectors[0,:,edge:] if complement else occ[0])
                        if axial is not None:
                            local_rho=axial.density(coeff,full_density,lambda:transform@occ[0])
                        else:
                            local_rho=np.empty(len(range(*slab.indices(ng))))
                            direct=None
                            for index,a in sample_blocks():
                                density=_gamma_density(a,coeff)
                                if complement:
                                    density=full_density[index]-density
                                    # A tiny occupied density can be lost when subtracting
                                    # the virtual space. Re-evaluate those rows directly.
                                    tiny=density<1e-8*full_density[index]
                                    if tiny.any():
                                        if direct is None:direct=transform@occ[0]
                                        density[tiny]=_gamma_density(a[tiny],direct)
                                local_rho[index]=density
                    else:
                        local_rho=_gamma_density(ao[0],occ[0])
                    if distributed and not split:
                        rho=np.empty(ng)
                        grid_comm.Allgatherv(local_rho,[rho,gather])
                    else:
                        rho=local_rho
                elif packed:
                    t=dm[:,packed.tri[0],packed.tri[1]]*packed.mult*kw[:,None]
                    avg=np.einsum('kij,kj->i',pair_grid,t)/packed.counts
                    rho=avg[packed.group]
                else:
                    if seeds and cycle==seeds:
                        fs.clear();errors.clear()
                        old=co=None
                    rho=np.zeros(ng)
                    for weight,a,r in zip(kw,ao,occ):
                        rho[slab]+=2*weight*np.sum(abs(a@r)**2,axis=1)
                if comm is not None and not distributed:
                    combined=np.empty_like(rho)
                    comm.Allreduce(rho,combined)
                    rho=combined
                if projection and not packed:rho=projection(rho)
                # A scalar count reduction here would synchronize every
                # slab before even the local part of the FFT. On trial
                # steps carry the local value into the field-energy sum.
                # Replays and final iterations always use separate sums.
                pair_trial=paired_grid and axial.screen
                if pair_trial:
                    local_count=float(rho.sum())*dv
                else:
                    electron_count=integral(rho)
                    require(abs(electron_count-cell.nelectron)<.002,'Quadrature electron count mismatch')
                spectrum=None
                early_projection=False
                blocked_xc=gamma and not distributed and factored
                if split:
                    spectrum=split.forward(rho)
                    # The inverse FFT consumes its argument. Preserve the
                    # unweighted spectrum for the isotope projection only.
                    if iso:
                        vj=split.back(spectrum*half_coul)
                    else:
                        spectrum*=half_coul
                        vj=split.back(spectrum)
                        spectrum=None
                elif gamma:
                    spectrum=fft.rfftn(rho.reshape(grid),workers=workers)
                    # Preserve the unweighted coefficients in small blocks
                    # while projecting. Then the Hartree solve owns the FFT
                    # buffer and can consume it without a second 3D array.
                    early_projection=bool((iso or capture) and factored and stream and not distributed)
                    if early_projection:
                        u=radial.project(rho,spectrum,preserve=True)+const
                    if iso and not early_projection:
                        weighted=spectrum*half_coul
                    else:
                        spectrum*=half_coul
                        weighted=spectrum
                        spectrum=None
                    if joint and iso and cycle and early_projection:
                        combined_nuclei=nuclear(rho,iso,co,u,defer=True)
                        shells=np.ascontiguousarray(combined_nuclei[2]@radial.table.T)
                        shells/=dv
                        delta_g=np.zeros(weighted.size,dtype=np.complex128)
                        radial.apply(1,shells,delta_g)
                        weighted+=delta_g.reshape(weighted.shape)
                        del delta_g,shells
                        joint_steps+=1
                    vj=fft.irfftn(weighted,s=grid,overwrite_x=True,workers=workers).ravel()
                    del weighted
                else:
                    vj=back(fft.fftn(rho.reshape(grid)).ravel()*coul)
                if iso and not early_projection:
                    u=project_density(rho,spectrum)
                del spectrum
                if blocked_xc:
                    potential,field_energy=_gamma_xc(rho,vj,libxc.eval_xc,lanes=xc_lanes)
                elif local_lda:
                    if packed:
                        exc,vxc=_lda_fields(packed.reduce(rho),libxc.eval_xc)
                        potential=vj+vxc[packed.group]
                        exc=exc[packed.group]
                    else:
                        exc,vxc=_lda_fields(rho,libxc.eval_xc)
                        potential=vj+vxc
                elif packed:
                    exc,vxc=libxc.eval_xc('lda,vwn',packed.reduce(rho),spin=0,deriv=1)[:2]
                    potential=vj+vxc[0][packed.group]
                    exc=exc[packed.group]
                elif local_xc and not split:
                    exc,vxc=libxc.eval_xc('lda,vwn',rho[slab],spin=0,deriv=1)[:2]
                    potential=vj[slab]+vxc[0]
                else:
                    exc,vxc=libxc.eval_xc('lda,vwn',rho,spin=0,deriv=1)[:2]
                    potential=vj+vxc[0]
                one=np.einsum('k,kab,kba->',kw,dm,h).real
                if comm is not None and grid_comm is None:one=comm.allreduce(one)
                if split:
                    # potential already owns the unscaled Hartree field plus
                    # vxc. Keep the same two FP64 operations and dot order.
                    vj*=.5
                    vj+=exc
                    local_energy=float(np.dot(vj,rho))
                    if pair_trial:
                        field_energy=_grid_pair(grid_comm,local_count,local_energy,
                                                cell.nelectron,check=paired_steps==0)
                        paired_steps+=1
                    else:
                        field_energy=grid_comm.allreduce(local_energy)
                elif local_xc:
                    field_energy=grid_comm.allreduce(float(np.dot(.5*vj[slab]+exc,rho[slab])))
                elif not blocked_xc:
                    field_energy=np.dot(.5*vj+exc,rho)
                electronic=one+field_energy*dv+enuc
                if combined_nuclei is not None:
                    # The Hartree term is weighted by 1/2, whereas the
                    # electron–nucleus term is already in the nuclear energy.
                    # The adjoint projection gives exactly its grid integral.
                    electronic-=.5*np.sum((u-const)*combined_nuclei[2])
                if iso:
                    if reuse and cycle==0 and iso=='H':
                        shared=(dm,rho if keep_seed_density else None,potential.copy(),electronic,u)
                    if iso=='D':shared=None
                del vj
                if not blocked_xc:del exc,vxc
            if capture:
                invariant=(dm,rho,potential,electronic,u)
            total=electronic
            if iso:
                if combined_nuclei is None:
                    en,v,z,co,corr,stationarity=nuclear(rho,iso,co,u)
                    potential+=v[slab] if local_xc and not split else v
                else:
                    en,v,z,co,corr,stationarity=combined_nuclei
                del v
                total+=en
                if projection and epc:
                    # The electron density was projected before EPC sampling.
                    # Apply the same self-adjoint projection to its derivative,
                    # including when that field is reused on the edge mesh.
                    potential=projection(potential)
            out=h.copy()
            if compact:
                out[0]+=projected.matrix(potential)
            elif packed:
                out+=packed.unpack(packed.reduce(potential)@pair_grid)*dv
            elif bounded:
                out[0]+=_sum_grid(grid_comm,integrate(potential))*dv
            elif gamma:
                out[0]+=_sum_grid(grid_comm,_gamma_weight(ao[0],potential if local_xc else potential[slab],gram[0]))*dv
            else:
                for a,w in zip(ao,out):
                    w+=_sum_grid(grid_comm,a.conj().T@(a*potential[slab,None]))*dv
            out=.5*(out+out.conj().transpose(0,2,1))
            residual=worst(float(np.max(abs(out-f))))
            converging=_reached(total-old if old is not None else None,residual,p['toleranceHa'],10*p['toleranceHa'])
            if ((panels and axial.screen) or use_local) and converging:
                replayed=True
                co=previous_co
                continue
            trace.append(dict(cycle=cycle+1,density="GPU seed" if cycle<seeds else "CPU FP64",energyHa=float(total),residualHa=residual))
            if panels:
                trace[-1]['axialPanels']=axial.screen
            if local_grid is not None:trace[-1]['localBatches']=use_local
            progress(f"{iso or 'clamped'} {cycle+1} {total:.13f} Ha residual {residual:.3g}")
            if reference is not None:
                # Re-evaluate the *same* Fock operator, including the updated
                # nuclear state and total energy. Retain the dense solution.
                err_projector=worst(float(np.max(abs(dm-reference[0])))*.5)
                err_energy=worst(abs(float(total)-reference[1]))
                solver_stats['finalChecks']+=1
                solver_stats['finalProjectorError']=max(solver_stats['finalProjectorError'],err_projector)
                solver_stats['finalEnergyDifferenceHa']=max(solver_stats['finalEnergyDifferenceHa'],err_energy)
                trace[-1].update(denseCheck=True,projectorError=err_projector,deltaEnergyHa=err_energy)
                reference=None
                if err_projector>1e-9 or err_energy>=p['toleranceHa']:
                    old=None
                    fs.clear();errors.clear()
            # At the tightest settings both terms in the accepted energy
            # difference must come from complete, unscreened evaluations.
            previous_full=not strict_panels or (len(trace)>=2 and not trace[-2]['axialPanels'])
            if local_grid is not None:
                previous_full=len(trace)>=2 and not (use_local or trace[-2]['localBatches'])
            if previous_full and cycle>=seeds and old is not None and abs(total-old)<p['toleranceHa'] and residual<10*p['toleranceHa']:
                if not guarded or dense:break
                reference=(dm,float(total))
                dense=True
                old=total
                continue
            old=total
            fs.append(out);errors.append(out-f)
            if len(fs)>7:fs.pop(0);errors.pop(0)
            # Only bypass the first damped update if the actual rebuilt
            # operator preserves its occupied projector. All convergence
            # tests still run on a new SCF evaluation at the new operator.
            same=gamma and cycle==0 and _same_filling(out[0],dm[0],edge)
            if gamma and cycle==0 and grid_comm is not None:
                same=all(grid_comm.allgather(bool(same)))
            if same:
                undamped+=1
                f=out
            else:
                f=mix(fs,errors,None if grid_comm is not None else comm)
        else:raise ValueError('Periodic SCF did not converge for '+(iso or 'clamped'))
        if vals is None:vals=np.linalg.eigvalsh(f)
        if comm is not None and grid_comm is None:vals=np.concatenate(comm.allgather(vals))
        points=[dict(k=q.tolist(),energiesEV=(a*HA_EV).tolist()) for q,a in zip(full_frac,vals[mapping])]
        summary=bands['explain'](points,edge)
        require(not summary['metallic'],'Closed-shell gap unresolved on this mesh')
        sites=[]
        if iso:
            for j,w,c in zip(p['sites'],z,co):
                if angular is not None:
                    obs=angular.observables(c)
                else:
                    # Each normalized Gaussian product has component variance
                    # s2. The radial second/fourth moments are 3s2 and 15s2².
                    m2=float(w@s2)
                    m4=float(w@(s2*s2))
                    obs=dict(rmsA=math.sqrt(3*m2)*BOHR_A,normalization=float(w.sum()),
                             radialFourthMomentA4=15*m4*BOHR_A**4,
                             nonGaussianParameter=m4/(m2*m2)-1.)
                sites.append(dict(atom=j,coefficients=c.tolist(),**obs))
        # Distributed FFTs leave rho intact. Only a checked, unscreened
        # step can finish, so its scalar is the exact count to publish.
        # Never carry this value across a replay or an isotope seed hit.
        if not split or electron_count is None:
            electron_count=integral(rho)
        res=dict(energyHa=float(total),trace=trace,sites=sites,points=points,
                    electrons=electron_count,epcEnergyHa=corr,nuclearResidualHa=stationarity,**summary)
        if panels:
            res['axialFullReplay']=replayed
        if p['gradient']:
            gm=runpy.run_path(str(Path(__file__).with_name('periodic_gradient.py')))
            grad=gm['derivatives'](cell,k,kw,ao,grid,info,bloch,x,occ,vals[:,:edge],potential+local/dv,rho,gv,si,ionic,check_time)
            if iso:
                if angular is None:
                    grad+=gm['radial_force'](lat,centers,charges,ids,s2,z,gv,grid,si,ionic,rho)
                else:
                    grad+=angular.gradient(lat,centers,charges,ids,co,gv,grid,dv,si,ionic,rho,check_time=check_time)
                if epc:grad[ids]+=epc.finish(co,gradient=True)[2]
            res.update(gradientHaBohr=grad.tolist(),gradientType='analytic',translationResidualHaBohr=float(abs(grad.sum(axis=0)).max()))
        if 'edgeMesh' in p:
            frozen=np.linalg.eigvalsh(out)[:,edge-1:edge+1]
            res['finalEdgeUpdateEV']=float(np.max(abs(frozen-vals[:,edge-1:edge+1]))*HA_EV)
            scaled=potential*dv
            if local_only:scaled+=local
            potentials[iso or 'clamped']=(scaled,frozen*HA_EV)
        return res,out,rho
    progress('Core Hamiltonian ready')
    fixed,f0,r0=solve(None,h)
    results={}
    for iso in ('H','D'):
        res,_,rho=solve(iso,f0)
        # The converged isotope density is no longer needed after this norm.
        if rho.flags.writeable and not np.shares_memory(rho,r0):
            np.subtract(rho,r0,out=rho)
            np.abs(rho,out=rho)
            res['densityChangeL1']=integral(rho)
        else:
            res['densityChangeL1']=integral(abs(rho-r0))
        del rho
        res['gapChangeMeV']=1000*(res['gapEV']-fixed['gapEV'])
        results[iso]=res
    del r0
    if predictor:predictor.close()
    if stream:
        results['radialField']=dict(mode='stream',sites=ns,pairsPerSite=npair,
            distinctSquaredNorms=len(radial.g2),denseBytesAvoided=ns*npair*ng*8,
            tableBytes=radial.table.nbytes if radial.table is not None else 0,
            realGamma=bool(bounded or ao is not None and np.isrealobj(ao)))
    if 'edgeMesh' in p:
        del ao,delta
        if packed:del pair_grid
        results['edgeCheck']=_edge_mesh(cell,p,grid,edge,full_frac[keep],potentials,local_only,check_time,packed)
    if packed:
        results['cubicProducts']=dict(orbitCount=packed.size,rankPerK=nb,
                                      smallestRelativeSingularValue=min(comm.allgather(packed.min_ratio)) if comm is not None else packed.min_ratio,
                                      orthogonalization='reciprocal Householder QR')
    if p['bareHydrogen']:results['hydrogenPotential']='bare Coulomb'
    diff=1000*(results['D']['gapEV']-results['H']['gapEV'])
    warnings=['Localized product of site-centred radial s orbitals. No proton exchange, intersite entanglement or explicit electron–proton correlation.',
              ('Bare Coulomb H/D. Other elements use GTH-PADE.' if p['bareHydrogen'] else 'Periodic valence GTH model at zero temperature.')+
              ' Mesh-only Kohn–Sham gaps. Check k sampling, electronic and nuclear bases and grid convergence.']
    if 'edgeMesh' in p:
        warnings.append('edgeCheck samples the fixed final potentials. The original gaps and isotope shift still refer to the SCF mesh.')
        if results['edgeCheck']['deltaGapMeV'] is None:
            warnings.append('Band overlap on the edge mesh. Do not interpret the closed-shell isotope shift.')
    if projection:warnings.append('Cubic density enforced. Compare against time-reversal only on a shared smaller mesh. Symmetry breaking is excluded.')
    if packed:
        # Compare band extrema in a common zero-of-potential convention.
        # Individual shifts are diagnostic. Only their difference cancels an
        # arbitrary isotope-dependent scalar offset in the potential.
        def movement(data):
            return {key+'ShiftMeV':1000*(data['D'][key+'EV']-data['H'][key+'EV'])
                    for key in ('vbm','cbm')}
        results['edgeMovement']=movement(results)
        if 'edgeCheck' in results:
            results['edgeCheck']['edgeMovement']=movement(results['edgeCheck'])
        if results['cubicProducts']['smallestRelativeSingularValue']<1e-7:
            warnings.append('Near-dependent Bloch columns. All functions retained by direct reciprocal QR. Verify another basis and quadrature.')
    if projection and b['basis']=='gth-szv' and sorted(a[0] for a in atoms)==['H','Li']:
        warnings.append('LiH with GTH-SZV has only one virtual band. Changing to GTH-DZVP or larger can change the band edges and directness. Resolve this before interpreting D−H.')
    if angular or epc:
        warnings[0]='Localized site-centered Hartree product. No nuclear exchange or intersite entanglement.'
    if epc:
        warnings.append('Site-additive EPC on interpolated valence densities. The D extension and pseudopotential transfer are experimental.')
        if p['epc']=='aether-epc-x':
            warnings.append('Unfitted Aether EPC-X prototype. Empirical mass dependence, no independent predictive validation.')
        else:warnings.append('The same EPC parameters were used for H and D.')
    if min(b['mesh'])==1:warnings.append('At least one reciprocal direction samples only Γ. Off-grid extrema can be missed.')
    if p.get('experimentalFFT'):
        warnings.append('Experimental user quadrature. Benchmark only. Verify against a denser mesh before interpreting any energy or gap.')
    check_time()
    require(all(abs(site['normalization']-1)<1e-8 for iso in ('H','D') for site in results[iso]['sites']),
            'Nuclear normalization failed')
    return dict(kind='periodicNEO',format='aether.periodic-neo.v1',converged=True,
                engine='Aether periodic NEO / PySCF '+pyscf.__version__,settings=p,
                model=('Bare H/D' if p['bareHydrogen'] else 'GTH-PADE')+' · LDA/VWN · local quantum H/D (Hartree product)'+(' · angular' if angular else '')+(' · '+p['epc'] if epc else ''),
                labels=list(angular.labels) if angular else None,epcNormError=epc.norm_error if epc else None,mesh=b['mesh'],
                aoEvaluation='separable' if tiled or p['aoMode']=='separable' else ('reciprocal' if info is not None else 'direct'),aoSeconds=ao_seconds,
                acceleration=dict(mpiRanks=ranks,device=predictor.name if predictor else 'CPU',
                                  gammaKernel='projected-pairs' if compact else ('stream' if bounded else ('blocked-syrk' if gamma else 'reference')),stationaryUpdates=undamped,
                                  isotopeSeedHits=reused,stationaryMap=invariant_stats,
                                  cachedAOBytes=tile_bytes if cached_blocks is not None else 0,
                                  reciprocalRows=bool(factored or compact),distributedFFT=bool(split),nativeRadial=bool(fused is not None),
                                  distinctZFactors=axial.m if axial is not None else 0,
                                  nativeAxial=bool(axial is not None and axial.native is not None),
                                  rustTileCalls=getattr(axial,'rust_calls',0),
                                  rustLCVerified=bool(getattr(axial,'_lc_checked',False) and getattr(axial,'_lc',False)),
                                  jointInverseSteps=joint_steps,
                                  rustWorkers=getattr(axial,'rust_workers',0),
                                  axialDensityMatrix=adjoint,
                                  axialPanelFraction=axial.panels.fraction if panels else 1.,
                                  axialPanelRelativeBound=axial.panels.loss if panels else 0.,
                                  trialScreenAllowance=axial.panels.allowance if panels else 0.,
                                  trialZFactors=axial.panels.m if panels else None,
                                  trialZMaxRelativeDifference=axial.panels.factorError if panels else 0.,
                                  trialPrimitiveRanges=bool(panels and axial.ranges is not None),
                                  **batch_policy,**({'localBatches':local_grid.stats()} if local_grid is not None else {}),
                                  distributedXC=local_xc,distributedDensity=distributed,
                                  xcWorkers=xc_lanes,
                                  streamedIsotopeFFT=bool(gamma and factored and stream and not distributed),
                                  pairedGridSteps=paired_steps,
                                  mpiPartition='gamma-grid' if grid_comm is not None else ('k-points' if ranks>1 else 'serial'),
                                  translatedGammaAOs=int(translated),
                                  electronicSolver=solver,solverStats=solver_stats,estimatedPeakMiB=math.ceil(required/.8/2**20),
                                  pairMode='sparse' if sparse else 'dense',nuclearPairBlocks=blocks,hermitianFFT=bool(half or compact),
                                  predictions=predictor.calls if predictor else 0,finalPrecision='CPU FP64'),
                inequivalentK=total_k,fftMesh=list(grid),gridOverlapError=float(err),clamped=fixed,deltaGapMeV=diff,physicalConvergence='unresolved',
                warnings=warnings,elapsedSeconds=time.perf_counter()-start,**results)


if __name__=='__main__':
    try:
        job=json.loads(sys.stdin.buffer.read(131073).decode('utf-8-sig'))
        with contextlib.redirect_stdout(sys.stderr):
            answer=calculate(job)
        print(json.dumps(answer,allow_nan=False))
    except Exception as error:
        print(str(error),file=sys.stderr)
        sys.exit(1)
