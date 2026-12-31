"""Ground state of a finite, nearest-neighbor sine-DVR chain via two-site MPS sweeps."""
import os
if __name__ == '__main__':
    for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):
        os.environ[name]='1'

import json
import math
from pathlib import Path
import sys
import time
import numpy as np
from scipy.sparse.linalg import eigsh, LinearOperator

HBAR=.6582119569    # eV fs
MASS=103.64269653   # u -> eV fs² / Å²


def check(ok,msg):
    if not ok:
        raise ValueError(msg)


def num(x,lo,hi,integer=False):
    check(type(x) in ((int,) if integer else (int,float)) and lo<=x<=hi,
          f'Expected {"integer" if integer else "number"} between {lo} and {hi}')
    return x


def prepare(job):
    j=dict(gridPoints=15,extentA=1.,bondDimensions=[1,3,6],sweeps=2,
           toleranceEV=1.e-8,localTolerance=1.e-11,memoryMB=1024,maxSeconds=120)
    check(type(job)==dict and job.get('kind')=='vibrationalMPS' and
          set(job)<=set(j)|{'kind','modes','couplingsEVPerA2'},'Expected vibrationalMPS settings')
    j.update(job)
    modes=j.get('modes')
    check(type(modes)==list and 2<=len(modes)<=100,'Supply 2–100 local coordinates')
    for mode in modes:
        check(type(mode)==dict and set(mode)=={'massU','localEV'},'Use massU and localEV')
        num(mode['massU'],.01,10000)
        c=mode['localEV']
        check(type(c)==list and len(c)==5,'Use five polynomial coefficients, constant first')
        for v in c:
            num(v,-10000,10000)
    couplings=j.get('couplingsEVPerA2')
    check(type(couplings)==list and len(couplings)==len(modes)-1,'Expected one coupling per adjacent pair')
    for v in couplings:
        num(v,-10000,10000)
    for k,lo,hi in [('gridPoints',5,65),('memoryMB',128,16384),('sweeps',1,20),('maxSeconds',1,2**53-1)]:
        num(j[k],lo,hi,True)
    num(j['extentA'],.02,100)
    num(j['toleranceEV'],1.e-12,.1)
    num(j['localTolerance'],1.e-14,1.e-5)
    bonds=j['bondDimensions']
    check(type(bonds)==list and 1<=len(bonds)<=16 and
          all(num(x,1,64,True) for x in bonds) and sorted(set(bonds))==bonds,
          'Use strictly increasing bond dimensions')
    n,d,m=len(modes),j['gridPoints'],bonds[-1]
    memory=8*(100*(m*d)**2+4*n*(d*m*m+d*d+3*m*m))
    check(memory<=j['memoryMB']*1024**2,'Decrease local grid, MPS bond limit or number of coordinates')
    return j


def operators(j):
    d,a=j['gridPoints'],j['extentA']
    idx=np.arange(1,d+1)
    grid=a*(2*idx/(d+1)-1.)
    transform=np.sqrt(2/(d+1))*np.sin(np.pi*np.outer(idx,idx)/(d+1))
    kinetic=(transform*((HBAR*np.pi*idx/(2*a))**2/(2*MASS)))@transform.T
    h=[kinetic/m['massU']+np.diag(np.polynomial.polynomial.polyval(grid,m['localEV'])) for m in j['modes']]
    return grid,h,np.array(j['couplingsEVPerA2'])


def harmonic_limit(j):
    modes=j['modes']
    c=np.array([v['localEV'] for v in modes])
    if np.any(c[:,3:]):
        return None
    t=np.diag(j['couplingsEVPerA2'],1)
    k=t+t.T+np.diag(2*c[:,2])
    mass=np.sqrt(MASS*np.array([v['massU'] for v in modes]))
    squares=np.linalg.eigvalsh(k/np.outer(mass,mass))
    if squares.min()<=0:
        return None
    zpe=float(.5*HBAR*np.sqrt(squares).sum())
    minimum=float(c[:,0].sum()-.5*c[:,1]@np.linalg.solve(k,c[:,1]))
    return dict(zeroPointEV=zpe,minimumEV=minimum,energyEV=minimum+zpe)


def extend(env,local,grid,coupling,left):
    # Sparse MPO channel order is I, boundary coordinate, accumulated H.
    # Identity stays implicit because the preceding MPS block is isometric.
    previous,boundary=env
    k,d=len(previous),len(grid)
    if k==1:
        block=local.copy()
        idx=np.arange(d)
        block[idx,idx]+=previous[0,0]
        if coupling:
            block[idx,idx]+=coupling*(boundary[0,0]*grid)
        return block,grid
    # Fill only the two families of diagonal blocks in final memory order.
    shape=(k,d) if left else (d,k)
    buf=np.zeros(shape+shape)
    x=buf if left else buf.transpose(1,0,3,2)
    a,b=np.arange(k),np.arange(d)
    x[:,b,:,b]=previous
    x[a,:,a,:]+=local
    if coupling:
        x[:,b,:,b]+=coupling*(grid[:,None,None]*boundary)
    return buf.reshape(k*d,k*d),np.tile(grid,k) if left else np.repeat(grid,k)


def project(block,q,iso):
    return iso.T@block@iso,iso.T@(q[:,None]*iso)


def _pair_root(a,b,ql,qr,g,start,matvec,tol,action):
    """Small-space preconditioned Ritz trial, certified in the original basis.

    H >= (A-|g|Q_l²/2) ⊕ (B-|g|Q_r²/2) by completing a square.
    The second eigenvalue of this separable lower bound excludes an
    excited-state solution even when its residual is zero.
    """
    l,r=len(a),len(b)
    aa=a.copy()
    bb=b.copy()
    aa.flat[::l+1]-=(abs(g)*.5)*ql**2
    bb.flat[::r+1]-=(abs(g)*.5)*qr**2
    u=np.linalg.eigvalsh(aa)
    v=np.linalg.eigvalsh(bb)
    beta=min(u[1]+v[0],u[0]+v[1])
    scale=max(1.,abs(u[0]),abs(u[-1]),abs(v[0]),abs(v[-1]),np.max(abs(ql))*np.max(abs(qr))*abs(g))
    margin=64*np.finfo(float).eps*(l+r)*scale
    if (not math.isfinite(beta) or beta<=u[0]+v[0]+margin
            or max(np.max(abs(a-a.T)),np.max(abs(b-b.T)))>margin/(l+r)):
        return None
    # Also limit the error relative to the certified gap for small
    # splittings and large potential offsets. Never relax localTolerance.
    def target(e):
        return min(tol*abs(e),max(1.e-14,16*np.finfo(float).eps*scale),
                   2.e-12*(beta-e-margin))

    def verify(vec):
        vec=vec/np.linalg.norm(vec)
        h=matvec(vec)
        e=vec@h
        res=np.linalg.norm(h-e*vec)
        if e+margin+res<beta and res<=target(e):
            return vec,float(res)
        return None
    u,x=np.linalg.eigh(a)
    v,y=np.linalg.eigh(b)
    if not g:
        return verify((x[:,0,None]*y[:,0]).ravel())
    if np.linalg.norm(start)==0:
        return None
    # The exact separable eigenbasis turns A X + X Bᵀ into one elementwise
    # multiplication. Keep the entire bilinear coupling in every action.
    diag=(u[:,None]+v).ravel()
    z=(x.T@start.reshape(l,r)@y).ravel()
    if abs(z[0])<.5:
        return None
    z/=np.linalg.norm(z)
    qx=x.T@(ql[:,None]*x)
    qy=y.T@(qr[:,None]*y)
    dim=min(22,l*r)
    basis=np.empty((dim,l*r))
    images=np.empty_like(basis)
    small=np.empty((dim,dim))
    for i in range(dim):
        action()
        w=z.reshape(l,r)
        basis[i]=z
        images[i]=diag*z+g*(qx@w@qy).ravel()
        sub=basis[:i+1]
        small[i,:i+1]=small[:i+1,i]=sub@images[i]
        if i:
            levels,vec=np.linalg.eigh(small[:i+1,:i+1])
            e=levels[0]
            c=vec[:,0]
            psi=c@sub
            rhs=c@images[:i+1]-e*psi
        else:
            e=small[0,0]
            psi=z
            rhs=images[0]-e*z
        if e+margin>=beta:
            return None
        if np.linalg.norm(rhs)<=.4*target(e):
            return verify((x@psi.reshape(l,r)@y.T).ravel())
        rhs[0]=0.
        rhs[1:]/=diag[1:]-e
        rhs-=(sub@rhs)@sub
        rhs-=(sub@rhs)@sub
        length=np.linalg.norm(rhs)
        if not length>1.e-20:
            return None
        z=rhs/length
    return None


def solve(j,clock,*,allow_pair=True):
    grid,h,edges=operators(j)
    d,n=len(grid),len(h)
    tensors=[np.linalg.eigh(local)[1][:,0].reshape(1,d,1) for local in h]
    left=[None]*(n+1)
    right=left.copy()
    left[0]=right[n]=(np.zeros((1,1)),np.zeros((1,1)))
    for i in range(n-1,0,-1):
        block,q=extend(right[i+1],h[i],grid,edges[i] if i<n-1 else 0,False)
        right[i]=project(block,q,tensors[i].reshape(-1,1))
    rng=np.random.default_rng(42)
    rows=[]
    calls=largest=trials=accepted=reused=0
    fast=allow_pair and os.environ.get('AETHER_MPS_PAIR','').lower() not in ('0','off','false')
    declined=set()
    cached=None
    def action():
        nonlocal calls
        calls+=1
        clock()
    for cap in j['bondDimensions']:
        for _ in range(j['sweeps']):
            drop=residual=0.
            for forward in (True,False):
                for i in (range(n-1) if forward else range(n-2,-1,-1)):
                    clock()
                    a,ql=extend(left[i],h[i],grid,edges[i-1] if i else 0,True)
                    b,qr=extend(right[i+2],h[i+1],grid,edges[i+1] if i<n-2 else 0,False)
                    interaction=edges[i]*ql[:,None]*qr
                    l,r=interaction.shape
                    largest=max(largest,l*r)

                    def matvec(v):
                        action()
                        x=v.reshape(l,r)
                        return (a@x+x@b.T+interaction*x).ravel()

                    # Only the two-site vector is parameterized. No pair
                    # Hamiltonian or tensor-product Hamiltonian is constructed.
                    start=np.tensordot(tensors[i],tensors[i+1],axes=1).ravel()
                    noise=rng.standard_normal(l*r)
                    tol=j['localTolerance']
                    # Consecutive visits to the same bond can only occur
                    # at sweep reversal. Neither outside environment changed.
                    # Keep the untruncated SVD, then split again for this
                    # direction and cap, even when the cap just increased.
                    if cached is not None and i==cached[0]:
                        _,u,s,vt,res=cached
                        reused+=1
                    else:
                        cached=None
                        root=None
                        if fast and i not in declined and max(l,r)<=200:
                            trials+=1
                            try:
                                root=_pair_root(a,b,ql,qr,edges[i],start,matvec,tol,action)
                            except (np.linalg.LinAlgError,FloatingPointError):
                                root=None
                            if root is None:
                                # Weak separation or a difficult local problem.
                                # Do not pay for failed trials on every sweep.
                                declined.add(i)
                        if root is None:
                            op=LinearOperator((l*r,l*r),dtype=float,matvec=matvec)
                            start+=1e-8*noise
                            eig,vec=eigsh(op,k=1,which='SA',v0=start,tol=tol,ncv=min(24,l*r),maxiter=800)
                            pair=vec[:,0]
                            res=float(np.linalg.norm(matvec(pair)-eig[0]*pair))
                        else:
                            pair,res=root
                            accepted+=1
                        u,s,vt=np.linalg.svd(pair.reshape(l,r),full_matrices=False)
                        if root is not None and i in (0,n-2):
                            cached=(i,u,s,vt,res)
                    residual=max(residual,res)
                    rank=min(cap,len(s))
                    drop=max(drop,float(s[rank:]@s[rank:]))
                    u,vt=u[:,:rank],vt[:rank]
                    s=s[:rank]/np.linalg.norm(s[:rank])
                    if forward:
                        left[i+1]=project(a,ql,u)
                        vt=s[:,None]*vt
                    else:
                        right[i+1]=project(b,qr,vt.T)
                        u=u*s
                    tensors[i]=u.reshape(l//d,d,rank)
                    tensors[i+1]=vt.reshape(rank,d,r//d)
            state=(u@vt).ravel()
            energy=float(state@matvec(state))
            check(math.isfinite(energy) and abs(np.linalg.norm(state)-1)<1e-8,'Invalid normalized state')
            delta=abs(energy-rows[-1]['energyEV']) if rows else None
            rows.append(dict(sweep=len(rows)+1,bond=cap,energyEV=energy,changeEV=delta,
                             maxDiscardedWeight=drop,maxLocalResidualEV=residual))
    # Reverse sweeps leave every site after the first right-canonical.
    rho=np.ones((1,1))
    marginal=[]
    for site in tensors:
        reduced=np.einsum('ij,ixr,jxs->xrs',rho,site,site,optimize=True)
        prob=np.trace(reduced,axis1=1,axis2=2)
        check(abs(prob.sum()-1)<1e-8,'Marginal normalization failure')
        rho=reduced.sum(axis=0)
        marginal.append(dict(probability=prob.tolist(),meanA=float(prob@grid),
                             rmsA=float(np.sqrt(prob@(grid**2))),edgeWeight=float(prob[0]+prob[-1])))
    return rows,grid,marginal,dict(matvecs=calls,largestLocalVector=largest,
        pairTrials=trials,verifiedPairs=accepted,reusedPairs=reused,
        productDimension=str(d**n),mpsElements=sum(t.size for t in tensors))


def calculate(job):
    start=time.perf_counter()
    j=prepare(job)
    def clock():
        check(time.perf_counter()-start<j['maxSeconds'],'Time budget exceeded')
    ref=harmonic_limit(j)
    # An unconfined quadratic chain can have nearly degenerate box-edge
    # states. Stay with the original Lanczos search throughout that job.
    nonlinear=any(m['localEV'][3] or m['localEV'][4] for m in j['modes'])
    rows,grid,marginal,stats=solve(j,clock,allow_pair=bool(ref or nonlinear))
    last=rows[-1]
    if ref:
        ref['differenceEV']=last['energyEV']-ref['energyEV']
    tol=j['toleranceEV']
    converged=(last['changeEV'] is not None and last['changeEV']<tol and
               last['maxLocalResidualEV']<tol and last['maxDiscardedWeight']<1e-9)
    warnings=['Finite sine DVR for a nearest-neighbor chain. Check grid, extent and bond dimensions independently.']
    if not converged:
        warnings.append('Sweep or truncation threshold not reached.')
    if max(site['edgeWeight'] for site in marginal)>1e-5:
        warnings.append('Substantial boundary weight. Increase extentA and refine grid.')
    if ref and abs(ref['differenceEV'])>tol:
        warnings.append('Energy differs from the harmonic continuum beyond the requested sweep tolerance.')
    return dict(kind='vibrationalMPS',format='aether.vibrational-mps.v1',settings=j,
        engine='Aether · sine DVR · two-site MPS',summary=f"{len(marginal)} modes · {last['energyEV']:.9g} eV",
        energyEV=last['energyEV'],converged=converged,convergenceScope='finite-grid sweep diagnostics only',
        physicalConvergence='unresolved',statistics=stats,gridA=grid.tolist(),marginals=marginal,
        sweeps=rows,harmonicReference=ref,warnings=warnings,elapsedSeconds=time.perf_counter()-start,
        table=dict(columns=['Sweep','Bond','Energy (eV)','Max discarded','Local residual (eV)'],
                   rows=[[a[k] for k in ('sweep','bond','energyEV','maxDiscardedWeight','maxLocalResidualEV')] for a in rows]),
        chart=dict(x=[r['sweep'] for r in rows],xLabel='Sweep',yLabel='Energy (eV)',
                   series=[dict(label='Ground state',values=[r['energyEV'] for r in rows])]))


if __name__=='__main__':
    try:
        check(len(sys.argv)<=2,'Use vibrational_mps.py [input.json]')
        raw=Path(sys.argv[1]).read_bytes() if len(sys.argv)==2 else sys.stdin.buffer.read(2000001)
        check(len(raw)<=2000000,'Input exceeds 2 MB')
        print(json.dumps(calculate(json.loads(raw.decode('utf-8-sig'))),allow_nan=False))
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)
