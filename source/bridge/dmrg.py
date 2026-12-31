"""Finite open-boundary two-site DMRG with explicitly conserved particle numbers."""
import os
if __name__=='__main__':
    for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
        os.environ[key]='1'

import sys
import json
import math
import hashlib
import time
import itertools
import contextlib
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
from scipy import sparse


def check(ok,msg):
    if not ok:raise ValueError(msg)


def integer(x,a,b):
    check(type(x)==int and a<=x<=b,f'Expected an integer in [{a}, {b}]')
    return x


def scalar(x,a,b):
    check(type(x) in (float,int) and a<=x<=b,f'Expected a number in [{a}, {b}]')
    return float(x)


def matrix(x,shape):
    a=np.asarray(x)
    check(a.shape==shape and a.dtype.kind in 'fiu' and np.all(abs(a.astype(float))<1e6),'Check integral tensor shape and units')
    return a.astype(float)


def fermions():
    # Site order |0>, |alpha>, |beta>, |alpha beta>.
    a=np.zeros((4,4));b=a.copy()
    a[0,1]=a[2,3]=b[0,2]=1.
    b[1,3]=-1.
    return a,b,np.diag([1.,-1.,-1.,1.])


def chain(n,spin,coupling,repulsion):
    if spin:
        plus=np.array([[0.,0.],[1.,0.]])
        z=np.diag([-.5,.5])
        pairs=[(coupling*plus/2,plus.T),(coupling*plus.T/2,plus),(coupling*z,z)]
        local=np.zeros((2,2))
    else:
        a,b,z=fermions()
        local=repulsion*np.diag([0.,0.,0.,1.])
        pairs=[]
        for c in (a,b):
            pairs.extend([(-coupling*c.T@z,c),(-coupling*z@c,c.T)])
    size=len(pairs)+2
    w=np.zeros((size,size,len(local),len(local)))
    w[0,0]=w[-1,-1]=np.eye(len(local))
    w[0,-1]=local
    for i,(l,r) in enumerate(pairs,1):
        w[0,i]=l;w[i,-1]=r
    return [w[:1]]+[w]*(n-2)+[w[:,-1:]]


def electronic_mpo(h,eri,clock,room):
    """Compress real Jordan–Wigner strings by successive operator SVDs."""
    n=len(h);a,b,z=fermions()
    op={}
    eye=np.tile(np.eye(4),(n,1,1))
    for k in range(n):
        for spin,c in enumerate((a,b)):
            s=eye.copy()
            s[:k]=z;s[k]=c
            op[k,spin]=s
    matrices=[];symbols={};terms={}
    def add(factor,s):
        if not factor:return
        key=[]
        for m in s:
            nz=np.flatnonzero(m)
            if not len(nz):return
            sign=m.flat[nz[0]]
            token=(m*sign).astype(np.int8).tobytes()
            if token not in symbols:
                symbols[token]=len(matrices);matrices.append(m*sign)
            factor*=sign
            key.append(symbols[token])
        t=tuple(key)
        terms[t]=terms.get(t,0.)+factor
    for i,j in itertools.product(range(n),repeat=2):
        for s in range(2):
            pair=op[i,s].swapaxes(-1,-2)@op[j,s]
            add(h[i,j],pair)
            for k,l in itertools.product(range(n),repeat=2):
                v=.5*eri[i,j,k,l]
                if not v:continue
                for t in range(2):
                    add(v,op[i,s].swapaxes(-1,-2)@op[k,t].swapaxes(-1,-2)@op[l,t]@op[j,s])
        clock()
    terms={k:np.array([v]) for k,v in terms.items() if v}
    check(terms,'Hamiltonian contains only zero terms')
    left=1;out=[]
    for site in range(n):
        clock()
        tails={tail:i for i,tail in enumerate(sorted(set(k[1:] for k in terms)))}
        room(8*left*16*(5*len(tails)+len(terms)))
        block=np.zeros((left,4,4,len(tails)))
        for k,v in terms.items():
            block[:,:,:,tails[k[1:]]]+=v[:,None,None]*matrices[k[0]]
        if site==n-1:
            out.append(block.transpose(0,3,1,2).copy())
            break
        u,s,v=np.linalg.svd(block.reshape(left*16,-1),full_matrices=False)
        rank=max(1,int(sum(s>s[0]*2e-14)))
        out.append(u[:,:rank].reshape(left,4,4,rank).transpose(0,3,1,2).copy())
        terms={k:s[:rank]*v[:rank,i] for k,i in tails.items()}
        left=rank
    return out


def environment(env,a,w,left):
    if not left:
        a=a.transpose(2,1,0);w=w.transpose(1,0,2,3)
    # Explicit binary contractions keep the working set cubic in bond size.
    x=np.tensordot(env,a,axes=(2,0))                    # a,w,t,d
    x=np.tensordot(w,x,axes=((0,3),(1,2)))              # v,s,a,d
    return np.tensordot(a,x,axes=((0,1),(2,1)))         # c,v,d


def pair_solution(left,right,w1,w2,theta,valid,clock,room,tol):
    size=len(valid)
    d=w1.shape[-1]
    l=left.shape[0]*d;r=right.shape[0]*d;width=w1.shape[1]
    room(8*(width*(l*l+r*r+3*l*r)+size*64))
    # Boundary contractions cached throughout the local Lanczos solve.
    a=np.tensordot(left,w1,axes=(1,0)).transpose(2,0,3,1,4).reshape(width,l,l)
    b=np.tensordot(w2,right,axes=(1,1)).transpose(0,1,3,2,4).reshape(width,r,r)
    def action(v):
        clock()
        x=np.zeros(l*r)
        x[valid]=v
        y=np.sum((a@x.reshape(l,r))@b.transpose(0,2,1),axis=0)
        return y.ravel()[valid]
    if size<=64:
        i,j=np.divmod(valid,r)
        mat=(a[:,i[:,None],i]*b[:,j[:,None],j]).sum(axis=0)
        vals,u=np.linalg.eigh((mat+mat.T)*.5)
        v=u[:,0]
    else:
        op=LinearOperator((size,size),dtype=float,matvec=action)
        seed=theta.ravel()[valid]+1.e-7*np.random.default_rng(42).standard_normal(size)
        vals,u=eigsh(op,k=1,which='SA',v0=seed,tol=tol,ncv=min(24,size),maxiter=500)
        v=u[:,0]
    err=float(np.linalg.norm(action(v)-vals[0]*v))
    x=np.zeros(l*r)
    x[valid]=v
    return x.reshape(l,r),err


def truncate(x,rowq,colq,bond):
    factors=[];singular=[]
    for charge in np.intersect1d(rowq,colq):
        i=np.flatnonzero(rowq==charge)
        j=np.flatnonzero(colq==charge)
        u,s,v=np.linalg.svd(x[np.ix_(i,j)],full_matrices=False)
        idx=len(factors)
        factors.append((i,j,charge,u,v))
        singular.extend((value,idx,k) for k,value in enumerate(s))
    singular.sort(reverse=True)
    keep=singular[:bond]
    discarded=float(sum(t[0]**2 for t in singular[bond:]))
    a=np.zeros((x.shape[0],len(keep)));b=np.zeros((len(keep),x.shape[1]))
    q=[];sv=[]
    for n,(value,idx,k) in enumerate(keep):
        i,j,charge,u,v=factors[idx]
        q.append(charge);sv.append(value)
        a[i,n]=u[:,k];b[n,j]=v[k]
    sv=np.array(sv)/np.linalg.norm(sv)
    return a,sv,b,np.array(q),discarded


def optimize(w,charges,initial,offset,j,clock,room,sites=None,audit=None):
    n=len(w);d=len(charges)
    a=[np.eye(d)[p].reshape(1,d,1) for p in initial]
    q=[np.array([0])]
    for p in initial:q.append(q[-1]+charges[p])
    previous=None
    first=0
    if audit and 'initialMPS' in j:
        a,q=audit.restore(j['initialMPS'],w,charges)
        first=audit.saved['sweep']
        previous=audit.saved['energyHa']
    L=[None]*(n+1);R=L.copy()
    L[0]=R[n]=np.ones((1,1,1))
    for k in range(n-1,0,-1):R[k]=environment(R[k+1],a[k],w[k],False)
    rows=[]
    for cap in j['bondDimensions']:
        for _ in range(j['sweeps']):
            loss=residual=entropy=0.
            for forward in (True,False):
                for i in (range(n-1) if forward else range(n-2,-1,-1)):
                    clock()
                    rowq=(q[i][:,None]+charges[None,:]).ravel()
                    colq=(q[i+2][None,:]-charges[:,None]).ravel()
                    valid=np.flatnonzero(rowq[:,None]==colq[None,:])
                    td=np.tensordot(a[i],a[i+1],axes=1)
                    x,err=pair_solution(L[i],R[i+2],w[i],w[i+1],td,valid,clock,room,j['localTolerance'])
                    u,s,v,q[i+1],drop=truncate(x,rowq,colq,cap)
                    loss=max(loss,drop);residual=max(residual,err)
                    entropy=max(entropy,float(-np.sum(s*s*np.log(np.maximum(s*s,1.e-300)))))
                    if forward:v=s[:,None]*v
                    else:u=u*s
                    a[i]=u.reshape(len(q[i]),d,len(s))
                    a[i+1]=v.reshape(len(s),d,len(q[i+2]))
                    if forward:L[i+1]=environment(L[i],a[i],w[i],True)
                    else:R[i+1]=environment(R[i+2],a[i+1],w[i+1],False)
            energy=float(environment(R[1],a[0],w[0],False).item()+offset)
            norm=float(np.linalg.norm(a[0]))
            check(math.isfinite(energy) and abs(norm-1)<1e-8,'Invalid final canonical state')
            diff=abs(previous-energy) if previous is not None else None
            previous=energy
            rows.append(dict(sweep=first+len(rows)+1,bondLimit=cap,bondUsed=max(map(len,q)),
                             energyHa=energy,changeHa=diff,maxDiscardedWeight=loss,maxLocalResidualHa=residual,
                             peakEntropyNats=entropy,centerNorm=norm))
            if audit:
                clock()
                rows[-1].update(audit.record(a,q,energy,rows[-1]['sweep']))
    if sites is not None:sites.extend(a)
    return rows


def heisenberg_reference(n,up,coupling):
    states=[sum(1<<s for s in sites) for sites in itertools.combinations(range(n),up)]
    index={s:i for i,s in enumerate(states)}
    rows=[];cols=[];vals=[]
    for i,state in enumerate(states):
        diag=0.
        for k in range(n-1):
            aligned=((state>>k)^(state>>(k+1)))&1==0
            diag+=.25 if aligned else -.25
            if not aligned:
                rows.append(i);cols.append(index[state^(3<<k)]);vals.append(.5)
        rows.append(i);cols.append(i);vals.append(diag)
    h=sparse.csr_matrix((vals,(rows,cols)),shape=(len(states),)*2)*coupling
    start=np.random.default_rng(42).standard_normal(len(states))
    return float(eigsh(h,which='SA',k=1,tol=1.e-12,v0=start,return_eigenvectors=False)[0])


def mps_vector(sites,pair):
    """Expand a small spin-sector MPS into PySCF's alpha-then-beta order."""
    from pyscf.fci import cistring
    n=len(sites)
    alpha,beta=[cistring.make_strings(range(n),ne) for ne in pair]
    vector=np.empty((len(alpha),len(beta)))
    for i,up in enumerate(map(int,alpha)):
        for j,dn in enumerate(map(int,beta)):
            value=np.ones(1)
            swaps=0
            for k,site in enumerate(sites):
                a,b=(up>>k)&1,(dn>>k)&1
                value=value@site[:,a+2*b,:]
                if b:swaps+=(up>>(k+1)).bit_count()
            vector[i,j]=(-1)**swaps*value.item()
    check(abs(np.linalg.norm(vector)-1)<1.e-8,'Invalid MPS projection')
    return vector


def _mps_digest(*arrays):
    """Canonical numerical encodings, independent of platform endianness."""
    digest=hashlib.sha256()
    for x in arrays:
        a=np.ascontiguousarray(x,dtype='<f8')
        digest.update(str(a.shape).encode('ascii'))
        digest.update(a.tobytes())
    return digest.hexdigest()


class _MPSAudit:
    """Validate a full reverse-sweep boundary, never serialized environments."""
    schema='aether.dmrg.integrals.right.v1'

    def __init__(self,h,eri,pair,offset):
        from pyscf import fci
        self.n=len(h)
        self.pair=pair
        self.offset=offset
        self.key=_mps_digest(h,eri,pair,offset)
        self.eff=fci.direct_spin1.absorb_h1e(h,eri,self.n,pair,.5)
        self.previous=None
        self.saved=None

    def record(self,a,q,energy,sweep):
        from pyscf import fci
        ci=mps_vector(a,self.pair)
        norm=float(np.linalg.norm(ci))
        ci=ci/norm
        hc=fci.direct_spin1.contract_2e(self.eff,ci,self.n,self.pair)
        e=float(np.vdot(ci,hc))
        residual=float(np.linalg.norm(hc-e*ci))
        sc=fci.spin_op.contract_ss(ci,self.n,self.pair)
        ss=float(np.vdot(ci,sc))
        sr=float(np.linalg.norm(sc-ss*ci))
        reconstructed=e+self.offset
        check(abs(reconstructed-energy)<=max(1e-9,8*math.ulp(energy)),
              'Reconstructed MPS energy differs from the MPO expectation')
        check(math.isfinite(residual) and math.isfinite(sr),'Non-finite MPS diagnostics')
        overlap=None if self.previous is None else abs(float(np.vdot(self.previous,ci)))
        self.previous=ci
        state=dict(stateNorm=norm,reconstructedEnergyHa=reconstructed,residualHa=residual,
                   spinSquared=ss,spinResidual=sr,stateSha256=_mps_digest(*q,*a))
        # Keep only the last boundary. Convert the tensors to JSON once at return.
        self.saved=dict(format=self.schema,hamiltonianSha256=self.key,sweep=sweep,
                        nAlpha=self.pair[0],nBeta=self.pair[1],coreEnergyHa=self.offset,
                        energyHa=energy,**state)
        self.saved['checkpointSha256']=hashlib.sha256(
            (self.key+state['stateSha256']+str(sweep)).encode('ascii')).hexdigest()
        self.a,self.q=a,q
        return dict(state,previousOverlapAbs=overlap)

    def export(self):
        return dict(self.saved,sites=[x.tolist() for x in self.a],
                    bondCharges=[x.tolist() for x in self.q])

    def restore(self,s,w,charges):
        n=self.n
        check(type(s)==dict and s.get('format')==self.schema,'Expected an integral MPS checkpoint')
        check(s.get('hamiltonianSha256')==self.key and s.get('coreEnergyHa')==self.offset and
              (s.get('nAlpha'),s.get('nBeta'))==self.pair,'Checkpoint Hamiltonian or spin sector mismatch')
        step=integer(s.get('sweep'),1,2**53-161)
        labels,blocks=s.get('bondCharges'),s.get('sites')
        check(type(blocks)==list and len(blocks)==n and type(labels)==list and len(labels)==n+1,
              'Incomplete checkpoint chain')
        q=[]
        for i,x in enumerate(labels):
            check(type(x)==list and 1<=len(x)<=min(128,4**min(i,n-i)) and
                  all(type(t)==int and 0<=t<=(n+1)**2-1 for t in x),'Invalid bond dimensions or charges')
            qi=np.array(x,dtype=np.int64)
            for number,total in zip(np.divmod(qi,n+1),self.pair):
                check(np.all((number<=min(i,total))&(number>=max(0,total+i-n))),
                      'Incompatible MPS particle numbers')
            q.append(qi)
        a=[]
        for k,block in enumerate(blocks):
            l,r=len(q[k]),len(q[k+1])
            check(type(block)==list and len(block)==l and
                  all(type(p)==list and len(p)==4 and all(type(row)==list and len(row)==r and
                      all(type(v) in (int,float) and -1.00000001<=v<=1.00000001 for v in row)
                      for row in p) for p in block),'Invalid MPS tensor shape or value')
            x=np.asarray(block,dtype=float).copy()
            valid=(q[k][:,None,None]+charges[None,:,None]==q[k+1][None,None,:])
            check(not np.any(x[~valid]),'MPS violates particle conservation')
            v=x.reshape(l,-1)
            check(np.max(abs(v@v.T-np.eye(l)))<=1e-10,'MPS is not right canonical at a sweep boundary')
            a.append(x)
        check(s.get('stateSha256')==_mps_digest(*q,*a),'Checkpoint tensor checksum mismatch')
        env=np.ones((1,1,1))
        for site,op in zip(reversed(a),reversed(w)):
            env=environment(env,site,op,False)
        energy=float(env.item()+self.offset)
        self.record(a,q,energy,step)
        check(s.get('checkpointSha256')==self.saved['checkpointSha256'],'Checkpoint boundary mismatch')
        for key in ('energyHa','stateNorm','reconstructedEnergyHa','residualHa','spinSquared','spinResidual'):
            value=s.get(key)
            check(type(value) in (float,int) and
                  abs(value-self.saved[key])<=max(1e-10,8*math.ulp(self.saved[key])),
                  'Checkpoint diagnostic mismatch: '+key)
        return a,q


def relaxed(mf,n,ne,j,clock,room):
    """Finite MPS solver inside PySCF orbital optimization. Small CAS only."""
    from pyscf import mcscf,ao2mo,fci
    check(n<=6 and mf.mol.nao<=48,'Orbital relaxation supports up to 6 active orbitals and 48 AOs')
    room(8*(16*n**8+4*mf.mol.nao**4))
    records=[]
    pair=(ne//2,ne//2)
    tol=j['toleranceHa']
    class MatrixProduct(fci.direct_spin1.FCISolver):
        def kernel(self,h1e,eri,norb,nelec,ci0=None,ecore=0,**kw):
            clock()
            check(norb==n and tuple(nelec)==pair,'Spin sector changed')
            h2=ao2mo.restore(1,eri,n)
            w=electronic_mpo(h1e,h2,clock,room)
            room(sum(t.nbytes for t in w)+8*(n+1)*max(j['bondDimensions'])**2*(2*max(t.shape[0] for t in w)+4))
            sites=[]
            rows=optimize(w,np.array([0,n+1,1,n+2]),occupied(n,pair),ecore,j,clock,room,sites)
            ci=mps_vector(sites,pair)
            energy=rows[-1]['energyHa']
            h2eff=self.absorb_h1e(h1e,eri,n,pair,.5)
            residual=self.contract_2e(h2eff,ci,n,pair)-(energy-ecore)*ci
            norm=float(np.linalg.norm(residual))
            check(abs(float(np.vdot(ci,residual)))<1.e-8,'MPS sign convention failed')
            check(norm<=max(tol,1.e-8) and rows[-1]['maxDiscardedWeight']<=j['discardedTolerance'],
                  'Increase DMRG sweeps or bond dimension for orbital relaxation')
            self.converged=True
            records.append(dict(energyHa=energy,residualHa=norm,steps=len(rows)))
            return energy,ci
    mc=mcscf.CASSCF(mf,n,ne)
    mc.fcisolver=MatrixProduct(mf.mol)
    mc.conv_tol=min(1.e-9,tol)
    mc.conv_tol_grad=1.e-6
    mc.max_cycle_macro=40
    mc.callback=lambda _:clock()
    mc.kernel()
    check(mc.converged and records,'DMRG orbital optimization did not converge')
    clock()
    info=dict(dmrgScfEnergyHa=float(mc.e_tot),solverCalls=records,orbitalMethod=j['orbitalMethod'])
    if j['orbitalMethod']=='DMRG-SCF+NEVPT2':
        from pyscf import mrpt
        corr=float(mrpt.NEVPT(mc).kernel())
        check(math.isfinite(corr),'Invalid NEVPT2 correction')
        info.update(nevpt2CorrectionHa=corr,nevpt2EnergyHa=float(mc.e_tot)+corr)
    return mc,info


def molecule(j,clock,room):
    from pyscf import gto,scf,mcscf,ao2mo
    atoms=j['atoms']
    check(type(atoms)==list and 1<=len(atoms)<=24,'Use 1–24 atoms')
    basis=j['basis']
    check(basis in ('sto-3g','3-21g','6-31g','cc-pvdz','def2-svp'),'Choose a supported small molecular basis')
    geometry=[]
    for atom in atoms:
        check(set(atom)=={'el','x','y','z'} and type(atom['el'])==str and atom['el'].isalpha() and
              len(atom['el'])<=2,'Use element symbols and Cartesian coordinates')
        geometry.append((atom['el'],[scalar(atom[k],-1.e3,1.e3) for k in 'xyz']))
    mol=gto.M(atom=geometry,basis=basis,unit='Angstrom',charge=integer(j.get('charge',0),-20,20),
              spin=0,max_memory=j['memoryMB'],verbose=0)
    n=integer(j['activeOrbitals'],2,8)
    ne=integer(j['activeElectrons'],2,2*n-2)
    core=(mol.nelectron-ne)//2
    check(ne%2==0 and core>=0 and core+n<=mol.nao<=100,'Check closed-shell active space or reduce AO count')
    room(8*mol.nao**4)
    mf=scf.RHF(mol)
    mf.chkfile=None  # The molecular DMRG driver passes this reference directly to CAS.
    mf.conv_tol=1.e-11;mf.max_cycle=80;mf.callback=lambda _:clock()
    mf.kernel()
    check(mf.converged,'RHF did not converge')
    clock()
    if j.get('orbitalMethod','RHF')=='RHF':
        cas,extra=mcscf.CASCI(mf,n,ne),{}
    else:
        check(j['orbitalMethod'] in ('DMRG-SCF','DMRG-SCF+NEVPT2'),'Unknown orbitalMethod')
        cas,extra=relaxed(mf,n,ne,j,clock,room)
    h,offset=cas.get_h1eff()
    eri=ao2mo.restore(1,cas.get_h2eff(),n)
    return h,eri,float(offset),(ne//2,ne//2),dict(rhfEnergyHa=float(mf.e_tot),frozenOrbitals=core,
            activeMOIndices=list(range(core+1,core+n+1)),basis=basis,**extra)


def occupied(n,pair,stagger=False):
    a,b=pair
    if not stagger:return [int(i<a)+2*int(i<b) for i in range(n)]
    first=set((list(range(0,n,2))+list(range(1,n,2)))[:a])
    second=set((list(range(1,n,2))+list(range(0,n,2)))[:b])
    return [int(i in first)+2*int(i in second) for i in range(n)]


def solve(j,clock,room):
    model=j['model'];info={};offset=0.;reference=None
    spin=model=='heisenberg'
    if model=='molecule':
        h,eri,offset,pair,info=molecule(j,clock,room)
        n=len(h)
    elif model=='integrals':
        n=integer(len(j['h1']),2,8)
        h=matrix(j['h1'],(n,n));eri=matrix(j['eri'],(n,n,n,n))
        check(abs(h-h.T).max()<1.e-9 and all(abs(eri-z).max()<1.e-9 for z in
              [eri.swapaxes(0,1),eri.swapaxes(2,3),eri.transpose(2,3,0,1)]),'Real chemists’ integrals must be symmetric')
        offset=scalar(j.get('coreEnergyHa',0),-1.e7,1.e7)
    else:
        n=integer(j['sites'],2,128 if spin else 64)
    if spin:
        up=integer(j.get('up',n//2),1,n-1)
        alpha=set((list(range(1,n,2))+list(range(0,n,2)))[:up])
        initial=[int(i in alpha) for i in range(n)]
        charges=np.array([0,1]);dimension=math.comb(n,up)
        coupling=scalar(j.get('exchange',1.),-1.e4,1.e4)
        check(abs(coupling)>1.e-10,'Nonzero exchange required')
        w=chain(n,True,coupling,None)
        info['up']=up
    else:
        if model!='molecule':
            electrons=integer(j.get('electrons',n if model=='hubbard' else None),1,2*n-1)
            ms=integer(j.get('twiceSz',electrons%2),-n,n)
            check((electrons+ms)%2==0,'Incompatible electron and spin counts')
            pair=((electrons+ms)//2,(electrons-ms)//2)
            check(min(pair)>=0 and max(pair)<=n,'Invalid spin sector')
        charges=np.array([0,n+1,1,n+2])
        initial=occupied(n,pair,model=='hubbard')
        dimension=math.comb(n,pair[0])*math.comb(n,pair[1])
        if j.get('checkpoint'):
            check(dimension<=2500,'Checkpoint verification requires a sector of at most 2500 determinants')
        info.update(nAlpha=pair[0],nBeta=pair[1],coreEnergyHa=offset)
        if model=='hubbard':
            hop=scalar(j.get('hopping',1.),1.e-9,1.e4);u=scalar(j.get('repulsion',4.),-1.e4,1.e4)
            w=chain(n,False,hop,u)
        else:
            w=electronic_mpo(h,eri,clock,room)
    space=sum(t.nbytes for t in w)
    maxw=max(max(t.shape[:2]) for t in w)
    audit=None
    bond=max(j['bondDimensions'])
    if j.get('checkpoint'):
        # Include charge-labelled tensors, the small-sector verification and JSON output.
        if 'initialMPS' in j:
            labels=j['initialMPS'].get('bondCharges')
            check(type(labels)==list and len(labels)==n+1 and all(type(x)==list for x in labels),
                  'Invalid checkpoint bond charges')
            bond=max(bond,max(map(len,labels)))
        room(space+8*(n+1)*bond**2*(2*maxw+32)+8*dimension*(n**2+16))
        audit=_MPSAudit(h,eri,pair,offset)
    room(space+8*(n+1)*bond**2*(2*maxw+4))
    info.update(sites=n,sectorDimension=dimension,maxOperatorBond=maxw,localDimension=len(charges))
    rows=optimize(w,charges,initial,offset,j,clock,room,audit=audit)
    if audit:info['checkpoint']=audit.export()
    clock()
    if j['exactCheck']:
        if spin and dimension<=16000:
            reference=heisenberg_reference(n,up,coupling)
            info['referenceMethod']='Sparse spin-sector exact diagonalization'
        elif not spin and n<=8 and dimension<=2500:
            from pyscf import fci
            if model=='hubbard':
                h=np.diag(np.full(n-1,-hop),1);h+=h.T
                eri=np.zeros((n,)*4)
                for k in range(n):eri[k,k,k,k]=u
            solver=fci.direct_spin1.FCISolver()
            solver.verbose=0;solver.conv_tol=1e-12;solver.pspace_size=dimension
            solver.max_memory=j['memoryMB']
            e,_=solver.kernel(h,eri,n,pair,ecore=offset)
            check(solver.converged,'Independent FCI comparison did not converge')
            reference=float(e)
            info['referenceMethod']='PySCF direct_spin1 FCI'
    clock()
    return rows,reference,info


def calculate(job):
    start=time.perf_counter()
    defaults=dict(cores=1,memoryMB=1024,maxSeconds=180,sweeps=2,bondDimensions=[4,8,16,32],
                  toleranceHa=1.e-8,localTolerance=1.e-11,discardedTolerance=1.e-9,exactCheck=True)
    fields=dict(molecule='atoms charge basis activeOrbitals activeElectrons orbitalMethod',
                integrals='h1 eri electrons twiceSz coreEnergyHa checkpoint initialMPS',hubbard='sites hopping repulsion electrons twiceSz',
                heisenberg='sites exchange up')
    check(type(job)==dict and job.get('kind')=='dmrg' and job.get('model') in fields,'Select a dmrg model')
    model=job['model']
    check(set(job)<=set(defaults)|{'kind','model'}|set(fields[model].split()),'Unexpected input key')
    j={**defaults,**job}
    check(type(j.get('checkpoint',False))==bool,'checkpoint must be boolean')
    if 'initialMPS' in j:
        check(type(j['initialMPS'])==dict,'Expected an integral MPS checkpoint')
        j['checkpoint']=True
    integer(j['cores'],1,16);integer(j['memoryMB'],256,8192);integer(j['maxSeconds'],1,2**53-1)
    integer(j['sweeps'],1,16)
    scalar(j['toleranceHa'],1.e-12,1.e-2);scalar(j['localTolerance'],1.e-13,1.e-6)
    scalar(j['discardedTolerance'],1.e-14,.1)
    dims=j['bondDimensions']
    check(type(dims)==list and 1<=len(dims)<=10 and all(integer(x,1,128) for x in dims)
          and dims==sorted(set(dims)) and type(j['exactCheck'])==bool,'Use increasing integer bond limits and a boolean exactCheck')
    def room(estimate):
        check(estimate<=.65*j['memoryMB']*2**20,'Reduce bond dimension, active space or increase memoryMB')
    def clock():
        if time.perf_counter()-start>j['maxSeconds']:raise TimeoutError('DMRG time budget exceeded')
    threads=contextlib.nullcontext()
    if model=='molecule' or (model!='heisenberg' and j['exactCheck']) or j.get('checkpoint'):
        from pyscf import lib
        threads=lib.with_omp_threads(j['cores'])
    with threads:
        rows,exact,info=solve(j,clock,room)
    last=rows[-1];energy=last['energyHa']
    error=None if exact is None else energy-exact
    converged=(last['changeHa'] is not None and last['changeHa']<=j['toleranceHa'] and
               last['maxDiscardedWeight']<=j['discardedTolerance'] and
               last['maxLocalResidualHa']<=max(j['toleranceHa'],1e-9) and
               (error is None or abs(error)<=j['toleranceHa']))
    warnings=['Finite two-site DMRG. Convergence applies to this Hamiltonian and spin projection only. Confirm orbital order, bond schedule and sector.']
    state={}
    if j.get('checkpoint'):
        converged=converged and last['residualHa']<=j['toleranceHa']
        ss=last['spinSquared']
        s2=round(math.sqrt(max(0,1+4*ss))-1)
        resolved=converged and last['spinResidual']<=1e-8 and abs(ss-s2*(s2+2)/4.)<=1e-8
        state=dict(checkpoint=info.pop('checkpoint'),spinResolved=resolved,totalSpin=s2/2 if resolved else None,
                   spinSquared=ss,residualHa=last['residualHa'])
        if not resolved:warnings.append('Total spin unresolved. Inspect spinSquared, spinResidual and convergence.')
    if exact is None:warnings.append('No independent exact diagonalization. A local energy plateau can miss a lower state.')
    if 'orbitalMethod' in info:
        check(abs(info['dmrgScfEnergyHa']-energy)<max(1.e-7,j['toleranceHa']),'Final orbital verification mismatch')
        warnings.append('Small-CAS DMRG-SCF. MPS expanded for PySCF density matrices. Sweeps and FCI checks use the final active orbitals. Total with strongly contracted NEVPT2 is separate.')
    elif model=='molecule':warnings.append('Fixed canonical RHF active orbitals, no orbital optimization or dynamic correlation outside the active space.')
    if model in ('hubbard','heisenberg'):warnings.append('Open chain. Model couplings use hartree as the energy unit.')
    if not converged:warnings.append('Convergence checks incomplete or failed. Inspect discarded weights, residuals and any reference discrepancy.')
    return dict(kind='dmrg',format='aether.dmrg.v1',settings=j,summary=f'Two-site DMRG · {energy:.10f} Ha',
                engine='Aether · two-site finite DMRG',converged=converged,energyHa=energy,exactEnergyHa=exact,
                errorHa=error,sweeps=rows,bondDimensions=dims,details=info,warnings=warnings,
                chart=dict(xLabel='Full sweep',yLabel='Energy (Ha)',x=[r['sweep'] for r in rows],
                    series=[dict(label='DMRG',values=[r['energyHa'] for r in rows])]),
                table=dict(columns=['Sweep','Limit','Used','E (Ha)','Discarded','Residual (Ha)'],
                    rows=[[r[k] for k in ('sweep','bondLimit','bondUsed','energyHa','maxDiscardedWeight','maxLocalResidualHa')] for r in rows]),
                elapsedSeconds=time.perf_counter()-start,**state)


if __name__=='__main__':
    try:
        raw=sys.stdin.buffer.read(8388609)
        check(len(raw)<=8388608,'Input exceeds 8 MiB')
        with contextlib.redirect_stdout(sys.stderr):
            result=calculate(json.loads(raw.decode('utf-8-sig')))
        print(json.dumps(result,allow_nan=False))
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)
