"""Residual-checked fragment trial spaces for an orthonormal Hermitian problem.

This is an independent, finite-matrix variant of the LCFO idea. It solves
overlapping local problems, keeps independent core amplitudes, then projects
the ORIGINAL operator. No inter-fragment couplings are deleted.
"""
import math
import numpy as np
from scipy import sparse
from scipy.linalg import eigh,ldl


def _check(test,msg):
    if not test:raise ValueError(msg)


def _dense(x):
    return x.toarray() if sparse.issparse(x) else np.asarray(x)


def _inertia(h,pivot,margin):
    """Count eigenvalues below a shift using both 1×1 and 2×2 pivots."""
    a=_dense(h).copy()
    a[np.diag_indices_from(a)]-=pivot
    _,d,_=ldl(a,overwrite_a=True,check_finite=False)
    vals=d.diagonal().real.copy()
    for j in np.flatnonzero(d.diagonal(1)):
        vals[j:j+2]=np.linalg.eigvalsh(d[j:j+2,j:j+2])
    if not np.all(np.isfinite(vals)) or np.min(abs(vals))<=margin:return -1
    return int(np.count_nonzero(vals<0))


def _validate(matrix):
    h=matrix.tocsr() if sparse.issparse(matrix) else np.asarray(matrix)
    _check(h.ndim==2 and h.shape[0]==h.shape[1] and h.shape[0]>1,
           'Expected a square matrix with at least two rows')
    h=h.astype(np.complex128 if np.iscomplexobj(h) else np.float64,copy=False)
    if sparse.issparse(h):
        _check(np.isfinite(h.data).all(),'Nonfinite matrix')
        deviation=np.max(np.abs((h-h.conj().T).data),initial=0.)
    else:
        _check(np.isfinite(h).all(),'Nonfinite matrix')
        deviation=np.max(abs(h-h.conj().T))
    norm=float(np.max(np.asarray(abs(h).sum(axis=1))))
    _check(math.isfinite(norm) and deviation<=1e-13*max(norm,1.),'Expected a finite Hermitian matrix')
    return h,norm


def _local_space(h,occupied,core_size,buffer,extra,check):
    """Restrict local orbitals onto disjoint cores and whiten via SVD."""
    n=h.shape[0]
    cores=[np.arange(i,min(n,i+core_size)) for i in range(0,n,core_size)]
    is_sparse=sparse.issparse(h)
    blocks=[]
    omitted=math.inf
    offnorm=0.
    buffers=0
    for core in cores:
        check()
        # The strongest connections select halo orbitals including across
        # cell boundaries. Sum absolute weights to avoid phase cancellation.
        rows=h[core]
        if is_sparse:
            sums=np.asarray(abs(rows).sum(axis=1)).ravel()
            # Use touched columns only. A length-n histogram per core would
            # make a bounded-degree sparse problem quadratic just to find halos.
            columns,inverse=np.unique(rows.indices,return_inverse=True)
            coupling=np.bincount(inverse,weights=abs(rows.data))
            coupling[(columns>=core[0])&(columns<=core[-1])]=0.
        else:
            sums=np.sum(abs(rows),axis=1)
            coupling=np.sum(abs(rows),axis=0)
            coupling[core]=0.
        neighbors=np.flatnonzero(coupling)
        if len(neighbors)>buffer:
            neighbors=neighbors[np.argsort(-coupling[neighbors],kind='stable')[:buffer]]
        if is_sparse:neighbors=columns[neighbors]
        buffers+=len(neighbors)
        patch=np.concatenate((core,neighbors))
        local=_dense(h[patch][:,patch])
        m=len(core)
        block=local[:m,:m]
        offnorm=max(offnorm,float(np.max(sums-abs(block).sum(axis=1))))
        # Occupations here are a trial-space sizing heuristic only.
        # The actual count and state identity are checked globally below.
        count=min(len(patch),math.ceil(occupied*len(patch)/n)+extra)
        _,v=eigh(local,subset_by_index=(0,count-1),check_finite=False)
        u,s,_=np.linalg.svd(v[:m],full_matrices=True)
        rank=int(np.count_nonzero(s>1e-9))
        blocks.append(u[:,:rank])
        if rank<m:
            omitted=min(omitted,float(np.linalg.eigvalsh(u[:,rank:].conj().T@block@u[:,rank:])[0]))
    b=sparse.block_diag(blocks,format='csr')
    return b,omitted-offnorm,len(cores),buffers


def _verify(h,theta,c,occupied,off_bound,missed,norm,tolerance,budget,rank):
    """Check residual and occupancy separately. Fail closed near a crossing."""
    eps=256*np.finfo(float).eps*max(norm,1.)
    gram=float(np.linalg.norm(c.conj().T@c-np.eye(occupied),'fro'))
    residual=float(np.linalg.norm(h@c-c*theta[None,:occupied],'fro'))
    if not (math.isfinite(residual) and residual<=tolerance and gram<=1e-10):
        return None,'residual'
    top=theta[occupied-1]
    # The unoccupied subspace is the direct sum of all higher Ritz vectors
    # and the orthogonal complement of B. Bound the smallest eigenvalue of
    # this block by the lower eigenvalue of a scalar 2x2 comparison matrix.
    if rank==occupied:
        lower=off_bound
    else:
        virtual=theta[occupied]
        lower=min(virtual,off_bound)-2*missed**2/(
            math.hypot(virtual-off_bound,2*missed)+abs(virtual-off_bound)+np.finfo(float).tiny)
    guard='block-bound'
    if lower<=top+eps:
        # A conservative norm bound need not be tight. For affordable
        # matrices, re-check the claimed gap by counting negative pivots.
        if rank<=occupied or theta[occupied]<=top+4*eps:return None,'gap'
        pivot=.5*(top+theta[occupied])
        if 8*h.shape[0]**2*h.dtype.itemsize>budget:return None,'inertia-budget'
        if _inertia(h,pivot,eps)!=occupied:return None,'occupancy'
        guard='inertia'
        lower=pivot
    separation=float(lower-top-eps)
    if not (math.isfinite(separation) and separation>eps):return None,'gap'
    bound=residual/separation
    if bound>1e-9:return None,'subspace'
    return dict(residual=residual,orthogonality=gram,guard=guard,subspaceBound=bound,
                separation=separation,traceErrorEstimate=residual**2/separation),None


def _density_partition(h,occupied,core_size,buffer,tolerance,norm,check,info):
    """Synchronous divide-and-conquer on each SCF update.

    Each buffered patch sees the full current Hartree, XC and nuclear field.
    Only rows owned by its non-overlapping core contribute to the global
    density. One chemical potential is chosen by the integrated core count.
    """
    from scipy.linalg import qr
    n=h.shape[0]
    patches=[]
    weights=[]
    levels=[]
    for start in range(0,n,core_size):
        check()
        core=np.arange(start,min(start+core_size,n))
        coupling=np.sum(abs(h[core]),axis=0)
        coupling[core]=0.
        neighbors=np.flatnonzero(coupling)
        if len(neighbors)>buffer:
            neighbors=neighbors[np.argsort(-coupling[neighbors],kind='stable')[:buffer]]
        patch=np.r_[core,neighbors]
        info['bufferOrbitals']+=len(neighbors)
        w,v=eigh(h[np.ix_(patch,patch)],check_finite=False)
        patches.append((core,patch,w,v))
        levels.extend(w)
        weights.extend(np.sum(abs(v[:len(core)])**2,axis=0))
    energies=np.asarray(levels)
    order=np.argsort(energies,kind='stable')
    cumulative=np.cumsum(np.asarray(weights)[order])
    # Never split a degenerate multiplet to force an integer electron count.
    eps=256*np.finfo(float).eps*max(norm,1.)
    gaps=np.diff(energies[order])
    boundaries=np.flatnonzero((gaps>eps)&(abs(cumulative[:-1]-occupied)<=1e-8))
    if not len(boundaries):
        return None,'dc-filling'
    index=boundaries[np.argmax(gaps[boundaries])]
    mu=float(energies[order[index]]+.5*gaps[index])
    info.update(chemicalPotential=mu,coreCountError=float(abs(cumulative[index]-occupied)))
    raw=np.zeros_like(h)
    for core,patch,w,v in patches:
        filled=v[:,w<mu]
        raw[np.ix_(core,patch)]=filled[:len(core)]@filled.conj().T
    # Retain interface mismatch as a diagnostic even if the global check
    # fails. Compare the Hermitian density with its occupied projector.
    info['interfaceMismatch']=float(np.linalg.norm(raw-raw.conj().T,'fro'))
    p=.5*(raw+raw.conj().T)
    del raw,patches
    if np.linalg.norm(p@p-p,'fro')>1e-8:
        return None,'dc-idempotency'
    check()
    q,r,_=qr(p,pivoting=True,mode='economic',check_finite=False)
    if np.min(abs(r.diagonal()[:occupied]))<1e-9:
        return None,'dc-rank'
    q=q[:,:occupied]
    if np.linalg.norm(q@q.conj().T-p,'fro')>1e-8:
        return None,'dc-projector'
    info['rank']=occupied
    energy,y=eigh(q.conj().T@h@q,check_finite=False)
    c=q@y
    residual=float(np.linalg.norm(h@c-c*energy,'fro'))
    gram=float(np.linalg.norm(c.conj().T@c-np.eye(occupied),'fro'))
    if not(residual<=tolerance and gram<=1e-10):
        return None,'dc-residual'
    # At exactly zero commutator a *wrong* invariant subspace can still pass.
    # Require a full-space inertia count below a separated common chemical
    # potential, followed by a residual / separation bound.
    separation=mu-energy[-1]-eps
    if not(separation>eps and residual/separation<=1e-9):
        return None,'dc-separation'
    if _inertia(h,mu,eps)!=occupied:
        return None,'dc-occupancy'
    info.update(accepted=True,guard='dc-inertia',orthogonality=gram,residual=residual,
                subspaceBound=float(residual/separation),separation=float(separation))
    return (energy,c,info),None


def solve(matrix,occupied,*,core_size=24,buffer=8,extra=1,tolerance=1e-11,
          memory_mb=1024,check=lambda:None,mode='fragment'):
    """Return (lowest eigenvalues, eigenvectors, diagnostics).

    Input is real symmetric or complex Hermitian in an orthonormal basis.
    Memory estimates cover solver workspace and exclude the caller's input.
    Failure to verify a fragment result triggers a dense reference solve or
    an explicit budget error. The caller must handle a zero occupied gap.
    """
    for x,minimum in ((core_size,1),(buffer,0),(extra,0),(memory_mb,1),(occupied,1)):
        _check(type(x) is int and x>=minimum,'Invalid fragment dimensions, occupied count or memory')
    _check(type(tolerance) in (float,int) and 0<tolerance<=1e-6,'Invalid fragment residual tolerance')
    _check(mode in ('fragment','dc'),'Expected fragment or dc mode')
    h,norm=_validate(matrix)
    n=h.shape[0]
    _check(occupied<n,'Require one or more virtual states')
    budget=memory_mb*1024**2
    word=h.dtype.itemsize
    info=dict(fragments=math.ceil(n/core_size),bufferOrbitals=0,rank=0,accepted=False)
    def fallback(reason):
        check()
        _check(8*n*n*word<=budget,
               f'Fragment check failed ({reason}). Dense reference exceeds memory_mb. No state was accepted.')
        w,v=eigh(_dense(h),subset_by_index=(0,occupied),check_finite=False)
        c=v[:,:occupied]
        residual=float(np.linalg.norm(h@c-c*w[None,:occupied],'fro'))
        gram=float(np.linalg.norm(c.conj().T@c-np.eye(occupied),'fro'))
        _check(math.isfinite(residual) and gram<=1e-9 and
               residual<=max(tolerance,256*np.finfo(float).eps*max(norm,1)*math.sqrt(occupied)),
               'Dense reference failed its numerical check')
        info.update(reason=reason,guard='dense-reference',residual=residual,
                    orthogonality=gram,referenceGap=float(w[occupied]-w[occupied-1]))
        return w[:occupied],c,info
    check()
    if core_size>=n:return fallback('one-core')
    if min(n,core_size+buffer)>=n:return fallback('halo-covers-operator')
    if (8*min(n,core_size+buffer)**2+5*n*min(core_size,n))*word>budget:
        return fallback('local-budget')
    if mode=='dc':
        peak=word*(14*n*n+2*info['fragments']*(core_size+buffer)**2)
        if peak>budget:return fallback('dc-memory')
        try:
            result,reason=_density_partition(_dense(h),occupied,core_size,buffer,tolerance,norm,check,info)
        except np.linalg.LinAlgError:
            return fallback('dc-factorization')
        if result is None:return fallback(reason)
        return result
    b,lower,ncore,halos=_local_space(h,occupied,core_size,buffer,extra,check)
    rank=b.shape[1]
    info.update(rank=rank,fragments=ncore,bufferOrbitals=halos)
    if rank>=n or rank<occupied:return fallback('rank')
    if word*(6*n*rank+6*rank**2)>budget:return fallback('projection-budget')
    check()
    # Sparse basis application keeps the full operator. In particular no
    # multiplication by a dense global change-of-basis matrix is required.
    hb=h@b if sparse.issparse(h) else (b.T@h.T).T
    projected=_dense(b.conj().T@hb)
    theta,y=eigh((projected+projected.conj().T)*.5,check_finite=False)
    c=b@y[:,:occupied]
    missed=float(np.linalg.norm(_dense(hb)-b@projected,'fro')) if rank>occupied else 0.
    verified,reason=_verify(h,theta,c,occupied,lower,missed,norm,tolerance,budget,rank)
    if verified is None:
        del hb,b,c,projected,y
        return fallback(reason)
    info.update(verified,accepted=True)
    return theta[:occupied],c,info

