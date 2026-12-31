"""Periodic Gaussian orbitals on a real-space mesh by reciprocal lattice summation."""
import math
import numpy as np
from scipy import fft


def _image_box(cell,kpts,grid,mb):
    if cell.cart or cell.dimension!=3 or not cell.nbas:return None
    if max(cell.bas_angular(i) for i in range(cell.nbas))>3:return None
    peak=max(max(cell.bas_exp(i)) for i in range(cell.nbas))
    radius=math.sqrt(4*peak*48)
    b=cell.reciprocal_vectors()
    lim=radius+np.max(np.linalg.norm(kpts,axis=1))+1e-10
    bounds=np.ceil(lim*np.linalg.norm(cell.lattice_vectors(),axis=1)/(2*np.pi)).astype(int)
    ng=int(np.prod(grid))
    box=math.prod(int(2*n+1) for n in bounds)
    if box>min(4500000,mb*1024**2/145) or radius**3*cell.vol/(6*np.pi**2)*16*cell.nao_nr()>mb*1024**2*.34:
        return None
    return radius,b,lim,bounds,ng,box


def gamma_half_grid(cell,kpts,grid,mb,max_vectors):
    """Build the wrapped real FFT selection directly for an odd Gamma mesh.

    Each integer triple in the first half of the centred image box has
    exactly one opposite in reverse order, except the origin. Decide which
    images enter each FFT bin before expanding either set of vectors.
    """
    if (np.shape(kpts)!=(1,3) or np.any(kpts) or len(grid)!=3
            or any(n<=0 or n%2==0 for n in grid) or max_vectors<1):
        return None
    spec=_image_box(cell,kpts,grid,mb)
    if spec is None:return None
    radius,b,lim,bounds,ng,box=spec
    if box<4096 or not np.isfinite(b).all():return None
    axes=[np.arange(-n,n+1) for n in bounds]
    shape=(bounds[0]+1,2*bounds[1]+1,2*bounds[2]+1)
    m=np.empty((3,*shape))
    m[0]=axes[0][:shape[0],None,None]
    m[1]=axes[1][:,None]
    m[2]=axes[2]
    half=m.reshape(3,-1).T[:box//2+1]@b
    del m
    norm=np.einsum('ij,ij->i',half,half)
    if not np.isfinite(norm).all() or 2*np.count_nonzero(norm<=lim*lim)-1>max_vectors:
        return None
    inside=norm<=radius**2
    del norm
    nz=grid[2]//2+1
    x,y,z=[a%n for a,n in zip(axes,grid)]
    # Repeated wrapped z values include all aliases. Keep both sides of
    # z=0 except for the origin. G and -G have identical squared norms.
    planes=np.empty(shape,dtype=bool)
    planes[:]=z<nz
    forward=np.flatnonzero(inside & planes.ravel()[:len(inside)])
    planes[:]=z[::-1]<nz
    reverse=np.flatnonzero(inside[:-1] & planes.ravel()[:len(inside)-1])[::-1]
    del planes,inside
    h=len(forward)
    gv=np.empty((h+len(reverse),3))
    np.take(half,forward,axis=0,out=gv[:h],mode='clip')
    np.take(half,reverse,axis=0,out=gv[h:],mode='clip')
    np.subtract(0.,gv[h:],out=gv[h:])
    del half
    xy=(x[:,None]*grid[1]+y)*nz
    bins=(xy[:,:,None]+z).ravel()
    ids=np.empty(len(gv),dtype=np.intp)
    ids[:h]=bins[forward]
    ids[h:]=bins[::-1][reverse]
    return gv,ids


def reciprocal_grid(cell,kpts,grid,mb):
    """Fold all periodic images of the Fourier coefficients onto the FFT mesh.

    The retained sphere covers exp(-48) of the hardest primitive before
    polynomial prefactors. A zero return asks the caller for direct grid AOs.
    """
    spec=_image_box(cell,kpts,grid,mb)
    if spec is None:return None
    radius,b,lim,bounds,ng,box=spec
    # A centred integer box is in inversion order. Even for a skew
    # cell and nonzero k points the enclosing sphere is centred at G=0.
    # Form each pair once, retaining the full ordered output for G+k.
    # Use the broadcast path in the high-alias regime. For smaller
    # image boxes relative to the FFT grid it cut setup time but did
    # not consistently shorten the full relaxation and stress solve.
    if box>=4096 and box>=3*ng:
        # Fill one centred half box in component-major order. Broadcasting
        # avoids integer mesh copies and conversion to FP64 in the product.
        dims=2*bounds+1
        axes=[np.arange(-n,n+1) for n in bounds]
        half_shape=(bounds[0]+1,*dims[1:])
        mm=np.empty((3,*half_shape))
        mm[0]=axes[0][:half_shape[0],None,None]
        mm[1]=axes[1][:,None]
        mm[2]=axes[2]
        half=mm.reshape(3,-1).T[:box//2+1]@b
        del mm
        selected=np.flatnonzero(np.einsum('ij,ij->i',half,half)<=lim*lim)
        h=len(selected)
        gv=np.empty((2*h-1,3))
        np.take(half,selected,axis=0,out=gv[:h],mode='clip')
        del half
        # Canonicalise zero components as in the full matrix product.
        np.subtract(0.,gv[:h-1][::-1],out=gv[h:])
        # Wrap each axis once, including aliases and out-of-cell images.
        # The inversion partner of flattened row j is box-1-j.
        x,y,z=[axis%n for axis,n in zip(axes,grid)]
        xy=(x[:,None]*grid[1]+y)*grid[2]
        flat=(xy[:,:,None]+z).ravel()
        index=np.empty(2*h-1,dtype=np.intp)
        index[:h]=flat[selected]
        index[h:]=flat[::-1][selected[:-1][::-1]]
        return gv,index,radius**2,ng
    if box>=4096:
        dims=2*bounds+1
        dims[0]=bounds[0]+1
        m=np.indices(dims,dtype=np.int32).reshape(3,-1).T[:box//2+1]-bounds
        half=m@b
        keep=np.einsum('ij,ij->i',half,half)<=lim*lim
        h=int(np.count_nonzero(keep))
        gv=np.empty((2*h-1,3))
        gv[:h]=half[keep]
        # Canonicalise zero components as in the full matrix product.
        np.subtract(0.,gv[:h-1][::-1],out=gv[h:])
        rows=m[keep].T
        index=np.empty(2*h-1,dtype=np.intp)
        index[:h]=np.ravel_multi_index(tuple(rows),grid,mode='wrap')
        index[h:]=np.ravel_multi_index(tuple(-rows[:,:-1][:,::-1]),grid,mode='wrap')
        return gv,index,radius**2,ng
    m=np.indices(2*bounds+1,dtype=np.int32).reshape(3,-1).T-bounds
    gv=m@b
    keep=np.einsum('ij,ij->i',gv,gv)<=lim*lim
    index=np.ravel_multi_index(tuple(m[keep].T),grid,mode='wrap')
    return gv[keep],index,radius**2,ng


def coefficients(cell,kpts,info):
    """One set of cutoff-filtered Fourier coefficients per k, before alias sums."""
    from pyscf.gto.ft_ao import ft_ao
    gv,index,r2,ng=info
    for k in kpts:
        q=gv+k
        inside=np.einsum('ij,ij->i',q,q)<=r2
        q=q[inside]
        ids=index[inside]
        yield q,ids,ft_ao(cell,q)


def evaluate(cell,kpts,grid,info,derivatives=False):
    """Emit the periodic part of each Bloch AO, optionally its center derivatives."""
    ng=info[3]
    for q,ids,coeff in coefficients(cell,kpts,info):
        def transform(f):
            return _samples(f,ids,grid,ng,cell.vol)
        if derivatives:
            yield [transform(coeff*(-1j*g[:,None])) for g in q.T]
        else:
            yield transform(coeff)


def _samples(f,ids,grid,ng,volume,*,out=None):
    # The fixed-lattice cache is detached until *all* k points succeed.
    # A complete complex row is overwritten by the two bincounts, then
    # inverse transformed and rescaled directly into that same owner.
    if (out is not None and type(out) is np.ndarray
            and out.shape==(ng,f.shape[1]) and out.dtype==np.complex128
            and out.flags.f_contiguous and out.flags.writeable and out.flags.aligned
            and not np.may_share_memory(out,f) and not np.may_share_memory(out,ids)):
        v=out.T
    else:
        out=None
        v=np.empty((len(f.T),ng),complex)
    for i,z in enumerate(f.T):
        v[i].real=np.bincount(ids,weights=z.real,minlength=ng)
        v[i].imag=np.bincount(ids,weights=z.imag,minlength=ng)
    y=fft.ifftn(v.reshape((-1,*grid)),axes=(1,2,3),overwrite_x=True)
    # overwrite_x permits, but does not guarantee, a shared FFT result.
    np.multiply(y.reshape(-1,ng),ng/volume,out=v)
    return v.T if out is None else out


def fixed_samples(cell,kpts,grid,info,cache,ao,x,check):
    """One private fixed-lattice optimization, no density or orbital reuse.

    The reciprocal selection, grid and k labels have already been matched
    by the caller. Recompute the changed shells in their original positions
    before orthogonalization. The force needs the unfolded coefficients.
    """
    from pyscf.gto.ft_ao import ft_ao
    centers=cell.atom_coords()
    prior=cache.pop('blochSamples',None)
    ng=info[3]
    entries=[]
    hit=0
    if prior is not None and prior[0] is info and np.array_equal(prior[1],kpts):
        old,entries=prior[2:]
        changed=np.flatnonzero(np.any(old!=centers,axis=1))
        if len(changed):
            slices=cell.aoslice_by_atom()
            first,_,lo,_=slices[changed[0]]
            _,last,_,hi=slices[changed[-1]]
            span=(int(first),int(last))
            for (q,ids,c),a in entries:
                check()
                part=ft_ao(cell,q,shls_slice=span)
                c[:,lo:hi]=part
                dst=a[:,lo:hi]
                value=_samples(part,ids,grid,ng,cell.vol,out=dst)
                if value is not dst:
                    dst[...] = value
            hit=cell.nao_nr()-(hi-lo)
        else:
            hit=cell.nao_nr()
    else:
        for q,ids,c in coefficients(cell,kpts,info):
            check()
            entries.append(((q,ids,c),_samples(c,ids,grid,ng,cell.vol)))
    for i,(_,a) in enumerate(entries):
        check()
        np.matmul(a,x[i],out=ao[i])
    cache['blochSamples']=(info,kpts.copy(),centers.copy(),entries)
    return [r for r,_ in entries],int(hit)
