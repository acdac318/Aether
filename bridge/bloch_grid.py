"""Periodic Gaussian orbitals on a real-space mesh by reciprocal lattice summation."""
import math
import numpy as np
from scipy import fft


def reciprocal_grid(cell,kpts,grid,mb):
    """Fold all periodic images of the Fourier coefficients onto the FFT mesh.

    The retained sphere covers exp(-48) of the hardest primitive before
    polynomial prefactors. A zero return asks the caller for direct grid AOs.
    """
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
    m=np.indices(2*bounds+1,dtype=np.int32).reshape(3,-1).T-bounds
    gv=m@b
    keep=np.einsum('ij,ij->i',gv,gv)<=lim*lim
    index=np.ravel_multi_index(tuple(m[keep].T),grid,mode='wrap')
    return gv[keep],index,radius**2,ng


def evaluate(cell,kpts,grid,info,derivatives=False):
    """Emit the periodic part of each Bloch AO, optionally its center derivatives."""
    from pyscf.gto.ft_ao import ft_ao
    gv,index,r2,ng=info
    for k in kpts:
        q=gv+k
        inside=np.einsum('ij,ij->i',q,q)<=r2
        q=q[inside]
        ids=index[inside]
        coeff=ft_ao(cell,q)
        def transform(f):
            v=np.zeros((len(f.T),ng),complex)
            for i,z in enumerate(f.T):
                v[i].real=np.bincount(ids,weights=z.real,minlength=ng)
                v[i].imag=np.bincount(ids,weights=z.imag,minlength=ng)
            y=fft.ifftn(v.reshape((-1,*grid)),axes=(1,2,3),overwrite_x=True)
            return y.reshape(-1,ng).T*(ng/cell.vol)
        if derivatives:
            yield [transform(coeff*(-1j*g[:,None])) for g in q.T]
        else:
            yield transform(coeff)

