"""Validated cubic point-group reduction of the restricted rocksalt model."""
import itertools
import numpy as np


def group(lattice,centers):
    if len(centers)!=2:
        raise ValueError('Rocksalt requires two sites in the primitive cell')
    inv=np.linalg.inv(lattice)
    rows=[]
    for p in itertools.permutations(range(3)):
        for signs in itertools.product([-1,1],repeat=3):
            trans=np.eye(3)[list(p)]*signs
            matrix=lattice@trans@inv
            shifts=(centers@trans-centers)@inv
            if (np.max(abs(matrix-np.rint(matrix)))>1e-10 or
                np.max(abs(shifts-np.rint(shifts)))>1e-10):
                raise ValueError('Rocksalt requires cubic axes, lattice and every site invariant about the origin')
            rows.append(np.rint(matrix).astype(np.int32))
    return np.array(rows)


def projectors(cell,grid,kfrac,mesh):
    n=grid[0]
    if len(set(grid))!=1 or n>121 or len(set(mesh))!=1:
        raise ValueError('Rocksalt requires an isotropic k mesh and cubic FFT grid up to 121³')
    matrices=group(cell.lattice_vectors(),cell.atom_coords())
    def orbits(x,size,mats):
        best=np.full(len(x),size**3,dtype=np.int32)
        for matrix in mats:
            i,j,k=(x@matrix%size).T
            np.minimum(best,(i*size+j)*size+k,out=best)
        return best
    # Reciprocal transforms are inverse transposes of real-space transforms.
    # Inversion of all group elements merely permutes the same set.
    h=mesh[0]
    keys=orbits(np.rint(kfrac*h).astype(np.int32),h,matrices.transpose(0,2,1))
    m=orbits(np.indices(grid,dtype=np.int32).reshape(3,-1).T,n,matrices)
    _,indices,counts=np.unique(m,return_inverse=True,return_counts=True)
    def average(rho):
        return (np.bincount(indices,weights=rho)/counts)[indices]
    average.indices=indices
    average.counts=counts
    return keys,average


class CubicPairs:
    """Orthonormal Bloch products averaged over every real-space orbit.

    The spherically smeared two-site model has inversion about each site.
    Remove the k-dependent center phases and angular i**l to obtain real
    Fourier columns.  No eigenvalue of the squared overlap is used.
    """
    def __init__(self,cell,grid,projection,info):
        self.grid=grid
        self.vol=cell.vol
        self.cell=cell
        self.ng=int(np.prod(grid))
        self.nb=cell.nao_nr()
        self.tri=np.triu_indices(self.nb)
        self.mult=np.where(self.tri[0]==self.tri[1],1.,2.)
        self.group=projection.indices
        self.counts=projection.counts
        self.size=len(self.counts)
        self.blocks=[]
        order=np.argsort(self.group,kind='stable')
        offset=np.cumsum(self.counts)-self.counts
        for n in np.unique(self.counts):
            ids=np.flatnonzero(self.counts==n)
            self.blocks.append((ids,order[offset[ids,None]+np.arange(n)]))
        self.phase=np.repeat([1j**cell.bas_angular(i) for i in range(cell.nbas)],
                              np.diff(cell.ao_loc_nr()))
        self.centers=cell.atom_coords()[cell._bas[:,0]].repeat(np.diff(cell.ao_loc_nr()),axis=0)
        self.info=info
        self.min_ratio=1.
        self.error=0.

    def reduce(self,v):
        return np.bincount(self.group,weights=v)/self.counts

    def build(self,k):
        from scipy import fft
        from scipy.linalg import qr
        from pyscf.gto.ft_ao import ft_ao
        gv,index,r2,ng=self.info
        q=gv+k
        norms=np.einsum('ij,ij->i',q,q)
        inside=norms<=r2
        co=ft_ao(self.cell,q[inside])
        co*=self.phase*np.exp(1j*(self.centers@k))
        if not np.all(np.isfinite(co)) or np.max(abs(co.imag))>1e-10*max(1.,np.max(abs(co.real))):
            raise ValueError('Cubic inversion gauge failed')
        if len(co)<self.nb:
            raise ValueError('Insufficient reciprocal vectors for the Bloch rank')
        x=np.array(co.real,order='F')
        del co
        # Direct Householder QR avoids squaring the condition number. The
        # singular values of the small R factor diagnose rank before use.
        x,r=qr(x,mode='economic',check_finite=False,overwrite_a=True)
        sv=np.linalg.svd(r,compute_uv=False)
        ratio=float(sv[-1]/sv[0]) if sv[0] else 0.
        if not np.isfinite(ratio) or ratio<1e-11:
            raise ValueError('Numerically dependent Bloch columns. Change the electronic basis.')
        self.min_ratio=min(self.min_ratio,ratio)
        kinetic=(x.T*(.5*norms[inside]))@x
        ids=index[inside]
        # A real Fourier coefficient array has conjugate real-space partners.
        # Evaluate the transform on the requested mesh, retaining all aliases.
        real=np.empty((self.nb,ng))
        for row,col in zip(real,x.T):
            row[:]=np.bincount(ids,weights=col,minlength=ng)
        del x
        a=fft.rfftn(real.reshape(-1,*self.grid),axes=(1,2,3))
        del real
        # FFT sign is immaterial for the inversion-even product. Reflect the
        # missing half space and contract real and imaginary parts together.
        a=np.moveaxis(a,0,-1).reshape(-1,self.nb)
        pairs=np.empty((self.size,len(self.mult)))
        for rows,indices in self.blocks:
            block=a[self.half_index[indices]]
            block=block.view(float).reshape(*indices.shape,self.nb,2).transpose(0,1,3,2)
            block=block.reshape(len(rows),-1,self.nb)
            gram=block.transpose(0,2,1)@block
            pairs[rows]=gram[:,self.tri[0],self.tri[1]]/self.vol
        self.error=max(self.error,float(np.max(abs(pairs.sum(axis=0)*self.vol/ng-(self.mult==1)))))
        if self.error>5e-6:
            raise ValueError('Cubic quadrature under-resolved. Tighten precision.')
        return kinetic,pairs

    @property
    def half_index(self):
        if not hasattr(self,'_half'):
            nx,ny,nz=self.grid
            i,j,k=np.indices(self.grid,dtype=np.int32).reshape(3,-1)
            s=np.where(k>nz//2,-1,1)
            self._half=((s*i%nx*ny+s*j%ny)*(nz//2+1)+s*k%nz).astype(np.int32)
        return self._half

    def unpack(self,v):
        out=np.empty((*v.shape[:-1],self.nb,self.nb))
        i,j=self.tri
        out[...,i,j]=out[...,j,i]=v
        return out

