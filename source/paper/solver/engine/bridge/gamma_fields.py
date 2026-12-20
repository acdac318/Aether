"""Finite-grid reciprocal contraction on contiguous reciprocal rows, in FP64."""
import ctypes
import os
import math
from pathlib import Path
import numpy as np
from scipy import fft


def kernel():
    # Only the operator's process environment may select a local shared library.
    path=os.environ.get('AETHER_RADIAL_LIBRARY')
    if not path:return None
    if not Path(path).is_absolute():raise ValueError('AETHER_RADIAL_LIBRARY requires an absolute path')
    dll=ctypes.CDLL(path)
    if dll.aether_radial_abi()!=1:raise ValueError('Incompatible Aether radial kernel')
    fn=dll.aether_radial
    fn.argtypes=[ctypes.c_int]*5+[ctypes.c_void_p]*5
    fn.restype=None
    # Older, operator-supplied ABI 1 libraries only implement radial fields.
    axial=getattr(dll,'aether_axial_v1',None)
    if axial is not None:
        axial.argtypes=[ctypes.c_int]*4+[ctypes.c_void_p]*5
        axial.restype=None
        density=getattr(dll,'aether_axial_density_v1',None)
        if density is not None:
            density.argtypes=axial.argtypes
            density.restype=None
        axial.density=density
        mapped=getattr(dll,'aether_axial_v2',None)
        adjoint=getattr(dll,'aether_axial_density_v2',None)
        if mapped is not None and adjoint is not None:
            for fn2 in (mapped,adjoint):
                fn2.argtypes=axial.argtypes+[ctypes.c_void_p]
                fn2.restype=None
            mapped.density=adjoint
            axial.mapped=mapped
            project=getattr(dll,'aether_z_panel_v1',None)
            if project is not None:
                project.argtypes=[ctypes.c_int]*3+[ctypes.c_void_p]*4
                project.restype=None
                axial.project=project
                reverse_z=getattr(dll,'aether_z_adjoint_v1',None)
                if reverse_z is not None:
                    reverse_z.argtypes=project.argtypes+[ctypes.c_void_p]
                    reverse_z.restype=None
                    axial.reverse_z=reverse_z
            ranged=getattr(dll,'aether_axial_v3',None)
            reverse=getattr(dll,'aether_axial_density_v3',None)
            if ranged is not None and reverse is not None:
                for fn3 in (ranged,reverse):
                    fn3.argtypes=mapped.argtypes+[ctypes.c_void_p]*2
                    fn3.restype=None
                ranged.density=reverse
                axial.ranged=ranged
                sparse=getattr(dll,'aether_axial_v4',None)
                reverse=getattr(dll,'aether_axial_density_v4',None)
                if sparse is not None and reverse is not None:
                    for fn4 in (sparse,reverse):
                        fn4.argtypes=ranged.argtypes+[ctypes.c_int]
                        fn4.restype=None
                    sparse.density=reverse
                    axial.sparse=sparse
                    for version,label in ((5,'paired'),(6,'triple')):
                        op=getattr(dll,f'aether_axial_v{version}',None)
                        rev=getattr(dll,f'aether_axial_density_v{version}',None)
                        if op is not None and rev is not None:
                            for grouped in (op,rev):
                                grouped.argtypes=sparse.argtypes
                                grouped.restype=None
                            op.density=rev
                            setattr(sparse,label,op)
    fn.axial=axial
    return fn


class SlabFFT:
    """A distributed real FFT. x slabs in real space, y slabs in reciprocal space.

    Alltoallv exchanges each (x,y,kz) exactly once in each direction, even
    with uneven plane counts. No complete density or FFT on any one rank.
    """
    def __init__(self,grid,comm,workers):
        self.comm=comm
        self.workers=workers
        self.grid=grid
        nx,ny,nz=grid
        self.nz=nz//2+1
        self.xedges=np.arange(comm.Get_size()+1)*nx//comm.Get_size()
        self.yedges=np.arange(comm.Get_size()+1)*ny//comm.Get_size()
        i=comm.Get_rank()
        self.nx=int(np.diff(self.xedges)[i])
        self.ny=int(np.diff(self.yedges)[i])
        self.y0=int(self.yedges[i])
        if min(self.nx,self.ny)<1:raise ValueError('Too many FFT ranks')

    def transpose(self,data,forward):
        first,second,lanes=(self.xedges,self.yedges,self.ny) if forward else (self.yedges,self.xedges,self.nx)
        size=data.shape[0]*self.nz
        send=np.ascontiguousarray(data.transpose(1,0,2))
        recv=np.empty((first[-1]*lanes,self.nz),complex)
        self.comm.Alltoallv([send,(np.diff(second)*size,second[:-1]*size)],
                            [recv,(np.diff(first)*lanes*self.nz,first[:-1]*lanes*self.nz)])
        out=np.empty((lanes,first[-1],self.nz),complex)
        for i,j in zip(first[:-1],first[1:]):
            out[:,i:j,:]=recv[i*lanes:j*lanes].reshape(lanes,j-i,self.nz)
        return out

    def forward(self,rho):
        data=fft.rfftn(rho.reshape(self.nx,*self.grid[1:]),axes=(1,2),workers=self.workers)
        return fft.fft(self.transpose(data,True),axis=1,overwrite_x=True,workers=self.workers)

    def back(self,v):
        data=fft.ifft(v.reshape(self.ny,self.grid[0],self.nz),axis=1,workers=self.workers,overwrite_x=True)
        return fft.irfftn(self.transpose(data,False),s=self.grid[1:],axes=(1,2),
                          overwrite_x=True,workers=self.workers).ravel()


def fields(cell,grid,ids,s2,local,check,comm,fn,workers,split=None):
    """Build structure factors from outer products. Never retain site × FFT."""
    from pyscf.pbc.gto import pseudo
    shape=(*grid[:2],grid[2]//2+1)
    n=math.prod(shape)
    freq=[np.fft.fftfreq(k,1/k).round()[:l] for k,l in zip(grid,shape)]
    axes=cell.reciprocal_vectors()
    phase=cell.atom_coords()@axes.T
    if split:
        shape=split.ny,grid[0],shape[2]
        freq=[freq[1][split.y0:split.y0+split.ny],freq[0],freq[2]]
        axes=axes[[1,0,2]]
        phase=phase[:,[1,0,2]]
    ux,uy,uz=[np.exp(-1j*p[:,None]*g) for p,g in zip(phase.T,freq)]
    # Construct one slab of G at a time to limit peak memory.
    g2=np.empty(shape)
    yz=freq[1][:,None,None]*axes[1]+freq[2][None,:,None]*axes[2]
    for i,f in enumerate(freq[0]):
        g=yz+f*axes[0]
        g2[i]=np.einsum('ijk,ijk->ij',g,g)
    coul=4*np.pi/np.where(g2>1.e-15,g2,np.inf)
    rank=comm.Get_rank() if comm else 0
    size=comm.Get_size() if comm else 1
    # Assign whole yz rows. Electronic slabs need not have the same edges.
    rows=shape[0]*shape[1]
    offsets=[i*rows//size for i in range(size+1)]
    a,b=offsets[rank:rank+2]
    if split:a,b=0,rows
    q=slice(a*shape[2],b*shape[2])
    radii,inverse=np.unique(g2.ravel()[q],return_inverse=True)
    del g2
    if len(radii)>=2**31:raise ValueError('Use more MPI ranks for the reciprocal mesh')
    which=np.ascontiguousarray(inverse.ravel(),dtype=np.int32)
    # The 3D local pseudopotential is radial, including its finite G=0 term.
    # Query the same GTH implementation using only the distinct |G| values.
    g=np.zeros((len(radii),3))
    g[:,0]=np.sqrt(radii)
    one=cell.copy()
    static=np.zeros((b-a,shape[-1]),complex) if local else None
    def xy(start,end,indices):
        i,j=np.divmod(np.arange(a+start,a+end),shape[1])
        return np.ascontiguousarray(ux.T[i][:,indices]*uy.T[j][:,indices])
    def collect(v):
        if comm is None:return v.ravel()
        buf=np.empty(n,complex)
        comm.Allgatherv(v.ravel(),[buf,(np.diff(offsets)*shape[2],np.asarray(offsets[:-1])*shape[2])])
        return buf
    def back(v):
        if split:return split.back(v)
        return fft.irfftn(collect(v).reshape(shape),s=grid,overwrite_x=True,workers=workers).ravel()
    for el in sorted({cell.atom_symbol(i) for i in range(cell.natm)}):
        if not local and el!='H':continue
        group=[j for j in range(cell.natm) if cell.atom_symbol(j)==el]
        one._atom=[cell._atom[group[0]]]
        one._atm=cell._atm[group[:1]]
        coeff=-pseudo.get_vlocG(one,g)[0]
        if el=='H':ionic=coeff
        if local:
            for i in range(0,b-a,2048):
                check()
                j=min(i+2048,b-a)
                factor=xy(i,j,group)@uz[group]
                static[i:j]+=factor*coeff[which[i*shape[2]:j*shape[2]]].reshape(factor.shape)
    if local:
        static=back(static)
    check()
    nsite=len(ids)
    nz=shape[2]
    width=-.5*np.asarray(s2)
    zz=np.ascontiguousarray(uz[ids])
    class Field:
        def __init__(self):
            self.g2=radii
            self.table=None
            if len(radii)*len(s2)*8<=64<<20:
                self.table=np.expm1(radii[:,None]*width)*ionic[:,None]
            self.xy=xy(0,b-a,ids) if (b-a)*nsite*16<=64<<20 else None

        def apply(self,mode,shell,spec):
            if not (spec.flags.c_contiguous and shell.flags.c_contiguous and spec.dtype==np.complex128
                    and shell.dtype==np.float64 and shell.shape==(nsite,len(radii)) and spec.size==(b-a)*nz):
                raise ValueError('Inconsistent reciprocal buffer layout')
            for i in range(0,b-a,1024):
                check()
                j=min(i+1024,b-a)
                xx=self.xy[i:j] if self.xy is not None else xy(i,j,ids)
                indices=which[i*nz:j*nz]
                data=spec[i*nz:j*nz]
                if fn:
                    fn(mode,nsite,nz,j-i,len(radii),indices.ctypes.data,xx.ctypes.data,zz.ctypes.data,
                       shell.ctypes.data,data.ctypes.data)
                else:
                    for m in range(nsite):
                        v=(xx[:,m,None]*zz[m]).ravel()
                        if mode:data+=v*shell[m,indices]
                        else:shell[m]+=np.bincount(indices,weights=(data*v).real,minlength=len(radii))

        def tiles(self):
            if self.table is not None:
                yield slice(None),self.table
                return
            for i in range(0,len(radii),8192):
                block=slice(i,i+8192)
                yield block,np.expm1(radii[block,None]*width)*ionic[block,None]

        def project(self,rho,spectrum):
            spec=np.ascontiguousarray(spectrum.ravel()[q].conj()/math.prod(grid))
            spec.reshape(-1,nz)[:,1:]*=2
            shell=np.zeros((nsite,len(radii)))
            self.apply(0,shell,spec)
            out=np.zeros((nsite,len(s2)))
            for sl,tab in self.tiles():out+=shell[:,sl]@tab
            if comm:
                total=np.empty_like(out)
                comm.Allreduce(out,total)
                return total
            return out

        def potential(self,z):
            shell=np.empty((nsite,len(radii)))
            for sl,tab in self.tiles():shell[:,sl]=z@tab.T
            spec=np.zeros(which.size,complex)
            self.apply(1,shell,spec)
            return back(spec)*(math.prod(grid)/cell.vol)
    return Field(),coul,static
