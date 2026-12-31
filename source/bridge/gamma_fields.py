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
    sites=getattr(dll,'aether_radial_sites_v1',None)
    if sites is not None:
        sites.argtypes=[ctypes.c_int]*4+[ctypes.c_void_p]*5
        sites.restype=None
        fn.sites=sites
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
        # Blocking Alltoallv has finished reading the packed send buffer.
        # A singleton dimension can leave ascontiguousarray aliasing the input.
        shape=(lanes,first[-1],self.nz)
        if send.size==recv.size and send.dtype==recv.dtype and not np.shares_memory(send,data):
            out=send.reshape(shape)
        else:
            out=np.empty(shape,complex)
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


def _radial_keys(values,unit):
    """Dense shell lookup with an exact IEEE-754 reconstruction test.

    A cubic lattice gives only O(N²) integer shells on an N³ grid.
    Different dot products for a shell can differ by several ulps. Bucket
    on the low bits too, and discard the entire lookup on any collision.
    """
    if values.size>=65536 and np.isfinite(unit) and unit>0:
        limit=values.max()/unit
        if np.isfinite(limit) and 8*(limit+2)<=min(2_000_000,values.size):
            key=np.rint(values/unit).astype(np.int32)
            key<<=3
            key|=(values.view(np.uint64)&7).astype(np.int32)
            table=np.full((int(limit)+2)*8,np.nan)
            table[key]=values
            used=np.flatnonzero(np.isfinite(table))
            order=used[np.argsort(table[used])]
            radii=table[order]
            index=np.empty(table.size,dtype=np.int32)
            index[order]=np.arange(len(order),dtype=np.int32)
            which=index[key]
            if np.array_equal(radii[which].view(np.uint64),values.view(np.uint64)):
                return radii,which
    radii,inverse=np.unique(values,return_inverse=True)
    if len(radii)>=2**31:raise ValueError('Use more MPI ranks for the reciprocal mesh')
    return radii,np.ascontiguousarray(inverse.ravel(),dtype=np.int32)


def _radial_mesh(freq,axes,shape,q):
    """Keep signed phases separate. Fold only exact Cartesian reflections."""
    nx,ny,nz=shape
    full=q.start==0 and q.stop==math.prod(shape)
    fold=(full and nx*ny*nz>=4096 and np.count_nonzero(axes)==3
          and np.all(axes.any(axis=1)) and np.all(axes.any(axis=0)))
    x,y,z=freq
    if fold:
        x,ix=np.unique(np.abs(x),return_inverse=True)
        y,iy=np.unique(np.abs(y),return_inverse=True)
    # Keep the same contraction and order of additions as the unfolded grid.
    g2=np.empty((len(x),len(y),nz))
    yz=y[:,None,None]*axes[1]+z[None,:,None]*axes[2]
    for i,f in enumerate(x):
        g=yz+f*axes[0]
        g2[i]=np.einsum('ijk,ijk->ij',g,g)
    if fold:
        steps=np.abs(axes).max(axis=1)
        unit=steps[0]*steps[0] if np.all(steps==steps[0]) else 0.
        radii,table=_radial_keys(g2.ravel(),unit)
        rows=ix.reshape(nx,1)*len(y)+iy.reshape(1,ny)
        which=table.reshape(-1,nz)[rows.ravel()].ravel()
        coul=(4*np.pi/np.where(radii>1.e-15,radii,np.inf))[which].reshape(shape)
    else:
        # In unsplit MPI each rank needs the full Coulomb array, but only
        # indexes its own contiguous radial slice.
        coul=4*np.pi/np.where(g2>1.e-15,g2,np.inf)
        radii,which=_radial_keys(g2.ravel()[q],0.)
    return radii,which,coul


def prepare_gamma_mesh(cell,grid):
    """Same radii, inverse indices and Coulomb kernel as an unsplit Gamma solve."""
    shape=(*grid[:2],grid[2]//2+1)
    freq=[np.fft.fftfreq(k,1/k).round()[:l] for k,l in zip(grid,shape)]
    return _radial_mesh(freq,cell.reciprocal_vectors(),shape,slice(0,math.prod(shape)))


def _strain_table(cache,radii,width,ionic,build):
    """Reuse individual radial rows for identical arguments in a stress stencil."""
    # Consecutive deformations alternate sign. Two back is often the
    # same strain applied to a different axis. Never infer any symmetry.
    old=cache.pop(0) if len(cache)==2 else None
    if not (16384<=radii.size<=100000 and 6<=width.size<=36
            and radii.size*width.size*8<=16<<20):
        cache.append(None)
        return build(slice(None))
    table=None
    if old is not None and np.array_equal(old[1],width):
        g2,_,coeff,rows=old
        idx=np.searchsorted(g2,radii)
        np.minimum(idx,len(g2)-1,out=idx)
        hit=(g2.view(np.uint64)[idx]==radii.view(np.uint64))
        hit&=coeff.view(np.uint64)[idx]==ionic.view(np.uint64)
        if np.count_nonzero(hit)*4>=len(radii):
            table=np.empty((len(radii),len(width)))
            np.take(rows,idx,axis=0,mode='clip',out=table)
            miss=np.flatnonzero(~hit)
            if miss.size:
                table[miss]=build(miss)
    if table is None:
        table=build(slice(None))
    # Do not retain views into larger geometry-dependent buffers.
    cache.append((radii.copy(),width.copy(),ionic.copy(),table))
    return table


def fields(cell,grid,ids,s2,local,check,comm,fn,workers,split=None,prepared=None,*,strain_tables=None,strain_builder=None,batch_products=False):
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
    rank=comm.Get_rank() if comm else 0
    size=comm.Get_size() if comm else 1
    # Assign whole yz rows. Electronic slabs need not have the same edges.
    rows=shape[0]*shape[1]
    offsets=[i*rows//size for i in range(size+1)]
    a,b=offsets[rank:rank+2]
    if split:a,b=0,rows
    q=slice(a*shape[2],b*shape[2])
    if prepared is None:
        radii,which,coul=_radial_mesh(freq,axes,shape,q)
    else:
        if comm is not None or split is not None:
            raise ValueError('A whole-cell radial mesh cannot be used with MPI')
        radii,which,coul=prepared
    # The 3D local pseudopotential is radial, including its finite G=0 term.
    # Query the same GTH implementation using only the distinct |G| values.
    g=np.zeros((len(radii),3))
    g[:,0]=np.sqrt(radii)
    one=cell.copy()
    static=np.zeros((b-a,shape[-1]),complex) if local else None
    def axes_for(indices):
        # Select sites before expanding grid rows. Otherwise a 1,024-row
        # tile first gathers every atom, even for one selected hydrogen.
        return np.ascontiguousarray(ux[indices].T),np.ascontiguousarray(uy[indices].T)
    def xy(start,end,axes):
        # A contiguous run of y rows at fixed x is one broadcast product.
        # No all-atom gather, second expanded axis or index arrays.
        x,y=axes
        width=shape[1]
        result=np.empty((end-start,x.shape[1]),np.complex128)
        i,j=divmod(a+start,width)
        row=0
        while row<end-start:
            length=min(width-j,end-start-row)
            np.multiply(x[i],y[j:j+length],out=result[row:row+length])
            row+=length
            i+=1
            j=0
        return result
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
            axis_pair=axes_for(group)
            for i in range(0,b-a,2048):
                check()
                j=min(i+2048,b-a)
                # One site of this species has no sum over atoms. Broadcast
                # its complex outer product instead of dispatching GEMM.
                if len(group)==1:
                    factor=xy(i,j,axis_pair)*uz[group[0]]
                else:
                    factor=xy(i,j,axis_pair)@uz[group]
                static[i:j]+=factor*coeff[which[i*shape[2]:j*shape[2]]].reshape(factor.shape)
    if local:
        static=back(static)
    check()
    nsite=len(ids)
    nz=shape[2]
    width=-.5*np.asarray(s2)
    zz=np.ascontiguousarray(uz[ids])
    site_axes=axes_for(ids)
    sites=getattr(fn,'sites',None)
    # Keep the two-site table small, and reserve two real values per
    # shell in the disposable spectrum for restoring site-major order.
    paired_z=None
    if (sites is not None and nsite>=2 and nsite%2==0 and nz>=32 and
            zz.nbytes<=4<<20 and len(radii)<=131072 and b>a):
        paired_z=np.ascontiguousarray(zz.reshape(-1,2,nz).transpose(0,2,1))
    # Match the tile budget in the single-rank native Gamma solver. Do not
    # multiply an MPI allocation or pay thread setup on small cells.
    lanes=1
    if (fn is not None and comm is None and split is None and
            os.environ.get('AETHER_RUST_LIBRARY') and nsite*(b-a)*nz>=2**22):
        lanes=int(os.environ.get('AETHER_RUST_THREADS','1'))
        if not 1<=lanes<=(os.cpu_count() or 1):
            raise ValueError('AETHER_RUST_THREADS must fit the CPU count')
    def radial_table(block):
        # Only the final FP64 table needs to exist. Limit temporary widths
        # to the same slice when the full table would exceed the budget.
        table=None
        if strain_tables is not None and strain_builder is not None:
            table=strain_builder(radii[block],width)
        if table is None:
            table=radii[block,None]*width
            np.expm1(table,out=table)
        table*=ionic[block,None]
        return table
    class Field:
        def __init__(self):
            self.g2=radii
            self.table=None
            if len(radii)*len(s2)*8<=64<<20:
                if strain_tables is not None:
                    self.table=_strain_table(strain_tables,radii,width,ionic,radial_table)
                else:
                    self.table=radial_table(slice(None))
            self.xy=xy(0,b-a,site_axes) if (b-a)*nsite*16<=64<<20 else None

        def _block(self,i,j,spec,buf):
            data=spec[i*nz:j*nz]
            if buf is not None:
                # Normalize just this block. The original, unweighted
                # half-spectrum remains available to the Hartree inversion.
                data=np.conjugate(data,out=buf[:data.size])
                data/=math.prod(grid)
                data.reshape(-1,nz)[:,1:]*=2
            return data

        def _parallel(self,mode,shell,spec,buf):
            from concurrent.futures import ThreadPoolExecutor
            # Projection: a worker owns complete site rows, including both
            # members of each packed SIMD pair. Each sum visits G in order.
            # Synthesis: a worker owns complete G rows and visits all sites
            # in order. Never reduce independently accumulated partial sums.
            group=2 if paired_z is not None else 1
            def project(span):
                lo,hi=span
                phase=np.ascontiguousarray(xx[:,lo:hi])
                if paired_z is not None:
                    sites(hi-lo,nz,j-i,len(radii),indices.ctypes.data,phase.ctypes.data,
                          paired_z[lo//2:hi//2].ctypes.data,shell[lo:hi].ctypes.data,data.ctypes.data)
                else:
                    fn(0,hi-lo,nz,j-i,len(radii),indices.ctypes.data,phase.ctypes.data,
                       zz[lo:hi].ctypes.data,shell[lo:hi].ctypes.data,data.ctypes.data)
            def synthesize(span):
                lo,hi=span
                fn(1,nsite,nz,hi-lo,len(radii),indices[lo*nz:].ctypes.data,
                   xx[lo:].ctypes.data,zz.ctypes.data,shell.ctypes.data,data[lo*nz:].ctypes.data)
            with ThreadPoolExecutor(lanes) as pool:
                for i in range(0,b-a,1024):
                    check()
                    j=min(i+1024,b-a)
                    xx=self.xy[i:j] if self.xy is not None else xy(i,j,site_axes)
                    indices=which[i*nz:j*nz]
                    data=self._block(i,j,spec,buf)
                    count,stride=(j-i,1) if mode else (nsite//group,group)
                    tasks=min(lanes,count)
                    edges=[k*count//tasks*stride for k in range(tasks+1)]
                    # Exhaust the iterator before changing the tile views.
                    list(pool.map(synthesize if mode else project,zip(edges,edges[1:])))

        _product_phase=None

        def prepare_products(self,count):
            # Only the private, serial Gamma pair builder uses this field.
            # Cache exact phases once per cell within its workspace reserve.
            if (count>=3 and fn is None and comm is None and split is None
                    and self.xy is not None and nsite*(b-a)*nz*16<=4<<20):
                self._product_phase=np.empty((nsite,b-a,nz),complex)
                for m in range(nsite):
                    np.multiply(self.xy[:,m,None],zz[m],out=self._product_phase[m])

        def _serial(self,mode,shell,spec,buf):
            for i in range(0,b-a,1024):
                check()
                j=min(i+1024,b-a)
                xx=self.xy[i:j] if self.xy is not None else xy(i,j,site_axes)
                indices=which[i*nz:j*nz]
                data=self._block(i,j,spec,buf)
                if mode==0 and paired_z is not None:
                    sites(nsite,nz,j-i,len(radii),indices.ctypes.data,xx.ctypes.data,paired_z.ctypes.data,
                          shell.ctypes.data,data.ctypes.data)
                elif fn:
                    fn(mode,nsite,nz,j-i,len(radii),indices.ctypes.data,xx.ctypes.data,zz.ctypes.data,
                       shell.ctypes.data,data.ctypes.data)
                else:
                    for m in range(nsite):
                        v=((xx[:,m,None]*zz[m]).ravel() if self._product_phase is None
                           else self._product_phase[m,i:j].reshape(-1))
                        if mode:data+=v*shell[m,indices]
                        else:shell[m]+=np.bincount(indices,weights=(data*v).real,minlength=len(radii))

        def apply(self,mode,shell,spec,buf=None):
            if not (spec.flags.c_contiguous and shell.flags.c_contiguous and spec.dtype==np.complex128
                    and shell.dtype==np.float64 and shell.shape==(nsite,len(radii)) and spec.size==(b-a)*nz):
                raise ValueError('Inconsistent reciprocal buffer layout')
            if lanes>1:
                self._parallel(mode,shell,spec,buf)
            else:
                self._serial(mode,shell,spec,buf)
            if mode==0 and paired_z is not None:
                # Reuse the consumed tile, or the disposable spectrum.
                tmp=spec if buf is None else buf
                buf=tmp.view(np.float64)[:2*len(radii)].reshape(2,-1)
                for pair in shell.reshape(-1,2,len(radii)):
                    buf[:]=pair.reshape(-1,2).T
                    pair[:]=buf

        def tiles(self):
            if self.table is not None:
                yield slice(None),self.table
                return
            for i in range(0,len(radii),8192):
                block=slice(i,i+8192)
                yield block,radial_table(block)

        def product_rows(self,count):
            # Private compact stress stencil only. Each AO product owns one
            # complete shell row. Do not retain these buffers across strains.
            if (batch_products and nsite==1 and comm is None and split is None
                    and self.table is not None and count==6
                    and count*len(radii)*8<=4<<20):
                return np.zeros((count,len(radii)))
            return None

        def project(self,rho,spectrum,*,consume=False,preserve=False,shell_out=None):
            # Only the single-rank solver can hand off the complete spectrum
            # after Hartree inversion. All other callers keep their input.
            buf=None
            if (preserve and comm is None and split is None and spectrum.flags.c_contiguous
                    and spectrum.dtype==np.complex128 and spectrum.size==(b-a)*nz):
                spec=spectrum.reshape(-1)
                buf=np.empty(max(min(b-a,1024)*nz,len(radii) if paired_z is not None else 0),complex)
            elif (consume and comm is None and split is None and spectrum.flags.carray
                    and spectrum.dtype==np.complex128 and spectrum.size==(b-a)*nz):
                spec=spectrum.reshape(-1)
                np.conjugate(spec,out=spec)
            else:
                spec=np.conjugate(spectrum.ravel()[q],order='C')
            if buf is None:
                spec/=math.prod(grid)
                spec.reshape(-1,nz)[:,1:]*=2
            if shell_out is not None:
                self.apply(0,shell_out,spec,buf)
                return
            shell=np.zeros((nsite,len(radii)))
            self.apply(0,shell,spec,buf)
            out=np.zeros((nsite,len(s2)))
            for sl,tab in self.tiles():out+=shell[:,sl]@tab
            if comm:
                total=np.empty_like(out)
                comm.Allreduce(out,total)
                return total
            return out

        def potential(self,z):
            if self.table is not None:
                shell=np.ascontiguousarray(z@self.table.T,dtype=np.float64)
            else:
                shell=np.empty((nsite,len(radii)))
                for sl,tab in self.tiles():shell[:,sl]=z@tab.T
            spec=np.zeros(which.size,complex)
            self.apply(1,shell,spec)
            out=back(spec)
            out*=math.prod(grid)/cell.vol
            return out
    return Field(),coul,static
