"""Aether spatial quadrature. No external engine code or training data.

For each tile sum the products of the three absolute primitive envelopes.
This also handles signed contractions, periodic images and non-s orbitals.
A nonzero cutoff bounds an omitted AO, not the error of the SCF energy.
"""
import math
import numpy as np


def _check_cutoff(value):
    if type(value) not in (int,float) or not 0 <= value <= 1e-8:
        raise ValueError("AO cutoff must be finite and between zero and 1e-8")
    return value


class LocalGrid:
    def _reset(self):
        self.count=self.active=self.points=self.products=0
        self.largest=self.omitted=0.

    def _record(self,rows,ids,loss):
        self.count+=1
        self.points+=rows
        self.active+=len(ids)*rows
        self.products+=len(ids)**2*rows
        self.largest=max(self.largest,len(ids))
        self.omitted=max(self.omitted,float(loss))

    def stats(self):
        return dict(batches=self.count,gridPoints=self.points,basis=self.nb,
                    peakBasis=int(self.largest),cutoff=self.cutoff,maxOmittedAO=self.omitted,
                    retainedAO=self.active/max(1,self.points*self.nb),
                    retainedPairs=self.products/max(1,self.points*self.nb**2))

    def density(self,c):
        """Spin-summed density of doubly occupied real orbitals, in grid order."""
        c=np.asarray(c)
        if c.ndim!=2 or len(c)!=self.nb or np.iscomplexobj(c) or not np.isfinite(c).all():
            raise ValueError("Expected finite real occupied coefficients")
        out=np.empty(self.shape)
        for index,ids,a,shape in self:
            psi=a@c[ids]
            out[index]=(2*np.einsum('ij,ij->i',psi,psi)).reshape(shape)
        return out.ravel()

    def potential(self,weighted):
        """Assemble the symmetric matrix for a signed quadrature weight."""
        w=np.asarray(weighted)
        if w.size!=math.prod(self.shape) or np.iscomplexobj(w) or not np.isfinite(w).all():
            raise ValueError("Expected finite real weights on this grid")
        w=w.reshape(self.shape)
        out=np.zeros((self.nb,self.nb))
        for index,ids,a,shape in self:
            out[np.ix_(ids,ids)]+=a.T@(a*w[index].reshape(-1,1))
        return .5*(out+out.T)


class GammaBatches(LocalGrid):
    """Bounded storage. One MPI rank owns whole x planes, no boundary padding."""
    def __init__(self,raw,cutoff=1e-14,tile=(8,8,16)):
        self.raw=raw
        self.cutoff=_check_cutoff(cutoff)
        self.nb=int(raw.nb)
        _,ny,nz=raw.grid
        if raw.start%(ny*nz) or raw.stop%(ny*nz) or raw.start>=raw.stop:
            raise ValueError("Local batches need complete x planes")
        self.shape=(len(raw.x),ny,nz)
        if len(tile)!=3 or any(type(k)!=int or k<=0 for k in tile):
            raise ValueError("Expected three positive batch dimensions")
        def plan(axis,width):
            for start in range(0,len(axis),width):
                sl=slice(start,start+width)
                arr=axis[sl]
                yield sl,np.max(np.abs(arr),axis=0)
        self.axes=[list(plan(a,n)) for a,n in zip((raw.x,raw.y.transpose(1,0,2),
                                                    raw.z.transpose(2,0,1)),tile)]
        self._reset()

    def __iter__(self):
        raw=self.raw
        self._reset()
        # Extra ulps on positive sums keep the envelope conservative near
        # the screening boundary. Zero means keep all columns unconditionally.
        guard=1+np.finfo(float).eps*(8+raw.x.shape[2]*2)
        for i,ex in self.axes[0]:
            for j,ey in self.axes[1]:
                raw.check()
                xy=ex*ey
                for k,ez in self.axes[2]:
                    bound=np.einsum('ir,ir->i',xy,ez)*guard
                    ids=np.flatnonzero(bound>self.cutoff) if self.cutoff else np.arange(self.nb)
                    loss=bound[bound<=self.cutoff].max(initial=0.)
                    x,y,z=raw.x[i][:,ids,:],raw.y[ids,j,:],raw.z[ids,:,k]
                    shape=(len(x),y.shape[1],z.shape[2])
                    points=math.prod(shape)
                    self._record(points,ids,loss)
                    factors=x.transpose(1,0,2)[:,:,None,:]*y[:,None,:,:]
                    a=(factors.reshape(len(ids),shape[0]*shape[1],y.shape[2])@z).reshape(len(ids),points).T
                    yield (i,j,k),ids,a,shape


    def estimate(self):
        # Reject dense boxes before building a single 3D orbital block.
        work=[]
        for i in range(17):
            x,y,z=(a[(i*k)%len(a)][1] for a,k in zip(self.axes,(1,7,11)))
            bound=np.einsum('ir,ir,ir->i',x,y,z)
            work.append((np.count_nonzero(bound>self.cutoff)/self.nb)**2)
        return float(np.mean(work))


class MolecularBatches(LocalGrid):
    """Adaptive median cuts. Cache compact columns only if they fit the budget."""
    def __init__(self,mol,coords,cutoff=1e-14,batch=384,cache_bytes=0,check=lambda:None):
        self.mol=mol
        self.coords=np.asarray(coords,dtype=float)
        if self.coords.ndim!=2 or self.coords.shape[1]!=3 or not np.isfinite(self.coords).all() or not len(coords):
            raise ValueError("Expected points in Bohr")
        if type(batch)!=int or batch<1 or cache_bytes<0:
            raise ValueError("Invalid quadrature budget")
        self.cutoff=_check_cutoff(cutoff)
        self.check=check
        self.nb=int(mol.nao_nr())
        self.shape=(len(coords),)
        self.cache={}
        self.space=cache_bytes
        self.blocks=[]
        def split(ii):
            if len(ii)<=batch:
                self.blocks.append(ii)
                return
            v=self.coords[ii]
            dim=np.ptp(v,axis=0).argmax()
            mid=len(ii)//2
            order=ii[np.argpartition(v[:,dim],mid)]
            split(order[:mid])
            split(order[mid:])
        split(np.arange(len(coords)))
        self._reset()

    def __iter__(self):
        self._reset()
        for n,ii in enumerate(self.blocks):
            self.check()
            if n in self.cache:
                ids,a,loss=self.cache[n]
            else:
                values=self.mol.eval_gto('GTOval',self.coords[ii])
                bound=np.max(np.abs(values),axis=0)
                ids=np.flatnonzero(bound>self.cutoff) if self.cutoff else np.arange(self.nb)
                loss=bound[bound<=self.cutoff].max(initial=0.)
                a=values[:,ids]
                if a.nbytes+ids.nbytes<=self.space:
                    self.cache[n]=ids,a,loss
                    self.space-=a.nbytes+ids.nbytes
            self._record(len(ii),ids,loss)
            yield ii,ids,a,(len(ii),)


def molecular_lda(mf,cutoff,cache_bytes,check):
    """Closed-shell LDA quadrature for geometry search. Keep the full J/K path."""
    from pyscf.dft import libxc
    if not libxc.xc_type(mf.xc)=='LDA' or mf.mol.spin!=0:
        raise ValueError('Local integration currently requires closed-shell LDA')
    mf.grids.build()
    grids=mf.grids
    grid=MolecularBatches(mf.mol,grids.coords,cutoff,cache_bytes=cache_bytes,check=check)
    def integrate(mol,g,xc,dms,*args,**kw):
        if mol is not mf.mol or g is not grids or dms.ndim!=2 or np.iscomplexobj(dms):
            raise ValueError('Unsupported density or changed geometry for local quadrature')
        d=np.asarray(dms)
        rho=np.empty(grid.shape)
        matrix=np.zeros_like(d)
        energy=0.
        for ix,ids,a,_ in grid:
            rho[ix]=np.einsum('ij,ij->i',a@d[np.ix_(ids,ids)],a)
        exc,v=libxc.eval_xc(xc,rho,spin=0,deriv=1)[:2]
        weights=grids.weights
        energy=np.dot(rho*weights,exc)
        matrix=grid.potential(weights*v[0])
        return float(np.dot(rho,weights)),float(energy),matrix
    mf._numint.nr_rks=integrate
    return grid
