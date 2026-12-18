"""Free-space Coulomb environment. Coordinates in bohr, charges in e, atomic units."""
import json
import sys
import time
import numpy as np
from scipy.spatial.distance import cdist


def _array(x, shape):
    a=np.asarray(x)
    if a.dtype.kind not in 'iuf' or a.shape!=shape or not np.isfinite(a).all() or np.max(abs(a.astype(float)))>1e8:
        raise ValueError('Provide finite real arrays of the right shape and scale')
    return np.array(a,dtype=float,copy=True)


def _points(data):
    a=np.asarray(data)
    if a.ndim!=2 or not 1<=len(a)<=1000000:
        raise ValueError('Expected 1 to 1000000 Cartesian points')
    return _array(a,(len(a),3))


def _exact(x,s,q):
    # Chunk the source dimension. Subtract the same origin before computing
    # E=x sum(q/r^3) - sum(s q/r^3) to reduce translation-related cancellation.
    out=np.zeros((len(x),4))
    origin=x[0]
    for k in range(0,len(s),4096):
        y=s[k:k+4096]
        d=cdist(x,y)
        minimum=d.min()
        if minimum<1.e-8:raise ValueError('Probe coincides with a source or lies within 1e-8 bohr')
        np.reciprocal(d,out=d)
        charge=q[k:k+4096]
        out[:,0]+=d@charge
        d*=d*d
        d*=charge
        if np.max(abs(x-origin))>100*minimum:
            # Heterogeneous length scales can erase a tiny field displacement
            # when subtracting two origin-shifted contractions.
            for j in range(3):
                out[:,j+1]+=np.einsum('ij,ij->i',d,x[:,j,None]-y[:,j])
        else:
            out[:,1:]+=np.sum(d,axis=1)[:,None]*(x-origin)-d@(y-origin)
    return out


def _moments(a,w):
    eye=np.eye(3)
    r2=np.einsum('ij,ij->i',a,a)
    h=a*w[:,None]
    dip=h.sum(axis=0)
    quad=1.5*(h.T@a)-eye*(.5*(w@r2))
    v=h.T@r2
    octu=2.5*np.einsum('ni,nj,nk->ijk',h,a,a)
    octu-=.5*(v[:,None,None]*eye+v[None,:,None]*eye[:,None,:]+v[None,None,:]*eye[:,:,None])
    return (w.sum(),dip,quad,octu)


class EnvironmentTree:
    """Immutable source geometry. Reuse an instance for multiple probe clouds."""
    def __init__(self,sources,charges,leaf=64):
        if type(leaf) is not int or not 16<=leaf<=4096:raise ValueError('Invalid leaf size')
        s=_points(sources)
        q=_array(charges,(len(s),))
        if np.max(abs(q))>1000:raise ValueError('Charge above 1000 e')
        self._s,self._q=s,q
        centers=[];ranges=[];children=[];radii=[];tails=[];moments=[]
        def split(i,j):
            y=s[i:j];w=q[i:j]
            lo=y.min(axis=0);hi=y.max(axis=0);c=(lo+hi)*.5
            a=y-c
            r2=np.einsum('ij,ij->i',a,a)
            index=len(centers)
            centers.append(c);ranges.append((i,j));radii.append(np.sqrt(r2.max()))
            tails.append(abs(w)@(r2*r2));moments.append(_moments(a,w));children.append((-1,-1))
            if j-i>leaf and r2.max()>0.:
                mid=(i+j)//2
                order=np.argpartition(y[:,(hi-lo).argmax()],mid-i)
                y[:]=y[order];w[:]=w[order]
                children[index]=(split(i,mid),split(mid,j))
            return index
        split(0,len(s))
        self._ranges=ranges
        self._centers,self._radii,self._tails,self._children=map(np.asarray,(centers,radii,tails,children))
        self._moments=tuple(map(np.asarray,zip(*moments)))

    def _plan(self,x,tol,near):
        # A bounding sphere includes every probe in this block.
        c=(x.max(axis=0)+x.min(axis=0))*.5
        radius=np.linalg.norm(x-c,axis=1).max()
        nodes=np.array([0]);exact=[]
        while len(nodes):
            d=np.linalg.norm(self._centers[nodes]-c,axis=1)-radius
            a=self._radii[nodes]
            open_=d-a<=max(near,1.e-8)
            safe=np.where(open_,1.,d)
            z=np.where(open_,0.,a/safe)
            # Absolute Legendre tails from degree four; vector norm bound.
            g=self._tails[nodes]/safe**5
            error=np.column_stack([g/(1-z),g/safe*(15-24*z+10*z*z)/(1-z)**3])
            error[open_]=0
            bounds=error.sum(axis=0)
            if np.any(bounds>tol):
                # Remove the highest residuals first, even for neutral cells.
                score=(error/tol).max(axis=1)
                order=np.argsort(score)
                over=(np.cumsum(error[order],axis=0)>tol*.95).any(axis=1)
                open_[order[over]]=True
            if not open_.any():return nodes,exact,bounds
            refine=nodes[open_]
            leaf=self._children[refine,0]<0
            exact.extend(self._ranges[k] for k in refine[leaf])
            nodes=np.concatenate([nodes[~open_],self._children[refine[~leaf]].ravel()])
        return nodes,exact,np.zeros(2)

    def _far(self,x,nodes):
        out=np.zeros((len(x),4))
        for start in range(0,len(nodes),128):
            ids=nodes[start:start+128]
            q,p,Q,O=(t[ids] for t in self._moments)
            u=x[:,None,:]-self._centers[ids]
            inv=1/np.sqrt(np.einsum('tni,tni->tn',u,u))
            u*=inv[:,:,None]
            p1=np.einsum('ni,tni->tn',p,u)
            q2=np.einsum('nij,tnj->tni',Q,u)
            o3=np.einsum('nijk,tnj,tnk->tni',O,u,u)
            t0=q*inv
            t1=p1*inv**2
            t2=np.einsum('tni,tni->tn',q2,u)*inv**3
            t3=np.einsum('tni,tni->tn',o3,u)*inv**4
            out[:,0]+=(t0+t1+t2+t3).sum(axis=1)
            out[:,1:]+=np.einsum('tn,tni->ti',(t0+3*t1+5*t2+7*t3)*inv,u)
            out[:,1:]-=inv**3@p+2*np.einsum('tn,tni->ti',inv**4,q2)+3*np.einsum('tn,tni->ti',inv**5,o3)
        return out

    def _local(self,x,tol,near):
        # For a compact probe cloud, a single local expansion is cheaper
        # and often tighter than visiting every source cell for every probe.
        if len(x)<64:return None
        c=(x.max(axis=0)+x.min(axis=0))*.5
        a=x-c
        radius=np.linalg.norm(a,axis=1).max()
        if radius*8>=self._radii[0]:return None
        s=self._s-c
        d=np.linalg.norm(s,axis=1)
        ids=np.flatnonzero(d>radius+max(near,1.e-8))
        if not len(ids):return None
        ids=ids[np.argsort(-d[ids])]
        inv=1/d[ids]
        z=radius*inv
        g=abs(self._q[ids])*inv**5
        # Local regular solid harmonics scale as r^l. Their gradient
        # norm is bounded by l(l+3)/2 * r^(l-1).
        errors=np.column_stack([g*radius**4/(1-z),
                               g*radius**3*(14-22*z+9*z*z)/(1-z)**3])
        sums=errors.cumsum(axis=0)
        n=int(np.sum((sums<=tol*.99).all(axis=1)))
        if n<len(s)*.15 or not n:return None
        far=ids[:n]
        h=s[far]*inv[:n,None]**2
        w=self._q[far]*inv[:n]
        q,p,Q,O=_moments(h,w)
        q2=a@Q
        o3=np.einsum('ijk,nj,nk->ni',O,a,a)
        out=np.empty((len(x),4))
        out[:,0]=q+a@p+np.einsum('ij,ij->i',a,q2+o3)
        out[:,1:]=-p-2*q2-3*o3
        close=np.ones(len(s),dtype=bool)
        close[far]=False
        if close.any():
            near_sources,near_charges=self._s[close],self._q[close]
            for i in range(0,len(x),192):
                out[i:i+192]+=_exact(x[i:i+192],near_sources,near_charges)
        return out,np.broadcast_to(sums[n-1],(len(x),2)).copy(),int(close.sum())*len(x),n

    def evaluate(self,probes,potential_tol=1.e-4,field_tol=1.e-5,near=4.,direct=False):
        for v in (potential_tol,field_tol,near):
            if type(v) not in (int,float) or not np.isfinite(v) or not 0<=v<=1e8:
                raise ValueError('Invalid tolerance or near radius')
        if type(direct) is not bool:raise ValueError('direct must be a boolean')
        x=_points(probes);out=np.empty((len(x),4));err=np.zeros((len(x),2))
        tol=np.array([potential_tol,field_tol])
        count=far=0
        start=time.perf_counter()
        def visit(ids):
            nonlocal count,far
            y=x[ids]
            if len(y)>192:
                mid=len(y)//2
                perm=np.argpartition(y[:,np.ptp(y,axis=0).argmax()],mid)
                visit(ids[perm[:mid]]);visit(ids[perm[mid:]]);return
            if direct or tol.min()==0.:
                out[ids]=_exact(y,self._s,self._q)
                count+=len(ids)*len(self._q)
                return
            nodes,ranges,err[ids]=self._plan(y,tol,near)
            out[ids]=self._far(y,nodes)
            far+=len(nodes)*len(y)
            if ranges:
                direct_ids=np.concatenate([np.arange(i,j) for i,j in ranges])
                out[ids]+=_exact(y,self._s[direct_ids],self._q[direct_ids])
                count+=len(ids)*len(direct_ids)
        local=None if direct or tol.min()==0. else self._local(x,tol,near)
        local_sources=0
        if local is None:visit(np.arange(len(x)))
        else:out,err,count,local_sources=local
        if not np.isfinite(out).all():raise ArithmeticError('Non-finite Coulomb result')
        return dict(potential=out[:,0],field=out[:,1:],truncation=err,
                    directPairs=count,multipolePairs=far,localSources=local_sources,treeNodes=len(self._ranges),
                    elapsedSeconds=time.perf_counter()-start)


def main():
    job=json.loads(sys.stdin.buffer.read(64*1024**2+1).decode('utf-8-sig'))
    if type(job) is not dict or set(job)-{'sources','charges','probes','potential_tol','field_tol','near','direct','leaf'}:
        raise ValueError('Unexpected input')
    if len(job['sources'])*len(job['probes'])>2_000_000_000:raise ValueError('Split probe batches')
    tree=EnvironmentTree(job.pop('sources'),job.pop('charges'),job.pop('leaf',64))
    print(json.dumps(tree.evaluate(**job),default=lambda a:a.tolist(),allow_nan=False))


if __name__=='__main__':
    try:main()
    except Exception as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)
