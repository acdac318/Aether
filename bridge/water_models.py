"""Small-system rigid water reference energies and integration of supplied averages.

No sampling, phase selection, or implicit structure changes. Arrays use Å,
electronic charge, kJ/mol of simulation cells, and a row-vector lattice.
"""
import itertools
import math
import numpy as np
from scipy.special import erfc

COULOMB=1389.35457644382
R_KJ=.00831446261815324
# sigma, epsilon, q_H, d_OM. Both models have common OH and HOH.
PARAMS={'TIP4P/Ice':(3.1668,.8822,.5897,.1577),
        'TIP4P/2005':(3.1589,.7749,.5564,.1546)}
OH=.9572
THETA=math.radians(104.52/2)


def _require(ok,msg):
    if not ok: raise ValueError(msg)


def _unit(a):
    s=np.linalg.norm(a,axis=-1,keepdims=True)
    _require(np.all(s>1e-10),'Degenerate water orientation')
    return a/s


def _validate(x):
    x=np.asarray(x,float)
    _require(x.ndim==3 and x.shape[1:]==(3,3) and 1<=len(x)<=64 and np.isfinite(x).all(),
             'Supply up to 64 unwrapped O,H,H coordinates per cell')
    return x


def rigidify(x):
    """Explicit projection with fixed O, plane and H–O–H bisector."""
    x=_validate(x)
    a,b=_unit(x[:,1:]-x[:,:1]).transpose(1,0,2)
    u=OH*math.cos(THETA)*_unit(a+b)
    v=OH*math.sin(THETA)*_unit(a-b)
    return x[:,:1]+np.stack([np.zeros_like(u),u+v,u-v],axis=1)


def waters_from_geometry(geometry):
    """Read an ice_rules result, preserving the original O–H vectors."""
    atoms=geometry['atoms']
    n=len(atoms)//3
    _require([r['el'] for r in atoms]==['O']*n+['H']*(2*n),'Expected O first, then H pairs')
    v=np.array([[r[k] for k in 'xyz'] for r in atoms])
    return _validate(np.concatenate([v[:n,None,:],v[n:].reshape(n,2,3)],axis=1))


def _images(a,radius,margin):
    b=np.ceil(radius*np.linalg.norm(np.linalg.inv(a),axis=0)+margin).astype(int)
    _require(np.all(b>=0) and math.prod(2*int(n)+1 for n in b)<=1000000,'Too many images')
    return np.array(list(itertools.product(*(range(-n,n+1) for n in b))))@a


def energy(x,cell=None,model='TIP4P/Ice',alpha=.35,real_cut=16.,g_cut=4.3,lj_cut=12.):
    """Rigid molecular energies. Tin-foil Ewald in 3D or isolated direct sum."""
    x=_validate(x)
    _require(np.max(abs(x-rigidify(x)))<1e-6,'Require rigid geometry. Apply rigidify explicitly.')
    _require(model in PARAMS,'Unknown rigid-water model')
    sigma,eps,qh,om=PARAMS[model]
    o=x[:,0]
    m=o+om*_unit(x[:,1:].mean(axis=1)-o)
    r=np.stack([m,x[:,1],x[:,2]],axis=1).reshape(-1,3)
    q=np.tile([-2*qh,qh,qh],len(x))
    qij=np.outer(q,q)
    intra=np.equal.outer(np.arange(len(r))//3,np.arange(len(r))//3)
    periodic=cell is not None
    if periodic:
        a=np.asarray(cell,float)
        _require(a.shape==(3,3) and np.isfinite(a).all() and np.linalg.det(a)>1.,'Invalid cell')
        _require(.01<alpha<3 and 0<real_cut<100 and 0<g_cut<30 and 0<lj_cut<100,'Invalid Ewald or LJ controls')
        inv=np.linalg.inv(a)
        # Recenter O and carry both hydrogens with it. An image shell extends
        # by two site offsets to include all charged pairs inside real_cut.
        shift=np.floor(o@inv)@a
        o=o-shift
        r=r-np.repeat(shift,3,axis=0)
        images=_images(a,max(lj_cut,real_cut+2*OH),1.)
    else:
        images=[np.zeros(3)]
    electro=lj=0.
    oo=o[:,None]-o
    rr=r[:,None]-r
    for vec in images:
        zero=not vec.any()
        d=np.linalg.norm(oo+vec,axis=2)
        mask=~np.eye(len(o),dtype=bool) if zero else np.ones_like(d,dtype=bool)
        if periodic:mask&=d<=lj_cut
        _require(np.all(d[mask]>1e-6),'Oxygen sites overlap')
        z=(sigma/d[mask])**6
        lj+=2*eps*np.sum(z*(z-1))
        d=np.linalg.norm(rr+vec,axis=2)
        mask=~intra if zero else np.ones_like(d,dtype=bool)
        if periodic:mask=mask&(d<=real_cut)
        _require(np.all(d[mask]>1e-6),'Charge sites overlap')
        v=qij[mask]/d[mask]
        electro+=.5*np.sum(v*erfc(alpha*d[mask]) if periodic else v)
    if periodic:
        # The reciprocal sum includes self terms and intramolecular pairs.
        # Remove erf/r for the latter. The real-space sum already omits erfc/r.
        from scipy.special import erf
        electro-=alpha/math.sqrt(math.pi)*(q@q)
        pairs=np.triu(intra,1)
        d=np.linalg.norm(rr[pairs],axis=1)
        electro-=np.sum(qij[pairs]*erf(alpha*d)/d)
        g=_images(2*np.pi*inv.T,g_cut,0.)
        g2=np.einsum('ij,ij->i',g,g)
        use=(g2>0)&(g2<=g_cut**2)
        g,g2=g[use],g2[use]
        for j in range(0,len(g),1024):
            t=g2[j:j+1024]
            sf=np.exp(1j*g[j:j+1024]@r.T)@q
            electro+=2*math.pi/np.linalg.det(a)*np.sum(abs(sf)**2*np.exp(-t/(4*alpha**2))/t)
    return dict(model=model,waters=len(o),energyKJmol=float(lj+COULOMB*electro),ljKJmol=float(lj),
                coulombKJmol=float(COULOMB*electro),boundary='3D tin-foil' if periodic else 'isolated',
                ljTailIncluded=False)


def integrate(grid,means,covariance=None,*,coordinate='lambda',temperature=None,sites=None):
    """Integrate ⟨dU/dλ⟩ dλ or −⟨K⟩ d ln(M), including any supplied covariance.

    Mass means are total quantum kinetic energies for substituted sites.
    Optional classical subtraction assumes unconstrained Cartesian sites.
    Covariance is the covariance of the estimated means across windows.
    """
    x,y=np.asarray(grid,float),np.asarray(means,float)
    _require(x.ndim==1 and x.shape==y.shape and len(x)>=2 and np.isfinite(x).all()
             and np.isfinite(y).all() and np.all(np.diff(x)>0),'Require finite increasing integration windows')
    if coordinate=='mass':
        _require(x[0]>0,'Positive masses required')
        x=np.log(x/x[0])
        if temperature is not None or sites is not None:
            _require(type(sites) is int and sites>0 and type(temperature) in (float,int)
                     and np.isfinite(temperature) and temperature>0,'Specify temperature and unconstrained site count')
            y=y-1.5*sites*R_KJ*temperature
        y=-y
    else:
        _require(coordinate=='lambda' and x[0]==0 and x[-1]==1 and temperature is None and sites is None,
                 'For lambda integrate 0 to 1 without a kinetic correction')
    w=np.zeros_like(x)
    w[1:]+=np.diff(x)/2
    w[:-1]+=np.diff(x)/2
    error=None
    if covariance is not None:
        c=np.asarray(covariance,float)
        _require(c.shape==(len(x),len(x)) and np.isfinite(c).all() and np.allclose(c,c.T)
                 and np.linalg.eigvalsh(c).min()>=-1e-12,'Invalid covariance of means')
        error=math.sqrt(max(0,float(w@c@w)))
    coarse=None
    if len(x)>=5 and len(x)%2:
        coarse=float(np.sum(np.diff(x[::2])*(y[::2][:-1]+y[::2][1:])/2))
    value=float(w@y)
    return dict(coordinate=coordinate,deltaFreeEnergyKJmol=value,statisticalSEKJmol=error,
                trapezoidRefinementKJmol=None if coarse is None else value-coarse,
                removedClassicalTerm=temperature is not None,windows=len(x))
