"""Equilibrium transport from supplied jumps, unwrapped paths or scattering rates.

No rate generation or empirical fit. All arrays have explicit physical units.
"""
import math
import numpy as np

_KB = 1.380649e-23
_E = 1.602176634e-19


def _require(test, msg):
    if not test:
        raise ValueError(msg)


def _real(a, ndim):
    a = np.asarray(a)
    _require(a.ndim==ndim and a.size and a.dtype.kind in 'uif' and np.isfinite(a).all(),
             f'Expected a finite real rank-{ndim} array')
    return a.astype(float,copy=False)


def _positive(x):
    _require(type(x) in (float,int) and math.isfinite(x) and x>0, 'Expected a positive finite scalar')


def _balance(w, rates):
    pair = w[:, None]*rates
    np.fill_diagonal(pair, 0.)
    _require(np.allclose(pair,pair.T,rtol=1.e-10,atol=0.), 'Violation of detailed balance')
    return (pair+pair.T)*.5


def vacancy_transport(states, jumps, *, stationary=None, tilt_per_A=.001):
    """Tracer tensor for reversible additive continuous-time Markov jumps.

    The state labels may be any distinct hashable objects. Each event has
    source, target, id, reverse, displacementA (a vector) and ratePerS.
    Optional multiplicity multiplies the single-event rate. Keep individual
    transitions if the tracer increments differ, including self jumps.
    """
    from scipy.sparse.csgraph import connected_components
    from scipy.linalg import eigh
    _positive(tilt_per_A)
    labels = list(states)
    n = len(labels)
    _require(0<n<=512 and len(set(labels))==n, 'Use 1–512 distinct state labels')
    indices = {s:i for i,s in enumerate(labels)}
    edges = list(jumps)
    lookup = {e['id']:k for k,e in enumerate(edges)}
    _require(0<len(lookup)==len(edges), 'Supply at least one jump with distinct ids')
    displacement = _real([e['displacementA'] for e in edges],2)
    d = displacement.shape[1]
    _require(d<=12, 'At most twelve coordinates for dense curvature verification')
    _require(all(type(e.get('multiplicity',1)) is int and e.get('multiplicity',1)>0 for e in edges),
             'Invalid jump multiplicity')
    rate = _real([e['ratePerS']*e.get('multiplicity',1) for e in edges],1)
    _require(np.all(rate>0),'Omit inactive edges')
    start = np.asarray([indices[e['source']] for e in edges])
    stop = np.asarray([indices[e['target']] for e in edges])
    generator = np.zeros((n,n))
    np.add.at(generator,(start,stop),rate)
    _require(connected_components(generator,directed=True,connection='strong')[0]==1,
             'Supply a single irreducible communicating class')
    outgoing = generator.sum(axis=1)
    generator -= np.diag(outgoing)
    scale = outgoing.max()
    if stationary is None:
        # Fix the probability normalization in a dimensionless linear system.
        w = np.linalg.solve(generator.T/scale+1.,np.ones(n))
    else:
        w = _real(stationary,1)
    _require(w.shape==(n,) and np.min(w)>0 and abs(w.sum()-1.)<1.e-10, 'Invalid stationary weights')
    for i,e in enumerate(edges):
        j = lookup.get(e['reverse'])
        _require(j is not None and edges[j]['reverse']==e['id'] and start[i]==stop[j] and stop[i]==start[j]
                 and np.allclose(displacement[i],-displacement[j],rtol=0,atol=1.e-12)
                 and math.isclose(w[start[i]]*rate[i], w[start[j]]*rate[j],rel_tol=1.e-10),
                 'Inconsistent reverse edge or equilibrium flux')
    _balance(w,generator)
    drift = np.zeros((n,d))
    np.add.at(drift,start,(rate/scale)[:,None]*displacement)
    phi = np.linalg.solve(-generator/scale+w[None,:],drift)
    jumps_corrected = displacement+phi[stop]-phi[start]
    tensor = .5*(jumps_corrected.T * (w[start]*rate)) @ jumps_corrected
    def tilted(q):
        l = -np.diag(outgoing/scale).astype(complex)
        np.add.at(l,(start,stop),rate/scale*np.exp(1j*(displacement@q)))
        s = np.sqrt(w)
        op = s[:,None]*l/s
        return float(eigh((op+op.T.conj())*.5,subset_by_index=[n-1,n-1],eigvals_only=True)[0])*scale
    def curvature(step):
        out = np.empty_like(tensor)
        q = step*np.eye(d)
        for i in range(d):
            out[i,i] = -tilted(q[i])/step**2
            for j in range(i):
                out[i,j] = out[j,i] = (tilted(q[i]-q[j])-tilted(q[i]+q[j]))/(4*step**2)
        return out
    coarse, fine = curvature(tilt_per_A),curvature(tilt_per_A*.5)
    return dict(states=labels, jumps=edges, stationary=w, generatorPerS=generator, correctorA=phi,
                diffusionA2PerS=tensor, tiltedA2PerS=fine, coarseTiltedA2PerS=coarse,
                tiltPerA=tilt_per_A, maxAbsoluteDifference=float(abs(fine-tensor).max()))


def displacement_transport(paths_A, species, charges_e, lag_steps, *, dt_fs, temperature_K,
                           volume_A3, frame='laboratory', masses=None):
    """Finite-lag Einstein tensors from already unwrapped replica paths [r,t,a,3].

    SI conductivity uses a total-charge displacement per replica per time
    origin. Uncertainty is the standard error over replicas, not over the
    correlated overlapping origins within a replica.
    """
    for value in (dt_fs,temperature_K,volume_A3):
        _positive(value)
    x = _real(paths_A,4)
    nr,nt,na,nd = x.shape
    labels = list(species)
    _require(len(labels)==na and nd==3 and 0<na<=1000000 and frame in ('laboratory','center-of-mass'),
             'Expected Cartesian paths and atom labels in a supported frame')
    kinds = list(dict.fromkeys(labels))
    _require(len(kinds)<=256,'Too many species for dense collective tensor')
    q = _real([charges_e[k] for k in kinds],1)
    groups = [np.nonzero([s==k for s in labels])[0] for k in kinds]
    counts = np.array([len(g) for g in groups])
    _require(abs(q@counts)<1.e-9, 'The cell must be charge neutral')
    if frame=='center-of-mass':
        mass = _real(masses,1)
        _require(mass.shape==(na,) and np.min(mass)>0, 'Provide one positive mass per atom')
        mass = mass/mass.sum()
    def summarize(y):
        return dict(mean=y.mean(0),replicaSE=y.std(0,ddof=1)/math.sqrt(nr) if nr>1 else None)
    lags = []
    for k in lag_steps:
        _require(type(k) is int and 0<k<nt,'Choose integer time lags inside the trajectory')
        delta = x[:,k:]-x[:,:-k]
        if frame=='center-of-mass':
            delta -= np.einsum('rtai,a->rti',delta,mass)[:,:,None,:]
        totals = np.stack([delta[:,:,g,:].sum(2) for g in groups],axis=2)
        scale = .5e-5/((nt-k)*k*dt_fs)  # Å²/fs to m²/s, divide by two
        cross = np.einsum('rtai,rtbj->raibj',totals,totals)*scale
        tracer = np.stack([np.einsum('rtai,rtaj->rij',delta[:,:,g,:],delta[:,:,g,:])*scale/len(g)
                           for g in groups],axis=1)
        charge = np.einsum('raibj,a,b->rij',cross,q,q)
        sigma = charge*(_E**2/(_KB*temperature_K*volume_A3*1.e-30))
        lags.append(dict(lagFs=k*dt_fs,originsPerReplica=nt-k,collectiveM2PerS=summarize(cross),
                         tracerM2PerS=summarize(tracer), conductivitySPerM=summarize(sigma),
                         summedDisplacementA=totals))
    _require(lags,'At least one lag is required')
    return dict(species=kinds,counts=counts,frame=frame,replicas=nr,chargesE=q,
                temperatureK=temperature_K,volumeA3=volume_A3,lags=lags)


def conductivity(velocities_m_s, rates_per_s, occupations, weights, *, temperature_K, volume_A3,
                 spin_factor=2):
    """Conductivity from supplied linearized scattering rates on active states.

    rates[i,j] is the rate from i to j including the final quadrature weight.
    occupations are Fermi probabilities *per spin*. Initial state quadrature
    weights repeat for each band, and are normalized over k, not all states.
    """
    from scipy.sparse.csgraph import connected_components
    for value in (temperature_K,volume_A3):
        _positive(value)
    v = _real(velocities_m_s,2)
    r = _real(rates_per_s,2)
    f,w = _real(occupations,1),_real(weights,1)
    n = len(f)
    _require(spin_factor in (1,2) and 1<=n<=2048 and r.shape==(n,n) and v.shape==(n,3)
             and w.shape==(n,) and np.min(r)>=0 and np.min(w)>0 and np.max(w)<=1
             and np.min(f)>0 and np.max(f)<1,'Use finite active states with 0 < f < 1')
    p = w*f*(1-f)
    flux = _balance(p,r)
    outgoing = r.sum(1)
    factor = spin_factor*_E**2/(_KB*temperature_K*volume_A3*1.e-30)
    def tensor(length):
        if length is None:
            return None
        s = factor*(v.T*p)@length
        _require(np.isfinite(s).all() and np.max(abs(s-s.T))<=1.e-8*np.max(abs(s)),
                 'Ill-conditioned conductivity')
        return .5*(s+s.T)
    serta = tensor(v/outgoing[:,None]) if np.all(outgoing>0) else None
    # In-scattering exactly removes diagonal (pure forward) transitions.
    laplacian = np.diag(flux.sum(1))-flux
    operator = laplacian/p[:,None]
    nc,labels = connected_components(flux,directed=False)
    length = np.zeros_like(v)
    undamped = []
    for idx in range(nc):
        i = np.where(labels==idx)[0]
        rhs = p[i,None]*v[i]
        if np.max(abs(rhs.sum(0)))>1.e-10*np.sum(abs(rhs)):
            undamped.append(i.tolist())
            continue
        if len(i)==1:
            continue
        a = laplacian[np.ix_(i,i)]
        u = p[i]/p[i].sum()
        length[i] = np.linalg.solve(a+a.max()*np.outer(u,u),rhs)
    return dict(transportSPerM=tensor(None if undamped else length), sertaSPerM=serta,
                undampedComponents=undamped, operatorPerS=operator, outScatteringPerS=outgoing,
                stateCount=n,spinFactor=spin_factor,volumeA3=volume_A3,temperatureK=temperature_K)
