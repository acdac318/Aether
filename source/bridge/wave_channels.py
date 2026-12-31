"""Two Jacobi radii with Dirichlet walls, explicit angular subspace and coupled states.

One common coordinate system. The DVR angular and radial quadrature weights
are absorbed in amplitudes. Provide ab initio surfaces separately. No channel
probabilities, alignments or reaction energies are inferred from labels.
"""
import math
import numpy as np
from scipy import fft

if __package__:
    from . import observation_wave as _wave
else:
    import runpy
    from pathlib import Path
    from types import SimpleNamespace
    _wave = SimpleNamespace(**runpy.run_path(str(Path(__file__).with_name("observation_wave.py"))))

HBAR, KINETIC = _wave.HBAR, _wave.KINETIC


def radial(spec):
    """Interior samples in Å; the two supplied boundaries are Dirichlet nodes."""
    n = _wave._int(spec["points"], 2, "radial points")
    lo, hi = _wave._real(spec["min"],"radius"), _wave._real(spec["max"],"radius")
    if not 0 <= lo < hi:
        raise ValueError("Radial walls must satisfy 0 <= min < max")
    return lo+(hi-lo)/(n+1)*np.arange(1,n+1)


def _modes(spec):
    a = radial(spec)
    mass = _wave._real(spec["mass"],"mass")
    if mass <= 0:
        raise ValueError("Positive reduced masses in u required")
    k = np.arange(1,len(a)+1)*np.pi/(spec["max"]-spec["min"])
    return k, KINETIC/mass


def free_radial_spectrum(amplitudes, spec, *, axis=0, thresholdEV=0.):
    """Box sine-mode weights and bin-averaged free energies, not reactive yields."""
    k, t = _modes(spec)
    a = np.asarray(amplitudes,dtype=complex)
    axis = _wave._int(axis,0,"axis")
    if axis >= a.ndim or a.shape[axis]!=len(k) or not np.isfinite(a).all():
        raise ValueError("Invalid radial amplitudes")
    line = np.moveaxis(a,axis,0).reshape(len(k),-1)
    coeff = fft.dst(line,type=1,axis=0,norm="ortho",workers=1)
    p = (abs(coeff)**2).sum(axis=1)
    # Bin edge n+1/2. Attach the unsampled lower half-bin to the first bin.
    threshold = _wave._real(thresholdEV,"thresholdEV")
    edges = t*np.r_[0.,k+.5*k[0]]**2
    return dict(energyEV=threshold+t*k*k, edgesEV=threshold+edges,
                probabilities=p, densityPerEV=p/np.diff(edges))


def _surface(spec, channels, shape):
    axis = _wave._int(spec["axis"],0,"surface axis")
    if axis not in (0,1):
        raise ValueError("Surface axis must be 0 (R) or 1 (r)")
    other = shape[:axis]+shape[axis+1:]
    basis = []
    labels = []
    keys = set()
    for channel in channels:
        key = channel["id"]
        if not isinstance(key,str) or not key.strip() or key in keys:
            raise ValueError("Distinct channel IDs are required for each surface")
        keys.add(key)
        w = np.asarray(channel["state"],complex)
        if w.shape != other or not np.isfinite(w).all():
            raise ValueError("Channel state shape must match the unprojected axes")
        basis.append(w.ravel())
        labels.append(dict(id=key,thresholdEV=_wave._real(channel["thresholdEV"],"thresholdEV")))
    if not basis:
        raise ValueError("Provide channel states")
    bra = np.stack(basis).conj()
    mode = spec.get("orthogonalization","strict")
    transform = None
    if mode == "lowdin":
        if len({row["thresholdEV"] for row in labels}) != 1:
            raise ValueError("Use a separate Lowdin projection for each common threshold")
        gram = bra @ bra.conj().T
        if not np.isfinite(gram).all():
            raise ValueError("Nonfinite channel overlap")
        eig, vectors = np.linalg.eigh(gram)
        if eig[0] <= 1.e-10*eig[-1]:
            raise ValueError("Linearly dependent or ill-conditioned channel states")
        inv = (vectors / np.sqrt(eig)) @ vectors.conj().T
        bra = inv @ bra
        transform = dict(gram=gram, inverseSqrt=inv, conditionNumber=float(eig[-1]/eig[0]))
    elif mode != "strict":
        raise ValueError("Choose strict or lowdin channel orthogonalization")
    if not np.allclose(bra @ bra.conj().T,np.eye(len(basis)),atol=1.e-11,rtol=0):
        raise ValueError("Channel states on a surface must be orthonormal")
    sign = spec.get("normal",1)
    if sign not in (-1,1):
        raise ValueError("Choose surface normal +1 or -1")
    x = _wave._real(spec["positionA"],"positionA")
    return axis,x,sign,labels,bra,transform


def _surface_rows(spec, x, normal):
    if not spec["min"] < x < spec["max"]:
        raise ValueError("Position must lie strictly inside the radial walls")
    k,c = _modes(spec)
    z = k*(x-spec["min"])
    scale = math.sqrt(2/(spec["max"]-spec["min"]))
    # Multiply by the orthonormal sine transform only once. The surface
    # amplitudes use integral (Å^-1/2), not grid-site, radial normalization.
    phi = scale*np.stack([np.sin(z),normal*k*np.cos(z)])
    return fft.dst(phi,type=1,norm="ortho",axis=1,workers=1),2*c/HBAR


def propagate(axes, initial, potentialEV, *, j, l, dtFs, steps, angularBasis=None,
              totalJ=None, parity=None, surfaces=(), configurations=None,
              dipoleD=None, light=None, capEV=0., stride=1, weight=1.,
              memoryMiB=256, checkpoint=None):
    """Apply a symmetric kinetic/centrifugal/local splitting.

    initial shape is (R, r, angular DVR, electronic); each component is weighted
    by the square root of its cell volume. The wavefunction is normalized once,
    to the supplied incoherent weight. angularBasis[a,k] maps partial wave k
    with quantum numbers j[k], l[k] into DVR site a. totalJ, parity optionally
    check the triangle and (-1)^(j+l) selection rules. No implicit truncation.
    Electronic potentials/dipoles are Hermitian, broadcast over R, r, angle.
    CAP is a nonnegative diagonal width in eV. A checkpoint receives
    (time_fs, private_wavefunction_copy) after complete split steps.
    A surface may request orthogonalization="lowdin" for linearly independent
    nonorthogonal channel states of equal threshold. Currents then refer to
    orthonormal combinations. Dual coefficients expand the projection in the
    input states and must not be squared as independent probabilities.
    """
    if len(axes)!=2:
        raise ValueError("Require axes [R, r]")
    nsteps = _wave._int(steps,1,"steps")
    stride = _wave._int(stride,1,"stride")
    budget = _wave._int(memoryMiB,1,"memoryMiB")<<20
    dt = _wave._real(dtFs,"dtFs")
    weight = _wave._real(weight,"weight")
    if dt<=0 or not 0<weight<=1 or (checkpoint is not None and not callable(checkpoint)):
        raise ValueError("Require positive dtFs, 0 < weight <= 1 and a callable checkpoint")
    shape = np.shape(initial)
    if (len(shape)!=4 or min(shape)<1 or shape[:2]!=tuple(a["points"] for a in axes)
            or len(j)!=len(l) or len(j)!=shape[2]):
        raise ValueError("Require (R,r,angular,state) amplitudes matching both grids and j,l")
    J = None if totalJ is None else _wave._int(totalJ,0,"totalJ")
    if parity is not None and parity not in (-1,1):
        raise ValueError("Choose parity +1 or -1")
    for a,b in zip(j,l):
        a,b = _wave._int(a,0,"j"), _wave._int(b,0,"l")
        if J is not None and not abs(a-b)<=J<=a+b:
            raise ValueError("Angular momenta fail triangle rule")
        if parity is not None and (-1)**(a+b)!=parity:
            raise ValueError("Partial wave violates requested parity")
    m,n = shape[-2:]
    surfaces = list(surfaces)
    nframes = (nsteps+stride-1)//stride+1
    nchan = sum(len(s["channels"]) for s in surfaces)
    mixed = sum(len(s["channels"]) for s in surfaces if s.get("orthogonalization")=="lowdin")
    nr = 0 if configurations is None else len(configurations)
    estimate = (math.prod(shape)*16*(12+10*n+nr)+m*m*64+
                128*(nchan+1)**2+32*nchan*max(shape[:2])*m*n+
                nframes*(64*(nchan+n+nr+4)+32*mixed)+16*mixed*max(shape[:2])*m*n)
    if estimate>budget:
        raise ValueError("Reduce grid, channels, or history to fit memoryMiB")
    u = np.eye(m) if angularBasis is None else np.asarray(angularBasis,complex)
    if u.shape!=(m,m) or not np.allclose(u.conj().T@u,np.eye(m),atol=1.e-12,rtol=0):
        raise ValueError("Require a square unitary angular transform")
    psi = np.array(initial,dtype=np.complex128,copy=True)
    norm = np.linalg.norm(psi)
    if not 0<norm<math.inf:
        raise ValueError("Nonzero finite initial state required")
    psi *= math.sqrt(weight)/norm
    partitions = {} if configurations is None else _wave._regions(configurations,shape[:-1])
    def electronic(values,name):
        a = np.asarray(values,dtype=complex)
        if a.shape[-2:]!=(n,n):
            raise ValueError(name+" must have two electronic indices")
        np.broadcast_to(a,shape+(n,))
        return _wave._matrix(a,a.shape[:-2],n,name)
    v = electronic(potentialEV,"potentialEV")
    field,pulses = _wave._pulse_train(light)
    if pulses and dipoleD is None:
        raise ValueError("Dipole required for a pulse")
    mu = None if dipoleD is None else electronic(dipoleD,"dipoleD")
    if np.iscomplexobj(capEV):
        raise ValueError("CAP is the nonnegative width W, not -iW")
    cap = np.asarray(capEV,float)
    if cap.shape==shape[:-1]:
        cap = cap[...,None]
    width = np.broadcast_to(cap,shape)
    if np.any(width<0) or not np.isfinite(width).all():
        raise ValueError("Invalid CAP width")
    angle = dt/(2*HBAR)
    attenuation = np.exp(-angle*width)
    loss_factor = -np.expm1(-2*angle*width)
    local = _wave._unitary(v,angle)
    radius = [radial(spec) for spec in axes]
    (K,C),(k,c) = [_modes(spec) for spec in axes]
    T = C*K[:,None]**2+c*k[None,:]**2
    radial_step = np.exp(-2j*angle*T)[:,:,None,None]
    a,b = np.array(l,float),np.array(j,float)
    centrifugal = (C*a*(a+1)/radius[0][:,None,None]**2 +
                    c*b*(b+1)/radius[1][None,:,None]**2)
    rotate = np.exp(-1j*angle*centrifugal)[...,None]
    adj = u.conj().T
    probes = []
    records = []
    for spec in surfaces:
        axis,x,sign,labels,bra,transform = _surface(spec,spec["channels"],shape)
        rows,factor = _surface_rows(axes[axis],x,sign)
        probes.append((axis,bra,rows,factor))
        records.append(dict(axis=axis,positionA=x,normal=sign,channels=labels,
                            value=np.empty((nframes,len(labels)),complex),
                            normalDerivative=np.empty((nframes,len(labels)),complex),
                            currentPerFs=np.empty((nframes,len(labels)))))
        if transform is not None:
            records[-1].update(orthogonalization="lowdin", **transform,
                               dualValue=np.empty((nframes,len(labels)),complex),
                               dualNormalDerivative=np.empty((nframes,len(labels)),complex))
    times = np.empty(nframes)
    population = np.empty((nframes,n))
    lost = np.empty(nframes)
    config = {name:np.empty(nframes) for name in partitions}
    def save(i,t,loss):
        times[i],lost[i] = t,loss
        probability = abs(psi)**2
        population[i] = probability.sum(axis=(0,1,2))
        for name,w in partitions.items():
            config[name][i] = np.sum(w*probability.sum(axis=-1))
        for out,(axis,bra,rows,factor) in zip(records,probes):
            plane = rows @ np.moveaxis(psi,axis,0).reshape(shape[axis],-1)
            val,deriv = plane @ bra.T
            out["value"][i],out["normalDerivative"][i] = val,deriv
            out["currentPerFs"][i] = factor*(val.conj()*deriv).imag
            if "inverseSqrt" in out:
                out["dualValue"][i] = out["inverseSqrt"] @ val
                out["dualNormalDerivative"][i] = out["inverseSqrt"] @ deriv
        if checkpoint is not None:
            checkpoint(t,psi.copy())
    loss = 0.
    save(0,0.,loss)
    i = 1
    for step in range(1,nsteps+1):
        op = (_wave._unitary(v-_wave.DEBYE*field((step-.5)*dt)*mu,angle) if pulses else local)
        loss += np.sum(abs(psi)**2*loss_factor)
        psi *= attenuation
        psi = (op@psi[...,None])[...,0]
        psi = (adj@psi)*rotate
        psi = fft.dstn(psi,type=1,axes=(0,1),norm="ortho",workers=1)
        psi *= radial_step
        psi = fft.idstn(psi,type=1,axes=(0,1),norm="ortho",workers=1)
        psi = u@(rotate*psi)
        psi = (op@psi[...,None])[...,0]
        loss += np.sum(abs(psi)**2*loss_factor)
        psi *= attenuation
        if step%stride==0 or step==nsteps:
            save(i,step*dt,loss)
            i += 1
    residual = population.sum(axis=1)+lost-weight
    if not np.max(abs(residual))<1.e-9:
        raise ArithmeticError("Probability balance failed")
    return dict(timesFs=times,weight=weight,amplitudes=psi,population=population,
                configurations=config,absorbed=lost,balanceError=residual,
                surfaces=records,axesA=radius,
                metadata=dict(j=list(j),l=list(l),totalJ=J,parity=parity,
                              dtFs=dt,steps=nsteps,stride=stride,massesU=[a["mass"] for a in axes],
                              boundaries="Dirichlet",method="symmetric Jacobi split"))
