"""Classical Gaussian bath HEOM for finite Hermitian systems.

All Hamiltonian energies and rms bath amplitudes use inverse centimetres,
time uses fs. This is a classical colored-noise model, without a quantum
detailed-balance prescription. Initial quantum states must be provided.
"""
import math
from itertools import combinations
import numpy as np
from scipy import constants, sparse
from scipy.sparse.linalg import expm_multiply

OMEGA = 2 * math.pi * constants.c * 100 * 1.e-15  # cm^-1 -> rad/fs


def _hermitian(v, name, n=None):
    a = np.asarray(v, dtype=np.complex128)
    if (a.ndim != 2 or a.shape[0] != a.shape[1] or not a.size or
            (n is not None and a.shape[0] != n) or not np.isfinite(a).all()
            or not np.allclose(a, a.T.conj(), atol=1.e-12, rtol=0)):
        raise ValueError(f"{name} must be finite, square and Hermitian")
    return a.copy()


def _times(v):
    t = np.asarray(v, dtype=float)
    if (t.ndim != 1 or not t.size or not np.isfinite(t).all()
            or t[0] < 0 or np.any(np.diff(t) < 0)):
        raise ValueError("Use nondecreasing finite nonnegative times in fs")
    return t


def _indices(k, depth):
    # Weak compositions in increasing total degree. The last box is slack.
    if k == 0:
        yield ()
        return
    for degree in range(depth+1):
        for bars in combinations(range(degree+k-1),k-1):
            ends = (-1,) + bars + (degree+k-1,)
            yield tuple(b-a-1 for a,b in zip(ends,ends[1:]))


def _commutator(v):
    a = sparse.csr_matrix(v)
    i = sparse.eye(len(v),format="csr")
    # Row-major vectorization.
    return sparse.kron(a,i,format="csr") - sparse.kron(i,a.T,format="csr")


class HEOM:
    """Scaled Hermite hierarchy for independent exponential Gaussian processes.

    Each bath is a mapping with a dimensionless Hermitian operator,
    sigmaCm (rms energy modulation) and tauFs (correlation time).
    The process covariance is sigmaCm**2 * exp(-abs(t)/tauFs).
    All ADOs use orthonormal probabilists' Hermite functions and have
    density-matrix units. At the hard total-order cutoff raising terms vanish.
    """
    def __init__(self, hamiltonianCm, baths=(), *, depth=0, memoryMiB=256):
        self.hamiltonianCm = _hermitian(hamiltonianCm,"Hamiltonian")
        self.n = n = len(self.hamiltonianCm)
        if type(depth) is not int or depth < 0 or type(memoryMiB) is not int or memoryMiB <= 0:
            raise ValueError("Use integer depth >= 0 and a positive integer memoryMiB")
        baths = list(baths)
        k = len(baths)
        if k and not depth:
            raise ValueError("A bath requires depth >= 1")
        if depth > 1024 or k > 128:
            raise ValueError("Hierarchy depth or number of bath terms is too large")
        count = math.comb(k+depth,k)
        self.budget = memoryMiB << 20
        # Upper bound on sparse construction and work arrays, before enumeration.
        self.estimate = count * (256 + 32*k + 96*n*n*(6 + (1+2*k)*2*n))
        self._guard(0)
        self.baths = []
        for b in baths:
            op = _hermitian(b["operator"],"Coupling operator",n)
            sigma, tau = float(b["sigmaCm"]), float(b["tauFs"])
            if not (0 <= sigma < math.inf and 0 < tau < math.inf and math.isfinite(1/tau)):
                raise ValueError("A classical bath needs sigmaCm >= 0 and tauFs > 0")
            self.baths.append(dict(operator=op, sigmaCm=sigma, tauFs=tau))
        self.indices = tuple(_indices(k,depth))
        lookup = {idx:i for i,idx in enumerate(self.indices)}
        self.shape = (count,n,n)
        self.metadata = dict(bath="classical Gaussian", depth=depth, hierarchyCount=count,
                             closure="hard total order", timeUnit="fs",
                             energyUnit="cm^-1", scaling="orthonormal Hermite")
        identity = sparse.eye(count,format="csr")
        generator = -1j * OMEGA * sparse.kron(identity, _commutator(self.hamiltonianCm), format="csr")
        decay = np.zeros(count)
        for j,b in enumerate(self.baths):
            links, sources, coef = [],[],[]
            for i,idx in enumerate(self.indices):
                m = idx[j]
                decay[i] += m/b["tauFs"]
                if m:
                    lower = lookup[idx[:j] + (m-1,) + idx[j+1:]]
                    links.extend((i,lower))
                    sources.extend((lower,i))
                    coef.extend((math.sqrt(m),)*2)
            mix = sparse.csr_matrix((coef,(links,sources)), shape=(count,count))
            generator -= 1j * OMEGA*b["sigmaCm"] * sparse.kron(
                mix, _commutator(b["operator"]), format="csr")
        self.generator = generator - sparse.diags(np.repeat(decay,n*n),format="csr")
        if not np.isfinite(self.generator.data).all():
            raise ValueError("Nonfinite generator")

    def _guard(self, extra):
        if self.estimate+extra > self.budget:
            raise ValueError("Reduce hierarchy, basis or sample count to fit memoryMiB")

    def prepare(self, density):
        """Uncorrelated classical equilibrium bath, or a specified full hierarchy."""
        a = np.asarray(density,dtype=np.complex128)
        if a.shape == self.shape:
            if not np.isfinite(a).all() or not np.allclose(
                    a,a.conj().swapaxes(-1,-2),atol=1.e-12,rtol=0):
                raise ValueError("Invalid physical ADO hierarchy")
            state = a.copy()
        else:
            state = np.zeros(self.shape,complex)
            state[0] = _hermitian(a,"Initial density",self.n)
        if abs(state[0].trace()-1) > 1.e-10 or np.linalg.eigvalsh(state[0])[0] < -1.e-10:
            raise ValueError("Initial reduced density must be positive and normalized")
        return state

    def _advance(self,state,dt):
        if dt == 0:
            return state
        return expm_multiply(self.generator*dt,state.reshape(-1)).reshape(self.shape)

    def advance(self, ados, dtFs):
        """Advance all ADOs, including non-Hermitian response intermediates."""
        a = np.asarray(ados,dtype=np.complex128)
        dt = float(dtFs)
        if a.shape != self.shape or not np.isfinite(a).all() or not 0 <= dt < math.inf:
            raise ValueError("Require a finite full hierarchy and nonnegative finite dtFs")
        return self._advance(a,dt).copy()

    def _frames(self,state,times):
        previous = 0.
        for t in times:
            state = self._advance(state,t-previous)
            previous = t
            yield state

    def trajectory(self, density, timesFs):
        """Return all auxiliary densities. Do not renormalize a failed truncation."""
        t = _times(timesFs)
        start = self.prepare(density)
        self._guard(len(t)*(start.nbytes+16*self.n))
        a = np.empty((len(t),)+self.shape, complex)
        for i,frame in enumerate(self._frames(start,t)):
            a[i] = frame
        if not np.isfinite(a).all():
            raise ArithmeticError("Nonfinite propagated hierarchy")
        return dict(timesFs=t.copy(),ados=a,reduced=a[:,0],initial=start,indices=self.indices,
                    hamiltonianCm=self.hamiltonianCm.copy(),baths=self.baths,
                    metadata=self.metadata.copy(),
                    traceError=float(np.max(abs(np.trace(a[:,0],axis1=1,axis2=2)-1))),
                    minEigenvalue=float(np.linalg.eigvalsh(a[:,0]).min()))

    def response(self,density,dipole,t1Fs,t2Fs,t3Fs):
        """Impulsive third-order response, no bath reset between intervals.

        Interaction is +i[mu,.] in pulse-area units. Full includes all terms.
        R/NR select (-,+,+)/(+,-,+) raising (+) and lowering (-) operators
        in the energy basis and detect with mu-. Elastic terms only enter full.
        """
        mu = _hermitian(dipole,"Dipole",self.n)
        energy,u = np.linalg.eigh(self.hamiltonianCm)
        up = u @ np.where(energy[:,None] > energy[None,:],u.conj().T @ mu @ u,0.) @ u.conj().T
        down = up.conj().T
        axes = tuple(_times(t) for t in (t1Fs,t2Fs,t3Fs))
        sizes = tuple(map(len,axes))
        start = self.prepare(density)
        self._guard(48*math.prod(sizes)+8*start.nbytes)
        result = dict(t1Fs=axes[0].copy(),t2Fs=axes[1].copy(),t3Fs=axes[2].copy(),
                      metadata=self.metadata.copy(),initial=start,indices=self.indices)
        def kick(op,a):
            return 1j*(op@a-a@op)
        for name,p,q,r,readout in (("full",mu,mu,mu,mu),
                                  ("rephasing",down,up,up,down),
                                  ("nonrephasing",up,down,up,down)):
            signal = np.empty(sizes,complex)
            for i,x in enumerate(self._frames(kick(p,start),axes[0])):
                for j,y in enumerate(self._frames(kick(q,x),axes[1])):
                    for k,z in enumerate(self._frames(kick(r,y),axes[2])):
                        signal[i,j,k] = np.trace(readout@z[0])
            if not np.isfinite(signal).all():
                raise ArithmeticError("Nonfinite response")
            result[name] = signal
        return result


def spectrum(response):
    """Rectangular sums with opposite excitation signs and positive detection."""
    axes = [_times(response[k]) for k in ("t1Fs","t2Fs","t3Fs")]
    dt = []
    for t in (axes[0],axes[2]):
        if (len(t)<2 or t[0]!=0 or t[1]<=0 or
                not np.allclose(np.diff(t),t[1],atol=1.e-12,rtol=1.e-12)):
            raise ValueError("Fourier time grids must be uniform and start at zero")
        dt.append(t[1])
    shape = tuple(map(len,axes))
    def axis(n,h):
        return np.fft.fftshift(np.fft.fftfreq(n,h))*2*np.pi/OMEGA
    out = dict(excitationCm=axis(shape[0],dt[0]), detectionCm=axis(shape[2],dt[1]),
               t2Fs=axes[1].copy())
    for k,sign in (("rephasing",-1),("nonrephasing",1)):
        signal = np.asarray(response[k],complex)
        if signal.shape!=shape or not np.isfinite(signal).all():
            raise ValueError("Invalid response shape or values")
        x = (np.fft.fft(signal,axis=0) if sign<0 else np.fft.ifft(signal,axis=0)*shape[0])
        y = np.fft.ifft(x,axis=2)*shape[2]
        out[k] = np.fft.fftshift(y,axes=(0,2))*math.prod(dt)
    out["absorptive"] = np.real(out["rephasing"]+out["nonrephasing"])
    return out
