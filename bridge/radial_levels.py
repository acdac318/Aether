"""J-resolved radial nuclear levels on tabulated diatomic BO curves (atomic units)."""
import numpy as np
from scipy.constants import physical_constants
from scipy.fft import dct
from scipy.interpolate import make_interp_spline
from scipy.linalg import cholesky_banded, cho_solve_banded, eig_banded, eigh
from scipy.sparse.linalg import ArpackNoConvergence, LinearOperator, eigsh

CM = physical_constants['hartree-inverse meter relationship'][0] / 100


def _checked(e, u, apply):
    # Inspect the transformed radial functions u(R)=R psi(R), normalized on
    # the interior grid. Reject a wrong branch even at a tiny Ritz residual.
    residual = float(np.max(np.linalg.norm(apply(u)-u*e[None,:], axis=0)))
    modes = []
    for v in u.T:
        s = np.signbit(v[abs(v)>1.e-6*np.max(abs(v))])
        modes.append(int(np.count_nonzero(s[1:] != s[:-1])))
    if (not np.isfinite(residual) or residual>1.e-9 or e[0]>=e[1] or modes!=[0,1]
            or not np.allclose(u.T@u, np.eye(2), rtol=0, atol=1.e-9)):
        raise ArithmeticError("Failed radial state, residual or normalization check")
    return residual


def band_levels(values, mu, step, solver="auto"):
    """Two lowest states of the sixth-order Dirichlet difference stencil.

    Positive kinetic form lets us place the inverse-iteration shift at
    min(V). Store only four diagonals and a small Krylov basis. Keep the
    original LAPACK method available for small grids and validation.
    """
    v = np.asarray(values, dtype=float)
    if (v.ndim!=1 or len(v)<8 or not np.isfinite(v).all() or
            not (0 < mu < np.inf and 0 < step < np.inf) or solver not in ('auto','band','inverse')):
        raise ValueError("Expected a finite potential, positive mass and spacing, valid solver")
    n=len(v)
    t=1/(2*mu*step**2)
    bands=np.zeros((4,n))
    bands[0]=v+49/18*t
    for j,coef in enumerate((-1.5,.15,-1/90),1):
        bands[j,:-j]=coef*t

    def apply(x):
        y=bands[0,:,None]*x
        for j in (1,2,3):
            coupling=bands[j,0]
            y[:-j]+=coupling*x[j:]
            y[j:]+=coupling*x[:-j]
        return y

    if solver=='inverse' or (solver=='auto' and n>=256):
        try:
            shift=float(v.min())
            shifted=bands.copy()
            shifted[0]-=shift
            chol=cholesky_banded(shifted,lower=True)
            def inverse(x):
                return cho_solve_banded((chol,True),x,check_finite=False)
            op=LinearOperator((n,n),matvec=inverse,dtype=float)
            # A deterministic asymmetric start has odd and even components.
            v0=np.random.default_rng(872).normal(size=n)
            w,u=eigsh(op,k=2,which='LA',tol=1.e-13,ncv=min(n,16),v0=v0)
            if not np.all(w>0):
                raise ArithmeticError("Radial inverse is not positive")
            e=shift+1/w[::-1]
            u=u[:,::-1]
            return e,u,_checked(e,u,apply),'inverse'
        except (ArpackNoConvergence, ArithmeticError, np.linalg.LinAlgError):
            if solver=='inverse' or n>4096:
                raise
    e,u=eig_banded(bands,lower=True,select='i',select_range=(0,1))
    return e,u,_checked(e,u,apply),'band'


def curve(r, energy, degree):
    """Interpolate the smooth electronic part, then restore the exact proton repulsion."""
    r=np.asarray(r,dtype=float)
    energy=np.asarray(energy,dtype=float)
    if (r.ndim!=1 or energy.shape!=r.shape or not np.isfinite(r).all() or not np.all(r>0)
            or not np.all(np.diff(r)>0) or not np.isfinite(energy).all()):
        raise ValueError('Invalid tabulated clamped-nuclei curve')
    spline=make_interp_spline(r,energy-1/r,k=degree)
    def evaluate(x):
        if np.min(x)<r[0]-1.e-12 or np.max(x)>r[-1]+1.e-12:
            raise ValueError("Extrapolation is disabled")
        return spline(x)+1/x
    return evaluate


def levels(potential,mu,j,box,intervals,solver='auto',sines=0):
    """Use two distinct discretizations, including a sine Galerkin projection."""
    a,b=box
    if not (0<a<b<np.inf and 0<mu<np.inf and type(j) is int and j>=0
            and type(intervals) is int and intervals>=16 and type(sines) is int and 0<=sines<intervals):
        raise ValueError("Invalid radial domain, mass, rotation or basis")
    step=(b-a)/intervals
    x=np.linspace(a,b,intervals+1)
    v=potential(x)+j*(j+1)/(2*mu*x*x)
    if sines:
        # Integral of two normalized sines against V, via cos(i-j)-cos(i+j).
        c=dct(v,type=1)/(2*intervals)
        ids=np.arange(1,sines+1)
        h=c[np.abs(ids[:,None]-ids)]-c[ids[:,None]+ids]
        h[np.diag_indices_from(h)]+=(np.pi*ids/(b-a))**2/(2*mu)
        e,coef=eigh(h,subset_by_index=(0,1))
        u=np.sin(np.outer(x[1:-1]-a,np.pi*ids/(b-a)))@coef*np.sqrt(2/intervals)
        residual=float(np.max(np.linalg.norm(h@coef-coef*e[None,:],axis=0)))
        method='sine'
    else:
        e,u,residual,method=band_levels(v[1:-1],mu,step,solver)
    edge=float(np.max(np.sum(u[(x[1:-1]<a+.12)|(x[1:-1]>b-.12)]**2,axis=0)))
    if not (np.isfinite(edge) and residual<=1.e-9 and e[0]<e[1]<min(v[0],v[-1])):
        raise ArithmeticError('Invalid bound state or eigensolver residual')
    return dict(method=method,levelsHa=e.tolist(),intervalCm1=float((e[1]-e[0])*CM),
                residualHa=residual,boundaryProbability=edge)
