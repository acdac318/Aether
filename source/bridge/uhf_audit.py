"""Local diagnostic for a supplied, converged, real UHF determinant.

Only internal, real, spin-preserving occupied-virtual rotations are tested.
No electronic state is selected. No solver or checkpoint is updated.
"""
import time
import numpy as np
from scipy.linalg import expm, cho_factor, cho_solve
from pyscf import gto, scf, ao2mo


class Unverified(ValueError):
    """The candidate cannot be certified within the diagnostic domain."""


def require(value, reason):
    if not value:
        raise Unverified(reason)


def _input(mf):
    require(type(mf) is scf.uhf.UHF and type(mf.mol) is gto.Mole,
            "Plain molecular UHF required")
    m=mf.mol
    require(mf.converged and np.isfinite(mf.e_tot), "Initial SCF unconverged")
    require(m.spin>=0 and not getattr(mf,"disp",None), "Nonnegative spin and plain Coulomb UHF required")
    require(not (m.cart or m.omega or m.symmetry or m.has_ecp() or m._pseudo),
            "All-electron, symmetry-free, spherical Coulomb problem required")
    require(not any(callable(v) for k,v in vars(mf).items() if k in
                    ("get_veff","get_jk","get_hcore","get_ovlp","energy_tot","get_fock","make_rdm1")),
            "Modified Hamiltonian or energy expression")
    c,o=np.asarray(mf.mo_coeff),np.asarray(mf.mo_occ)
    n=m.nao
    require(c.dtype==np.float64 and c.shape==(2,n,n) and np.isfinite(c).all(),
            "Complete real float64 orbitals required")
    require(o.shape==(2,n) and np.isin(o,[0,1]).all() and np.isrealobj(o),
            "Integer spin-channel occupations required")
    counts=tuple(map(int,o.sum(axis=1)))
    require(counts==m.nelec and all(0<q<n for q in counts),"Invalid electron or virtual count")
    require(all(np.all(row[:q]==1) for q,row in zip(counts,o)),
            "Noncontiguous occupied subspaces")
    dim=sum(q*(n-q) for q in counts)
    require(n<=28 and dim<=384 and 8*(16*n**4+16*dim**2)<=.25*min(m.max_memory,mf.max_memory)*1.e6,
            "Outside small-system response memory domain")
    return c.copy(),o.copy(),counts


def _blocks(c,counts):
    return [(a[:,:q],a[:,q:]) for a,q in zip(c,counts)]


def _evaluate(work,c,o,h):
    dm=work.make_rdm1(c,o)
    v=work.get_veff(work.mol,dm)
    f=h+v
    e=float(work.energy_tot(dm,h,v))
    g=work.get_grad(c,o,f)
    require(np.isfinite(e) and np.isfinite(g).all(),"Non-finite energy or residual")
    return e,g,f


def _response(eri,c,f,counts):
    """Derivative of F_ai. The energy Hessian is twice this real matrix."""
    blocks=_blocks(c,counts)
    def transform(a,b,u,v):
        return np.einsum('pqrs,pa,qi,rb,sj->aibj',eri,a,b,u,v,optimize=True)
    diag=[]
    for (occ,vir),field in zip(blocks,f):
        # Occupied/virtual blocks need not be canonical at intermediate steps.
        foo=occ.T@field@occ
        fvv=vir.T@field@vir
        coulomb=transform(vir,occ,vir,occ)
        exch=transform(vir,vir,occ,occ).transpose(0,2,1,3)
        r=2*coulomb-exch-coulomb.transpose(0,3,2,1)
        size=occ.shape[1]*vir.shape[1]
        diag.append(r.reshape(size,size)+np.kron(fvv,np.eye(len(foo)))-np.kron(np.eye(len(fvv)),foo.T))
    (i,a),(j,b)=blocks
    cross=2*transform(a,i,b,j).reshape(len(diag[0]),len(diag[1]))
    r=np.block([[diag[0],cross],[cross.T,diag[1]]])
    require(np.isfinite(r).all() and np.max(abs(r-r.T))<1.e-10,"Non-symmetric response")
    return (r+r.T)*.5


def _rotate(c,counts,step):
    out=c.copy()
    offset=0
    for k,q in enumerate(counts):
        n=c.shape[-1]
        length=q*(n-q)
        z=np.zeros((n,n))
        z[q:,:q]=step[offset:offset+length].reshape(n-q,q)
        out[k]=c[k]@expm(z-z.T)
        offset+=length
    return out


def _score(c,old,s,counts):
    require(all(np.max(abs(a.T@s@a-np.eye(a.shape[1])))<1.e-9 for a in c),
            "Invalid metric normalization")
    score=min(float(np.linalg.svd(a[:,:q].T@s@b[:,:q],compute_uv=False)[-1])
              for a,b,q in zip(old,c,counts))
    require(score>=.999999,"Occupied subspace changed")
    return score


def audit_uhf(mf, *, method="orbital"):
    """Return branch diagnostics and an audited gradient, never a replacement state.

    method='restart' uses a fresh direct SCF as a numerical control.
    Inspect numericalVerified before using energyHa or gradientHaBohr.
    A true value verifies the specified real spin-preserving tangent space.
    It cannot establish spin purity, the desired root, or a ground state.
    The spin expectation is reported, never used to endorse a state.
    """
    tic=time.perf_counter()
    trace=[]
    result=dict(method=method,numericalVerified=False,automaticAcceptance=False,
                scope="real internal UHF rotations only",trace=trace,
                restartCycles=0,gradientCalls=0)
    try:
        require(method in ("orbital","restart"),"Unknown method")
        c,o,counts=_input(mf)
        m=mf.mol
        old=c.copy()
        work=scf.UHF(m)
        work.chkfile=None
        h=work.get_hcore()
        s=work.get_ovlp()
        _score(c,old,s,counts)
        eri=m.intor("int2e",aosym="s1")
        work._eri=ao2mo.restore(8,eri,m.nao)
        last=None
        initial_spin=float(work.spin_square((c[0,:,:counts[0]],c[1,:,:counts[1]]))[0])
        target=m.spin*.5*(m.spin*.5+1)
        result.update(inputSpin=initial_spin,pureSpinSquared=target)
        for it in range(5):
            overlap=_score(c,old,s,counts)
            e,g,f=_evaluate(work,c,o,h)
            residual=float(np.linalg.norm(g))
            trace.append(dict(energyHa=e,residual=residual,overlap=overlap))
            require(abs(e-mf.e_tot)<1.e-9 and residual<=1.e-4,"Outside local refinement domain")
            a=_response(eri,c,f,counts)
            curvature=float(2*np.linalg.eigvalsh(a)[0])
            trace[-1]['minimumCurvatureHa']=curvature
            require(curvature>1.e-6,"Negative or unresolved internal curvature")
            if last is not None and residual<=1.e-10 and abs(e-last)<=1.e-13:
                break
            if last is not None:
                require(e<=last+1.e-12 and residual<=max(1.e-10,trace[-2]['residual']),
                        "Residual or energy increased")
            if method=="restart":
                require(it==0,"Strict restart did not meet the independent checks")
                work.max_cycle=120
                work.conv_tol=1.e-13
                work.conv_tol_grad=1.e-10
                work.kernel(dm0=work.make_rdm1(c,o))
                result['restartCycles']=int(work.cycles)
                require(work.converged and np.array_equal(work.mo_occ,o),"Direct restart failed")
                c=work.mo_coeff.copy()
                last=float(work.e_tot)
            else:
                step=cho_solve(cho_factor(a,lower=True),-g)
                trace[-1]['rotationNorm']=float(np.linalg.norm(step))
                require(np.linalg.norm(a@step+g)<1.e-11 and np.linalg.norm(step)<.001,
                        "Unsafe orbital correction")
                c=_rotate(c,counts,step)
                last=e
        else:
            raise Unverified("Orbital refinement limit")
        eps,c=work.canonicalize(c,o,f)
        require(all(float(v[q]-v[q-1])>1.e-7 for q,v in zip(counts,eps)),"Closed spin-channel gap")
        overlap=_score(c,old,s,counts)
        work.mo_coeff,work.mo_occ,work.mo_energy=c,o,eps
        final,g,_=_evaluate(work,c,o,h)
        residual=float(np.linalg.norm(g))
        require(residual<=1.e-10 and abs(e-final)<=1.e-12,"Final canonical residual")
        spin=float(work.spin_square()[0])
        require(abs(spin-initial_spin)<1.e-4,"Spin change")
        work.e_tot=final
        work.converged=True
        result['gradientCalls']=1
        gradient=work.nuc_grad_method().kernel()
        require(np.isfinite(gradient).all(),"Invalid gradient")
        result.update(numericalVerified=True,energyHa=final,residual=residual,
                      spinSquared=spin,spinExcess=spin-target,overlap=overlap,
                      gradientHaBohr=gradient.tolist(),density=work.make_rdm1().tolist())
    except (Unverified,np.linalg.LinAlgError,FloatingPointError,RuntimeError) as ex:
        result["reason"]=str(ex)
    result["seconds"]=time.perf_counter()-tic
    return result
