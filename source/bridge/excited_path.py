"""Singlet TDA spectra and root-following BFGS on the selected excited surface."""
import numpy as np
from scipy.constants import physical_constants
from pyscf import scf,dft,gto,tdscf
from pyscf.lib import param
EV=physical_constants['Hartree energy in eV'][0]


def check(ok,msg):
    if not ok: raise ValueError(msg)


def transition(mf,xy):
    x=np.asarray(xy[0])
    c=mf.mo_coeff
    return c[:,mf.mo_occ>0]@(x/np.linalg.norm(x))@c[:,mf.mo_occ==0].T


def match(old,old_mol,trial,trial_mol):
    cross=gto.intor_cross('int1e_ovlp',old_mol,trial_mol)
    projected=cross.T@old@cross
    scores=np.array([abs(np.sum(projected*t)) for t in trial])
    order=np.argsort(-scores)
    best=int(order[0])
    check(scores[best]>.55,'Root overlap below 0.55. Include more roots or reduce the displacement.')
    check(len(order)<2 or scores[best]-scores[order[1]]>.05,'Ambiguous state crossing. No root was automatically assigned.')
    return best,float(scores[best])


def _direct_singlet(td, mf, roots, no, *, keep_response=False):
    """Assemble the real canonical RHF CIS matrix and check it against TDA."""
    from pyscf import ao2mo, lib
    from scipy.linalg import eigh
    mol=mf.mol
    occ=mf.mo_occ
    check(type(mf) is scf.hf.RHF and mf.converged and not mol.spin
          and np.all(np.isin(occ,(0,2))) and 2*no==mol.nelectron
          and np.isrealobj(mf.mo_coeff) and not mol.omega,
          'Direct singlet CIS requires converged real closed-shell RHF')
    co=mf.mo_coeff[:,occ==2]
    cv=mf.mo_coeff[:,occ==0]
    nv=cv.shape[1]
    n=no*nv
    # Packed AO ERIs, half transformations, dense A and LAPACK work arrays.
    # Refuse oversized requests before materializing any two-electron array.
    nao=mol.nao
    estimate=8*(nao**4//8+2*nao**2*max(no**2,n)+6*n*n+8*nao**3)
    available=min(mol.max_memory,mf.max_memory)-lib.current_memory()[0]
    check(estimate < .75*available*1.e6,
          'Direct CIS matrix exceeds the memory budget. Use solver=davidson.')
    eri=mf._eri
    if eri is None:
        eri=mol.intor('int2e',aosym='s8')
    def transform(a,b,c,d):
        return ao2mo.incore.general(eri,(a,b,c,d),compact=False)
    matrix=transform(co,cv,co,cv).reshape(n,n)
    # For a real RHF reference the closed-shell response is
    # Δ + 4(ia|jb) - (ib|ja) - (ij|ab). Store the combination needed
    # in addition to the CIS matrix, only for a small analytic gradient.
    if keep_response and n<=192 and estimate+8*3*n*n < .75*available*1.e6:
        response=2*matrix-matrix.reshape(no,nv,no,nv).transpose(0,3,2,1).reshape(n,n)
    else:
        response=None
    matrix*=2.
    exchange=transform(co,co,cv,cv).reshape(no,no,nv,nv)
    matrix.reshape(no,nv,no,nv)[:]-=exchange.transpose(0,2,1,3)
    del exchange,eri
    matrix.flat[::n+1]+=(mf.mo_energy[occ==0]-mf.mo_energy[occ==2,None]).ravel()
    if response is not None:
        # PySCF CPHF flattens (virtual,occupied), CIS uses (occupied,virtual).
        response+=matrix
        td.aether_cphf=response.reshape(no,nv,no,nv).transpose(1,0,3,2).reshape(n,n)
    check(np.max(abs(matrix-matrix.T))<1.e-9,'CIS matrix is not symmetric')
    e,v=eigh(matrix,subset_by_index=(0,roots-1),overwrite_a=True)
    op,_=td.gen_vind()
    residual=np.linalg.norm(op(v.T)-e[:,None]*v.T,axis=1)
    check(np.all(residual<td.conv_tol),'Direct singlet CIS failed the TDA residual test')
    td.e=e
    td.xy=[(x.reshape(no,nv)/np.sqrt(2.),0) for x in v.T]
    td.converged=residual<td.conv_tol
    td.aether_solver='Direct RHF singlet CIS'
    td.aether_residual=residual.tolist()


def spectrum(mol,mf,roots,*,jobs=None,track=True,solver='davidson',keep_response=False):
    check(solver in ('davidson','direct'),'Choose davidson or direct')
    no=int(np.count_nonzero(mf.mo_occ))
    check(0<roots<=no*(mol.nao-no),'Too many singlet roots for this basis')
    td=tdscf.TDA(mf)
    td.singlet=True
    td.nstates=roots
    td.conv_tol=1e-8
    td.max_cycle=100
    td.aether_solver='Davidson'
    td.aether_residual=None
    if solver=='direct':
        check(mf.mol is mol,'Use the reference geometry for direct CIS')
        _direct_singlet(td,mf,roots,no,keep_response=keep_response)
    elif (jobs is not None and type(mf) is dft.rks.RKS
            and type(mf._numint) is dft.numint.NumInt
            and 'block_loop' not in vars(mf._numint)):
        jobs['_response_kernel'](td)
    else:
        td.kernel()
    if len(td.e)!=roots or not np.all(td.converged):
        # A small stalled iterative problem can be solved without changing the kernel or tolerance.
        op,diag=td.gen_vind()
        n=len(diag)
        check(n<=384 and 8*n*mol.nao**2<.25*mol.max_memory*1e6,
              'Unconverged TDA roots exceed the direct recovery budget')
        ident=np.eye(n)
        matrix=np.vstack([op(ident[i:i+16]) for i in range(0,n,16)])
        check(np.max(abs(matrix-matrix.T))<1e-9,'TDA kernel is not symmetric')
        values,eigenvectors=np.linalg.eigh((matrix+matrix.T)*.5)
        vectors=eigenvectors[:,:roots].T
        residual=np.linalg.norm(op(vectors)-values[:roots,None]*vectors,axis=1)
        check(np.max(residual)<td.conv_tol,'Direct TDA eigenpair residual too large')
        td.e=values[:roots]
        td.xy=[(v.reshape(no,-1)/np.sqrt(2.),0) for v in vectors]
        td.converged=residual<td.conv_tol
        td.aether_solver='Direct Hermitian recovery'
        td.aether_residual=residual.tolist()
    check(len(td.e)==roots and np.all(td.converged) and np.min(td.e)>0,'Positive, converged TDA roots required')
    return td,([transition(mf,x) for x in td.xy] if track else None)


def _aligned_match(previous,mol,transitions,atom_order):
    """Fit the current structure to its predecessor, rotating the AOs too."""
    from scipy.optimize import linear_sum_assignment
    from scipy.spatial.distance import cdist
    old,t=previous
    t=np.asarray(t)
    check(old.natm==mol.natm and t.shape==(old.nao,old.nao)
          and np.isrealobj(t) and np.isfinite(t).all(),'Invalid previous transition density')
    old_xyz=old.atom_coords()
    xyz=mol.atom_coords()
    n=mol.natm
    z,w=old.atom_charges(),mol.atom_charges()
    check(np.array_equal(np.sort(z),np.sort(w)),'Different elements on the two geometries')
    if atom_order is None:
        # Distances within each element group are invariant to rotation.
        # For exchanges of equivalent atoms, pass the actual correspondence.
        def signature(x,elements):
            dist=cdist(x,x)
            return np.hstack([np.sort(dist[:,elements==el],axis=1) for el in np.unique(elements)])
        cost=cdist(signature(old_xyz,z),signature(xyz,w))
        cost[z[:,None]!=w[None,:]]=np.inf
        _,order=linear_sum_assignment(cost)
    else:
        order=np.asarray(atom_order)
        check(order.shape==(n,) and order.dtype.kind in 'iu'
              and np.array_equal(np.sort(order),np.arange(n)) and np.array_equal(z,w[order]),
              'atom_order must map previous atom indices to current indices of the same element')
    a=old_xyz-old_xyz.mean(axis=0)
    b=xyz-xyz.mean(axis=0)
    u,_,vt=np.linalg.svd(b[order].T@a)
    u[:,-1]*=np.sign(np.linalg.det(u@vt))
    rotation=u@vt
    aligned=mol.set_geom_(b@rotation+old_xyz.mean(axis=0),unit='Bohr',inplace=False)
    # The Cartesian coordinate arrays above use row vectors. Transform
    # the two AO indices of the transition, not only the atom centres.
    transform=mol.ao_rotation_matrix(rotation)
    idx,score=match(t,old,[transform@x@transform.T for x in transitions],aligned)
    return idx,score,order.tolist()


def _batch_fits(driver, gap):
    from pyscf import lib
    # Bound the extra batch of response densities and J/K matrices.
    budget=min(driver.max_memory,driver.base._scf.max_memory)
    estimate=8*gap.size*(10*driver.mol.nao**2+5*gap.size)
    return gap.size<=64 and estimate<1.e6*min(.1*budget,budget-lib.current_memory()[0])


def _response_matrix(driver, gap):
    """One independent batch of AO density responses for a small RHF system."""
    mf=driver.base._scf
    occ=mf.mo_coeff[:,mf.mo_occ>0]
    vir=mf.mo_coeff[:,mf.mo_occ==0]
    d=gap.size
    perturbation=2*(vir@np.eye(d).reshape(d,*gap.shape)@occ.T)
    action=mf.gen_response(singlet=None,hermi=1,with_nlc=not driver.base.exclude_nlc)
    ao=action(perturbation+perturbation.swapaxes(-2,-1))
    return (vir.T@ao@occ).reshape(d,d).T+np.diag(gap.ravel())


def _install_response(driver, stats, *, audit=False):
    """Bind only this invocation of the installed RHF TDA derivative.

    Solve for the Z vector BEFORE the density and derivative contractions.
    Never edit PySCF module globals, code strings or shared classes.
    """
    from types import FunctionType, MethodType, SimpleNamespace
    from pyscf.grad import tdrhf
    from pyscf.scf import cphf
    mf=driver.base._scf
    if (type(driver) is not tdrhf.Gradients or type(mf) is not scf.hf.RHF
            or not hasattr(driver.base,'exclude_nlc')
            or 'grad_elec' in vars(driver) or not np.isrealobj(mf.mo_coeff)
            or not np.all(np.isin(mf.mo_occ,(0,2))) or mf.mol.omega):
        return False
    # Avoid an extra Krylov solve for an unaudited large iterative gradient.
    nocc=int(np.count_nonzero(mf.mo_occ))
    if (not audit and getattr(driver.base,'aether_cphf',None) is None
            and nocc*(len(mf.mo_occ)-nocc)>64):
        return False
    bound=getattr(driver.grad_elec,"__func__",None)
    fn=getattr(tdrhf,"grad_elec",None)
    if (not isinstance(bound,FunctionType) or not isinstance(fn,FunctionType)
            or bound.__globals__.get('grad_elec') is not fn
            or fn.__globals__.get('cphf') is not cphf or 'cphf' not in fn.__code__.co_names):
        return False
    def solve(f, energies, occ, rhs, *args, **options):
        if args or set(options)!={'max_cycle','tol'}:
            return cphf.solve(f,energies,occ,rhs,*args,**options)
        max_cycle=options['max_cycle']
        tol=options['tol']
        gap=energies[occ==0,None]-energies[occ>0]
        check(rhs.shape==gap.shape and np.all(gap>0),'CPHF requires a positive orbital gap')
        matrix=getattr(driver.base,'aether_cphf',None)
        method='CIS integral reuse'
        if matrix is None and _batch_fits(driver,gap):
            matrix=_response_matrix(driver,gap)
            method='batched AO response'
        if matrix is not None:
            check(np.max(abs(matrix-matrix.T))<1.e-9,'Asymmetric RHF orbital Hessian')
            z=np.linalg.solve(matrix,-rhs.ravel()).reshape(gap.shape)
        else:
            method='Krylov'
            z=cphf.solve(f,energies,occ,rhs,max_cycle=max_cycle,tol=tol)[0].reshape(gap.shape)
        def defect(y):return gap*y+f(y).reshape(gap.shape)+rhs
        r=defect(z)
        err=float(np.linalg.norm(r/gap))
        stats.update(solver=method,initialResidual=err,refinements=0)
        # A tiny residual can fall below Krylov's independence threshold.
        # Normalize it, solve the same equation and recheck the actual vector.
        for i in range(2):
            if err<=tol:break
            check(np.isfinite(err),'Non-finite CPHF residual')
            correction=cphf.solve(f,energies,occ,r/err,max_cycle=max_cycle,tol=tol)[0]
            z=z+err*correction.reshape(gap.shape)
            r=defect(z)
            err=float(np.linalg.norm(r/gap))
            stats['refinements']=i+1
        stats.update(tolerance=float(tol),preconditionedResidual=err,
                     residualHa=float(np.linalg.norm(r)),passed=bool(err<=tol))
        check(stats['passed'],'Unconverged RHF TDA response after refinement')
        return z,None
    def local(func,**env):
        inner=FunctionType(func.__code__,dict(func.__globals__,**env),
                           func.__name__,func.__defaults__,func.__closure__)
        inner.__kwdefaults__=func.__kwdefaults__
        return inner
    evaluator=local(fn,cphf=SimpleNamespace(solve=solve))
    driver.grad_elec=MethodType(local(bound,grad_elec=evaluator),driver)
    return True


def _measure_response(driver):
    """Observe the selected gradient driver's Z vector without changing its solve."""
    measured={}
    original=driver.extra_force
    def audit(ia,env):
        if not measured:
            check({'z1','fvind','wvo','mo_energy','mo_occ'}<=env.keys(),
                  'This PySCF gradient driver does not expose a CPHF residual')
            e,occ=env['mo_energy'],env['mo_occ']
            z,w,f=env['z1'],env['wvo'],env['fvind']
            gap=e[occ==0,None]-e[occ>0]
            check(gap.shape==z.shape and np.all(gap>0),'CPHF requires a positive orbital gap')
            r=gap*z+f(z).reshape(z.shape)+w
            err=float(np.linalg.norm(r/gap))
            check(np.isfinite(err),'Non-finite CPHF residual')
            tol=float(driver.cphf_conv_tol)
            measured.update(tolerance=tol,preconditionedResidual=err,
                            residualHa=float(np.linalg.norm(r)),passed=err<=tol)
            if z.size<=64:
                # A small independent dense Z solve checks the conditioning.
                # Never substitute this vector into the analytic gradient.
                if getattr(driver.base,'aether_cphf',None) is not None and _batch_fits(driver,gap):
                    matrix=_response_matrix(driver,gap)
                else:
                    cols=[f(v.reshape(z.shape)).ravel() for v in np.eye(z.size)]
                    matrix=np.array(cols).T+np.diag(gap.ravel())
                ref=np.linalg.solve(matrix,-w.ravel()).reshape(z.shape)
                ref_r=gap*ref+f(ref).reshape(z.shape)+w
                measured.update(denseResidual=float(np.linalg.norm(ref_r/gap)),
                                denseCondition=float(np.linalg.cond(matrix)),
                                zDifference=float(np.linalg.norm(z-ref)))
        return original(ia,env)
    driver.extra_force=audit
    return measured


def _trial_density(mf,trial,response,seed):
    """Precondition occupied-space rotations by the central RHF Hessian.

    Re-evaluate the exact displaced Fock at each step. The returned density
    is only a guess. The independent PySCF kernel still verifies each point.
    """
    from scipy.linalg import cho_solve
    if response is None:return seed.copy(),0
    c=mf.mo_coeff
    nocc=np.count_nonzero(mf.mo_occ)
    s=trial.get_ovlp()
    try:
        u=np.linalg.cholesky(c.T@s@c)
    except np.linalg.LinAlgError:
        return seed.copy(),0
    frame=np.linalg.solve(u,c.T).T
    core=trial.get_hcore()
    previous=np.inf
    for i in range(9):
        o,v=frame[:,:nocc],frame[:,nocc:]
        dm=2*o@o.T
        fock=core+trial.get_veff(trial.mol,dm)
        residual=v.T@fock@o
        err=np.linalg.norm(residual)
        if err<=1.e-12:return dm,i+1
        if not err<previous or i==8:break
        previous=err
        step=cho_solve(response,-residual.ravel()).reshape(residual.shape)
        if np.linalg.norm(step)>.08:break
        # Cayley update in the transported orbital basis.
        rot=np.eye(c.shape[1])
        rot[nocc:,:nocc]=-.5*step
        rot[:nocc,nocc:]=.5*step.T
        frame=frame@np.linalg.solve(rot,rot.T)
    return seed.copy(),-(i+1)


def projected_spectrum(mol,mf,roots,directions,*,root=1,previous=None,
                       atom_order=None,solver='davidson',jobs=None,response_check=False,_response_data=None):
    """Follow one TDA root, returning total excited energy and dE/ds in Hartree.

    directions[...,atom,xyz] are dR/ds in bohr. The result contains the
    AO transition matrix for previous=(old_mol,old_result['transitionAO']).
    atom_order[i] is the new index of old atom i, when known.
    """
    d=np.asarray(directions)
    check(d.shape[-2:]==(mol.natm,3) and d.size and d.dtype.kind in 'fiu'
          and np.isfinite(d).all(),'Use real finite (..., atoms, 3) directions in bohr')
    check(type(roots) is int and type(root) is int and 1<=root<=roots and mf.converged
          and mol is mf.mol and not mol.spin and mf.mo_occ.ndim==1,
          'Choose a valid singlet root and its converged restricted reference')
    check(previous is not None or atom_order is None,'atom_order needs a previous geometry')
    td,transitions=spectrum(mol,mf,roots,jobs=jobs,track=True,solver=solver,
                            keep_response=True)
    if _response_data is not None:
        _response_data.update(matrix=getattr(td,'aether_cphf',None))
    idx,score,order=root-1,None,None
    if previous is not None:
        idx,score,order=_aligned_match(previous,mol,transitions,atom_order)
    if td.aether_residual is None:
        op,_=td.gen_vind()
        v=np.stack([x.ravel()/np.linalg.norm(x) for x,_ in td.xy])
        residual=np.linalg.norm(op(v)-td.e[:,None]*v,axis=1)
        check(np.all(residual<td.conv_tol),'TDA residual too large for directional derivatives')
        td.aether_residual=residual.tolist()
    active=np.flatnonzero(np.any(d.reshape(-1,mol.natm,3)!=0,axis=(0,2)))
    check(active.size,'Supply at least one nonzero direction')
    driver=td.nuc_grad_method()
    stats={}
    if response_check:
        check(type(mf) is scf.hf.RHF,'Response audit requires an ordinary RHF reference')
        response=_measure_response(driver)
    installed=_install_response(driver,stats,audit=response_check)
    if hasattr(driver,'grid_response'):
        driver.grid_response=True
    try:
        rows=driver.kernel(state=idx+1,atmlst=active.tolist())
    finally:
        if installed:del driver.grad_elec
        if response_check:
            del driver.extra_force
    if response_check:
        check(response,'No CPHF diagnostics returned by the gradient driver')
        response.update({k:v for k,v in stats.items() if k not in response})
    check(np.shape(rows)==(active.size,3) and np.isfinite(rows).all(),'Invalid TDA gradient rows')
    derivative=np.einsum('...ij,ij->...',d[...,active,:],rows)
    check(np.isfinite(derivative).all(),'Non-finite projected derivative')
    return dict(root=idx+1,overlap=score,atomOrder=order,states=records(td),
                energyHa=float(mf.e_tot+td.e[idx]),transitionAO=transitions[idx].tolist(),
                gradientAtoms=active.tolist(),gradientHaBohr=rows.tolist(),
                directionalDerivativeHa=derivative.tolist(),directionalForceHa=(-derivative).tolist(),
                **({'response':response} if response_check else {}))


def verify_projected_spectrum(mol,mf,roots,directions,*,root=1,previous=None,atom_order=None,
                              step_bohr=.004,atol_ha=1e-7,max_points=24):
    """Audit a real RHF singlet TDA gradient against six energy points per direction.

    The three central differences use normalized Cartesian displacements of
    step_bohr, step_bohr/2 and step_bohr/4. The final derivative retains the
    user's original direction scale. No displaced gradients or CPHF solves.
    A small, positive definite center Hessian preconditions trial densities.
    The exact Fock and the configured SCF tests are applied at every point.
    """
    dirs=np.asarray(directions)
    check(dirs.shape[-2:]==(mol.natm,3) and dirs.size and dirs.dtype.kind in 'fiu'
          and np.isfinite(dirs).all(),'Expected finite directions in bohr')
    flat=dirs.astype(float).reshape(-1,mol.natm,3)
    lengths=np.linalg.norm(flat,axis=(1,2))
    check(np.all(np.isfinite(lengths)&(lengths>0)),'Every audit direction must be nonzero')
    check(type(max_points) is int and 6*len(flat)<=max_points,'Displaced energy budget exceeded')
    check(1e-5<=step_bohr<=.1 and 0<atol_ha<np.inf,'Invalid audit step or tolerance')
    check(type(mf) is scf.hf.RHF and mf.mol is mol and not mol.symmetry,
          'Use an ordinary RHF reference without symmetry for displaced geometries')
    response_data={}
    center=projected_spectrum(mol,mf,roots,dirs,root=root,previous=previous,atom_order=atom_order,
                              solver='direct',response_check=True,_response_data=response_data)
    factor=None
    if response_data['matrix'] is not None:
        from scipy.linalg import cho_factor
        try:
            factor=cho_factor(response_data['matrix'])
        except np.linalg.LinAlgError:
            pass
    transition0=np.asarray(center['transitionAO'])
    seed=mf.make_rdm1()
    trace=[]
    def point(delta,i,step):
        trial=mol.set_geom_(mol.atom_coords()+delta,unit='Bohr',inplace=False)
        other=mf.copy().reset(trial)
        other.chkfile=None
        other.max_cycle=max(mf.max_cycle,100)
        other.conv_tol=min(mf.conv_tol,1.e-13)
        other.conv_tol_grad=min(mf.conv_tol_grad or np.sqrt(mf.conv_tol),1.e-10)
        other.direct_scf_tol=min(mf.direct_scf_tol,1.e-15)
        guess,updates=_trial_density(mf,other,factor,seed)
        other.kernel(dm0=guess)
        guess_cycles=getattr(other,'cycles',None)
        if not other.converged and updates>0:
            other.kernel(dm0=seed.copy())
            if guess_cycles is not None:
                guess_cycles+=other.cycles
            updates=-updates
        check(other.converged,'Unconverged displaced RHF reference')
        gnorm=float(np.linalg.norm(other.get_grad(other.mo_coeff,other.mo_occ)))
        check(gnorm<=1.e-9,'Displaced RHF stationarity check failed')
        td,ts=spectrum(trial,other,roots,solver='direct')
        k,score=match(transition0,mol,ts,trial)
        check(td.aether_residual[k]<1.e-10,'Displaced CIS root residual too large')
        pair=(float(other.e_tot),float(td.e[k]))
        trace.append(dict(direction=i,predictorCalls=abs(updates),usedPredictor=updates>0,
                          scfCycles=guess_cycles,stepBohr=step,root=k+1,overlap=score,
                          orbitalGradient=gnorm,tdaResidualHa=td.aether_residual[k],
                          referenceHa=pair[0],excitationHa=pair[1],energyHa=sum(pair)))
        return pair
    slopes=[]
    for i,(d,length) in enumerate(zip(flat,lengths)):
        row=[]
        for step in (step_bohr,step_bohr/2,step_bohr/4):
            displacement=(step/length)*d
            lo=point(-displacement,i,-step)
            hi=point(displacement,i,step)
            # Difference the ground and excitation energies separately.
            row.append(((hi[0]-lo[0])+(hi[1]-lo[1]))*(length/(2*step)))
        slopes.append(row)
    central=np.asarray(slopes).reshape(dirs.shape[:-2]+(3,))
    rich=(4.*central[...,1:]-central[...,:-1])/3.
    check(np.isfinite(rich).all(),'Non-finite Richardson derivative')
    estimate=rich[...,1]
    error=abs(estimate-center['directionalDerivativeHa'])
    change=abs(estimate-rich[...,0])
    stable=bool(np.all(change<=atol_ha))
    agrees=bool(np.all(error<=atol_ha))
    return dict(analytic=center,points=trace,stepBohr=step_bohr,atolHa=atol_ha,
                centralHa=central.tolist(),richardsonHa=rich.tolist(),
                directionalDerivativeHa=estimate.tolist(),directionalForceHa=(-estimate).tolist(),
                stepChangeHa=change.tolist(),absoluteDifferenceHa=error.tolist(),
                finiteDifferenceStable=stable,agrees=agrees,
                verified=stable and agrees and center['response']['passed'])


def records(td):
    m=td.mol
    mf=td._scf
    c=mf.mo_coeff
    r=m.intor('int1e_r',comp=3)
    moments=td.transition_dipole()
    check(np.shape(moments)==(len(td.e),3) and np.isfinite(moments).all(),'Invalid transition dipoles')
    osc=(2./3.)*np.einsum('s,sx,sx->s',td.e,np.conj(moments),moments).real
    check(np.isfinite(osc).all(),'Invalid oscillator strengths')
    result=[]
    for i,(x,_) in enumerate(td.xy):
        u,s,vt=np.linalg.svd(x,full_matrices=False)
        w=s**2/np.sum(s**2)
        hole=c[:,mf.mo_occ>0]@u
        particle=c[:,mf.mo_occ==0]@vt.T
        center=lambda a:np.einsum('xij,ia,ja,a->x',r,a,a,w,optimize=True)*param.BOHR
        a,b=center(hole),center(particle)
        result.append(dict(root=i+1,solver=td.aether_solver,residualHa=None if td.aether_residual is None else td.aether_residual[i],energyHa=float(mf.e_tot+td.e[i]),excitationEV=float(td.e[i]*EV),
            transitionDipoleAU=moments[i].tolist(),oscillatorStrength=float(osc[i]),ntoWeights=w.tolist(),
            holeA=a.tolist(),electronA=b.tolist(),centroidDistanceA=float(np.linalg.norm(a-b)),
            leadingHoleAO=hole[:,0].tolist(),leadingParticleAO=particle[:,0].tolist()))
    return result


def calculate(mol,mf,spec,*,jobs=None):
    method=spec.get('method','rhf').lower()
    roots,idx=spec.get('roots',3),spec.get('root',1)-1
    check(0<=idx<roots,'Selected root must be among computed roots')
    td,ts=spectrum(mol,mf,roots,jobs=jobs,track=spec.get('track',False))
    initial=records(td)
    initial_energy=float(mf.e_tot)
    warnings=['Singlet TDA with length-gauge transition moments. Centroid distance alone does not establish charge transfer.']
    out=dict(method='TDA/'+method.upper(),energyHa=initial_energy,states=initial,root=idx+1,warnings=warnings)
    if not spec.get('track',False):return out
    if method!='rhf' and jobs is not None:
        grid_kernel=jobs['_molecular_scf']()['grid_kernel']
    elif method!='rhf':
        import runpy
        from pathlib import Path
        grid_kernel=runpy.run_path(str(Path(__file__).with_name('aether_scf.py')))['grid_kernel']
    if roots==1:warnings.append('Only one root was requested. Competing roots cannot be distinguished.')
    h=np.eye(3*mol.natm)
    trace=[]
    score=1.
    converged=False
    def gradient(td,i):
        grad=td.nuc_grad_method()
        if hasattr(grad,'grid_response'):grad.grid_response=True
        stats={}
        installed=_install_response(grad,stats)
        try:
            g=grad.kernel(state=i+1).ravel()
        finally:
            if installed:del grad.grad_elec
        check(np.all(np.isfinite(g)),'Nonfinite TDA gradient')
        return g,stats
    g,stats=gradient(td,idx)
    for step in range(spec.get('steps',15)+1):
        e=float(mf.e_tot+td.e[idx])
        xyz=mol.atom_coords()
        trace.append(dict(step=step,root=idx+1,solver=td.aether_solver,overlap=score,energyHa=e,excitationEV=float(td.e[idx]*EV),
                     gradientMax=float(np.max(abs(g))),coordinatesA=(xyz*param.BOHR).tolist()))
        if stats:trace[-1]['response']=stats
        if np.max(abs(g))<3e-5:
            converged=True
            break
        if step==spec.get('steps',15):break
        direction=-h@g
        direction*=min(1.,.18/max(1e-12,np.max(abs(direction))))
        seed=mf.make_rdm1()
        for attempt in range(8):
            delta=direction*2.**(-attempt)
            trial=mol.set_geom_(xyz+delta.reshape(-1,3),unit='Bohr',inplace=False)
            other=scf.RHF(trial) if method=='rhf' else dft.RKS(trial,xc=method)
            other.chkfile=None  # Trial states are compared in memory.
            other.conv_tol=1e-11
            if jobs is not None:
                jobs['_declare_scf_defaults'](other,True)
            if method=='rhf':
                other.kernel(dm0=seed)
            else:
                grid_kernel(other,dm0=seed)
            check(other.converged,'Ground-state SCF failed during TDA relaxation')
            td2,ts2=spectrum(trial,other,roots,jobs=jobs)
            try:
                k,score2=match(ts[idx],mol,ts2,trial)
            except ValueError:
                if attempt==7:raise
                continue
            if other.e_tot+td2.e[k]<=e+1e-4*(g@delta):break
        else:
            warnings.append('Line search stopped before convergence.')
            break
        g2,stats=gradient(td2,k)
        y=g2-g
        if y@delta>1e-12:
            rho=1/(y@delta)
            q=np.eye(g.size)-rho*np.outer(delta,y)
            h=q@h@q.T+rho*np.outer(delta,delta)
        else:h=np.eye(g.size)
        g,idx,mf,mol,td,ts,score=g2,k,other,trial,td2,ts2,score2
    out.update(converged=converged,trajectory=trace,finalStates=records(td),finalRoot=idx+1)
    if converged:
        out['verticalEmissionEV']=float(td.e[idx]*EV)
        out['absorptionMinusEmissionEV']=float(initial[out['root']-1]['excitationEV']-td.e[idx]*EV)
        warnings.append('A gradient threshold does not prove an excited-state minimum. No vibrational or solvent correction.')
    else:warnings.append('Relaxation incomplete. No emission energy reported.')
    return out

