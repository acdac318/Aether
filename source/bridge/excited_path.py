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


def spectrum(mol,mf,roots):
    no=int(np.count_nonzero(mf.mo_occ))
    check(0<roots<=no*(mol.nao-no),'Too many singlet roots for this basis')
    td=tdscf.TDA(mf)
    td.singlet=True
    td.nstates=roots
    td.conv_tol=1e-8
    td.max_cycle=100
    td.kernel()
    td.aether_solver='Davidson'
    td.aether_residual=None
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
    return td,[transition(mf,x) for x in td.xy]


def records(td):
    m=td.mol
    mf=td._scf
    c=mf.mo_coeff
    r=m.intor('int1e_r',comp=3)
    moments=td.transition_dipole()
    osc=td.oscillator_strength(gauge='length')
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


def calculate(mol,mf,spec):
    method=spec.get('method','rhf').lower()
    roots,idx=spec.get('roots',3),spec.get('root',1)-1
    check(0<=idx<roots,'Selected root must be among computed roots')
    td,ts=spectrum(mol,mf,roots)
    initial=records(td)
    initial_energy=float(mf.e_tot)
    warnings=['Singlet TDA with length-gauge transition moments. Centroid distance alone does not establish charge transfer.']
    out=dict(method='TDA/'+method.upper(),energyHa=initial_energy,states=initial,root=idx+1,warnings=warnings)
    if not spec.get('track',False):return out
    if method!='rhf':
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
        g=grad.kernel(state=i+1).ravel()
        check(np.all(np.isfinite(g)),'Nonfinite TDA gradient')
        return g
    g=gradient(td,idx)
    for step in range(spec.get('steps',15)+1):
        e=float(mf.e_tot+td.e[idx])
        xyz=mol.atom_coords()
        trace.append(dict(step=step,root=idx+1,solver=td.aether_solver,overlap=score,energyHa=e,excitationEV=float(td.e[idx]*EV),
                     gradientMax=float(np.max(abs(g))),coordinatesA=(xyz*param.BOHR).tolist()))
        if np.max(abs(g))<3e-5:
            converged=True
            break
        if step==spec.get('steps',15):break
        direction=-h@g
        direction*=min(1.,.18/max(1e-12,np.max(abs(direction))))
        for attempt in range(8):
            delta=direction*2.**(-attempt)
            trial=mol.set_geom_(xyz+delta.reshape(-1,3),unit='Bohr',inplace=False)
            other=scf.RHF(trial) if method=='rhf' else dft.RKS(trial,xc=method)
            other.chkfile=None  # Trial states are compared in memory.
            other.conv_tol=1e-11
            if method=='rhf':
                other.kernel(dm0=mf.make_rdm1())
            else:
                grid_kernel(other,dm0=mf.make_rdm1())
            check(other.converged,'Ground-state SCF failed during TDA relaxation')
            td2,ts2=spectrum(trial,other,roots)
            try:
                k,score2=match(ts[idx],mol,ts2,trial)
            except ValueError:
                if attempt==7:raise
                continue
            if other.e_tot+td2.e[k]<=e+1e-4*(g@delta):break
        else:
            warnings.append('Line search stopped before convergence.')
            break
        g2=gradient(td2,k)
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

