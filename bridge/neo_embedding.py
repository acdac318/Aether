"""Finite polarizable environment for a neutral, fixed NEO-HF cluster (atomic units)."""
import numpy as np
from pyscf.lib import param


def fields(sites, field, mol, quantum, budget):
    if (not isinstance(sites,list) or any(not isinstance(s,dict) or
            set(s)-{'positionA','charge','alphaBohr3'} for s in sites)):
        raise ValueError('Specify sites with positionA, charge and optional isotropic alphaBohr3')
    xyz=np.array([s['positionA'] for s in sites],float).reshape(-1,3)/param.BOHR
    q=np.array([s['charge'] for s in sites],float)
    alpha=np.array([s.get('alphaBohr3',0.) for s in sites],float)
    field=np.asarray(field,float)
    if (len(xyz)!=len(sites) or field.shape!=(3,) or not np.isfinite(field).all()
        or not all(np.isfinite(a).all() for a in (xyz,q,alpha)) or np.any(alpha<0)):
        raise ValueError('Invalid environment coordinates, charge, field or polarizability')
    polar=np.flatnonzero(alpha>0)
    n=3*len(polar)
    if 8*(6*n*n+(2*n+12)*(mol.nao**2+quantum*23**2))>budget*2**20*.3:
        raise ValueError('Increase memoryMB for the polarization operators')
    for pos in xyz:
        if np.min(np.linalg.norm(mol.atom_coords()-pos,axis=1))<.8:
            raise ValueError('Environment site too close to QM atom')
    # Minimize 1/2 mu^T (alpha^-1 - T) mu - mu^T E together with the QM state.
    a=np.diag(np.repeat(1/alpha[polar],3))
    bias=np.tile(field,len(polar))
    for k,i in enumerate(polar):
        sl=slice(3*k,3*k+3)
        for j,pos in enumerate(xyz):
            if i==j:continue
            r=xyz[i]-pos
            d=np.linalg.norm(r)
            if d<1.e-6:raise ValueError('Overlapping embedding sites')
            bias[sl]+=q[j]*r/d**3
        for l,j in enumerate(polar[:k]):
            r=xyz[i]-xyz[j]
            d=np.linalg.norm(r)
            block=(np.eye(3)-3*np.outer(r,r)/d**2)/d**3
            a[sl,3*l:3*l+3]=block
            a[3*l:3*l+3,sl]=block
    if n and np.linalg.eigvalsh(a)[0]<=1.e-8:
        raise ValueError('Unstable point-dipole polarization matrix')
    def operators(m,clamped):
        # Potential and its dipole derivatives for a positive unit charge.
        def coulomb(pos):
            if m is None:
                return sum(mol.atom_charge(i)/np.linalg.norm(mol.atom_coord(i)-pos) for i in clamped)
            with m.with_rinv_origin(pos):
                return m.intor_symmetric('int1e_rinv')
        coord=(sum(mol.atom_charge(i)*mol.atom_coord(i) for i in clamped) if m is None
               else m.intor('int1e_r',comp=3))
        base=-np.einsum('x,x...->...',field,coord)
        for pos,charge in zip(xyz,q):
            if charge:base+=charge*coulomb(pos)
        step=1e-4
        grad=np.array([(coulomb(xyz[i]+dr)-coulomb(xyz[i]-dr))/(2*step)
                       for i in polar for dr in np.eye(3)*step]).reshape((n,)+np.shape(base))
        return base,grad
    return operators,a,bias


def solve(mol,ref,neo,spec,params,check):
    """Self-consistent embedding. Permanent environment self energy is omitted."""
    from scipy.optimize import minimize
    from pyscf import scf
    sites=params.get('sites',[])
    field=params.get('fieldAU',[0.,0.,0.])
    if not sites and not np.any(field):raise ValueError('Specify fieldAU or sites for embedding')
    ops,a,b=fields(sites,field,mol,len(spec['nuclei']),mol.max_memory)
    n=len(b)
    def optimize(evaluate):
        trace=[]
        def value(mu):
            check()
            energy,grad,row=evaluate(mu)
            grad=grad+a@mu-b
            energy+=.5*mu@a@mu-mu@b
            trace.append(dict(energyHa=float(energy),residual=float(np.linalg.norm(grad))))
            return energy,grad,row
        mu=np.linalg.solve(a,b) if n else np.zeros(0)
        # Use the exact mutual-dipole response for the initial updates.
        # Electronic SCF noise in near-identical energies can defeat a line search.
        limit=params.get('maxIterations',40)
        for i in range(min(limit,6)):
            e,g,res=value(mu)
            if np.linalg.norm(g)<=1.e-8:break
            if len(trace)<limit:mu-=np.linalg.solve(a,g)
        if np.linalg.norm(g)>1.e-8 and len(trace)<limit:
            sol=minimize(lambda x:value(x)[:2],mu,jac=True,method='L-BFGS-B',
                         options=dict(ftol=1.e-15,gtol=1.e-8,maxiter=limit-len(trace)))
            mu=sol.x
            e,g,res=value(mu)
        if np.linalg.norm(g)>1e-7:raise ValueError('Induced dipoles did not converge')
        return dict(energyHa=float(e),dipolesAU=mu.reshape(-1,3).tolist(),
                    polarizationResidual=float(np.linalg.norm(g)),polarizationEvaluations=len(trace),**res)
    v,dv=ops(mol,None)
    clamped=[i for i in range(mol.natm) if i+1 not in {s['atom'] for s in spec['nuclei']}]
    def pot(base,grad,mu):
        return base+np.tensordot(mu,grad,axes=1)
    if not spec['nuclei']:
        z,dz=ops(None,clamped)
        def run(mu):
            mf=scf.RHF(mol)
            h=ref.get_hcore()-pot(v,dv,mu)
            mf.get_hcore=lambda *_:h
            mf.chkfile=None
            mf.conv_tol=1.e-12
            mf.max_cycle=spec['maxCycle']
            mf.kernel(dm0=ref.make_rdm1())
            if not mf.converged:raise ValueError('Embedded reference SCF failed')
            return mf.e_tot+pot(z,dz,mu),dz-np.einsum('kij,ij->k',dv,mf.make_rdm1()),{}
        return optimize(run)
    z,dz=ops(None,clamped)
    nuclear=[]
    def run(mu):
        def perturb(ps):
            if not nuclear:nuclear.extend(ops(p['mol'],None) for p in ps)
            for p,(u,du) in zip(ps,nuclear):p['h']=p['h']+pot(u,du,mu)
            return -pot(v,dv,mu),float(pot(z,dz,mu))
        state={}
        row=neo['mean_field'](mol,ref,spec,state,environment=perturb)
        grad=dz-np.einsum('kij,ij->k',dv,state['de'])
        for dm,(_,du) in zip(state['dp'],nuclear):grad+=np.einsum('kij,ij->k',du,dm)
        return row['energyHa'],grad,dict(cycles=len(row['trace']),finalResidual=row['trace'][-1]['nuclearResidual'])
    return optimize(run)
