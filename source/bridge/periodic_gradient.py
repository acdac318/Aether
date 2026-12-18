"""Fixed-cell analytic derivatives of the discretized periodic NEO energy."""
import math
import numpy as np
from scipy.special import erfc
from scipy import fft


def radial_force(lattice,centers,charges,ids,s2,z,gv,grid,si,ionic,rho):
    grad=np.zeros_like(centers)
    inv=np.linalg.inv(lattice)
    frac=centers@inv
    R=9*math.sqrt(2*max(s2))
    bounds=np.ceil(R*np.linalg.norm(inv,axis=0)+.5).astype(int)
    t=np.stack(np.meshgrid(*[np.arange(-n,n+1) for n in bounds]),axis=-1).reshape(-1,3)
    g2=np.einsum('ij,ij->i',gv,gv)
    density_g=fft.ifftn(rho.reshape(grid)).ravel()
    for i,site in enumerate(ids):
        kernel=sum(v*np.expm1(-.5*q*g2) for v,q in zip(z[i],s2))
        grad[site]+=np.einsum('i,ij->j',(density_g*ionic[site]*si[site]*kernel).imag,gv)
        for j,q in enumerate(charges):
            if j==site or (j in ids and site>j):continue
            d=frac[site]-frac[j]
            vec=(t+(d-np.rint(d)))@lattice
            dist=np.linalg.norm(vec,axis=1)
            mask=dist<R
            if not np.any(mask):continue
            if j in ids:
                var=(s2[:,None]+s2[None,:]).ravel()
                weights=np.outer(z[i],z[ids.index(j)]).ravel()
            else:
                var=s2
                weights=z[i]*q
            r=dist[mask,None]
            x=r/np.sqrt(2*var)
            factor=(erfc(x)+2*x*np.exp(-x*x)/np.sqrt(np.pi))/r**3
            force=vec[mask].T@(factor@weights)
            grad[site]+=force
            grad[j]-=force
    return grad


def derivatives(cell,k,kw,ao,grid,info,bloch,x,occ,eps,potential,rho,gv,si,ionic,check):
    """Atom derivatives at a self-consistent density, without the quantum-ion correction."""
    from pyscf.pbc.gto.ewald_methods import ewald_nuc_grad
    grad=np.array(ewald_nuc_grad(cell),float)
    dv=cell.vol/np.prod(grid)
    rho_g=fft.ifftn(rho.reshape(grid)).ravel()
    grad+=np.einsum('ig,gj->ij',(rho_g*si*ionic).imag,gv)
    ipt=cell.pbc_intor('int1e_ipkin',comp=3,kpts=k)
    ips=cell.pbc_intor('int1e_ipovlp',comp=3,kpts=k)
    slices=cell.aoslice_by_atom()[:,2:4]
    for i,da in enumerate(bloch['evaluate'](cell,k,grid,info,derivatives=True)):
        check()
        coeff=x[i]@occ[i]
        # dE = Tr[D dT - W dS] + integral(v_eff d rho_AO) for the moving basis.
        # The bra-center derivative is minus the nabla integral.
        d=coeff@coeff.conj().T
        w=(coeff*eps[i])@coeff.conj().T
        proj=(ao[i]@occ[i]).conj()*potential[:,None]
        basis=np.zeros((3,cell.nao_nr()))
        for j,v in enumerate(da):
            basis[j]=np.einsum('ia,ia->a',v,proj@coeff.T).real*dv
        basis-=np.einsum('jia,ai->ji',ipt[i],d).real
        basis+=np.einsum('jia,ai->ji',ips[i],w).real
        for atom,(a,b) in enumerate(slices):
            grad[atom]+=4*kw[i]*basis[:,a:b].sum(axis=1)
    return grad


def optimize(p,b,solve,bohr):
    from copy import deepcopy
    from scipy.optimize import minimize
    import time
    opt=p['optimization']
    if not isinstance(opt,dict) or set(opt)-{'isotope','atoms','maxSteps','tolerance'}:
        raise ValueError('Specify optimization isotope, atoms, maxSteps and tolerance')
    ids=opt.get('atoms',[])
    isotope=opt.get('isotope')
    tol=opt.get('tolerance',1e-4)
    steps=opt.get('maxSteps',15)
    if not (isotope in ('H','D') and isinstance(ids,list) and ids and
            all(type(n)==int and 1<=n<=len(b['atoms']) for n in ids) and len(ids)==len(set(ids))
            and type(tol) in (float,int) and 1e-6<=tol<=.02 and type(steps)==int and 1<=steps<=60):
        raise ValueError('Choose H or D, distinct movable atom numbers starting at one, 1–60 steps and a valid tolerance')
    ix=np.array(ids)-1
    start=time.perf_counter()
    pos=np.array([[a[t] for t in 'xyz'] for a in b['atoms']])/bohr
    history=[]
    current={}
    def evaluate(v):
        coords=pos.copy()
        coords[ix]=v.reshape(-1,3)
        atoms=[dict(el=a['el'],x=float(r[0]),y=float(r[1]),z=float(r[2])) for a,r in zip(b['atoms'],coords*bohr)]
        job=deepcopy(p)
        job['bands']['atoms']=atoms
        job['optimization']=None
        job['gradient']=True
        # The deadline covers the entire optimization, not each SCF separately.
        result=solve(job,{**b,'atoms':atoms},start)
        state=result[isotope]
        g=np.array(state['gradientHaBohr'])[ix].ravel()
        history.append(dict(atoms=atoms,energyHa=state['energyHa'],maxGradientHaBohr=float(abs(g).max())))
        current.update(x=v.copy(),result=result)
        return state['energyHa'],g
    sol=minimize(evaluate,pos[ix].ravel(),jac=True,method='BFGS',
                 options=dict(maxiter=steps,gtol=tol))
    if not np.array_equal(sol.x,current['x']):evaluate(sol.x)
    result=current['result']
    result['geometry']=dict(isotope=isotope,movableAtoms=ids,steps=int(sol.nit),evaluations=history,
                            converged=bool(history[-1]['maxGradientHaBohr']<=tol),targetHaBohr=tol,
                            message=str(sol.message),initial=p['bands']['atoms'])
    if not result['geometry']['converged']:
        result['warnings'].insert(0,'Geometry not converged. The reported SCF is at the last accepted geometry.')
    return result
