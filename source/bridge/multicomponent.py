"""Aether multicomponent solver. Real AOs, atomic units, fixed laboratory frame.
PB4-D (JCP 152 244123) nuclear basis for H/D. Product-nucleus NEO-HF,
site-resolved NEO-DFT, coupled response, perturbation, cluster and singlet CI.
"""
import math
import os
from functools import lru_cache
import numpy as np
from scipy.linalg import eigh
from scipy.constants import physical_constants
from pyscf import gto, scf, ao2mo
from pyscf.lib import param
BOHR=param.BOHR

MASS = {k:physical_constants[v+'-electron mass ratio'][0] for k,v in [('H','proton'),('D','deuteron')]}
PB4D = ((1.957,8.734,16.010,31.997),(9.438,13.795,24.028),(10.524,19.016))
EV = physical_constants['Hartree energy in eV'][0]


def check(value, message):
    if not value:
        raise ValueError(message)


class _PairProduct:
    """Fourfold mixed integrals. The two species have separate pair indices."""
    def __init__(self,operator,n,p):
        self.operator=operator
        self.x=self._layout(n)
        self.y=self._layout(p)
        check(operator.shape==(len(self.x[0]),len(self.y[0])),'Unexpected mixed pair dimensions')

    @staticmethod
    def _layout(n):
        i,j=np.tril_indices(n)
        full=np.empty((n,n),dtype=np.intp)
        full[i,j]=full[j,i]=np.arange(len(i))
        return i,j,full,np.arange(n)*(np.arange(n)+3)//2

    def apply(self,d,transpose):
        src,dst=(self.x,self.y) if transpose else (self.y,self.x)
        i,j,_,diag=src
        packed=d[i,j]+d[j,i]
        packed[diag]*=.5
        op=self.operator.T if transpose else self.operator
        return (op@packed)[dst[2]]


def pair(a,b,compact=False):
    """(electron mu nu | nucleus i j), or the two different nuclear AO sets."""
    joined = gto.conc_mol(a,b)
    n, m = a.nbas, joined.nbas
    if compact:
        v=joined.intor('int2e',aosym='s4',shls_slice=(0,n,0,n,n,m,n,m))
        return _PairProduct(v,a.nao,b.nao)
    return joined.intor('int2e', aosym='s1', shls_slice=(0,n,0,n,n,m,n,m))


def left(t,d):
    if isinstance(t,_PairProduct):
        return t.apply(d,False)
    return np.einsum('ijab,ab->ij',t,d)


def right(t,d):
    if isinstance(t,_PairProduct):
        return t.apply(d,True)
    return np.einsum('ijab,ij->ab',t,d)


def _basis(spec):
    basis=spec.get('nuclearBasis','PB4-D')
    if basis=='PB4-D':
        return PB4D
    check(isinstance(basis,dict) and set(basis)<={'s','p','d'} and basis.get('s'),
          'nuclearBasis must be PB4-D or an object with uncontracted s, p, d exponent lists')
    shells=[]
    for key in 'spd':
        values=basis.get(key,[])
        check(isinstance(values,list) and len(values)<=12 and all(type(x) in (int,float) and .85<=x<=120 for x in values),
              'Use up to 12 exponents per shell in the range 0.85–120 bohr⁻²')
        check(len(set(values))==len(values),'Duplicate nuclear exponents in '+key)
        shells.append(tuple(values))
    count=sum((2*l+1)*len(row) for l,row in enumerate(shells))
    check(2<=count<=40,'Use 2–40 nuclear spherical basis functions per center')
    return tuple(shells)


def _site_epc(functional,isotope):
    if functional=='mass-epc17-2':
        return ('epc17-2',math.sqrt(MASS['H']/MASS[isotope]))
    return functional,1.


def preflight(mol,spec,count,memory):
    shells=_basis(spec)
    p=sum((2*l+1)*len(row) for l,row in enumerate(shells))
    n=mol.nao
    kind=spec['kind']
    check(not spec.get('optimizeNuclearBasis') or kind in ('NEO-HF','NEO-DFT'),
          'Optimize nuclear exponents in NEO-HF or NEO-DFT, then reuse optimizedNuclearBasis')
    if kind=='NEO-CASCI':
        ne,na=spec.get('activeElectrons',2),spec.get('activeOrbitals',2)
        check(type(ne) is int and type(na) is int and 0<ne<=mol.nelectron and ne%2==0 and
              ne//2 < na <= n-(mol.nelectron-ne)//2,'Choose a closed-shell active space with at least one virtual orbital')
        _sizes(na,ne,count,spec['roots'],memory,p,active=True)
    if kind=='NEO-CASSCF':
        ne,na=spec.get('activeElectrons',2),spec.get('activeOrbitals',2)
        check(count==1 and type(ne) is int and type(na) is int and ne%2==0 and 0<ne<=mol.nelectron and
              ne//2<na and (mol.nelectron-ne)//2+na<=n,
              'NEO-CASSCF requires one H/D nucleus and a singlet active space with at least one virtual orbital')
        cas_size=_sizes(na,ne,count,1,memory,p,active=True)
    if kind in ('NEO-CCSD','NEO-CCSD(T)'):
        e,q=_cc_sizes(mol,p,spec)
        total=2*e+q*count
        check(count<=8 and total<=56 and mol.nelectron+count<=12 and total**4*8*7<.8*memory*1024**2,
              'NEO-CC requires up to 56 combined orbitals, 12 particles and adequate memory. Use fewer H/D sites or explicitly cap ccVirtuals.')
    if kind=='NEO-FCI':
        _sizes(n,mol.nelectron,count,spec['roots'],memory,p)
    if kind=='NEO-TDDFT':
        size=(mol.nelectron//2)*(n-mol.nelectron//2)+count*(p-1)
        check(spec['roots']<=size,'Too many states for the response space')
        if spec.get('responseSolver')=='direct':
            check(n<=32 and size<=304,'Choose iterative response for more than 32 AOs or 304 transitions')
    # Matrix-free response uses AO response products and a bounded Davidson subspace.
    # Mixed species AO blocks remain in memory. Electronic direct SCF can skip storing ERIs.
    words=(count+1)*n*n*p*p+count*(count-1)//2*p**4
    if kind in ('NEO-DFT','NEO-TDDFT'):
        words += (2*count+3)*64*302*(n+p)
    if kind=='NEO-TDDFT':
        words += 2500*size+240*n*n
    if kind=='NEO-CASCI':
        words+=math.ceil(_sizes(na,ne,count,spec['roots'],memory,p,active=True)['estimatedArrayMiB']*1024**2/8)
        words+=2*n**4 + 3*n*n*p*p
    elif kind not in ('NEO-HF','NEO-DFT','NEO-TDDFT'):
        words+=2*n**4
    if kind=='NEO-CASSCF':
        # Include the actual singlet projection, orbital derivative operators,
        # electronic CI and product Davidson storage for the requested space.
        words+=cas_size['estimatedArrayMiB']*1024**2//8
        words+=10*n**4+6*n*n*p*p+6*na**2*cas_size['electronicSinglets']**2
    estimate=math.ceil(words*8/1024**2)
    check(estimate<=memory*.7, f'Estimated NEO arrays require {estimate} MiB. Allow {math.ceil(estimate/.7)} MiB or reduce basis sizes.')
    return p


def nucleus(mol, site, isotope, classical, shells=PB4D,*,compact=False):
    mass = MASS[isotope]
    scale = math.sqrt(mass/MASS['H'])
    basis = [[l,[x*scale,1.0]] for l,row in enumerate(shells) for x in row]
    p = gto.M(atom=[('H',mol.atom_coord(site))],basis={'H':basis},unit='Bohr',spin=1,verbose=0)
    s=p.intor_symmetric('int1e_ovlp')
    check(np.linalg.eigvalsh(s).min()>1e-9,'Linearly dependent nuclear basis')
    k = p.intor_symmetric('int1e_kin')/mass
    h = k.copy()
    for j in classical:
        with p.with_rinv_origin(mol.atom_coord(j)):
            h += mol.atom_charge(j)*p.intor_symmetric('int1e_rinv')
    return dict(atom=site+1,mass=mass,isotope=isotope,mol=p,h=h,k=k,s=s,
                eri=pair(mol,p,compact),origin=mol.atom_coord(site))


def _density_basis(p):
    """Encode the real spherical S/P/D basis as polynomials times Gaussians, in bohr."""
    mol=p['mol']
    exponents=np.repeat([mol.bas_exp(i)[0] for i in range(mol.nbas)],np.diff(mol.ao_loc_nr()))
    points=np.random.default_rng(842).uniform(-.24,.24,(40,3))
    x,y,z=points.T
    polys=np.column_stack((np.ones(len(x)),x,y,z,x*x,y*y,z*z,x*y,x*z,y*z))
    radial=np.exp(-np.sum(points**2,axis=1)[:,None]*exponents)
    ao=mol.eval_gto('GTOval_sph',points+p['origin'])
    coef=np.linalg.lstsq(polys[:25],(ao/radial)[:25],rcond=None)[0]
    check(np.max(abs((polys@coef)*radial-ao))<1e-9,'Invalid nuclear orbital expansion')
    return dict(originBohr=p['origin'].tolist(),exponents=exponents.tolist(),bohrA=float(BOHR),
                coefficients=coef.T.tolist())


def observables(p,d):
    m=p['mol']
    with m.with_common_orig(p['origin']):
        offset=np.einsum('xij,ij->x',m.intor('int1e_r',comp=3),d)
        second=np.einsum('xij,ij->x',m.intor('int1e_rr',comp=9),d).reshape(3,3)
    cov=(second-np.outer(offset,offset))*BOHR**2
    check(np.linalg.eigvalsh(cov).min()>-1e-9,'Nonphysical nuclear density')
    variance,axes=np.linalg.eigh((cov+cov.T)*.5)
    # A sign is only a convention. Near-degenerate axes are not identifiable.
    axes=axes.T[::-1].copy()
    for axis in axes:
        if axis[np.argmax(abs(axis))]<0:axis*=-1
    widths=np.sqrt(np.maximum(variance[::-1],0.))
    moments=dict(sigmaA=widths.tolist(),directionsXYZ=axes.tolist(),
                 minSpacingA=float(np.min(np.abs(np.diff(widths)))))
    # Real-space cuts through the mean position, in inverse cubic bohr.
    grid=np.linspace(-.32,.32,129)
    r=(p['origin']+offset)+np.eye(3)[:,None,:]*grid[None,:,None]/BOHR
    phi=m.eval_gto('GTOval_sph',r.reshape(-1,3))
    rho=np.einsum('ij,jk,ik->i',phi,d,phi,optimize=True).reshape(3,-1)
    return dict(atom=p['atom'],isotope=p['isotope'],massElectron=p['mass'],
                profile=dict(halfWidthA=.32,densityBohr3=rho.tolist()),
                normalization=float(np.sum(p['s']*d)),kineticHa=float(np.sum(p['k']*d)),
                centroidA=((p['origin']+offset)*BOHR).tolist(),offsetA=(offset*BOHR).tolist(),
                rmsA=math.sqrt(np.trace(cov)),covarianceA2=cov.tolist(),principalAxes=moments,
                densityAO=d.tolist(),densityBasis=_density_basis(p))


def _epc_nodes(p,nrad=64,nang=302):
    """Separate proton-centred Lebedev / Gauss–Legendre grid in bohr."""
    from pyscf.dft.gen_grid import MakeAngularGrid
    angular = MakeAngularGrid(nang)
    nodes,weights = np.polynomial.legendre.leggauss(nrad)
    radii = 2.5*(1+nodes)
    coordinates = (p['origin']+radii[:,None,None]*angular[None,:,:3]).reshape(-1,3)
    w = (10*np.pi*(weights*radii**2)[:,None]*angular[None,:,3]).ravel()
    return coordinates,w


def _epc_grid_coordinates(p,nrad=64,nang=302):
    return _epc_nodes(p,nrad,nang)[0]


def _epc_grid(mol,p,nrad=64,nang=302):
    coordinates,w=_epc_nodes(p,nrad,nang)
    return (w,mol.eval_gto('GTOval_sph',coordinates),p['mol'].eval_gto('GTOval_sph',coordinates))


def _epc17_functional(x, curvature=False, functional="epc17-2"):
    if isinstance(functional,tuple):
        name,scale=functional
        return tuple(y*scale for y in _epc17_functional(x,curvature,name))
    a,b,c = 2.35,2.4,{'epc17-1':3.2,'epc17-2':6.6}[functional]
    t = b*np.sqrt(x)
    denom = a-t+c*x
    first = -(a-.5*t)/denom**2
    if curvature:
        # f' + 2*x*f'' stays finite at a node of the proton orbital.
        return first, first+.5*t/denom**2+4*(a-.5*t)*(c*x-.5*t)/denom**3
    return -x/denom, first


def _epc17(grid,de,dp,functional="epc17-2"):
    """epc17 energy and derivatives with respect to both AO density matrices."""
    w,e,p = grid
    re = np.maximum(0,np.einsum('ij,ij->i',e@de,e))
    rp = np.maximum(0,np.einsum('ij,ij->i',p@dp,p))
    value,derivative = _epc17_functional(re*rp,functional=functional)
    derivative *= w
    ve = e.T@((derivative*rp)[:,None]*e)
    vp = p.T@((derivative*re)[:,None]*p)
    return float(w@value),ve,vp,float(w@rp)


def _minimize_proton(grid,de,p,old,field,functional):
    """Variational orbital step at fixed electron density, avoiding EPC fixed-point oscillations."""
    from scipy.optimize import minimize
    w,e,phi = grid
    re = np.maximum(0,np.einsum('ij,ij->i',e@de,e))
    energies,u = eigh(field,p['s'])
    s = p['s']
    start = eigh(u.T@s@old@s@u,subset_by_index=[len(u)-1,len(u)-1])[1][:,0]
    values = phi@u
    def objective(x):
        length = np.linalg.norm(x)
        y = x/length
        amplitude = values@y
        value,derivative = _epc17_functional(re*amplitude**2,functional=functional)
        f = energies*y + values.T@(w*derivative*re*amplitude)
        return float(y@(energies*y)+w@value), (2/length)*(f-y*(y@f))
    sol = minimize(objective,start,jac=True,method='L-BFGS-B',
                   options=dict(ftol=1e-15,gtol=1e-11,maxiter=120,maxls=40))
    check(np.linalg.norm(sol.jac)*np.linalg.norm(sol.x)<1e-7,
          'Proton orbital minimization failed. No NEO-DFT energy accepted.')
    # The energy can round to a constant several iterations before density convergence.
    # Refine the stationary orbital on its normalized tangent plane.
    y = sol.x/np.linalg.norm(sol.x)
    for _ in range(4):
        amplitude = values@y
        derivative,curvature = _epc17_functional(re*amplitude**2,curvature=True,functional=functional)
        f = energies*y + values.T@(w*derivative*re*amplitude)
        residual = f-y*(y@f)
        if np.linalg.norm(residual)<1e-12:
            break
        h = np.diag(energies-y@f)+values.T@((w*re*curvature)[:,None]*values)
        system = np.block([[h,y[:,None]],[y[None,:],np.zeros((1,1))]])
        delta = np.linalg.solve(system,np.r_[residual,0.])[:-1]
        check(np.linalg.norm(delta)<1e-3, 'Unstable Newton refinement of proton orbital')
        y -= delta
        y /= np.linalg.norm(y)
    c = u@y
    return np.outer(c,c)


def _epc_kernel(grid,co,cv,u,functional="epc17-2"):
    """Adiabatic second derivatives in normalized singlet and proton transition densities."""
    weights,ao,p = grid
    o,v = ao@co,ao@cv
    y = p@u
    re = 2*np.sum(o*o,axis=1)
    rp = y[:,0]**2
    first,curvature = _epc17_functional(re*rp,curvature=True,functional=functional)
    g = (curvature-first)*.5  # rho_e rho_p f'' remains finite at nodes
    electronic = np.einsum('gi,ga->gia',math.sqrt(2)*o,v).reshape(len(o),-1)
    proton = y[:,:1]*y[:,1:]
    # Avoid dividing by a vanishing proton density by cancelling the two occupied factors.
    pp = y[:,1:].T@((weights*g*re)[:,None]*y[:,1:])
    ee = electronic.T@((weights*g*rp/np.maximum(re,1e-100))[:,None]*electronic)
    ep = electronic.T@((weights*(first+g))[:,None]*proton)
    return ee,ep,pp


def _casida(a,b,roots):
    check(max(np.max(abs(t-t.T)) for t in (a,b))<1e-8,'Non-Hermitian NEO response block')
    # Solve (A-B)(A+B)(X+Y) = omega^2(X+Y) by a Hermitian similarity transform.
    w,t = eigh(a-b)
    check(w[0]>1e-10, 'NEO response has an unstable A-B matrix')
    half = (t*np.sqrt(w))@t.T
    w2,z = eigh(half@(a+b)@half,subset_by_index=[0,roots-1])
    check(w2[0]>1e-12, 'Imaginary or near-zero NEO response frequency. Check the reference.')
    omega = np.sqrt(w2)
    plus = (half@z)/np.sqrt(omega)
    minus = np.linalg.solve(half,z)*np.sqrt(omega)
    check(np.max(abs(plus.T@minus-np.eye(roots)))<1e-8,'NEO normalization failed')
    return omega,plus,minus


def _paired_davidson(products,gaps,roots):
    """Project both response blocks onto one real orthobasis. Cache images of each vector."""
    total=len(gaps)
    block=min(total,roots+2)
    seed=np.random.default_rng(5432).normal(size=(total,block))*1e-5/math.sqrt(total)
    seed[np.argsort(gaps)[:block],np.arange(block)]+=1
    u=au=bu=np.empty((total,0))
    calls=0
    for iteration in range(1,101):
        if u.shape[1]+seed.shape[1]>max(120,6*block):
            seed=np.column_stack((plus,minus,seed))
            u=au=bu=np.empty((total,0))
        for _ in range(2):
            seed-=u@(u.T@seed)
        new,s,_=np.linalg.svd(seed,full_matrices=False)
        new=new[:,s>max(s[0]*1e-11,1e-13)]
        check(new.shape[1]>0,'NEO-TDDFT response subspace stagnated')
        an,bn=products(new.T)
        calls+=new.shape[1]
        u,au,bu=[np.column_stack(pair) for pair in ((u,new),(au,an.T),(bu,bn.T))]
        omega,p,m=_casida(u.T@au,u.T@bu,block)
        plus,minus=u@p,u@m
        r1=(au+bu)@p-minus*omega
        r2=(au-bu)@m-plus*omega
        rx,ry=.5*(r1+r2),.5*(r1-r2)
        errors=np.linalg.norm(np.vstack((rx,ry)),axis=0)
        if max(errors[:roots])<2e-9:
            return omega[:roots],plus[:,:roots],minus[:,:roots],errors[:roots],dict(
                responseIterations=iteration,responseMatvecs=calls,responseSubspace=u.shape[1])
        idx=errors>1e-9
        seed=np.column_stack((rx[:,idx]/np.maximum(abs(gaps[:,None]-omega[idx]),1e-4),
                              ry[:,idx]/np.maximum(abs(gaps[:,None]+omega[idx]),1e-4)))
    raise ValueError('NEO-TDDFT did not converge within 100 response iterations')


def _epc_action(grid,co,cv,u,functional):
    """Only mixed and nuclear kernels are stored. Apply the electron kernel in grid tiles."""
    weights,ao,p=grid
    o,v=ao@co,ao@cv
    y=p@u
    re=2*np.sum(o*o,axis=1)
    rp=y[:,0]**2
    first,curvature=_epc17_functional(re*rp,curvature=True,functional=functional)
    g=.5*(curvature-first)
    pp=y[:,1:].T@((weights*g*re)[:,None]*y[:,1:])
    ew=weights*g*rp/np.maximum(re,1e-100)
    n=o.shape[1]*v.shape[1]
    def tiles():
        stride=max(1,min(1024,1000000//n))
        for start in range(0,len(o),stride):
            sl=slice(start,start+stride)
            yield sl,np.einsum('gi,ga->gia',math.sqrt(2)*o[sl],v[sl]).reshape(-1,n)
    ep=np.zeros((n,y.shape[1]-1))
    proton=(weights*(first+g))[:,None]*y[:,:1]*y[:,1:]
    for sl,t in tiles():
        ep+=t.T@proton[sl]
    def apply(trials):
        result=np.zeros_like(trials)
        for sl,t in tiles():
            result+=((trials@t.T)*ew[sl])@t
        return result
    return apply,ep,pp


def _response(mf,ps,grids,nuclear,repulsion,roots,ground,functional,solver):
    args=(mf,ps,grids,nuclear,repulsion,roots,ground,functional,solver)
    if solver!='mo':
        return _response_standard(*args)
    if __package__:
        from .neo_td_fast import solve
    else:
        import runpy
        solve=runpy.run_path(os.path.join(os.path.dirname(__file__),'neo_td_fast.py'))['solve']
    return solve(*args[:-1],_response_standard,_epc17_functional,_site_epc,_response_states)


def _response_standard(mf,ps,grids,nuclear,repulsion,roots,ground,functional,solver):
    """Full adiabatic electron–proton response with de-excitation amplitudes."""
    from pyscf.tdscf.rhf import get_ab,gen_tdhf_operation
    co=mf.mo_coeff[:,mf.mo_occ==2]
    cv=mf.mo_coeff[:,mf.mo_occ==0]
    n=co.shape[1]*cv.shape[1]
    gaps=np.concatenate([e[1:]-e[0] for e,u in nuclear])
    total=n+len(gaps)
    if solver=='auto':
        solver='iterative' if mf.mol.nao>32 or total>304 else 'direct'
    direct=solver=='direct'
    stats=dict(responseSolver=solver,responseDimension=total)
    if direct:
        ea,eb=get_ab(mf)
        a,b=ea.reshape(n,n),eb.reshape(n,n)
    ep=np.zeros((n,len(gaps)))
    pp=np.zeros((len(gaps),len(gaps)))
    kernels=[]
    slices=[]
    start=0
    for i,(p,(energy,u)) in enumerate(zip(ps,nuclear)):
        sl=slice(start,start+len(energy)-1)
        start=sl.stop
        slices.append(sl)
        ep[:,sl]=-math.sqrt(2)*np.einsum('ijxy,ik,jl,x,ya->kla',p['eri'],co,cv,u[:,0],u[:,1:],
                                         optimize=True).reshape(n,-1)
        if functional!='none':
            fn=_epc_kernel if direct else _epc_action
            ee,mixed,pp[sl,sl]=fn(grids[i],co,cv,u,_site_epc(functional,p['isotope']))
            ep[:,sl]+=mixed
            if direct:
                a+=ee
                b+=ee
            else:
                kernels.append(ee)
    for (i,j),eri in repulsion.items():
        u,w=nuclear[i][1],nuclear[j][1]
        mixed=np.einsum('ijxy,i,ja,x,yb->ab',eri,u[:,0],u[:,1:],w[:,0],w[:,1:],optimize=True)
        pp[slices[i],slices[j]]=mixed
        pp[slices[j],slices[i]]=mixed.T
    slices=[slice(n+sl.start,n+sl.stop) for sl in slices]
    if direct:
        a=np.block([[a,ep],[ep.T,pp+np.diag(gaps)]])
        b=np.block([[b,ep],[ep.T,pp]])
        omega,plus,minus=_casida(a,b,roots)
        x,y=.5*(plus+minus),.5*(plus-minus)
        residual=np.linalg.norm(np.vstack([a@x+b@y-x*omega,b@x+a@y+y*omega]),axis=0)
    else:
        vind,diagonal=gen_tdhf_operation(mf,singlet=True)
        def products(z):
            electrons,nuclei=z[:,:n],z[:,n:]
            # Avoid a stack of large AO trial densities for many simultaneous roots.
            response=np.vstack([vind(np.hstack((q,np.zeros_like(q)))) for q in np.array_split(
                electrons,math.ceil(len(z)/4))])
            mixed=nuclei@ep.T
            for kernel in kernels:
                mixed+=kernel(electrons)
            pn=electrons@ep+nuclei@pp
            return (np.hstack((response[:,:n]+mixed,pn+nuclei*gaps)),
                    np.hstack((-response[:,n:]+mixed,pn)))
        omega,plus,minus,residual,extra=_paired_davidson(products,np.r_[diagonal[:n],gaps],roots)
        stats.update(extra)
    return _response_states(mf,ps,nuclear,ground,co,cv,slices,omega,plus,minus,residual,stats)


def _response_states(mf,ps,nuclear,ground,co,cv,slices,omega,plus,minus,residual,stats):
    n=co.shape[1]*cv.shape[1]
    electronic = np.einsum('xij,ik,jl->xkl',mf.mol.intor('int1e_r',comp=3),co,cv).reshape(3,n)
    proton = np.hstack([np.einsum('xij,i,jl->xl',p['mol'].intor('int1e_r',comp=3),u[:,0],u[:,1:])
                        for p,(_,u) in zip(ps,nuclear)])
    dipoles = -math.sqrt(2)*electronic@plus[:n]+proton@plus[n:]
    check(max(residual)<1e-8,'NEO-TDDFT residual too large')
    states=[]
    for i,(mu,delta) in enumerate(zip(dipoles.T,omega)):
        states.append(dict(root=i+1,excitationEV=float(delta*EV),transitionDipoleAU=mu.tolist(),
                           energyHa=float(ground+delta),oscillatorStrength=float(2/3*delta*(mu@mu)),
                           residualHa=float(residual[i]),nuclearMetrics=[float(plus[sl,i]@minus[sl,i]) for sl in slices],
                           protonMetric=float(plus[n:,i]@minus[n:,i])))
    return states,stats



def _mirror_labels(mol):
    """Parity under a Cartesian reflection fixing every centre, in real spherical AO order."""
    if mol.cart:return None
    axes=np.flatnonzero(np.ptp(mol.atom_coords(),axis=0)==0)
    if not len(axes):return None
    axis=int(axes[0])
    phase=[]
    for sh in range(mol.nbas):
        l=mol.bas_angular(sh)
        if l==1:
            signs=[int(axis==j) for j in range(3)]
        elif axis==2:
            signs=[(l+m)%2 for m in range(-l,l+1)]
        else:
            signs=[(int(m<0)+(m if axis==0 else 0))%2 for m in range(-l,l+1)]
        phase.extend(signs*mol.bas_nctr(sh))
    return np.array(phase,dtype=bool)


def _mirror_blocks(eri,labels,t):
    # Never discard even the smallest nonzero coupling. This also guards against
    # other spherical harmonic conventions or loss of symmetry in a backend.
    groups=[np.flatnonzero(labels==b) for b in (False,True)]
    if not groups[1].size or not eri.flags.owndata:return None
    sizes=[int(g.size*(g.size+1)//2) for g in groups]
    if sizes[0]+sizes[1]>.8*len(eri):return None
    for row,b in enumerate(labels):
        col=groups[1-int(b)]
        if np.any(eri[t[row]+col[:col.searchsorted(row)]]):return None
    odd=np.empty(sizes[1])
    # Copy the smaller block first, then compact the other one in place.
    for g,buf in ((groups[1],odd),(groups[0],eri)):
        start=0
        for j,row in enumerate(g,1):
            buf[start:start+j]=eri[t[row]+g[:j]]
            start+=j
    eri.resize(sizes[0],refcheck=False)
    return ((groups[0],eri),(groups[1],odd))


@lru_cache(maxsize=1)
def _rhf_library():
    if __package__:
        from .desktop_native import kernel_library
        return kernel_library
    import runpy
    from pathlib import Path
    source = Path(__file__).with_name('desktop_native.py')
    return runpy.run_path(str(source))['kernel_library'] if source.is_file() else lambda: None


def _rust_rhf(eri,n,first):
    import ctypes
    if not eri.flags.aligned or not eri.flags.writeable or n<10:
        return False
    function = getattr(_rhf_library()(), 'aether_rhf_s8_v1', None)
    if function is None:
        return False
    function.argtypes = [ctypes.c_void_p,ctypes.c_size_t,ctypes.c_size_t,ctypes.c_size_t]
    function.restype = ctypes.c_int
    return function(eri.ctypes.data,eri.size,n,first)==0


def _pack_rhf(eri,n,mirror=None,*,first_ao=0):
    """Transform an owned s8 ERI vector into the symmetric restricted JK map.
    (ij|kl), (ik|jl), (il|jk) close under permutation. Visiting each
    multiset once lets us overwrite in place, even with coincident labels.
    """
    from scipy.linalg.blas import dspmv
    p=n*(n+1)//2
    if eri.shape!=(p*(p+1)//2,) or eri.dtype!=np.float64 or not eri.flags.c_contiguous:
        raise ValueError('Expected packed double ERIs')
    def tri(a):return a*(a+1)//2
    t=tri(np.arange(p,dtype=np.int64))
    i,j=np.tril_indices(n)
    # Reuse the triangular k,l indices for every row j.
    # Each triplet has the same largest AO index a. A fixed-centre prefix
    # already transformed on the preceding scan point stays untouched.
    native = _rust_rhf(eri,n,first_ao)
    for a in range(n if native else first_ao,n):
        ta=t[a]
        for b in range(a+1):
            k,l=i[:t[b]+b+1],j[:t[b]+b+1]
            u=t[ta+b]+t[k]+l
            v=t[ta+k]+t[b]+l
            if a==b:
                w=v
            else:
                w=t[ta+l]+t[b]+k
            x,y,z=eri[u],eri[v],eri[w]
            eri[u]=x-.25*(y+z)
            eri[v]=y-.25*(x+z)
            eri[w]=z-.25*(x+y)
    blocks=_mirror_blocks(eri,mirror[i]^mirror[j],t) if mirror is not None else None
    def get_veff(mol=None,dm=None,dm_last=0,vhf_last=0,hermi=1,**kwargs):
        if dm.shape!=(n,n) or np.iscomplexobj(dm) or hermi!=1:
            raise ValueError('Expected real symmetric closed-shell density')
        d=dm[i,j]+dm[j,i]
        d[t[:n]+np.arange(n)]*=.5
        if blocks is None:
            out=dspmv(p,1.,eri,d,lower=0)
        else:
            out=np.empty_like(d)
            for g,buf in blocks:out[g]=dspmv(len(g),1.,buf,d[g],lower=0)
        f=np.empty_like(dm)
        f[i,j]=f[j,i]=out
        return f
    get_veff.operator_size=sum(x.size for _,x in blocks) if blocks else eri.size
    get_veff.packing_backend='rust' if native else 'numpy'
    return get_veff


def fixed_block(mol, fixed, threads=1):
    """Raw and RHF-packed s8 integrals among the first `fixed` atoms: the scan-invariant prefix."""
    from pyscf import lib
    part = gto.M(atom=[(mol.atom_symbol(i), mol.atom_coord(i)) for i in range(fixed)], unit='Bohr',
                 basis=mol.basis, cart=mol.cart, verbose=0, spin=None)
    with lib.with_omp_threads(threads):
        raw = part.intor('int2e', aosym='s8')
    packed = raw.copy()
    _pack_rhf(packed, part.nao)
    return raw, packed


class ScanIntegrals:
    """Worker-local raw and RHF s8 buffers, valid only during a single scan.

    All moving centres follow the fixed atoms in the internal AO ordering.
    Refresh complete triangular rows, without a second O(n^4) index table.
    Buffers are borrowed by the current solve, never stored in a result.
    """
    def __init__(self, mol, fixed, shared=None):
        # shared: (raw, packed) prefixes of the fixed-centre block prepared once by the scan driver,
        # read-only here. Each worker still owns its full buffers and every moving-centre entry.
        self.shared = shared
        self.fixed = fixed
        self.anchor = mol.atom_coords()[:fixed].copy()
        self.basis = mol._bas.copy()
        self.charges = mol.atom_charges()
        self.basis_start = int(mol._bas[:,[gto.PTR_EXP,gto.PTR_COEFF]].min())
        self.params = mol._env[self.basis_start:].copy()
        self.shell, _, self.nf, _ = map(int, mol.aoslice_by_atom()[fixed])
        self.n = mol.nao
        self.p = self.n*(self.n+1)//2
        count = self.nf*(self.nf+1)//2
        self.prefix = count*(count+1)//2
        self.eri = self.rhf = self.operator = None

    def update(self, mol):
        # A failed identity check must never leave a stale operator in use.
        check(mol.nao == self.n and not mol.cart and
              np.array_equal(self.basis, mol._bas) and
              np.array_equal(self.charges, mol.atom_charges()) and
              np.array_equal(self.anchor, mol.atom_coords()[:self.fixed]) and
              np.array_equal(self.params, mol._env[self.basis_start:]),
              'Scan basis or fixed centres changed')
        first = self.eri is None
        preloaded = first and self.shared is not None
        start = 0 if first and not preloaded else self.prefix
        if preloaded:
            raw, packed = self.shared
            check(raw.shape == packed.shape == (self.prefix,), 'Shared fixed-centre block has the wrong size')
            self.eri = np.empty(self.p*(self.p+1)//2)
            self.rhf = np.empty_like(self.eri)
            self.eri[:self.prefix] = raw
            self.rhf[:self.prefix] = packed
        if first and not preloaded:
            self.eri = mol.intor('int2e', aosym='s8')
            self.rhf = np.empty_like(self.eri)
        else:
            # Keep each temporary integral block close to 8 MiB, or one shell.
            loc = mol.ao_loc_nr()
            lo = self.shell
            width = max(1, (1024*1024)//(self.p*self.n))
            nb = mol.nbas
            pos = start
            while lo < nb:
                hi = max(lo+1, int(np.searchsorted(loc, loc[lo]+width, side='right'))-1)
                rows = mol.intor('int2e', aosym='s2kl',
                                 shls_slice=(lo,hi,0,nb,0,nb,0,nb)).reshape(-1,self.n,self.p)
                for i, block in enumerate(rows, int(loc[lo])):
                    k = i*(i+1)//2
                    for j in range(i+1):
                        end = pos+k+j+1
                        self.eri[pos:end] = block[j,:k+j+1]
                        pos = end
                del rows, block
                lo = hi
            check(pos == self.eri.size, 'Incomplete moving-centre integral block')
        self.rhf[start:] = self.eri[start:]
        self.operator = _pack_rhf(self.rhf, self.n, first_ao=0 if first and not preloaded else self.nf)
        return dict(total=int(self.eri.size), reused=int(start), updated=int(self.eri.size-start),
                    packingBackend=self.operator.packing_backend,
                    fixedAtoms=self.fixed, fixedOrbitals=self.nf)


class _ResponseHistory:
    """Predict an electronic Fock step from differences in the Löwdin basis."""
    def __init__(self, inherited):
        self.borrowed = inherited
        self.local = []

    def differences(self):
        f, e = self.local[-1]
        return [(a-f,b-e) for a,b in self.local[:-1]] + self.borrowed

    def step(self, field, error):
        if self.local and np.linalg.norm(error) > 2*np.linalg.norm(self.local[-1][1]):
            self.borrowed = []
        self.local.append((field,error))
        del self.local[:-8]
        pairs = self.differences()
        if not pairs:
            return field
        jac = np.stack([e for _,e in pairs],axis=1)
        coeff = np.linalg.lstsq(jac,-error,rcond=1.e-9)[0]
        # A tiny inherited difference can have a large coefficient. Bound
        # the resulting physical step instead of the coefficient alone.
        correction = sum(a*c for (a,_),c in zip(pairs,coeff))
        if not np.isfinite(correction).all() or np.linalg.norm(correction)>max(1.e-8,20*np.linalg.norm(error)):
            self.borrowed = []
            return field
        return field + correction


def prepare_packed(mf,spec):
    """Reuse one spin-summed RHF operator across all nuclear updates at fixed geometry."""
    from pyscf import lib
    mol=mf.mol
    n=mol.nao
    if (n<60 or spec['kind']!='NEO-HF' or spec.get('nuclearMixer','projected')!='projected'
            or spec.get('optimize') or spec.get('optimizeNuclearBasis') or mol.spin or mol.cart):
        return False
    count=len(spec['nuclei'])
    p=sum((2*l+1)*len(row) for l,row in enumerate(_basis(spec)))
    q=n*(n+1)//2
    slots=(count+1)*n*n*p*p+count*(count-1)//2*p**4
    # Reserve space for mixed integrals and for the permutation work arrays.
    need=8*(q*(q+1)//2+slots+32*q)/1e6
    if lib.current_memory()[0]+need>mf.max_memory*.9:
        return False
    mirror=None
    if n>=95 and lib.current_memory()[0]+max(need,(q*q*5.1)/1e6)<.9*mf.max_memory:
        mirror=_mirror_labels(mol)
    mf._aether_packed=_pack_rhf(mol.intor('int2e',aosym='s8'),n,mirror)
    mf.get_veff=mf._aether_packed
    return True


def _accelerate_nuclei(ps,old,new,fields,history):
    """Pulay extrapolation of nuclear Hamiltonians with physical one-site projectors.

    The residual uses the same metric as the convergence check. Require an
    affine bounded predictor, then diagonalize at each site to preserve trace.
    """
    err=np.concatenate([(p['s']@(b-a)@p['s']).ravel() for p,a,b in zip(ps,old,new)])
    norm=np.linalg.norm(err)
    if history and norm>1.6*history[-1][2]:
        history.clear()
        return [.8*b+.2*a for a,b in zip(old,new)],'damped'
    history.append((err,fields,norm))
    del history[:-6]
    if len(history)==1:return new,'direct'
    delta=np.stack([v[0]-err for v in history[:-1]],axis=1)
    alpha=np.linalg.lstsq(delta,-err,rcond=1.e-7)[0]
    weights=np.r_[alpha,1.-alpha.sum()]
    if np.linalg.norm(weights,ord=1)>6.:
        # A near-collinear history can require a huge extrapolation. Regularize
        # the differences toward the current field until the affine weights
        # fit the same trust bound instead of discarding every correction.
        u,s,vh=np.linalg.svd(delta,full_matrices=False)
        if not s[0]:return new,'direct'
        target=u.T@(-err)
        for damping in (1.e-6,1.e-5,1.e-4,1.e-3,1.e-2,.1,1.,2.,4.,8.,16.):
            alpha=vh.T@(target*s/(s*s+(s[0]*damping)**2))
            weights=np.r_[alpha,1.-alpha.sum()]
            if np.linalg.norm(weights,ord=1)<=6.:break
    if np.linalg.norm(weights,ord=1)>6. or np.linalg.norm(err+delta@alpha)>.97*norm:
        return new,'direct'
    trial=[]
    for i,p in enumerate(ps):
        f=sum(c*h[1][i] for c,h in zip(weights,history))
        _,u=eigh(f,p['s'],subset_by_index=[0,0])
        trial.append(u@u.T)
    return trial,'projected-diis'


def _joint_seed(mf,ref,core,e0,ps,repulsion,de,dp,limit=34,*,packed=True):
    """Predict a stationary product with one simultaneous Pulay subspace.

    Only a guess. The ordinary electronic solver and unextrapolated site
    updates below must independently confirm this product or start over.
    """
    m=mf.mol
    n=m.nao
    occupied=m.nelectron//2
    s=mf.get_ovlp()
    x=mf.check_linear_dependency(s)
    if x.shape!=(n,n) or not 0<occupied<n:
        return None
    start=ref.mo_coeff[:,ref.mo_occ>0]
    metrics=[s]+[p['s'] for p in ps]
    if callable(packed):
        veff=packed
    elif packed:
        # Build on a private copy: the original integrals are needed for the
        # full, unaccelerated verification and by the caller afterwards.
        veff=_pack_rhf(mf._eri.copy(),n)
    else:
        veff=mf.get_veff
    history=[]
    used=False
    for step in range(limit):
        h=core-sum(left(p['eri'],d) for p,d in zip(ps,dp))
        v=veff(m,de)
        f=h+v
        fp=_nuclear_fields(ps,repulsion,de,dp)
        fields=[f]+fp
        error=[]
        for a,b,c in zip(fields,[de]+dp,metrics):
            y=a@b@c
            error.append((y-y.T).ravel())
        r=np.concatenate(error)
        norm=np.linalg.norm(r)
        if not math.isfinite(norm):
            return None
        if step and used and norm<2.e-10:
            # An actual energy expectation and unmixed nuclear residual,
            # never an extrapolated energy or a stopping test on energy alone.
            enuc=sum(np.sum(p['h']*d) for p,d in zip(ps,dp))
            enn=sum(np.sum(left(t,dp[j])*dp[i]) for (i,j),t in repulsion.items())
            energy=float(e0+np.sum((h+.5*v)*de)+enuc+enn)
            residual=0.
            for p,d,a in zip(ps,dp,fp):
                _,u=eigh(a,p['s'],subset_by_index=[0,0])
                residual=max(residual,float(np.linalg.norm(p['s']@(u@u.T-d)@p['s'])))
            if residual>1.e-8:
                return None
            return de,dp,dict(iteration=1,energyHa=energy,nuclearResidual=residual,
                              nuclearUpdate='projected-diis',stage='joint-predictor',
                              jointSteps=step+1,jointCommutator=float(norm))
        if history and norm>2*history[-1][2]:
            return None
        # Extra joint steps cost one Fock update each. Only spend them
        # close to the fixed point and while the last six steps halve the
        # residual. This does not change the final acceptance criteria.
        if step>=21 and (norm>1.e-5 or norm>.5*history[-6][2]):
            return None
        history.append((r,fields,norm))
        del history[:-7]
        if len(history)>1:
            delta=np.stack([row[0]-r for row in history[:-1]],axis=1)
            alpha=np.linalg.lstsq(delta,-r,rcond=1.e-10)[0]
            weights=np.append(alpha,1.-alpha.sum())
            if np.abs(weights).sum()>10:
                return None
            fields=[sum(w*row[1][i] for w,row in zip(weights,history))
                    for i in range(len(fields))]
            used=True
        values,c=np.linalg.eigh(x.T@fields[0]@x)
        if values[occupied]-values[occupied-1]<.01:
            return None
        u=x@c[:,:occupied]
        if np.linalg.svd(start.T@s@u,compute_uv=False)[-1]<.98:
            return None
        de=2*(u@u.T)
        previous=dp
        dp=[]
        for p,a,b in zip(ps,fields[1:],previous):
            w,v=eigh(a,p['s'],subset_by_index=[0,1])
            q=p['s']@v[:,0]
            if w[1]-w[0]<1.e-5 or q@b@q<.90:
                return None
            dp.append(v[:,:1]@v[:,:1].T)
    return None


def energy_path(mol, sites, isotopes, cycles, previous, deadline, *, integrals=None, relax=False,
                accept='state'):
    """Fixed-geometry PB4-D energies only. A four-step guess is never a reference result.

    accept='state' (default) keeps the published acceptance: energy change below 1e-11 Ha and
    residual, nuclear residual and density change below 1e-8 in the verification pass.
    accept='energy' is for requests that use the energy alone. The predictor hands over once its
    residual is below 1e-6 and the verification pass, still on the original integrals with a fresh
    diagonalization, requires an energy change below 1e-11 Ha and a residual below 1e-5. The energy
    error is second order in the residual, the density is converged to about 1e-6 only, and the
    result records acceptance='energy'. If the energy has not settled, the pass counts as an
    ordinary iteration and the hand-over residual is tightened (at most three times).
    """
    import time
    if any(os.environ.get(key,'').strip().lower() in ('0','off','false')
           for key in ('AETHER_JOINT_NEO','AETHER_PACKED_MIXED')):
        return None
    if cycles < 12 or len(sites) > 4 or mol.spin or mol.cart:
        return None
    ids = [i-1 for i in sites]
    classical = [i for i in range(mol.natm) if i not in ids]
    n, occupied = mol.nao, mol.nelectron//2
    coords, charges = mol.atom_coords(), mol.atom_charges()
    e0 = sum(charges[i]*charges[j]/np.linalg.norm(coords[i]-coords[j])
             for i in classical for j in classical if i < j)
    h0 = scf.hf.get_hcore(mol)
    core = h0.copy()
    for i in ids:
        with mol.with_rinv_origin(coords[i]):
            core += mol.intor_symmetric('int1e_rinv')
    s = mol.intor_symmetric('int1e_ovlp')

    def transform(metric):
        w, c = np.linalg.eigh(metric)
        if w[0] < 1.e-9:
            raise np.linalg.LinAlgError("Dependent basis in energy path")
        return c/np.sqrt(w)

    relax = relax and len(sites)==1
    if relax:
        # Canonical eigenvectors can change sign or swap on displacement.
        w, c = np.linalg.eigh(s)
        if w[0] < 1.e-9:
            raise np.linalg.LinAlgError("Dependent basis in energy path")
        x = (c/np.sqrt(w)) @ c.T
        triangle = np.tril_indices(n,-1)
    else:
        x = transform(s)
    if integrals is None:
        eri = mol.intor('int2e', aosym='s8')
        packed = _pack_rhf(eri.copy(), n) if n >= 14 else None
    else:
        eri, packed = integrals.eri, integrals.operator
    if accept not in ('state', 'energy'):
        raise ValueError("accept must be 'state' or 'energy'")
    builds = 0

    def interaction(density, verify=False):
        nonlocal builds
        builds += 1
        if packed is not None and not verify:
            return packed(mol, density)
        j, k = scf.hf.dot_eri_dm(eri, density, hermi=1)
        return j - .5*k

    def orbitals(field):
        w, c = np.linalg.eigh(x.T @ field @ x)
        return x @ c[:, :occupied], float(w[occupied]-w[occupied-1])

    # The DIIS metric is orthonormal separately for each particle species.
    def mix(history, fields, residual):
        history.append((fields, residual))
        del history[:-8]
        if len(history) == 1:
            return fields
        delta = np.stack([r-residual for _, r in history[:-1]], axis=1)
        alpha = np.linalg.lstsq(delta, -residual, rcond=1.e-10)[0]
        weights = np.append(alpha, 1.-alpha.sum())
        if not np.isfinite(weights).all() or np.abs(weights).sum() > 25:
            history.clear()
            return fields
        return [sum(c*a[i] for c, (a, _) in zip(weights, history)) for i in range(len(fields))]

    u = old_nuclear = None
    secants = []
    isotope_change = None
    if previous is not None:
        last, last_u, last_dp = previous[:3]
        if (last.nao == n and np.array_equal(last.atom_charges(), charges)
                and np.linalg.norm(coords-last.atom_coords(), axis=1).max() < .5):
            projected = scf.addons.project_mo_nr2nr(last, last_u, mol)
            gram = projected.T @ s @ projected
            if np.linalg.eigvalsh(gram).min() > .90:
                u = projected @ transform(gram)
                old_nuclear = last_dp
                if relax and len(previous)>3:
                    secants, isotope_change = previous[3:]
    warm = u is not None
    if not warm:
        u, _ = orbitals(h0)
        history = []
        for _ in range(4):
            density = 2*u @ u.T
            f = h0 + interaction(density)
            g = x.T @ (f @ density @ s) @ x
            field, = mix(history, [f], (g-g.T).ravel())
            u, _ = orbitals(field)
    anchor = u
    output = {}
    for symbol in isotopes:
        # The nuclear AO coefficients are transferable only within the same
        # isotope in the same local translated basis. Always rebuild the ERIs.
        ps = [nucleus(mol, i, symbol, classical, PB4D, compact=True) for i in ids]
        pairs = {(i,j):pair(p['mol'], ps[j]['mol'], True)
                 for i,p in enumerate(ps) for j in range(i+1,len(ps))}
        metrics = [s] + [p['s'] for p in ps]
        orth = [x] + [transform(t) for t in metrics[1:]]
        def nuclear(fields):
            result = []
            for a, t in zip(fields, orth[1:]):
                w, v = np.linalg.eigh(t.T @ a @ t)
                if w[1]-w[0] < 1.e-5:
                    raise np.linalg.LinAlgError("Near-degenerate nuclear state")
                y = t @ v[:,0]
                result.append(np.outer(y,y))
            return result
        de = 2*u @ u.T
        if relax and symbol != isotopes[0] and isotope_change is not None:
            # Use the neighbour's isotope response only to rotate the occupied
            # space. A raw density sum would not be an idempotent projector.
            trial = u + .5*isotope_change @ s @ u
            gram = trial.T @ s @ trial
            if np.linalg.eigvalsh(gram).min()>.90:
                u = trial @ transform(gram)
                de = 2*u @ u.T
        if old_nuclear is None:
            dp = nuclear([p['h']-right(p['eri'], de) for p in ps])
            if pairs:
                dp = nuclear(_nuclear_fields(ps, pairs, de, dp))
        else:
            dp = old_nuclear
        history = []
        model = _ResponseHistory(secants) if relax else None
        last_energy = None
        verify = False
        handover = 2.e-10 if accept == 'state' else 1.e-6
        failed = 0
        for step in range(min(cycles, 52)):
            if time.perf_counter() >= deadline:
                raise TimeoutError("Time budget exhausted in coupled NEO verification")
            if relax and not verify:
                # With one quantum nucleus this is the exact minimizer at
                # frozen electron density. The last pass tests both species.
                minimized = _nuclear_fields(ps, pairs, de, dp)
                dp = nuclear(minimized)
            h = core - sum(left(p['eri'], d) for p,d in zip(ps,dp))
            v = interaction(de, verify)
            fields = [h+v] + (minimized if relax and not verify else _nuclear_fields(ps, pairs, de, dp))
            errors = []
            for f, d, metric, t in zip(fields, [de]+dp, metrics, orth):
                g = t.T @ (f @ d @ metric) @ t
                errors.append((g-g.T).ravel())
            r = np.concatenate(errors)
            norm = float(np.linalg.norm(r))
            energy = float(e0 + np.sum((h+.5*v)*de)
                           + sum(np.sum(p['h']*d) for p,d in zip(ps,dp))
                           + sum(np.sum(left(a,dp[j])*dp[i]) for (i,j),a in pairs.items()))
            if not np.isfinite(energy+norm):
                return None
            if verify:
                # The verification pass uses the original s8 integrals and
                # a fresh diagonalization without extrapolation or level shifts.
                final, gap = orbitals(fields[0])
                new_dp = nuclear(fields[1:])
                dr = max(float(np.linalg.norm(p['s'] @ (a-b) @ p['s']))
                         for p,a,b in zip(ps,dp,new_dp))
                change = float(np.max(np.abs(2*final @ final.T-de)))
                overlap = float(np.linalg.svd(anchor.T @ s @ final, compute_uv=False)[-1])
                sound = gap > .01 and overlap >= .98
                settled = abs(energy-last_energy) < 1.e-11 and (
                    norm < 1.e-8 and dr < 1.e-8 and change < 1.e-8 if accept == 'state' else norm < 1.e-5)
                if not sound or (not settled and (accept == 'state' or failed >= 3
                                                  or step+2 >= min(cycles, 52))):
                    return None
                if not settled:
                    # Energy acceptance only: the energy had not settled at this residual. Keep the
                    # exact fields of this pass as an ordinary iteration and hand over again later.
                    failed += 1
                    handover = max(2.e-10, .1*min(handover, norm))
                    verify = False
                    last_energy = energy
                    if relax:
                        eig, vec = np.linalg.eigh(model.step(x.T @ fields[0] @ x,errors[0].reshape(n,n)[triangle]))
                        u, gap = x @ vec[:,:occupied], float(eig[occupied]-eig[occupied-1])
                    else:
                        fields = mix(history, fields, r)
                        u, gap = orbitals(fields[0])
                        dp = nuclear(fields[1:])
                    if gap < .01:
                        return None
                    de = 2*u @ u.T
                    continue
                output[symbol] = dict(energyHa=energy, converged=True, iterations=step+1,
                    jointResidual=norm, nuclearResidual=dr, deltaDensity=change,
                    verificationDeltaHa=abs(energy-last_energy), occupiedOverlap=overlap,
                    fockBuilds=builds, predictor='relaxed' if relax else 'joint',
                    inheritedPairs=len(secants), acceptance=accept, verificationRetries=failed)
                builds = 0
                if relax and model.local:
                    secants=model.differences()[:16]
                if symbol == isotopes[0]:
                    carry = (mol, final, new_dp)
                    first_density = 2*final @ final.T
                elif relax:
                    carry += (secants, 2*final @ final.T - first_density)
                u, old_nuclear = final, None
                break
            verify = last_energy is not None and norm < handover
            last_energy = energy
            if relax and not verify:
                eig, vec = np.linalg.eigh(model.step(x.T @ fields[0] @ x,errors[0].reshape(n,n)[triangle]))
                u, gap = x @ vec[:,:occupied], float(eig[occupied]-eig[occupied-1])
                if gap < .01:
                    return None
                de = 2*u @ u.T
                continue
            if not verify:
                fields = mix(history, fields, r)
            u, gap = orbitals(fields[0])
            if gap < .01:
                return None
            de = 2*u @ u.T
            dp = nuclear(fields[1:])
        else:
            return None
    return output, carry, warm


def mean_field(mol,reference,spec,state=None,*,environment=None,_joint=True,_pair=None):
    ids=spec['nuclei']
    ks=spec['kind'] in ('NEO-DFT','NEO-TDDFT')
    functional=spec.get('epc','epc17-2') if ks else 'none'
    epc_active=functional!='none'
    check(isinstance(ids,list) and 1<=len(ids)<mol.natm,
          'Select distinct quantum H or D atoms and leave at least one clamped anchor')
    if spec['kind']=='NEO-HF':
        preflight(mol,spec,len(ids),mol.max_memory)
    else:
        check(len(ids)<=8,'Select at most eight quantum H or D atoms for this molecular method')
    sites=[]
    for entry in ids:
        check(isinstance(entry,dict) and set(entry)=={'atom','isotope'} and
              type(entry['atom']) is int and entry['isotope'] in MASS,'Use one-based atom and isotope H or D')
        i=entry['atom']-1
        check(0<=i<mol.natm and mol.atom_pure_symbol(i)=='H' and i not in sites,'Select distinct hydrogen atoms')
        sites.append(i)
    classical=[i for i in range(mol.natm) if i not in sites]
    check(classical,'Leave at least one clamped nucleus to anchor the molecule')
    e0=sum(mol.atom_charge(i)*mol.atom_charge(j)/np.linalg.norm(mol.atom_coord(i)-mol.atom_coord(j))
           for i in classical for j in classical if i<j)
    # Remove each quantum nucleus from the point-charge Hamiltonian exactly once.
    if _pair is not None and 'core' in _pair:
        core=_pair['core'].copy()
    else:
        core=reference.get_hcore().copy()
        for i in sites:
            with mol.with_rinv_origin(mol.atom_coord(i)):
                core += mol.intor_symmetric('int1e_rinv')
        if _pair is not None:
            _pair['core']=core.copy()
    shells=_basis(spec)
    accelerate=spec['kind']=='NEO-HF' and spec.get('nuclearMixer','projected')=='projected'
    ordinary=(_joint and accelerate and environment is None and not mol.spin and not mol.cart
              and type(reference) is scf.hf.RHF and type(mol) is gto.Mole
              and reference.converged and 2<=mol.nao and len(ids)<=4
              and not any(spec.get(k) for k in ('optimize','neoOptimize','gradient','optimizeNuclearBasis'))
              and spec.get('nuclearBasis','PB4-D')=='PB4-D')
    semi=(_joint and ks and epc_active and spec.get('neoDftSolver')=='semi'
          and environment is None and state is None and not mol.spin and not mol.cart
          and spec.get('nuclearBasis','PB4-D')=='PB4-D' and spec.get('maxCycle',80)>=12
          and not any(spec.get(k) for k in ('optimize','neoOptimize','gradient','optimizeNuclearBasis')))
    compact=((ordinary or (semi and spec['kind']=='NEO-DFT')) and state is None
             and os.environ.get('AETHER_PACKED_MIXED','').lower() not in ('0','off','false'))
    ps=[nucleus(mol,i,d['isotope'],classical,shells,compact=compact) for i,d in zip(sites,ids)]
    if environment is not None:
        check(spec['kind']=='NEO-HF','External embedding is validated only for molecular NEO-HF')
        shift,rep=environment(ps)
        core+=shift
        e0+=rep
    sites_epc=[_site_epc(functional,p['isotope']) for p in ps]
    repulsion={(i,j):pair(p,ps[j]['mol'],compact) for i,p in enumerate(x['mol'] for x in ps) for j in range(i+1,len(ps))}
    history=[]
    def densities(de,old,vp=None,fields=None):
        out=[]
        for i,p in enumerate(ps):
            f=p['h']-right(p['eri'],de)
            if vp is not None:
                f+=vp[i]
            for j,other in enumerate(ps):
                if i==j:continue
                if old is None:
                    with p['mol'].with_rinv_origin(other['origin']):
                        f+=p['mol'].intor_symmetric('int1e_rinv')
                elif i<j:f+=left(repulsion[i,j],old[j])
                else:f+=right(repulsion[j,i],old[j])
            if fields is not None:fields.append(f)
            _,u=eigh(f,p['s'],subset_by_index=[0,0])
            out.append(u@u.T)
        return out
    de=reference.make_rdm1()
    dp=densities(de,None)
    trace=[]
    if ks:
        from pyscf import dft
        mf=dft.RKS(mol,xc=spec.get('method','pbe0').lower())
        mf.grids.level=3
        grids=[_epc_grid(mol,p) for p in ps] if epc_active else []
        def evaluate_epc(de,dp):
            terms=[_epc17(grid,de,d,fn) for grid,d,fn in zip(grids,dp,sites_epc)]
            return sum(t[0] for t in terms),sum(t[1] for t in terms),[t[2] for t in terms],[t[3] for t in terms]
        if epc_active:
            _,ve,_,_=evaluate_epc(de,dp)
    else:
        mf=scf.RHF(mol)
    mf.conv_tol=1e-11
    mf.conv_tol_grad=1e-7
    mf.max_cycle=90
    mf.chkfile=None
    if accelerate and getattr(reference,'_aether_packed',None) is not None:
        mf.get_veff=reference._aether_packed
    elif accelerate and getattr(reference,'_eri',None) is not None:
        # The electron AO repulsion integrals do not depend on the nuclear wavefunctions.
        mf._eri=reference._eri
    mf.energy_nuc=lambda:float(e0)
    provisional=None
    pairs=mol.nao*(mol.nao+1)//2
    ready=getattr(reference,'_aether_packed',None)
    can_pack=(mf._eri is not None and mf._eri.shape==(pairs*(pairs+1)//2,)
              and mf._eri.dtype==np.float64 and mf._eri.nbytes<mf.max_memory*1.e6*.05)
    if (ordinary and hasattr(mf,'check_linear_dependency') and spec.get('maxCycle',80)>=24
            and (ready is not None or can_pack)
            and os.environ.get('AETHER_JOINT_NEO','').lower() not in ('0','off','false')):
        try:
            limit=min(34,spec.get('maxCycle',80)-2)
            # Only the electronic projector can cross the isotope boundary.
            # Keep the original seed for a cold restart if the proposal fails.
            trial=de if _pair is None else _pair.get('lastElectronic',de)
            start_dp=dp if trial is de else densities(trial,None)
            if ready is not None:
                provisional=_joint_seed(mf,reference,core,e0,ps,repulsion,trial,start_dp,limit,packed=ready)
            elif _pair is None:
                provisional=_joint_seed(mf,reference,core,e0,ps,repulsion,trial,start_dp,limit)
            else:
                if 'operator' not in _pair:
                    _pair['operator']=_pack_rhf(mf._eri.copy(),mol.nao)
                provisional=_joint_seed(mf,reference,core,e0,ps,repulsion,trial,start_dp,limit,
                                        packed=_pair['operator'])
            if provisional is not None:
                provisional[2]['isotopeSeed']=trial is not de
        except (np.linalg.LinAlgError,FloatingPointError):
            provisional=None
        if provisional is not None:
            de,dp,first=provisional
            trace.append(first)
    if semi:
        if __package__:
            from .neo_dft_fast import predict
        else:
            import runpy
            from pathlib import Path
            predict=runpy.run_path(str(Path(__file__).with_name('neo_dft_fast.py')))['predict']
        try:
            provisional=predict(mf,reference,core,e0,ps,repulsion,grids,sites_epc,de,dp,
                                min(spec.get('maxCycle',80)-1,32),left=left,
                                nuclear_fields=_nuclear_fields,epc_functional=_epc17_functional)
        except (np.linalg.LinAlgError,FloatingPointError):
            provisional=None
        if provisional is not None:
            de,dp,first=provisional
            _,ve,vp,_=evaluate_epc(de,dp)
            dp_test=densities(de,dp,vp)
            first['nuclearResidual']=float(max(np.linalg.norm(p['s']@(a-b)@p['s'])
                                               for p,a,b in zip(ps,dp_test,dp)))
            if not first['nuclearResidual']<1e-8:
                return mean_field(mol,reference,spec,state,_joint=False)
            trace.append(first)
            mf._eri=reference._eri
    for step in range(spec.get('maxCycle',80)):
        h=core-sum(left(p['eri'],d) for p,d in zip(ps,dp))
        if epc_active:
            h+=ve
        mf.get_hcore=lambda *args: h
        try:
            mf.kernel(dm0=de)
        except (np.linalg.LinAlgError,FloatingPointError):
            if provisional is None:raise
            return mean_field(mol,reference,spec,state,_joint=False)
        if provisional is not None and not mf.converged:
            return mean_field(mol,reference,spec,state,_joint=False)
        check(mf.converged, 'Electronic SCF failed inside NEO. No unconverged energy was accepted.')
        de=mf.make_rdm1()
        epc=lagged=epc_residual=0.
        vp=None
        if epc_active:
            epc,next_ve,vp,integrals=evaluate_epc(de,dp)
            check(all(abs(x-1)<1e-7 for x in integrals), 'Proton grid normalization failed')
            lagged=float(np.sum(ve*de))
        trial_fields=[]
        next_dp=densities(de,dp,vp,trial_fields)
        enuc=sum(np.sum(p['h']*d) for p,d in zip(ps,dp))
        enn=sum(np.sum(left(v,dp[j])*dp[i]) for (i,j),v in repulsion.items())
        energy=float(mf.e_tot+enuc+enn+epc-lagged)
        residual=max(np.linalg.norm(p['s']@(a-b)@p['s']) for p,a,b in zip(ps,next_dp,dp))
        trace.append(dict(iteration=len(trace)+1,energyHa=energy,nuclearResidual=float(residual)))
        if compact:
            trace[-1]['packedMixed']=True
        if provisional is not None:
            final_f=h+mf.get_veff(mol,de)
            grad=float(np.linalg.norm(mf.get_grad(mf.mo_coeff,mf.mo_occ,final_f)))
            delta=float(np.max(np.abs(provisional[0]-de)))
            if epc_active:
                epc_residual=float(np.linalg.norm(next_ve-ve))
                trace[-1].update(epcPotentialResidual=epc_residual,epcHa=epc)
            if not (abs(energy-trace[-2]['energyHa'])<1e-11 and residual<1e-8
                    and grad<1e-8 and delta<1e-8 and epc_residual<1e-9):
                return mean_field(mol,reference,spec,state,_joint=False)
            trace[-1].update(stage='full-verification',electronicGradient=grad,deltaDensity=delta)
            if _pair is not None:
                _pair['lastElectronic']=de.copy()
            break
        if epc_active:
            epc_residual=float(np.linalg.norm(next_ve-ve))
            trace[-1].update(epcPotentialResidual=epc_residual,epcHa=epc)
        if step and abs(energy-trace[-2]['energyHa'])<1e-9 and residual<1e-7 and epc_residual<1e-8:
            break
        if epc_active:
            fields = _nuclear_fields(ps,repulsion,de,dp)
            dp=[_minimize_proton(g,de,p,d,f,fn) for g,p,d,f,fn in zip(grids,ps,dp,fields,sites_epc)]
            _,ve,_,_=evaluate_epc(de,dp)
        elif accelerate:
            dp,trace[-1]['nuclearUpdate']=_accelerate_nuclei(ps,dp,next_dp,trial_fields,history)
        else:
            dp=[.8*a+.2*b for a,b in zip(next_dp,dp)]
    else:raise ValueError('Coupled NEO densities did not converge. Increase maxCycle or check geometry.')
    ep=-sum(np.sum(left(p['eri'],d)*de) for p,d in zip(ps,dp))
    comp=dict(classicalHa=float(e0),electronicHa=float(mf.e_tot-e0-ep-lagged),electronNuclearHa=float(ep),
              nuclearOneBodyHa=float(enuc),quantumRepulsionHa=float(enn))
    if ks:
        comp['epcHa']=epc
    check(abs(sum(comp.values())-energy)<1e-8,'Inconsistent energy decomposition')
    out=dict(method='NEO-HF',energyHa=energy,nuclearBasis=spec.get('nuclearBasis','PB4-D'),converged=True,trace=trace,
             clampedEnergyHa=float(reference.e_tot),components=comp,nuclei=[observables(p,d) for p,d in zip(ps,dp)],
             warnings=['Finite fixed-center basis. The clamped-to-quantum energy change is not an isotope shift or a reaction energy.',
                       'Mean-field electron–nucleus coupling omits dynamical correlation.'])
    if len(ps)>1:out['warnings'].append('Nuclei form a distinguishable Hartree product. No internuclear exchange or correlation.')
    if ks:
        out.update(method=spec['kind'],electronicXC=mf.xc,epFunctional=functional)
        if spec.get('neoDftSolver')=='semi':
            out['neoDftSolver']='semi-verified' if provisional is not None else 'standard-fallback'
        if epc_active:
            out['epGrid']=dict(radial=64,angular=302,radiusBohr=5,
                               normalization=integrals[0] if len(ps)==1 else integrals)
            out['warnings'][1]='Approximate '+functional+' correlation. Check functional and basis dependence.'
            if len(ps)>1:
                out['warnings'].append('Site-additive EPC uses a separate functional for each proton. Avoid overlapping nuclear densities.')
        else:
            out['warnings'][1]='Electronic XC and Coulomb electron–nucleus coupling only. No EPC functional.'
        if spec['kind']=='NEO-TDDFT':
            nuclear=_nuclear_orbitals(ps,repulsion,de,dp,vp)
            states,stats=_response(mf,ps,grids,nuclear,repulsion,spec['roots'],energy,functional,spec.get('responseSolver','auto'))
            out.update(states=states,residualHa=max(x['residualHa'] for x in states),**stats)
            out['warnings'].append('Adiabatic singlet response. Low roots can be predominantly nuclear. The protonMetric field sums signed H/D response weights.')
        if functional=='mass-epc17-2':
            out['epcMassScales']=[factor for _,factor in sites_epc]
            out['warnings'].append('Experimental inverse-square-root mass prefactor. Not validated for isotope shifts or absolute accuracy.')
    if state is not None:
        state.update(mf=mf,ps=ps,de=de,dp=dp,repulsion=repulsion,grids=grids if epc_active else [])
    if spec['kind'] in ('NEO-FCI','NEO-CASCI'):
        out=ci(mol,mf,core,ps,repulsion,e0,out,spec)
    if spec['kind']=='NEO-CASSCF':
        out=_casscf(mol,mf,core,ps[0],e0,out,spec)
    if spec['kind'] in ('NEO-MP2','NEO-CCSD','NEO-CCSD(T)'):
        out=_correlated(mf,ps,repulsion,dp,out,spec)
    return out


def _nuclear_fields(ps,repulsion,de,dp):
    focks = [p['h']-right(p['eri'],de) for p in ps]
    for (i,j),v in repulsion.items():
        focks[i]+=left(v,dp[j])
        focks[j]+=right(v,dp[i])
    return focks


def _nuclear_orbitals(ps,repulsion,de,dp,extra=None):
    """Canonical orbitals in the stationary fields of the remaining species."""
    focks = _nuclear_fields(ps,repulsion,de,dp)
    if extra is not None:
        for f,v in zip(focks,extra):
            f+=v
    return [eigh(f,p['s']) for f,p in zip(focks,ps)]


def _second_order(mf,ps,repulsion,nuclear):
    """Canonical MP2 using spin sums for closed-shell electrons and labelled nuclei."""
    k = mf.mol.nelectron//2
    o,v = mf.mo_coeff[:,:k],mf.mo_coeff[:,k:]
    gaps = mf.mo_energy[None,k:]-mf.mo_energy[:k,None]
    pn = [e[1:]-e[0] for e,u in nuclear]
    minimum = float(min([np.min(gaps)]+[np.min(g) for g in pn]))
    check(minimum>1e-6,'NEO correlation requires positive orbital gaps above 1e-6 Ha')
    ints = ao2mo.general(mf.mol,(o,v,o,v),compact=False).reshape(gaps.shape*2)
    ee = 0.
    for i,block in enumerate(ints):
        denom = gaps[i,:,None,None]+gaps
        ee -= float(np.sum(block*(2*block-block.transpose(2,1,0))/denom))
    en,nn = [],[]
    for i,(p,(_,u)) in enumerate(zip(ps,nuclear)):
        mixed = np.einsum('ijxy,ik,jl,x,ya->kla',p['eri'],o,v,u[:,0],u[:,1:],optimize=True)
        corr = -2*np.sum(mixed**2/(gaps[:,:,None]+pn[i]))
        en.append(dict(atom=p['atom'],energyHa=float(corr)))
    for (i,j),eri in repulsion.items():
        u,w = nuclear[i][1],nuclear[j][1]
        mixed = np.einsum('ijxy,i,ja,x,yb->ab',eri,u[:,0],u[:,1:],w[:,0],w[:,1:],optimize=True)
        corr = -np.sum(mixed**2/(pn[i][:,None]+pn[j]))
        nn.append(dict(atoms=[ps[i]['atom'],ps[j]['atom']],energyHa=float(corr)))
    comp = dict(electronElectronHa=ee,electronNuclearHa=sum(x['energyHa'] for x in en),
                nuclearNuclearHa=sum(x['energyHa'] for x in nn))
    total = sum(comp.values())
    check(math.isfinite(total) and total<=1e-10,'Invalid second-order correlation energy')
    return dict(correlationHa=total,terms=comp,electronNuclear=en,nuclearNuclear=nn,minGapHa=minimum)


def _coupled_cluster(mf,ps,repulsion,nuclear,hf,mp2,spec):
    """GCCSD on disjoint particle species with conserved populations and all pairs."""
    from pyscf.cc import gccsd
    k = mf.mol.nelectron//2
    sizes = [mf.mo_coeff.shape[1]]*2+[len(e) for e,u in nuclear]
    occupied = [k,k]+[1]*len(nuclear)
    labels = np.repeat(np.arange(len(sizes)),sizes)
    occ = np.concatenate([np.arange(m)<r for r,m in zip(occupied,sizes)])
    perm = np.r_[np.where(occ)[0],np.where(~occ)[0]]
    indices = np.split(np.argsort(perm),np.cumsum(sizes)[:-1])
    total,nocc = sum(sizes),sum(occupied)
    # Gauge shifts cancel for every allowed excitation. They avoid spurious zero
    # denominators in sectors with a different number of electrons or nuclei.
    energies = [mf.mo_energy]*2+[e for e,u in nuclear]
    shifted = np.concatenate([e-e[r-1] for e,r in zip(energies,occupied)])[perm]
    coulomb = np.zeros((total,)*4)
    def fill(i,j,a):
        ix,iy = indices[i],indices[j]
        coulomb[np.ix_(ix,ix,iy,iy)] = a
        if i!=j:
            coulomb[np.ix_(iy,iy,ix,ix)] = a.transpose(2,3,0,1)
    vee = ao2mo.kernel(mf.mol,mf.mo_coeff,compact=False).reshape((sizes[0],)*4)
    fill(0,0,vee)
    fill(0,1,vee)
    fill(1,1,vee)
    for i,(p,(_,u)) in enumerate(zip(ps,nuclear)):
        v = -_pair_mo(p['eri'],mf.mo_coeff,u)
        fill(0,i+2,v)
        fill(1,i+2,v)
    for (i,j),v in repulsion.items():
        fill(i+2,j+2,_pair_mo(v,nuclear[i][1],nuclear[j][1]))
    eri = coulomb.transpose(0,2,1,3)-coulomb.transpose(0,2,3,1)
    del coulomb
    eris = gccsd._PhysicistsERIs(mf.mol)
    eris.mo_energy,eris.fock,eris.nocc = shifted,np.diag(shifted),nocc
    eris.mo_coeff = np.eye(total)
    cuts = dict(o=slice(nocc),v=slice(nocc,None))
    for key in ('oooo','ooov','oovv','ovvo','ovov','ovvv','vvvv'):
        setattr(eris,key,np.ascontiguousarray(eri[tuple(cuts[c] for c in key)]))
    del eri
    # Use the spin-orbital solver directly. Never build electronic GHF integrals
    # from the composite orbital index space.
    cc = gccsd.GCCSD(mf,mo_coeff=eris.mo_coeff,mo_occ=occ[perm].astype(float))
    cc.nmo,cc.nocc = total,nocc
    cc.get_e_hf = lambda: hf['energyHa']
    cc.conv_tol,cc.conv_tol_normt,cc.max_cycle = 1e-10,1e-8,spec.get('maxCycle',80)
    cc.verbose = 0
    initial,t1,t2 = cc.init_amps(eris)
    check(abs(initial-mp2['correlationHa'])<1e-9,'Composite and direct NEO-MP2 disagree')
    corr,t1,t2 = cc.kernel(t1,t2,eris=eris)
    check(cc.converged and np.isfinite(corr),'NEO-CCSD amplitude equations did not converge')
    # Reject any amplitude that changes a species count.
    code = 4**labels[perm]
    oi,va = code[:nocc],code[nocc:]
    delta = oi[:,None]-va[None,:]
    forbidden = (delta[:,None,:,None]+delta[None,:,None,:])!=0
    leakage = max(np.linalg.norm(t1[delta!=0]),np.linalg.norm(t2[forbidden]))
    check(leakage<1e-9, 'NEO-CCSD particle-number conservation failed')
    triples = float(cc.ccsd_t(eris=eris)) if spec['kind']=='NEO-CCSD(T)' else 0.
    check(np.isfinite(triples),'Invalid perturbative triples correction')
    return dict(ccsdCorrelationHa=float(corr),triplesHa=triples,correlationHa=float(corr+triples),
                mixedSpinOrbitals=total,forbiddenAmplitudeNorm=float(leakage),
                doublesNorm=float(np.linalg.norm(t2)),singlesNorm=float(np.linalg.norm(t1)))


def _cc_sizes(mol,p,spec):
    limits=spec.get('ccVirtuals',{})
    k=mol.nelectron//2
    return min(mol.nao,k+limits.get('electronic',mol.nao)),min(p,1+limits.get('nuclear',p))


def _correlated(mf,ps,repulsion,dp,hf,spec):
    nuclear = _nuclear_orbitals(ps,repulsion,mf.make_rdm1(),dp)
    mp2 = _second_order(mf,ps,repulsion,nuclear)
    kind = spec['kind']
    data = dict(correlationHa=mp2['correlationHa'])
    if kind!='NEO-MP2':
        from copy import copy
        n,p=_cc_sizes(mf.mol,len(nuclear[0][0]),spec)
        truncated=n<mf.mol.nao or p<len(nuclear[0][0])
        full=mp2
        if truncated:
            mf=copy(mf)
            mf.mo_coeff=mf.mo_coeff[:,:n]
            mf.mo_energy=mf.mo_energy[:n]
            mf.mo_occ=mf.mo_occ[:n]
            nuclear=[(e[:p],u[:,:p]) for e,u in nuclear]
            mp2=_second_order(mf,ps,repulsion,nuclear)
        data=_coupled_cluster(mf,ps,repulsion,nuclear,hf,mp2,spec)
        data.update(truncatedVirtuals=truncated,retainedVirtuals=dict(electronic=n-mf.mol.nelectron//2,nuclear=p-1),
                    fullSpaceMP2=full,discardedMP2Ha=full['correlationHa']-mp2['correlationHa'])
    warnings = ['Energies include multicomponent correlation. Nuclear densities and profiles are NEO-HF reference quantities.',
                'Nuclei are distinguishable. Check the electronic and nuclear bases and the quality of the single reference.']
    if data.get('truncatedVirtuals'):
        warnings.append('Truncated canonical virtual space. Compare larger caps. The omitted MP2 energy is a diagnostic only.')
    if mp2['minGapHa']<.01:
        warnings.append('Small reference orbital gap. Perturbative corrections can be unreliable.')
    return dict(method=kind,energyHa=hf['energyHa']+data['correlationHa'],reference=hf,
                converged=True,clampedEnergyHa=hf['clampedEnergyHa'],nuclearBasis=spec.get('nuclearBasis','PB4-D'),
                densityMethod='NEO-HF',nuclei=hf['nuclei'],mp2=mp2,warnings=warnings,**data)


def _cas_problem(h,vee,ep,hp,ncore,nactive,nelec):
    """Ground-state CAS in a full nuclear space with analytic orbital derivatives."""
    from scipy.linalg import expm,expm_frechet
    n = len(h)
    k = nelec//2
    kinds = np.repeat([0,1,2],[ncore,nactive,n-ncore-nactive])
    i,j = np.where(np.triu(kinds[:,None]!=kinds[None,:],1))
    active = slice(ncore,ncore+nactive)
    inactive = np.arange(ncore)
    t,q = _singlets(nactive,k)
    d = math.isqrt(q.shape[0])
    # Project spin-summed excitation operators, preserving exact singlet symmetry.
    q0 = q.toarray().reshape(d,d,-1)
    exc = 2*np.einsum('ija,pqik,kjb->pqab',q0,t,q0,optimize=True)
    def evaluate(x,info=None):
        skew = np.zeros((n,n))
        skew[i,j],skew[j,i] = x,-x
        r = expm(skew)
        one = r.T@h@r
        two = _pair_mo(vee,r,r)
        cross = np.einsum('pqab,pi,qj->ijab',ep,r,r,optimize=True)
        # Inactive orbitals stay doubly occupied but rotate against both other spaces.
        core_occ = np.zeros((n,n))
        core_occ[inactive,inactive] = 2
        effective = one+np.einsum('pqrs,rs->pq',two,core_occ)-.5*np.einsum('prqs,rs->pq',two,core_occ)
        constant = .5*np.sum(core_occ*(one+effective))
        hn = hp-np.einsum('pqab,pq->ab',cross,core_occ)
        he,operators,projector = _electronic(effective[active,active],two[active,active,active,active],k)
        size=len(he)*len(hn)
        if size>320:
            apply,diag=_product_operator(he,operators,projector,hn,[cross[active,active]])
            e,v,stats=_lowest(apply,diag,1,64)
        else:
            matrix = np.kron(he,np.eye(len(hn)))+np.kron(np.eye(len(he)),hn)
            matrix -= np.einsum('pqij,pqab->iajb',exc,cross[active,active],optimize=True).reshape(matrix.shape)
            e,v = eigh(matrix,subset_by_index=[0,0])
            apply=matrix.__matmul__
            stats=dict(solver='dense')
        g = v[:,0].reshape(len(he),len(hn))
        energy = float(e[0]+constant)
        reduced = g@g.T
        nuclear = g.T@g
        dm = core_occ.copy()
        dm[active,active] = np.einsum('pqij,ij->pq',exc,reduced)
        # <E_pq E_rs> - delta_qr <E_ps> gives the two-particle density.
        gamma = np.einsum('pqij,rsjk,ik->pqrs',exc,exc,reduced,optimize=True)
        gamma -= np.einsum('qr,ps->pqrs',np.eye(nactive),dm[active,active])
        two_dm = .5*np.einsum('pq,rs->pqrs',dm,dm)-.25*np.einsum('ps,rq->pqrs',dm,dm)
        two_dm[active,active,active,active] = .5*gamma
        two_dm = .5*(two_dm+two_dm.swapaxes(0,1))
        two_dm = .5*(two_dm+two_dm.swapaxes(2,3))
        mixed = np.einsum('pq,ab->pqab',core_occ,nuclear)
        mixed[active,active] = np.einsum('pqij,ia,jb->pqab',exc,g,g,optimize=True)
        mixed = .5*(mixed+mixed.swapaxes(0,1))
        check(abs(energy-np.sum(one*dm)-np.sum(two*two_dm)+np.sum(cross*mixed)-np.sum(hp*nuclear))<1e-8,
              'Active-space RDM energy mismatch')
        grad = 2*one@dm + 4*np.einsum('pjkl,ijkl->pi',two,two_dm)-2*np.einsum('pjab,ijab->pi',cross,mixed)
        grad = expm_frechet(skew.T,r@grad,compute_expm=False)
        if info is not None:
            info.update(nuclear=nuclear,residualHa=float(np.linalg.norm(apply(v[:,0])-e[0]*v[:,0])),
                        ciSolver=stats['solver'],ciDimension=size,
                        occupations=np.linalg.eigvalsh(dm[active,active])[::-1].tolist())
        return energy,grad[i,j]-grad[j,i]
    return evaluate,len(i)


def _casscf(mol,mf,core,p,e0,hf,spec):
    from scipy.optimize import minimize
    ne = spec.get('activeElectrons',2)
    na = spec.get('activeOrbitals',2)
    ncore = (mol.nelectron-ne)//2
    c = mf.mo_coeff
    _,u = eigh(p['h']-right(p['eri'],mf.make_rdm1()),p['s'])
    electronic = ao2mo.kernel(mol,c,compact=False).reshape((mol.nao,)*4)
    objective,nvar = _cas_problem(c.T@core@c,electronic,_pair_mo(p['eri'],c,u),u.T@p['h']@u,ncore,na,ne)
    x = np.zeros(nvar)
    initial,_ = objective(x)
    cycles=0
    if nvar:
        options=dict(gtol=1e-7,maxiter=spec.get('maxCycle',80))
        if mol.nao>14:
            # Approximate orbital curvature. Weakly occupied active virtuals
            # rotate much more freely than doubly occupied core orbitals.
            kinds=np.repeat([0,1,2],[ncore,na,mol.nao-ncore-na])
            i,j=np.where(np.triu(kinds[:,None]!=kinds[None,:],1))
            gaps=np.clip(abs(mf.mo_energy[i]-mf.mo_energy[j]),.05,100)
            hdiag=np.maximum(4*gaps*np.where(i>=mol.nelectron//2,.01,1.),.01)
            options['hess_inv0']=np.diag(1/hdiag)
        result = minimize(objective,x,jac=True,method='BFGS',options=options)
        x,cycles = result.x,int(result.nit)
    info = {}
    energy,grad = objective(x,info)
    norm = float(np.linalg.norm(grad))
    check(norm<1e-6 and info['residualHa']<1e-8, 'NEO-CASSCF orbital or CI residual too large')
    check(energy<=initial+1e-9 and initial+e0<=hf['energyHa']+1e-8,'NEO-CASSCF variational check failed')
    obs = observables(p,u@info['nuclear']@u.T)
    check(abs(obs['normalization']-1)<1e-8,'NEO-CASSCF nuclear normalization failed')
    return dict(method='NEO-CASSCF',energyHa=float(energy+e0),clampedEnergyHa=hf['clampedEnergyHa'],
                correlationHa=float(energy+e0-hf['energyHa']),initialCIHa=float(initial+e0),
                activeElectrons=ne,activeOrbitals=na,activeNaturalOccupations=info['occupations'],
                inactiveOrbitals=ncore,orbitalRotations=nvar,ciSolver=info['ciSolver'],ciDimension=info['ciDimension'],orbitalGradientNorm=norm,iterations=cycles,
                residualHa=info['residualHa'],converged=True,nuclearBasis=spec.get('nuclearBasis','PB4-D'),reference=hf,nuclei=[obs],
                warnings=['Ground-state active-space solution with the full chosen nuclear basis. Check local stationarity and active-space dependence.'])


def _sizes(n, electrons, count, roots, memory,p=23,*,active=False):
    """Preflight memory in bytes before any CI allocation. Excludes interpreter and library overhead."""
    k = electrons // 2
    check(electrons == 2*k and 0 < k < n, 'NEO-FCI needs a closed-shell singlet with virtual orbitals')
    check(count in (1, 2), 'NEO-FCI supports one or two distinguishable quantum H/D nuclei')
    d = math.comb(n, k)
    # Dimension of the S=0 sector = dim(Ms=0) - dim(Ms=1).
    singlets = d*d - math.comb(n, k+1)*math.comb(n, k-1)
    size = singlets * p**count
    check(0 < roots < size, 'Invalid NEO-FCI root count')
    slots = min(size, 64+5*(roots+1))
    words = (8*d**4 + 3*(n*d)**2 + 5*n**4 + 8*p**(2*count)
             + 5*count*(p*max(d,n))**2 + (2*slots+14*(roots+4)+32)*size)
    if size <= 320:
        words += 6*size**2
    estimate = (words*8+1024**2-1)//1024**2
    check(estimate <= .8*memory, f'NEO-FCI estimates {estimate} MiB of array space. '
          f'Allow at least {(estimate*5+3)//4} MiB or reduce basis, roots or quantum nuclei.')
    return dict(determinantsPerSpin=d, electronicSinglets=singlets, determinantProducts=size,
                estimatedArrayMiB=estimate, maxSubspace=slots)


def _singlets(n, k):
    """Exact S=0 transformation in the Ms=0 determinant basis, resolved by orbital occupancy."""
    from pyscf.fci import cistring
    from scipy.sparse import csr_matrix
    d = math.comb(n, k)
    t = np.zeros((n,n,d,d))
    for col, links in enumerate(cistring.gen_linkstr_index(range(n),k)):
        for i,j,row,sign in links:
            t[i,j,row,col] = sign
    # In Ms=0, S² = k I - sum_ij T_ij(alpha) T_ji(beta) for T_ij = a†_i a_j.
    # S² only couples determinants with identical spin-summed occupations.
    occ = t[np.arange(n),np.arange(n)].diagonal(axis1=1,axis2=2).T.astype(np.int8)
    groups = {}
    for i in range(d):
        for j in range(d):
            groups.setdefault((occ[i]+occ[j]).tobytes(), []).append(i*d+j)
    rows, cols, data, offset = [], [], [], 0
    for group in groups.values():
        ia,ib = np.divmod(group,d)
        # Block dimensions are usually 1 or 2. Avoid constructing the full spin operator.
        if len(group)==1:
            block = np.ones((1,1))
        else:
            ta = t[:,:,ia[:,None],ia]
            tb = t[:,:,ib[:,None],ib]
            s2 = k*np.eye(len(group)) - np.einsum('pqij,qpij->ij',ta,tb)
            spin,u = eigh(s2)
            block = u[:,np.abs(spin)<1e-9]
            check(np.linalg.norm(s2@block)<1e-9, 'Singlet projection lost spin symmetry')
        row,col = np.nonzero(abs(block)>1e-14)
        rows.extend(np.asarray(group)[row])
        cols.extend(col+offset)
        data.extend(block[row,col])
        offset += block.shape[1]
    check(offset==d*d-math.comb(n,k-1)*math.comb(n,k+1), 'Incomplete singlet projection')
    return t, csr_matrix((data,(rows,cols)),shape=(d*d,offset))


def _electronic(h, eri, k):
    """All spatial orbitals, no frozen core. Return the spin-adapted one-species block."""
    n = len(h)
    t, q = _singlets(n,k)
    d = t.shape[2]
    a = t.reshape(n*n,d*d)
    if k==1:
        one = h
        ab = eri
    else:
        # Equal-spin normal ordering subtracts the contraction delta_jk T_il.
        w = eri.reshape(n*n,n*n)@a
        one = ((h-.5*np.einsum('ijjl->il',eri)).ravel()@a).reshape(d,d)
        one += .5*np.einsum('pqik,pqkj->ij', t, w.reshape(t.shape))
        ab = (a.T@w).reshape((d,)*4)
    full = ab.transpose(0,2,1,3).reshape(d*d,d*d).copy()
    full += np.kron(one,np.eye(d))
    full += np.kron(np.eye(d),one)
    he = q.T @ (full @ q)
    check(np.max(abs(he-he.T)) < 1e-9,'Asymmetric electronic block')
    return he, a, q


def _pair_mo(v, a, b):
    return np.einsum('ijxy,ik,jl,xa,yb->klab',v,a,a,b,b,optimize=True)


def _product_operator(he, t, q, hp, ep):
    """H psi with only species and pair blocks stored. No full product Hamiltonian."""
    d = math.isqrt(q.shape[0])
    ne = len(he)
    dim = [h.shape[-1] for h in ep]
    m = math.prod(dim)
    diag = he.diagonal()[:,None]+hp.diagonal()
    blocks = []
    for i, (r, eri) in enumerate(zip(dim,ep)):
        block = -(t.T@eri.reshape(len(t),r*r)).reshape(d,d,r,r)
        block = block.transpose(0,2,1,3).reshape(d*r,d*r)
        blocks.append(block)
        # The CSFs have definite spatial occupations. An orbital change has zero diagonal.
        v = block.diagonal().reshape(d,r)
        cross = q.power(2).T @ (v[:,None,:]+v[None,:,:]).reshape(d*d,r)
        diag.reshape(ne,*dim)[:] += cross.reshape(ne,*[r if j==i else 1 for j in range(len(dim))])

    def apply(x):
        x = x.reshape(ne,m)
        out = he@x + x@hp.T
        det = (q@x).reshape(d,d,*dim)
        for i, block in enumerate(blocks):
            # The beta term is the transpose of the alpha action on a singlet.
            y = det.swapaxes(1,i+2)
            z = (block@y.reshape(len(block),-1)).reshape(y.shape).swapaxes(1,i+2)
            out += q.T @ (z+z.swapaxes(0,1)).reshape(d*d,m)
        return out.ravel()
    return apply,diag.ravel()


def _lowest(apply, diag, count, slots, dense=False):
    """Block Davidson with diagonal preconditioning, thick restarts and extra search roots."""
    n = len(diag)
    if dense:
        eye = np.eye(n)
        h = np.column_stack([apply(v) for v in eye])
        check(np.max(abs(h-h.T))<1e-8, 'Non-Hermitian multicomponent Hamiltonian')
        e,v = eigh(h,subset_by_index=[0,count-1])
        return e,v,dict(solver='dense',iterations=1,matvecs=n)
    # Extra Ritz pairs and reproducible perturbations allow searches in symmetry-related sectors.
    rng = np.random.default_rng(2718)
    block = min(n, count+4)
    seeds = rng.standard_normal((n,block)) * (1e-4/math.sqrt(n))
    seeds[np.argsort(diag)[:block],np.arange(block)] += 1
    x = np.empty((slots,n))
    hx = np.empty_like(x)
    m = calls = 0
    for step in range(1,151):
        if m+seeds.shape[1]>slots:
            x[:block] = vectors.T
            hx[:block] = images.T
            m = block
        for _ in range(2):
            seeds -= x[:m].T@(x[:m]@seeds)
        # An eigenspace of the Gram matrix removes linearly dependent corrections.
        ss,u = eigh(seeds.T@seeds)
        keep = ss>max(1e-27,1e-14*ss[-1])
        check(keep.any(), 'NEO-FCI subspace stagnated. No energy accepted.')
        new = seeds@(u[:,keep]/np.sqrt(ss[keep]))
        # QR corrects roundoff after the Gram factorization.
        new -= x[:m].T@(x[:m]@new)
        new = np.linalg.qr(new,mode='reduced')[0]
        for vec in new.T:
            x[m] = vec
            hx[m] = apply(vec)
            m += 1
            calls += 1
        small = x[:m]@hx[:m].T
        check(np.max(abs(small-small.T))<1e-8,'Non-Hermitian multicomponent projection')
        e,coeff = eigh(small,subset_by_index=(0,block-1))
        vectors = x[:m].T@coeff
        images = hx[:m].T@coeff
        residual = images-vectors*e
        norms = np.linalg.norm(residual,axis=0)
        if max(norms[:count])<3e-10:
            return e[:count],vectors[:,:count],dict(solver='block-Davidson',iterations=step,matvecs=calls)
        active = norms>1e-10
        gap = diag[:,None]-e[active]
        seeds = residual[:,active]/np.maximum(abs(gap),1e-4)
    raise ValueError('NEO-FCI residual did not converge in 150 blocks. No energy accepted.')


def ci(mol,mf,core,ps,repulsion,e0,hf,spec):
    active = spec['kind']=='NEO-CASCI'
    ne = spec.get('activeElectrons',2) if active else mol.nelectron
    n = spec.get('activeOrbitals',2) if active else mol.nao
    nc = (mol.nelectron-ne)//2
    c = mf.mo_coeff[:,nc:nc+n]
    roots = spec['roots']
    sizes = _sizes(n,ne,len(ps),roots,spec.get('memoryMB',512),ps[0]['mol'].nao,active=active)
    k = ne//2
    # Inactive electrons contribute electron-electron Coulomb and exchange,
    # a constant core energy, and a separate attraction for EACH quantum nucleus.
    frozen = mf.mo_coeff[:,:nc]
    dfrozen = 2*frozen@frozen.T
    if nc:
        j,exchange = mf.get_jk(mol,dfrozen)
        eff = core+j-.5*exchange
        e0 += .5*np.sum(dfrozen*(core+eff))
    else:
        eff = core
    vee = ao2mo.kernel(mol,c,compact=False).reshape((n,)*4)
    he,t,q = _electronic(c.T@eff@c,vee,k)
    d = sizes['determinantsPerSpin']
    # Rotate every nuclear basis into its converged NEO-HF eigenvectors. Keep all orbitals.
    coeff, hp, ep = [], [], []
    for i,p in enumerate(ps):
        f = p['h']-right(p['eri'],mf.make_rdm1())
        if len(ps)==2:
            other = np.array(hf['nuclei'][1-i]['densityAO'])
            f += (left if i==0 else right)(repulsion[0,1],other)
        _,u = eigh(f,p['s'])
        coeff.append(u)
        hp.append(u.T@(p['h']-right(p['eri'],dfrozen) if nc else p['h'])@u)
        ep.append(_pair_mo(p['eri'],c,u))
    def nuclear_sum(ops):
        if len(ops)==1:
            return ops[0]
        return np.kron(ops[0],np.eye(len(ops[1])))+np.kron(np.eye(len(ops[0])),ops[1])
    hn = nuclear_sum(hp)
    if len(ps)==2:
        hn += _pair_mo(repulsion[0,1],*coeff).transpose(0,2,1,3).reshape(hn.shape)
    apply,diag = _product_operator(he,t,q,hn,ep)
    check(len(diag)==sizes['determinantProducts'],'NEO-FCI dimension mismatch')
    e,v,report = _lowest(apply,diag,roots+1,sizes['maxSubspace'],dense=len(diag)<=320)
    residuals = [float(np.linalg.norm(apply(x)-x*val)) for x,val in zip(v.T,e)]
    check(np.max(abs(v.T@v-np.eye(roots+1)))<1e-8,'FCI orthogonality check failed')
    check(max(residuals)<1e-8 and e[0]+e0<=hf['energyHa']+2e-8,'CI variational or residual check failed')
    g = v[:,0].reshape(len(he),len(hn))
    nuclei = []
    for i,(u,p) in enumerate(zip(coeff,ps)):
        a = np.moveaxis(g.reshape(len(he),*[len(b) for b in coeff]),i+1,0).reshape(len(u),-1)
        density = u@(a@a.T)@u.T
        obs = observables(p,density)
        check(abs(obs['normalization']-1)<1e-8,'Nuclear normalization check failed')
        populations = np.linalg.eigvalsh(a@a.T)[::-1]
        obs['naturalOccupations'] = np.maximum(populations,0).tolist()
        obs['purity'] = float(populations@populations)
        nuclei.append(obs)
    # Matrix elements of the total charge dipole. Clamped charges drop out by orthogonality.
    mu_p = [np.einsum('xij,ia,jb->xab',p['mol'].intor('int1e_r',comp=3),u,u,optimize=True)
            for p,u in zip(ps,coeff)]
    det = (q@g).reshape(d,-1)
    moments = []
    for axis,r in enumerate(mol.intor('int1e_r',comp=3)):
        a = -((c.T@r@c).ravel()@t).reshape(d,d)
        moment = 2*(q.T@(a@det).reshape(d*d,len(hn)))+g@nuclear_sum([b[axis] for b in mu_p])
        moments.append(moment.ravel()@v[:,1:])
    states = []
    for i,mu in enumerate(np.array(moments).T,1):
        delta = e[i]-e[0]
        states.append(dict(root=i,energyHa=float(e[i]+e0),excitationEV=float(delta*EV),
                           oscillatorStrength=float(2/3*delta*(mu@mu)),transitionDipoleAU=mu.tolist(),
                           residualHa=residuals[i]))
    warnings = ['Singlet CI within the selected finite bases. Low roots can be predominantly nuclear.',
                'Intensities use the total charge dipole in the length gauge.']
    if len(ps)==2:
        warnings.append('Nuclear positions are correlated. Nuclear labels remain distinguishable without exchange symmetry.')
    if report['solver']!='dense':
        warnings.append('Small residuals certify eigenpairs, not the absence of missed roots. Verify close states with more roots.')
    first = float(e[0]+e0)
    if active:
        # Spin-summed electronic one-body density from the singlet expansion.
        a = (q @ g).reshape(d,d,-1).reshape(d,-1)
        dm = 2*(t@(a@a.T).ravel()).reshape(n,n)
        occ = np.linalg.eigvalsh((dm+dm.T)*.5)[::-1]
        check(abs(occ.sum()-ne)<1e-8 and occ[-1]>-1e-8 and occ[0]<2+1e-8,'Invalid active natural occupations')
        sizes.update(activeElectrons=ne, activeOrbitals=n,inactiveOrbitals=nc,
                     activeIndices=list(range(nc+1,nc+n+1)),activeNaturalOccupations=occ.tolist())
        warnings.append('Fixed NEO-HF orbitals. Check sensitivity to the active space and the nuclear basis.')
    return dict(method=spec['kind'],energyHa=first,clampedEnergyHa=hf['clampedEnergyHa'],converged=True,
                residualHa=max(residuals),groundResidualHa=residuals[0],nuclearBasis=spec.get('nuclearBasis','PB4-D'),
                nuclei=nuclei,reference=hf,correlationHa=first-hf['energyHa'],electrons=mol.nelectron,
                states=states,warnings=warnings,**sizes,**report)


def calculate(mol,mf,spec,state=None):
    p=preflight(mol,spec,len(spec['nuclei']),spec.get('memoryMB',512))
    if spec['kind'] in ('NEO-DFT','NEO-TDDFT'):
        functional=spec.get('epc','epc17-2')
        check(len(spec['nuclei'])<=4 and (functional in ('none','mass-epc17-2') or all(d.get('isotope')=='H' for d in spec['nuclei'])),
              'Select up to 4 quantum H/D. Use epc=none for D.')
    if spec.get('optimizeNuclearBasis'):
        from scipy.optimize import minimize_scalar
        original=_basis(spec)
        memo={}
        def energy(scale):
            scale=float(scale)
            if scale not in memo:
                basis={key:[a*scale for a in exps] for key,exps in zip('spd',original)}
                memo[scale]=mean_field(mol,mf,dict(spec,nuclearBasis=basis))
            return memo[scale]['energyHa']
        values=[a for row in original for a in row]
        bounds=max(.6,.85/min(values)),min(1.6,120/max(values))
        check(bounds[1]-bounds[0]>.05,'Nuclear basis leaves no stable optimization range')
        baseline=energy(1.)
        opt=minimize_scalar(energy,bounds=bounds,method='bounded',options=dict(xatol=.005,maxiter=16))
        check(opt.success,'Nuclear basis scale search did not converge')
        best=min(memo,key=energy)
        result=memo[best]
        result.update(optimizedNuclearBasis=result['nuclearBasis'],basisScale=best,basisBaselineHa=baseline,
                      basisScan=[dict(scale=x,energyHa=energy(x)) for x in sorted(memo)])
        result['warnings'].append('Only a common exponent multiplier was varied. Keep the basis fixed for isotope comparisons.')
        return result
    return mean_field(mol,mf,spec,state=state)
