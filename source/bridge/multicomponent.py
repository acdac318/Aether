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
        # Only small, geometry-independent pair indices are shared.
        if n <= 40:
            return _PairProduct._small_layout(n)
        return _PairProduct._indices(n)

    @staticmethod
    @lru_cache(maxsize=8)
    def _small_layout(n):
        return _PairProduct._indices(n)

    @staticmethod
    def _indices(n):
        i,j=np.tril_indices(n)
        full=np.empty((n,n),dtype=np.intp)
        full[i,j]=full[j,i]=np.arange(len(i))
        layout=i,j,full,np.arange(n)*(np.arange(n)+3)//2
        for idx in layout:
            idx.flags.writeable=False
        return layout

    @staticmethod
    def _transitions(layout,occupied,virtual):
        """Columns (occupied, virtual), rows unordered AO pairs."""
        i,j,_,diag=layout
        products=occupied[i,:,None]*virtual[j,None,:]+occupied[j,:,None]*virtual[i,None,:]
        products[diag]*=.5
        return products.reshape(len(i),-1)

    def transitions(self,occ_a,vir_a,occ_b,vir_b):
        """Exact transition integrals without restoring either AO pair."""
        a=self._transitions(self.x,occ_a,vir_a)
        b=self._transitions(self.y,occ_b,vir_b)
        return a.T@(self.operator@b)

    @staticmethod
    def _pack(src,d):
        i,j,_,diag=src
        packed=d[i,j]+d[j,i]
        packed[diag]*=.5
        return packed

    def apply(self,d,transpose):
        src,dst=(self.x,self.y) if transpose else (self.y,self.x)
        packed=self._pack(src,d)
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


def _scan_mixed(mol,ids,isotopes,fixed,templates,*,_borrow=False):
    """Private to an ordered energy scan, with all moving atoms at the end."""
    if (templates is None or not 0<fixed<mol.natm or not any(i<fixed for i in ids)
            or len(isotopes)>2 or type(mol) is not gto.Mole or mol.cart or mol.omega
            or mol.has_ecp() or mol._pseudo or mol.nao<6
            or os.environ.get('AETHER_NEO_SCAN_MIXED','').lower() in ('0','off','false')):
        return None
    shell,_,nf,_=map(int,mol.aoslice_by_atom()[fixed])
    n=mol.nao
    if (not .70*n<=nf<n or np.any(mol._bas[:shell,gto.ATOM_OF]>=fixed)
            or np.any(mol._bas[shell:,gto.ATOM_OF]<fixed)):
        return None
    # PB4-D has 23 spherical functions. Account for every saved prefix and
    # the largest moving-row scratch block together, per worker.
    prefix=nf*(nf+1)//2
    # Keep as many complete fixed AO prefixes as fit. Include the largest
    # moving-row scratch and every fixed one-body matrix in the same 2%.
    labels=[(i,symbol) for i in ids if i<fixed for symbol in isotopes]
    reserved=276*n*(n-nf)+23**2*len(labels)
    capacity=(int(.02*mol.max_memory*1.e6)//8-reserved)//(276*prefix)
    if capacity<1:
        for name in ('mixed_signature','mixed_blocks','fixed_one_body','mixed_borrow'):
            templates.pop(name,None)
        return None
    # Paired energy-only solves consume H and D serially. Give a balanced
    # subset of sites permanent s4 workspaces and refill every moving row.
    # One half replaces the active solve's obligatory operators. The inactive
    # half, scratch and all fixed one-body sums together must fit the same
    # 2% allowance. Other callers retain independent snapshot semantics.
    borrow=False
    # Multi-centre moves increase scratch traffic enough to cancel the
    # measured gain. Keep the independent-prefix path for these scans.
    if (_borrow and fixed==mol.natm-1 and fixed in ids
            and capacity<len(labels) and 5<=len(ids)<=8 and len(set(ids))==len(ids)
            and len(isotopes)==2 and set(isotopes)=={'H','D'}
            and os.getenv('AETHER_NEO_SCAN_BUFFERS','').strip().lower() not in ('0','off','false')):
        complete=276*(n*(n+1)//2)
        slots=min(len(labels)//2,(int(.02*mol.max_memory*1.e6)//8-reserved)//complete)
        if 2*slots>capacity:
            capacity=2*slots
            borrow=True
    selected=frozenset(labels[:capacity])
    # Compare the entire electronic integral specification except the
    # moving Cartesian coordinates. Replace rather than accumulate entries.
    env=mol._env.copy()
    for ptr in mol._atm[fixed:,gto.PTR_COORD]:
        env[ptr:ptr+3]=0
    signature=(fixed,tuple(ids),tuple(isotopes),selected,borrow,mol._atm.tobytes(),mol._bas.tobytes(),env.tobytes())
    if templates.get('mixed_signature')!=signature:
        templates.update(mixed_signature=signature,mixed_blocks={},fixed_one_body={},mixed_borrow=borrow)
    return fixed,shell,nf,prefix,selected,borrow,templates['mixed_blocks']


def _scan_repulsion(mol,ids,isotopes,fixed,templates):
    """Reserve an ordered subset of immutable PB4-D blocks for this scan worker."""
    if templates is None:
        return {},{}
    # Each s4 matrix covers two nuclear AO triangles. Permit partial
    # coverage without ever raising the old 1% ceiling for these blocks.
    cache=templates.pop('fixed_repulsion',{})
    m=sum((2*l+1)*len(row) for l,row in enumerate(PB4D))
    capacity=int(.01*mol.max_memory*1.e6)//(8*(m*(m+1)//2)**2)
    if (capacity<1 or fixed<2 or len(ids)<2 or len(isotopes)>2
            or type(mol) is not gto.Mole or mol.cart or mol.omega
            or len(set(ids))!=len(ids)
            or any(mol.atom_pure_symbol(i)!='H' for i in ids)):
        return {},{}
    # Never identify reversed products, translated pairs or equal distances.
    # Retain unaffected ordered pairs even if another fixed centre changed.
    points=mol.atom_coords()[ids]
    if (not np.isfinite(points).all()
            or len({tuple(row) for row in points})!=len(ids)):
        return {},{}
    centres=[(site,point.tobytes()) for site,point in zip(ids,points)]
    candidates=((sym,i,j) for i in range(len(ids)) if ids[i]<fixed
                for j in range(i+1,len(ids)) if ids[j]<fixed for sym in isotopes)
    keys={}
    for sym,i,j in candidates:
        keys[sym,i,j]=(sym,PB4D,centres[i],centres[j])
        if len(keys)>=capacity:
            break
    # Drop obsolete blocks before adding new ones, including after a
    # smaller memory allowance, moved sites or a different isotope set.
    live=set(keys.values())
    for key in tuple(cache):
        if key not in live:
            del cache[key]
    templates['fixed_repulsion']=cache
    return keys,cache


def _scan_pair(mol,p,site,symbol,plan):
    _,shell,nf,prefix,selected,borrow,blocks=plan
    key=(site,symbol)
    if key not in selected:
        return pair(mol,p,True)
    if key not in blocks:
        product=pair(mol,p,True)
        saved=product.operator if borrow else product.operator[:prefix].copy()
        saved.flags.writeable=False
        blocks[key]=saved
        return product
    # In the s4 convention each lower triangular electronic AO row for
    # i >= nf contains one moving centre, including the moving-moving part.
    # Keep the nuclear AO triangle and the exact original (i,j) ordering.
    joined=gto.conc_mol(mol,p)
    n,nb,end=mol.nao,mol.nbas,joined.nbas
    rows=joined.intor('int2e',aosym='s2kl',shls_slice=(shell,nb,0,nb,nb,end,nb,end))
    if borrow:
        result=blocks[key]
        result.flags.writeable=True
    else:
        result=np.empty((n*(n+1)//2,rows.shape[-1]),dtype=rows.dtype)
        result[:prefix]=blocks[key]
    try:
        for i,row in enumerate(rows,nf):
            start=i*(i+1)//2
            result[start:start+i+1]=row[:i+1]
    finally:
        if borrow:
            result.flags.writeable=False
    return _PairProduct(result,n,p.nao)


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


def _point_batch(mol, spec, sites):
    # Small all-electron geometry trials only. Each one-centre nuclear
    # basis sees the other (point) centres in a single libcint call.
    # "grids" are exact operator origins, not a numerical quadrature.
    import sys
    from pyscf import lib, __version__
    return (sys.platform=='win32' and __version__=='2.15.1' and lib.num_threads()==1
            and type(mol) is gto.Mole and 3<=mol.natm<=6 and 2<=len(sites)<=4
            and not mol.cart and not mol.omega and not mol.has_ecp() and not mol._pseudo
            and spec.get('kind')=='NEO-HF' and spec.get('nuclearBasis','PB4-D')=='PB4-D'
            and spec.get('neoOptimize') and mol.nao<=16
            and os.environ.get('AETHER_NEO_POINT_BATCH','').lower() not in ('0','off','false'))


def nucleus(mol, site, isotope, classical, shells=PB4D,*,compact=False,templates=None,
            point_batch=False,scan_mixed=None):
    mass = MASS[isotope]
    scale = math.sqrt(mass/MASS['H'])
    key=(isotope,tuple(tuple(row) for row in shells)) if templates is not None else None
    if templates is not None and key in templates:
        # Translation does not change one-centre overlap or kinetic energy.
        template,s,k=templates[key]
        p=template.set_geom_(mol.atom_coord(site)[None,:],unit='Bohr',inplace=False)
    else:
        basis = [[l,[x*scale,1.0]] for l,row in enumerate(shells) for x in row]
        p = gto.M(atom=[('H',mol.atom_coord(site))],basis={'H':basis},unit='Bohr',spin=1,verbose=0)
        s=p.intor_symmetric('int1e_ovlp')
        check(np.linalg.eigvalsh(s).min()>1e-9,'Linearly dependent nuclear basis')
        k = p.intor_symmetric('int1e_kin')/mass
        if templates is not None:
            templates[key]=(p,s,k)
    h = k.copy()
    if point_batch:
        other=[j for j in range(mol.natm) if j!=site]
        matrices=p.intor('int1e_grids',grids=mol.atom_coords()[other],hermi=1)
        points=dict(zip(other,matrices))
        for j in classical:
            h += mol.atom_charge(j)*points[j]
    else:
        # The same scan signature guards exact fixed electronic centres,
        # quantum labels and isotope identities. Save only the leading
        # partial sum so moving charges keep their original addition order.
        if (scan_mixed is not None and site<scan_mixed[0] and compact
                and shells==PB4D and templates is not None):
            split=0
            while split<len(classical) and classical[split]<scan_mixed[0]:
                split+=1
            if split:
                cache=templates['fixed_one_body']
                label=(site,isotope)
                indices=tuple(classical[:split])
                entry=cache.get(label)
                if entry is not None and entry[0]==indices:
                    h[:]=entry[1]
                else:
                    for j in indices:
                        with p.with_rinv_origin(mol.atom_coord(j)):
                            h += mol.atom_charge(j)*p.intor_symmetric('int1e_rinv')
                    saved=h.copy()
                    saved.flags.writeable=False
                    cache[label]=(indices,saved)
                classical=classical[split:]
        for j in classical:
            with p.with_rinv_origin(mol.atom_coord(j)):
                h += mol.atom_charge(j)*p.intor_symmetric('int1e_rinv')
    mixed=(_scan_pair(mol,p,site,isotope,scan_mixed)
           if scan_mixed is not None and site<scan_mixed[0] and compact and shells==PB4D
           else pair(mol,p,compact))
    result=dict(atom=site+1,mass=mass,isotope=isotope,mol=p,h=h,k=k,s=s,
                eri=mixed,origin=mol.atom_coord(site))
    if point_batch:
        result['_points']=points
        # Like S and T, moments about a moving site's own centre depend
        # on its basis alone. Never cache the density or any field here.
        if templates is not None:
            label=('moments',key)
            if label not in templates:
                templates[label]=_local_moments(result)
            result['_moments']=templates[label]
    return result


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


def _local_moments(p):
    m=p['mol']
    with m.with_common_orig(p['origin']):
        return m.intor('int1e_r',comp=3),m.intor('int1e_rr',comp=9)


def observables(p,d,*,pending=None):
    m=p['mol']
    r,rr=p['_moments'] if '_moments' in p else _local_moments(p)
    offset=np.einsum('xij,ij->x',r,d)
    second=np.einsum('xij,ij->x',rr,d).reshape(3,3)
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
    row=dict(atom=p['atom'],isotope=p['isotope'],massElectron=p['mass'],
             normalization=float(np.sum(p['s']*d)),kineticHa=float(np.sum(p['k']*d)),
             centroidA=((p['origin']+offset)*BOHR).tolist(),offsetA=(offset*BOHR).tolist(),
             rmsA=math.sqrt(np.trace(cov)),covarianceA2=cov.tolist(),principalAxes=moments,
             densityAO=d.tolist())
    if pending is None:
        _density_view(row,p,d,offset)
    else:
        # Keep only the site-local basis and state, never mixed ERIs.
        pending.append((row,dict(mol=m,origin=p['origin']),d,offset))
    return row


def _density_view(row,p,d,offset):
    m=p['mol']
    # Real-space cuts through the mean position, in inverse cubic bohr.
    grid=np.linspace(-.32,.32,129)
    r=(p['origin']+offset)+np.eye(3)[:,None,:]*grid[None,:,None]/BOHR
    phi=m.eval_gto('GTOval_sph',r.reshape(-1,3))
    rho=np.einsum('ij,jk,ik->i',phi,d,phi,optimize=True).reshape(3,-1)
    row.update(profile=dict(halfWidthA=.32,densityBohr3=rho.tolist()),densityBasis=_density_basis(p))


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
        # A small tangent force can still move the nuclear projector
        # appreciably when the first gap is small. Polish the orbital to
        # near roundoff before testing the unmixed density residual.
        if np.linalg.norm(residual)<1e-14:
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


@lru_cache(maxsize=2)
def _exchange_plan(n):
    """Geometry-independent offsets of the three pairings of a >= b >= k >= l.

    Each unordered multiset is disjoint. Equal labels can cause repeated
    writes within one triplet, always of the same value. The triples
    b >= k >= l for smaller a are prefixes of the plan at a = n-1.
    Store only O(n^3) offsets. No integrals or densities are retained.
    """
    i,j=np.tril_indices(n)
    b=np.arange(n)
    t=b*(b+1)//2
    count=t+b+1
    stop=np.cumsum(count)
    b=np.repeat(b,count)
    idx=np.arange(len(b))-np.repeat(stop-count,count)
    k,l=i[idx],j[idx]
    plan=(stop,b,k,l,idx,t[b]+l,t[b]+k)
    for v in plan:
        v.flags.writeable=False
    return plan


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
    batched = not native and 6 <= n <= 40
    if batched:
        ends,ib,ik,il,kl,bl,bk=_exchange_plan(n)
        for a in range(first_ao,n):
            rows=t[t[a]:t[a]+a+1]
            active=slice(ends[a])
            u=rows[ib[active]]+kl[active]
            v=rows[ik[active]]+bl[active]
            w=rows[il[active]]+bk[active]
            # For a == b the last pairing is reversed in packed order.
            last=ends[a-1] if a else 0
            w[last:]=v[last:]
            x,y,z=eri[u],eri[v],eri[w]
            eri[u]=x-.25*(y+z)
            eri[v]=y-.25*(x+z)
            eri[w]=z-.25*(x+y)
    for a in range(n if native or batched else first_ao,n):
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


def _joint_pair_plan(ps,repulsion,n,*,scan=False):
    """For each joint trial pack each species once, sharing no densities between trials."""
    if not (2<=len(ps)<=8 if scan else 2<=len(ps)<=4 and n<=40) or os.getenv('AETHER_NEO_JOINT_PACK','').lower() in ('0','false','off'):
        return None
    mixed=[p['eri'] for p in ps]
    if any(type(t) is not _PairProduct for t in mixed):
        return None
    electrons=mixed[0].x
    # Larger bases own separate, read-only index arrays. Confirm the entire
    # packing convention once per plan, without retaining another global layout.
    for t in mixed[1:]:
        if t.x is not electrons and (not scan or len(t.x)!=len(electrons)
                or not all(np.array_equal(a,b) for a,b in zip(electrons,t.x))):
            return None
    pairs=[]
    for (i,j),t in repulsion.items():
        if type(t) is not _PairProduct or t.x is not mixed[i].y or t.y is not mixed[j].y:
            return None
        pairs.append((i,j,t.operator,t.operator.T,t.x[2],t.y[2]))
    products=[(t.operator,t.operator.T,t.y[2]) for t in mixed]

    def fields(core,de,dp,pair_energies=None,*,initial=None):
        if initial is None:
            de_pair=_PairProduct._pack(electrons,de)
        dp_pair=[_PairProduct._pack(t.y,d) for t,d in zip(mixed,dp)]
        h=core-sum((op@d)[electrons[2]] for (op,_,_),d in zip(products,dp_pair))
        fp=(initial if initial is not None else
            [p['h']-(ot@de_pair)[iy] for p,(_,ot,iy) in zip(ps,products)])
        for i,j,op,ot,ix,iy in pairs:
            potential=(op@dp_pair[j])[ix]
            fp[i]+=potential
            if pair_energies is not None:
                pair_energies.append(np.sum(potential*dp[i]))
            fp[j]+=(ot@dp_pair[i])[iy]
        return h,fp
    return fields


def _joint_lowest_two(ps):
    """Reuse the LAPACK workspace size for repeated real PB4-D site solves."""
    if not all(type(p['s']) is np.ndarray and p['s'].shape==(23,23)
               and p['s'].dtype==np.float64 and np.isfinite(p['s']).all() for p in ps):
        return None
    try:
        from scipy.linalg.lapack import dsygvx,dsygvx_lwork
        size,info=dsygvx_lwork(23,uplo='L')
        if info:
            return None
        size=int(size)
    except (ImportError,TypeError,ValueError):
        return None
    verified=False
    disabled=False

    def solve(a,s):
        nonlocal verified,disabled
        if not disabled and type(a) is np.ndarray and a.shape==(23,23) and a.dtype==np.float64 and np.isfinite(a).all():
            try:
                w,v,count,_,info=dsygvx(a,s,range='I',il=1,iu=2,uplo='L',lwork=size)
                if info==0 and count==2 and np.isfinite(w[:2]).all() and np.isfinite(v[:,:2]).all():
                    if verified:
                        return w[:2],v[:,:2]
                    # Require the local driver to reproduce SciPy before reuse.
                    ref=eigh(a,s,subset_by_index=[0,1])
                    verified=np.array_equal(w[:2],ref[0]) and np.array_equal(v[:,:2],ref[1])
                    disabled=not verified
                    return ref
            except (TypeError,ValueError):
                pass
            disabled=True
        return eigh(a,s,subset_by_index=[0,1])
    return solve


def _joint_seed(mf,ref,core,e0,ps,repulsion,de,dp,limit=34,*,packed=True,ks=False,midpoint=False,comm_tol=2.e-10):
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
    # Small polarized bases can have very different electronic and
    # nuclear commutator scales. Precondition the Pulay fit only. The
    # convergence and progress tests below always use the raw residual.
    polarized=(not ks and n<=40 and isinstance(m.basis,str)
               and m.basis.lower() in ('6-31g**','cc-pvdz')
               and os.environ.get('AETHER_NEO_POLAR_DIIS','').lower() not in ('0','off','false'))
    window=11 if polarized else 7
    reductions=0
    # One guarded retry of the first two-vector extrapolation. Keep the
    # field and accepted nuclear projectors, never an interpolated density.
    backup = None
    retried = False
    history=[]
    used=False
    plan=None if ks else _joint_pair_plan(ps,repulsion,n)
    lowest=_joint_lowest_two(ps) if plan else None
    for step in range(limit):
        if plan is None:
            h=core-sum(left(p['eri'],d) for p,d in zip(ps,dp))
            fp=_nuclear_fields(ps,repulsion,de,dp)
        else:
            h,fp=plan(core,de,dp)
        v=veff(m,de)
        f=h+v
        fields=[f]+fp
        error=[]
        for a,b,c in zip(fields,[de]+dp,metrics):
            y=a@b@c
            error.append((y-y.T).ravel())
        r=np.concatenate(error)
        norm=np.linalg.norm(r)
        if not math.isfinite(norm):
            return None
        if step and used and norm<comm_tol:
            # An actual energy expectation and unmixed nuclear residual,
            # never an extrapolated energy or a stopping test on energy alone.
            enuc=sum(np.sum(p['h']*d) for p,d in zip(ps,dp))
            enn=sum(np.sum(left(t,dp[j])*dp[i]) for (i,j),t in repulsion.items())
            # RKS includes the XC energy, not half the XC potential.
            electronic=mf.energy_elec(de,h,v)[0] if ks else np.sum((h+.5*v)*de)
            energy=float(e0+electronic+enuc+enn)
            residual=0.
            for p,d,a in zip(ps,dp,fp):
                _,u=eigh(a,p['s'],subset_by_index=[0,0])
                residual=max(residual,float(np.linalg.norm(p['s']@(u@u.T-d)@p['s'])))
            if residual>1.e-8:
                return None
            report=dict(iteration=1,energyHa=energy,nuclearResidual=residual,
                        nuclearUpdate='projected-diis',stage='joint-predictor',
                        jointSteps=step+1,jointCommutator=float(norm))
            if polarized:
                report.update(jointNuclearWeight=10.,jointHistoryLimit=window,
                              jointHistoryDrops=reductions)
            if retried:
                report['jointMidpointRetries'] = 1
            return de,dp,report
        if history and norm>2*history[-1][2]:
            if step!=2 or backup is None:
                return None
            # Reject the growing residual. Diagonalize at half the field
            # displacement from the last accepted projector, then test the
            # new raw commutator against the same history and step budget.
            previous_fields,dp = backup
            fields = [.5*(a+b) for a,b in zip(history[0][1],previous_fields)]
            retried = True
        else:
            # Extra joint steps cost one Fock update each. Only spend them
            # close to the fixed point and while the last six steps halve the
            # residual. This does not change the final acceptance criteria.
            if step>=21 and (norm>1.e-5 or norm>.5*history[-6][2]):
                return None
            if polarized:
                r[n*n:]*=10.
            history.append((r,fields,norm))
            del history[:-window]
            if len(history)>1:
                delta=np.stack([row[0]-r for row in history[:-1]],axis=1)
                # A nearly dependent subspace can produce oversized weights.
                # Retry using recent fields without deleting progress history.
                for first in range(len(history)-1):
                    alpha=np.linalg.lstsq(delta[:,first:],-r,rcond=1.e-10)[0]
                    weights=np.append(alpha,1.-alpha.sum())
                    size=np.abs(weights).sum()
                    if size<=10:
                        break
                    if not polarized or norm>1.e-4 or not math.isfinite(size):
                        return None
                else:
                    return None
                reductions+=first
                active=history[first:]
                fields=[sum(w*row[1][i] for w,row in zip(weights,active))
                        for i in range(len(fields))]
                used=True
        backup = (fields,dp) if step==1 and midpoint and polarized else None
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
            w,v=eigh(a,p['s'],subset_by_index=[0,1]) if lowest is None else lowest(a,p['s'])
            q=p['s']@v[:,0]
            if w[1]-w[0]<1.e-5 or q@b@q<.90:
                return None
            dp.append(v[:,:1]@v[:,:1].T)
    return None


def energy_path(mol, sites, isotopes, cycles, previous, deadline, *, integrals=None, relax=False,
                accept='state', _site_templates=None, _fixed_count=0):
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
    if cycles < 12 or len(sites) > 8 or mol.spin or mol.cart:
        return None
    # The strict verification already checks all sites. For larger products
    # retain the ordinary full restart unless the state itself will be tested.
    if len(sites)>4 and (accept!='state' or type(mol) is not gto.Mole
            or mol.omega or mol.has_ecp() or mol._pseudo
            or os.getenv('AETHER_NEO_EXTENDED_SCAN','').strip().lower() in ('0','off','false')):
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
    scan_mixed = _scan_mixed(mol,ids,isotopes,_fixed_count,_site_templates,
                             _borrow=accept=='state')
    if scan_mixed is None and _site_templates is not None and _site_templates.pop('mixed_borrow',False):
        for name in ('mixed_signature','mixed_blocks','fixed_one_body'):
            _site_templates.pop(name,None)
    slots,blocks = _scan_repulsion(mol,ids,isotopes,_fixed_count,_site_templates)
    for symbol in isotopes:
        # The nuclear AO coefficients are transferable only within the same
        # isotope in the same local translated basis. Rebuild every mixed
        # integral involving a moving electronic or nuclear centre.
        ps = [nucleus(mol, i, symbol, classical, PB4D, compact=True,
                      templates=_site_templates, scan_mixed=scan_mixed) for i in ids]
        pairs = {}
        for i,p in enumerate(ps):
            for j in range(i+1,len(ps)):
                key = slots.get((symbol,i,j))
                if key is not None and key in blocks:
                    pairs[i,j] = blocks[key]
                    continue
                pairs[i,j] = pair(p['mol'],ps[j]['mol'],True)
                if key is not None:
                    pairs[i,j].operator.flags.writeable = False
                    blocks[key] = pairs[i,j]
        # Pack each current density once for both directions of the mixed
        # and intersite interactions. Verification keeps the direct path.
        pair_plan = _joint_pair_plan(ps, pairs, n, scan=True) if pairs else None
        metrics = [s] + [p['s'] for p in ps]
        if _site_templates is None:
            orth = [x] + [transform(t) for t in metrics[1:]]
        else:
            # The one-centre overlap is shared only within this isotope and
            # shell definition. Its orthogonalizer is read-only in this solve.
            label = ('orth', symbol, PB4D)
            if label not in _site_templates:
                _site_templates[label] = transform(ps[0]['s'])
            orth = [x] + [_site_templates[label]] * len(ps)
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
        # In the one-site relaxed predictor the first iteration immediately
        # minimizes at this very same de. There is no intersite field to seed.
        initial = None
        if old_nuclear is None and not relax:
            # The two seed diagonalizations and first trial all have the
            # same de. Only the nuclear-neighbour contribution changes.
            initial = [p['h']-right(p['eri'], de) for p in ps]
            dp = nuclear(initial)
            if pairs:
                dp = nuclear(_nuclear_fields(ps, pairs, de, dp,
                             initial=[a.copy() for a in initial]))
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
            pair_energies = [] if pairs else None
            if pair_plan is not None and not verify:
                h, fp = pair_plan(core, de, dp, pair_energies, initial=initial)
            else:
                h = core - sum(left(p['eri'], d) for p,d in zip(ps,dp))
                fp = (minimized if relax and not verify else
                      _nuclear_fields(ps, pairs, de, dp, pair_energies, initial=initial))
            # The initial fields have now been consumed in-place. All later
            # trials, including independent verification, use fresh operators.
            initial = None
            v = interaction(de, verify)
            fields = [h+v] + fp
            errors = []
            for f, d, metric, t in zip(fields, [de]+dp, metrics, orth):
                g = t.T @ (f @ d @ metric) @ t
                errors.append((g-g.T).ravel())
            r = np.concatenate(errors)
            norm = float(np.linalg.norm(r))
            energy = float(e0 + np.sum((h+.5*v)*de)
                           + sum(np.sum(p['h']*d) for p,d in zip(ps,dp))
                           + (sum(pair_energies) if pairs else 0))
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
                # Release working operators before the next isotope. Any
                # borrowed workspaces now count against the inactive budget.
                pair_plan = None
                ps = pairs = p = None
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


@lru_cache(maxsize=1)
def _neo_scf_code():
    """Share numerical routines only, never the state of a previous SCF."""
    if __package__:
        from . import aether_scf
        return vars(aether_scf)
    import runpy
    from pathlib import Path
    source = Path(__file__).with_name('aether_scf.py')
    if source.is_file() and source.with_name('scf_control.py').is_file():
        return runpy.run_path(str(source))
    return {}


def _neo_grid_kernel():
    return _neo_scf_code().get('grid_kernel')


def _eri_source(mol, mf):
    """Reuse only the current geometry's ordinary packed Coulomb integrals.

    Keep out-of-core AO2MO for large transforms, custom operators and low
    memory. The bound includes full-size real intermediates and output.
    """
    from pyscf import lib
    if (type(mf) is not scf.hf.RHF or mf.mol is not mol or not mf.converged
            or type(mol) is not gto.Mole or mol.cart or mol.omega
            or any(key in vars(mf) for key in ('get_jk','get_veff','get_j','get_k'))):
        return mol
    eri=mf._eri
    n=mol.nao
    pairs=n*(n+1)//2
    if (not isinstance(eri,np.ndarray) or eri.dtype!=np.float64
            or eri.shape!=(pairs*(pairs+1)//2,) or not eri.flags.c_contiguous
            or n>40 or lib.current_memory()[0]+32*n**4/1.e6>.85*mf.max_memory):
        return mol
    return eri


def _small_rhf_field(mf):
    """One private workspace for the PySCF 2.15.1 in-core s8 driver.

    Keep its contractions and summation order. Pack just one density and
    expand the lower triangles once, after forming J - K/2. Never install
    global ctypes signatures or expose the scratch arrays to the solver.
    """
    import ctypes as ct
    from pyscf import lib, __version__
    from pyscf.scf import _vhf
    n=mf.mol.nao
    eri=mf._eri
    q=n*(n+1)//2
    if (__version__!='2.15.1' or type(mf) is not scf.hf.RHF or not 2<=n<=40
            or lib.num_threads()!=1 or type(eri) is not np.ndarray
            or eri.shape!=(q*(q+1)//2,) or eri.dtype!=np.float64
            or not eri.flags.c_contiguous or not eri.flags.aligned):
        return None
    ptr=ct.c_void_p
    table=ct.POINTER(ptr)
    signature=ct.CFUNCTYPE(None,ptr,table,table,ct.c_int,ct.c_int,table)
    try:
        driver=signature(('CVHFnrs8_incore_drv',_vhf.libcvhf))
        ops=(ptr*2)(_vhf._fpointer('CVHFics8_tridm_vj'),_vhf._fpointer('CVHFics8_jk_s2il'))
    except (AttributeError,OSError):
        return None
    i,j=np.tril_indices(n)
    diagonal=np.flatnonzero(i==j)
    packed=np.empty(q)
    coulomb=np.empty((n,n))
    exchange=np.empty_like(coulomb)
    inputs=(ptr*2)(packed.ctypes.data,None)
    outputs=(ptr*2)(coulomb.ctypes.data,exchange.ctypes.data)
    def apply(dm):
        if (mf._eri is not eri or dm.shape!=(n,n) or dm.dtype!=np.float64
                or not dm.flags.c_contiguous or not dm.flags.aligned):
            return None
        density=np.asarray(dm)
        np.add(density[i,j],density[j,i],out=packed)
        packed[diagonal]*=.5
        coulomb.fill(0.)
        exchange.fill(0.)
        inputs[1]=density.ctypes.data
        driver(eri.ctypes.data,inputs,outputs,2,n,ops)
        coulomb[j,i]=coulomb[i,j]
        field=coulomb-.5*exchange
        field[j,i]=field[i,j]
        return lib.tag_array(field,ecoul=np.einsum('ij,ji',density,coulomb)*.5)
    return apply


def _nested_solver(mf,grid_solver,tiles,ks,*,overlap=None):
    """Share only geometry-fixed data across private nuclear iterations.

    The nuclear potential enters hcore, never the electronic J/K or XC.
    A new SCF still builds every updated field including its final check.
    """
    from pyscf import __version__
    from inspect import getattr_static
    def solve(dm):
        if grid_solver is None:
            return mf.kernel(dm0=dm)
        return grid_solver(mf,shared=tiles,dm0=dm)

    if __version__!='2.15.1' or type(mf.mol) is not gto.Mole:
        return solve
    if ks:
        from pyscf import dft
        if type(mf) is not dft.rks.RKS or mf.xc not in ('pbe0','b3lyp'):
            return solve
    elif type(mf) is not scf.hf.RHF:
        return solve
    missing=object()
    if getattr_static(mf,'gcp',missing) is missing:
        mf.gcp=None
        mf._keys=mf._keys | {'gcp'}
    m=mf.mol
    if (m.spin or m.cart or m.omega or m.nao>128 or mf.callback is not None
            or any(k in vars(mf) for k in ('get_veff','get_jk','get_j','get_k',
                                           'get_ovlp','check_linear_dependency','kernel'))):
        return solve
    fixed = os.environ.get('AETHER_NEO_FIXED_SCF','').lower() not in ('0','off','false')
    if (grid_solver is None and not m.symmetry and mf.diis is True
            and 'DIIS' not in vars(mf) and mf.DIIS is scf.diis.CDIIS
            and not mf.diis_file and not mf.diis_damp and not mf.diis_space_rollback
            and 1 <= mf.diis_space <= 12):
        code = _neo_scf_code()
        if '_guarded_cdiis_type' in code:
            # Even the uncached control calculation may need the EVR retry.
            fast = (fixed and not ks and 2 <= m.nao <= 40
                    and os.environ.get('AETHER_NEO_LOCAL_LAPACK','').lower() not in ('0','off','false'))
            cls = code['_small_cdiis_type'](True) if fast else code['_guarded_cdiis_type']()
            eig = None
            if (fast and '_eigh' not in vars(mf) and type(mf)._eigh is scf.hf.SCF._eigh
                    and hasattr(scf.hf,'_adjust_phase_')):
                eig = code['_real_eigh'](mf._eigh)
            def solve(dm):
                mf.DIIS = cls
                if eig is not None:
                    mf._eigh = eig
                try:
                    return mf.kernel(dm0=dm)
                finally:
                    del mf.DIIS
                    if eig is not None:
                        del mf._eigh
    if not fixed:
        return solve
    if overlap is None:
        overlap=mf.get_ovlp()
    orthogonal=mf.check_linear_dependency(overlap)
    original=mf.get_veff
    previous=None
    quick=None if ks else _small_rhf_field(mf)
    checked=False

    def field(mol=None,dm=None,dm_last=None,vhf_last=None,hermi=1):
        nonlocal previous,quick,checked
        old,previous=previous,None
        if mol is not m or hermi!=1 or dm is None or mf._eri is None:
            return original(mol,dm,dm_last,vhf_last,hermi)
        # Only the *initial* call may reuse the previous final field. Some
        # integrators read occupied orbitals from the tagged density matrix.
        if (dm_last is None and vhf_last is None and old is not None
                and old[0] is mf._eri and np.array_equal(old[1],dm)
                and (not ks or (hasattr(old[1],'mo_coeff') and hasattr(dm,'mo_coeff')
                                and hasattr(old[1],'mo_occ') and hasattr(dm,'mo_occ')
                                and np.array_equal(old[1].mo_coeff,dm.mo_coeff)
                                and np.array_equal(old[1].mo_occ,dm.mo_occ)))):
            return old[2]
        v=quick(dm) if quick is not None else None
        if v is None:
            v=original(mol,dm,dm_last,vhf_last,hermi)
        elif not checked:
            ref=original(mol,dm,dm_last,vhf_last,hermi)
            if not np.array_equal(v,ref) or v.ecoul!=ref.ecoul:
                quick=None
            checked=True
            v=ref
        if dm_last is not None:
            previous=(mf._eri,dm,v)
        return v

    def nested(dm):
        mf.get_ovlp=lambda mol=None:overlap
        mf.check_linear_dependency=lambda s,verbose=None:orthogonal
        mf.get_veff=field
        try:
            return solve(dm)
        finally:
            del mf.get_ovlp,mf.check_linear_dependency,mf.get_veff
    return nested


def _ks_gradient_seed_allowed(mol, reference, sites):
    """Limit the automatic geometry predictor to gapped, bonded light systems."""
    n=mol.nelectron//2
    if (not 0<n<mol.nao or reference.mo_coeff.shape!=(mol.nao,mol.nao)
            or not np.all(reference.mo_occ[:n]==2) or not np.all(reference.mo_occ[n:]==0)
            or not reference.mo_energy[n]-reference.mo_energy[n-1]>.01):
        return False
    charges=mol.atom_charges()
    if not np.all((charges>=1)&(charges<=10)):
        return False
    from pyscf.data.radii import COVALENT
    radii=COVALENT[charges]
    xyz=mol.atom_coords()
    relative=np.linalg.norm(xyz[:,None]-xyz[None,:],axis=2)/(radii[:,None]+radii[None,:])
    np.fill_diagonal(relative,np.inf)
    return bool(relative.min()>=.7 and np.all(relative[sites].min(axis=1)<=1.5))


def mean_field(mol,reference,spec,state=None,*,environment=None,_joint=True,_pair=None,
               _geometry=False):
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
    # Analytic HF derivatives consume the final verified state directly.
    # Each geometry starts from its own converged clamped reference.
    derivative=bool(spec.get('gradient') or spec.get('neoOptimize'))
    joint_geometry=(_geometry and derivative and state is not None and mol.nao<=40
                    and spec.get('maxCycle',80)>=24
                    and os.environ.get('AETHER_JOINT_NEO','').lower() not in ('0','false','off')
                    and os.environ.get('AETHER_NEO_JOINT_GEOMETRY','').lower() not in ('0','false','off'))
    # MP2 differentiates a nonvariational energy. The geometry driver
    # opts in only for matched pairs of displacements, never at the centre.
    mp2_trial=(joint_geometry and spec['kind']=='NEO-MP2' and state.get('_mp2_trial') is True)
    ordinary=(_joint and (accelerate or mp2_trial) and environment is None and not mol.spin and not mol.cart
              and type(reference) is scf.hf.RHF and type(mol) is gto.Mole
              and reference.converged and 2<=mol.nao and len(ids)<=4
              and not any(spec.get(k) for k in ('optimize','optimizeNuclearBasis'))
              and (not derivative or joint_geometry)
              and spec.get('nuclearBasis','PB4-D')=='PB4-D')
    mode=spec.get('neoDftSolver','auto')
    fixed_ks=(_joint and ks
          and environment is None and state is None and not mol.spin and not mol.cart
          and spec.get('nuclearBasis','PB4-D')=='PB4-D' and spec.get('maxCycle',80)>=12
          and not any(spec.get(k) for k in ('optimize','neoOptimize','gradient','optimizeNuclearBasis')))
    auto_ks=False
    # The analytic RKS gradient consumes a fully verified final state.
    # Rebuild the coupled product from the clamped reference at each point.
    geometry_ks=(_joint and joint_geometry and spec['kind']=='NEO-DFT'
                 and environment is None and not mol.spin and not mol.cart and not mol.symmetry
                 and spec.get('nuclearBasis','PB4-D')=='PB4-D' and not mol.charge
                 and not spec.get('optimize') and not spec.get('optimizeNuclearBasis')
                 and len(ids)<=4)
    if (fixed_ks or geometry_ks) and mode=='auto':
        from pyscf import dft, __version__
        auto_ks=(__version__=='2.15.1' and type(reference) is dft.rks.RKS
                 and reference.converged and reference.mol is mol and type(mol) is gto.Mole
                 and 2<=mol.nao<=32 and not mol.has_ecp() and spec.get('maxCycle',80)>=24
                 and reference.xc in ('pbe0','b3lyp') and reference._eri is not None
                 and reference.small_rho_cutoff<=1e-20 and reference.grids.level==3
                 and not any(k in vars(reference) for k in ('get_jk','get_veff','get_k','get_j'))
                 and os.environ.get('AETHER_NEO_AUTO_KS','').lower() not in ('0','off','false'))
        if auto_ks and geometry_ks:
            auto_ks=_ks_gradient_seed_allowed(mol,reference,sites)
    semi=epc_active and (auto_ks or (fixed_ks and mode=='semi'))
    # Analytic gradients rebuild derivative integrals. The private MP2
    # stencil can contract occupied-virtual pairs directly in packed form.
    # Other consumers may still need dense ERIs.
    compact=((not mp2_trial or len(sites)>1)
             and (ordinary or (semi and spec['kind']=='NEO-DFT'))
             and (state is None or joint_geometry)
             and os.environ.get('AETHER_PACKED_MIXED','').lower() not in ('0','off','false'))
    # Only the geometry driver requests these private, per-run workspaces.
    pending=state.get('_views') if state is not None else None
    templates=state.get('_site_templates') if state is not None else None
    batch=compact and joint_geometry and ordinary and _point_batch(mol,spec,sites)
    ps=[nucleus(mol,i,d['isotope'],classical,shells,compact=compact,templates=templates,
                point_batch=batch) for i,d in zip(sites,ids)]
    if environment is not None:
        check(spec['kind']=='NEO-HF','External embedding is validated only for molecular NEO-HF')
        shift,rep=environment(ps)
        core+=shift
        e0+=rep
    sites_epc=[_site_epc(functional,p['isotope']) for p in ps]
    repulsion={(i,j):pair(p,ps[j]['mol'],compact) for i,p in enumerate(x['mol'] for x in ps) for j in range(i+1,len(ps))}
    history=[]
    def densities(de,old,vp=None,fields=None,pair_energies=None):
        out=[]
        for i,p in enumerate(ps):
            f=p['h']-right(p['eri'],de)
            if vp is not None:
                f+=vp[i]
            for j,other in enumerate(ps):
                if i==j:continue
                if old is None:
                    if batch:
                        f+=p['_points'][sites[j]]
                    else:
                        with p['mol'].with_rinv_origin(other['origin']):
                            f+=p['mol'].intor_symmetric('int1e_rinv')
                elif i<j:
                    potential=left(repulsion[i,j],old[j])
                    f+=potential
                    if pair_energies is not None:
                        pair_energies.append(np.sum(potential*old[i]))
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
        if epc_active and not semi:
            _,ve,_,_=evaluate_epc(de,dp)
    else:
        mf=scf.RHF(mol)
    mf.conv_tol=1e-11
    mf.conv_tol_grad=1e-7
    mf.max_cycle=90
    mf.chkfile=None
    ready=vars(reference).get('_aether_packed')
    if accelerate and ready is not None:
        mf.get_veff=reference._aether_packed
    elif accelerate and vars(reference).get('_eri') is not None:
        # The electron AO repulsion integrals do not depend on the nuclear wavefunctions.
        mf._eri=reference._eri
    elif not ks and _eri_source(mol,reference) is not mol:
        mf._eri=reference._eri
    mf.energy_nuc=lambda:float(e0)
    provisional=None
    pairs=mol.nao*(mol.nao+1)//2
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
            midpoint=(joint_geometry and _pair is None and mol.natm==2 and len(ps)==1
                      and not mol.charge and not mol.symmetry and not mol.has_ecp() and not mol._pseudo
                      and os.environ.get('AETHER_NEO_MIDPOINT','').lower() not in ('off','false','0'))
            if ready is not None:
                provisional=_joint_seed(mf,reference,core,e0,ps,repulsion,trial,start_dp,limit,
                                        packed=ready,midpoint=midpoint)
            elif _pair is None:
                provisional=_joint_seed(mf,reference,core,e0,ps,repulsion,trial,start_dp,limit,
                                        midpoint=midpoint,
                                        comm_tol=2.e-12 if mp2_trial else 2.e-10)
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
    if joint_geometry and ordinary and provisional is None:
        # A failed predictor must leave the original dense gradient path
        # intact, including its starting density and summation order.
        return mean_field(mol,reference,spec,state,_joint=False)
    if auto_ks and not epc_active:
        # With no density-dependent electron–proton term the nuclear
        # eigenproblem is linear at fixed neighbours. Use the true RKS
        # field at every predictor step, including the full level-3 grid.
        mf._eri=reference._eri
        try:
            provisional=_joint_seed(mf,reference,core,e0,ps,repulsion,de,dp,
                                    min(34,spec.get('maxCycle',80)-2),packed=False,ks=True)
        except (np.linalg.LinAlgError,FloatingPointError):
            provisional=None
        if provisional is None:
            return mean_field(mol,reference,spec,state,_joint=False)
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
        if provisional is None:
            return mean_field(mol,reference,spec,state,_joint=False)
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
    # Only the fixed electronic AO grid can be reused between nuclear updates.
    # Keep the EPC field, XC, density and final unshifted verification independent.
    grid_solver = None
    if (ks and mf.xc in ('pbe0','b3lyp') and
            os.environ.get('AETHER_NEO_GRID_CACHE','').lower() not in ('0','false','off')):
        grid_solver = _neo_grid_kernel()
    # A provisional predictor has exactly one verification SCF, so it needs
    # no donation to the next iteration (including a possible cold restart).
    ao_tiles = {} if grid_solver is not None and provisional is None else None
    electronic=_nested_solver(mf,grid_solver,ao_tiles,ks)
    for step in range(spec.get('maxCycle',80)):
        h=core-sum(left(p['eri'],d) for p,d in zip(ps,dp))
        if epc_active:
            h+=ve
        mf.get_hcore=lambda *args: h
        try:
            electronic(de)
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
        trial_fields,pair_energies=[],[]
        next_dp=densities(de,dp,vp,trial_fields,pair_energies)
        enuc=sum(np.sum(p['h']*d) for p,d in zip(ps,dp))
        enn=sum(pair_energies)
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
    if ao_tiles is not None:
        ao_tiles.clear()
    ep=-sum(np.sum(left(p['eri'],d)*de) for p,d in zip(ps,dp))
    comp=dict(classicalHa=float(e0),electronicHa=float(mf.e_tot-e0-ep-lagged),electronNuclearHa=float(ep),
              nuclearOneBodyHa=float(enuc),quantumRepulsionHa=float(enn))
    if ks:
        comp['epcHa']=epc
    check(abs(sum(comp.values())-energy)<1e-8,'Inconsistent energy decomposition')
    out=dict(method='NEO-HF',energyHa=energy,nuclearBasis=spec.get('nuclearBasis','PB4-D'),converged=True,trace=trace,
             clampedEnergyHa=float(reference.e_tot),components=comp,nuclei=[observables(p,d,pending=pending) for p,d in zip(ps,dp)],
             warnings=['Finite fixed-center basis. The clamped-to-quantum energy change is not an isotope shift or a reaction energy.',
                       'Mean-field electron–nucleus coupling omits dynamical correlation.'])
    if len(ps)>1:out['warnings'].append('Nuclei form a distinguishable Hartree product. No internuclear exchange or correlation.')
    if ks:
        out.update(method=spec['kind'],electronicXC=mf.xc,epFunctional=functional)
        if mode=='semi' or auto_ks or (mode=='auto' and not _joint):
            out['neoDftSolver']=('standard-fallback' if provisional is None else
                                 'semi-verified' if epc_active else 'joint-verified')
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
        out=_correlated(mf,ps,repulsion,dp,out,spec,trial_fields)
    return out


def _nuclear_fields(ps,repulsion,de,dp,pair_energies=None,*,initial=None):
    focks = initial if initial is not None else [p['h']-right(p['eri'],de) for p in ps]
    for (i,j),v in repulsion.items():
        potential=left(v,dp[j])
        focks[i]+=potential
        if pair_energies is not None:
            pair_energies.append(np.sum(potential*dp[i]))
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
    ints = ao2mo.general(_eri_source(mf.mol,mf),(o,v,o,v),compact=False).reshape(gaps.shape*2)
    ee = 0.
    for i,block in enumerate(ints):
        denom = gaps[i,:,None,None]+gaps
        ee -= float(np.sum(block*(2*block-block.transpose(2,1,0))/denom))
    en,nn = [],[]
    for i,(p,(_,u)) in enumerate(zip(ps,nuclear)):
        if isinstance(p['eri'],_PairProduct):
            mixed=p['eri'].transitions(o,v,u[:,:1],u[:,1:]).reshape(*gaps.shape,-1)
        else:
            mixed = np.einsum('ijxy,ik,jl,x,ya->kla',p['eri'],o,v,u[:,0],u[:,1:],optimize=True)
        corr = -2*np.sum(mixed**2/(gaps[:,:,None]+pn[i]))
        en.append(dict(atom=p['atom'],energyHa=float(corr)))
    for (i,j),eri in repulsion.items():
        u,w = nuclear[i][1],nuclear[j][1]
        if isinstance(eri,_PairProduct):
            mixed=eri.transitions(u[:,:1],u[:,1:],w[:,:1],w[:,1:])
        else:
            mixed = np.einsum('ijxy,i,ja,x,yb->ab',eri,u[:,0],u[:,1:],w[:,0],w[:,1:],optimize=True)
        corr = -np.sum(mixed**2/(pn[i][:,None]+pn[j]))
        nn.append(dict(atoms=[ps[i]['atom'],ps[j]['atom']],energyHa=float(corr)))
    comp = dict(electronElectronHa=ee,electronNuclearHa=sum(x['energyHa'] for x in en),
                nuclearNuclearHa=sum(x['energyHa'] for x in nn))
    total = sum(comp.values())
    check(math.isfinite(total) and total<=1e-10,'Invalid second-order correlation energy')
    return dict(correlationHa=total,terms=comp,electronNuclear=en,nuclearNuclear=nn,minGapHa=minimum)


# Spin-orbital CC equations and vector layout adapted from PySCF
# cc/{gccsd,gintermediates,ccsd}.py, Copyright 2014-2021 The PySCF
# Developers. All Rights Reserved. Apache-2.0. Changes: factorize the
# four-virtual intermediate, use structural zeros and cache pair maps.
def _cc_action(eris):
    """Real canonical GCCSD update for the diagonal composite Fock matrix.

    Contract tau with the bare integrals before dressing them. This avoids
    constructing W_abef (and several arrays of the same size) every cycle.
    """
    from pyscf.cc import gintermediates as imd
    no=eris.nocc
    nv=len(eris.mo_energy)-no
    gap=eris.mo_energy[:no,None]-eris.mo_energy[None,no:]
    denom=gap[:,None,:,None]+gap[None,:,None,:]
    bare=eris.vvvv.reshape(nv*nv,nv*nv)
    if np.count_nonzero(bare)*5<bare.size:
        from scipy.sparse import csr_matrix
        bare=csr_matrix(bare)
    einsum=np.einsum
    def update(t1,t2,eris):
        tau=imd.make_tau(t2,t1,t1)
        foo=imd.cc_Foo(t1,t2,eris)
        fvv=imd.cc_Fvv(t1,t2,eris)
        fov=imd.cc_Fov(t1,t2,eris)
        foo-=eris.fock[:no,:no]
        fvv-=eris.fock[no:,no:]
        singles=t1@fvv.T-foo.T@t1
        singles+=einsum('imae,me->ia',t2,fov)
        singles-=einsum('nf,naif->ia',t1,eris.ovov)
        singles-=.5*einsum('imef,maef->ia',t2,eris.ovvv)
        singles-=.5*einsum('mnae,mnie->ia',t2,eris.ooov)

        # Particle and hole permutations.
        x=t2@(fvv-.5*(t1.T@fov)).T
        doubles=x-x.swapaxes(2,3)
        y=einsum('imab,mj->ijab',t2,foo+.5*(fov@t1.T))
        doubles-=y-y.swapaxes(0,1)
        doubles+=eris.oovv
        doubles+=.5*einsum('mnab,mnij->ijab',tau,imd.cc_Woooo(t1,t2,eris))

        # tau_ijef W_abef = tau V - P_ab t_ma (tau V_mb)
        #                  + (tau_ijef V_mnef) tau_mnab / 4.
        flat=tau.reshape(no*no,nv*nv)
        ladder=(bare@flat.T).T.reshape(tau.shape)
        partial=flat@eris.ovvv.reshape(no*nv,nv*nv).T
        dress=einsum('ijmb,ma->ijab',partial.reshape(no,no,no,nv),t1)
        ladder=ladder-dress+dress.swapaxes(2,3)
        pair=flat@eris.oovv.reshape(no*no,nv*nv).T
        ladder+=.25*(pair@flat).reshape(tau.shape)
        doubles+=.5*ladder

        w=imd.cc_Wovvo(t1,t2,eris)
        ring=einsum('imae,mbej->ijab',t2,w)
        ring+=einsum('ma,mbji->ijab',t1,einsum('ie,mbje->mbji',t1,eris.ovov))
        ring-=ring.swapaxes(0,1).copy()
        doubles+=ring-ring.swapaxes(2,3)
        v=einsum('ie,jeba->ijab',t1,eris.ovvv)
        doubles+=v-v.swapaxes(0,1)
        u=einsum('ma,ijmb->ijab',t1,eris.ooov)
        doubles-=u-u.swapaxes(2,3)
        return singles/gap,doubles/denom
    return update


def _cc_vectors(no,nv):
    """GCCSD DIIS order, with fixed lower-triangle pair maps for this solve."""
    i,j=np.tril_indices(no,-1)
    a,b=np.tril_indices(nv,-1)
    ii,jj=(i*no+j)[:,None],(j*no+i)[:,None]
    aa,bb=a*nv+b,b*nv+a
    single=no*nv
    size=single+len(i)*len(a)
    def pack(t1,t2,out=None):
        vec=np.ndarray(size,dtype=t1.dtype,buffer=out)
        vec[:single]=t1.ravel()
        vec[single:]=t2.reshape(no*no,nv*nv)[ii,aa].ravel()
        return vec
    def unpack(vec,nmo=None,nocc=None):
        if nmo not in (None,no+nv) or nocc not in (None,no):
            raise ValueError('Unexpected composite orbital dimensions')
        t=np.zeros((no*no,nv*nv),dtype=vec.dtype)
        v=vec[single:size].reshape(len(i),len(a))
        t[ii,aa]=t[jj,bb]=v
        t[ii,bb]=t[jj,aa]=-v
        return vec[:single].reshape(no,nv).copy(),t.reshape(no,no,nv,nv)
    return pack,unpack


def _allowed_triples(labels,occupied):
    """Strictly descending virtual triples in the conserved species sectors.

    Electron spins count separately and each labelled nucleus is its own
    species. Pauli exclusion forbids removing more particles of a species
    than the number of its occupied orbitals.
    """
    a,b,c=np.ogrid[:len(labels),:len(labels),:len(labels)]
    ab=labels[a]==labels[b]
    bc=labels[b]==labels[c]
    ac=labels[a]==labels[c]
    capacity=np.asarray(occupied)[labels]
    keep=(a>b)&(b>c)
    keep&=(1+ab+ac<=capacity[a])
    keep&=(1+bc<=capacity[b])
    return np.nonzero(keep)


# Spin-orbital equations adapted from pyscf.cc.gccsd_t (Qiming Sun).
# Copyright 2014-2020 The PySCF Developers. All Rights Reserved.
# Licensed under Apache-2.0. Changes: conserved sectors, tiled contractions
# and diagonal composite Fock specialization. DOI 10.1063/1.464480.
def _neo_triples(eris,t1,t2,labels,occupied):
    """Real canonical (T) for the species-diagonal Hamiltonian built below."""
    no,nv=t1.shape
    triples=_allowed_triples(labels,occupied)
    eo,ev=eris.mo_energy[:no],eris.mo_energy[no:]
    eo3=eo[:,None,None]+eo[None,:,None]+eo[None,None,:]
    t=t2.transpose(2,3,0,1)
    three_v=eris.ovvv.transpose(3,2,1,0)
    three_o=eris.ooov.transpose(2,3,0,1)
    two_v=eris.oovv.transpose(2,3,0,1)
    def term(a,b,c):
        # The last three axes are occupied. The leading axis batches
        # virtual triples without allocating the six-index amplitudes.
        w=np.einsum('pejk,pei->pijk',t[a],three_v[b,c])
        w-=np.einsum('pim,pmjk->pijk',t[b,c],three_o[:,a].swapaxes(0,1))
        v=np.einsum('pi,pjk->pijk',t1.T[a],two_v[b,c])
        v+=w
        return w+w.transpose(0,3,1,2)+w.transpose(0,2,3,1),v
    # Keep scratch storage bounded even for many occupied orbitals.
    batch=max(1,min(128,262144//(10*no**3+nv*no**2)))
    sums=[]
    for first in range(0,len(triples[0]),batch):
        a,b,c=(x[first:first+batch] for x in triples)
        w,v=term(a,b,c)
        for order,sign in (((c,a,b),1),((b,a,c),-1)):
            x,y=term(*order)
            w+=sign*x
            v+=sign*y
        w/=eo3-(ev[a]+ev[b]+ev[c])[:,None,None,None]
        sums.extend(np.einsum('pijk,pijk->p',w,v))
    return .5*math.fsum(sums)


def _three_particle_action(energies,vee,vep):
    """Exact CCSD update for one alpha, one beta and one quantum nucleus.

    Each species has one particle. The sector is a direct product, so we
    can apply the normal-ordered Hamiltonian to exp(T1+T2)|0> directly.
    The disconnected triple is required even though T3 is zero.
    """
    eps=[e-e[0] for e in energies]
    diagonal=eps[0][:,None,None]+eps[1][None,:,None]+eps[2][None,None,:]
    n,m,p=diagonal.shape
    virtual=[slice(0,n-1),slice(n-1,n+m-2),slice(n+m-2,n+m+p-3)]
    def normal(v):
        # Fock already includes both one-body contractions of this pair.
        i,j=np.arange(v.shape[0]),np.arange(v.shape[2])
        u=v.copy()
        u[i,i]-=v[0,0]
        u[:,:,j,j]-=v[:,:,0,0,None]
        u[i[:,None],i[:,None],j,j]+=v[0,0,0,0]
        return u.transpose(0,2,1,3).copy().reshape(len(i)*len(j),-1)
    ee,ep=normal(vee),normal(vep)
    # A same-spin two-body operator vanishes in this sector, but the
    # canonical Fock includes the occupied J-K contraction on virtuals.
    self_field=vee[:,:,0,0]-vee[:,0,0,:]
    unit=np.eye(n)
    ee-=np.kron(self_field,unit)+np.kron(unit,self_field)
    denom=[-e[1:] for e in eps]
    pairs=[(0,1),(0,2),(1,2)]
    den2=[denom[i][:,None]+denom[j] for i,j in pairs]
    def update(t1,t2,eris):
        a,b,c=[np.r_[1.,t1[i,s]] for i,s in enumerate(virtual)]
        psi=a[:,None,None]*b[None,:,None]*c[None,None,:]
        u,v,w=virtual
        psi[1:,1:,:]+=t2[0,1,u,v][:,:,None]*c
        psi[1:,:,1:]+=t2[0,2,u,w][:,None,:]*b[:,None]
        psi[:,1:,1:]+=t2[1,2,v,w]*a[:,None,None]
        r=diagonal*psi
        r+=(ee@psi.reshape(n*m,p)).reshape(n,m,p)
        r+=(ep@psi.swapaxes(1,2).reshape(n*p,m)).reshape(n,p,m).swapaxes(1,2)
        r+=(psi.reshape(n,m*p)@ep.T).reshape(n,m,p)
        r-=r[0,0,0]*psi
        # Apply exp(-T) through doubles only, then a Jacobi step.
        one=[r[1:,0,0],r[0,1:,0],r[0,0,1:]]
        two=[r[1:,1:,0],r[1:,0,1:],r[0,1:,1:]]
        out1=np.zeros_like(t1)
        out2=np.zeros_like(t2)
        for i,s in enumerate(virtual):
            out1[i,s]=t1[i,s]+one[i]/denom[i]
        for (i,j),z,d in zip(pairs,two,den2):
            s,t=virtual[i],virtual[j]
            z=z-one[i][:,None]*t1[j,t]-t1[i,s][:,None]*one[j]
            x=t2[i,j,s,t]+z/d
            out2[i,j,s,t]=x
            out2[j,i,s,t]=-x
            out2[i,j,t,s]=-x.T
            out2[j,i,t,s]=x.T
        return out1,out2
    return update


def _cc_derivative_diis(cc):
    """Affine residual minimization directly on the error columns, not their Gram matrix."""
    from pyscf.lib.diis import DIIS
    class AmplitudeDIIS(DIIS):
        def update(self,x,xerr=None):
            if not hasattr(self,'previous'):
                self.previous=x.copy()
                self.steps=[]
                self.errors=[]
                return x
            if len(self.steps)==self.space:
                self.steps.pop(0)
                self.errors.pop(0)
            self.errors.append(x-self.previous)
            self.steps.append(x.copy())
            if len(self.steps)>1:
                # With the latest point as origin the affine constraint is
                # satisfied exactly. A relative cutoff scales with residuals.
                mat=np.stack(self.errors[:-1])-self.errors[-1]
                weights=np.linalg.lstsq(mat.T,-self.errors[-1],rcond=1.e-12)[0]
                if np.linalg.norm(weights)<50:
                    x=x+weights@(np.stack(self.steps[:-1])-x)
            self.previous=x.copy()
            return x
    history=AmplitudeDIIS(cc)
    history.space=9
    return history


def _coupled_cluster(mf,ps,repulsion,nuclear,hf,mp2,spec):
    """GCCSD on disjoint particle species with conserved populations and all pairs."""
    from pyscf import __version__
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
    vee = ao2mo.kernel(_eri_source(mf.mol,mf),mf.mo_coeff,compact=False).reshape((sizes[0],)*4)
    fill(0,0,vee)
    fill(0,1,vee)
    fill(1,1,vee)
    for i,(p,(_,u)) in enumerate(zip(ps,nuclear)):
        v = -_pair_mo(p['eri'],mf.mo_coeff,u)
        if len(ps)==1:
            electron_nucleus=v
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
    optimized=(__version__=='2.15.1' and
               os.environ.get('AETHER_NEO_CC','').lower() not in ('0','off','false'))
    derivative=(k==1 and len(ps)==1 and
                bool(spec.get('gradient') or spec.get('neoOptimize')))
    product=derivative and optimized and not cc.level_shift
    if derivative:
        cc.conv_tol,cc.conv_tol_normt=1.e-13,1.e-11
        if optimized:
            cc.diis=_cc_derivative_diis(cc)
    # Small one-pair problems fit a compact, direct least-squares history.
    # The stock Gram DIIS loses resolution near convergence and the remaining
    # amplitude error can dominate differences between contraction orders.
    nv=total-nocc
    refine=(not derivative and k==1 and
            nocc*nv+nocc*(nocc-1)*nv*(nv-1)//4<=16384)
    if refine:
        cc.conv_tol,cc.conv_tol_normt=1.e-14,1.e-14
        cc.diis=_cc_derivative_diis(cc)
    if optimized:
        cc.amplitudes_to_vector,cc.vector_to_amplitudes=_cc_vectors(nocc,total-nocc)
        # For multiple occupied spatial orbitals the changed contraction
        # order can perturb the DIIS history. Keep the stock update there.
        if product:
            cc.update_amps=_three_particle_action(energies,vee,electron_nucleus)
        elif k==1 and total-nocc>=8 and not cc.level_shift:
            cc.update_amps=_cc_action(eris)
    initial,t1,t2 = cc.init_amps(eris)
    check(abs(initial-mp2['correlationHa'])<1e-9,'Composite and direct NEO-MP2 disagree')
    corr,t1,t2 = cc.kernel(t1,t2,eris=eris)
    cycles=getattr(cc,'cycles',None)
    stock=None
    if 'update_amps' in vars(cc):
        # Check the final equations independently in the stock tensor order.
        fast=cc.update_amps
        del cc.update_amps
        stock=cc.update_amps(t1,t2,eris) if cc.converged else None
        if stock is None or any(not np.allclose(x,y,atol=1.e-13,rtol=0)
                                for x,y in zip(fast(t1,t2,eris),stock)):
            stock=None
            product=False
            if derivative or refine:
                cc.diis=_cc_derivative_diis(cc)
            _,t1,t2=cc.init_amps(eris)
            corr,t1,t2=cc.kernel(t1,t2,eris=eris)
            if cycles is not None:
                cycles+=cc.cycles
    check(cc.converged and np.isfinite(corr),'NEO-CCSD amplitude equations did not converge')
    diagnostic={}
    if derivative:
        x,y=stock if stock is not None else cc.update_amps(t1,t2,eris)
        residual=float(np.linalg.norm(cc.amplitudes_to_vector(x-t1,y-t2)))
        change=float(abs(cc.energy(x,y,eris)-corr))
        check(residual<1.e-10 and change<1.e-12,'NEO-CCSD derivative failed the final amplitude check')
        diagnostic['ccDerivative']=dict(cycles=cycles,residualNorm=residual,
            energyChangeHa=change,threeParticle=bool(product))
    # Reject any amplitude that changes a species count.
    code = 4**labels[perm]
    oi,va = code[:nocc],code[nocc:]
    delta = oi[:,None]-va[None,:]
    forbidden = (delta[:,None,:,None]+delta[None,:,None,:])!=0
    leakage = max(np.linalg.norm(t1[delta!=0]),np.linalg.norm(t2[forbidden]))
    check(leakage<1e-9, 'NEO-CCSD particle-number conservation failed')
    triples = 0.
    if spec['kind']=='NEO-CCSD(T)':
        # Exact selection only. Even sub-tolerance species leakage requires
        # the unpruned solver. The composite Fock is diagonal by construction.
        if optimized and not np.any(t1[delta!=0]) and not np.any(t2[forbidden]):
            triples=_neo_triples(eris,t1,t2,labels[perm][nocc:],occupied)
        else:
            triples=float(cc.ccsd_t(eris=eris))
    check(np.isfinite(triples),'Invalid perturbative triples correction')
    return dict(ccsdCorrelationHa=float(corr),triplesHa=triples,correlationHa=float(corr+triples),
                mixedSpinOrbitals=total,forbiddenAmplitudeNorm=float(leakage),
                doublesNorm=float(np.linalg.norm(t2)),singlesNorm=float(np.linalg.norm(t1)),**diagnostic)


def _cc_sizes(mol,p,spec):
    limits=spec.get('ccVirtuals',{})
    k=mol.nelectron//2
    return min(mol.nao,k+limits.get('electronic',mol.nao)),min(p,1+limits.get('nuclear',p))


def _correlated(mf,ps,repulsion,dp,hf,spec,fields=None):
    nuclear = (_nuclear_orbitals(ps,repulsion,mf.make_rdm1(),dp) if fields is None
               else [eigh(f,p['s']) for f,p in zip(fields,ps)])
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


def calculate(mol,mf,spec,state=None,*,_geometry=False):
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
    return mean_field(mol,mf,spec,state=state,_geometry=_geometry)
