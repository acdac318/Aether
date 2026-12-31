"""Ground-state NEO derivatives and geometry optimization for the local bridge.

Classical point charges and quantum basis centres are independent coordinates.
An H/D centre translates its electronic AOs, its one-centre nuclear AOs and
its EPC quadrature together. It is not the expectation value of its position.
"""
from pathlib import Path
from math import fsum
from functools import lru_cache
import os
import sys
import runpy

import numpy as np
from pyscf import dft, gto, scf
from pyscf.scf.jk import get_jk

neo = runpy.run_path(str(Path(__file__).with_name('multicomponent.py')))
check = neo['check']
jobs = runpy.run_path(str(Path(__file__).with_name('jobs.py')))
geometry = jobs['geometry']
TOLERANCE = 3e-5    # Ha/bohr, maximum component
STEP = .001         # bohr, central differences of post-HF energies


def _pair_ip(left, right, dm, span=None):
    """Contract the right density, optionally for a shell range on the first bra."""
    a,b = (0,left.nbas) if span is None else span
    n,m = left.nao,right.nao
    if (jobs['_small_ip_enabled'](left) and m<=40 and not right.cart
            and not right.omega and 12*n*n*m*(m+1) <= left.max_memory*1e6*.08):
        joined = gto.conc_mol(left,right)
        p,q = left.nbas,joined.nbas
        ip = joined.intor('int2e_ip1_sph',comp=3,aosym='s2kl',
                          shls_slice=(a,b,0,p,p,q,p,q))
        return np.einsum('xijt,t->xij',ip,jobs['_ip_density'](dm)[0])
    shells = None if span is None else (a,b,0,left.nbas)+(0,right.nbas)*2
    return get_jk((left,left,right,right), dm, 'ijkl,lk->ij',
                  intor='int2e_ip1_sph', comp=3, aosym='s2kl',shls_slice=shells)


def _powers(l):
    # Cartesian order used by PySCF and libcint.
    return [(x,y,l-x-y) for x in range(l,-1,-1) for y in range(l-x,-1,-1)]


@lru_cache(maxsize=2)
def _product_plan(shells):
    """Exact Cartesian products on one centre, through d*d. No fitting."""
    # r^a exp(-u r²) r^b exp(-v r²) = r^(a+b) exp(-(u+v) r²).
    # Keep the trace terms of the Cartesian tensors, including d*d.
    pairs=sorted({(l+k,u+v) for l,u,_ in shells for k,v,_ in shells})
    aux=gto.M(atom='H 0 0 0',basis={'H':[[l,[u,1.]] for l,u in pairs]},
              unit='Bohr',spin=1,cart=True,verbose=0)
    idx={}
    for s,offset in enumerate(aux.ao_loc_nr(cart=True)[:-1]):
        l=aux.bas_angular(s)
        u=aux.bas_exp(s)[0]
        # libcint's Cartesian s and p functions include spherical normalization.
        coeff=aux._env[aux._bas[s,gto.PTR_COEFF]]
        if l<2:coeff*=gto.cart2sph(l)[0,0]
        for j,p in enumerate(_powers(l)):
            idx[u,p]=(int(offset+j),coeff)
    primitive=[]
    for l,u,norm in shells:
        for column in gto.cart2sph(l).T:
            primitive.append([(u,p,norm*c) for p,c in zip(_powers(l),column) if c])
    terms=[]
    for i,ai in enumerate(primitive):
        for j,aj in enumerate(primitive[:i+1]):
            for u,a,c in ai:
                for v,b,e in aj:
                    t,s=idx[u+v,tuple(x+y for x,y in zip(a,b))]
                    terms.append((i,j,t,c*e/s))
    i,j,t,w=zip(*terms)
    return aux,np.array(i),np.array(j),np.array(t),np.array(w)*np.where(np.equal(i,j),.5,1.)


def _density_product(p,d):
    # Cache basis algebra at the origin only. Every call uses the
    # current Cartesian geometry and the current SCF density.
    shells=tuple((int(row[gto.ANG_OF]),p._env[row[gto.PTR_EXP]],p._env[row[gto.PTR_COEFF]])
                 for row in p._bas)
    aux,i,j,t,w=_product_plan(shells)
    coeff=np.bincount(t,w*(d[i,j]+d[j,i]),minlength=aux.nao)
    return aux.set_geom_(p.atom_coords(),unit='Bohr',inplace=False),coeff


def _product_force(a,b):
    left,x=a
    right,y=b
    joined=gto.conc_mol(left,right)
    n=left.nbas
    ip=joined.intor('int2c2e_ip1_cart',comp=3,shls_slice=(0,n,n,joined.nbas))
    # Differentiating the density product already covers both bra factors.
    return -np.einsum('xij,i,j->x',ip,x,y)


def _electron_product_ip(mol,product,span=None):
    aux,x=product
    n=mol.nbas
    a,b=(0,n) if span is None else span
    joined=gto.conc_mol(mol,aux)
    ip=joined.intor('int3c2e_ip1_cart',comp=3,shls_slice=(a,b,0,n,n,joined.nbas))
    rows=np.einsum('xijt,t->xij',ip,x)
    if mol.nao_nr(cart=True)==mol.nao:
        return rows
    # Electronic AOs can be spherical d. Convert the bra range and
    # the unrestricted second index only after contracting the product.
    transform=mol.cart2sph_coeff()
    cart=mol.ao_loc_nr(cart=True)
    sph=mol.ao_loc_nr()
    bra=transform[cart[a]:cart[b],sph[a]:sph[b]]
    return bra.T@rows@transform


def _product_gradients(mol,ps,spec):
    # Only the one-centre, uncontracted PB4-D basis produced by nucleus.
    # Neither auxiliary centres nor expansion coefficients are fitted.
    # A single pair with very few AOs or with Cartesian to spherical
    # back-transforms did not consistently lower measured wall times.
    if (len(ps)<2 or (len(ps)==2 and (mol.nao<8 or mol.nao_nr(cart=True)!=mol.nao))
            or not spec.get('neoOptimize') or spec.get('kind')!='NEO-HF'
            or spec.get('nuclearBasis','PB4-D')!='PB4-D' or not jobs['_small_ip_enabled'](mol)
            or os.environ.get('AETHER_NEO_PRODUCT_FORCE','auto')=='off'):
        return False
    from pyscf import __version__
    if (__version__!='2.15.1' or type(mol) is not gto.Mole
            or np.max(mol._bas[:,gto.ANG_OF])>2):
        return False
    # At most one Cartesian AO pair by product derivative or product
    # by product derivative. PB4-D has fewer than 300 product functions.
    if 24*300*max(300,mol.nao_nr(cart=True)**2)>mol.max_memory*1.e6*.08:
        return False
    for p in ps:
        m=p['mol']
        if (type(m) is not gto.Mole or m.natm!=1 or m.nbas!=9 or m.nao!=23 or m.cart or m.omega
                or np.any(m._bas[:,gto.KAPPA_OF]!=0)
                or np.any(m._bas[:,gto.NPRIM_OF]!=1) or np.any(m._bas[:,gto.NCTR_OF]!=1)
                or np.bincount(m._bas[:,gto.ANG_OF]).tolist()!=[4,3,2]):
            return False
    return True


def _rows(mol, values):
    """Sum differentiated electronic AO rows over the centre they follow."""
    return np.array([values[:,a:b].sum(axis=1) for a,b in mol.aoslice_by_atom()[:,2:]])


def _epc_gradient(mol, p, grid, de, dp, functional):
    """Differentiate EPC on a rigid, site-centred grid in its co-moving frame."""
    weights, e, phi = grid
    site_epc = neo['_site_epc'](functional, p['isotope'])
    coords = neo['_epc_grid_coordinates'](p)
    deriv = np.zeros((3,mol.nao))
    # No derivative of the nuclear AO values or weights in the moving frame.
    for start in range(0,len(weights),1024):
        sl = slice(start,start+1024)
        ao, pn = e[sl], phi[sl]
        applied = ao@de
        re = np.maximum(0,np.einsum('gi,gi->g',applied,ao))
        rp = np.maximum(0,np.einsum('gi,gi->g',pn@dp,pn))
        _, fprime = neo['_epc17_functional'](re*rp,functional=site_epc)
        ip = mol.eval_gto('GTOval_ip_sph',coords[sl])
        factor = -2*weights[sl]*fprime*rp
        deriv += np.einsum('xgi,gi->xi',ip,factor[:,None]*applied)
    return _rows(mol,deriv)


def _point_trial(grad, sites, de, rows):
    """Contract each quantum-centre point derivative once per RHF trial."""
    from copy import copy
    from pyscf.grad import rhf
    mol = grad.mol
    if (len(sites)<2 or type(mol) is not gto.Mole or type(grad) is not rhf.Gradients
            or mol.nao < 13 or mol.charge or not np.isrealobj(de)
            or not jobs['_small_ip_enabled'](mol) or mol._env[gto.PTR_RINV_ZETA]
            or np.any(mol._atm[:,gto.NUC_MOD_OF] != gto.NUC_POINT)
            or getattr(grad.base,'with_x2c',None) or 'hcore_generator' in vars(grad)
            or 'get_hcore' in vars(grad) or 'intor' in vars(mol)
            or os.getenv('AETHER_NEO_POINT_REUSE')=='off'):
        return grad
    # Only the guarded PySCF 2.15.1 translation path uses this local copy.
    # Keep the full driver for the independent final anchor and all fallbacks.
    trial = copy(grad)

    def generator(m):
        h1 = grad.get_hcore(m)
        slices = m.aoslice_by_atom()
        charges = -m.atom_charges()

        def derivative(i):
            with m.with_rinv_at_nucleus(i):
                v = m.intor('int1e_iprinv', comp=3)
            # Keep the ordered bra contribution before multiplying by -Z,
            # adding kinetic and attraction terms or symmetrizing.
            if i in sites:
                rows[i] = _rows(m, -2*np.einsum('xij,ij->xi',v,de))
            v *= charges[i]
            lo,hi = slices[i,2:]
            v[:,lo:hi] += h1[:,lo:hi]
            return v + v.transpose(0,2,1)
        return derivative
    trial.hcore_generator = generator
    return trial


def analytic(state, spec):
    """Stationary Lagrangian gradient at fixed Gaussian exponents, in Ha/bohr."""
    mf, ps, de, dp = (state[k] for k in ('mf','ps','de','dp'))
    mol = mf.mol
    sites = [p['atom']-1 for p in ps]
    classical = [i for i in range(mol.natm) if i not in sites]
    xyz, z = mol.atom_coords(), mol.atom_charges()
    check(not mol.has_ecp() and not mol.cart and all(z[i]==1 for i in sites),
          'NEO gradients require spherical all-electron AOs and quantum H/D centres')
    # The converged Fock eigenvalues contain every mean field, so the standard
    # energy-weighted density supplies the full electronic overlap (Pulay) term.
    # grad_elec differentiates the original point-charge hcore. Remove its
    # quantum-site attractions below. Classical repulsion is added separately.
    # This is the *inner* NEO reference. Declare its unmodified options too
    # so PySCF's gradient probe does not load every optional SCF extension.
    jobs['_declare_scf_defaults'](mf,True)
    grad = mf.nuc_grad_method()
    if hasattr(grad,'grid_response'):
        grad.grid_response = True
    # The bare electronic reference is translation invariant by
    # itself. Recover its largest AO centre before adding the NEO terms.
    point = None
    partial = {}
    point_rows = {}
    if spec.get('neoOptimize') and type(mf) is scf.hf.RHF:
        trial = _point_trial(grad, sites, de, point_rows)
        point = jobs['_translation_gradient'](trial, partial, neo_point=True)
    if (type(mf) is scf.hf.RHF and type(grad).__module__ == 'pyscf.grad.rhf'
            and jobs['_small_ip_enabled'](mol)
            and 'get_jk' not in vars(grad)):
        grad.get_jk = jobs['_small_ip_jk']
    parts = dict(electronicPointReference=grad.grad_elec() if point is None else point)
    for key in ('classical','removePointAttraction','electronQuantum',
                'quantumClassical','quantumRepulsion','epc'):
        parts[key] = np.zeros_like(xyz)

    def pair(key,i,j,g):
        parts[key][i] += g
        parts[key][j] -= g

    def relative(key,site,rows):
        parts[key] += rows
        parts[key][site] -= rows.sum(axis=0)

    for n,i in enumerate(classical):
        for j in classical[:n]:
            diff = xyz[i]-xyz[j]
            pair('classical',i,j,-z[i]*z[j]*diff/np.linalg.norm(diff)**3)
    products=None
    if _product_gradients(mol,ps,spec) and all(np.isrealobj(d) for d in dp):
        products=[_density_product(p['mol'],d) for p,d in zip(ps,dp)]
    for n,(p,site,d) in enumerate(zip(ps,sites,dp)):
        pn = p['mol']
        # Translation of a one-centre basis leaves S_p and T_p invariant.
        # For every two-body potential the derivative on the translated
        # partner is minus the sum of the first partner's AO derivatives.
        if site not in point_rows:
            with mol.with_rinv_origin(xyz[site]):
                v = mol.intor('int1e_iprinv',comp=3)
            point_rows[site] = _rows(mol,-2*np.einsum('xij,ij->xi',v,de))
        relative('removePointAttraction',site,point_rows[site])
        # In the co-moving frame the differentiated AOs on site cancel.
        # Keep j unrestricted in (∇i j|kl). For polarized H/D there are
        # enough functions to split around an interior block as well.
        a,b,lo,hi = mol.aoslice_by_atom()[site]
        split = (hi-lo == 5 and mol.natm in (3,4,5) and mol.basis in ('6-31g**','cc-pvdz')
                 and sorted(mol.atom_charges()) in ([1,1,8], [1,1,1,7], [1,1,6,8], [1,1,8,8], [1,1,1,1,6]))
        if (not split and point is not None and 25 < mol.nao <= 40 and hi-lo==5
                and mol.basis in ('6-31g**','cc-pvdz') and jobs['_small_ip_enabled'](mol)
                and os.getenv('AETHER_NEO_WIDE_IP') != 'off'):
            split = True
        if point is not None and hi-lo >= 2 and (a == 0 or b == mol.nbas or split):
            values = np.zeros((3,mol.nao))
            for start,end,rows in ((0,a,slice(lo)), (b,mol.nbas,slice(hi,None))):
                if start == end:
                    continue
                ip = (_pair_ip(mol,pn,d,(start,end)) if products is None else
                      _electron_product_ip(mol,products[n],(start,end)))
                values[:,rows] = 2*np.einsum('xij,ij->xi',ip,de[rows])
        else:
            ip = _pair_ip(mol,pn,d) if products is None else _electron_product_ip(mol,products[n])
            values = 2*np.einsum('xij,ij->xi',ip,de)
        relative('electronQuantum',site,_rows(mol,values))
        derivatives = (pn.intor('int1e_grids_ip',comp=3,grids=xyz[classical])
                       if '_points' in p and len(classical)>1 else None)
        for index,j in enumerate(classical):
            if derivatives is None:
                with pn.with_rinv_origin(xyz[j]):
                    ip = pn.intor('int1e_iprinv',comp=3)
            else:
                ip = derivatives[:,index]
            pair('quantumClassical',site,j,-2*z[j]*np.einsum('xij,ij->x',ip,d))
        for j in range(n):
            if products is not None:
                force=_product_force(products[n],products[j])
            else:
                ip = _pair_ip(pn,ps[j]['mol'],dp[j])
                force=-2*np.einsum('xij,ij->x',ip,d)
            pair('quantumRepulsion',site,sites[j],force)
        if state['grids']:
            epc = _epc_gradient(mol,p,state['grids'][n],de,d,spec.get('epc','epc17-2'))
            relative('epc',site,epc)
    total = sum(parts.values())
    if point is not None and np.max(abs(total)) <= spec.get('neoGradientTol',TOLERANCE):
        # Verify the stopping decision and the translational residual
        # with every electronic derivative row evaluated independently.
        anchor = partial.get('translationGradient',{}).get('anchor')
        bounds = None
        if (anchor is not None and grad.get_jk is jobs['_small_ip_jk']
                and 'get_veff' not in vars(grad)):
            a,b = map(int,mol.aoslice_by_atom()[anchor,:2])
            # _small_ip_jk can differentiate an all-s span via auxiliary p
            # shells. Its rounding differs from int2e_ip1. In that case
            # verify *all* terminal rows with the ordinary derivative kernel.
            bases = mol.basis.values() if isinstance(mol.basis,dict) else (mol.basis,)
            use_s = (all(isinstance(x,str) and x.lower() == '6-31g' for x in bases)
                     and any(hi-lo >= 4 and not mol._bas[lo:hi,gto.ANG_OF].any()
                             for lo,hi in ((0,a),(b,mol.nbas))))
            if not use_s:
                bounds = (a,b)
        if bounds is not None:
            # Other rows already came from the same derivative kernel.
            from copy import copy
            last = copy(grad)
            last.get_jk = lambda m,d: jobs['_small_ip_jk'](m,d,only=bounds)
            point[anchor] = last.grad_elec(atmlst=[anchor])[0]
        else:
            parts['electronicPointReference'] = grad.grad_elec()
        total = sum(parts.values())
    check(np.linalg.norm(total.sum(axis=0))<2e-6,
          'NEO gradient violates translational invariance. Check the SCF and integration grid.')
    return total,{key:a.tolist() for key,a in parts.items()}


def _isolated_clamped(mf, ks=False):
    expected = dft.rks.RKS if ks else scf.hf.RHF
    if type(mf) is not expected or not mf.converged or not np.isfinite(mf.e_tot):
        return False
    n = mf.mol.nelectron // 2
    return (0 < n < len(mf.mo_energy) and np.all(mf.mo_occ[:n] == 2)
            and np.all(mf.mo_occ[n:] == 0) and mf.mo_energy[n]-mf.mo_energy[n-1] > .01)


def _clamped_solver(mol, spec):
    mf = (dft.RKS(mol,xc=spec.get('method','pbe0').lower())
          if spec['kind']=='NEO-DFT' else scf.RHF(mol))
    mf.conv_tol = 1e-11
    mf.max_cycle = 100
    mf.chkfile = None
    jobs['_declare_scf_defaults'](mf,True)
    return mf


def _projected_reference(mol, spec, occupied, audit):
    """Transfer only the previous accepted clamped occupied subspace."""
    mf = _clamped_solver(mol,spec)
    overlap = mf.get_ovlp()
    gram = occupied.T @ overlap @ occupied
    # Re-orthonormalize at the trial geometry. No old J/K, NEO fields,
    # nuclear projectors or electronic integrals enter the new solve.
    try:
        chol = np.linalg.cholesky(gram)
        c = np.linalg.solve(chol, occupied.T).T
        if not np.all(np.isfinite(c)) or np.max(abs(c.T@overlap@c-np.eye(c.shape[1]))) > 1e-10:
            return None
        dm = 2*(c@c.T)
        from pyscf import __version__,lib
        if (sys.platform == 'win32' and __version__ == '2.15.1'
                and type(mf) is scf.hf.RHF and type(mol) is gto.Mole and mol.nao <= 40
                and lib.num_threads() == 1 and 'DIIS' not in vars(mf) and mf.DIIS is scf.diis.CDIIS
                and 'get_ovlp' not in vars(mf)):
            # The projection has already computed S at this geometry.
            # Do not attach trial-specific methods to the returned reference.
            mf.DIIS = jobs['_small_cdiis_type']()
            try:
                if (not mol.omega and mf._eri is None and mf._is_mem_enough()
                        and not mol.has_ecp() and not mol._pseudo
                        and os.environ.get('AETHER_NEO_FIXED_SCF','').lower() not in ('0','off','false')):
                    # Same <=40 AO bound as _small_rhf_field. Build fresh
                    # s8 ERIs here. The private workspace checks its first
                    # J/K against the normal driver at *each* geometry.
                    mf._eri = mol.intor('int2e',aosym='s8')
                    neo['_nested_solver'](mf,None,None,False,overlap=overlap)(dm)
                else:
                    mf.get_ovlp = lambda mol=None: overlap
                    try:
                        mf.kernel(dm0=dm)
                    finally:
                        del mf.get_ovlp
            finally:
                del mf.DIIS
        elif type(mf) is dft.rks.RKS:
            jobs['_molecular_scf']()['grid_kernel'](mf,dm0=dm)
        else:
            mf.kernel(dm0=dm)
        audit['clampedCycles'] += int(mf.cycles)
        if not _isolated_clamped(mf,spec['kind']=='NEO-DFT'):
            return None
        singular = np.linalg.svd(c.T@overlap@mf.mo_coeff[:,mf.mo_occ>0],compute_uv=False)
        if singular[-1] >= .98:
            return mf
    except (np.linalg.LinAlgError, FloatingPointError):
        return None
    return None


def _reference(mol, spec):
    mf = _clamped_solver(mol,spec)
    # Reproject neutral atomic populations at each new geometry.
    seed = None if mol.charge else jobs['_molecular_scf']()['_indexed_minao'](mf)
    mf.kernel(dm0=seed)
    check(mf.converged, 'Clamped reference failed. No NEO gradient accepted.')
    return mf


def _separated(x):
    return np.min(np.linalg.norm(x[:,None]-x[None,:],axis=-1)+np.eye(len(x)))>.45


def _water_fluoride(mol, spec):
    """One intact HF donor and a water acceptor, with a quantum bridge."""
    if (mol.natm != 5 or mol.charge or mol.spin or mol.has_ecp() or mol._pseudo
            or spec.get('kind') != 'NEO-HF'
            or spec.get('basis','sto-3g').lower() not in ('sto-3g','6-31g')
            or spec.get('neoGradientTol',TOLERANCE) > 1.e-6
            or os.getenv('AETHER_OPT_METRIC') == 'identity'
            or os.getenv('AETHER_NEO_WATER_HF') == 'off'):
        return None
    z = mol.atom_charges()
    if sorted(z) != [1,1,1,8,9]:
        return None
    o,f = int(np.flatnonzero(z==8)[0]),int(np.flatnonzero(z==9)[0])
    hyd = np.flatnonzero(z==1)
    x = mol.atom_coords()
    dist = np.linalg.norm(x[[o,f],None]-x[hyd],axis=2)
    if not (np.all((dist.min(axis=0)>1.48) & (dist.min(axis=0)<2.08))
            and np.all(dist.max(axis=0)>2.6)):
        return None
    water = dist[0]<dist[1]
    if water.sum()!=2:
        return None
    a,b = map(int,hyd[water])
    h = int(hyd[~water][0])
    d = x[f]-x[o]
    length = np.linalg.norm(d)
    if not 4.55 < length < 5.8:
        return None
    bonds = x[[a,b,h]]-x[[o,o,f]]
    u,v,w = bonds/np.linalg.norm(bonds,axis=1)[:,None]
    if not (-.65 < u@v < .1 and max(u@d,v@d)<.05*length and w@d<-.94*length):
        return None
    ids = spec.get('nuclei')
    if (not isinstance(ids,(list,tuple)) or not 1<=len(ids)<=3
            or not all(isinstance(t,dict) and type(t.get('atom')) is int
                       and t['atom']-1 in hyd and t.get('isotope') in ('H','D') for t in ids)
            or len({t['atom'] for t in ids}) != len(ids)
            or h+1 not in [t['atom'] for t in ids]):
        return None
    return o,a,b,f,h


def _water_fluoride_chart(x, indices):
    """Nine internal variables, including two regular linear donor tilts."""
    o,a,b,f,h = indices
    center = x.mean(axis=0)
    bonds = x[[f,a,b,h]]-x[[o,o,o,f]]
    lengths = np.linalg.norm(bonds,axis=1)
    axis,u,v,w = bonds/lengths[:,None]
    bis,side = u+v,u-v
    bis /= np.linalg.norm(bis)
    side /= np.linalg.norm(side)
    # Define a body frame on the acceptor. Tilting O--F moves the donor
    # too, but F--H can bend independently in both transverse directions.
    tangent = side-axis*(axis@side)
    tangent /= np.linalg.norm(tangent)
    plane = np.column_stack((tangent,np.cross(axis,tangent)))
    q = np.r_[lengths,np.arccos(u@v),0.,0.,(w@plane)/(-w@axis)]

    def chart(q):
        span,r,s,t,theta = q[:5]
        c,l = np.cos(.5*theta),np.sin(.5*theta)
        u,v = c*bis+l*side,c*bis-l*side
        raw = axis+plane@q[5:7]
        norm = np.linalg.norm(raw)
        d = raw/norm
        dd = (plane-np.outer(d,d@plane))/norm
        raw = -d+plane@q[7:9]
        norm = np.linalg.norm(raw)
        w = raw/norm
        dw = t*(np.eye(3)-np.outer(w,w))/norm
        y = np.zeros_like(x)
        y[a],y[b],y[f] = r*u,s*v,span*d
        y[h] = y[f]+t*w
        y += center-y.mean(axis=0)
        jac = np.zeros((5,3,9))
        jac[[f,h],:,0] = d
        jac[a,:,1],jac[b,:,2],jac[h,:,3] = u,v,w
        jac[a,:,4] = .5*r*(-l*bis+c*side)
        jac[b,:,4] = .5*s*(-l*bis-c*side)
        jac[f,:,5:7] = span*dd
        jac[h,:,5:7] = span*dd-dw@dd
        jac[h,:,7:9] = dw@plane
        jac -= jac.mean(axis=0)
        return y,jac.reshape(15,9)

    return q,chart



def _fluoride_pair(mol, spec):
    """Recognize a single donor in two intact HF units. Lengths in bohr."""
    if (mol.natm != 4 or sorted(mol.atom_charges()) != [1,1,9,9]
            or mol.charge or mol.spin or mol.has_ecp() or mol._pseudo
            or spec.get('kind') != 'NEO-HF'
            or spec.get('basis','sto-3g').lower() not in ('sto-3g','6-31g')
            or spec.get('neoGradientTol',TOLERANCE) > 1.e-6
            or os.getenv('AETHER_OPT_METRIC') == 'identity'
            or os.getenv('AETHER_NEO_FLUORIDE_PAIR') == 'off'):
        return None
    x = mol.atom_coords()
    f = np.flatnonzero(mol.atom_charges()==9)
    h = np.flatnonzero(mol.atom_charges()==1)
    r = np.linalg.norm(x[f[1]]-x[f[0]])
    if not 4.6 < r < 6.:
        return None
    d = np.linalg.norm(x[f,None]-x[h],axis=2)
    j = d.argmin(axis=1)
    if j[0] == j[1] or not np.all((1.5 < d.min(axis=1)) & (d.min(axis=1) < 2.02)):
        return None
    h = h[j]
    bonds = x[h]-x[f]
    axis = (x[f[::-1]]-x[f])/r
    cos = np.sum(axis*bonds,axis=1)/np.linalg.norm(bonds,axis=1)
    i = int(np.argmax(cos))
    if not (cos[i] > .94 and -.8 < cos[1-i] < .05):
        return None
    ids = spec.get('nuclei',[])
    if (not isinstance(ids,(list,tuple)) or not 1 <= len(ids) <= 2
            or not all(isinstance(t,dict) and type(t.get('atom')) is int and t['atom'] in h+1
            and t.get('isotope') in ('H','D') for t in ids)
            or len({t['atom'] for t in ids}) != len(ids)
            or h[i]+1 not in [t['atom'] for t in ids]):
        return None
    return tuple(map(int,(f[i],h[i],f[1-i],h[1-i])))


def _fluoride_chart(x, indices):
    """Six internal coordinates with both donor tilts regular at linearity."""
    a,b,c,d = indices
    # Fix the mean position, F-F direction and azimuth of the
    # acceptor. The donor remains free to leave the initial plane.
    center = x.mean(axis=0)
    span = np.linalg.norm(x[c]-x[a])
    axis = (x[c]-x[a])/span
    r,s = np.linalg.norm(x[[b,d]]-x[[a,c]],axis=1)
    u,v = (x[b]-x[a])/r,(x[d]-x[c])/s
    side = v-(axis@v)*axis
    side /= np.linalg.norm(side)
    plane = np.array([side,np.cross(axis,side)])
    q = np.array([span,r,s,*(plane@u/(axis@u)),np.arctan2(side@v,axis@v)])

    def chart(q):
        length,r,s,px,py,theta = q
        raw = axis+px*plane[0]+py*plane[1]
        norm = np.linalg.norm(raw)
        u = raw/norm
        v = np.cos(theta)*axis+np.sin(theta)*side
        y = np.empty_like(x)
        y[a] = -.5*length*axis
        y[c] = -y[a]
        y[b],y[d] = y[a]+r*u,y[c]+s*v
        y += center-y.mean(axis=0)
        jac = np.zeros((4,3,6))
        jac[[a,b],:,0] = -.5*axis
        jac[[c,d],:,0] = .5*axis
        jac[b,:,1],jac[d,:,2] = u,v
        jac[b,:,3:5] = (r/norm)*(plane.T-np.outer(u,plane@u))
        jac[d,:,5] = s*(-np.sin(theta)*axis+np.cos(theta)*side)
        jac -= jac.mean(axis=0)
        return y,jac.reshape(12,6)

    return q,chart



def _water_donor(o,h,other):
    oh,ha = h-o,other-h
    dist = np.linalg.norm(ha)
    return dist<=4.35 and oh@ha>=.90*np.linalg.norm(oh)*dist


def _water_metric(x,groups):
    """Initial inverse curvature for a near-staggered, singly bonded pair.

    Use projected H-H directions rather than the sign of a plane normal.
    Leave near-eclipsed starts to the ordinary water chart, as the axial
    curvature can change sign there. All six rigid motions remain free.
    """
    axis = x[groups[1][0]]-x[groups[0][0]]
    axis /= np.linalg.norm(axis)
    normals = [np.cross(axis,x[a]-x[b]) for _,a,b in groups]
    lengths = [np.linalg.norm(v) for v in normals]
    if min(lengths)<.5 or abs(normals[0]@normals[1])>.5*lengths[0]*lengths[1]:
        return None

    axial = np.outer(axis,axis)
    tilt = np.eye(3)-axial
    h = np.diag(([18.]*3+[110.]*3+[1.7,1.7,4.])*2)
    twist = np.zeros(18)
    for i,(o,a,b) in enumerate(groups):
        j = i*9
        other = x[groups[1-i][0]]
        donor = any(_water_donor(x[o],x[t],other) for t in (a,b))
        h[j:j+3,j:j+3] -= 2.*axial
        h[j+3:j+6,j+3:j+6] = 110.*axial + (25. if donor else 85.)*tilt
        twist[j+3:j+6] = axis if i==0 else -axis
    # Positive transverse block (25*85 > 20**2). Increase the inverse
    # scale only on the relative twist, preserving the common rotation.
    h[3:6,12:15] = h[12:15,3:6] = -20.*tilt
    h += .5*(440.-110.)*np.outer(twist,twist)
    return h


def _water_pair(mol,spec):
    """Identify two intact waters with a single quantum hydrogen bond donor."""
    if mol.natm!=6:
        return None
    ids=spec['nuclei']
    if (spec.get('basis','sto-3g').lower() not in ('sto-3g','6-31g')
            or not isinstance(ids,(list,tuple)) or not 1<=len(ids)<=4 or any(not isinstance(n,dict)
                 or type(n.get('atom')) is not int or n.get('isotope') not in ('H','D') for n in ids)
            or len({n['atom'] for n in ids})!=len(ids)
            or spec.get('kind','NEO-HF')!='NEO-HF'
            or os.environ.get('AETHER_OPT_METRIC')=='identity'
            or os.environ.get('AETHER_NEO_WATER_PAIR','auto')=='off'):
        return None
    z=mol.atom_charges()
    if sorted(z.tolist())!=[1,1,1,1,8,8]:
        return None
    xyz=mol.atom_coords()
    oxy=np.flatnonzero(z==8)
    hyd=np.flatnonzero(z==1)
    sites={n['atom']-1 for n in ids}
    if not sites.issubset(hyd):
        return None
    d=np.linalg.norm(xyz[oxy,None]-xyz[hyd],axis=2)
    if not 4.5<=np.linalg.norm(xyz[oxy[0]]-xyz[oxy[1]])<=6.2:
        return None
    if np.any(d.min(axis=0)<1.5) or np.any(d.min(axis=0)>2.1) or np.any(d.max(axis=0)<2.65):
        return None
    groups=[]
    contacts=[]
    for i,o in enumerate(oxy):
        pair=hyd[np.argmin(d,axis=0)==i]
        if len(pair)!=2:
            return None
        v,w=xyz[pair]-xyz[o]
        if not -.85 <= (v@w)/(np.linalg.norm(v)*np.linalg.norm(w)) <= .60:
            return None
        groups.append((o,*pair))
        for h in pair:
            if _water_donor(xyz[o],xyz[h],xyz[oxy[1-i]]):
                contacts.append(h)
    if len(contacts)!=1 or contacts[0] not in sites:
        return None
    return groups


def _water_chart(x,groups):
    """Independent O origins, Cayley rotations, two distances and HOH angles."""
    eye=np.eye(3)
    axes=[]
    u=np.zeros((2,9))
    signs=np.array([1.,-1.])
    for i,(o,a,b) in enumerate(groups):
        d=x[[a,b]]-x[o]
        r=np.linalg.norm(d,axis=1)
        v,w=d/r[:,None]
        u[i,:3]=x[o]
        u[i,6:8]=r
        u[i,8]=np.arccos(np.clip(v@w,-1.,1.))
        axes.append((v+w)/np.linalg.norm(v+w))
        axes.append((v-w)/np.linalg.norm(v-w))
    def geometry(q):
        xyz=np.empty_like(x)
        jac=np.zeros((6,3,2,9))
        for i,(o,a,b) in enumerate(groups):
            origin,rot,r=q[i,:3],q[i,3:6],q[i,6:8]
            angle=q[i,8]*.5
            c,s=np.cos(angle),np.sin(angle)
            # R=(I-A/2)^(-1)(I+A/2), dR=(I-A/2)^(-1) dA (I+R)/2.
            left=np.linalg.inv(eye-.5*np.cross(rot,eye).T)
            mat=2*left-eye
            e,f=mat@axes[2*i],mat@axes[2*i+1]
            xyz[o]=origin
            jac[o,:,i,:3]=eye
            for j,t in enumerate((a,b)):
                w=signs[j]
                unit=c*e+w*s*f
                xyz[t]=origin+r[j]*unit
                jac[t,:,i,:3]=eye
                jac[t,:,i,6+j]=unit
                jac[t,:,i,8]=r[j]*.5*(w*c*f-s*e)
                mid=left@(c*axes[2*i]+w*s*axes[2*i+1])
                jac[t,:,i,3:6]=r[j]*left@np.cross(eye,mid).T
        return xyz,jac.reshape((x.size,x.size))
    return u,geometry


def _peroxide_chart(x, indices):
    """Three stretches, two bends and an unwrapped torsion in a body frame."""
    a,b,c,d = indices
    mid = .5*(x[b]+x[c])
    axis = x[c]-x[b]
    length = np.linalg.norm(axis)
    axis = axis/length
    q = [length]
    angles, vectors = [], []
    for v,sign in ((x[a]-x[b],1.), (x[d]-x[c],-1.)):
        r = np.linalg.norm(v)
        q.append(r)
        t = v@axis
        normal = v - t*axis
        size = np.linalg.norm(normal)
        vectors.append(normal/size)
        angles.append(np.arctan2(size,sign*t))
    e,f = vectors
    phi = np.arctan2(np.cross(axis,e)@f,e@f)
    q = np.array(q + angles + [phi])
    # Split the change of torsion equally between the two ends. Overall
    # rotation and translation are arbitrary for this isolated molecule.
    def geometry(p):
        xyz = np.empty_like(x)
        jac = np.zeros((4,3,6))
        t = .5*(p[5]-phi)
        co,si = np.cos(t),np.sin(t)
        for j,(i,k,sign) in enumerate(((a,b,1.),(d,c,-1.))):
            v = vectors[j]
            normal = co*v - sign*si*np.cross(axis,v)
            r = p[1+j]
            cosine,sine = np.cos(p[3+j]),np.sin(p[3+j])
            unit = sign*cosine*axis+sine*normal
            xyz[k] = mid - .5*sign*p[0]*axis
            xyz[i] = xyz[k]+r*unit
            jac[k,:,0] = jac[i,:,0] = -.5*sign*axis
            jac[i,:,1+j] = unit
            jac[i,:,3+j] = r*(cosine*normal-sign*sine*axis)
            jac[i,:,5] = -.5*sign*r*sine*np.cross(axis,normal)
        return xyz,jac.reshape(12,6)
    return q,geometry



def _small_valence(mol):
    """Initial Cartesian inverse metric or ordered HOOH chain, for intact molecules only."""
    from pyscf.data.radii import COVALENT
    xyz = mol.atom_coords()
    z = mol.atom_charges()
    kinds = tuple(sorted(z))
    expected = {(1,1,1,1,6): (9, 4), (1,1,1,6,9): (9, 4),
                (1,1,6,9,9): (9, 4), (1,1,7,9): (6, 3),
                (1,1,1,1,6,6): (9, 3),
                (1,1,6,8): (5, 3), (1,1,8,8): (5, 2)}
    if kinds not in expected:
        return None
    rank, degree = expected[kinds]
    alkene = len(z) == 6
    if alkene:
        # Use the planar rank only near coplanarity, excluding twisted C=C.
        try:
            if np.linalg.svd(xyz-xyz.mean(axis=0), compute_uv=False)[-1] > .15:
                return None
        except np.linalg.LinAlgError:
            return None
    neighbours = [[] for _ in z]
    bonds, bends, weights = [], [], []
    for i in range(len(z)):
        for j in range(i):
            v = xyz[i]-xyz[j]
            length = np.linalg.norm(v)
            ratio = length/(COVALENT[z[i]]+COVALENT[z[j]])
            if ratio < .73:
                return None
            if ratio > 1.25:
                continue
            u = v/length
            row = np.zeros_like(xyz)
            row[i], row[j] = u, -u
            bonds.append(row.ravel())
            neighbours[j].append((i,u,length))
            neighbours[i].append((j,-u,length))
            weights.append(1. if {z[i],z[j]} in ({6,8}, {6}) else 2.5)
    if len(bonds) != len(z)-1:
        return None
    for k, group in enumerate(neighbours):
        center = z[k] in (6,7) or (degree == 2 and z[k] == 8)
        if len(group) != (degree if center else 1):
            return None
        for n,(i,u,length) in enumerate(group):
            for j,v,r in group[:n]:
                c = u@v
                if abs(c) >= .9:
                    return None
                s = np.sqrt(1-c*c)
                row = np.zeros_like(xyz)
                row[i], row[j] = (c*u-v)/(length*s), (c*v-u)/(r*s)
                row[k] = -row[i]-row[j]
                bends.append(row.ravel())
    if degree == 2:
        i,j = np.flatnonzero(z == 8)
        def attached(k):
            return next(idx for idx,_,_ in neighbours[k] if z[idx] == 1)
        return (attached(i),i,j,attached(j))
    b = np.array(bonds+bends)
    try:
        u, s, vh = np.linalg.svd(b, full_matrices=False)
        if s[rank-1] < .15 or (len(s)>rank and s[rank]>.14):
            return None
        vh = vh[:rank]
        plus = (vh.T/s[:rank]) @ u[:,:rank].T
    except np.linalg.LinAlgError:
        return None
    # A tetrahedron has six angles but only five independent bends.
    # Retain one soft out-of-plane mode for formaldehyde and three for
    # ethylene. Pyramidal amines already have full vibrational rank.
    complement = np.eye(xyz.size) - vh.T@vh
    inv = (plus*(weights + [7.]*len(bends)))@plus.T
    if rank < xyz.size-6:
        rigid = np.vstack([np.tile(np.eye(3), (1,len(z))),
                           np.cross(np.eye(3)[:,None], xyz-xyz.mean(axis=0)).reshape(3,-1)])
        q = np.linalg.qr(rigid.T)[0]
        soft = complement-q@q.T
        inv += 6.*soft
    inv += complement
    return .5*(inv+inv.T)



def _valence_metric(mol, gradient):
    """Seed Cartesian BFGS with stretches and bends for a small XHn molecule."""
    z = mol.atom_charges()
    if sorted(z.tolist()) not in ([1,1,8], [1,1,1,7]):
        return None
    center = int(np.argmax(z))
    xyz = mol.atom_coords()
    bonds, bends = [], []
    units = []
    for i in np.flatnonzero(z == 1):
        v = xyz[i]-xyz[center]
        norm = np.linalg.norm(v)
        if not 1.3 < norm < 2.5:
            return None
        u = v/norm
        row = np.zeros_like(xyz)
        row[i], row[center] = u, -u
        bonds.append(row.ravel())
        for j,w,length in units:
            c = u@w
            if abs(c) >= .9:
                return None
            s = np.sqrt(1.-c*c)
            row = np.zeros_like(xyz)
            row[i] = (c*u-w)/(norm*s)
            row[j] = (c*w-u)/(length*s)
            row[center] = -row[i]-row[j]
            bends.append(row.ravel())
        units.append((i,u,norm))
    b = np.array(bonds+bends)
    try:
        # Preserve translations and rotations with unit inverse curvature.
        u, s, vh = np.linalg.svd(b,full_matrices=False)
        if s[-1] < .15:
            return None
        plus = (vh.T/s)@u.T
    except np.linalg.LinAlgError:
        return None
    # Trial inverse stiffnesses for X-H stretching and H-X-H bending
    # (bohr²/Ha and rad²/Ha). They affect the first BFGS metric only.
    weights = [2.]*len(bonds)+[7.]*len(bends)
    inv = np.eye(xyz.size) - vh.T@vh + (plus*weights)@plus.T
    if np.linalg.norm((inv@gradient).reshape(-1,3),axis=1).max() > .35:
        return None
    return .5*(inv+inv.T)


def _radial_inverse(x):
    """Stretch preconditioner based on the magnitude of Coulomb curvature."""
    axis = x[1]-x[0]
    radius = np.linalg.norm(axis)
    u = np.r_[-axis,axis]/(np.sqrt(2.)*radius)
    # Displacing both atoms oppositely doubles the radial curvature.
    return np.eye(6)+(radius**3/4.-1.)*np.outer(u,u)


def _hermite_step(displacement, change, prev, grad):
    """Minimum of the cubic through two accepted energies and slopes."""
    # t=-1 at the previous geometry, t=0 at the new one. Require
    # a locally convex interpolant and a descent direction at t=0.
    a,b = prev@displacement,grad@displacement
    if abs(change)<1.e-10 or b==0:
        return None
    cubic = a+b-2*change
    curvature = 2*(a+2*b-3*change)
    discriminant = curvature**2 - 12*b*cubic
    if curvature<=0 or discriminant<=0:
        return None
    t = -2*b/(curvature+np.sqrt(discriminant))
    # Avoid extrapolation far outside the sampled interval. Recover
    # the Cartesian BFGS step if the force has a transverse component.
    if (np.isfinite(t) and 0<abs(t)<=2 and
            abs(b) >= .99999*np.linalg.norm(displacement)*np.linalg.norm(grad)):
        return t*displacement
    return None


def _bfgs(x, evaluate, accept, steps, initial_metric=None, *, pair=None, chain=None, fluoride=None, mixed=None, tolerance=None):
    """Armijo inverse BFGS. Both step and force limits are Cartesian."""
    if tolerance is None:
        tolerance = TOLERANCE
    eye = np.eye(x.size)
    h = eye.copy()
    use_hermite = False
    proposal = None
    energy, cart = accept(evaluate(x))
    chart = None
    g = cart
    if mixed is not None:
        indices,audit = mixed
        q,chart = _water_fluoride_chart(x,indices)
        _,jac = chart(q)
        g = jac.T@cart
        h = np.diag([25.,1.7,1.7,1.5,5.,85.,85.,15.,15.])
        audit['metric'] = 'water-hf'
    elif fluoride is not None:
        indices,audit = fluoride
        q,chart = _fluoride_chart(x,indices)
        _,jac = chart(q)
        g = jac.T@cart
        # Interfragment stretch, two covalent stretches, two donor
        # slopes and the acceptor bend. No internal coordinate is frozen.
        h = np.diag([35.,1.5,1.5,15.,15.,80.])
        audit['metric'] = 'hf-dimer'
    elif chain is not None:
        indices,audit = chain
        q,chart = _peroxide_chart(x,indices)
        _,jac = chart(q)
        g = jac.T@cart
        # Inverse BFGS scales in bohr²/Ha or rad²/Ha for the soft torsion.
        h = np.diag([2.5,2.,2.,7.,7.,250.])
        audit['metric'] = 'chain'
    elif pair is not None:
        groups,audit = pair
        q,chart = _water_chart(x,groups)
        _,jac = chart(q)
        g = jac.T@cart
        # Initial inverse curvatures in bohr and radians. All translations,
        # rotations, bond lengths and angles remain free on each water.
        h = _water_metric(x,groups) if audit.get('pairTilt') else None
        if h is None:
            audit.pop('pairTilt',None)
            h = np.diag(([18.]*3+[110.]*3+[1.7,1.7,5.])*2)
        if audit.get('pairBend') and not audit.get('pairTilt'):
            # The coupling is stiffer along O--O and for bending the
            # hydrogen bond than for torsion around the same axis.
            # Only precondition the first step. All 18 coordinates remain free.
            axis=x[groups[0][0]]-x[groups[1][0]]
            axis/=np.linalg.norm(axis)
            radial=np.outer(axis,axis)
            for i,(o,a,b) in enumerate(groups):
                j=i*9
                h[j:j+3,j:j+3]-=10.*radial
                other=x[groups[1-i][0]]
                if min(np.linalg.norm(x[t]-other) for t in (a,b)) < 4.35:
                    h[j+3:j+6,j+3:j+6]-=85.*(np.eye(3)-radial)
        audit['metric'] = 'water-pair'
    elif initial_metric is not None:
        candidate = initial_metric(g)
        if candidate is not None:
            h = candidate
            use_hermite = len(g)==6
    for step in range(steps):
        if np.max(abs(cart))<=tolerance:
            break
        p = -(h@g) if proposal is None else proposal
        if chart:
            p *= min(1.,.18/max(np.linalg.norm((jac@p).reshape(-1,3),axis=1).max(),1.e-30))
            trial_q = q+p.reshape(q.shape)
            if mixed is not None:
                restart = (not 4. < trial_q[0] < 7. or np.any(trial_q[1:4]<1.2)
                           or np.any(trial_q[1:4]>2.5) or not .6<trial_q[4]<2.7
                           or np.linalg.norm(trial_q[5:7])>1.5
                           or np.linalg.norm(trial_q[7:9])>.85)
            elif fluoride is not None:
                restart = (not 4. < trial_q[0] < 7. or np.any(trial_q[1:3] < 1.2)
                           or np.any(trial_q[1:3] > 2.5) or np.linalg.norm(trial_q[3:5]) > .85
                           or not .3 < trial_q[5] < 2.3)
            elif chain is not None:
                restart = (not 1.8<trial_q[0]<4. or np.any(trial_q[1:3]<1.)
                           or np.any(trial_q[1:3]>2.7) or np.any(trial_q[3:5]<.45)
                           or np.any(trial_q[3:5]>2.69))
            else:
                restart = (np.max(np.linalg.norm(trial_q[:,3:6],axis=1))>4.
                    or np.any(trial_q[:,6:8]<1.) or np.any(trial_q[:,6:8]>2.7)
                    or np.any(trial_q[:,8]<.6) or np.any(trial_q[:,8]>2.7))
            if restart:
                # Leave this local parametrization before a singularity.
                # Keep the same accepted geometry and remaining step budget.
                chart = None
                h = eye.copy()
                audit['cartesianRestart'] = step+1
                g,p = cart,-cart
        if not chart:
            p *= min(1.,.18/np.max(np.linalg.norm(p.reshape(-1,3),axis=1)))
        for attempt in range(15):
            if chart:
                trial_q = q+p.reshape(q.shape)
                trial,trial_jac = chart(trial_q)
                displacement = np.linalg.norm(trial-x,axis=1).max()
                if displacement>.18:
                    p *= .179/displacement
                    continue
            else:
                trial = x+p.reshape(-1,3)
            if _separated(trial):
                data = evaluate(trial)
                if data[0]['energyHa'] <= energy+1e-4*(g@p):
                    break
                del data
            p *= .5
        else:
            raise ValueError('NEO line search failed. Verify the reference and change the initial geometry.')
        old_energy = energy
        energy, cart = accept(data)
        if use_hermite:
            proposal = _hermite_step(p,energy-old_energy,g,cart)
        del data
        if chart:
            q,jac = trial_q,trial_jac
            grad = jac.T@cart
        else:
            grad = cart
        y = grad-g
        if y@p > 1e-12:
            r = (eye if len(p)==len(eye) else np.eye(len(p)))-np.outer(p,y)/(y@p)
            h = r@h@r.T+np.outer(p,p)/(y@p)
        elif not chart:
            h = eye.copy()
        x,g = trial,grad
    check(np.max(abs(cart))<=tolerance,
          f'NEO optimization did not converge in {steps} steps. Last maximum gradient {np.max(abs(cart)):.6g} Ha/bohr.')


def _reflected_density(mol, density, mapping, signs):
    """Compare the entire reference density, including all off-diagonal terms."""
    sx,sy,sz=signs
    parity={'':1,'x':sx,'y':sy,'z':sz,'xy':sx*sy,'yz':sy*sz,'xz':sx*sz,
            'z^2':1,'x2-y2':1}
    if mol.cart:return False
    labels=mol.ao_labels(fmt=False)
    index={row:i for i,row in enumerate(labels)}
    if len(index)!=len(labels):return False
    phase,permutation=[],[]
    for site,element,shell,component in labels:
        key=(mapping[site],element,shell,component)
        if shell[-1] not in 'spd' or component not in parity or key not in index:
            return False
        phase.append(parity[component])
        permutation.append(index[key])
    return np.max(abs(density[np.ix_(permutation,permutation)]-density*np.outer(phase,phase)))<=1.e-7


def _difference_plan(mol, spec, out, state):
    """Map Cartesian derivatives under axis reflections and isolated two-centre translations.

    Each retained central difference represents one exact sign orbit. Opposing
    signs at a fixed coordinate give zero. No angular or distance binning.
    """
    from itertools import product
    x = mol.atom_coords()
    full = [[(k, 1)] for k in range(x.size)]
    if (not spec.get('gradientSymmetry',True) or
            spec['kind'] not in ('NEO-MP2','NEO-FCI','NEO-CCSD','NEO-CCSD(T)') or
            spec.get('ccVirtuals')):
        return full
    tags = {s['atom']-1:s['isotope'] for s in spec['nuclei']}
    labels = [(mol.atom_symbol(i),tags.get(i)) for i in range(len(x))]
    centers = {p['atom']-1:p for p in out['nuclei']}
    centered = x-x.mean(axis=0)
    group = []
    for signs in product((1,-1),repeat=3):
        transformed = centered*signs
        mapping = np.argmin(np.linalg.norm(transformed[:,None]-centered[None,:],axis=-1),axis=1)
        if (len(set(mapping))!=len(x) or np.max(abs(transformed-centered[mapping]))>1.e-12 or
                any(labels[i]!=labels[j] for i,j in enumerate(mapping))):
            continue
        if signs!=(1,1,1) and not _reflected_density(mol,state['de'],mapping,signs):
            return full
        # Do not enforce a symmetry broken by the computed nuclear state.
        for i,a in centers.items():
            b = centers[mapping[i]]
            if (np.max(abs(np.array(a['offsetA'])*signs-b['offsetA']))>1.e-7 or
                    np.max(abs(np.array(a['covarianceA2'])*np.outer(signs,signs)-b['covarianceA2']))>1.e-8):
                return full
        group.append((mapping,signs))
    two_centres = len(x)==2
    if not group or (len(group)<2 and not two_centres):
        return full
    visited,plan=set(),[]
    for k in range(x.size):
        if k in visited:continue
        i,j=divmod(k,3)
        orbit={(int(3*m[i]+j),s[j]) for m,s in group}
        if two_centres:
            # Moving centre A by +h and translating both centres by -h
            # gives the -h displacement of B, without swapping isotopes.
            # This identity holds at finite h only for a two-centre system.
            orbit |= {(d+3 if d<3 else d-3,-sign) for d,sign in orbit}
        visited.update(d for d,_ in orbit)
        if not any((d,-sign) in orbit for d,sign in orbit):
            plan.append(sorted(orbit))
    return plan


def _mp2_stencil(mol,spec,out):
    # Keep the two-sided displacement and fully converge the clamped
    # reference at each point. The initial guesses may be accelerated.
    if spec['kind']!='NEO-MP2':
        return False
    from pyscf import __version__
    return (__version__=='2.15.1' and not mol.charge and not mol.spin
            and not mol.cart and not mol.symmetry and not mol.has_ecp() and not mol._pseudo
            and mol.natm<=5 and max(mol.atom_charges())<=9
            and spec.get('basis','sto-3g').lower() in ('sto-3g','6-31g')
            and spec.get('nuclearBasis','PB4-D')=='PB4-D' and len(spec['nuclei'])<=4
            and not spec.get('optimize') and spec.get('maxCycle',80)>=24
            and out['mp2']['minGapHa']>.01
            and all(os.environ.get(key,'').lower() not in ('off','false','0') for key in
                    ('AETHER_NEO_MP2_STENCIL','AETHER_NEO_JOINT_GEOMETRY','AETHER_JOINT_NEO')))


def _same_mp2_branch(point,trial,centre):
    # Reject ill-conditioned points and sharp changes of the electronic
    # or nuclear projectors in the co-moving AO basis. This is a guard
    # in addition to the ordinary unmixed verification.
    last=point['reference']['trace'][-1]
    return (last.get('stage')=='full-verification' and point['mp2']['minGapHa']>.01
            and last['nuclearResidual']<1.e-10 and last['electronicGradient']<1.e-10
            and last['deltaDensity']<1.e-10
            and np.array_equal(trial['mf'].mo_occ,centre['mf'].mo_occ)
            and np.max(abs(trial['de']-centre['de']))<.02
            and all(np.max(abs(a-b))<.02 for a,b in zip(trial['dp'],centre['dp'])))


def _central_difference(plus,minus):
    """Subtract before rounding the small correlation into each total."""
    return fsum((*plus,*(-x for x in minus)))/(2*STEP)


def calculate(mol, mf, spec):
    """Use the validated quantum-study request and clamped reference from theory.py."""
    method = spec['kind']
    use_analytic = method in ('NEO-HF','NEO-DFT')
    check(use_analytic or method in ('NEO-MP2','NEO-CCSD','NEO-CCSD(T)','NEO-FCI','NEO-CASCI','NEO-CASSCF'),
          'Only NEO ground-state gradients are available')
    check(not spec.get('optimizeNuclearBasis'), 'Fix the nuclear basis before taking derivatives')
    optimize = spec.get('neoOptimize',False)
    tolerance = spec.get('neoGradientTol',TOLERANCE)
    if 'neoGradientTol' in spec:
        check(method == 'NEO-HF' and optimize and type(tolerance) in (int,float)
              and 3.e-7 <= tolerance <= TOLERANCE, 'Invalid NEO-HF force tolerance')
    steps = spec.get('steps',30)
    check(type(steps) is int and 1<=steps<=60, 'Select 1 to 60 NEO optimization steps')
    if not use_analytic:
        check(mol.natm<=6 and mol.nao<=20,
              'Numerical NEO gradients are limited to 6 atoms and 20 electronic AOs')
    x0 = mol.atom_coords()
    # Trial points still validate the nuclear moments. Only the final
    # accepted point needs the orbital representation and sampled cuts.
    defer_views = optimize and method == 'NEO-HF'
    final_views = []
    templates = {}
    frames = []
    evaluations = 0
    displaced = 0
    result = {}
    # Screened hydrides and singly hydrogen-bonded water pairs.
    # Local to this optimizer invocation, including when a worker runs H then D.
    # Polarized hydrides may also use a Cartesian inverse curvature
    # built from bond and angle derivatives. No coordinates are frozen.
    polarized = spec.get('basis','sto-3g').lower() in ('6-31g**','cc-pvdz')
    # Only the occupied clamped subspace can cross accepted steps. For
    # RKS, each new geometry gets fresh grids, EPC and a full NEO check.
    ks = method == 'NEO-DFT'
    ks_path = (ks and mol.natm in (2,3) and spec.get('basis','sto-3g').lower()=='sto-3g'
               and spec.get('neoDftSolver','auto') == 'auto' and mol.nao<=32
               and os.environ.get('AETHER_NEO_AUTO_KS','').lower() not in ('off','false','0'))
    path = (optimize and (method == 'NEO-HF' or ks_path) and not mol.charge and not mol.spin
            and not spec.get('optimize') and not mol.cart and not mol.symmetry and mol.natm in (2,3,4,5,6)
            and (spec.get('basis','sto-3g').lower() in ('sto-3g','6-31g')
                 or (polarized and mol.nao<=40
                     and os.environ.get('AETHER_NEO_POLAR_DIIS','').lower() not in ('off','false','0')))
            and spec.get('nuclearBasis','PB4-D') == 'PB4-D'
            and spec.get('nuclearMixer','projected') == 'projected'
            and spec.get('maxCycle',80) >= 24 and hasattr(mf,'check_linear_dependency')
            and _isolated_clamped(mf,ks)
            and all(os.environ.get(k,'').lower() not in ('off','false','0') for k in
                    ('AETHER_NEO_OPT_PATH','AETHER_JOINT_NEO','AETHER_NEO_JOINT_GEOMETRY')))
    if path and ks:
        from pyscf import __version__
        path = __version__=='2.15.1' and type(mol) is gto.Mole
    mixed = _water_fluoride(mol,spec) if path else None
    fluoride = _fluoride_pair(mol,spec) if path else None
    groups = _water_pair(mol,spec) if path else None
    valence = None
    if path:
        charges = sorted(mol.atom_charges().tolist())
        if mol.natm == 2:
            # Restrict transfer to short, gapped first-row hydrides.
            from pyscf.data.radii import COVALENT
            span = np.linalg.norm(x0[1]-x0[0])
            path = (charges in ([1,1], [1,3], [1,9]) and (not ks or charges!=[1,1])
                    and .7 <= span / sum(COVALENT[charges]) <= 1.5)
        else:
            if (not ks and mol.nao<=40 and mol.natm in (4,5,6)
                    and os.environ.get('AETHER_OPT_METRIC')!='identity'):
                valence = _small_valence(mol)
            path = mixed is not None or fluoride is not None or valence is not None or groups is not None or charges in ([1,1,8], [1,1,1,7])
    occupied = None
    audit = dict(metric='identity', projected=0, coldRestarts=0,
                 clampedCycles=int(mf.cycles) if path else 0)

    mp2_metric = False
    if (optimize and method=='NEO-MP2' and _isolated_clamped(mf,False)
            and os.environ.get('AETHER_OPT_METRIC')!='identity'):
        charges = sorted(mol.atom_charges().tolist())
        mp2_metric = charges==[1,1,8] and len(spec['nuclei'])==2
        # For isolated first-row hydrides only the stretch has a
        # restoring force at equilibrium. Keep the full Cartesian
        # stencil and the ordinary centre calculation at every step.
        if (charges in ([1,3],[1,9]) and len(spec['nuclei'])==1
                and os.environ.get('AETHER_NEO_MP2_RADIAL','').lower() not in ('0','off','false')):
            from pyscf.data.radii import COVALENT
            span = np.linalg.norm(x0[1]-x0[0])
            mp2_metric = .7 <= span / sum(COVALENT[charges]) <= 1.5

    def initial_metric(g):
        if mp2_metric:
            if not _mp2_stencil(mol,spec,result):
                return None
            if mol.natm==2:
                if mp2_pairs['restartedPairs'] or not mp2_pairs['verifiedPairs']:
                    return None
                audit['metric'] = 'radial'
                return _radial_inverse(x0)
            inv = jobs['_bond_metric'](mol,g)
            if inv is not None:
                audit['metric'] = 'bond'
            return inv
        # At a verified gapped RKS minimum search the same radial trial
        # metric is available as for polarized hydrides. Armijo recomputes
        # all coupled energies and accepted forces on the unchanged grids.
        radial_ks = (ks_path and mol.natm==2 and len(spec['nuclei'])==1
                     and mf.xc in ('pbe0','b3lyp')
                     and os.getenv('AETHER_NEO_KS_RADIAL') != 'off')
        if (occupied is not None and mol.natm==2 and (radial_ks or (not ks and polarized))
                and os.environ.get('AETHER_OPT_METRIC')!='identity'):
            audit['metric'] = 'radial'
            return _radial_inverse(x0)
        if occupied is None or (polarized and valence is None and mol.natm not in (3,4)):
            return None
        if isinstance(valence,np.ndarray):
            if np.linalg.norm((valence@g).reshape(-1,3),axis=1).max() > .35:
                return None
            audit['metric'] = 'valence'
            return valence
        inv = jobs['_bond_metric'](mol,g)
        if inv is None:
            return None
        if polarized:
            inv = _valence_metric(mol,g)
        if inv is not None:
            audit['metric'] = 'valence' if polarized else 'bond'
        return inv

    mp2_pairs = dict(verifiedPairs=0,restartedPairs=0)

    def evaluate(x,mp2_trial=False,space=None):
        nonlocal evaluations
        check(_separated(x), 'Overlapping centres in the NEO gradient calculation')
        if not evaluations:
            m,reference = mol,mf
        else:
            m = mol.set_geom_(x,unit='Bohr',inplace=False)
            reference = None
            guess = space if space is not None else occupied
            if guess is not None:
                reference = _projected_reference(m,spec,guess,audit)
                if reference is None:
                    audit['coldRestarts'] += 1
                else:
                    audit['projected'] += 1
            if reference is None:
                reference = _reference(m,spec)
                if path:
                    audit['clampedCycles'] += int(reference.cycles)
        evaluations += 1
        state = {'_views': [], '_site_templates': templates} if defer_views else {}
        if mp2_trial:
            # No displaced view is returned. Moments and positivity checks
            # still run. S and T depend on isotope and basis only.
            state.update(_mp2_trial=True,_views=[],_site_templates=templates)
        out = neo['calculate'](m,reference,spec,state=state,_geometry=use_analytic or mp2_trial)
        check(out['converged'] and np.isfinite(out['energyHa']), 'NEO energy did not converge')
        if path and _isolated_clamped(reference,ks) and out['trace'][-1].get('stage') == 'full-verification':
            state['occupied'] = reference.mo_coeff[:,reference.mo_occ>0].copy()
        # Reproject the same *clamped* occupied space at both displacements.
        # No density from a neighbouring displacement crosses this boundary.
        # For a single quantum site in 6-31G the extra projection work
        # did not pay back in whole optimizations. Keep MINAO there.
        if (method=='NEO-MP2' and not mp2_trial and _isolated_clamped(reference,False)
                and (len(spec['nuclei'])>1 or spec.get('basis','sto-3g').lower()=='sto-3g')
                and os.environ.get('AETHER_NEO_MP2_PROJECT','').lower() not in ('0','off','false')):
            state['_clamped_occupied'] = reference.mo_coeff[:,reference.mo_occ>0].copy()
        return out,m,state

    def components(x,centre=None):
        nonlocal displaced
        displaced += 1
        # Avoid retaining the displaced SCF or nuclear state across evaluations.
        previous = evaluations
        try:
            space = centre.get('_clamped_occupied') if centre is not None else None
            point,_,trial=evaluate(x,centre is not None,space)
        except (np.linalg.LinAlgError, FloatingPointError, ValueError):
            # A shifted MP2 denominator, for example, can fail before we
            # can inspect the trial gap. Retry the entire pair on the
            # standard path. Input, clamped and ordinary failures propagate.
            if centre is None or evaluations==previous:
                raise
            return None
        if centre is not None and not _same_mp2_branch(point,trial,centre):
            return None
        if method in ('NEO-MP2','NEO-CCSD','NEO-CCSD(T)'):
            return point['reference']['energyHa'],point['correlationHa']
        return (point['energyHa'],)

    def accept(data):
        nonlocal occupied
        out,m,state = data
        if use_analytic:
            g,parts = analytic(state,spec)
            out['gradientTermsHaBohr'] = parts
        else:
            xyz = m.atom_coords()
            g = np.zeros_like(xyz)
            plan = _difference_plan(m,spec,out,state)
            out['differencePlan'] = dict(independentComponents=len(plan),fullComponents=xyz.size,
                                         displacedCalculations=2*len(plan),stepBohr=STEP)
            trial_pairs = _mp2_stencil(m,spec,out)
            for orbit in plan:
                i,sign0 = orbit[0]
                delta = np.zeros_like(xyz)
                delta.flat[i] = STEP
                plus,minus = xyz+delta,xyz-delta
                if trial_pairs:
                    a,b = components(plus,state),components(minus,state)
                    if a is None or b is None:
                        # Never mix solvers across a finite-difference pair.
                        # Count both attempted displacements and both retries.
                        mp2_pairs['restartedPairs'] += 1
                        trial_pairs = False
                    else:
                        mp2_pairs['verifiedPairs'] += 1
                if not trial_pairs:
                    a,b = components(plus),components(minus)
                derivative = _central_difference(a,b)
                for j,sign in orbit:
                    g.flat[j] = sign0*sign*derivative
        check(np.isfinite(g).all(), 'Non-finite NEO gradient')
        if defer_views:
            final_views[:] = state['_views']
        occupied = state.get('occupied')
        largest = float(np.max(abs(g)))
        atoms = geometry(m)
        frames.append(dict(atoms=atoms,energyHa=out['energyHa'],maxGradientHaBohr=largest))
        result.clear()
        result.update(out,atoms=atoms,gradientHaBohr=g.tolist(),maxGradientHaBohr=largest,
                      gradientType='analytic' if use_analytic else 'central-difference',
                      neoOptimized=optimize)
        return out['energyHa'],g.ravel()

    if optimize:
        options = dict(tolerance=tolerance) if 'neoGradientTol' in spec else {}
        if mixed is not None:
            _bfgs(x0,evaluate,accept,steps,mixed=(mixed,audit),**options)
        elif fluoride is not None:
            _bfgs(x0,evaluate,accept,steps,fluoride=(fluoride,audit),**options)
        elif isinstance(valence,tuple):
            _bfgs(x0,evaluate,accept,steps,chain=(valence,audit),**options)
        elif groups is not None:
            if spec.get('basis','sto-3g').lower()=='sto-3g':
                if len(spec['nuclei'])>1:
                    audit['pairBend']=True
                # At a loose force target the flat intermolecular twist
                # can stop in measurably different orientations. Only
                # use this metric for explicitly tight force requests.
                if tolerance<=1.e-6 and os.environ.get('AETHER_NEO_PAIR_TILT','auto')!='off':
                    audit['pairTilt']=True
            _bfgs(x0,evaluate,accept,steps,pair=(groups,audit),**options)
        else:
            _bfgs(x0,evaluate,accept,steps,initial_metric if path or mp2_metric else None,**options)
    else:
        accept(evaluate(x0))
    for view in final_views:
        neo['_density_view'](*view)
    result['neoGeometry'] = dict(frames=frames,evaluations=evaluations,
                                 displacedEvaluations=displaced,
                                 rejectedEvaluations=evaluations-displaced-len(frames),
                                 toleranceHaBohr=tolerance,clampedPreoptimized=spec.get('optimize',False),
                                 acceptedSteps=len(frames)-1,stepBohr=None if use_analytic else STEP,
                                 optimizer='BFGS' if optimize else None,
                                 translationResidualHaBohr=float(np.linalg.norm(np.sum(result['gradientHaBohr'],axis=0))))
    if any(mp2_pairs.values()):
        result['neoGeometry']['mp2Stencil'] = mp2_pairs
        if audit['projected'] or audit['coldRestarts']:
            result['neoGeometry']['mp2Reference'] = dict(
                projected=audit['projected'],coldRestarts=audit['coldRestarts'])
    if optimize:
        if path:
            result['neoGeometry']['clampedPath'] = audit
        if mp2_metric and audit['metric']!='identity':
            result['neoGeometry']['initialMetric'] = audit['metric']
        result['optimized'] = True
        result['warnings'].append('Stationary NEO geometry by gradient tolerance. No minimum or Hessian test.')
    result['warnings'].append('Coordinates of quantum H/D are Gaussian basis centres. See nuclei for the density centroids.')
    if not use_analytic:
        result['warnings'].append('Central differences of converged NEO ground-state energies. Check root continuity and step sensitivity.')
    return result
