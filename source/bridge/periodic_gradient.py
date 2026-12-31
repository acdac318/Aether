"""Fixed-cell analytic derivatives of the discretized periodic NEO energy."""
import math
import os
import numpy as np
from scipy.special import erfc
from scipy import fft


def _weighted_shells(weights,columns):
    n=columns.shape[1]
    out=np.empty(n)
    block=2048
    temp=np.empty((len(columns),block))
    for start in range(0,n,block):
        part=out[start:start+block]
        values=temp[:,:part.size]
        np.multiply(columns[:,start:start+block],weights[:,None],out=values)
        np.add.reduce(values,axis=0,out=part)
    return out


def radial_force(lattice,centers,charges,ids,s2,z,gv,grid,si,ionic,rho,*,density_g=None,shells=None,radial=None):
    grad=np.zeros_like(centers)
    inv=np.linalg.inv(lattice)
    frac=centers@inv
    R=9*math.sqrt(2*max(s2))
    bounds=np.ceil(R*np.linalg.norm(inv,axis=0)+.5).astype(int)
    t=np.stack(np.meshgrid(*[np.arange(-n,n+1) for n in bounds]),axis=-1).reshape(-1,3)
    if shells is None:
        g2=np.einsum('ij,ij->i',gv,gv)
    else:
        g2,which=shells
    if density_g is None:density_g=fft.ifftn(rho.reshape(grid)).ravel()
    # SCF already evaluated expm1 for these exact shells and Gaussian
    # widths. Only the real, unweighted RadialField table is eligible.
    # Preserve the order of the original sum, including for H and D.
    table=None
    if (radial is not None and radial.g2 is g2 and radial.table is not None
            and np.array_equal(radial.widths,-.5*np.asarray(s2))):
        table=radial.table.T
    for i,site in enumerate(ids):
        if table is not None:
            # Stream contiguous shell rows instead of reading one strided
            # column per coefficient. Preserve the order of additions over
            # Gaussian pairs for each shell, including negative weights.
            if 15<=len(table)<=36 and table.shape[1]>=16384:
                kernel=_weighted_shells(z[i],table)
            else:
                kernel=sum(v*column for v,column in zip(z[i],table))
        else:
            kernel=sum(v*np.expm1(-.5*q*g2) for v,q in zip(z[i],s2))
        if shells is not None:kernel=kernel[which]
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


def overlap_cell(cell):
    """Copy the PySCF PBC overlap lattice cutoff without changing the SCF cell."""
    from pyscf.pbc import gto
    overlap=cell.copy(deep=False)
    precision=cell.precision*1.e-6
    overlap.rcut=max(cell.rcut,gto.estimate_rcut(cell,precision))
    overlap.precision=precision
    return overlap


def _overlap_derivative(cell,k):
    """Use the same additional lattice images as PySCF PBC get_ovlp."""
    if not hasattr(cell,'precision'):
        return cell.pbc_intor('int1e_ipovlp',comp=3,kpts=k)
    from pyscf import lib
    return overlap_cell(cell).pbc_intor('int1e_ipovlp',comp=3,kpts=k,pbcopt=lib.c_null_ptr())


def _adjoint_basis(terms,proj,coeff,grid):
    """Consume a private band-projection buffer for all three directions."""
    q,ids,fourier=terms
    # The bilinear AO contraction already conjugated the orbital. The
    # transpose of the inverse FFT is the inverse FFT itself. Grid volume
    # cancels the ng/vol scale. Gather repeated aliases before multiplying
    # by their distinct, unwrapped q vectors, including the Bloch offset.
    nocc=coeff.shape[1]
    packed=np.ascontiguousarray(proj.T).reshape(nocc,*grid)
    field=fft.ifftn(packed,axes=(1,2,3),overwrite_x=True).reshape(nocc,-1)
    # Project only the imaginary part. Keep the unwrapped reciprocal
    # vectors real, and the temporary products inside a bounded tile.
    result=np.zeros((3,len(coeff)))
    for start in range(0,len(ids),4096):
        part=slice(start,start+4096)
        values=field[:,ids[part]].T@coeff.T
        values*=fourier[part]
        result+=q[part].T@np.ascontiguousarray(values.imag)
    return result


def add_basis(cell,k,kw,ao,grid,info,bloch,x,states,check,kinetic_cell=None):
    """Contract each k derivative with all converged states before releasing it."""
    dv=cell.vol/np.prod(grid)
    # Differentiate the same T lattice sum that entered the Hamiltonian.
    tc=cell if kinetic_cell is None else kinetic_cell
    ipt=tc.pbc_intor('int1e_ipkin',comp=3,kpts=k)
    ips=_overlap_derivative(cell,k)
    slices=cell.aoslice_by_atom()[:,2:4]
    adjoint=(1<len(k)<=4 and cell.nao_nr()==3 and len(states)==3
             and 'coefficients' in bloch and math.prod(grid)>=32768
             and all(1<=occ.shape[-1]<=2 for _,occ,_,_ in states)
             and os.getenv('AETHER_BLOCH_FORCE_ADJOINT')!='off')
    rows=(bloch['coefficients'](cell,k,info) if adjoint else
          bloch['evaluate'](cell,k,grid,info,derivatives=True))
    for i,da in enumerate(rows):
        for grad,occ,eps,potential in states:
            check()
            coeff=x[i]@occ[i]
            # dE = Tr[D dT - W dS] + integral(v_eff d rho_AO).
            # The bra-center derivative is minus the nabla integral.
            d=coeff@coeff.conj().T
            w=(coeff*eps[i])@coeff.conj().T
            if adjoint:
                # Produce a private contiguous field per band. Do not
                # overwrite any orbital, potential or AO samples.
                proj=occ[i].T@ao[i].T
                np.conjugate(proj,out=proj)
                proj*=potential[None,:]
                basis=_adjoint_basis(da,proj.T,coeff,grid)
                del proj
            else:
                proj=(ao[i]@occ[i]).conj()*potential[:,None]
                # A single occupied band is an outer product, without a sum.
                weighted=proj*coeff.T if proj.shape[1]==1 else proj@coeff.T
                del proj
                basis=np.zeros((3,cell.nao_nr()))
                for j,v in enumerate(da):
                    basis[j]=np.einsum('ia,ia->a',v,weighted).real*dv
                del weighted,v
            basis-=np.einsum('jia,ai->ji',ipt[i],d).real
            basis+=np.einsum('jia,ai->ji',ips[i],w).real
            for atom,(a,b) in enumerate(slices):
                grad[atom]+=4*kw[i]*basis[:,a:b].sum(axis=1)
        del da


def derivatives(cell,k,kw,ao,grid,info,bloch,x,occ,eps,potential,rho,gv,si,ionic,check,kinetic_cell=None):
    """Single-state route when the additional state buffers do not fit."""
    from pyscf.pbc.gto.ewald_methods import ewald_nuc_grad
    grad=np.array(ewald_nuc_grad(cell),float)
    rho_g=fft.ifftn(rho.reshape(grid)).ravel()
    grad+=np.einsum('ig,gj->ij',(rho_g*si*ionic).imag,gv)
    del rho_g
    add_basis(cell,k,kw,ao,grid,info,bloch,x,[(grad,occ,eps,potential)],check,kinetic_cell)
    return grad


def _force_indices(radial,g2):
    """Recover the full shell map from the Hermitian half, or decline."""
    if not radial.half:
        return radial.which
    nx,ny,nz=radial.grid
    if nz%2==0 or g2 is None or g2.size!=nx*ny*nz:
        return None
    width=nz//2+1
    source=radial.which.reshape(nx,ny,width)
    full=np.empty((nx,ny,nz),dtype=source.dtype)
    full[:,:,:width]=source
    # Inversion maps (i,j,k) to (-i,-j,-k) modulo each axis. Preserve
    # both zero axes and exclude the fixed k=0 plane from the mirror.
    for x in (slice(0,1),slice(1,None)):
        for y in (slice(0,1),slice(1,None)):
            full[x,y,width:]=source[x,y][::-1,::-1,:0:-1]
    index=full.ravel()
    if not np.array_equal(radial.g2[index],g2):
        return None
    return index


class GradientBatch:
    """Only one geometry. Never defer access to an isotope's mutable density or EPC."""
    def __init__(self,cell,g2,radial):
        from pyscf.pbc.gto.ewald_methods import ewald_nuc_grad
        self.ewald=np.array(ewald_nuc_grad(cell),float)
        self.states=[]
        self.outputs=[]
        self.shells=None
        self.radial=None
        if radial is not None:
            index=_force_indices(radial,g2)
            if index is not None:
                self.shells=radial.g2,index
                self.radial=radial if radial.half else None
        if self.shells is None and g2 is not None:
            radii,index=np.unique(g2,return_inverse=True)
            self.shells=radii,index.ravel()

    def capture(self,occ,eps,potential,rho,grid,gv,si,ionic):
        grad=self.ewald.copy()
        rho_g=fft.ifftn(rho.reshape(grid)).ravel()
        grad+=np.einsum('ig,gj->ij',(rho_g*si*ionic).imag,gv)
        self.states.append((grad,occ.copy(),eps.copy(),potential))
        return rho_g

    def finish(self,cell,k,kw,ao,grid,info,bloch,x,ids,check,kinetic_cell=None):
        add_basis(cell,k,kw,ao,grid,info,bloch,x,self.states,check,kinetic_cell)
        for (grad,*_), (res,nuclear,epc) in zip(self.states,self.outputs,strict=True):
            if nuclear is not None:grad+=nuclear
            if epc is not None:grad[ids]+=epc
            res.update(gradientHaBohr=grad.tolist(),gradientType='analytic',
                       translationResidualHaBohr=float(abs(grad.sum(axis=0)).max()))
        self.states.clear()
        self.outputs.clear()


def optimization_controls(p,b):
    opt=p['optimization']
    if not isinstance(opt,dict) or set(opt)-{'isotope','atoms','maxSteps','tolerance','trialIsotopeOnly','initialMetric','stressStep'}:
        raise ValueError('Specify optimization isotope, atoms, maxSteps, tolerance and optional trialIsotopeOnly, initialMetric and stressStep')
    if 'stressStep' in opt:
        h=opt['stressStep']
        if type(h) not in (float,int) or not 1.e-5<=h<=1.e-2:
            raise ValueError('stressStep requires a dimensionless engineering strain from 1e-5 to 1e-2')
        if not (p['device']=='cpu' and p['angular'] is None and p['epc']=='none'
                and p['symmetry']=='time-reversal' and p['aoMode'] in ('auto','reciprocal')
                and p['electronicSolver'] in ('auto','full') and p['gammaKernel'] in ('auto','reference')):
            raise ValueError('stressStep requires CPU radial time-reversal NEO, reciprocal AOs, auto/full solver and no EPC')
    fast=opt.get('trialIsotopeOnly',False)
    if type(fast) is not bool:
        raise ValueError('trialIsotopeOnly must be boolean')
    ids=opt.get('atoms',[])
    isotope=opt.get('isotope')
    tol=opt.get('tolerance',1e-4)
    steps=opt.get('maxSteps',15)
    if not (isotope in ('H','D') and isinstance(ids,list) and ids and
            all(type(n)==int and 1<=n<=len(b['atoms']) for n in ids) and len(ids)==len(set(ids))
            and type(tol) in (float,int) and 1e-6<=tol<=.02 and type(steps)==int and 1<=steps<=60):
        raise ValueError('Choose H or D, distinct movable atom numbers starting at one, 1–60 steps and a valid tolerance')
    if fast and not (p['device']=='cpu' and p['angular'] is None and p['epc']=='none'
                     and b['mesh']==[1,1,1] and steps>=4 and p['symmetry']=='time-reversal'
                     and p['electronicSolver'] in ('auto','full') and p['aoMode'] in ('auto','reciprocal')
                     and p['gammaKernel'] in ('auto','reference')):
        raise ValueError('trialIsotopeOnly requires a CPU radial Gamma optimization without EPC, '
                         'time reversal, auto/full solver, reciprocal gradients and at least 4 steps')
    metric=opt.get('initialMetric','identity')
    if metric not in ('identity','inversion'):
        raise ValueError('initialMetric must be identity or inversion')
    # The inversion secant uses forces only. It does not transport
    # orbitals between k points. Keep multi-k use explicit and bounded.
    if metric=='inversion' and not (len(b['atoms'])==2 and (b['mesh']==[1,1,1]
            or (2<=math.prod(b['mesh'])<=4 and len(ids)==2 and tol<=1.e-6
                and p.get('kineticLattice')=='overlap' and b.get('basis')=='gth-szv'
                and b.get('pseudo')=='gth-pade' and p.get('toleranceHa',1.)<=1.e-9
                and p.get('gammaKernel')=='auto' and p.get('radialMode')=='auto'
                and sorted(a['el'] for a in b['atoms']) in (['H','H'],['H','Li'])))
            and p['device']=='cpu' and p['angular'] is None and p['epc']=='none'
            and p['symmetry']=='time-reversal'):
        raise ValueError('Inversion metric requires a two-site CPU radial cell at Gamma or a supported two-mobile-site overlap k mesh')
    return ids,isotope,tol,steps,fast


def _inversion_scale(pos, lattice, moving, grad):
    """Estimate one positive isotropic secant from a nearby inversion centre.

    In a two-site lattice, relative displacements around a half translation
    are related by inversion. The site is only a curvature hint. Never set
    the coordinates or replace an actual energy or force evaluation.
    """
    delta=pos[moving]-pos[1-moving]
    index=np.rint(2*np.linalg.solve(lattice.T,delta))
    if not np.any(index % 2):
        return None  # coincident sites
    dx=delta-.5*index@lattice
    d=np.linalg.norm(dx)
    norm=np.linalg.norm(grad)
    if not (1.e-8<d<=.25 and norm>0):
        return None
    projection=dx@grad
    if not projection>=.98*d*norm:
        return None
    scale=projection/(norm*norm)
    return float(scale) if 1.<scale<=100. else None


def _bond_metric(pos,lattice,ix,grad,*,rocksalt=False):
    """Inverse BFGS secant from the nearest inversion-related image pair.

    Non-orthogonal cells couple the longitudinal and transverse modes.
    Start with the scalar secant estimate on the unobserved subspace
    and update the measured direction with one positive curvature pair.
    The line search and stopping test use newly calculated forces.
    """
    if len(ix)!=1 or not np.all(np.isfinite(grad)):
        return None,None
    moving=ix[0]
    delta=pos[moving]-pos[1-moving]
    k=np.linalg.solve(lattice.T,delta)
    j=np.rint(2*k)
    if rocksalt:
        # In a mildly strained FCC primitive cell the opposite sublattice
        # differs by half of three odd lattice coordinates. An anisotropic
        # k mesh can rotate the force away from the longitudinal direction.
        gram=lattice@lattice.T
        if (not np.all(j%2) or
                np.max(abs(gram/np.mean(gram.diagonal())-.5*(np.eye(3)+1.)))>.05):
            return None,None
    else:
        if np.count_nonzero(j%2)!=1:
            return None,None
        v=np.linalg.svd(lattice,compute_uv=False)
        if v[-1]<4.5 or v[0]>5.6:
            return None,None
    dx=delta-.5*j@lattice
    r=np.linalg.norm(dx)
    y=np.linalg.norm(grad)
    dot=dx@grad
    if rocksalt:
        if not (1.e-8<r<=.25 and y>0 and dot>=.65*r*y):
            return None,None
    elif not (.25<r<=1. and y>0 and dot>=.85*r*y):
        return None,None
    scale=dot/(y*y)
    if not 1.<scale<=100.:
        return None,None
    q=np.eye(3)-np.outer(dx,grad)/dot
    metric=scale*(q@q.T)+np.outer(dx,dx)/dot
    return float(scale),.5*(metric+metric.T)



def _inversion_metric(pos, lattice, ix, grad, *, bond=False, rocksalt=False):
    """Return the inverse curvature on movable relative modes and the BFGS metric."""
    if len(ix)==1:
        if bond:
            return _bond_metric(pos,lattice,ix,grad,rocksalt=rocksalt)
        scale=_inversion_scale(pos,lattice,ix[0],grad)
        return (scale,scale*np.eye(3)) if scale is not None else (None,None)
    # grad is already in optimizer order. For q=r_a-r_b with fixed midpoint,
    # dE/dq=(g_a-g_b)/2. Avoid this estimate if translation forces compete.
    a,b=grad.reshape(2,3)
    relative=.5*(a-b)
    if not np.isfinite(grad).all() or np.linalg.norm(a+b)>.02*np.linalg.norm(relative):
        return None,None
    if bond:
        scale,h=_bond_metric(pos,lattice,ix[:1],relative,rocksalt=rocksalt)
        if scale is None:
            return None,None
        # In normalized (a-b)/sqrt(2) coordinates the inverse curvature
        # is half its value in q. Keep the midpoint free at unit scale.
        return .5*scale,np.eye(6)+np.kron([[.5,-.5],[-.5,.5]],.5*h-np.eye(3))
    scale=_inversion_scale(pos,lattice,ix[0],relative)
    if scale is None:
        return None,None
    # Moving both ends doubles the response of q. Leave translations at
    # unit scale so BFGS stays positive definite and can move the midpoint.
    scale*=.5
    projector=np.kron([[.5,-.5],[-.5,.5]],np.eye(3))
    return scale,np.eye(6)+(scale-1.)*projector


def _overlap_symmetry(p,b,atoms,mesh,*,stress=False):
    """Only the stress stencil may use the primitive cubic face diagonals.

    A simultaneous Cartesian and lattice-row permutation preserves a matrix
    with zero diagonal and a common positive off-diagonal. This permits the
    ordinary per-axis proof below, never a general Cartesian reflection.
    Keep the plane-search domain diagonal even for very small forces.
    """
    if p.get('kineticLattice')!='overlap': return False
    cell=b['cell']
    primitive=(stress and (p.get('optimization') or {}).get('stressStep',0)>=.0005 and sorted(a['el'] for a in atoms)==['H','Li']
               and cell[0][1]>0. and all(cell[i][j]==(0. if i==j else cell[0][1])
                                         for i in range(3) for j in range(3)))
    return (b.get('mesh')==[1,1,1]
            and p.get('cores')==1 and p.get('symmetry')=='time-reversal'
            and p.get('aoMode') in ('auto','reciprocal')
            and sorted(a['el'] for a in atoms) in (['H','H'],['H','Li'])
            and len(mesh)==3 and all(n%2==1 for n in mesh)
            and (primitive or all(cell[i][j]==0. for i in range(3) for j in range(3) if i!=j))
            and os.getenv('AETHER_OVERLAP_AXES')!='off')


def _strain_axes(p,b,atoms,mesh,center,components,*,mirrors=None):
    """Prove equivalence by an exact permutation of both grid and Cartesian axes.

    Every site must be fixed individually, so atom order, species and quantum
    labels cannot change. Never round a nearly symmetric relaxed structure.
    """
    from itertools import permutations
    # An axis permutation must also preserve the fractional k mesh.
    # On a rank-one mesh only the two singleton directions can swap.
    # For a two-point mesh this fixes Gamma and the boundary point
    # individually, including their weights. No inversion of k is needed.
    gamma = b['mesh']==[1,1,1]
    if sorted(b['mesh'])==[1,1,2]:
        axis=b['mesh'].index(2)
        if (os.getenv('AETHER_TWO_K_AXES')=='off' or center is None
                or center.get('inequivalentK')!=2 or center.get('mesh')!=b['mesh']
                or center.get('fftMesh')!=mesh or p.get('fftMesh')!=mesh
                or not all(n%2==1 for n in mesh) or p['optimization']['stressStep']<.0005
                or center.get('aoEvaluation')!='reciprocal'):
            return {}
        for state in ('clamped','H','D'):
            rows=center.get(state,{}).get('points',[])
            if (len(rows)!=2 or rows[0].get('k')!=[0.,0.,0.]
                    or len(rows[1].get('k',[]))!=3
                    or not math.isclose(abs(rows[1]['k'][axis]),.5,rel_tol=1.e-12)
                    or any(x!=0. for i,x in enumerate(rows[1]['k']) if i!=axis)):
                return {}
    if not gamma and (sorted(b['mesh']) not in ([1,1,2],[1,1,3]) or p.get('kineticLattice')!='overlap'
            or p.get('symmetry')!='time-reversal' or p.get('cores')!=1
            or [a['el'] for a in atoms]!=['Li','H'] or p.get('sites')!=[2]
            or p.get('aoMode') not in ('auto','reciprocal')
            or os.getenv('AETHER_BLOCH_AXES')=='off'):
        return {}
    overlap = _overlap_symmetry(p,b,atoms,mesh,stress=True)
    if (center is None or len(atoms)!=2 or (gamma and 'kineticLattice' in p and not overlap)
            or any(atom['el'] not in ('H','Li') for atom in atoms)
            or p['angular'] is not None or p['epc']!='none' or p['device']!='cpu'
            or p['electronicSolver'] not in ('auto','full') or p['gammaKernel']!='auto'
            or p['radialMode']!='auto' or p['pairMode']!='auto' or p['bareHydrogen']
            or b['basis']!='gth-szv' or b['pseudo']!='gth-pade' or b['xc']!='lda,vwn'
            or any(k in p for k in ('edgeMesh','experimentalFFT','translationRepeat'))
            or p['toleranceHa']>1.e-9 or p['optimization']['stressStep']>.002
            or os.getenv('AETHER_STRAIN_AXES')=='off'
            or not all(center[k]['gapEV']>2. for k in ('clamped','H','D'))):
        return {}
    lattice=b['cell']
    axes=range(3)
    xyz='xyz'
    maps={}
    for perm in permutations(axes):
        if (perm==(0,1,2) or any(mesh[i]!=mesh[perm[i]] or b['mesh'][i]!=b['mesh'][perm[i]] for i in axes)
                or any(lattice[i][j]!=lattice[perm[i]][perm[j]] for i in axes for j in axes)
                or any(a[xyz[i]]!=a[xyz[perm[i]]] for a in atoms for i in axes)):
            continue
        order=''.join(xyz[i] for i in perm)
        for i,src in enumerate(components):
            dest=''.join(sorted(order[xyz.index(c)] for c in src))
            if dest in components[i+1:] and (dest not in maps or
                    components.index(maps[dest]['source'])>i):
                maps[dest]=dict(source=src,axes=order)
    # S F(+h) S = F(-h) for engineering shear if S flips exactly
    # one of its axes. A diagonal lattice is unchanged up to row signs,
    # the periodic grid is permuted by i -> -i mod n, and *each* site
    # must stay fixed without wrapping or rounding. Only reflect the
    # independent shear representatives, never a copied destination.
    if (mirrors is not None and (not maps or overlap) and gamma and p.get('cores')==1
            and p.get('symmetry')=='time-reversal' and p.get('aoMode') in ('auto','reciprocal')
            and sorted(a['el'] for a in atoms) in (['H','H'],['H','Li'])
            and all(lattice[i][j]==0. for i in axes for j in axes if i!=j)
            and os.getenv('AETHER_STRAIN_MIRROR')!='off'):
        for label in components:
            if label not in maps and label[0]!=label[1]:
                for c in label:
                    if all(a[c]==0. for a in atoms):
                        mirrors[label]=c
                        break
    return maps


def _cell_stress(p,b,atoms,mesh,solve,start,*,center=None):
    """Central energy derivatives at fixed fractional positions, tensile positive."""
    import time
    from copy import deepcopy
    t0=time.perf_counter()
    lattice=np.array(b['cell'],float)
    positions=np.array([[a[key] for key in 'xyz'] for a in atoms])
    volume=abs(float(np.linalg.det(lattice)))
    # One Hartree in eV (bands.py), one eV/angstrom^3 in GPa.
    factor=27.211386245981*160.2176634/volume
    states=('clamped','H','D')
    components=('xx','yy','zz','yz','xz','xy')
    mirrors={}
    maps=_strain_axes(p,b,atoms,mesh,center,components,mirrors=mirrors)
    cycles=dict.fromkeys(states,0)
    records=[]
    def energy(strain):
        if time.perf_counter()-start>p['maxSeconds']:
            raise TimeoutError('Periodic NEO exceeded maxSeconds during the stress check')
        f=np.eye(3)+strain
        moved=[dict(el=a['el'],**dict(zip('xyz',xyz))) for a,xyz in zip(atoms,(positions@f).tolist())]
        cell=(lattice@f).tolist()
        job=deepcopy(p)
        job.update(optimization=None,gradient=False,fftMesh=list(mesh),aoMode='reciprocal')
        job['bands'].update(atoms=moved,cell=cell)
        result=solve(job,dict(b,atoms=moved,cell=cell),start)
        if (result.get('converged') is not True or result.get('fftMesh')!=mesh
                or result.get('mesh')!=b['mesh'] or result.get('aoEvaluation')!='reciprocal'):
            raise ValueError('Stress requires converged energies on identical FFT and k meshes')
        values={}
        for key in states:
            row=result.get(key,{})
            e=row.get('energyHa')
            if type(e) not in (float,int) or not math.isfinite(e) or not row.get('trace'):
                raise ValueError('Incomplete paired energy for stress')
            cycles[key]+=len(row['trace'])
            values[key]=float(e)
        return values
    for h in (p['optimization']['stressStep'],p['optimization']['stressStep']/2):
        energies={}
        stress={key:np.zeros((3,3)) for key in states}
        for label in components:
            i,j=('xyz'.index(c) for c in label)
            strain=np.zeros((3,3))
            # Engineering shear gamma_xy corresponds to eps_xy=eps_yx=gamma_xy/2.
            strain[i,j]+=h*.5
            strain[j,i]+=h*.5
            if label in maps:
                # Preserve both signs at each step and all three Hamiltonians.
                copied=energies[maps[label]['source']]
                minus,plus=copied['minus'].copy(),copied['plus'].copy()
            else:
                minus=energy(-strain)
                plus=minus.copy() if label in mirrors else energy(strain)
            energies[label]=dict(minus=minus,plus=plus)
            for key in states:
                stress[key][i,j]=stress[key][j,i]=(plus[key]-minus[key])*factor/(2*h)
        records.append(dict(step=h,energiesHa=energies,tensorGPa={k:v.tolist() for k,v in stress.items()}))
    change={k:float(abs(stress[k]-records[0]['tensorGPa'][k]).max()) for k in states}
    return dict(fixedFractionalPositions=True,tensilePositive=True,stressConvergence='unresolved',
                volumeA3=volume,fftMesh=mesh,mesh=b['mesh'],estimates=records,
                tensorGPa=records[-1]['tensorGPa'],maxStepDifferenceGPa=change,
                pressureGPa={k:float(-v.trace()/3) for k,v in stress.items()},
                scfCycles=cycles,geometrySolves=4*(len(components)-len(maps))-2*len(mirrors),
                seconds=time.perf_counter()-t0,**(dict(axisReuse=maps) if maps else {}),
                **(dict(mirrorReuse=mirrors) if mirrors else {}))


def _hydrogen_axis(pos,lattice,moving):
    """Find two isolated H pairs and the mobile site's bond in bohr."""
    # With shortest singular value >= 5 bohr any vector below 2.4
    # has fractional norm < .5. Rounding cannot miss such an image,
    # including in a skew cell. Never infer a bond across a tie.
    if (pos.shape!=(4,3) or not np.isfinite(pos).all() or not np.isfinite(lattice).all()
            or not 0<=moving<4 or np.linalg.svd(lattice,compute_uv=False)[-1]<5.):
        return None
    x=np.linalg.solve(lattice.T,pos.T).T
    df=x[:,None]-x[None,:]
    dr=(df-np.rint(df))@lattice
    dist=np.linalg.norm(dr,axis=2)
    np.fill_diagonal(dist,np.inf)
    near=dist<2.4
    if not np.all(near.sum(axis=1)==1) or not np.all((dist[near]>=1.25)&(dist[near]<=1.9)):
        return None
    j=int(np.flatnonzero(near[moving])[0])
    return j,dr[moving,j]


def _axis_inverse(v,g):
    """Initial inverse curvature parallel and perpendicular to one H-H bond."""
    r2=float(v@v)
    # Use the unscaled H-H stretch constant from the molecular model
    # Hessian and a softer angular scale (half the bend constant).
    # Each transverse displacement is r times an angular displacement.
    along=1./.45
    across=r2/.075
    inv=across*np.eye(3)+(along-across)*np.outer(v,v)/r2
    inv=.5*(inv+inv.T)
    length=np.linalg.norm(inv@g)
    if not 1.e-5<length<=1.:
        return None
    factor=float(min(1.,.25/length))
    return factor*inv, factor*along, factor*across


def _independent_pair_metric(axes, grad):
    """Two disjoint H-H stretches. Keep all six Cartesian variables free."""
    blocks = [_axis_inverse(v,g) for (_,v),g in zip(axes,grad.reshape(2,3))]
    if any(block is None for block in blocks):
        return None
    # Rescale together, keeping both radial inverse curvatures equal.
    metric = np.zeros((6,6))
    across = []
    for i,(m,along,bend) in enumerate(blocks):
        slot = slice(3*i,3*i+3)
        metric[slot,slot] = m/along
        across.append(bend/along)
    along = float(min(1./.45,.25/np.linalg.norm(metric@grad)))
    if along <= .5:
        return None
    return along*metric, dict(initialMetric='pair-axes',initialInverseScale=along,
                             initialBondPartners=[j+1 for j,_ in axes],
                             initialTransverseScales=[along*c for c in across])


def _mobile_pair_metric(axis, grad):
    """Two mobile ends of one bond in the field of the other fixed pair."""
    # Orthogonal channels q± = (x1 ± x2)/sqrt(2). The relative
    # coordinate length is sqrt(2) q-, so its inverse curvature is
    # half the single-end model. The centre moves against the other
    # pair. Retain an isotropic soft scale and all three centre DOFs.
    g1,g2 = grad.reshape(2,3)
    if not 1.e-5 < np.linalg.norm(g1+g2) <= .05:
        return None
    block = _axis_inverse(axis,(g1-g2)*.5)
    if block is None:
        return None
    inv,stretch,bend = block
    centre = bend*np.eye(3)
    direct = .5*centre+.25*inv
    cross = .5*centre-.25*inv
    metric = np.block([[direct,cross],[cross,direct]])
    length = np.linalg.norm(metric@grad)
    if not 1.e-5 < length <= 1.:
        return None
    factor = float(min(1.,.25/length))
    along = .5*stretch*factor
    if along <= .5:
        return None
    return factor*metric,dict(initialMetric='mobile-pair',initialInverseScale=along,
                              initialTransverseScale=bend*.5*factor,
                              initialCentreScale=bend*factor)


def _measured_inverse(s,y):
    """Self-scaled inverse BFGS on the first measured relative secant."""
    if s.shape != y.shape or s.shape not in ((3,),(6,)) or not (
            np.isfinite(s).all() and np.isfinite(y).all()):
        return None
    pair = len(s)==6
    if pair:
        # Work in orthonormal relative coordinates. Leave translation
        # free and at unit scale even when both sites can move.
        if (np.linalg.norm(s[:3]+s[3:]) > .01*np.linalg.norm(s)
                or np.linalg.norm(y[:3]+y[3:]) > .01*np.linalg.norm(y)):
            return None
        s = (s[:3]-s[3:])/np.sqrt(2.)
        y = (y[:3]-y[3:])/np.sqrt(2.)
    curvature = float(s@y)
    if not (1.e-5 < np.linalg.norm(s) <= .25 and np.linalg.norm(y)>1.e-6
            and curvature > .5*np.linalg.norm(s)*np.linalg.norm(y)):
        return None
    scale = float(curvature/(y@y))
    if not 1.<scale<=100.:
        return None
    q = np.eye(3)-np.outer(s,y)/curvature
    inv = scale*(q@q.T)+np.outer(s,s)/curvature
    if pair:
        inv = np.eye(6)+np.kron([[.5,-.5],[-.5,.5]],inv-np.eye(3))
    inv = .5*(inv+inv.T)
    e = np.linalg.eigvalsh(inv)
    if e[0]<.1 or e[-1]>300.:
        return None
    return scale,inv


def _secant_state(r,b,p):
    return (r.get('converged') is True and r.get('aoEvaluation')=='reciprocal'
            and r.get('mesh')==b['mesh'] and r.get('fftMesh')==p['fftMesh']
            and all(st.get('metallic') is False and st.get('gradientType')=='analytic'
                    and np.shape(st.get('gradientHaBohr'))==(len(b['atoms']),3)
                    and np.isfinite(st['gradientHaBohr']).all()
                    and np.isfinite(st.get('energyHa',np.nan))
                    and st.get('translationResidualHaBohr',np.inf)<1.e-8
                    for st in (r.get(tag,{}) for tag in ('clamped','H','D'))))


def _face_pair(p,b,ids,fast):
    # Require exact input symmetry before any angstrom / bohr conversion.
    opt=p['optimization']
    if (fast or ids!=[2] or sorted(b.get('mesh',[]))!=[1,1,2]
            or 'initialMetric' in opt or 'stressStep' not in opt
            or p.get('toleranceHa')!=1.e-10 or not p.get('fftMesh')
            or len(set(p['fftMesh']))!=1 or min(p['fftMesh'])<51
            or os.getenv('AETHER_FACE_STEP')=='off'):
        return None
    cell=b['cell']
    pair=''.join(c for c,n in zip('xyz',b['mesh']) if n==1)
    a,b0=pair
    if (cell[0][1]<=0. or any(cell[i][j]!=(cell[0][1] if i!=j else 0.)
            for i in range(3) for j in range(3))
            or any(x[a]!=x[b0] for source in (p['bands'],b) for x in source['atoms'])):
        return None
    return pair


def _face_witness(p,b,atoms,result,pair):
    if not _secant_state(result,b,p):
        return None
    axes=_strain_axes(p,b,atoms,result['fftMesh'],result,('xx','yy','zz'))
    if len(axes)!=1 or axes.get(pair[1]*2,{}).get('source')!=pair[0]*2:
        return None
    i,j=map('xyz'.index,pair)
    raw={k:result[k]['gradientHaBohr'] for k in ('clamped','H','D')}
    if any(abs(v[i]-v[j])>1.e-12 for forces in raw.values() for v in forces):
        return None
    return raw


def optimize(p,b,solve,bohr):
    from copy import deepcopy
    from scipy.optimize import minimize
    import time
    ids,isotope,tol,steps,fast=optimization_controls(p,b)
    ix=np.array(ids)-1
    start=time.perf_counter()
    pos=np.array([[a[t] for t in 'xyz'] for a in b['atoms']])/bohr
    history=[]
    current={}
    reflected_steps=[]
    axis_steps=[]
    face=_face_pair(p,b,ids,fast)
    face_steps=[]
    counts=dict(clamped=0,H=0,D=0)
    evaluations=0
    def evaluate(v,*,full=False):
        nonlocal evaluations,face
        coords=pos.copy()
        coords[ix]=v.reshape(-1,3)
        atoms=[dict(el=a['el'],x=float(r[0]),y=float(r[1]),z=float(r[2])) for a,r in zip(b['atoms'],coords*bohr)]
        job=deepcopy(p)
        job['bands']['atoms']=atoms
        job['optimization']=None
        job['gradient']=True
        # The deadline covers the entire optimization, not each SCF separately.
        options={'trial_isotope':isotope} if fast and not full else {}
        result=solve(job,{**b,'atoms':atoms},start,**options)
        evaluations+=1
        for key in counts:
            state=result.get(key,{})
            counts[key]+=len(state.get('trace',()))+state.get('relaxDiscardedCycles',0)
        if options:
            counts['clamped']+=result.get('_clampedCycles',0)
        if full and (result.get('converged') is not True or any(
                np.shape(result.get(k,{}).get('gradientHaBohr'))!=pos.shape
                or not np.isfinite(result[k]['gradientHaBohr']).all()
                or not math.isfinite(result[k]['energyHa']) for k in ('clamped','H','D'))):
            raise ValueError('Incomplete final paired isotope calculation')
        state=result[isotope]
        g=np.array(state['gradientHaBohr'])[ix].ravel()
        frame=dict(atoms=atoms,energyHa=state['energyHa'],maxGradientHaBohr=float(abs(g).max()))
        if full:
            previous=current['result'][isotope]
            if (not math.isclose(state['energyHa'],previous['energyHa'],rel_tol=0,abs_tol=p['toleranceHa'])
                    or not np.allclose(state['gradientHaBohr'],previous['gradientHaBohr'],rtol=0,atol=1e-10)):
                raise ValueError('Isotope optimization failed the final paired force check')
            history[-1]=frame
        else:
            history.append(frame)
        current.update(x=v.copy(),result=result)
        # Keep BFGS in the exact exchange symmetry of a two-point mesh.
        # Test every trial, including rejected steps. Drop symmetry permanently
        # on loss of the proof. Never modify input or optimizer coordinates,
        # or any physical derivative. Preserve the infinity norm exactly.
        if face is not None:
            forces=_face_witness(p,b,atoms,result,face)
            if forces is None:
                face=None
            else:
                face_steps.append(dict(evaluation=len(history),axes=face,gradientHaBohr=forces))
                if frame['maxGradientHaBohr']>tol:
                    i,j=map('xyz'.index,face)
                    g[i]=g[j]=g[i] if abs(g[i])>=abs(g[j]) else g[j]
        # Preserve equivalent Cartesian axes for the search direction only.
        # The exact sites, state checks, and all three measured gradients
        # must support this symmetry. Neither geometry nor forces used for
        # convergence are rounded. No restriction is imposed on later steps.
        if (not fast and len(ix)==1 and frame['maxGradientHaBohr']>tol
                and 'stressStep' in p['optimization'] and 'initialMetric' not in p['optimization']
                and p.get('fftMesh') is not None
                # The tighter SCF branch must stay disjoint from the Gamma
                # bond metric, which consumes the original trial gradient.
                and (p.get('toleranceHa')==1.e-9 or
                     (p.get('toleranceHa')==1.e-10 and min(p['fftMesh'])<55
                      and result['fftMesh']==p['fftMesh']))
                and p.get('kineticLattice')=='overlap' and b['mesh']==[1,1,1]
                and b['cell'][0][1]>0. and _secant_state(result,b,p)
                and os.getenv('AETHER_AXIS_STEP')!='off'):
            axes=_strain_axes(p,b,atoms,result['fftMesh'],result,('xx','yy','zz'))
            if len(axes)==2:
                forces=np.asarray([result[k]['gradientHaBohr'] for k in ('clamped','H','D')])
                if np.max(np.ptp(forces,axis=2))<=1.e-12 and np.ptp(g)>0.:
                    axis_steps.append(dict(evaluation=len(history),gradientHaBohr=g.tolist()))
                    g[:]=g[np.argmax(abs(g))]
            elif (len(axes)==1 and p['toleranceHa']==1.e-10 and len(set(result['fftMesh']))==1
                  and np.ptp(g)>1.e-12 and os.getenv('AETHER_AXIS_PAIR_STEP')!='off'):
                # Exactly one exchange leaves the grid, primitive cell and
                # every site fixed. The remaining coordinate stays independent.
                dest,proof=next(iter(axes.items()))
                pair=proof['source'][0]+dest[0]
                i,j=map('xyz'.index,pair)
                forces=np.asarray([result[k]['gradientHaBohr'] for k in ('clamped','H','D')])
                if g[i]!=g[j] and np.max(abs(forces[:,:,i]-forces[:,:,j]))<=1.e-12:
                    axis_steps.append(dict(evaluation=len(history),gradientHaBohr=g.tolist(),axes=pair))
                    g[i]=g[j]=g[i] if abs(g[i])>=abs(g[j]) else g[j]
        # A roundoff transverse force can destroy a reflection plane in
        # the first BFGS step. Symmetrize only the search derivative at
        # exactly invariant coordinates. Keep the full Cartesian forces
        # in the SCF output and in every stopping test, including the last.
        if (p.get('kineticLattice')=='overlap' and not fast and len(ix)==1
                and frame['maxGradientHaBohr']>tol
                and 'stressStep' in p['optimization'] and 'initialMetric' not in p['optimization']
                and result['fftMesh']==p.get('fftMesh')
                and p.get('fftMesh') is not None
                and os.getenv('AETHER_STRAIN_MIRROR')!='off'
                and os.getenv('AETHER_STRAIN_AXES')!='off'
                and os.getenv('AETHER_PLANE_STEP')!='off'
                and _overlap_symmetry(p,b,atoms,result['fftMesh'])):
            mirrors={}
            _strain_axes(p,b,atoms,result['fftMesh'],result,('yz','xz','xy'),mirrors=mirrors)
            if mirrors:
                forces=np.asarray([result[k]['gradientHaBohr'] for k in ('clamped','H','D')])
                for j,c in enumerate('xyz'):
                    if all(a[c]==0. for a in atoms) and np.max(np.abs(forces[:,:,j]))<=1.e-12:
                        if g[j]!=0.:
                            reflected_steps.append(dict(evaluation=len(history),axis=c,forceHaBohr=float(g[j])))
                            g[j]=0.
        return state['energyHa'],g
    x0=pos[ix].ravel()
    options=dict(maxiter=steps,gtol=tol)
    coupled=False
    scale=None
    initial=None
    objective=evaluate
    if p['optimization'].get('initialMetric')=='inversion':
        import scipy
        if np.lib.NumpyVersion(scipy.__version__)>='1.12.0':
            initial=evaluate(x0)
            lattice=np.asarray(b['cell'])/bohr
            scale,metric=_inversion_metric(pos,lattice,ix,initial[1])
            # A long approach to a half translation can take many nearly
            # transverse BFGS steps in a skew two-site hydrogen lattice.
            # Keep the ordinary scalar metric for nearby starts. Require
            # a tight force test because the transverse modes can be soft.
            if (scale is None and len(p.get('sites',[]))==2
                    and tol<=1.e-6 and not fast and p.get('radialMode')=='auto'
                    and p.get('aoMode') in ('auto','reciprocal')
                    and p.get('electronicSolver') in ('auto','full')
                    and b.get('basis')=='gth-szv' and all(a['el']=='H' for a in b['atoms'])
                    and not p.get('bareHydrogen') and b.get('pseudo')=='gth-pade'
                    and p.get('gammaKernel')=='auto' and p.get('toleranceHa',1.)<=1.e-10
                    and os.environ.get('AETHER_BOND_METRIC')!='off'):
                scale,metric=_inversion_metric(pos,lattice,ix,initial[1],bond=True)
                coupled=scale is not None
            elif (scale is None and b.get('mesh',[1,1,1])!=[1,1,1]
                    and sorted(a['el'] for a in b['atoms'])==['H','Li']
                    and os.environ.get('AETHER_BOND_METRIC')!='off'):
                scale,metric=_inversion_metric(pos,lattice,ix,initial[1],bond=True,rocksalt=True)
                coupled=scale is not None
            if scale is not None:
                options['hess_inv0']=metric
    # A relative force at a short displacement from an inversion centre
    # gives one vector secant. Keep a free midpoint and a full line search.
    rocksalt = (len(pos)==2 and len(ix) in (1,2) and not fast and steps>=6
                and p['optimization'].get('initialMetric')!='identity' and tol<=1.e-6
                and p.get('device')=='cpu' and p.get('cores')==1 and p.get('epc')=='none'
                and p.get('angular') is None and p.get('symmetry')=='time-reversal'
                and p.get('aoMode') in ('auto','reciprocal') and not p.get('experimentalFFT')
                and p.get('gammaKernel')=='auto' and p.get('radialMode')=='auto'
                and p.get('electronicSolver') in ('auto','full') and not p.get('bareHydrogen')
                and p.get('sites')==[2] and b.get('mesh')==[1,1,1] and 'edgeMesh' not in p
                and b.get('basis')=='gth-szv' and b.get('pseudo')=='gth-pade'
                and [a['el'] for a in b['atoms']]==['Li','H']
                and p.get('toleranceHa')==1.e-10 and p.get('maxCycles',0)>=40
                and p.get('fftMesh') is not None and min(p['fftMesh'])>=55
                and all(n%2 for n in p['fftMesh']) and b.get('precision',1.)<=1.e-5
                and all(1.90<=l<=2.15 for l in np.linalg.norm(b['cell'],axis=1)/np.sqrt(2.))
                and os.getenv('AETHER_GAMMA_BOND')!='off' and os.getenv('AETHER_BOND_METRIC')!='off')
    gamma_start=None
    if rocksalt:
        import scipy
        if np.lib.NumpyVersion(scipy.__version__)>='1.12.0':
            if initial is None:
                initial=evaluate(x0)
            first_result=current['result']
            if (_secant_state(first_result,b,p) and max(abs(initial[1]))>tol
                    and all(first_result[k].get('gapEV',0.)>2. for k in ('clamped','H','D'))):
                scale0,metric=_inversion_metric(pos,np.asarray(b['cell'])/bohr,ix,initial[1],
                                               bond=True,rocksalt=True)
                if scale0 is not None:
                    options['hess_inv0']=metric
                    scale=scale0
                    coupled=True
                    gamma_start=initial[1].reshape(-1,3).tolist()
    axis_info=None
    if (len(pos)==4 and len(ix) in (1,2) and not fast and steps>=8 and tol<=1.e-6
            and 'initialMetric' not in p['optimization'] and b.get('mesh')==[1,1,1]
            and p.get('device')=='cpu' and p.get('cores')==1 and p.get('epc')=='none'
            and p.get('symmetry')=='time-reversal' and p.get('angular') is None
            and p.get('aoMode') in ('auto','reciprocal') and p.get('gammaKernel')=='auto'
            and p.get('radialMode')=='auto' and p.get('electronicSolver') in ('auto','full')
            and b.get('basis')=='gth-szv' and b.get('pseudo')=='gth-pade'
            and not p.get('bareHydrogen') and 'kineticLattice' not in p and 'edgeMesh' not in p
            and not p.get('experimentalFFT') and p.get('fftMesh') is not None
            and p.get('toleranceHa',1.)<=1.e-9 and sorted(p.get('sites',[]))==[1,2,3,4]
            and all(a['el']=='H' for a in b['atoms'])
            and os.getenv('AETHER_BOND_METRIC')!='off'):
        import scipy
        lattice=np.asarray(b['cell'])/bohr
        axes=[_hydrogen_axis(pos,lattice,i) for i in ix]
        shared = (len(ix)==2 and all(a is not None and a[0]==j for a,j in zip(axes,ix[::-1])))
        if ((shared or all(a is not None and a[0] not in ix for a in axes))
                and np.lib.NumpyVersion(scipy.__version__)>='1.12.0'):
            initial=evaluate(x0)
            r=current['result']
            if _secant_state(r,b,p) and all(r[t].get('gapEV',0.)>2. for t in counts):
                if len(ix)==2:
                    proposal=(_mobile_pair_metric(axes[0][1],initial[1]) if shared else
                              _independent_pair_metric(axes,initial[1]))
                    if proposal is not None:
                        options['hess_inv0'],axis_info=proposal
                        if shared:
                            axis_info['initialBondPartners']=ids[::-1]
                else:
                    axis=axes[0]
                    inv=_axis_inverse(axis[1],initial[1])
                    if inv is not None:
                        options['hess_inv0']=inv[0]
                        axis_info=dict(initialMetric='pair-axis',initialBondPartner=axis[0]+1,
                                       initialInverseScale=inv[1],initialTransverseScale=inv[2])
    if initial is not None:
        # A rejected metric must still reuse the initial SCF for BFGS.
        def objective(v):
            if len(history)==1 and np.array_equal(v,x0):
                return initial
            return evaluate(v)
    measured = None
    start_secant = (scale is None and not fast and steps>=6 and tol<=1.e-6
                      and p['optimization'].get('initialMetric')!='identity'
                      and p.get('device')=='cpu' and p.get('epc')=='none'
                      and p.get('angular') is None and p.get('symmetry')=='time-reversal'
                      and p.get('aoMode') in ('auto','reciprocal')
                      and len(p.get('sites',[]))==1 and p['sites'][0] in ids
                      and p.get('kineticLattice')=='overlap' and 2<=math.prod(b['mesh'])<=4
                      and b.get('basis')=='gth-szv' and b.get('pseudo')=='gth-pade'
                      and sorted(a['el'] for a in b['atoms'])==['H','Li']
                      and p.get('toleranceHa',1.)<=1.e-9 and p.get('fftMesh') is not None
                      and p.get('gammaKernel')=='auto' and p.get('radialMode')=='auto'
                      and p.get('electronicSolver') in ('auto','full')
                      and os.getenv('AETHER_NEO_SECANT')!='off')
    if start_secant:
        import scipy
        start_secant=np.lib.NumpyVersion(scipy.__version__)>='1.12.0'
    if start_secant:
        first = objective(x0)
        start_secant = (_secant_state(current['result'],b,p)
                         and 1.e-4<np.linalg.norm(first[1])<=.05)
        # For a two-point face mesh, the force need not be collinear
        # with the displacement from the inversion-related image pair.
        # Use that pair only to precondition the very first BFGS direction.
        # No trial is snapped or accepted without the full line search.
        if (start_secant and face is not None and face_steps
                and os.getenv('AETHER_FACE_BOND')!='off'
                and os.getenv('AETHER_BLOCH_BOND')!='off'
                and os.getenv('AETHER_BOND_METRIC')!='off'):
            value,metric=_bond_metric(pos,np.asarray(b['cell'])/bohr,ix,first[1],rocksalt=True)
            if value is not None:
                eig=np.linalg.eigvalsh(metric)
                if eig[0]>=.1 and eig[-1]<=300. and np.linalg.norm(metric@first[1])<=.1:
                    scale=value
                    options['hess_inv0']=metric
                    coupled=True
                    start_secant=False
        # One mobile light site and a fixed heavy site. Use the relative
        # secant directly (no factor of two) only on a gapped, nearly
        # rocksalt cell. Every trial still goes through the full line search.
        if (start_secant and ids==[2] and [a['el'] for a in b['atoms']]==['Li','H']
                and sorted(b['mesh'])==[1,1,3] and p.get('cores')==1
                and 'initialMetric' not in p['optimization'] and not p.get('bareHydrogen')
                and all(current['result'][k].get('gapEV',0.)>2. for k in ('clamped','H','D'))
                and os.getenv('AETHER_BLOCH_BOND')!='off'):
            scale,metric=_bond_metric(pos,np.asarray(b['cell'])/bohr,ix,first[1],rocksalt=True)
            if scale is not None:
                options['hess_inv0']=metric
                coupled=True
                start_secant=False
        def objective(v):
            if len(history)==1 and np.array_equal(v,x0):
                return first
            return evaluate(v)
    if not start_secant:
        sol=minimize(objective,x0,jac=True,method='BFGS',options=options)
    else:
        # Retain the standard line search and the first accepted step.
        # Restart with the actual secant and spend only the remaining steps.
        sol=minimize(objective,x0,jac=True,method='BFGS',options=dict(options,maxiter=1))
        if sol.nit==1 and np.array_equal(sol.x,current['x']):
            previous = sol
            pair = None
            if (np.max(abs(previous.jac))>tol and _secant_state(current['result'],b,p)
                    and previous.fun < first[0]-10*p['toleranceHa']):
                pair = _measured_inverse(previous.x-x0,previous.jac-first[1])
            if pair is not None:
                measured,options['hess_inv0'] = pair
            options['maxiter'] -= previous.nit
            def continued(v):
                if np.array_equal(v,current['x']) and np.array_equal(v,previous.x):
                    return previous.fun,previous.jac
                return evaluate(v)
            sol=minimize(continued,previous.x,jac=True,method='BFGS',options=options)
            sol.nit += previous.nit
            sol.nfev += previous.nfev-1
    if not np.array_equal(sol.x,current['x']):evaluate(sol.x)
    # A rejected last line search can leave current at a different geometry.
    # Compare the full replay with a trial at precisely the returned point.
    if fast:evaluate(sol.x,full=True)
    result=current['result']
    result['geometry']=dict(isotope=isotope,movableAtoms=ids,steps=int(sol.nit),evaluations=history,
                            scfCycles=counts,geometrySolves=evaluations,
                            rejectedTrials=max(0,int(getattr(sol,'nfev',len(history)))-1-int(sol.nit)),
                            initialMetric='inversion' if scale is not None else 'identity',
                            initialInverseScale=scale if scale is not None else 1.,
                            converged=bool(history[-1]['maxGradientHaBohr']<=tol),targetHaBohr=tol,
                            message=str(sol.message),initial=p['bands']['atoms'])
    if gamma_start is not None:
        result['geometry']['gammaBondGradientHaBohr']=gamma_start
    if face_steps:
        result['geometry']['faceSearch']=face_steps
    if axis_steps:
        result['geometry']['axisSearch']=axis_steps
    if reflected_steps:
        result['geometry']['planeSearch']=reflected_steps
    if axis_info is not None:result['geometry'].update(axis_info)
    if measured is not None:
        result['geometry']['measuredInverseScale']=measured
    if coupled:
        result['geometry']['initialScaleSubspace']='relative-bond-secant' if len(ix)==2 else 'bond-secant'
    elif scale is not None and len(ix)==2:
        result['geometry']['initialScaleSubspace']='relative'
    if fast:result['geometry'].update(trialIsotopeOnly=True,pairedFinalCheck=True)
    if not result['geometry']['converged']:
        result['warnings'].insert(0,'Geometry not converged. The reported SCF is at the last accepted geometry.')
    elif 'stressStep' in p['optimization']:
        result['stress']=_cell_stress(p,b,history[-1]['atoms'],result['fftMesh'],solve,start,center=result)
        result['elapsedSeconds']=time.perf_counter()-start
        result['warnings'].append('Stress is a fixed-fractional-coordinate finite difference at the selected geometry. Check strain and basis convergence before interpreting cell equilibrium.')
    return result
