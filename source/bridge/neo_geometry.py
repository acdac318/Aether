"""Ground-state NEO derivatives and a Cartesian optimizer for the local bridge.

Classical point charges and quantum basis centres are independent coordinates.
An H/D centre translates its electronic AOs, its one-centre nuclear AOs and
its EPC quadrature together. It is not the expectation value of its position.
"""
from pathlib import Path
import runpy

import numpy as np
from pyscf import dft, gto, scf
from pyscf.scf.jk import get_jk

neo = runpy.run_path(str(Path(__file__).with_name('multicomponent.py')))
check = neo['check']
geometry = runpy.run_path(str(Path(__file__).with_name('jobs.py')))['geometry']
TOLERANCE = 3e-5    # Ha/bohr, maximum component
STEP = .001         # bohr, central differences of post-HF energies


def _pair_ip(left, right, dm):
    """Bra spatial derivative contracted before storage with the right density."""
    return get_jk((left,left,right,right), dm, 'ijkl,lk->ij',
                  intor='int2e_ip1_sph', comp=3, aosym='s2kl')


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
        re = np.maximum(0,np.einsum('gi,gi->g',ao@de,ao))
        rp = np.maximum(0,np.einsum('gi,gi->g',pn@dp,pn))
        _, fprime = neo['_epc17_functional'](re*rp,functional=site_epc)
        ip = mol.eval_gto('GTOval_ip_sph',coords[sl])
        factor = -2*weights[sl]*fprime*rp
        deriv += np.einsum('xgi,gi->xi',ip,factor[:,None]*(ao@de))
    return _rows(mol,deriv)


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
    grad = mf.nuc_grad_method()
    if hasattr(grad,'grid_response'):
        grad.grid_response = True
    parts = dict(electronicPointReference=grad.grad_elec())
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
    for n,(p,site,d) in enumerate(zip(ps,sites,dp)):
        pn = p['mol']
        # Translation of a one-centre basis leaves S_p and T_p invariant.
        # For every two-body potential the derivative on the translated
        # partner is minus the sum of the first partner's AO derivatives.
        with mol.with_rinv_origin(xyz[site]):
            v = mol.intor('int1e_iprinv',comp=3)
        relative('removePointAttraction',site,
                 _rows(mol,-2*np.einsum('xij,ij->xi',v,de)))
        relative('electronQuantum',site,
                 _rows(mol,2*np.einsum('xij,ij->xi',_pair_ip(mol,pn,d),de)))
        for j in classical:
            with pn.with_rinv_origin(xyz[j]):
                ip = pn.intor('int1e_iprinv',comp=3)
            pair('quantumClassical',site,j,-2*z[j]*np.einsum('xij,ij->x',ip,d))
        for j in range(n):
            ip = _pair_ip(pn,ps[j]['mol'],dp[j])
            pair('quantumRepulsion',site,sites[j],-2*np.einsum('xij,ij->x',ip,d))
        if state['grids']:
            epc = _epc_gradient(mol,p,state['grids'][n],de,d,spec.get('epc','epc17-2'))
            relative('epc',site,epc)
    total = sum(parts.values())
    check(np.linalg.norm(total.sum(axis=0))<2e-6,
          'NEO gradient violates translational invariance. Check the SCF and integration grid.')
    return total,{key:a.tolist() for key,a in parts.items()}


def _reference(mol, spec):
    mf = (dft.RKS(mol,xc=spec.get('method','pbe0').lower())
          if spec['kind']=='NEO-DFT' else scf.RHF(mol))
    mf.conv_tol = 1e-11
    mf.max_cycle = 100
    mf.chkfile = None
    mf.kernel()
    check(mf.converged, 'Clamped reference failed. No NEO gradient accepted.')
    return mf


def _separated(x):
    return np.min(np.linalg.norm(x[:,None]-x[None,:],axis=-1)+np.eye(len(x)))>.45


def _bfgs(x, evaluate, accept, steps):
    """Bounded displacement, Armijo backtracking, inverse BFGS on accepted steps."""
    eye = np.eye(x.size)
    h = eye.copy()
    energy, g = accept(evaluate(x))
    for step in range(steps):
        if np.max(abs(g))<=TOLERANCE:
            break
        p = -(h@g)
        p *= min(1.,.18/np.max(np.linalg.norm(p.reshape(-1,3),axis=1)))
        for attempt in range(15):
            trial = x+p.reshape(-1,3)
            if _separated(trial):
                data = evaluate(trial)
                if data[0]['energyHa'] <= energy+1e-4*(g@p):
                    break
                del data
            p *= .5
        else:
            raise ValueError('NEO line search failed. Verify the reference and change the initial geometry.')
        energy, grad = accept(data)
        del data
        y = grad-g
        if y@p > 1e-12:
            r = eye-np.outer(p,y)/(y@p)
            h = r@h@r.T+np.outer(p,p)/(y@p)
        else:
            h = eye.copy()
        x,g = trial,grad
    check(np.max(abs(g))<=TOLERANCE,
          f'NEO optimization did not converge in {steps} steps. Last maximum gradient {np.max(abs(g)):.6g} Ha/bohr.')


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
    """Map Cartesian derivatives only under isotope-preserving axis reflections.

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
    if len(group)<2:
        return full
    visited,plan=set(),[]
    for k in range(x.size):
        if k in visited:continue
        i,j=divmod(k,3)
        orbit={(int(3*m[i]+j),s[j]) for m,s in group}
        visited.update(d for d,_ in orbit)
        if not any((d,-sign) in orbit for d,sign in orbit):
            plan.append(sorted(orbit))
    return plan


def calculate(mol, mf, spec):
    """Use the validated quantum-study request and clamped reference from theory.py."""
    method = spec['kind']
    use_analytic = method in ('NEO-HF','NEO-DFT')
    check(use_analytic or method in ('NEO-MP2','NEO-CCSD','NEO-CCSD(T)','NEO-FCI','NEO-CASCI','NEO-CASSCF'),
          'Only NEO ground-state gradients are available')
    check(not spec.get('optimizeNuclearBasis'), 'Fix the nuclear basis before taking derivatives')
    optimize = spec.get('neoOptimize',False)
    steps = spec.get('steps',30)
    check(type(steps) is int and 1<=steps<=60, 'Select 1 to 60 NEO optimization steps')
    if not use_analytic:
        check(mol.natm<=6 and mol.nao<=20,
              'Numerical NEO gradients are limited to 6 atoms and 20 electronic AOs')
    x0 = mol.atom_coords()
    frames = []
    evaluations = 0
    result = {}

    def evaluate(x):
        nonlocal evaluations
        check(_separated(x), 'Overlapping centres in the NEO gradient calculation')
        if not evaluations:
            m,reference = mol,mf
        else:
            m = mol.set_geom_(x,unit='Bohr',inplace=False)
            reference = _reference(m,spec)
        evaluations += 1
        state = {}
        out = neo['calculate'](m,reference,spec,state=state)
        check(out['converged'] and np.isfinite(out['energyHa']), 'NEO energy did not converge')
        return out,m,state

    def accept(data):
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
            for orbit in plan:
                i,sign0 = orbit[0]
                delta = np.zeros_like(xyz)
                delta.flat[i] = STEP
                eplus = evaluate(xyz+delta)[0]['energyHa']
                eminus = evaluate(xyz-delta)[0]['energyHa']
                for j,sign in orbit:
                    g.flat[j] = sign0*sign*(eplus-eminus)/(2*STEP)
        check(np.isfinite(g).all(), 'Non-finite NEO gradient')
        largest = float(np.max(abs(g)))
        atoms = geometry(m)
        frames.append(dict(atoms=atoms,energyHa=out['energyHa'],maxGradientHaBohr=largest))
        result.clear()
        result.update(out,atoms=atoms,gradientHaBohr=g.tolist(),maxGradientHaBohr=largest,
                      gradientType='analytic' if use_analytic else 'central-difference',
                      neoOptimized=optimize)
        return out['energyHa'],g.ravel()

    if optimize:
        _bfgs(x0,evaluate,accept,steps)
    else:
        accept(evaluate(x0))
    result['neoGeometry'] = dict(frames=frames,evaluations=evaluations,
                                 toleranceHaBohr=TOLERANCE,clampedPreoptimized=spec.get('optimize',False),
                                 acceptedSteps=len(frames)-1,stepBohr=None if use_analytic else STEP,
                                 optimizer='BFGS' if optimize else None,
                                 translationResidualHaBohr=float(np.linalg.norm(np.sum(result['gradientHaBohr'],axis=0))))
    if optimize:
        result['optimized'] = True
        result['warnings'].append('Stationary NEO geometry by gradient tolerance. No minimum or Hessian test.')
    result['warnings'].append('Coordinates of quantum H/D are Gaussian basis centres. See nuclei for the density centroids.')
    if not use_analytic:
        result['warnings'].append('Central differences of converged NEO ground-state energies. Check root continuity and step sensitivity.')
    return result
