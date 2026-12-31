"""Conservative CAS memory preflight shared by molecular PySCF workflows."""
import math
from contextlib import contextmanager
from functools import lru_cache
from pathlib import Path
import runpy


@lru_cache(maxsize=1)
def _surface_seed():
    """Use the existing indexed atomic records when packaged with the worker."""
    file = Path(__file__).with_name("aether_scf.py")
    if file.is_file() and file.with_name("scf_control.py").is_file():
        return runpy.run_path(str(file)).get("_indexed_minao")


@contextmanager
def surface_reference(mf):
    """One fixed-geometry RHF + multiroot calculation. Never share a density.

    The active orbitals change during the macroiterations, the AO Hamiltonian
    and overlap do not. Return private copies as in an independent build.
    """
    import pyscf
    from pyscf import gto, scf
    fixed = mol = mf.mol
    if (pyscf.__version__ != "2.15.1" or type(mf) is not scf.hf.RHF
            or type(mol) is not gto.Mole or mol._ecp or mol._pseudo
            or mol.symmetry or mol.cart or mol.nao > 192
            or any(name in vars(mf) for name in ("get_hcore","get_ovlp","get_init_guess"))
            or 2*8*mol.nao**2 > .01*mol.max_memory*1.e6):
        yield None
        return

    def cached(build):
        value = None
        def matrix(mol=None):
            nonlocal value
            if mol is not None and mol is not fixed:
                return build(mol)
            if value is None:
                value = build(fixed)
            # Preserve storage order as well as elements. Changing an F-order
            # matrix to C order can change the rounding in later products.
            return value.copy(order="K")
        return matrix

    seed = _surface_seed() if not mol.charge else None
    dm = seed(mf) if seed else None
    mf.get_hcore = cached(mf.get_hcore)
    mf.get_ovlp = cached(mf.get_ovlp)
    try:
        yield dm
    finally:
        del mf.get_hcore, mf.get_ovlp




def estimate(orbitals, electrons, spin, memory_mb, *, roots=1, mode='casci', nao=None):
    if (any(type(x) is not int for x in (orbitals,electrons,spin,roots)) or
            not (orbitals>0 and electrons>0 and 0<=spin<=electrons and
                 electrons+spin<=2*orbitals and (electrons-spin)%2==0 and roots>0)):
        raise ValueError('Check CAS spin, active electrons, orbitals and root count')
    a=orbitals
    up,down=(electrons+spin)//2,(electrons-spin)//2
    m=nao if nao is not None else a
    if not math.isfinite(memory_mb) or not 0<memory_mb<=16777216:
        raise ValueError('Provide the CAS memory budget in MB')
    # Reject implausible dimensions before allocating large integers.
    if 8*a**4>memory_mb*1.e6:
        raise ValueError('Active-space integral tensor alone exceeds requested memory')
    na,nb=math.comb(a,up),math.comb(a,down)
    dim=na*nb
    states=dim-(math.comb(a,up+1)*math.comb(a,down-1) if down else 0)
    if roots>states:
        raise ValueError(f'Only {states} spin-compatible roots in this CAS')
    # Real Davidson, CI intermediates, link tables, MO transform, AO matrices.
    links=16*(na*up*(a-up+1)+nb*down*(a-down+1))
    words=(36+10*roots)*dim+32*m*m+4*m*m*a*a+8*a**4+8*roots**2
    if mode.lower()=='nevpt2':
        words+=10*a**6
    memory=((words*8+links)*5+3999999)//4000000
    if memory>memory_mb:
        raise ValueError(f'CAS({electrons},{a}) has {dim} determinants and needs about {memory} MB. '
                         'Increase memory or choose a smaller active space.')
    if max(na,nb)>=2**31:
        raise ValueError('PySCF string addresses overflow 32 bits')
    return dict(determinants=dim,spinStates=states,ciVectorBytes=8*dim,
                estimatedMB=memory,roots=roots)


def weights(values):
    if (not isinstance(values,(list,tuple)) or len(values)<2 or
            not all(type(w) in (float,int) and 0<w<=1 for w in values) or
            abs(math.fsum(values)-1)>1.e-10):
        raise ValueError('Provide two or more positive state weights summing to one')
    return [float(w) for w in values]


def solve(scf, orbitals, electrons, indices, *, mode, conv_tol, max_cycle,
          state_weights=None, initial_mo=None):
    import numpy as np
    from pyscf import fci, mcscf
    spin=scf.mol.spin
    w=weights(state_weights) if state_weights else []
    if w and (spin or mode!='casscf'):
        raise ValueError('Weighted SA-CASSCF here requires a singlet reference')
    info=estimate(orbitals,electrons,spin,scf.max_memory,roots=len(w) or 1,
                  mode=mode,nao=scf.mol.nao_nr())
    core=(scf.mol.nelectron-electrons)//2
    size=scf.mo_coeff.shape[1]
    if core<0 or core+orbitals>size or scf.mol.nelectron!=2*core+electrons:
        raise ValueError('CAS does not fit the available MOs or electron count')
    ids=indices or list(range(core+1,core+orbitals+1))
    if len(set(ids))!=orbitals or len(ids)!=orbitals or min(ids)<1 or max(ids)>size:
        raise ValueError('Provide one distinct 1-based MO index per active orbital')
    solver=(mcscf.CASCI if mode=='casci' else mcscf.CASSCF)(
        scf,orbitals,((electrons+spin)//2,(electrons-spin)//2))
    if w:
        solver.fcisolver=fci.direct_spin0.FCI(scf.mol)
        solver=solver.state_average_(w)
    solver.conv_tol=min(conv_tol,1.e-9)
    solver.fcisolver.conv_tol=min(solver.conv_tol,1.e-11)
    solver.fcisolver.max_cycle=max_cycle
    if mode!='casci':
        solver.max_cycle_macro=max_cycle
    solver.chkfile=None
    solver.kernel(initial_mo if initial_mo is not None else solver.sort_mo(ids,base=1))
    if not np.all(solver.converged) or not np.isfinite(solver.e_tot):
        raise RuntimeError('CAS solver failed to converge')
    ci=list(solver.ci) if w else [solver.ci]
    energies=np.asarray(solver.e_states if w else [solver.e_tot],dtype=float)
    if (energies.shape!=(len(w) or 1,) or len(ci)!=len(energies) or
            not np.isfinite(energies).all() or np.any(np.diff(energies)<-1.e-8) or
            abs(energies@(w or [1.])-solver.e_tot)>1.e-8):
        raise RuntimeError('Missing, disordered or inconsistent CAS energies')
    if w:
        flat=np.asarray(ci).reshape(len(w),-1)
        if np.max(abs(flat@flat.T-np.eye(len(w))))>1.e-6:
            raise RuntimeError('CAS roots are not orthonormal')
    roots=[]
    for i,c in enumerate(ci):
        s2=float(fci.spin_op.spin_square0(c,orbitals,solver.nelecas)[0])
        if not math.isfinite(s2) or abs(s2-spin*(spin+2)/4)>1.e-4:
            raise ValueError('CAS root spin differs from the specified multiplicity')
        dm=fci.direct_spin1.make_rdm1(c,orbitals,solver.nelecas)
        occupation=np.linalg.eigvalsh(dm)[::-1]
        if (not np.isfinite(occupation).all() or abs(occupation.sum()-electrons)>1.e-6
                or occupation[-1]<-1.e-6 or occupation[0]>2.000001):
            raise RuntimeError('Invalid active density for CAS root')
        roots.append(dict(root=i+1,energyHa=float(energies[i]),weight=w[i] if w else 1.,
                          spinSquare=s2,occupations=occupation.tolist()))
    dm=solver.fcisolver.make_rdm1(solver.ci,orbitals,solver.nelecas)
    vals,rot=np.linalg.eigh(dm)
    row=dict(electrons=electrons,orbitals=orbitals,indices=ids,
             occupations=vals[::-1].tolist(),spinSquare=sum(r['weight']*r['spinSquare'] for r in roots),
             energy=float(solver.e_tot),correction=0.,resources=info)
    if w:
        row.update(stateWeights=w,stateRoots=roots)
    return solver,row
