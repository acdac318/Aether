"""Independent PySCF calculations. Accept only the fixed JSON cases on stdin."""
import json, os, sys
for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','BLIS_NUM_THREADS','OMP_THREAD_LIMIT'):
    os.environ[key]='1'
import numpy as np
import pyscf
from pyscf import gto, scf, mp
from time import perf_counter

def spin_frame(mol, mf):
    """Choose a representative using only PySCF's spin density and geometry."""
    if mol.natm != 2 or mol._bas[:,1].max() > 1:
        return None
    from scipy.spatial.transform import Rotation
    dm=np.asarray(mf.make_rdm1())
    xyz=mol.atom_coords()
    n=xyz[1]-xyz[0]
    n/=np.linalg.norm(n)
    equal=mol.atom_symbol(0)==mol.atom_symbol(1)
    if equal and n[2-np.argmax(abs(n[::-1]))]<0:
        n=-n
    with mol.with_common_orig(xyz.mean(axis=0)):
        moment=np.einsum('xij,ji->x',mol.intor_symmetric('int1e_r',comp=3),dm[0]-dm[1])
    axial=n@moment
    invert=bool(equal and axial< -1e-7)
    u=moment-n*axial
    if invert:u=-u
    rot=np.eye(3)
    if np.linalg.norm(u)>1e-7:
        target=np.eye(3)[np.argmin(abs(n))]
        angle=np.arctan2(n@np.cross(u,target),u@target)
        rot=Rotation.from_rotvec(angle*n).as_matrix()
    elif not equal or abs(axial)<=1e-7:
        return None
    transform=np.eye(mol.nao)
    for i,label in enumerate(mol.ao_labels()):
        if label.rstrip().endswith('px'):
            transform[i:i+3,i:i+3]=-rot if invert else rot
    if invert:transform=np.roll(transform,mol.nao//2,axis=0)
    return transform@dm@transform.T,dict(invert=invert,axis=n.tolist(),moment=moment.tolist())

def reference_states(mol,first,ro):
    """Independent dense real rotation Hessian and exponential orbital updates."""
    from pyscf.soscf.newton_ah import gen_g_hop_rohf,gen_g_hop_uhf
    from scipy.linalg import expm
    def fresh():
        f=scf.ROHF(mol) if ro else scf.uhf.UHF(mol)
        f.chkfile=None
        f.direct_scf=False
        f.conv_tol=1e-12
        f.conv_tol_grad=1e-10
        f.max_cycle=100
        return f

    def inspect(mf):
        g,hop,_=(gen_g_hop_rohf if ro else gen_g_hop_uhf)(
            mf,mf.mo_coeff,mf.mo_occ,with_symmetry=False)
        if not len(g):return None,None
        # The reference dimensions are small. Diagonalize ALL physical
        # rotations independently of the Davidson subspace used by Aether.
        h=2*np.array([hop(v) for v in np.eye(len(g))])
        levels,vec=np.linalg.eigh((h+h.T)*.5)
        return levels,vec[:,0]
    def rotate(mf,x):
        if ro:
            occ=mf.mo_occ
            k=np.zeros((mol.nao,mol.nao))
            k[occ[:,None]<occ[None,:]]=x
            return mf.make_rdm1(mf.mo_coeff@expm(k-k.T),occ)
        out=[]
        for i,count in enumerate(mol.nelec):
            k=np.zeros((mol.nao,mol.nao))
            m=(mol.nao-count)*count
            k[count:,:count]=x[:m].reshape(mol.nao-count,count)
            x=x[m:]
            c=(mf.mo_coeff[i]@expm(k-k.T))[:,:count]
            out.append(c@c.T)
        return np.array(out)

    def settle(guess):
        f=fresh()
        f.max_cycle=65
        f.kernel(dm0=guess)
        if f.converged:return f
        # Reset the history, retaining the current occupied subspace and
        # the original unshifted gradient and energy thresholds.
        for _ in range(5):
            trial=fresh()
            trial.max_cycle=22
            trial.kernel(dm0=f.make_rdm1())
            if trial.converged:return trial
            f=trial
        delayed=fresh()
        delayed.diis_start_cycle=10
        delayed.kernel(dm0=guess)
        if delayed.converged:return delayed
        # Where plain DIIS cycles, minimize with PySCF's second-order
        # driver from the same rotated occupied subspace.
        second=fresh().newton()
        second.kernel(dm0=guess)
        if second.converged:
            f=fresh()
            f.kernel(dm0=second.make_rdm1())
            if f.converged:return f
        warm=fresh()
        warm.diis=False
        warm.level_shift=.1
        warm.max_cycle=1300
        warm.kernel(dm0=f.make_rdm1())
        f=fresh()
        f.diis=False
        f.max_cycle=400
        f.kernel(dm0=warm.make_rdm1())
        return f

    trial=fresh()
    trial.conv_tol_grad=1e-8
    trial.kernel()
    best=first
    trace=[]
    # A preliminary solution may be a saddle even when the tight calculation
    # already found a minimum on one side. Resolve both sides independently.
    current=trial if trial.converged else first
    for level in range(4):
        eig,v=inspect(current)
        if eig is None:break
        row=dict(energy=float(current.e_tot),s2=float(current.spin_square()[0]),
                 lowestHa=float(eig[0]),negative=int(np.count_nonzero(eig< -1e-5)),branches=[])
        trace.append(row)
        if eig[0]>=-1e-5 or level==3:break
        candidates=[]
        for sign in (-1,1):
            for angle in (.67,.18,.06):
                t=settle(rotate(current,sign*angle*v))
                row['branches'].append(dict(sign=sign,angle=angle,converged=bool(t.converged),
                    energy=float(t.e_tot) if t.converged else None,
                    spinSquared=float(t.spin_square()[0]) if t.converged else None,
                    charges=t.mulliken_pop(verbose=0)[1].tolist() if t.converged else None))
                if t.converged and t.e_tot < current.e_tot-1e-9:
                    candidates.append(t)
                    break
        if not candidates:break
        current=min(candidates,key=lambda f:f.e_tot)
        if current.e_tot<best.e_tot:best=current
    oriented=spin_frame(mol,best)
    frame={}
    if oriented is not None:
        seed,info=oriented
        solution=settle(seed)
        delta=float(solution.e_tot-best.e_tot)
        drift=float(np.max(abs(solution.make_rdm1()-seed)))
        keep=bool(solution.converged and abs(delta)<=1e-9 and drift<=1e-6)
        frame['frame']=dict(info,energyChangeHa=delta,maxDensityChange=drift,accepted=keep)
        if keep:best=solution
    if current is not best:
        eig,_=inspect(best)
        if eig is not None:trace.append(dict(energy=float(best.e_tot),lowestHa=float(eig[0]),
            negative=int(np.count_nonzero(eig< -1e-5)),s2=float(best.spin_square()[0]),branches=[]))
    return best,dict(space='real_internal',algorithm='PySCF dense orbital Hessian',trace=trace,**frame,
                     originalEnergy=float(first.e_tot),originalSpinSquared=float(first.spin_square()[0]))

def evaluate(inp):
    # Both programs receive the same nuclear positions in bohr and use the same
    # dipole conversion. Do not initialize PySCF with the solution being tested.
    xyz=[(a['el'],np.array([a['x'],a['y'],a['z']])/0.529177210544) for a in inp['atoms']]
    mol=gto.M(atom=xyz,unit='Bohr',charge=inp['charge'],spin=inp['multiplicity']-1,
              basis=inp['basisSet'],cart=False,verbose=0)
    ro=inp['method']=='rohf'
    unrestricted=inp['method']=='uhf' or ro
    def solver():
        return scf.ROHF(mol) if ro else scf.uhf.UHF(mol) if unrestricted else scf.RHF(mol)
    # scf.UHF dispatches one-electron systems to HF1e. Its empty-spin
    # eigenvalues are those of h_core. Compare the same UHF Fock operator.
    mf=solver()
    mf.conv_tol=1e-12
    mf.conv_tol_grad=1e-10
    mf.max_cycle=160
    mf.chkfile=None
    mf.kernel()
    attempts=[]
    if not mf.converged:
        attempts.append('Initial SCF did not converge in 160 cycles. Restarted with second-order SCF.')
        dm0=mf.make_rdm1()
        mf=mf.newton()
        mf.conv_tol=1e-12
        mf.conv_tol_grad=1e-10
        mf.max_cycle=100
        mf.kernel(dm0=dm0)
        if not mf.converged:
            attempts.append('Second-order restart failed. Retried from atomic and core guesses.')
            # Keep the lowest independently converged state. No Aether
            # quantities are visible to the reference process.
            solutions=[]
            for guess in ('atom','1e'):
                def fresh():
                    f=solver()
                    f.chkfile=None
                    f.direct_scf=False
                    f.conv_tol=1e-12
                    f.conv_tol_grad=1e-10
                    return f
                trial=fresh()
                trial.init_guess=guess
                trial.level_shift=.4
                trial.max_cycle=100
                trial.kernel()
                dm0=trial.make_rdm1()
                for step in range(10):
                    final=fresh()
                    final.max_cycle=24
                    final.kernel(dm0=dm0)
                    dm0=final.make_rdm1()
                    if final.converged:break
                plain=not final.converged
                if plain:
                    # Near-degenerate UHF can stagnate under DIIS. Discard its
                    # history, then verify the unshifted physical Fock matrix.
                    warm=fresh()
                    warm.diis=False
                    warm.level_shift=.12
                    warm.max_cycle=2400
                    warm.kernel(dm0=trial.make_rdm1())
                    final=fresh()
                    final.diis=False
                    final.max_cycle=200
                    final.kernel(dm0=warm.make_rdm1())
                attempts.append(dict(guess=guess,unshiftedCyclesOf24=step+1,plainRestart=plain,converged=bool(final.converged),
                                     energy=float(final.e_tot) if final.converged else None))
                if final.converged:solutions.append(final)
            if not solutions:
                raise ValueError('Initial, second-order and alternative guesses failed')
            mf=min(solutions,key=lambda f:f.e_tot)
    state=None
    if unrestricted and mol.spin and mol.nelec[1]:
        mf,state=reference_states(mol,mf,ro)
    corr=0.0
    if inp['method']=='mp2':
        corr=float(mp.MP2(mf,frozen=0).kernel(with_t2=False)[0])
    elif inp['method'] not in ('uhf','rhf','rohf'):
        raise ValueError('Unexpected method')
    dm=mf.make_rdm1()
    if dm.ndim==3: dm=dm.sum(axis=0)
    eps,occ=map(np.asarray,(mf.mo_energy,mf.mo_occ))
    if ro:
        eps=np.stack((eps,eps))
        occ=np.stack((occ>0,occ>1)).astype(int)
    charges=mf.mulliken_pop(mol,dm,verbose=0)[1] if not unrestricted else mf.mulliken_pop(mol,mf.make_rdm1(),verbose=0)[1]
    result=dict(energy=float(mf.e_tot)+corr,scfEnergy=float(mf.e_tot),
                nuclearEnergy=mol.energy_nuc(),electrons=int(mol.nelectron),
                spinSquared=float(mf.spin_square()[0]) if unrestricted else 0.0,
                dipole=(scf.hf.dip_moment(mol,dm,unit='AU',verbose=0)*2.54174647).tolist(),
                charges=charges.tolist(),homo=float(eps[occ>0].max()),
                kinetic=float(np.einsum('ij,ji',dm,mol.intor_symmetric('int1e_kin'))),
                attraction=float(np.einsum('ij,ji',dm,mol.intor_symmetric('int1e_nuc'))))
    if (occ==0).any():result['lumo']=float(eps[occ==0].min())
    if inp['method']=='mp2':result['correlationEnergy']=corr
    return result,attempts,state

def main():
    rows=[]
    for case in json.load(sys.stdin):
        t=perf_counter()
        attempts=[]
        try:
            row,attempts,state=evaluate(case['input'])
            json.dumps(row,allow_nan=False)
        except Exception as e:
            state=None
            row={'error':type(e).__name__+': '+str(e)[:160]}
        rows.append(dict(values=row,attempts=attempts,stateSearch=state,ms=round(1000*(perf_counter()-t),3)))
    json.dump(dict(engine='PySCF',version=pyscf.__version__,python=sys.version.split()[0],
                   numpy=np.__version__,threads=1,rows=rows),sys.stdout,allow_nan=False)
if __name__=='__main__':main()
