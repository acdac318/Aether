"""Water NEO-HF control against the theorychemyang PySCF-NEO fork, matched masses & exponents."""
import os,sys,time,json,runpy
from pathlib import Path
import numpy as np
from scipy.constants import physical_constants
import pyscf, pyscf.fci
from pyscf import lib,gto,scf
from pyscf.data import nist
lib.num_threads(1)
if len(sys.argv)<4 or sys.argv[1] not in ('fast','original','external'):
    raise SystemExit('usage: water_neo_compare.py fast|original|external folder label [basis ...]')
engine=sys.argv[1]
out=Path(sys.argv[2])
out.mkdir(parents=True,exist_ok=True)
lab=sys.argv[3]
if Path(lab).name!=lab:raise ValueError('Use a file label')
root=Path(__file__).resolve().parents[1]
basisList=sys.argv[4:] or ['sto-3g','6-31g','cc-pvdz','def2-tzvp']
if engine=='external':
    folder=Path(os.environ['PYSCF_NEO_SOURCE']).resolve()/'pyscf'
    pyscf.__path__.append(str(folder))
    pyscf.fci.__path__.append(str(folder/'fci'))
    from pyscf import neo
    if not Path(neo.__file__).resolve().is_relative_to(folder):raise ImportError('Wrong PySCF-NEO source')
    class Input(neo.Mole):
        # Override only the nuclear basis input recipe, avoiding default isotope masses.
        def _get_nuclear_basis(self,atom_id,nuclear_basis=None):
            return [[l,[e*np.sqrt(mass/ph),1.]] for l,xs in enumerate(pb) for e in xs]
else:
    local=runpy.run_path(str(root/'bridge/theory.py'))['calculate']
pb=((1.957,8.734,16.010,31.997),(9.438,13.795,24.028),(10.524,19.016))
ph=physical_constants['proton-electron mass ratio'][0]
atoms=[('O',(0,0,0)),('H',(0,.757,.586)),('H',(0,-.757,.586))]
def run(iso,basis):
    global mass
    mass=physical_constants[('proton' if iso=='H' else 'deuteron')+'-electron mass ratio'][0]
    start=time.perf_counter()
    if engine=='external':
        m=Input()
        m.build(atom=atoms,unit='Angstrom',quantum_nuc=[1,2],basis=basis,nuc_basis='pb4d',verbose=0,max_memory=3072)
        m.mass[1:]=mass*nist.E_MASS/nist.ATOMIC_MASS
        m.direct_vee=True
        hf=neo.HF(m)
        hf.chkfile=None
        hf.max_cycle=150
        hf.conv_tol=1.e-11
        hf.conv_tol_grad=float(os.environ.get('WATER_EXTERNAL_GRAD','1.e-7'))
        hf.kernel()
        if not hf.converged:raise ValueError('External NEO did not converge')
        energy=float(hf.e_tot)
        dm=hf.make_rdm1()
        result=[]
        for tag,comp in hf.components.items():
            if not tag.startswith('n'):continue
            pm=comp.mol
            if abs(comp.mass-mass)>=1.e-7 or pm.nao!=23:raise ValueError('Nuclear basis or mass mismatch')
            d=dm[tag]
            if d.ndim==3:d=d.sum(axis=0)
            pos=pm.atom_coord(pm.atom_index)
            with pm.with_common_orig(pos):
                mu=np.einsum('kij,ij->k',pm.intor('int1e_r'),d)
                m2=np.einsum('kij,ij->k',pm.intor('int1e_rr'),d).reshape(3,3)
            result.append((int(pm.atom_index),mu*nist.BOHR,(m2-np.outer(mu,mu))*nist.BOHR**2))
        if len(result)!=2:raise ValueError('Missing nuclear result')
        niter=getattr(hf,'cycles',None)
    else:
        s=dict(kind='NEO-HF',atoms=[dict(el=a,x=x,y=y,z=z) for a,(x,y,z) in atoms],basis=basis,
            nuclei=[dict(atom=i,isotope=iso) for i in (2,3)],cores=1,memoryMB=3072,maxCycle=150)
        s['nuclearMixer']='damped' if engine=='original' else 'projected'
        r=local(s,advanced=True)
        if not r['converged']:raise ValueError('Aether did not converge')
        energy=r['energyHa']
        niter=len(r['trace'])
        result=[(n['atom']-1,n['offsetA'],n['covarianceA2']) for n in r['nuclei']]
    result.sort()
    return dict(isotope=iso,basis=basis,energyHa=energy,iterations=niter,pyscf=pyscf.__version__,
                offsetsA=np.array([n[1] for n in result]).tolist(),covA2=np.array([n[2] for n in result]).tolist(),
                sigmaA=np.sqrt(np.linalg.eigvalsh([n[2] for n in result])).tolist(),elapsed=time.perf_counter()-start)
if __name__=='__main__':
    log=[]
    run('H','sto-3g')
    for basis in basisList:
        for iso in 'HD':
            r=run(iso,basis)
            log.append(r)
            print(engine,iso,basis,r['energyHa'],r['elapsed'],r['iterations'],flush=True)
            (out/(lab+'.json')).write_text(json.dumps(log,indent=2,allow_nan=False))
