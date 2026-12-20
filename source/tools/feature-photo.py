"""Rebuild the formaldehyde comparison for Features with Node and PySCF."""
from pathlib import Path
import sys, os, subprocess, json, time, platform
root=Path(__file__).resolve().parents[1]
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[key]='1'
import pyscf
from pyscf import gto,scf,tdscf,lib
import numpy as np
lib.num_threads(1)
code="""require('./src/model');require('./src/chem');require('./src/md');require('./src/excited');
const xyz='C 0 0 0;O 1.207 0 0;H -.59 .939 0;H -.59 -.939 0';
const atoms=Molecule.parseXYZ(xyz.replaceAll(';','\\n')).atoms;
function solve(){
 const {states}=Excited.run({atoms,basisSet:'sto-3g',spin:'singlet',roots:5});
 return states.map(s=>[s.energyEV,s.oscillatorStrength]);
}
const states=solve();
const nodeMS=Array.from({length:7},()=>{const t=performance.now();solve();return performance.now()-t});
console.log(JSON.stringify({node:process.version,atoms,states,nodeMS}));"""
d=json.loads(subprocess.check_output(['node','-e',code],cwd=root))
atoms=[(a['el'],tuple(a[i] for i in 'xyz')) for a in d['atoms']]
def solve(iterative=False):
    mf=scf.RHF(gto.M(atom=atoms,basis='sto-3g',unit='Angstrom',verbose=0))
    mf.conv_tol=1e-10
    mf.conv_tol_grad=1e-8
    mf.kernel()
    td=tdscf.TDA(mf)
    if iterative:
        td.nstates=5
        td.kernel()
        if not (mf.converged and all(td.converged)):
            raise RuntimeError("reference did not converge")
        return [[e*27.211386245981,f] for e,f in zip(td.e,td.oscillator_strength(gauge="length"))]
    # Full singlet matrix avoids iterative ambiguity for this small spectrum.
    a,_=td.get_ab()
    h=a.reshape(np.prod(a.shape[:2]),-1)
    e,u=np.linalg.eigh(h)
    if not mf.converged or np.max(abs(h@u-u*e))>1e-11:
        raise RuntimeError('Unconverged reference')
    td.e=e[:5]
    td.xy=[(v.reshape(a.shape[:2])/np.sqrt(2),0) for v in u.T[:5]]
    return [[e*27.211386245981,f] for e,f in zip(td.e,td.oscillator_strength(gauge='length'))]
ref=solve()
iterref=solve(True)
assert np.allclose(iterref,ref,atol=1e-6,rtol=0)
iterTimes=[]
times=[]
for i in range(7):
    start=time.perf_counter()
    solve()
    times.append((time.perf_counter()-start)*1000)
    start=time.perf_counter()
    solve(True)
    iterTimes.append((time.perf_counter()-start)*1000)
assert len(ref)==len(d['states'])==5
errors=[max(abs(a[i]-b[i]) for a,b in zip(d['states'],ref)) for i in (0,1)]
print(errors)
assert max(errors)<1.e-6
out=dict(molecule='CH2O',basis='STO-3G',spin='singlet',pyscf=pyscf.__version__,node=d['node'],machine=platform.machine(),
         units=['eV','f'],atoms=d['atoms'],cis=d['states'],tda=ref,iterative=iterref,maxDifference=errors,
         warmMS=[d['nodeMS'],iterTimes,times])
print(errors,np.median(out['warmMS'],axis=1))
(Path(sys.argv[1]) if len(sys.argv)==2 else root/'tools/feature-photo.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n',encoding='utf8')
