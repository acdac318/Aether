"""Compare actual wasm SCFs to the JS fallback and independently converged PySCF."""
from pathlib import Path
import subprocess, json, os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS','BLIS_NUM_THREADS'):
    os.environ[name]='1'
from pyscf import gto, scf, lib
lib.num_threads(1)
program="""
require('./src/model.js');require('./src/chem.js');require('./src/rust-kernels.js');
const wasm=globalThis.AetherRust,assert=require('node:assert/strict');
const out=[];
for (const [name,basisSet] of [['Benzene','sto-3g'],['Ethanol','sto-3g'],['Water','6-31g'],['Ammonia','6-31g'],['Formaldehyde','3-21g'],['Carbon dioxide','3-21g'],['Ethylene','6-31g']]){
 const atoms=Molecule.library.find(m=>m.name===name).atoms,job={atoms,basisSet,method:'rhf',tuning:{energyTolerance:1e-11}};
 globalThis.AetherRust=undefined;
 const a=Chem.run(job);
 globalThis.AetherRust=wasm;
 const b=Chem.run(job);
 assert.equal(b.diagnostics.fockBackend,'rust-wasm-fp64');
 assert(a.converged && b.converged);
 for(const key of ['energies','energy','charges','orbitals','dipoleDebye'])assert.deepEqual(a[key],b[key],key);
 out.push({name,basisSet,atoms,energy:b.energy,cycles:b.energies.length});
}
console.log(JSON.stringify(out))
"""
results=json.loads(subprocess.check_output(['node','-e',program],cwd=Path(__file__).resolve().parents[1]))
for row in results:
    atoms=[(a['el'],tuple(a[k] for k in 'xyz')) for a in row.pop('atoms')]
    mol=gto.M(atom=atoms,basis=row['basisSet'],unit='Angstrom',verbose=0)
    mf=scf.RHF(mol)
    mf.conv_tol=1e-12
    mf.conv_tol_grad=1e-9
    energy=mf.kernel()
    assert mf.converged
    row.update(pyscfHa=energy,differenceHa=row['energy']-energy)
print(json.dumps(results,indent=2))
