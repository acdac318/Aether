// Run from the Aether root. Optional --before DIR points to a copy of the
// previous method-comparison.js for the end-to-end comparison.
'use strict';
const fs=require('fs'),path=require('path'),assert=require('node:assert/strict');
const root=path.resolve(__dirname,'..'),before=process.argv.indexOf('--before');
for(const f of ['model','chem','sqd','rust-ci','method-comparison'])require('../src/'+f+'.js');
const api=SQD.comparison,wasm=globalThis.AetherRustCI,modern=globalThis.AetherMethods;
assert.ok(wasm,'CI Wasm missing');
let prior=modern;
if(before>=0){
  require(path.resolve(process.argv[before+1],'method-comparison.js'));
  prior=globalThis.AetherMethods;globalThis.AetherMethods=modern;
}
const systems=[['LiH','Li 0 0 0;H 0 0 1.6',2,2],['LiH','Li 0 0 0;H 0 0 1.6',2,4],
 ['H2O','O 0 0 0;H 0 -.757 .587;H 0 .757 .587',4,4],
 ['H2O','O 0 0 0;H 0 -.757 .587;H 0 .757 .587',6,5],
 ['N2','N 0 0 0;N 0 0 1.098',6,6]];
const median=a=>(a.slice().sort((x,y)=>x-y)[(a.length-1)>>1]+a.slice().sort((x,y)=>x-y)[a.length>>1])/2;
const times=(a,b)=>({before:median(a),after:median(b),ratio:median(a)/median(b)});
const n=16;
async function one([label,mol,activeElectrons,activeOrbitals]){
  const atoms=Molecule.parseXYZ(mol.replaceAll(';','\n')).atoms;
  const job={atoms,activeElectrons,activeOrbitals,shots:4096,seed:27,basis:'sto-3g'};
  const ref=Chem.run({atoms,method:'rhf',includeIntegrals:true,basisSet:job.basis});
  const space=SQD.activeSpace({atoms,occupied:activeElectrons/2,virtual:activeOrbitals-activeElectrons/2});
  const d=space.dimension,all=Array.from({length:d},(_,i)=>i);
  const runs=[[],[]],build=[[],[]],solve=[[],[]],energies=[],samples=[],matrices=[],roots=[],evals=[];
  const inner=d<50?20:d<150?5:1;
  for(let i=-3;i<n;i++)for(const opt of i%2?[1,0]:[0,1]){
    globalThis.AetherRustCI=opt?wasm:undefined;
    const t=performance.now();
    const batch=d<=36?5:1;
    let result;
    for(let k=0;k<batch;k++)result=await (opt?modern:prior).calculate(job);
    const total=(performance.now()-t)/batch;
    assert.ok(result.converged,result.warnings.join(' '));
    energies[opt]=result.rows.map(x=>x.energyHa);
    samples[opt]=result.rows.at(-1).counts;
    evals[opt]=result.rows.find(r=>r.method==='VQE').evaluations;
    const a=performance.now();
    for(let k=0;k<inner;k++)matrices[opt]=api.hamiltonian(ref,space).H;
    const b=performance.now();
    for(let k=0;k<inner;k++)roots[opt]=api.lowest(matrices[opt],d,all);
    const c=performance.now();
    if(i>=0){runs[opt].push(total);build[opt].push((b-a)/inner);solve[opt].push((c-b)/inner)}
    if(i>=0&&opt===i%2){
      assert.deepEqual(samples[0],samples[1]);assert.deepEqual(matrices[0],matrices[1]);
      assert.ok(Math.abs(roots[0]-roots[1])<1e-10);
    }
  }
  globalThis.AetherRustCI=wasm;
  const deltaHa=Math.max(...energies[0].map((x,i)=>Math.abs(x-energies[1][i])));
  assert.ok(deltaHa<1e-9,JSON.stringify({label,deltaHa}));
  return {label,activeElectrons,activeOrbitals,dimension:d,evals,deltaHa,build:times(...build),lowest:times(...solve),total:times(...runs),runs};
}
(async()=>{
  const results=[];
  for(const s of systems){
    const row=await one(s);results.push(row);
    console.log(row.label,row.dimension,'total ms',row.total.before.toFixed(3),row.total.after.toFixed(3),'ratio',...[row.total,row.build,row.lowest].map(x=>x.ratio.toFixed(2)),row.deltaHa);
  }
  const i=process.argv.indexOf('--output');
  if(i>=0)fs.writeFileSync(process.argv[i+1],JSON.stringify({runtime:process.version,arch:process.arch,unit:'ms',repeats:n,warmups:3,baseline:before>=0?'previous JS VQE, sampling, matrix and solver':'JS matrix and solver',results},null,2)+'\n');
})().catch(err=>{console.error(err);process.exitCode=1});
