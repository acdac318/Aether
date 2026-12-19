'use strict';
const assert=require('node:assert/strict');
require('../src/model.js');
require('../src/scf-rules.js');
require('../src/chem.js');
require('../src/rust-kernels.js');
const wasm=globalThis.AetherRust;
assert(wasm);
function bits(a,b){
  assert.deepEqual(Buffer.from(a.buffer,a.byteOffset,a.byteLength),Buffer.from(b.buffer,b.byteOffset,b.byteLength));
}
const vals=n=>Float64Array.from({length:n},(_,k)=>Math.sin(k*.04));
for(const n of [12,13,37]){
  const pair=Int32Array.from({length:n*n},(_,i)=>{
    const a=Math.floor(i/n),b=i%n,m=Math.max(a,b);
    return m*(m+1)/2+Math.min(a,b);
  });
  const start=Int32Array.from({length:n*(n+1)/2},(_,i)=>i*(i+1)/2);
  for(const packed of [null,{pair,start}]){
    const data={n,core:vals(n*n),packed,eri:vals(packed?start.length*(start.length+1)/2:n**4)};
    const eri=wasm.allocate(n,data.eri.length);
    eri.set(data.eri);
    const solve=wasm.prepare({...data,eri});
    for(const [Q,xc] of [[null,null],[vals(n*n).reverse(),null],[null,{V:vals(n*n)}]]){
      const P=vals(n*n),r=solve(P,Q,xc);
      Chem.neo.fock(data,P,Q,xc).forEach((a,i)=>bits(a,r[i]));
    }
  }
}
const samples=[];
for(const name of ['Benzene','Water']){
 const atoms=Molecule.library.find(m=>m.name===name).atoms;
 const job={atoms,method:'rhf',basisSet:'sto-3g'};
 let ref;
 for(const flag of [0,1,1,0,0,1,1,0,0,1,1,0]){
  globalThis.AetherRust=flag?wasm:null;
  const t=performance.now(),r=Chem.run(job),ms=performance.now()-t;
  assert(r.converged);
  assert.equal(Boolean(r.diagnostics.fockBackend),!!flag&&name==='Benzene');
  if(!ref)ref=r;
  for(const k of ['energy','energies','charges','orbitals','density','dipoleDebye'])assert.deepEqual(r[k],ref[k],k);
  samples.push({name,backend:flag?'auto':'js',totalMs:ms,scfMs:r.diagnostics.scfMs,energy:r.energy,cycles:r.energies.length});
 }
}
globalThis.AetherRust=wasm;
console.log(JSON.stringify(samples,null,2));
