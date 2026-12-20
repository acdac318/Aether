// node tests/rust-speed-98.cjs [previous/rust-kernels.js] [--scf]
// Compare a local trusted previous WebAssembly build (optional) or the JS fallback.
'use strict';
const assert=require('node:assert/strict'),path=require('node:path');
require('../src/model.js');
require('../src/chem.js');
const baseline=process.argv.slice(2).find(a=>!a.startsWith('--'));
if(baseline)require(path.resolve(baseline));
const previous=globalThis.AetherRust;
require('../src/rust-kernels.js');
const rust=globalThis.AetherRust;
assert.ok(rust && (!baseline||previous && previous!==rust));
const times=Number(process.env.AETHER_REPEATS||7);
assert.ok(Number.isInteger(times)&&times>=1);
const median=values=>values.slice().sort((x,y)=>x-y)[Math.floor(values.length/2)];
function measure(test,count,old,next,check){
  const outputs=[old(),next()];
  check(...outputs);
  const samples=[[],[]],calls=[old,next];
  for(let trial=-2;trial<times;trial++){
    for(let i=0;i<2;i++){
      const side=(trial+i)&1,call=calls[side];
      const start=performance.now();
      for(let r=0;r<count;r++)outputs[side]=call();
      const elapsed=(performance.now()-start)/count;
      if(trial>=0)samples[side].push(elapsed);
    }
    check(...outputs);
  }
  const [beforeMs,afterMs]=samples.map(median);
  console.log(JSON.stringify({test,count,previous:baseline?'previous Rust':'JS',times,beforeMs,afterMs,
    speedup:beforeMs/afterMs,samples}));
}
function fixture(n,packed){
  const nn=n*n,pairs=n*(n+1)/2;
  const length=packed?pairs*(pairs+1)/2:nn*nn;
  if(packed){
    const pair=new Int32Array(nn);
    for(let i=0;i<n;i++)for(let j=0;j<=i;j++)pair[i*n+j]=pair[j*n+i]=i*(i+1)/2+j;
    packed={pair,start:Int32Array.from({length:pairs},(_,i)=>i*(i+1)/2)};
  }
  let seed=127;
  const value=()=>((seed=Math.imul(seed,1664525)+1013904223>>>0)/2**32-.5);
  const sample=()=>Float64Array.from({length:nn},value);
  const eri=rust.allocate(n,length);
  assert.ok(eri);
  for(let i=0;i<length;i++)eri[i]=value();
  const data={n,packed,eri,core:sample()},p=sample(),q=sample(),v={V:sample()};
  const other=previous?.allocate(n,length);
  if(other)other.set(eri);
  for(const kind of (packed||n>24?['rhf','uhf']:['rhf','uhf','lda'])){
    const args=[p,kind==='uhf'?q:null,kind==='lda'?v:null];
    const control=()=>Chem.neo.fock(data,...args);
    const old=previous?.prepare({...data,eri:other}),next=rust.prepare(data);
    assert.deepEqual(next(...args),control());
    const count=Math.max(1,Math.min(800,Math.round(9e6/n**4)));
    measure(kind+' '+n+(packed?' packed':' dense'),count,old?()=>old(...args):control,()=>next(...args),assert.deepEqual);
  }
}
for(const n of [12,13,16,24,36,49,65,68]){
  fixture(n,n>64);
  if(n===13)fixture(n,true);
}
if(process.argv.includes('--scf')){
  for(const [name,basisSet] of [['Water','6-31g'],['Ammonia','6-31g'],['Carbon dioxide','3-21g'],['Benzene','sto-3g']]){
    const atoms=Molecule.library.find(m=>m.name===name).atoms;
    function run(engine){
      globalThis.AetherRust=engine;
      return Chem.run({atoms,basisSet,method:'rhf',tuning:{energyTolerance:1e-11}});
    }
    measure(name+' '+basisSet,1,()=>run(previous),()=>run(rust),(a,b)=>{
      assert.ok(a.converged && b.converged);
      assert.equal(b.diagnostics.fockBackend,'rust-wasm-fp64');
      for(const field of ['energies','energy','charges','orbitals','dipoleDebye','restart'])
        assert.deepEqual(a[field],b[field]);
    });
  }
}
