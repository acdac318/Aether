// node tests/web-speed-100.cjs [--previous path/to/older/src] [--stages] [--output file]
// With no previous directory, compare the current JavaScript path with Wasm.
// Only use a trusted previous source. Completion requires identity of every
// integral and each SCF energy, density, orbital, population and moment.
'use strict';
const fs=require('node:fs');
const path=require('node:path');
const assert=require('node:assert/strict');
const arg=key=>{const i=process.argv.indexOf(key);return i<0?null:process.argv[i+1]};
const source=path.resolve(__dirname,'../src'),previous=arg('--previous');
const stages=process.argv.includes('--stages');
const checks=process.argv.includes('--check');
const rounds=Number(arg('--repeats')||9);
assert.ok(Number.isInteger(rounds)&&rounds>0);
for(const name of ['model','scf-rules','molecular-symmetry'])require(path.join(source,name+'.js'));
function load(dir){
  for(const name of ['chem','rust-kernels'])require(path.resolve(dir,name+'.js'));
  return [Chem,AetherRust];
}
const before=previous?load(previous):null;
const [now,rust]=load(source);
assert.ok(rust?.scf&&rust?.eriBlocks&&rust?.grid);
const encoded=fs.readFileSync(path.resolve(source,'rust-kernels.js'),'utf8').match(/atob\('([A-Za-z0-9+/=]+)'\)/)[1];
const bytes=Buffer.from(encoded,'base64');
const metadata=bytes.toString('latin1');
assert.ok(!/[A-Za-z]:[\\/]Users[\\/]|\/(Users|home)\/[^/]+\//i.test(metadata),
  'Rebuild Rust with relative paths. A home directory was embedded in the binary.');
for(const name of ['aether_orbitals_v1','aether_eri_block_v1','aether_commutator_v1','aether_exchange_grid_v1']){
  assert.ok(metadata.includes(name),name+' absent from molecular Wasm payload');
}
const engines={baseline:before||[now,null]};
if(stages){
  engines.jsChanges=[now,{...rust,scf:null,eriBlocks:null,grid:null}];
  engines.plusERI=[now,{...rust,scf:null,grid:null}];
  engines.plusSCF=[now,{...rust,eriBlocks:null,grid:null}];
}
engines.combined=[now,rust];
const names=Object.keys(engines);
const atoms=name=>Molecule.library.find(x=>x.name===name)?.atoms||
  Molecule.parseXYZ(name.replaceAll(';','\n')).atoms;
const jobs=[
  ['LiH','Li 0 0 0;H 0 0 1.60'],
  ['Water','Water'],
  ['Nitrogen','Nitrogen'],
  ['O2','O 0 0 0;O 0 0 1.207','sto-3g','uhf',3],
  ['NO','N 0 0 0;O 0 0 1.15','sto-3g','uhf',2],
  ['H2O-631','Water','6-31g'],
  ['CO2','Carbon dioxide'],
  ['Ethanol','Ethanol'],
  ['H2O-LDA','Water','sto-3g','lda'],
  ['H2O-LDA631','Water','6-31g','lda']
];
function calc(name,input){
  const [chem,native]=engines[name];
  globalThis.AetherRust=native;
  const start=performance.now(),r=chem.run(input),end=performance.now();
  return {r,elapsed:end-start,integrals:r.diagnostics.integralMs,scf:r.diagnostics.scfMs};
}
function same(a,b){
  assert.equal(b.converged,true);
  for(const key of ['energy','energies','orbitals','restart','charges','spinSquared','spinPopulations',
                    'dipole','gridPoints','gridElectrons','exchangeEnergy','pointChargeGradients'])
    assert.deepEqual(b[key],a[key],key);
  for(const key of ['screenedBlocks','computedBlocks','reusedBlocks','diisSteps','densityResidual'])
    assert.equal(b.diagnostics[key],a.diagnostics[key],key);
  if(a.integrals){
    for(const name of ['eri','overlap','kinetic','core','attraction','embedding']){
      const x=a.integrals[name],y=b.integrals[name];
      if(!x&&!y)continue;
      assert.equal(Buffer.compare(Buffer.from(x.buffer,x.byteOffset,x.byteLength),
        Buffer.from(y.buffer,y.byteOffset,y.byteLength)),0,name);
    }
    assert.deepEqual(a.integrals.dipole,b.integrals.dipole);
  }
}
function median(list){
  const s=list.slice().sort((x,y)=>x-y),m=s.length>>1;
  return (s[m]+s[(s.length-1)>>1])/2;
}
function check(input){
  const q={...input,includeIntegrals:true},ref=calc('baseline',q).r;
  const tested=calc('combined',q).r;
  same(ref,tested);
  if(tested.basis.length>=5){
    assert.equal(tested.diagnostics.eriBackend,'rust-wasm-fp64');
    assert.equal(tested.diagnostics.orbitalBackend,'rust-wasm-fp64');
  }
  return ref;
}
const rows=[];
function bench([id,molecule,basisSet='sto-3g',method='rhf',multiplicity=1]){
  const input={atoms:atoms(molecule),basisSet,method,multiplicity};
  const ref=check(input);
  if(checks)return;
  delete ref.integrals; // Timed calls do not export AO data.
  const active=method==='lda'?['baseline','jsChanges','combined'].filter(x=>engines[x]):names;
  const samples=Object.fromEntries(active.map(k=>[k,[]]));
  const count=method==='lda'?1:ref.basis.length<12?3:1;
  for(let i=method==='lda'?-1:-3;i<rounds;i++){
    for(let t=0;t<active.length;t++){
      const name=active[(t+i+3*active.length)%active.length];
      const item={elapsed:0,integrals:0,scf:0};
      for(let repeat=0;repeat<count;repeat++){
        const trial=calc(name,input);
        same(ref,trial.r);
        for(const k of Object.keys(item))item[k]+=trial[k]/count;
        if(name==='combined'){
          assert.equal(trial.r.diagnostics.eriBackend,'rust-wasm-fp64');
          assert.equal(trial.r.diagnostics.orbitalBackend,'rust-wasm-fp64');
        }
      }
      if(i>=0)samples[name].push(item);
    }
  }
  const times=Object.fromEntries(active.map(k=>[k,Object.fromEntries(
    ['elapsed','integrals','scf'].map(metric=>[metric,median(samples[k].map(v=>v[metric]))]))]));
  const speedup=times.baseline.elapsed/times.combined.elapsed;
  rows.push({id,input,nao:ref.basis.length,cycles:ref.iterations,energy:ref.energy,count,speedup,times,samples});
  console.log(id,ref.iterations,'cycles',active.map(k=>times[k].elapsed.toFixed(3)).join(' / '),
    'ms',speedup.toFixed(2)+'x');
}
for(const item of jobs){
  if(arg('--only')&&!arg('--only').split(',').includes(item[0]))continue;
  bench(item);
}
if(!arg('--only')){
  for(const name of ['Benzene','Methane','Ammonia','Methanol','Hydrogen','Hydrogen fluoride','Formaldehyde',
                      'N 0 0 0;N .07 .03 1.097'])check({atoms:atoms(name)});
  check({atoms:atoms('O 0 0 0;O 0 0 1.207'),basisSet:'3-21g',method:'uhf',multiplicity:3});
  check({atoms:atoms('Water'),tuning:{diisHistory:3,damping:0.1,levelShift:0.1},
    pointCharges:[{x:1,y:1,z:2,q:-.03}]});
  const distant=check({atoms:atoms('He 0 0 0;He 0 0 40;Ne 0 40 0')});
  assert.ok(distant.diagnostics.screenedBlocks>0);
  check({atoms:atoms('Li 0 0 0;H 0 0 2.4'),method:'uhf',multiplicity:1});
  console.log('Checked overlap, kinetic, ERI, attraction, molecular properties and SCF traces.');
}
if(arg('--output'))fs.writeFileSync(arg('--output'),JSON.stringify({
  runtime:process.version,arch:process.arch,platform:process.platform,rounds,unit:'ms',
  baseline:previous?'previous source with its embedded Wasm':'current JavaScript only',rows},null,2)+'\n');
