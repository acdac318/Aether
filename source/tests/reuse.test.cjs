'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const {gunzipSync,gzipSync}=require('node:zlib');
const {createHash}=require('node:crypto');
const {create}=require('../bridge/reuse.cjs');
const versions={python:'3.12.3',pyscf:'2.14.0',numpy:'2.1.1',scipy:'1.14.0'};
const atoms=[{el:'H',x:-.37,y:0,z:0},{el:'H',x:.37,y:0,z:0}];
const spec={engine:'pyscf',method:'rhf',basis:'sto-3g',task:'sp',cores:1,memoryMB:1024,scratchMB:128,autoRetry:false,
  name:'private / input name',atoms,charge:0,multiplicity:1,pyscf:{...PySCFOptions.defaults}};
function solved(s=spec,energy=-1.1){
  return External.fromPySCF(s,{
    method:'PySCF 2.14.0 · RHF / sto-3g · SP',energy,energyUnit:'Ha',energies:[energy],converged:true,atoms:s.atoms,task:s.task,
    charges:[0,0],orbitals:[{energy:-.5,occupation:2},{energy:.5,occupation:0}],ecp:'none',ecpElectrons:0,x2c:false,sgx:false,
    electronicSettings:{pyscfVersion:'2.14.0',basis:'sto-3g',xc:null,reference:'RHF',integrals:'conventional',hamiltonian:'nonrelativistic',alpha:1,beta:1},
    frozen:0,scfEnergy:energy,correlationEnergy:0
  });
}
function setup(t){
  const tmp=fs.mkdtempSync(path.join(os.tmpdir(),'aether-reuse-test-'));
  t.after(()=>{if(path.dirname(tmp)===path.resolve(os.tmpdir())&&path.basename(tmp).startsWith('aether-reuse-test-'))
    fs.rmSync(tmp,{recursive:true,force:true})});
  const dir=name=>path.join(tmp,name);
  const instance=(name,options={})=>create({root:dir(name),probeVersions:()=>versions,...options});
  return {tmp,dir,instance,a:instance('a'),b:instance('b')};
}
test('automatic and explicit MINAO starts stay distinct across validation and reuse',async t=>{
  const {a}=setup(t);
  const auto={...spec,pyscf:{}};
  const pinned={...spec,pyscf:{guess:'minao'}};
  const first=await a.save(auto,solved(auto));
  assert.equal(await a.lookup(pinned),null);
  const second=await a.save(pinned,solved(pinned));
  assert.notEqual(first.digest,second.digest);
  const hit=await a.lookup(auto);
  assert.equal(hit.provenance.digest,first.digest);
  assert.equal(Object.hasOwn(hit.result.calculation.pyscf,'guess'),false);
  assert.equal((await a.lookup(pinned)).result.calculation.pyscf.guess,'minao');
  const no={...spec,method:'uhf',multiplicity:2,atoms:[{el:'N',x:0,y:0,z:0},{el:'O',x:0,y:0,z:1.15}]};
  for(const start of [{},{guess:'minao'},{guess:'atom'}]){
    const options=PySCFOptions.validate({...no,pyscf:start});
    assert.deepEqual(PySCFOptions.validate({...no,pyscf:options}),options);
    assert.equal(Object.hasOwn(options,'guess'),Object.hasOwn(start,'guess'));
    assert.equal(options.guess,start.guess);
  }
  assert.throws(()=>PySCFOptions.validate({...no,pyscf:{guess:'auto'}}),/guess/);
});
test('local record survives restart and only a fully matching PySCF request can hit',async t=>{
  const {a,instance}=setup(t);
  assert.equal(await a.lookup(spec),null);
  const meta=await a.save(spec,solved());
  assert.match(meta.digest,/^[0-9a-f]{64}$/);assert.match(meta.recordHash,/^[0-9a-f]{64}$/);
  assert.equal(meta.source,'local');assert.notEqual(meta.digest,meta.recordHash);
  const hit=await instance('a').lookup({...spec,name:'Renamed',id:55});
  assert.equal(hit.result.name,'Renamed');assert.equal(hit.result.calculation.name,'Renamed');
  assert.deepEqual(hit.provenance,meta);
  for(const p of [{cores:2},{memoryMB:2048},{scratchMB:0},{basis:'6-31g'},{autoRetry:true},
    {atoms:[...atoms].reverse()},{atoms:[{...atoms[0],x:-.37000000000001},atoms[1]]},
    {pyscf:{...spec.pyscf,convTol:1e-8}},{pyscf:{...spec.pyscf,maxCycle:90}}])
    assert.equal(await a.lookup({...spec,...p}),null);
  for(const k of Object.keys(versions)){
    const changed=instance('a',{probeVersions:()=>({...versions,[k]:'9.0.0'})});
    assert.equal(await changed.lookup(spec),null);
  }
});
test('exchange excludes titles, paths and logs, requires explicit trust and pins recordHash',async t=>{
  const {a,b,dir}=setup(t);
  const meta=await a.save(spec,{...solved(),log:'secret',command:'/a/secret/directory'});
  const exported=await a.export(spec);
  assert.equal(exported.recordHash,meta.recordHash);
  const bytes=Buffer.from(exported.data,'base64');
  assert.doesNotMatch(gunzipSync(bytes).toString(),/private|secret|command|directory/);
  const imported=await b.import(exported.data);
  assert.equal(imported.source,'imported');assert.equal(imported.spec.name,'Aether');
  assert.equal(await b.lookup(spec),null);assert.equal(await b.lookup(spec,{allowImported:'true'}),null);
  const allow={allowImported:true,recordHash:imported.recordHash};
  assert.equal((await b.lookup(spec,allow)).provenance.source,'imported');
  await assert.rejects(b.export(spec));
  await a.save(spec,solved(spec,-1.2));
  const next=await a.export(spec);
  assert.equal(next.digest,meta.digest);assert.notEqual(next.recordHash,meta.recordHash);
  await b.import(next.data);
  assert.equal(await b.lookup(spec,allow),null);
  await b.save(spec,solved());
  assert.equal((await b.lookup(spec,{allowImported:true})).provenance.source,'local');
  const localFile=path.join(dir('b'),'local',meta.digest+'.aether-reuse');
  fs.writeFileSync(localFile,bytes);
  assert.equal(await b.lookup(spec),null);
  fs.copyFileSync(path.join(dir('a'),'local',meta.digest+'.aether-reuse'),localFile);
  assert.equal(await b.lookup(spec),null);
});
test('shared library is read-only and replacement between preview and approval fails closed',async t=>{
  const {a,instance,dir}=setup(t);
  const library=dir('shared');fs.mkdirSync(library);
  const client=instance('b',{library});
  await a.save(spec,solved());const x=await a.export(spec);
  const filename=path.join(library,x.digest+'.aether-reuse');
  fs.writeFileSync(filename,Buffer.from(x.data,'base64'));
  assert.equal(await client.lookup(spec),null);
  const preview=await client.lookup(spec,{allowImported:true});
  assert.equal(preview.provenance.source,'library');
  await a.save(spec,solved(spec,-1.3));const y=await a.export(spec);
  fs.writeFileSync(filename,Buffer.from(y.data,'base64'));
  assert.equal(await client.lookup(spec,{allowImported:true,recordHash:preview.provenance.recordHash}),null);
  assert.equal((await client.lookup(spec,{allowImported:true,recordHash:y.recordHash})).result.energy,-1.3);
  assert.deepEqual(fs.readdirSync(library),[path.basename(filename)]);
  assert.equal(fs.readFileSync(filename).toString('base64'),y.data);
});
test('rejects failed, altered or incomplete solver payloads and corrupt archives',async t=>{
  const {a,b}=setup(t);
  for(const p of [{converged:false},{task:'opt'},{method:'untrusted'},{energyUnit:'eV'},{charge:2},
    {calculation:null},{atoms:[{...atoms[0],x:-.8},atoms[1]]},{electronicSettings:{...solved().electronicSettings,xc:'wrong'}}]){
    await assert.rejects(a.save(spec,{...solved(),...p}));
  }
  await assert.rejects(a.save({...spec,engine:'orca'},solved()));
  await assert.rejects(a.save({...spec,raw:'extra'},solved()));
  await a.save(spec,solved());
  const x=await a.export(spec),json=gunzipSync(Buffer.from(x.data,'base64')).toString();
  for(const bad of ['',x.data.slice(0,-6),gzipSync(json.replace('"energy":-1.1','"energy":-1.8')).toString('base64'),
    gzipSync(Buffer.alloc(9*1024*1024)).toString('base64')])await assert.rejects(b.import(bad));
  const rehash=(change)=>{
    const p=JSON.parse(json);delete p.integrity;change(p);
    const order=v=>v&&typeof v==='object'?(Array.isArray(v)?v.map(order):
      Object.fromEntries(Object.keys(v).sort().map(k=>[k,order(v[k])]))):v;
    p.integrity=createHash('sha256').update(JSON.stringify(order(p))).digest('hex');
    return gzipSync(JSON.stringify(order(p))).toString('base64');
  };
  await assert.rejects(b.import(rehash(p=>p.result.log='/bad/path')));
  await assert.rejects(b.import(rehash(p=>p.result.atoms[0].x=-1)));
  await assert.rejects(b.import(rehash(p=>p.spec.cores=2)));
  assert.equal(await b.lookup(spec,{allowImported:true}),null);
});
