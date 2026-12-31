'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs'),os=require('node:os'),path=require('node:path');
const adapter=require('../bridge/pyscf-tool.cjs');
const jobs=require('../bridge/jobs.cjs');
const py='/opt/venv/bin/python3';
const h2={atoms:[{el:'H',x:0,y:0,z:-.37},{el:'H',x:0,y:0,z:.37}]};
function setup(t,mode='done'){
  const observed={shutdown:0,actions:[]};
  const secret='/home/user/private/pyscf.log';
  t.mock.method(fs,'mkdtempSync',prefix=>{
    assert.equal(path.dirname(prefix),os.tmpdir());
    return prefix+'fixture';
  });
  t.mock.method(jobs,'settings',argv=>{
    assert.deepEqual(argv,[process.platform==='win32'?'--pyscf-wsl':'--pyscf',py]);
    return {engines:{pyscf:py}};
  });
  t.mock.method(jobs,'createQueue',opts=>{
    assert.deepEqual(Object.keys(opts).sort(),['engines','root']);
    return {shutdown(){observed.shutdown++},async handle(q){
      observed.actions.push(q.action);
      if(q.action==='enqueue'){
        observed.spec=q.spec;
        if(mode==='throw')throw Error(secret);
        return {};
      }
      if(q.action==='list')return {jobs:[{status:mode,error:secret,diagnosis:{id:'unknown',evidence:secret}}]};
      if(q.action==='result')return {result:{method:secret,energy:-1.1167593074,converged:true,energyUnit:'Ha',
        task:'sp',atoms:h2.atoms,path:secret,text:secret,log:secret,name:secret,token:secret}};
      throw Error('unexpected action');
    }};
  });
  return observed;
}
test('input schema is strict plain JSON, including nested atoms and options',()=>{
  const {schema}=adapter;
  assert.deepEqual(JSON.parse(JSON.stringify(schema)),schema);
  assert.deepEqual(schema.required,['atoms']);
  for(const s of [schema,schema.properties.atoms.items,schema.properties.pyscf]){
    assert.equal(s.type,'object');assert.equal(s.additionalProperties,false);
    assert.ok(Array.isArray(s.required));
  }
  assert.equal(schema.properties.atoms.maxItems,4096);
  assert.equal(schema.properties.cores.maximum,Number(process.env.AETHER_MAX_CORES)||Math.min(1024,os.availableParallelism?.()||os.cpus().length));
  assert.equal(schema.properties.memoryMB.maximum,Number(process.env.AETHER_MAX_MEMORY_MB)||Math.min(16777216,Math.floor(Math.floor(os.totalmem()/1048576)*.75)));
  assert.equal(schema.properties.maxSeconds.maximum,Math.floor(Math.min(Number(process.env.AETHER_MAX_HOURS)||168,365*24)*3600));
});
test('refuse client paths, flags, engines, scripts, malformed coordinates and excessive work before creating any queue',async t=>{
  const seen=setup(t);
  for(const extra of [
    {engine:'orca'},{engine:'pyscf'},{name:'text'},{python:py},{args:[]},{path:'molecule.xyz'},{autoRetry:true},
    {cores:adapter.schema.properties.cores.maximum+1},{cores:0},{memoryMB:adapter.schema.properties.memoryMB.maximum+1},
    {memoryMB:255},{memoryMB:512,cores:3},{charge:1},{maxSeconds:0},{maxSeconds:adapter.schema.properties.maxSeconds.maximum+1},
    {method:'constructor'},{method:'mp2',task:'opt',pyscf:{ri:true}},{method:'ccsd(t)',basis:'def2-qzvp',atoms:Array.from({length:12},(_,i)=>({el:'O',x:i,y:0,z:0}))},
    {basis:'/path/basis'},{pyscf:{code:'print()'}},{pyscf:{newton:1}},{pyscf:{grid:10}},{pyscf:{roots:161}},{pyscf:{optSteps:901}},
    {pyscf:{massSets:[[1,2]]}},{task:'freq',pyscf:{massSets:[[1]]}},
    {task:'freq',pyscf:{massSets:[[0,.3]]}},{task:'optfreq',pyscf:{optGradientTol:1e-4}},
    {atoms:[...h2.atoms,...h2.atoms]},{atoms:new Array(4097).fill(h2.atoms[0])},
    {atoms:[{...h2.atoms[0],x:NaN}]},{atoms:[{...h2.atoms[0],file:'x'}]},
    {atoms:[{...h2.atoms[0],el:'Pb'}]},{atoms:[{...h2.atoms[0],x:Infinity}]}
  ])await assert.rejects(adapter.start(py,{...h2,...extra}).promise);
  for(const executable of ['bin/python','/tmp/tool.sh','python3','/tmp/python3 -c test','/tmp/../bin/python3','//share/bin/python3','/tmp/python3\n',undefined])
    await assert.rejects(adapter.start(executable,h2).promise);
  assert.deepEqual(seen.actions,[]);
});
test('resource preflight admits larger molecules and preserves requests above the old tool limits',async t=>{
  const seen=setup(t,'running'),caps=adapter.schema.properties;
  const cores=Math.min(caps.cores.maximum,Math.floor(caps.memoryMB.maximum/256),6);
  const memoryMB=Math.min(caps.memoryMB.maximum,8192);
  const job=adapter.start(py,{atoms:Array.from({length:34},(_,i)=>({el:'H',x:i,y:0,z:0})),
    memoryMB,cores,maxSeconds:Math.min(1800,caps.maxSeconds.maximum),
    pyscf:{maxCycle:260,grid:6,optSteps:60,basisMap:{'34':'6-31g'}}});
  job.cancel();
  await assert.rejects(job.promise,/cancelled/);
  assert.equal(seen.spec.atoms.length,34);assert.equal(seen.spec.cores,cores);assert.equal(seen.spec.memoryMB,memoryMB);
  assert.equal(seen.spec.pyscf.basisMap['34'],'6-31g');assert.equal(seen.spec.pyscf.grid,6);
  assert.ok(!Object.hasOwn(seen.spec,'maxSeconds'));
});
test('one fixed queue, sanitized success, no logs and no remote action',async t=>{
  const seen=setup(t);
  const input=structuredClone(h2);
  const job=adapter.start(py,input);
  input.atoms[0].z=123;
  const r=await job.promise;
  assert.equal(r.name,'Aether PySCF');
  assert.match(r.method,/RHF/);
  assert.equal(r.atoms[0].z,-.37);
  assert.equal(r.energy,-1.1167593074);
  assert.doesNotMatch(JSON.stringify(r),/private|\.log|token|path/);
  assert.deepEqual(seen.actions,['enqueue','list','result']);
  assert.equal(seen.spec.engine,'pyscf');
  assert.equal(seen.spec.autoRetry,false);
  assert.equal(seen.spec.cores,1);
  assert.equal(seen.spec.memoryMB,1024);
  job.cancel();assert.equal(seen.shutdown,1);
});
for(const mode of ['throw','failed'])test('does not disclose internal error text on '+mode,async t=>{
  const seen=setup(t,mode);
  await assert.rejects(adapter.start(py,h2).promise,e=>/job failed/.test(e.message)&&!e.message.includes('private'));
  assert.equal(seen.shutdown,1);
});
test('explicit cancellation and a custom deadline each shut down the whole queue once',async t=>{
  const seen=setup(t,'running');
  let expire;
  const original=global.setTimeout;
  t.mock.method(global,'setTimeout',(fn,ms,...a)=>{
    if(ms===1234000){expire=fn;return undefined}
    return original(fn,ms,...a);
  });
  const a=adapter.start(py,h2);
  a.cancel();a.cancel();
  await assert.rejects(a.promise,/cancelled/);
  assert.equal(seen.shutdown,1);
  const b=adapter.start(py,{...h2,maxSeconds:1234});
  await new Promise(resolve=>setImmediate(resolve));
  expire();
  await assert.rejects(b.promise,/1234 s/);
  assert.equal(seen.shutdown,2);
});
const live=process.env.AETHER_TEST_PYSCF_WSL||process.env.AETHER_TEST_PYSCF_BIN;
test('one optimized Hessian for H₂, HD and D₂ through the local adapter',{skip:!live},async()=>{
  const h=1.007825,d=2.014102;
  const r=await adapter.start(live,{...h2,task:'optfreq',
    pyscf:{masses:[h,h],massSets:[[h,d],[d,d]],optGradientTol:3e-6,convTol:1e-11}}).promise;
  assert.equal(r.massSeries.uniqueSpectra,3);
  const [hd,dd]=r.massSeries.variants;
  assert.ok(hd.frequencies[0]>dd.frequencies[0]&&r.frequencies[0]>hd.frequencies[0]);
  assert.ok(Math.abs(dd.frequencies[0]/r.frequencies[0]-Math.sqrt(h/d))<1e-10);
  assert.deepEqual(External.readResult(r).massSeries,r.massSeries);
  const corrupt=structuredClone(r);
  corrupt.massSeries.variants[0].deltaZpeCm=0;
  assert.throws(()=>External.readResult(corrupt));
});
test('opt-in local interpreter · real H₂ RHF and TDA via Job Center',{skip:!live},async t=>{
  for(const extra of [{},{task:'tda',basis:'def2-svp',pyscf:{roots:2}}]){
    const r=await adapter.start(live,{...h2,...extra}).promise;
    assert.equal(r.converged,true);assert.equal(r.energyUnit,'Ha');
    assert.equal(r.format,'aether.external.v1');
    assert.doesNotMatch(JSON.stringify(r),/\.log|#jobs=|\/home\/|aether-pyscf-mcp-|\\Users\\/i);
    if(extra.task)assert.ok(r.excitations.length===2&&r.excitations[0].energyEV>0);
    else assert.ok(Math.abs(r.energy+1.1167593074)<1e-7);
    t.diagnostic(r.method+' '+r.energy+' Ha');
  }
});
