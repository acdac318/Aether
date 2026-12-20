'use strict';

const assert=require('node:assert/strict');
const {EventEmitter}=require('node:events');
const fs=require('node:fs'),os=require('node:os'),path=require('node:path');
const test=require('node:test');
const {createQueue}=require('../bridge/jobs.cjs');
const accuracy=require('../bridge/accuracy.cjs');
const python=process.env.AETHER_TEST_PYSCF_BIN;
const settings={
  kind:'NEO-SCAN',scanId:'test-hd-scan',sites:[1],basis:'cc-pvdz',charge:0,multiplicity:1,
  atoms:[{el:'H',x:.76,y:0,z:.58},{el:'O',x:0,y:0,z:0},{el:'H',x:-.76,y:0,z:.58}],
  distance:{fixed:2,moving:1,start:.98,stop:.92,points:4},
  cores:2,memoryMB:1536,workers:2,maxCycle:120,maxSeconds:120,
  startMethod:null,shareFixed:null,acceptance:'state'
};
const call=(q,op,params={})=>q.handle({action:'study',op,...params});
const compute=(q,changes={})=>call(q,'quantumStudy',{job:{...settings,...changes}});
function open(root,exe=python){
  return createQueue({root,engines:{pyscf:exe},persistent:true,reuse:false});
}
const fresh=()=>fs.mkdtempSync(path.join(os.tmpdir(),'aether-scan-'));

test('scan worker enforces the total CPU and memory budget before launch',async()=>{
  let spawned=0;
  for(const invalid of [{workers:0},{workers:3},{cores:1},{memoryMB:511},{distance:{points:1}},{scanId:'?'}]){
    await assert.rejects(accuracy.run({s:{...settings,...invalid},quantum:true,localLaunch(){spawned++}}),
      /scan worker|scan ID/);
  }
  assert.equal(spawned,0);
});

test('scan cancellation is restricted to the matching task and does not journal partial results',async t=>{
  const q=open(fresh(),process.execPath);
  t.mock.method(accuracy,'run',({controller})=>new Promise((_,reject)=>{
    controller.signal.addEventListener('abort',()=>reject(new Error('Cancelled pending scan')));
  }));
  try{
    const pending=compute(q,{cores:1,workers:1,memoryMB:256});
    const failure=assert.rejects(pending,/Cancelled pending scan/);
    assert.deepEqual(await call(q,'cancelNeoScan',{scanId:'not-the-current-scan'}),{cancelled:false});
    assert.deepEqual(await call(q,'cancelNeoScan',{scanId:settings.scanId}),{cancelled:true});
    await failure;
    assert.deepEqual(await call(q,'quantumReports'),[]);
    assert.deepEqual(await call(q,'cancelNeoScan',{scanId:settings.scanId}),{cancelled:false});
  }finally{q.shutdown()}
});

test('desktop scan launches isolated worker with per-worker threads and rejects incomplete data',async()=>{
  let launched=false;
  const controller=new AbortController();
  const localLaunch=(job,exe,args)=>{
    launched=true;
    assert.equal(job.spec.cores,1);
    assert.equal(path.basename(args.at(-1)),'neo_scan_job.py');
    assert.deepEqual(args.slice(0,-1),['-I','-B','-X','utf8']);
    const child=new EventEmitter();
    child.stdin=new EventEmitter();
    child.stdout=new EventEmitter();
    child.stderr=new EventEmitter();
    child.stdin.end=payload=>queueMicrotask(()=>{
      assert.deepEqual(JSON.parse(payload),settings);
      child.stdout.emit('data',Buffer.from(JSON.stringify({kind:'NEO-SCAN',format:'aether.neo-scan.v1',points:[]})));
      child.emit('close',0);
    });
    job.terminate=()=>child.emit('close',null);
    return child;
  };
  await assert.rejects(accuracy.run({s:settings,localLaunch,controller,quantum:true}),/incomplete NEO-HF/);
  assert.ok(launched);
});

test('live desktop worker rejects invalid input, saves real H/D scans and reopens them',
     {skip:!python,timeout:300000},async t=>{
  const root=fresh(),q=open(root);
  try{
    const info=await call(q,'inspect');
    assert.equal(info.neoScan.fork,process.platform==='linux');
    assert.ok(info.neoScan.available);
    assert.equal(info.usedSeconds,0);
    if(info.budget.maxCores<2||info.budget.maxMemoryMB<settings.memoryMB){
      t.skip('Insufficient budget for two workers');
      return;
    }
    await assert.rejects(compute(q,{script:'not allowed'}),/Unexpected NEO-HF scan request/);
    await assert.rejects(compute(q,{basis:'../secret'}),/installed PySCF molecular basis/);
    await assert.rejects(compute(q,{distance:{...settings.distance,moving:2}}),/different atoms/);
    await assert.rejects(compute(q,{acceptance:'loose'}),/state or energy/);
    if(process.platform!=='linux')await assert.rejects(compute(q,{startMethod:'fork'}),/Fork requires Linux/);
    const reference=await compute(q,{workers:1,cores:1,shareFixed:false});
    const auto=await compute(q);
    const energy=await compute(q,{startMethod:'spawn',shareFixed:true,acceptance:'energy'});
    assert.equal(reference.workers,1);
    assert.equal(auto.execution.acceptance,'state');
    assert.equal(energy.execution.coresPerWorker,1);
    assert.equal(energy.execution.memoryPerWorkerMB,768);
    assert.equal(energy.execution.requestedWorkers,2);
    assert.equal(energy.execution.requestedStartMethod,'spawn');
    assert.equal(energy.execution.requestedShareFixed,true);
    assert.equal(energy.execution.acceptance,'energy');
    for(const result of [reference,auto,energy]){
      assert.equal(result.points.length,4);
      assert.equal(result.physicalConvergence,'unresolved');
      assert.ok(result.elapsedSeconds>0&&result.execution.scanSeconds>0);
      for(const [i,p] of result.points.entries()){
        assert.equal(p.index,i);
        assert.ok(Math.abs(p.distanceAngstrom-(.98-.02*i))<1e-12);
        assert.deepEqual(p.atoms.slice(1),settings.atoms.slice(1));
        assert.deepEqual(p.sites,[1]);
        assert.equal(p.solver,'joint-verified');
        for(const iso of ['H','D']){
          assert.equal(p.neo[iso].acceptance,result.execution.acceptance);
          assert.ok(Math.abs(p.neo[iso].energyHa-reference.points[i].neo[iso].energyHa)<2e-11);
        }
        assert.equal(p.neo.deltaEnergyHa,p.neo.D.energyHa-p.neo.H.energyHa);
      }
    }
  }finally{q.shutdown()}
  const reopened=open(root);
  try{
    const rows=await call(reopened,'quantumReports');
    assert.equal(rows.length,3);
    assert.equal(rows[2].result.points[3].neo.D.acceptance,'energy');
    assert.equal(rows[1].result.execution.acceptance,'state');
  }finally{reopened.shutdown()}
});

test('stopping a real worker leaves no stored partial result',
     {skip:!python,timeout:30000},async()=>{
  const q=open(fresh());
  try{
    const pending=compute(q,{workers:1,cores:1,memoryMB:512,maxSeconds:20});
    const failure=assert.rejects(pending,/cancelled/);
    assert.deepEqual(await call(q,'cancelNeoScan',{scanId:settings.scanId}),{cancelled:true});
    await failure;
    assert.deepEqual(await call(q,'quantumReports'),[]);
  }finally{q.shutdown()}
});

test('the scan deadline includes driver setup and all distances',
     {skip:!python,timeout:30000},async()=>{
  const q=open(fresh());
  try{
    const info=await call(q,'inspect');
    const workers=Math.min(2,info.budget.maxCores,Math.floor(info.budget.maxMemoryMB/512));
    const long={workers,cores:workers,memoryMB:512*workers,maxSeconds:1,distance:{...settings.distance,points:500}};
    await assert.rejects(compute(q,long),/overall time limit/);
    assert.deepEqual(await call(q,'quantumReports'),[]);
    assert.deepEqual(await call(q,'cancelNeoScan',{scanId:settings.scanId}),{cancelled:false});
    assert.ok((await call(q,'inspect')).usedSeconds>.9);
  }finally{q.shutdown()}
});
