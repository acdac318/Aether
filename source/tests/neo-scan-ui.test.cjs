'use strict';
const assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const vm=require('node:vm'),test=require('node:test'),crypto=require('node:crypto');

const source=fs.readFileSync(path.join(__dirname,'../src/isotope-ui.js'),'utf8');
const capabilities={engines:['pyscf'],neoScan:{available:true,fork:false},
  usedSeconds:7,budget:{maxHours:1,maxCores:4,maxMemoryMB:4096}};
const flush=()=>new Promise(resolve=>setImmediate(resolve));

async function openScan({language='en',origin={mode:'neoScan',basis:'6-31g',sites:[2]},ready=true,
  call=async(op,payload)=>op==='inspect'?capabilities:payload}={}){
  const nodes=Object.create(null),downloads=[],calls=[];
  let task;
  const sites=[2,3].map(n=>({checked:!!origin?.sites?.includes(n),dataset:{isoH:String(n)}}));
  const get=id=>nodes[id]??={
    value:'',checked:false,hidden:false,isConnected:true,disabled:false,closest:()=>null,
    get valueAsNumber(){return this.value===''?NaN:Number(this.value);},
    querySelectorAll:q=>sites.filter(s=>!q.includes(':checked')||s.checked),
    querySelector(q){return this.querySelectorAll(q)[0];}
  };
  const control=id=>get('iso'+id);
  const ctx={document:{getElementById:get},crypto,actions:{},structuredClone,
    state:{m:{name:'Water',atoms:[{el:'O',x:0,y:0,z:0},{el:'H',x:0,y:.757,z:.586},{el:'H',x:0,y:-.757,z:.586}]}},
    view:{selected:[]},interfaceLanguage:language,esc:String,show:()=>{},opt:()=>'',download:(...args)=>downloads.push(args),
    AetherIsotopeLab:{pickerHTML:()=>'',isD:()=>false,create:()=>({showLab:()=>false})},
    AetherPlot:{pairs:x=>x,svg:()=>'<svg width="500"></svg>'},
    QuantumStudy:{ready:()=>ready},studyAPI:{call(op,payload){calls.push([op,payload]);return call(op,payload);}},
    TaskDesk:{submit:record=>{task=record;},options(){
      const values=Object.entries(nodes).map(([key,node])=>[key,node.value,node.checked]);
      return ()=>values.forEach(([key,value,checked])=>Object.assign(get(key),{value,checked}));
    }},
    select(label,id,options){Object.assign(get(id),{label,value:Object.keys(options)[0],options});return '';},
    field(label,id,value){Object.assign(get(id),{label,value:String(value)});return '';}
  };
  vm.runInNewContext(source,ctx);
  ctx.actions.isotopeStudy(origin);
  await flush();
  const change=(id,value)=>{
    const target=control(id);
    target.value=String(value);
    if(id==='Mode')target.onchange();
    else control('Controls').oninput({target});
  };
  return {control,change,sites,downloads,calls,run(){
    task=null;
    assert.equal(control('Run').disabled,false,control('Status').textContent);
    control('Run').onclick();
    assert.ok(task,control('Status').textContent);
    return task;
  }};
}

test('H/D scan submits strict automatic settings, restores the result and keeps cancellation scoped',async()=>{
  const {control,change,run,calls,downloads}=await openScan();
  assert.equal(control('Mode').value,'neoScan');
  assert.equal(control('ScanProcess').hidden,true);
  assert.match(control('ScanBudget').textContent,/3593 s/);
  change('ScanPoints',2);
  const task=run(),{job}=await task.compute();
  assert.equal(calls.at(-1)[0],'quantumStudy');
  assert.equal(job.kind,'NEO-SCAN');
  assert.equal(job.method,'rhf');
  assert.equal(job.basis,'6-31g');
  assert.deepEqual([...job.sites],[2]);
  assert.deepEqual({...job.distance},{fixed:1,moving:2,start:.8616,stop:1.053,points:2});
  assert.equal(job.workers,2);
  assert.equal(job.acceptance,'state');
  assert.equal(job.startMethod,null);
  assert.equal(job.shareFixed,null);
  assert.ok(job.scanId);
  await task.stop();
  assert.equal(calls.at(-1)[0],'cancelNeoScan');
  assert.equal(calls.at(-1)[1].scanId,job.scanId);
  change('ScanAccept','energy');
  const result={elapsedSeconds:3.4,execution:{workers:2,startMethod:'spawn',sharedFixed:false,acceptance:'state'},
    recovery:{reason:'worker exit',method:'isolated retry',exitCodes:[3221225477]},
    points:[job.distance.start,job.distance.stop].map((distanceAngstrom,index)=>({
      index,distanceAngstrom,solver:'joint-verified',neo:{
        H:{converged:true,energyHa:-76.01,jointResidual:6e-11},
        D:{converged:true,energyHa:-76.02,jointResidual:3e-11},deltaEnergyHa:-.01}
    }))};
  task.present(result);
  await flush();
  assert.equal(control('ScanAccept').value,'state');
  assert.equal(control('ScanPoints').value,'2');
  assert.match(control('Result').innerHTML,/Energy and density/);
  assert.match(control('Result').innerHTML,/isolated retry · 3221225477/);
  control('CSV').onclick();
  assert.match(downloads.at(-1)[1],/H_Ha,D_Ha,D_minus_H_Ha/);
  control('JSON').onclick();
  assert.equal(JSON.parse(downloads.at(-1)[1]).result.points.length,2);
  task.configure('Worker interrupted');
  await flush();
  assert.equal(control('Status').textContent,'Worker interrupted');
  result.points[0].neo.H.converged=false;
  assert.throws(()=>task.present(result),/unconverged/);
});

test('scan inputs validate resources, warn for energy-only and restrict fork to supported settings',async()=>{
  const {change,control,run}=await openScan({language:'ja',
    call:async(op,payload)=>op==='inspect'?{...capabilities,neoScan:{available:true,fork:true}}:payload});
  assert.equal(control('ScanProcess').hidden,false);
  assert.equal(control('ScanAccept').label,'収束判定');
  change('ScanAccept','energy');
  assert.equal(control('ScanWarning').hidden,false);
  change('ScanShare','off');
  change('ScanMethod','fork');
  change('ScanCores',4);
  assert.equal(control('Run').disabled,true);
  change('ScanCores',2);
  change('ScanMemory',511);
  assert.equal(control('Run').disabled,true);
  change('ScanMemory',1024);
  change('ScanFixed',2);
  assert.equal(control('ScanMoving').value,'1');
  const {job}=await run().compute();
  assert.equal(job.acceptance,'energy');
  assert.equal(job.startMethod,'fork');
  assert.equal(job.shareFixed,false);
});

test('ordinary isotope jobs retain their own settings and Web can save the scan for Desktop',async()=>{
  const {control,change,run}=await openScan({origin:{sites:[2]}});
  assert.equal(control('Mode').value,'molecule');
  assert.equal(control('Scan').hidden,true);
  change('Basis','cc-pvdz');
  change('Mode','neoScan');
  assert.equal(control('Basis').value,'cc-pvdz');
  change('Mode','molecule');
  const {job}=await run().compute();
  assert.equal(job.kind,'ISOTOPE');
  assert.equal(job.distance,undefined);
  const web=await openScan({ready:false,origin:{mode:'neoScan'}});
  assert.equal(web.calls.length,0);
  assert.equal(web.control('Run').disabled,true);
  web.control('Save').onclick();
  const input=JSON.parse(web.downloads[0][1]);
  assert.equal(input.kind,'NEO-SCAN');
  assert.deepEqual(input.sites,[2]);
  assert.equal(input.scanId,undefined);
});

const python=process.env.AETHER_TEST_PYSCF_BIN;
test('NEO scan travels through desktop study IPC and reopens the actual water results',{skip:!python},async()=>{
  const {createQueue}=require('../bridge/jobs.cjs');
  const root=fs.mkdtempSync(path.join(os.tmpdir(),'aether-neo-gui-'));
  const q=createQueue({root,persistent:true,engines:{pyscf:python}});
  try{
    const {change,control,run}=await openScan({call:async(op,payload)=>q.handle({action:'study',op,...structuredClone(payload)})});
    change('Basis','sto-3g');change('ScanPoints',2);
    const task=run(),result=await task.compute();
    assert.equal(result.converged,true);
    assert.equal(result.execution.acceptance,'state');
    assert.equal(result.execution.requestedStartMethod,null);
    assert.equal(result.points.length,2);
    assert.ok(result.points.every(({neo})=>neo.H.converged&&neo.D.converged&&Number.isFinite(neo.deltaEnergyHa)));
    task.present(result);
    await flush();
    assert.match(control('Result').innerHTML,/E\(H\) \/ Ha/);
  }finally{q.shutdown();}
});
