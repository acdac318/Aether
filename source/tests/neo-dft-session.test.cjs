'use strict';
const assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const vm=require('node:vm'),test=require('node:test');

function openStudy(call,language='en'){
  const nodes=Object.create(null),atoms=[
    {el:'O',x:0,y:0,z:0},{el:'H',x:0,y:.757,z:.586},{el:'H',x:0,y:-.757,z:.586}
  ];
  const checked=[2,3].map(qh=>({checked:true,dataset:{qh}}));
  const get=id=>nodes[id]??={
    value:'',checked:false,hidden:false,disabled:false,
    querySelector:()=>({}),querySelectorAll:()=>checked,checkValidity:()=>true,
    addEventListener(event,fn){this['on'+event]=fn;}
  };
  const control=id=>get('qs'+id);
  let task;
  const ctx={
    document:{getElementById:get},actions:{},state:{m:{name:'Water',atoms}},view:{selected:[1,2]},
    interfaceLanguage:language,structuredClone,esc:String,show:()=>{},panel:{querySelectorAll:()=>checked},
    studyAPI:{ready:()=>true,call},TaskDesk:{options:()=>()=>{},submit:record=>{task=record;}},
    select(label,id,options){Object.assign(get(id),{label,value:Object.keys(options)[0],options});return '';},
    field(label,id,n){get(id).valueAsNumber=n;return '';}
  };
  control('NB').value='PB4-D';control('Iso2').value='H';control('Iso3').value='H';
  vm.runInNewContext(fs.readFileSync(path.join(__dirname,'../src/quantum-study.js'),'utf8'),ctx);
  ctx.actions.neoStudy();
  const change=(id,value)=>{
    const el=control(id);
    if(typeof value==='boolean')el.checked=value;else el.value=value;
    (el.onchange||el.oninput)?.();
  };
  return {control,change,scan(){
    let request;
    ctx.actions.isotopeStudy=input=>{request=input;};
    control('DistanceScan').onclick();
    return request;
  },run(){
    task=null;control('Run').onclick();
    assert.ok(task,control('Status').textContent);
    return task.compute();
  }};
}

test('NEO-HF scan shortcut carries the selected basis and one-based hydrogen sites',()=>{
  const {control,change,scan}=openStudy(()=>{throw Error('The shortcut should open the H/D setup before submission');});
  assert.equal(control('DistanceScan').hidden,false);
  change('Basis','cc-pvdz');
  assert.deepEqual(structuredClone(scan()),{mode:'neoScan',basis:'cc-pvdz',sites:[2,3]});
  change('Kind','NEO-DFT');
  assert.equal(control('DistanceScan').hidden,true);
});

test('study settings send the predictor only for supported jobs',()=>{
  const {control,change,run}=openStudy((op,{job})=>{
    assert.equal(op,'quantumStudy');
    return job;
  },'ja');
  assert.equal(control('DftRow').hidden,true);
  change('Kind','NEO-DFT');
  assert.equal(control('DftRow').hidden,false);
  assert.equal(control('DftSolver').label,'基底状態の解法');
  assert.equal(control('DftSolver').value,'auto');
  assert.equal(run().neoDftSolver,'auto');
  change('DftSolver','standard');
  assert.equal(run().neoDftSolver,'standard');
  change('DftSolver','semi');
  change('Epc','none');
  assert.equal(run().neoDftSolver,'auto');
  change('Epc','epc17-2');
  change('DftSolver','semi');
  assert.equal(run().neoDftSolver,'semi');
  for(const [id,value,restore] of [['Opt',true,false],
     ['Deriv','gradient','energy'],['OptimizeBasis',true,false],['NB','{"s":[2,8]}','PB4-D']]){
    change(id,value);
    assert.ok(control('DftSolver').disabled);
    assert.equal(run().neoDftSolver,undefined);
    change(id,restore);
    assert.equal(run().neoDftSolver,'semi');
  }
  change('Kind','NEO-TDDFT');
  assert.equal(run().neoDftSolver,'semi');
  change('Kind','NEO-HF');
  assert.equal(run().neoDftSolver,undefined);
});

const python=process.env.AETHER_TEST_PYSCF_BIN;
test('auto without EPC runs the coupled RKS proposal through the desktop queue',
     {skip:!python},async()=>{
  const {createQueue}=require('../bridge/jobs.cjs');
  const root=fs.mkdtempSync(path.join(os.tmpdir(),'aether-rks-auto-'));
  const q=createQueue({root,persistent:true,engines:{pyscf:python}});
  try{
    const {change,run}=openStudy((op,{job})=>q.handle({action:'study',op,job:structuredClone(job)}));
    change('Kind','NEO-TDDFT');
    change('Basis','sto-3g');
    change('Epc','none');
    change('Iso3','D');
    const result=await run();
    assert.equal(result.epFunctional,'none');
    assert.equal(result.nuclei[1].isotope,'D');
    assert.ok(result.converged&&result.states.length>0&&result.residualHa<1e-8);
    if(result.neoDftSolver){
      assert.equal(result.neoDftSolver,'joint-verified');
      assert.equal(result.trace.at(-1).stage,'full-verification');
    }
    const [saved]=await q.handle({action:'study',op:'quantumReports'});
    assert.equal(saved.job.neoDftSolver,'auto');
    assert.equal(saved.result.energyHa,result.energyHa);
  }finally{q.shutdown();}
});

test('desktop NEO-DFT job runs through IPC and retains the verification record',
     {skip:!python},async()=>{
  const {createQueue}=require('../bridge/jobs.cjs');
  const root=fs.mkdtempSync(path.join(os.tmpdir(),'aether-dft-'));
  const open=()=>createQueue({root,persistent:true,engines:{pyscf:python}});
  const q=open();
  try{
    const {change,run}=openStudy((op,{job})=>q.handle({action:'study',op,job:structuredClone(job)}));
    change('Kind','NEO-TDDFT');
    change('Solver','mo');
    change('DftSolver','semi');
    const result=await run();
    assert.equal(result.neoDftSolver,'semi-verified');
    assert.equal(result.trace.at(-1).stage,'full-verification');
    assert.ok(Math.abs(result.energyHa+76.27846585662718)<2e-10);
    assert.ok(Math.abs(result.states[0].excitationEV-.576323078)<1e-6);
  }finally{q.shutdown();}
  const reopened=open();
  try{
    const [report]=await reopened.handle({action:'study',op:'quantumReports'});
    assert.equal(report.job.neoDftSolver,'semi');
    assert.equal(report.job.responseSolver,'mo');
    assert.equal(report.result.neoDftSolver,'semi-verified');
    assert.equal(report.result.trace.at(-1).stage,'full-verification');
  }finally{reopened.shutdown();}
});
