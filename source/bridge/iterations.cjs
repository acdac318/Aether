'use strict';
// Closed, data-only local iteration and query vocabulary. Every new step passes
// the normal Job Center validator, project budget and FIFO scheduler again.
const {sha,conditions}=require('./evidence.cjs');
const check=(ok,reason)=>{if(!ok)throw Error(reason)};
const own=(o,k)=>Object.hasOwn(o,k);
const plain=o=>o&&typeof o==='object'&&!Array.isArray(o)&&[Object.prototype,null].includes(Object.getPrototypeOf(o));
function keys(o,allow){
  check(plain(o)&&Object.keys(o).every(k=>allow.includes(k)),'Unexpected fields. Allowed: '+allow.join(', '));
}
const numeric=(x,min,max)=>Number.isFinite(x)&&x>=min&&x<=max;
const integer=(x,min,max)=>Number.isSafeInteger(x)&&numeric(x,min,max);
const string=(x,n=128)=>typeof x==='string'&&x.trim().length>0&&x.length<=n&&!/[\x00-\x1f]/.test(x);
const clone=structuredClone;
const clean=x=>Object.fromEntries(Object.entries(x).filter(([,v])=>Number.isFinite(v)));
const variations=['basis','convTol','grid','maxCycle','diisSpace','damping','levelShift','roots','optSteps'];
const metrics=['energyHa','scfEnergyHa','correlationHa','spinSquare','absSpinExcess','maxGradientHaBohr',
  'minFrequencyCm1','imaginaryCount','dipoleDebye','firstExcitationEV','t1','d1','internalStable','externalStable'];
const differences={deltaEnergyHa:'energyHa',deltaCorrelationHa:'correlationHa',deltaDipoleDebye:'dipoleDebye',
  deltaFirstExcitationEV:'firstExcitationEV',deltaMinFrequencyCm1:'minFrequencyCm1',deltaSpinSquare:'spinSquare'};
const tests={lte:(x,y)=>x<=y,lt:(x,y)=>x<y,gte:(x,y)=>x>=y,gt:(x,y)=>x>y,eq:(x,y)=>x===y};
const flags={converged:j=>j.result?.converged??(j.diagnosis?.id==='scf'?false:null),
  optimized:j=>j.result?.optimizationConverged??null,internalStable:j=>j.result?.stability?.internal??null,
  externalStable:j=>j.result?.stability?.external??null,
  cacheHit:j=>j.status==='done'?!!j.result?.reuse?.hit:null,
  restarted:j=>!!(j.retryOf||j.intermediateFrom||j.restartFrom||j.recovered)};
const labels=['engine','task','method','basis','status','diagnosis','basisDigest','conditionDigest','geometryDigest','reference','integrals','hamiltonian','solvent','xc'];
const scalar=['charge','multiplicity','atomCount','cores','memoryMB','scratchMB'];
const ranges=[...metrics.filter(x=>!own(flags,x)),'elapsedSeconds','convTol','effectiveSCFTolerance','maxCycle','grid','started','ended'];
const filterNames=[...labels,...scalar,...Object.keys(flags),'query','elements','conditions','ranges','afterId','limit','includeSettings'];
const info={variations,metrics:[...metrics,...Object.keys(differences)],comparators:Object.keys(tests),filters:filterNames,ranges,
  maxSteps:64,maxSeconds:86400,execution:'local pyscf · fresh · no automatic job retry'};
const ops={searchJobs:['options'],planIteration:['name','spec','options'],startIteration:['id','digest'],iteration:['id'],stopIteration:['id']};
function observe(j){
  const r=j.result||{},s=(j.spec.multiplicity-1)*.5,f=r.frequencies||r.modes?.map(x=>x.frequency);
  return clean({energyHa:r.energy,scfEnergyHa:r.scfEnergy,correlationHa:r.correlationEnergy,spinSquare:r.spinSquare,
    absSpinExcess:Number.isFinite(r.spinSquare)?Math.abs(r.spinSquare-s*(s+1)):null,maxGradientHaBohr:r.maxGradientHaBohr,
    minFrequencyCm1:f?.length?f.reduce((a,x)=>Math.min(a,x),Infinity):null,
    imaginaryCount:f?.length?f.filter(x=>x<0).length:null,dipoleDebye:r.dipoleDebye,
    firstExcitationEV:r.excitations?.[0]?.energyEV,t1:r.diagnostics?.t1,d1:r.diagnostics?.d1,
    internalStable:typeof r.stability?.internal==='boolean'?+r.stability.internal:null,
    externalStable:typeof r.stability?.external==='boolean'?+r.stability.external:null});
}
function summarize(j){
  const s=j.spec,r=j.result||{},p=s.pyscf||{},e=r.electronicSettings||{},v=conditions(j);
  return {id:j.id,name:s.name,status:j.status,diagnosis:j.diagnosis?.id??null,
    engine:s.engine,method:s.method,basis:s.basis,task:s.task,charge:s.charge,multiplicity:s.multiplicity,
    atomCount:s.atoms.length,cores:s.cores,memoryMB:s.memoryMB,scratchMB:s.scratchMB,
    geometryDigest:sha(s.atoms.map(({el,x,y,z})=>[el,x,y,z])),conditionDigest:v.signature,basisDigest:r.basisDigest??null,
    reference:v.values.reference,integrals:v.values.integrals,hamiltonian:v.values.hamiltonian,solvent:s.orcaLab?.solvation??p.solvent??'none',xc:e.xc??null,
    ...observe(j),...Object.fromEntries(Object.entries(flags).map(([k,fn])=>[k,fn(j)])),
    ...clean({grid:p.grid,maxCycle:p.maxCycle,convTol:p.convTol,effectiveSCFTolerance:r.effectiveSCFTolerance,
      started:j.started,ended:j.ended,elapsedSeconds:((j.ended??Date.now())-j.started)/1000})};
}
function checkSubset(obj,depth=0){
  check(depth<6&&plain(obj)&&Object.keys(obj).length>0,'Use a nonempty conditions object');
  for(const [k,v] of Object.entries(obj)){
    check(/^[a-zA-Z][a-zA-Z0-9_-]{0,48}$/.test(k)&&!['constructor','prototype'].includes(k),'Invalid condition key');
    if(plain(v))checkSubset(v,depth+1);
    else check(typeof v==='boolean'||string(v)||Number.isFinite(v),'Conditions must be scalar values');
  }
}
function subset(obj,pattern){
  return plain(obj)&&Object.entries(pattern).every(([k,v])=>own(obj,k)&&(plain(v)?subset(obj[k],v):obj[k]===v));
}
function search(jobs,o){
  keys(o,filterNames);
  const {afterId=0,limit=50,query,elements,conditions:pattern,ranges:bounds={},includeSettings=false}=o;
  check(typeof includeSettings==='boolean','Expected boolean includeSettings');
  check(integer(afterId,0,100000)&&integer(limit,1,250),'Expected afterId and limit 1–250');
  if(own(o,'query'))check(string(query,256),'Invalid search text');
  if(own(o,'elements'))check(Array.isArray(elements)&&elements.length>0&&elements.length<=103&&
    elements.every(k=>typeof k==='string'&&/^[A-Z][a-z]?$/.test(k)),'Expected element symbols');
  const exact=[...labels,...scalar,...Object.keys(flags)].filter(k=>own(o,k));
  for(const k of exact)check(labels.includes(k)?string(o[k]):scalar.includes(k)?Number.isSafeInteger(o[k]):typeof o[k]==='boolean','Invalid filter '+k);
  if(own(o,'conditions')){
    keys(pattern,['pyscf','advanced','orcaLab','psi4','autoRetry']);
    check(JSON.stringify(pattern).length<=8192,'Condition filter too large');checkSubset(pattern);
  }
  keys(bounds,ranges);
  for(const b of Object.values(bounds)){
    keys(b,['min','max']);
    check(Object.keys(b).length>0&&Object.values(b).every(Number.isFinite)&&(b.min??-Infinity)<=(b.max??Infinity),'Invalid numeric bounds');
  }
  const rows=[];
  const end=Math.min(jobs.length,afterId+2000);
  for(let i=afterId;i<end;i++){
    const j=jobs[i],s=j.spec;
    if(query&&![s.name,s.method,s.engine,s.basis,s.task,j.status,j.reason,j.diagnosis?.id].some(x=>x?.toLowerCase().includes(query.toLowerCase())))continue;
    if(elements&&!elements.every(el=>s.atoms.some(a=>a.el===el)))continue;
    if(pattern&&!subset(s,pattern))continue;
    if(exact.some(k=>own(s,k)&&s[k]!==o[k]))continue;
    const row=summarize(j);
    if(!exact.every(k=>row[k]===o[k])||!Object.entries(bounds).every(([k,b])=>numeric(row[k],b.min??-Infinity,b.max??Infinity)))continue;
    if(rows.length===limit)return {rows,nextAfterId:rows.at(-1).id};
    if(includeSettings){
      row.settings={autoRetry:s.autoRetry};
      for(const key of ['pyscf','advanced','orcaLab','psi4']){
        if(s[key])row.settings[key]=Object.fromEntries(Object.entries(s[key]).filter(([,x])=>typeof x==='boolean'||string(x)||Number.isFinite(x)));
      }
    }
    rows.push(row);
  }
  return {rows,nextAfterId:end<jobs.length?end:null};
}
function clauses(p){
  if(plain(p)&&(own(p,'all')||own(p,'any'))){
    const mode=own(p,'all')?'all':'any';
    keys(p,[mode]);
    check(Array.isArray(p[mode])&&p[mode].length>0&&p[mode].length<=8,'Use 1–8 tests');
    return {mode,rules:p[mode]};
  }
  return {mode:'all',rules:[p]};
}
function validateOptions(o,s,remaining){
  keys(o,['field','values','predicate','consecutive','maxSeconds']);
  const {field,values:v,predicate,consecutive=1,maxSeconds}=o;
  check(variations.includes(field),'Unsupported variation');
  check(Array.isArray(v)&&integer(v.length,1,64)&&new Set(v).size===v.length&&v.every(x=>field==='basis'?string(x,48):Number.isFinite(x)),'Provide 1–64 distinct scalar settings');
  check(integer(maxSeconds,1,86400)&&maxSeconds*1000<=remaining,'Iteration time exceeds the project budget or 1–86400 seconds');
  const {rules}=clauses(predicate);
  for(const r of rules){
    keys(r,['metric','op','value']);
    check(info.metrics.includes(r.metric)&&typeof r.op==='string'&&own(tests,r.op)&&Number.isFinite(r.value),'Invalid numerical predicate');
    if(own(differences,r.metric))check(r.value>=0,'Absolute differences require a nonnegative target');
  }
  const hasDelta=rules.some(x=>own(differences,x.metric));
  check(integer(consecutive,1,v.length-(hasDelta?1:0)),'Not enough samples for consecutive checks');
  const method=s.method,p=s.pyscf,opts=s.task.startsWith('opt'),td=['tda','tddft'].includes(s.task);
  check(field!=='basis'||!Object.keys(p.basisMap).length,'A basis sweep requires a uniform basis');
  check(field!=='grid'||(!/^(?:r|u|ro|g)?hf$/.test(method)&&(!PySCFOptions.correlated.includes(method)||method==='b2plyp')),'Select a DFT grid method');
  check(field!=='roots'||td||method.startsWith('eom-'),'Roots require excited states');
  check(field!=='optSteps'||opts,'optSteps requires optimization');
  check(field!=='convTol'||s.task!=='opt'||!['ccsd','mp2'].includes(method)||v.every(x=>x<=1e-11),'Correlated optimization clamps looser SCF thresholds');
  check(!['diisSpace','damping','levelShift'].includes(field)||!p.newton,'Select conventional SCF for DIIS and damping controls');
  for(const rule of rules){
    const k=differences[rule.metric]||rule.metric;
    check(k!=='firstExcitationEV'||td,'Select TDA or TDDFT for excitation energies');
    check(k!=='maxGradientHaBohr'||opts,'Select an optimization for gradients');
    check(!['minFrequencyCm1','imaginaryCount'].includes(k)||s.task.endsWith('freq'),'Select frequency analysis');
    check(!['t1','d1'].includes(k)||['ccsd','ccsd(t)'].includes(method),'Select CCSD for diagnostics');
    check(k!=='internalStable'||p.stability!=='none','Enable internal stability');
    check(k!=='externalStable'||p.stability==='both','Enable external stability');
    check(k!=='correlationHa'||PySCFOptions.correlated.includes(method),'Select a correlated method');
  }
  return clone({...o,consecutive});
}
function evaluate(predicate,reading,previous){
  const {mode,rules}=clauses(predicate),outcomes=[];
  for(const {metric,op,value} of rules){
    const k=differences[metric]||metric;
    check(Number.isFinite(reading[k]),'Metric not reported: '+k);
    if(own(differences,metric)&&!previous)return {pass:null,tests:[],baseline:true};
    const actual=own(differences,metric)?Math.abs(reading[k]-previous[k]):reading[k];
    check(Number.isFinite(actual),'Missing previous value: '+k);
    outcomes.push({metric,op,value,actual,pass:tests[op](actual,value)});
  }
  return {pass:mode==='any'?outcomes.some(x=>x.pass):outcomes.every(x=>x.pass),tests:outcomes};
}
const digest=p=>sha([p.id,p.name,p.created,p.spec,p.options]);
const brief=p=>({id:p.id,name:p.name,status:p.status,digest:p.digest,created:p.created,started:p.started,ended:p.ended,
  reason:p.reason,completed:p.steps.length,activeJob:p.job,limit:p.options.values.length,streak:p.streak});
function create({data,jobs,clean:validate,enqueue,get,pendingCap,save,stopJob,remaining,done}){
  const plans=data.iterations??=[],timers=new Map();
  for(const p of plans){
    if(p.status==='running')finish(p,'interrupted','Controller interrupted. Review results and create a new plan.');
    if(p.steps.some(x=>x.status==='done'&&jobs[x.id-1]?.status!=='done')){
      finish(p,'interrupted','A referenced result is missing or changed. Review the recorded observations.');
    }
  }
  const variation=(p,value)=>{
    const s=clone(p.spec);
    if(p.options.field==='basis')s.basis=value;else s.pyscf[p.options.field]=value;
    return validate(s);
  };
  const find=id=>{check(integer(id,1,plans.length)&&plans[id-1]?.id===id,'Unknown iteration');return plans[id-1]};
  function finish(p,status,reason){
    clearTimeout(timers.get(p.id));timers.delete(p.id);
    if(status==='interrupted'&&p.job){p.interruptedJob=p.job;delete p.job}
    p.status=status;p.ended=Date.now();p.reason=reason;
  }
  function cancel(p,status){
    finish(p,status,status==='timeout'?'Iteration time limit reached':'Stopped by operator');
    if(p.job){
      const j=get(p.job);
      if(['running','queued'].includes(j.status))stopJob(j);
      p.cancelledJob=p.job;delete p.job;
    }
  }
  function step(p){
    if(p.status!=='running')return;
    try{
      if(Date.now()>=p.deadline)return cancel(p,'timeout');
      if(p.job){
        const job=get(p.job);
        if(!done(job))return;
        const entry={id:job.id,setting:p.options.values[p.steps.length],status:job.status,ended:job.ended};
        p.steps.push(entry);delete p.job;
        if(job.status!=='done')return finish(p,job.status==='stopped'?'stopped':'failed',job.diagnosis?.id||job.status);
        check(job.policy==='fresh'&&!job.result?.reuse?.hit&&!job.restartFrom&&!job.intermediateFrom&&job.result?.converged===true,'A fresh converged result is required');
        entry.reading=observe(job);
        if(Number.isFinite(job.result.effectiveSCFTolerance))entry.effectiveSCFTolerance=job.result.effectiveSCFTolerance;
        if(typeof job.result.newtonFallback==='boolean')entry.newtonFallback=job.result.newtonFallback;
        entry.resultDigest=sha(job.result);
        entry.evaluation=evaluate(p.options.predicate,entry.reading,p.steps.at(-2)?.reading);
        p.streak=entry.evaluation.pass?p.streak+1:0;
        if(p.streak>=p.options.consecutive)return finish(p,'satisfied','Requested predicate satisfied');
        if(p.steps.length===p.options.values.length)return finish(p,'exhausted','All proposed settings consumed');
      }
      if(jobs.filter(j=>!done(j)).length>=pendingCap)return;
      check(digest(p)===p.digest,'Iteration plan changed');
      const next=variation(p,p.options.values[p.steps.length]);
      check(next.engine==='pyscf'&&!next.autoRetry,'Only local manual PySCF jobs');
      enqueue(next,undefined,false,false,'fresh',undefined,true);
      p.job=jobs.length;
      get(p.job).reason='Iteration '+p.id+' / '+(p.steps.length+1)+' · '+p.name;
    }catch(e){finish(p,'blocked',String(e.message).slice(0,300))}
  }
  function handle(d){
    keys(d,['action','op',...ops[d.op]]);
    if(d.op==='searchJobs')return search(jobs,d.options);
    if(d.op==='planIteration'){
      check(plans.length<1000&&string(d.name,96),'Check plan name or project plan count');
      check(d.spec?.engine==='pyscf'&&!d.spec.autoRetry,'Use local PySCF without automatic retries');
      const spec=clone(validate(d.spec));
      check(JSON.stringify(spec).length<=262144,'Plan specification exceeds 256 KiB');
      const options=validateOptions(d.options,spec,remaining());
      const p={id:plans.length+1,name:d.name.trim(),spec,options,created:Date.now(),status:'proposed',steps:[],streak:0};
      for(const v of options.values)variation(p,v);
      p.digest=digest(p);plans.push(p);save();return clone(p);
    }
    const p=find(d.id);
    if(d.op==='iteration')return clone(p);
    if(d.op==='startIteration'){
      check(p.status==='proposed'&&p.digest===d.digest&&p.digest===digest(p),'Review and confirm an unchanged, unused plan digest');
      check(jobs.filter(j=>!done(j)).length<pendingCap&&plans.filter(t=>t.status==='running').length<pendingCap,'Queue full');
      const spec=validate(p.spec);check(spec.engine==='pyscf'&&!spec.autoRetry,'Only local manual PySCF jobs');
      validateOptions(p.options,spec,remaining());
      for(const v of p.options.values)variation(p,v);
      p.started=Date.now();p.deadline=p.started+p.options.maxSeconds*1000;p.status='running';
      const timer=setTimeout(()=>{if(p.status==='running'){cancel(p,'timeout');save()}},p.options.maxSeconds*1000);
      timer.unref();timers.set(p.id,timer);step(p);
    }else{
      check(['proposed','running'].includes(p.status),'Iteration is already closed');
      cancel(p,'stopped');
    }
    save();return clone(p);
  }
  return {handle,advance:()=>plans.forEach(step),report:()=>plans.map(brief),pause:()=>{
    for(const p of plans)if(p.status==='running')finish(p,'interrupted','Controller closed. Review and create a new plan.');
  }};
}
module.exports={ops,info,create};
