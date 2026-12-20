'use strict';
// A single Job Center owns the journal. Disk contents are never commands.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const check=(b,msg)=>{if(!b)throw Error(msg)};
const text=(s,n=2048)=>{check(typeof s==='string'&&s.trim()&&s.length<=n,'Invalid text');return s.trim()};
const hash=s=>crypto.createHash('sha256').update(s).digest('hex');
const done=j=>['failed','done','stopped','interrupted'].includes(j?.status);
const projectState=require('./project-state.cjs');
const iterations=require('./iterations.cjs');
const reportArgs=['offset?','limit?','summary?'];
const ops={
  ...iterations.ops,
  interpret:['molecule','options','line?'],getPlan:[],setPlan:['actor','expectedRevision','options','molecule','line?'],basisSearch:['query'],basisFetch:['name','elements'],
  quantumStudy:['job'],cancelNeoScan:['scanId'],quantumReports:reportArgs,theorySpectrum:['job'],spectrumReports:reportArgs,accuracy:['job'],accuracyReports:reportArgs,getView:[],setView:['actor','expectedRevision','view'],verifyArchive:['archive'],
  packageList:[],packageLimits:[],packageMethods:[],packageCalculate:['key','sha256','molecule','options?'],packageRun:['key','job','sha256'],
  inspect:[],preflight:['spec'],submit:['spec','reason?'],snapshot:[],note:['title','text','kind?'],search:['query'],
  validate:['id'],compare:['ids','reference?','toleranceHa?'],workflow:['name','nodes'],resume:['id'],retryFailed:['id'],
  revise:['id','key','spec'],export:[],budget:['maxHours','maxCores','maxMemoryMB','maxCost'],
  blindCase:['id'],review:['id','reviewer','digest','verdict','text'],reviews:['id'],propose:['options'],sketch:['text','mode?'],dispatch:['molecule','options'],adaptive:['molecule','options'],figure:['molecule','options','format?']
};
function write(file,obj){
  const tmp=file+'.tmp';
  const fd=fs.openSync(tmp,'w',0o600);
  try{fs.writeFileSync(fd,JSON.stringify(obj));fs.fsyncSync(fd)}finally{fs.closeSync(fd)}
  // Sync clients can briefly hold the previous journal open on Windows.
  // Never delete the last committed copy to work around a sharing violation.
  for(let i=0;;i++){
    try{fs.renameSync(tmp,file);return}
    catch(e){
      if(process.platform!=='win32'||!['EPERM','EACCES','EBUSY'].includes(e.code)||i>=6)throw e;
      Atomics.wait(new Int32Array(new SharedArrayBuffer(4)),0,0,8<<i);
    }
  }
}
function audit(j){
  const r=j.result||{},s=j.spec,f=r.frequencies||r.modes?.map(m=>m.frequency),spin=(s.multiplicity-1)/2;
  const v={scf_converged:r.converged===true?true:'unchecked',
    minimum:minimum(j),property_origins:r.propertyOrigins||null,geometry_converged:r.optimizationConverged===true?true:'unchecked',max_gradient_Ha_Bohr:r.maxGradientHaBohr??null,
    imaginary_frequencies:f?.length?f.filter(x=>x<0).length:null,
    below_minus_20_cm:f?.length?f.filter(x=>x<-20).length:null,
    wavefunction_stability:r.stability||'unchecked',basis_convergence:'unchecked',independent_verification:'unchecked',
    spin_square:r.spinSquare??null,spin_excess:Number.isFinite(r.spinSquare)?r.spinSquare-spin*(spin+1):null};
  if(r.activeSpace?.occupations)v.natural_occupations=r.activeSpace.occupations;
  const next=[];
  if(j.status==='failed')next.push('read_diagnosis');
  if(j.status==='interrupted')next.push('resume');
  if(j.status==='done'){
    if(v.imaginary_frequencies)next.push('inspect_imaginary_modes','verify_irc_endpoints');
    if(v.imaginary_frequencies===null)next.push('frequency_analysis');
    if(!r.stability)next.push('stability_analysis');
    if(r.stability?.internal===false||r.stability?.external===false)next.push('reoptimize_scf_solution');
    if(v.spin_excess!=null&&Math.abs(v.spin_excess)>.1)next.push('check_spin_contamination');
    if(v.natural_occupations?.some(x=>x>.2&&x<1.8))next.push('review_active_space');
    next.push('larger_basis_single_point','independent_engine');
  }
  return {id:j.id,execution:j.status==='done'?'completed':j.status,energy_hartree:r.energy??null,validation:v,
    failure:j.error?{code:j.diagnosis?.id||'ENGINE',cause:j.error,advice:j.diagnosis?.advice||'Inspect the output and check engine availability.'}:null,
    recommended_next_steps:next};
}
const {compare,minimum,sha}=require('./evidence.cjs');
function open({localLaunch,limits,packageSlots=Infinity,pendingCap=12,root,jobs,machine,engines,validate,enqueue,list,persistent,stopJob}){
  const ledger=path.join(root,'study.json');
  const max={maxCores:Math.min(machine().cores,limits?.maxCores??Infinity),maxMemoryMB:Math.min(Math.floor(machine().memoryMB*.75),limits?.maxMemoryMB??Infinity),maxHours:Math.min(365*24,Number(process.env.AETHER_MAX_HOURS)||168),maxCost:0};
  check(max.maxHours>0,'Invalid AETHER_MAX_HOURS');
  const data=persistent&&fs.existsSync(ledger)?JSON.parse(fs.readFileSync(ledger,'utf8')):{format:'aether.study.v1',notes:[],workflows:[],budget:{...max},revision:0,records:[]};
  check(data.format==='aether.study.v1','Unrecognized study');
  for(const k in max)data.budget[k]=Math.min(max[k],data.budget[k]);
  const budget=data.budget;
  // Keep the journal small. A successful result becomes durable before its
  // index entry is committed. Legacy inline entries remain readable.
  const reportDir=path.join(root,'study-reports');
  function reportHeader({at,job,digest}){
    const request=job?.request;
    const header=request&&{kind:request.kind,task:request.task};
    if(request?.kind==='quantumObservation')header.engine=request.engine??'reduced';
    return {at,digest,job:{kind:job?.kind,request:header}};
  }
  function appendReport(key,record){
    const rows=data[key]??=[];
    if(!persistent){rows.push(record);return}
    fs.mkdirSync(reportDir,{recursive:true,mode:0o700});
    const reportHash=hash(JSON.stringify(record));
    write(path.join(reportDir,reportHash+'.json'),record);
    rows.push({...reportHeader(record),reportHash});
  }
  function readReport(row){
    if(row.reportHash===undefined)return row;
    check(typeof row.reportHash==='string'&&/^[a-f0-9]{64}$/.test(row.reportHash),'Invalid study report reference');
    const raw=fs.readFileSync(path.join(reportDir,row.reportHash+'.json'));
    check(hash(raw)===row.reportHash,'Study report checksum mismatch');
    const report=JSON.parse(raw);
    check(report.at===row.at&&report.digest===row.digest&&sha([report.job,report.result])===row.digest,'Study report digest mismatch');
    return report;
  }
  function reports(key,{offset=0,limit,summary=false}={}){
    const rows=data[key]||[];
    check(Number.isSafeInteger(offset)&&offset>=0&&typeof summary==='boolean'&&
      (limit===undefined||Number.isSafeInteger(limit)&&limit>0),'Invalid report paging');
    const page=rows.slice(offset,limit===undefined?rows.length:offset+limit);
    return summary?page.map((row,i)=>({...reportHeader(row),offset:offset+i})):page.map(readReport);
  }
  data.reviews??=[];
  function blind(j){
    check(j.status==='done','Review requires a completed calculation');
    const packet={spec:j.spec,result:j.result,validation:audit(j)};
    const digest=j.digest||hash(JSON.stringify(packet));
    return {...packet,digest};
  }
  function reviews(id){
    const digest=blind(get(id)).digest;
    const rows=data.reviews.filter(x=>x.id===id&&x.digest===digest);
    return rows.length<2?{id,count:rows.length,status:'waiting'}:
      {id,count:rows.length,status:new Set(rows.map(x=>x.verdict)).size===1?'agreement':'disagreement',reviews:rows};
  }
  let paused=false,packageSession=null;
  const packageRuns=new Map();
  const reserved=(field)=>[...packageRuns.values()].reduce((s,r)=>s+r[field],0);
  const packageTime=()=>[...packageRuns.values()].reduce((s,r)=>s+Math.max(0,Date.now()-r.start),0);
  const get=id=>{check(Number.isInteger(id)&&id>0&&id<=jobs.length,'Unknown job');return jobs[id-1]};
  for(const rec of data.records){
    check(rec.id===jobs.length+1,'Invalid study index');
    const j={...rec,dir:path.join(root,String(rec.id))};
    if(!done(j)){j.status='interrupted';j.ended=Date.now();j.error='Controller interrupted. Review before resuming.'}
    if(j.status==='done'){
      try{
        const raw=fs.readFileSync(path.join(j.dir,'result.json'));
        check(hash(raw)===j.digest,'Result hash mismatch');
        j.result=globalThis.External.readResult(JSON.parse(raw));
      }catch{j.status='interrupted';j.error='Missing or changed result. Verify the files.'}
    }
    if(j.logName&&/^(?:job\.(?:out|log)|pyscf\.log|psi4\.log)$/.test(j.logName))j.log=path.join(j.dir,j.logName);
    if(j.errName==='stderr.txt')j.err=path.join(j.dir,'stderr.txt');
    jobs.push(j);
  }
  for(const w of data.workflows)if(w.status==='running')w.status='paused';
  function save(){
    data.revision++;
    if(persistent){
      data.records=jobs.map(j=>{
        if(j.status==='done'&&!j.digest)j.digest=hash(fs.readFileSync(path.join(j.dir,'result.json')));
        const {spec,status,id,policy,recovered,automatic,restartedAs,retryOf,started,ended,reason,error,diagnosis,digest}=j;
        return {measurement:j.measurement,checkpoint:j.checkpoint,restartFrom:j.restartFrom,intermediateFrom:j.intermediateFrom,project:j.project,logRel:j.logRel,errRel:j.errRel,id,spec,status,policy,recovered,automatic,restartedAs,retryOf,started,ended,reason,error,diagnosis,digest,
          logName:j.log&&path.basename(j.log),errName:j.err&&path.basename(j.err)};
      });
      write(ledger,data);
    }
  }
  const spent=()=>jobs.reduce((s,j)=>s+(j.started?Math.max(0,(j.ended||Date.now())-j.started):0),
    (data.packageMs||0)+packageTime()+(packageSession?Math.max(0,Date.now()-packageSession.start):0));
  function allowed(spec){
    check(!packageSession&&!packageRuns.size,'Wait for the current package to finish.');
    check(spec.cores<=budget.maxCores&&spec.memoryMB<=budget.maxMemoryMB,'Project CPU or memory budget exceeded');
    check(spent()<budget.maxHours*3600000,'Project wall-time budget exhausted');
    return spec;
  }
  const clean=s=>allowed(validate(s));
  const loops=iterations.create({data,jobs,clean,enqueue,get,pendingCap,save,stopJob,done,remaining:()=>budget.maxHours*3600000-spent()});
  const planNode=n=>{
    check(n&&/^[a-zA-Z][a-zA-Z0-9_-]{0,47}$/.test(n.key)&&typeof n.key==='string'&&Array.isArray(n.after||[])&&
      (!n.when||['success','minimum','imaginary','failed','always'].includes(n.when)),'Invalid node');
    return {key:n.key,after:[...(n.after||[])],when:n.when||'success',useGeometry:n.useGeometry===true,spec:clean(n.spec),status:'waiting'};
  };
  function tick(){
    if(paused)return;
    loops.advance();
    for(const w of data.workflows){
      if(w.status!=='running')continue;
      const by=new Map(w.nodes.map(n=>[n.key,n]));
      for(const node of w.nodes){
        if(node.job&&node.status==='active'){
          const j=get(node.job);
          if(j.restartedAs)node.job=j.restartedAs;
          else if(done(j))node.status=j.status;
        }
        if(node.status!=='waiting')continue;
        const parents=node.after.map(k=>by.get(k));
        if(parents.some(p=>p.status==='active'||p.status==='waiting'))continue;
        const first=parents[0]?.job?get(parents[0].job):null,imag=first?audit(first).validation.imaginary_frequencies:null;
        const success=parents.every(p=>p.status==='done');
        const run=node.when==='always'||(node.when==='failed'?parents.some(p=>p.status==='failed'):success&&
          (node.when==='success'||(node.when==='minimum'?parents.length>0&&parents.every(p=>p.job&&minimum(get(p.job)).status==='candidate'):imag>0)));
        if(!run){node.status='skipped';node.reason=node.when==='minimum'&&first?'Minimum '+minimum(first).status+' · '+[...minimum(first).missing,...minimum(first).issues].join(', '):'Branch condition not met';continue}
        if(jobs.filter(j=>!done(j)).length>=pendingCap)break;
        try{
          const next=structuredClone(node.spec);
          if(node.useGeometry){
            check(first?.result?.atoms,'Parent geometry unavailable');
            next.atoms=first.result.atoms.map(({el,x,y,z})=>({el,x,y,z}));
          }
          enqueue(clean(next),undefined,false,false,'local',undefined,true);
          node.job=jobs.length;node.status='active';
        }catch(e){node.status='failed';node.reason=e.message}
      }
      if(!w.nodes.some(n=>['waiting','active'].includes(n.status)))w.status=w.nodes.some(n=>['failed','interrupted','stopped'].includes(n.status))?'review':'done';
    }
  }
  function submit(spec,reason='',retry){
    if(reason)text(reason);
    enqueue(clean(spec),retry,false,false,retry?'fresh':'local',undefined,true);
    const j=jobs.at(-1);j.reason=reason;save();return {id:j.id,status:j.status};
  }
  function report(){
    const current=list();
    return {format:data.format,revision:data.revision,budget,usedSeconds:spent()/1000,scheduler:current.scheduler,jobs:current.jobs,
      notes:data.notes,workflows:data.workflows,iterations:loops.report()};
  }
  function estimate(spec){
    const hw=machine(),resourceEstimate=Diagnostics.resources(spec,hw);
    const prediction=RunInsights.predict(RunInsights.profile(spec,hw),jobs.filter(j=>j.status==='done').map(j=>j.measurement));
    return {resourceEstimate,prediction,memoryRisk:spec.memoryMB<resourceEstimate.estimatedMemoryMB,count:prediction.count,medianSeconds:prediction.seconds?.mid??null,localServiceCost:0,
      remainingHours:Math.max(0,budget.maxHours-spent()/3600000),memoryMB:spec.memoryMB,
      scratchAvailableMB:hw.scratchMB,freeMemoryMB:hw.freeMemoryMB,warning:'Local process only. Memory is a requested engine limit. Timing requires comparable uncached jobs.'};
  }
  async function handle(d){
    check(typeof d.op==='string'&&Object.hasOwn(ops,d.op),'Unknown research operation');
    if(Object.hasOwn(iterations.ops,d.op))return loops.handle(d);
    switch(d.op){
      case 'basisSearch':return BasisData.search(text(d.query,100));
      case 'basisFetch':return BasisData.fetch(text(d.name,100),d.elements);
      case 'getPlan':return data.plan||{revision:0};
      case 'interpret':
      case 'setPlan':{
        const options=d.line===undefined?d.options:Calculation.parse(d.line,d.options);
        const proposal=Calculation.build(d.molecule,options,Object.keys(engines),budget,engines.orca?require('./orca-lab.cjs').version?.(engines.orca)??null:null);
        if(d.op==='interpret')return proposal;
        check((data.plan?.revision||0)===d.expectedRevision,'Plan changed. Read getPlan first.');
        check(JSON.stringify(options).length<1048576,'Plan too large');
        const {name,atoms,charge,multiplicity}=proposal.spec;
        const content={options,molecule:{name,atoms,charge,multiplicity},actor:text(d.actor,64),revision:d.expectedRevision+1};
        data.plan={...content,digest:sha(content)};
        save();return data.plan;
      }
      case 'accuracyReports':
      case 'spectrumReports':
      case 'quantumReports':return reports(d.op,d);
      case 'cancelNeoScan':{
        check(typeof d.scanId==='string'&&/^[A-Za-z0-9_-]{8,80}$/.test(d.scanId),'Check the scan ID');
        if(packageSession?.scanId!==d.scanId||packageSession.controller.signal.aborted)return {cancelled:false};
        packageSession.controller.abort();
        return {cancelled:true};
      }
      case 'quantumStudy':
      case 'theorySpectrum':
      case 'accuracy':{
        const spectrum=d.op==='theorySpectrum',quantum=d.op==='quantumStudy';
        const s=d.job,python=engines.pyscf;
        check(typeof python==='string'&&path.isAbsolute(python)&&localLaunch,'Choose a local PySCF executable or use the offline accuracy kit');
        check(!paused&&!packageSession&&!packageRuns.size&&jobs.every(done),'Wait for current jobs to finish');
        const scalable=quantum&&(s?.kind==='bands'||s?.kind==='crystalStudy'&&['periodicNEO','localNEO','mlpSearch','salmon','methodComparison','comparisonBenchmark','quantumObservation'].includes(s.request?.kind));
        check(s&&Number.isSafeInteger(s.maxSeconds)&&s.maxSeconds>0&&Number.isSafeInteger(s.cores)&&s.cores>0&&Number.isInteger(s.memoryMB)&&s.memoryMB>0&&Buffer.byteLength(JSON.stringify(s))<(scalable?8*1024*1024:128000),'Check time, memory and CPU limits');
        check(s.maxSeconds*1000<=budget.maxHours*3600000-spent(),'Insufficient remaining project time');
        allowed(s);
        const controller=new AbortController(),start=Date.now();
        packageSession={controller,start,scanId:quantum&&s.kind==='NEO-SCAN'?s.scanId:undefined};
        try{
          const result=await require('./accuracy.cjs').run({s,python,root,localLaunch,controller,spectrum,quantum});
          const key=quantum?'quantumReports':spectrum?'spectrumReports':'accuracyReports';
          appendReport(key,{at:start,job:s,result,digest:sha([s,result])});
          return result;
        }finally{data.packageMs=(data.packageMs||0)+Date.now()-start;packageSession=null;save()}
      }
      case 'packageMethods':
      case 'packageCalculate':
      case 'packageLimits':
      case 'packageList':
      case 'packageRun':{
        check(Object.keys(d).every(k=>['action','op',...ops[d.op].map(x=>x.replace('?',''))].includes(k)),'Unexpected package argument.');
        const packages=require('./packages.cjs');
        if(d.op==='packageMethods')return packages.methods();
        if(d.op==='packageList')return packages.list();
        if(d.op==='packageLimits')return packages.limits();
        check(!paused&&!packageSession&&packageRuns.size<packageSlots&&jobs.every(done),'Wait for running jobs or packages to finish.');
        // Count parallel jobs in worker-seconds. Reserve the unspent part of each
        // live deadline once, releasing it when that particular process exits.
        const now=Date.now();
        const timeout=budget.maxHours*3600000-spent()-
          [...packageRuns.values()].reduce((n,r)=>n+Math.max(0,r.end-now),0);
        const controller=new AbortController();
        try{
          const job=d.op==='packageCalculate'?packages.methodJob(d.key,d.sha256,d.molecule,d.options):d.job;
          return await packages.run(d.key,job,d.sha256,{signal:controller.signal,timeout,
            onStart:({cores,memoryMB},ms)=>{
              check(reserved('cores')+cores<=budget.maxCores&&reserved('memoryMB')+memoryMB<=budget.maxMemoryMB,
                'Package reservations exceed project CPU or memory budget.');
              const start=Date.now();
              packageRuns.set(controller,{start,end:start+ms,cores,memoryMB});
            }});
        }finally{
          const running=packageRuns.get(controller);
          if(running){
            data.packageMs=(data.packageMs||0)+Math.max(0,Date.now()-running.start);
            packageRuns.delete(controller);save();
          }
        }
      }
      case 'inspect':return {format:data.format,orcaVersion:engines.orca?require('./orca-lab.cjs').version?.(engines.orca)??null:null,engines:Object.keys(engines),machine:machine(),budget,operations:ops,iterations:iterations.info,
        usedSeconds:spent()/1000,neoScan:{available:typeof engines.pyscf==='string'&&path.isAbsolute(engines.pyscf)&&!!localLaunch,fork:process.platform==='linux'},
        methods:{pyscf:Object.keys(PySCFOptions.methods),psi4:['rhf','pbe0','b3lyp','dlpno-ccsd','dlpno-ccsd(t0)','dlpno-ccsd(t)'],
          gaussian:['rhf','uhf','b3lyp','pbe0','mp2'],orca:['rhf','uhf','b3lyp','pbe0','mp2','orcaLab']},
        pyscf:{limits:PySCFOptions.limits,bases:Object.keys(PySCFOptions.bases),defaults:PySCFOptions.defaults},persistent};
      case 'preflight':{const spec=clean(d.spec);return {spec,estimate:estimate(spec)}}
      case 'submit':return submit(d.spec,d.reason);
      case 'snapshot':return report();
      case 'getView':return data.view||{revision:0,value:null};
      case 'setView':{const v=projectState.apply(data,d);save();return v}
      case 'verifyArchive':return projectState.verify(d.archive);
      case 'export':return projectState.seal({...report(),iterations:data.iterations,quantumReports:reports('quantumReports'),spectrumReports:reports('spectrumReports'),accuracyReports:reports('accuracyReports'),plan:data.plan,view:data.view,viewLog:data.viewLog,reviews:[...new Set(data.reviews.map(x=>x.id))].filter(id=>get(id).status==='done').map(reviews),records:jobs.map(j=>({id:j.id,spec:j.spec,reason:j.reason,result:j.result,resultDigest:j.result&&sha(j.result),checkpoint:j.checkpoint,intermediateFrom:j.intermediateFrom,restartFrom:j.restartFrom,validation:audit(j),
        details:[j.spec.name,j.spec.engine,j.spec.method,j.spec.basis,j.spec.task,'charge '+j.spec.charge,'multiplicity '+j.spec.multiplicity].join(' · ')}))});
      case 'note':{
        const kind=d.kind||'note';check(['hypothesis','goal','note','review','reference'].includes(kind),'Invalid kind');
        const note={id:data.notes.length+1,at:Date.now(),kind,title:text(d.title,128),text:text(d.text,12000)};
        data.notes.push(note);save();return note;
      }
      case 'search':{
        const q=text(d.query,256).toLowerCase(),matches=x=>JSON.stringify(x).toLowerCase().includes(q);
        return {notes:data.notes.filter(matches),jobs:list().jobs.filter(matches)};
      }
      case 'budget':{
        const b={...budget};
        for(const k of Object.keys(budget))if(d[k]!==undefined){
          check(k==='maxCost'?d[k]===0:Number.isFinite(d[k])&&d[k]>0&&d[k]<=budget[k]&&(k==='maxHours'||Number.isInteger(d[k])),'Budgets may only be reduced. External spend is disabled.');
          b[k]=d[k];
        }
        check(!packageSession&&!packageRuns.size&&jobs.every(done),'Wait for pending jobs to finish before lowering limits');
        Object.assign(budget,b);save();return {...budget};
      }
      case 'blindCase':return blind(get(d.id));
      case 'reviews':return reviews(d.id);
      case 'review':{
        const digest=blind(get(d.id)).digest,reviewer=text(d.reviewer,80).toLowerCase();
        check(d.digest===digest,'Review refers to a different result');
        check(['accept','revise','reject'].includes(d.verdict),'Expected accept, revise or reject');
        check(!data.reviews.some(r=>r.id===d.id&&r.reviewer===reviewer),'Already reviewed');
        data.reviews.push({id:d.id,reviewer,digest,verdict:d.verdict,text:text(d.text,8000),at:Date.now()});
        save();return reviews(d.id);
      }
      case 'validate':return audit(get(d.id));
      case 'compare':return compare(d.ids.map(get),d.reference,d.toleranceHa);
      case 'resume':{
        const j=get(d.id);check(['interrupted','stopped','failed'].includes(j.status),'No recovery required');
        return submit(j.spec,'Resume job '+j.id,j.id);
      }
      case 'workflow':{
        const cap=Math.max(5000,Math.min(50000,Math.floor(budget.maxMemoryMB*4)));
        check(Array.isArray(d.nodes)&&d.nodes.length>=1&&d.nodes.length<=cap,'Use 1–'+cap+' nodes within the project memory budget');
        let nodes=d.nodes.map(planNode);
        const keys=new Set(nodes.map(n=>n.key));
        check(keys.size===nodes.length&&nodes.every(n=>n.after.every(k=>keys.has(k))&&(!n.useGeometry||n.after.length)),'Check workflow keys and edges');
        const sorted=[],children=new Map(nodes.map(n=>[n.key,[]])),pending=new Map();
        for(const n of nodes){
          pending.set(n,n.after.length);
          if(!n.after.length)sorted.push(n);
          for(const k of n.after)children.get(k).push(n);
        }
        for(let i=0;i<sorted.length;i++)for(const n of children.get(sorted[i].key)){
          pending.set(n,pending.get(n)-1);
          if(!pending.get(n))sorted.push(n);
        }
        check(sorted.length===nodes.length,'Cyclic workflow');
        const w={name:text(d.name,128),id:data.workflows.length+1,status:'running',nodes:sorted};
        data.workflows.push(w);tick();save();return w;
      }
      case 'revise':
      case 'retryFailed':{
        const w=data.workflows.find(x=>x.id===d.id);check(w,'Unknown workflow');
        const reset=new Set();
        if(d.op==='revise'){
          const n=w.nodes.find(n=>n.key===d.key);check(n&&n.status!=='active','Cannot change an active node');
          const spec=clean(d.spec);
          reset.add(n.key);
          for(const x of w.nodes)if(x.after.some(k=>reset.has(k)))reset.add(x.key);
          check(!w.nodes.some(n=>reset.has(n.key)&&n.status==='active'),'A dependent job is running');
          n.spec=spec;
        }else for(const n of w.nodes){
          if(n.status==='active'&&done(get(n.job)))n.status=get(n.job).status;
          if(['failed','interrupted','stopped'].includes(n.status))reset.add(n.key);
          if(n.status==='skipped'&&n.after.some(k=>reset.has(k)))reset.add(n.key);
        }
        for(const n of w.nodes)if(reset.has(n.key)){delete n.job;delete n.reason;n.status='waiting'}
        w.status='running';tick();save();return w;
      }
      case 'adaptive':{
        require('../src/adaptive.js');
        const plan=Adaptive.plan(d.molecule,d.options);return {plan,preview:[4,3,2,1].map(n=>Adaptive.preview(plan,n)),script:Adaptive.script(plan)};
      }
      case 'propose':require('../src/acquisition.js');return Acquisition.propose(d.options);
      case 'dispatch':require('../src/quantum.js');require('../src/dispatch.js');return Dispatch.plan(d.molecule,d.options);
      case 'sketch':{
        for(const name of ['model','builder','formula','drawing'])require('../src/'+name+'.js');
        const g=Formula.parse({text:text(d.text,256),mode:d.mode||'auto'});
        for(const a of g.atoms){a.x*=68;a.y*=68}
        return {graph:g,svg:Drawing.svg(g),mol:Drawing.mol(g)};
      }
      case 'figure':{
        require('../src/model.js');require('../src/figure.js');
        const t=d.format||'svg',s=Figure.validate(t==='png'?{resolution:[800,600],samples:4,...d.options}:d.options);
        check(['png','pdf','svg'].includes(t)&&(t!=='png'||s.resolution[0]*s.resolution[1]*s.samples<=8000000),'Choose a preview up to 8 million pixel samples. Use the local renderer offline for larger figures.');
        if(t==='svg')return {svg:Figure.svg(d.molecule,d.options)};
        return {format:t,base64:Buffer.from(await Figure[t](d.molecule,t==='png'?{resolution:[800,600],samples:4,...d.options}:d.options)).toString('base64')};
      }
    }
  }
  return {budget,save,allowed,handle,pause:()=>{paused=true;loops.pause();packageSession?.controller.abort();for(const c of packageRuns.keys())c.abort()},remaining:()=>budget.maxHours*3600000-spent(),advance:()=>{tick();save()}};
}
module.exports={open,audit,compare,ops};

