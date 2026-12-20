#!/usr/bin/env node
'use strict';
// Operator terminal only. All SSH commands remain inside the fixed templates
// of slurm.cjs. A package, browser or research session cannot authorize a run.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const {run:slurm}=require('./slurm.cjs');
const usage='node bridge/slurm-run.cjs plan JOB.sh\nnode bridge/slurm-run.cjs run|resume JOB.sh --confirm [--wait-minutes 60] [--poll-seconds 30]';
const sha=b=>crypto.createHash('sha256').update(b).digest('hex');
const check=(ok,msg)=>{if(!ok)throw Error(msg)};
const positive=(x,max)=>Number.isInteger(x)&&x>0&&x<=max;
function read(p,max){
  check(typeof p==='string'&&!/^[/\\]{2}/.test(p)&&!p.includes('\0'),'Use local regular files.');
  const st=fs.lstatSync(p);
  check(st.isFile()&&st.nlink===1&&st.size>0&&st.size<=max,'Invalid file size, link or file type.');
  return fs.readFileSync(p);
}
function put(name,data){
  const fd=fs.openSync(name,'wx',0o600);
  try{fs.writeFileSync(fd,data);fs.fsyncSync(fd)}finally{fs.closeSync(fd)}
}
const json=(file,x)=>put(file,JSON.stringify(x,null,2)+'\n');
const load=p=>JSON.parse(read(p,16384));
function inspect(p){
  const bytes=read(p,128*1024-1);
  const {job,script}=Cluster.inspect(new TextDecoder('utf-8',{fatal:true,ignoreBOM:true}).decode(bytes));
  const {cpus,memory,minutes,partition,method,basis}=job;
  return {job,script,plan:{sha256:sha(bytes),partition,method,basis,...(job.task?{task:job.task}:{}),cpus,memoryGiB:memory,minutes,
    coreMinutes:cpus*minutes,atoms:job.atoms.length,charge:job.charge}};
}
function approved(p,plan){
  const allowed=['format','alias','partition','sha256','maxCores','maxMemoryGiB','maxMinutes','maxCoreMinutes','maxCost','noAdditionalCost'];
  check(p&&Object.keys(p).length===allowed.length&&allowed.every(k=>Object.hasOwn(p,k))&&
    p.format==='aether.slurm-permit.v1'&&typeof p.alias==='string'&&/^[A-Za-z0-9_][A-Za-z0-9_.-]{0,127}$/.test(p.alias)&&
    p.partition===plan.partition&&p.sha256===plan.sha256,'Review exact script digest, SSH alias, permit fields and partition.');
  check(positive(p.maxCores,64)&&positive(p.maxMinutes,1440)&&positive(p.maxMemoryGiB,256)&&positive(p.maxCoreMinutes,92160)&&
    plan.cpus<=p.maxCores&&plan.minutes<=p.maxMinutes&&plan.memoryGiB<=p.maxMemoryGiB&&plan.coreMinutes<=p.maxCoreMinutes,
    'Job exceeds the approved CPU, memory, time or core-minute limit.');
  check(p.maxCost===0&&p.noAdditionalCost===true,'Confirm a no-additional-cost allocation before proceeding.');
}
function result(data,job,id){
  const r=Cluster.readResult(data.toString('utf8'));
  check(r.jobId===id&&r.method===job.method+' / '+job.basis&&r.charge===job.charge&&
    r.task===job.task&&JSON.stringify(r.initialAtoms||r.atoms)===JSON.stringify(job.atoms),'Job, method, basis, task or structure mismatch.');
  return r;
}
async function main([action,jobfile,...args],{env=process.env,ssh,sleep=ms=>new Promise(resolve=>setTimeout(resolve,ms)),
    now=Date.now,report=()=>{}}={}){
  check(['plan','run','resume'].includes(action)&&jobfile,usage);
  const {job,script,plan}=inspect(jobfile);
  if(action==='plan'){check(!args.length,usage);return {...plan,network:false}}
  check(args.shift()==='--confirm'&&args.length%2===0,usage);
  const flags={};
  for(let i=0;i<args.length;i+=2){
    const f=args[i];
    check(['--wait-minutes','--poll-seconds'].includes(f)&&!Object.hasOwn(flags,f)&&/^\d{1,4}$/.test(args[i+1]),usage);
    flags[f]=Number(args[i+1]);
  }
  const wait=flags['--wait-minutes']??60,poll=flags['--poll-seconds']??30;
  check(positive(wait,1440)&&positive(poll,3600)&&poll>=5,'Choose 1–1440 wait minutes and 5–3600 poll seconds.');
  const file=env.AETHER_SLURM_APPROVAL;
  check(file&&path.isAbsolute(file),'Set AETHER_SLURM_APPROVAL to an absolute permit file.');
  const raw=read(file,16384),permit=JSON.parse(raw),permitId=sha(raw),dir=file+'.run';
  approved(permit,plan);
  const alias=permit.alias;
  const at=name=>path.join(dir,name);
  const request=at('request.json'),accepted=at('accepted.json'),saved=at('result.json');
  let id;
  if(action==='run'){
    check(!fs.existsSync(dir),'Permit already consumed. Check the receipt, never resubmit an uncertain job.');
    fs.mkdirSync(dir,{mode:0o700});
    put(at('job.sh'),script);
    json(request,{alias,...plan,permitId,at:now()});
    // Atomic reservation first. An uncertain acceptance must never be retried.
    try{
      const message=slurm(['submit',alias,at('job.sh'),'--confirm'],ssh);
      id=/\bstatus [\w.-]+ ([1-9]\d{0,11})$/.exec(message)?.[1];
      check(id,'Missing Slurm ID.');
      json(accepted,{id,permitId,at:now()});
    }catch{throw Error('Submission uncertain. The permit is consumed. Inspect squeue and sacct manually. Do not submit again.')}
  }else{
    check(fs.lstatSync(dir).isDirectory()&&load(request).permitId===permitId,'Missing or different permit receipt.');
    check(fs.existsSync(accepted),'No confirmed Slurm ID. Verify the scheduler manually. Do not submit again.');
    const record=load(accepted);
    check(record.permitId===permitId&&typeof record.id==='string'&&/^[1-9]\d{0,11}$/.test(record.id),'Invalid acceptance receipt.');
    id=record.id;
  }
  const lock=at('monitor.lock'),ticket={alias,id,permitId};
  put(lock,String(process.pid));
  try{
    if(fs.existsSync(saved)){
      const data=read(saved,2*1024**2),receipt=load(at('verified.json'));
      check(receipt.permitId===permitId&&receipt.id===id&&receipt.sha256===sha(data),'Changed local result. No resubmission.');
      result(data,job,id);
      return {...receipt,network:false};
    }
    const end=now()+wait*60000;
    let state='ACCEPTED';
    report({...ticket,state});
    while(now()<end){
      const status=slurm(['status',alias,id],ssh);
      state=/^[1-9]\d{0,11}\s+([A-Z_]+)(?:\+|\s+by \d+)?$/.exec(status)?.[1];
      check(state,'Cannot verify scheduler state. Resume monitoring after checking Slurm.');
      report({...ticket,state});
      if(state==='COMPLETED'){
        const candidate=at('received-'+crypto.randomUUID()+'.json');
        slurm(['fetch',alias,id,candidate],ssh);
        const data=read(candidate,2*1024**2),r=result(data,job,id);
        const receipt={...ticket,state,verified:true,sha256:sha(data),scriptSHA256:plan.sha256,energyHa:r.energy};
        put(saved,data);
        json(at('verified.json'),receipt);
        return receipt;
      }
      if(!['PENDING','RUNNING','CONFIGURING','COMPLETING','SUSPENDED','RESIZING','REQUEUED','REQUEUE_HOLD','STAGE_OUT','SIGNALING'].includes(state))
        throw Error('Slurm '+id+' reported '+state+'. Result was not fetched. No retry.');
      const pause=Math.min(end-now(),poll*1000);
      if(pause>0)await sleep(pause);
    }
    return {...ticket,state,verified:false,resume:true};
  }finally{fs.unlinkSync(lock)}
}
if(require.main===module)main(process.argv.slice(2),{report:x=>console.error(x.alias,x.id,x.state)})
  .then(x=>{console.log(JSON.stringify(x,null,2));if(x.resume)process.exitCode=2})
  .catch(e=>{console.error(e.message);process.exitCode=1});
module.exports={main};
