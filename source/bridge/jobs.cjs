#!/usr/bin/env node
'use strict';

// Explicitly enabled, loopback-only queue. Browser data never selects a path,
// process, CLI flag, script, SSH host, job ID on Slurm, or raw input document.
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const crypto = require('node:crypto');
const {spawn,execFile} = require('node:child_process');
const {promisify} = require('node:util');
const {once} = require('node:events');
const {createBridge} = require('./ai.cjs');
const native = require('./native.cjs');
const scheduler = require('./job-scheduler.cjs');
require('../src/native-options.js');
require('../src/basis-data.js');
require('../src/basis-catalog.js');
require('../src/pyscf-options.js');
require('../src/orca-lab.js');
require('../src/calculation.js');
require('../src/formats.js');
require('../src/diagnostics.js');
require('../src/run-insights.js');
require('../src/external.js');
require('../src/cluster.js');
const {Formats,External,Cluster,Diagnostics} = globalThis;
const win = process.platform === 'win32';
const cpu = os.cpus()[0]?.model?.trim()||os.arch();
const authority = '127.0.0.1:4317', origin = 'http://' + authority;
const usage = `Aether · ジョブ管理
  node bridge/jobs.cjs --orca
  node bridge/jobs.cjs --orca --gaussian --pyscf /absolute/path/to/python3
  node bridge/jobs.cjs --pyscf-wsl /absolute/path/to/python3
  node bridge/jobs.cjs --pyscf /absolute/path/to/python3 --max-concurrent 2 --max-cores 4 --max-memory-mb 4096
  node bridge/jobs.cjs --slurm my-hpc:12345
有効にするエンジンだけを指定します。実行ファイルは各オプションの直後に絶対パスでも指定できます。
--slurm は指定済みのジョブ 1 件の確認と取得に限ります。起動だけでは計算も SSH 接続も行いません。`;
const labels = {orca:'ORCA',gaussian:'Gaussian',pyscf:'PySCF',psi4:'Psi4'};

function resolveEngine(engine,explicit) {
  const name = {orca:'orca',gaussian:'g16',pyscf:win?'python':'python3',psi4:win?'python':'python3'}[engine]+(win?'.exe':'');
  const paths = explicit ? [explicit] : (process.env.PATH||'').split(path.delimiter)
    .filter(dir => path.isAbsolute(dir)).map(dir => path.join(dir,name));
  for (const p of paths) {
    if (!(win ? /^[a-z]:[\\/]/i.test(p) : path.isAbsolute(p) && !p.startsWith('//'))) continue;
    const file = win ? path.basename(p).toLowerCase() : path.basename(p);
    if (file !== name && !(['pyscf','psi4'].includes(engine) && !win && /^python(?:3(?:\.\d+)?)?$/.test(file))) continue;
    try {
      const st = fs.statSync(p);
      if (!st.isFile() || st.size===0) continue;
      fs.accessSync(p,fs.constants.X_OK);
      return path.normalize(p);
    } catch { /* Try remaining absolute PATH entries. */ }
  }
  throw Error(name+' が見つかりません。実行ファイルの絶対パスを指定してください。');
}

function settings(argv) {
  const engines=Object.create(null);
  const limits={};
  let slurm;
  for (let i=0;i<argv.length;i++) {
    const flag=argv[i];
    if(scheduler.parse(argv,i,limits)){i++;continue}
    if (flag==='--slurm' && !slurm) {
      const m=/^([\w][\w.-]{0,127}):([1-9][0-9]{0,11})$/.exec(argv[++i]||'');
      if (!m) throw Error(usage);
      slurm={alias:m[1],id:m[2]};
    } else if (['--pyscf-wsl','--psi4-wsl'].includes(flag) && win && !engines[flag.slice(2,-4)]) {
      const python=argv[++i];
      if (!python || !/^\/(?:[^\0\r\n/]+\/)*python(?:3(?:\.\d+)?)?$/.test(python)) throw Error(usage);
      engines[flag.slice(2,-4)]={wsl:python};
    } else {
      const engine=flag.slice(2);
      if (!flag.startsWith('--') || !Object.hasOwn(labels,engine) || engines[engine]) throw Error(usage);
      const explicit=argv[i+1]&&!argv[i+1].startsWith('--') ? argv[++i] : undefined;
      engines[engine]=resolveEngine(engine,explicit);
    }
  }
  if (!slurm && !Object.keys(engines).length) throw Error(usage);
  return {engines,slurm,limits};
}

function fields(v,allowed) {
  if (!v || typeof v!=='object' || Array.isArray(v) ||
      Object.keys(v).some(k=>!allowed.includes(k))) throw Error('未対応の入力項目があります。');
}
function hardware(root) {
  const units=1024*1024;
  let scratchMB=null;
  try {
    const volume=fs.statfsSync(root);
    scratchMB=Math.floor(volume.bsize*volume.bavail/units);
  } catch { /* Not supported on every filesystem. */ }
  return {cores:Math.min(1024,os.availableParallelism?.()||os.cpus().length||1),
    cpu,freeMemoryMB:Math.floor(os.freemem()/units),memoryMB:Math.floor(os.totalmem()/units),scratchMB};
}
function validate(spec,engines,machine) {
  if(spec?.orcaLab!==undefined)return require('./orca-lab.cjs').validate(spec,engines,machine);
  fields(spec,['name','atoms','charge','multiplicity','engine','method','basis','task','cores','memoryMB','scratchMB','autoRetry','advanced','pyscf','psi4']);
  const {engine,method,basis,task}=spec;
  if (typeof engine!=='string' || !Object.hasOwn(engines,engine)) throw Error('起動時に許可したエンジンを選んでください。');
  if (!['pyscf','psi4'].includes(engine) && (!['rhf','uhf','mp2','pbe0','b3lyp'].includes(method) ||
      !['sto-3g','6-31g','cc-pvdz'].includes(basis) || !['sp','opt','freq','optfreq'].includes(task)))
    throw Error('手法、基底関数、計算の種類を確認してください。');
  const {name,atoms,charge,multiplicity,electrons}=External.request({...spec,format:'aether.project.v1'});
  for (const atom of spec.atoms) fields(atom,['el','x','y','z']);
  if (electrons<1) throw Error('正の電子数が必要です。');
  if(engine!=='pyscf' && spec.pyscf!==undefined)throw Error('PySCF settings require the PySCF engine.');
  const {cores=1,memoryMB=Math.min(2048,Math.floor(machine.memoryMB*.7)),scratchMB=0,autoRetry=false}=spec;
  if (!Number.isInteger(cores)||cores<1||cores>machine.cores)
    throw Error('利用可能なコア数は 1〜'+machine.cores+' です。');
  if (!Number.isInteger(memoryMB)||memoryMB<256*cores||memoryMB>Math.floor(machine.memoryMB*.75))
    throw Error('合計メモリは 1 コア 256 MB 以上、搭載 RAM の 75% 以下を指定してください。');
  if (!Number.isInteger(scratchMB)||scratchMB<0||scratchMB>1e9||typeof autoRetry!=='boolean')
    throw Error('スクラッチ空き容量または自動再試行の設定を確認してください。');
  const clean={engine,method,basis,task,name,atoms,charge,multiplicity,cores,memoryMB,scratchMB,autoRetry};
  if(engine==='pyscf')clean.pyscf=globalThis.PySCFOptions.validate({...clean,pyscf:spec.pyscf});
  if(engine==='psi4'){
    const opts=spec.psi4||{};
    fields(opts,['pno','freezeCore','cosx']);
    if(!['dlpno-ccsd','dlpno-ccsd(t0)','dlpno-ccsd(t)','rhf','pbe0','b3lyp'].includes(method)||!['cc-pvdz','cc-pvtz','def2-svp','def2-tzvp'].includes(basis)||
      multiplicity!==1||task!=='sp'||globalThis.PySCFOptions.profile(atoms).heavy||autoRetry||spec.advanced!==undefined||
      !['loose','normal','tight'].includes(opts.pno??'normal')||typeof (opts.freezeCore??true)!=='boolean'||typeof (opts.cosx??false)!=='boolean')throw Error('Psi4 DLPNO requires H–Ar, an RHF singlet and a single point.');
    const local=method.startsWith('dlpno');
    if(local&&electrons<4||!local&&(opts.freezeCore||opts.pno&&opts.pno!=='normal'))throw Error('Check the occupied pairs and PNO settings.');
    clean.psi4={cosx:opts.cosx??false,pno:opts.pno??'normal',freezeCore:opts.freezeCore??local};
    return clean;
  }
  if(spec.psi4!==undefined)throw Error('Select Psi4 to use local CC settings.');
  if(spec.advanced!==undefined){
    if(engine==='pyscf')throw Error('Advanced native options apply to ORCA or Gaussian.');
    clean.advanced=globalThis.NativeOptions.validate(clean,spec.advanced,true);
  }
  if (engine!=='pyscf') Diagnostics.input(clean);
  return clean;
}

function logText(file,tail=false) {
  if (!file || !fs.existsSync(file)) return '';
  const size=fs.statSync(file).size;
  if (tail && size>16000) {
    const fd=fs.openSync(file,'r');
    try {
      const bytes=Buffer.alloc(16000);
      const n=fs.readSync(fd,bytes,0,bytes.length,size-bytes.length);
      return '…\n'+bytes.toString('utf8',0,n);
    } finally { fs.closeSync(fd); }
  }
  if (size>32*1024*1024) throw Error('ログが 32 MiB を超えました。作業フォルダーから開いてください。');
  return fs.readFileSync(file,'utf8');
}

function localLaunch(job,exe,args,options) {
  // Linux/macOS use an isolated process group, Windows uses the child tree.
  const threads=String(job.spec.engine==='orca'?1:job.spec.cores);
  options={...options,env:{...(options.env||process.env),OMP_NUM_THREADS:threads,OMP_THREAD_LIMIT:threads,
    OMP_MAX_ACTIVE_LEVELS:'1',MKL_NUM_THREADS:threads,OPENBLAS_NUM_THREADS:threads,NUMEXPR_NUM_THREADS:threads}};
  const child=spawn(exe,args,{...options,shell:false,windowsHide:true,detached:!win});
  job.terminate=()=>{
    if (!child.pid || child.exitCode!==null || child.signalCode!==null) return;
    if (win) {
      const taskkill=path.join(process.env.SystemRoot,'System32','taskkill.exe');
      execFile(taskkill,['/PID',String(child.pid),'/T','/F'],{windowsHide:true,timeout:3500},err=>{
        if (err && child.exitCode===null && child.signalCode===null) child.kill();
      });
    } else {
      try { process.kill(-child.pid,'SIGKILL'); }
      catch { if (child.exitCode===null && child.signalCode===null) child.kill('SIGKILL'); }
    }
  };
  return child;
}
async function runLocal(job,exe) {
  const s=job.spec;
  if(s.orcaLab)return require('./orca-lab.cjs').run(job,exe,localLaunch);
  if (s.engine==='pyscf'||s.engine==='psi4') {
    job.log=path.join(job.dir,s.engine+'.log');
    job.err=path.join(job.dir,'stderr.txt');
    const out=fs.openSync(job.log,'wx',0o600), err=fs.openSync(job.err,'wx',0o600);
    let child;
    const script=path.join(__dirname,s.engine==='psi4'?'local_cc.py':'jobs.py');
    const command=exe.wsl?path.join(process.env.SystemRoot,'System32','wsl.exe'):exe;
    const args=exe.wsl?['--exec',exe.wsl,'-I','-B','-u','-c',"import sys,base64;exec(compile(base64.b64decode(sys.stdin.buffer.readline()),'<Aether>', 'exec'))",'--pipe']:['-I','-X','utf8','-B','-u',script];
    if(job.assets)args.push('--assets');
    const env={...process.env,TMPDIR:job.dir,TEMP:job.dir,TMP:job.dir};
    if(s.engine==='psi4'&&win&&!exe.wsl){
      const home=path.dirname(exe);
      if(fs.existsSync(path.join(home,'Library','bin'))){
        const key=Object.keys(env).find(k=>k.toUpperCase()==='PATH')||'Path';
        env[key]=[home,path.join(home,'Library','bin'),path.join(home,'Scripts'),env[key]].join(path.delimiter);
      }
    }
    try {
      child=localLaunch(job,command,args,{
        cwd:job.dir,stdio:['pipe',out,err],env
      });
    } finally { fs.closeSync(out); fs.closeSync(err); }
    child.stdin.on('error',()=>{}); // Interpreter startup failures are reported by close/error.
    const text=JSON.stringify({...s,name:'Aether',recovered:!!job.recovered,_assets:job.assets});
    if (exe.wsl) {
      const kill=job.terminate;
      job.terminate=()=>{child.stdin.end();setTimeout(kill,2000).unref();};
      child.stdin.write(fs.readFileSync(script).toString('base64')+'\n'+text+'\n');
    } else child.stdin.end(text);
    const [code]=await once(child,'close');
    if (code!==0) throw Error(labels[s.engine]+' を実行できません。ログと Python 環境を確認してください。');
    const output=logText(job.log).trimEnd(),cut=output.lastIndexOf('\n')+1;
    const line=output.slice(cut);
    if(s.engine==='pyscf')job.progress=RunInsights.parseLog(output.slice(0,cut),{},job.started);
    if (!line.startsWith('AETHER_RESULT ')) throw Error('計算結果を取得できませんでした。');
    if(s.engine==='psi4'){
      const reply=JSON.parse(line.slice(14));
      if(!reply.converged||reply.energyUnit!=='Ha')throw Error('Psi4 did not converge.');
      return External.readResult({format:'aether.external.v1',name:s.name,atoms:s.atoms,charge:s.charge,multiplicity:s.multiplicity,
        energyUnit:'Ha',method:reply.method,energy:reply.energy,energies:reply.energies,converged:true});
    }
    return External.fromPySCF({...s,recovered:!!job.recovered},JSON.parse(line.slice(14)));
  }
  const input=path.join(job.dir,s.engine==='orca'?'input.inp':'input.gjf');
  const generated=Diagnostics.input(s,job.recovered);
  fs.writeFileSync(input,job.checkpoints?job.checkpoints.template(job,generated):generated,
    {flag:'wx',mode:0o600});
  // Only the validated, freshly generated file reaches native.run.
  await native.run([s.engine,input,'--confirm','--exe',exe],{launch:(cmd,args,options)=>{
    job.log=path.join(options.cwd,s.engine==='orca'?'job.out':'job.log');
    job.err=path.join(options.cwd,'stderr.txt');
    if(job.sourceAsset)job.checkpoints.copy(job.sourceAsset,path.join(options.cwd,s.engine==='orca'?'previous.gbw':'previous.chk'));
    return localLaunch(job,cmd,args,options);
  }});
  const parsed=Formats.parse(s.engine==='orca'?await require('./orca-lab.cjs').output(job.log):logText(job.log),path.basename(job.log));
  if (!parsed.terminated || !parsed.converged || !Number.isFinite(parsed.energy))
    throw Error('収束済みの最終エネルギーを確認できません。出力ログをご覧ください。');
  if (parsed.atoms.length!==s.atoms.length || parsed.atoms.some((a,i)=>a.el!==s.atoms[i].el)
      || parsed.charge!==s.charge || parsed.multiplicity!==s.multiplicity)
    throw Error('入力と出力の原子、電荷、多重度が一致しません。');
  const energies=parsed.trajectory.map(frame=>frame.energy).filter(Number.isFinite);
  const result=External.fromSolver({...s,atoms:parsed.atoms},{
    method:labels[s.engine]+' · '+s.method.toUpperCase()+' / '+s.basis+' · '+s.task+
      (job.recovered?(s.engine==='orca'?' · TRAH':' · XQC'):''),
    energyUnit:'Ha',energy:parsed.energy,energies,converged:true
  });
  if(['freq','optfreq'].includes(s.task)&&parsed.frequencies?.length){
    result.task=s.task;result.frequencies=parsed.frequencies;
  }
  return result;
}

async function readSlurm(config,mode,root) {
  const args=[path.join(__dirname,'slurm.cjs'),mode,config.alias,config.id];
  const file=mode==='fetch'?path.join(fs.mkdtempSync(path.join(root,'slurm-')),'result.json'):null;
  if (file) args.push(file);
  const {stdout}=await promisify(execFile)(process.execPath,args,{windowsHide:true,timeout:70000});
  return file?{result:Cluster.readResult(logText(file))}:{state:stdout.trim()};
}

function createQueue({engines,slurm,root,execute=runLocal,remote=readSlurm,reuse,persistent=false,limits:options,assetMode}) {
  const limits=scheduler.limits(hardware(root),options);
  const pendingCap=Math.max(12,Math.min(1024,Math.floor(limits.maxMemoryMB/128),Number(process.env.AETHER_PENDING_LIMIT)||12*limits.maxConcurrent));
  const checkpoints=require('./checkpoints.cjs').create({root,engines,mode:assetMode});
  if(reuse===undefined&&engines.pyscf&&execute===runLocal&&process.env.AETHER_REUSE!=='off'){
    try{reuse=require('./reuse.cjs').create({root:process.env.AETHER_CACHE,engine:engines.pyscf,library:process.env.AETHER_LIBRARY})}
    catch{console.warn('Aether · Shared results unavailable. Continuing without cache.')}
  }
  const jobs=[];
  let closed=false,reading=false,study,clock;
  const live=j=>['queued','running','stopping'].includes(j.status);
  const usage=()=>scheduler.snapshot(jobs,limits,study?.budget);
  function liveMetrics(j,machine){
    const {measurement,diagnosis,spec}=j;
    const recovery=diagnosis?.retryable&&spec.engine==='pyscf'?
      {newton:spec.pyscf.newton,maxCycle:spec.pyscf.maxCycle,adaptiveSCF:spec.pyscf.adaptiveSCF}:undefined;
    if(j.status!=='running'){
      if(!measurement)return {recovery};
      const {key,...summary}=measurement;
      return {measurement:summary};
    }
    // Poll a bounded tail. A transient read error must never interrupt a job.
    if(spec.engine==='pyscf'&&j.log)try{
      const tail=RunInsights.parseLog(logText(j.log,true),{},j.started);
      j.progress={...j.progress,...tail};
    }catch{}
    const target=RunInsights.profile({...spec,recovered:j.recovered,restarted:!!j.restartFrom},machine,j.progress);
    const prediction=RunInsights.predict(target,jobs.filter(row=>row.status==='done').map(row=>row.measurement));
    return {progress:j.progress,prediction};
  }
  const list=()=>{
    const allocation=usage(),machine=hardware(root),first=jobs.find(j=>j.status==='queued');
    return {reuse:!!reuse,library:!!(reuse&&process.env.AETHER_LIBRARY),engines:Object.keys(engines),slurm,machine,scheduler:allocation,wsl:!!engines.pyscf?.wsl,jobs:jobs.map(j=>({
    ...liveMetrics(j,machine),
    waitingFor:j.status!=='queued'?undefined:j===first?scheduler.block(j.spec,allocation,machine.scratchMB):'fifo',
    checkpoint:j.checkpoint,intermediateFrom:j.intermediateFrom,project:j.project,assetError:j.assetError,
    gbw:!!j.gbw,restartFrom:j.restartFrom,id:j.id,engine:j.spec.engine,name:j.spec.name,method:j.spec.method,basis:j.spec.basis,task:j.spec.task,
    cores:j.spec.cores,memoryMB:j.spec.memoryMB,scratchMB:j.spec.scratchMB,autoRetry:j.spec.autoRetry,
    reuse:j.result?.reuse,cacheError:j.cacheError,diagnosis:j.diagnosis,recovered:j.recovered,automatic:j.automatic,restartedAs:j.restartedAs,
    status:j.status,error:j.error,energy:j.result?.energy,started:j.started,ended:j.ended,retryOf:j.retryOf
    }))};
  };
  study=require('./study.cjs').open({root,jobs,engines,persistent,limits,
    packageSlots:options?.maxConcurrent!=null||process.env.AETHER_MAX_CONCURRENT!=null?limits.maxConcurrent:Infinity,
    pendingCap,localLaunch,machine:()=>hardware(root),validate:s=>validate(s,engines,hardware(root)),enqueue,list,
    stopJob:j=>{stop(j);queueMicrotask(pump)}});
  for(const j of jobs){
    delete j.gbw;
    checkpoints.detect(j);
    const engine=j.spec.engine;
    if(['orca','gaussian'].includes(engine)){
      for(const [k,name] of [['log',engine==='orca'?'job.out':'job.log'],['err','stderr.txt']]){
        const rel=j[k+'Rel'];
        if(typeof rel!=='string')continue;
        const [sub,file,...extra]=rel.split('/');
        if(extra.length||file!==name||!/^aether-(?:orca|gaussian)-[a-zA-Z0-9]{6}$/.test(sub)||!sub.startsWith('aether-'+engine+'-'))continue;
        try{
          const dir=path.join(j.dir,sub),target=path.join(dir,name);
          if(fs.lstatSync(j.dir).isDirectory()&&fs.lstatSync(dir).isDirectory()&&fs.lstatSync(target).isFile())j[k]=target;
        }catch{}
      }
    }
  }
  function watch(){
    clearTimeout(clock);
    if(closed)return;
    const remaining=study.remaining(),active=jobs.filter(j=>j.status==='running');
    if(!active.length)return;
    if(remaining<=0){
      for(const j of active){j.error='Project time limit reached';stop(j)}
      return;
    }
    clock=setTimeout(watch,Math.min(500,Math.max(1,Math.ceil(remaining/active.length))));
    clock.unref();
  }
  function pump(){
    if(closed)return;
    while(!closed){
      const j=jobs.find(job=>job.status==='queued');
      if(!j||scheduler.block(j.spec,usage(),hardware(root).scratchMB))break;
      // executeOne reserves its slot synchronously before its first await.
      void executeOne(j);
    }
    watch();
  }
  async function executeOne(j){
    j.status='running';j.started=Date.now();
    try {
      study.allowed(j.spec);study.save();
      j.dir=path.join(root,String(j.id));
      fs.mkdirSync(j.dir,{mode:0o700});
      const request={...j.spec,recovered:j.recovered,automatic:j.automatic,retryOf:j.retryOf,
        restartFrom:j.restartFrom,intermediateFrom:j.intermediateFrom,project:j.project,sourceSHA256:j.sourceAsset?.info.sha256};
      fs.writeFileSync(path.join(j.dir,'request.json'),JSON.stringify(request,null,2),{flag:'wx',mode:0o600});
      const eligible=reuse&&j.spec.engine==='pyscf'&&!j.recovered&&j.policy!=='private'&&!j.sourceAsset;
      let match;
      if(eligible&&j.policy!=='fresh'){
        try{match=await reuse.lookup(j.spec,{allowImported:!!j.approval,recordHash:j.approval})}
        catch{j.cacheError=true}
        if(j.approval&&match?.provenance.recordHash!==j.approval)throw Error('The approved result changed or is no longer available. Review it again.');
      }
      if(j.status==='stopping')return;
      const free=hardware(root).scratchMB;
      if (!match&&free!==null && free<j.spec.scratchMB)
        throw Error('No space left on device · 作業領域の空き容量は '+free+' MB です。指定した最低値に届きません。');
      if(!match&&execute===runLocal){
        j.checkpoints=checkpoints;
        checkpoints.prepare(j);
        checkpoints.attach(j);
      }
      const result=External.readResult(match?match.result:await execute(j,engines[j.spec.engine]));
      if(eligible&&j.status!=='stopping'){
        try{
          const info=match?match.provenance:await reuse.save(j.spec,result);
          if(info){
            result.name=j.spec.name;
            if(result.calculation)result.calculation.name=j.spec.name;
            result.reuse={digest:info.digest,recordHash:info.recordHash,source:info.source,created:info.created,hit:!!match};
          }
        }catch{j.cacheError=true}
      }
      if (j.status!=='stopping') {
        fs.writeFileSync(path.join(j.dir,'result.json'),JSON.stringify(result,null,2),{flag:'wx',mode:0o600});
        j.result=result;j.status='done';
      }
    } catch (e) {
      if (j.status!=='stopping') {
        j.status='failed';j.error=String(e.message).slice(0,500);
        try {
          // A truncated tail might hide a competing failure (e.g. disk full).
          // Show the diagnosis but never restart if either stream is clipped.
          const clipped=[j.log,j.err].some(file=>file&&fs.existsSync(file)&&fs.statSync(file).size>32*1024*1024);
          const stdout=logText(j.log,clipped),stderr=logText(j.err,clipped);
          const report=Diagnostics.analyze((stdout||stderr)?stdout+'\n'+stderr:j.error,'',j.spec.engine);
          if (report.issues.length) {
            const {id,title,advice,evidence}=report.issues[0];
            const retryable=!j.spec.orcaLab&&j.spec.engine!=='psi4'&&!j.spec.pyscf?.sgx&&report.retryable&&!clipped&&!j.recovered&&!!(stdout||stderr);
            j.diagnosis={id,title,advice,evidence,retryable};
            if (retryable && j.spec.autoRetry && !closed && jobs.length<(persistent?100000:100) && jobs.filter(live).length<12) {
              // Always reconstruct a fresh, validated template. No log contents,
              // old scratch data or untrusted restart files enter the new run.
              enqueue({...j.spec,autoRetry:false},j.id,true,true,j.policy);
              j.restartedAs=jobs.length;
            }
          }
        } catch { /* The original failure is still available when a log cannot be read. */ }
      }
    } finally {
      if (j.status==='stopping') j.status='stopped';
      j.ended=Date.now();j.terminate=null;
      if(j.status==='done'&&!j.result.reuse?.hit){
        const target=RunInsights.profile({...j.spec,recovered:j.recovered,restarted:!!j.restartFrom},{cpu},j.result.execution);
        j.measurement=RunInsights.sample(target,(j.ended-j.started)/1000,j.progress,j.result);
      }
      delete j.progress;
      if(j.dir&&j.log)j.logRel=path.relative(j.dir,j.log).split(path.sep).join('/');
      if(j.dir&&j.err)j.errRel=path.relative(j.dir,j.err).split(path.sep).join('/');
      if(j.checkpoints){
        checkpoints.detect(j,true);
        if(j.assets&&!j.checkpoint&&j.status==='done')j.assetError=true;
      }
      delete j.assets;delete j.sourceAsset;delete j.checkpoints;
      study.advance();
      queueMicrotask(pump);
    }
  }
  function enqueue(spec,retryOf,recovered=false,automatic=false,policy='local',approval,internal=false,source={}) {
    scheduler.allowed(spec,usage());
    study.allowed(spec);
    if (jobs.length>=(persistent||internal?100000:100) || jobs.filter(live).length>=pendingCap) throw Error('Job limit reached. Up to '+pendingCap+' pending jobs and '+(persistent||internal?100000:100)+' records.');
    jobs.push({spec,policy,approval,status:'queued',id:jobs.length+1,retryOf,recovered,automatic,...source});
    if(!internal)study.save();
    queueMicrotask(pump);
    if(!internal)return list();
  }
  function stop(j) {
    if (j.status==='queued') {j.status='stopped'; j.ended=Date.now();}
    else if (j.status==='running') {j.status='stopping'; j.terminate?.();}
    else throw Error('このジョブは停止できません。');
  }
  async function handle(data) {
    if (closed) throw Error('ジョブ管理を終了しています。');
    const action=data?.action;
    if (action==='study')return study.handle(data);
    if (action==='list') {fields(data,['action']); return list();}
    if(action==='reuse-import'&&reuse){
      fields(data,['action','data']);
      if(typeof data.data!=='string'||data.data.length>1398104)throw Error('Import a compressed result of up to 1 MiB.');
      return await reuse.import(data.data);
    }
    if(action==='reuse-check'&&reuse){
      fields(data,['action','spec','recordHash']);
      const spec=validate(data.spec,engines,hardware(root));
      if(spec.engine!=='pyscf')throw Error('Only PySCF records are supported.');
      const match=await reuse.lookup(spec,{allowImported:true,recordHash:data.recordHash});
      if(!match)return {found:false};
      const {provenance,result}=match;
      return {found:true,provenance,energy:result.energy,method:result.method,name:result.name};
    }
    if (action==='enqueue') {
      fields(data,['action','spec','policy','approval','intermediateFrom','project']);
      const spec=validate(data.spec,engines,hardware(root));
      if(data.policy!==undefined&&!['local','fresh','private'].includes(data.policy))throw Error('Unknown reuse mode.');
      if(data.approval!==undefined&&(!reuse||spec.engine!=='pyscf'||data.policy&&data.policy!=='local'||typeof data.approval!=='string'||!/^[a-f0-9]{64}$/.test(data.approval)))throw Error('Invalid shared result approval.');
      if(data.intermediateFrom!==undefined){
        const previous=jobs.find(j=>j.id===data.intermediateFrom);
        if(!previous||!previous.checkpoint||previous.spec.engine!=='pyscf'||spec.engine!=='pyscf'||
           checkpoints.mode==='off'||data.policy==='private'||data.approval||data.project!==undefined&&typeof data.project!=='boolean')
          throw Error('Select a verified local PySCF wave archive.');
        const sourceAsset=checkpoints.get(previous,true);
        const original={...previous.spec};
        if(original.task.startsWith('opt'))original.atoms=sourceAsset.atoms;
        checkpoints.compatible(original,spec,data.project);
        return enqueue(spec,undefined,false,false,'fresh',undefined,false,{sourceAsset,intermediateFrom:previous.id,project:!!data.project});
      }
      if(data.project!==undefined)throw Error('Select an intermediate before enabling projection.');
      return enqueue(spec,undefined,false,false,data.policy,data.approval);
    }
    if (action==='slurm-status' || action==='slurm-fetch') {
      fields(data,['action']);
      if (!slurm || reading) throw Error('Slurm の操作が許可されていないか、照会中です。');
      reading=true;
      try { return await remote(slurm,action==='slurm-status'?'status':'fetch',root); }
      finally { reading=false; }
    }
    fields(data,action==='restart-checkpoint'?['action','id','optSteps']:['action','id']);
    const j=jobs.find(j=>j.id===data.id);
    if (!j) throw Error('ジョブが見つかりません。');
    if(action==='reuse-export'&&reuse&&j.status==='done'&&j.result.reuse?.source==='local'){
      const item=await reuse.export(j.spec);
      if(!item||item.digest!==j.result.reuse.digest||item.recordHash!==j.result.reuse.recordHash)throw Error('Stored result changed. Reopen the current record before sharing.');
      return item;
    }
    if((action==='restart-checkpoint'||action==='restart-gbw'&&j.gbw)&&j.checkpoint){
      const sourceAsset=checkpoints.get(j,true);
      if(sourceAsset.info.kind==='hdf5'&&checkpoints.mode==='off')throw Error('Wave archives disabled.');
      const next=structuredClone(j.spec);
      if(data.optSteps!==undefined){
        if(next.engine!=='pyscf'||!next.task.startsWith('opt')||!Number.isInteger(data.optSteps)||data.optSteps<1||data.optSteps>200)
          throw Error('Use 1–200 optimization steps only with PySCF opt or optfreq.');
        next.pyscf.optSteps=data.optSteps;
      }
      if(next.orcaLab){delete next.orcaLab.guess;delete next.orcaLab.noAutoStart}
      if(next.advanced)delete next.advanced.guess;
      if(!next.orcaLab)next.autoRetry=false;
      if(next.task.startsWith('opt')||next.engine!=='pyscf')
        next.atoms=(sourceAsset.atoms||j.result.atoms).map(({el,x,y,z})=>({el,x,y,z}));
      const spec=validate(next,engines,hardware(root));
      return enqueue(spec,j.id,false,false,'fresh',undefined,false,{restartFrom:j.id,sourceAsset});
    }
    if (action==='stop') {stop(j);study.advance();queueMicrotask(pump);return list();}
    if (action==='retry' && !live(j)) return enqueue(validate({...j.spec,autoRetry:false},engines,hardware(root)),j.id,j.recovered,false,j.policy==='private'?'private':'fresh');
    if (action==='recover' && j.status==='failed' && j.diagnosis?.retryable && !j.restartedAs) {
      enqueue(validate({...j.spec,autoRetry:false},engines,hardware(root)),j.id,true);
      j.restartedAs=jobs.length;
      return list();
    }
    if (action==='result' && j.status==='done') return {result:j.result};
    if (action==='log' || action==='tail') {
      const text=action==='log'&&j.log&&j.spec.engine==='orca'?await require('./orca-lab.cjs').output(j.log):logText(j.log,action==='tail');
      return {filename:j.log?path.basename(j.log):'job.log',text,stderr:logText(j.err,true)};
    }
    throw Error('このジョブには使えない操作です。');
  }
  function shutdown(){
    study.pause();closed=true;clearTimeout(clock);
    for (const j of jobs) if (j.status==='running'||j.status==='queued') stop(j);
    study.save();
  }
  return {handle,shutdown,active:()=>jobs.some(live)};
}

function createJobsServer(html,queue) {
  const token=crypto.randomBytes(32).toString('hex');
  const server=createBridge(html);
  const [fallback]=server.listeners('request');
  server.removeListener('request',fallback);
  server.on('close',queue.shutdown);
  server.on('request',async (req,res)=>{
    if (req.url==='/api/versions') return require('./versions.cjs').respond(req,res,{token,authority,origin});
    if (req.url!=='/api/jobs') return fallback(req,res);
    function send(status,value) {
      if (res.destroyed) return;
      if (!req.complete) res.setHeader('Connection','close');
      res.writeHead(status,{'Content-Type':'application/json; charset=utf-8','Cache-Control':'no-store',
        'Cross-Origin-Resource-Policy':'same-origin','X-Content-Type-Options':'nosniff'});
      res.end(JSON.stringify(value));
    }
    const h=req.headers;
    if (req.method!=='POST'||h.host!==authority||req.headersDistinct.host?.length!==1||h.origin!==origin||
        (h['sec-fetch-site']&&h['sec-fetch-site']!=='same-origin')||h['x-aether-session']!==token)
      return send(403,{error:'起動時の専用 URL を開き直してください。'});
    let bodyLimit=h['x-aether-import']==='reuse'?1400000:h['x-aether-import']==='study'?8388608:65536;
    const largePackage=bodyLimit===8388608&&Number(h['content-length'])>bodyLimit;
    if(largePackage){
      try{
        bodyLimit=Math.max(0,...require('./packages.cjs').limits().map(r=>r.policy.inputMiB))*1024**2+65536;
      }catch(e){return send(400,{error:e.message})}
    }
    if (h['content-type']!=='application/json'||h['content-encoding']||h['transfer-encoding']||
        !h['content-length']||Number(h['content-length'])>bodyLimit)
      return send(400,{error:'64 KiB 以下の JSON を指定してください。'});
    try {
      const chunks=[];
      for await (const chunk of req) chunks.push(chunk);
      const message=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(Buffer.concat(chunks)));
      if(largePackage&&(message?.action!=='study'||!['packageRun','packageCalculate'].includes(message?.op)))throw Error('Study request exceeds 8 MiB.');
      if(Number(h['content-length'])>65536&&message?.action!=='reuse-import'&&message?.action!=='study')throw Error('Only studies or result imports may exceed 64 KiB.');
      if(message?.action==='package-review'){
        if(!process.env.AETHER_PACKAGES||h['sec-fetch-site']!=='same-origin'||h['x-aether-import']||queue.active?.())
          throw Error('Open an idle local Research workspace to review the GitHub package.');
        if(!res.destroyed)send(200,await require('./package-installer.cjs').review(message));
        return;
      }
      if (!res.destroyed) send(200,await queue.handle(message));
    } catch (e) {send(400,{error:e.message.slice(0,600)});}
  });
  return {server,url:origin+'/#jobs='+token};
}

if (require.main===module) {
  try {
    if (process.argv.length===2 || process.argv.includes('--help')) console.log(usage);
    else {
      const config=settings(process.argv.slice(2));
      const html=fs.readFileSync(path.join(__dirname,'../dist/index.html'));
      const root=process.env.AETHER_PROJECT?path.resolve(process.env.AETHER_PROJECT):fs.mkdtempSync(path.join(os.tmpdir(),'aether-jobs-'));
      fs.mkdirSync(root,{recursive:true,mode:0o700});
      const queue=createQueue({...config,root,persistent:!!process.env.AETHER_PROJECT});
      const {server,url}=createJobsServer(html,queue);
      server.on('error',e=>{console.error(e.code==='EADDRINUSE'?'ポート 4317 は使用中です。ai.cjs と同時には起動できません。':e.message);process.exitCode=1;});
      server.listen(4317,'127.0.0.1',()=>{
        for (const [engine,exe] of Object.entries(config.engines)) console.log(labels[engine]+'  '+(exe.wsl?'WSL '+exe.wsl:exe));
        console.log('保存先  '+root+'\n専用 URL は共有しないでください。終了は Ctrl+C\n'+url);
      });
      for (const signal of ['SIGINT','SIGTERM']) process.once(signal,()=>{
        queue.shutdown();server.close();server.closeAllConnections();
      });
    }
  } catch (e) { console.error(e.message); process.exitCode=1; }
}
module.exports={settings,createQueue,createJobsServer,runLocal};
