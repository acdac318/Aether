#!/usr/bin/env node
'use strict';
// Operator terminal only. Trusted native input is executable code, not data.
// This module must not be exposed to a browser, chat tool or unattended agent.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const {spawn,execFile}=require('node:child_process'),{once}=require('node:events');
require('../src/formats.js');require('../src/diagnostics.js');
const win=process.platform==='win32',MiB=1024**2;
const check=(v,m)=>{if(!v)throw Error(m)};
const warning='Only for reviewed, trusted code in your own authorized environment. A raw deck may execute commands or write files. No sandbox.';
const usage=warning+'\nnode bridge/decks.cjs inspect orca|gaussian INPUT --exe ABSOLUTE_PATH [--sidecar FILE ...]\n'+
 'node bridge/decks.cjs run orca|gaussian INPUT --exe ABSOLUTE_PATH --input-sha256 HEX --engine-sha256 HEX --out NEW_FOLDER [--seconds 3600] [--sidecar FILE ... --sidecars-sha256 HEX] --confirm';
const sha=x=>crypto.createHash('sha256').update(x).digest('hex');
function regular(file,max){
  check(typeof file==='string'&&file.length&&file.length<4096&&!/^[/\\]{2}|[\x00-\x1f]/.test(file),'Local files only.');
  const st=fs.lstatSync(file);
  check(st.isFile()&&st.size>0&&st.size<=max,'Expected a nonempty regular file within size limits.');
}
function sum(file){
  regular(file,8*1024*MiB);
  const hash=crypto.createHash('sha256'),fd=fs.openSync(file,'r'),b=Buffer.alloc(MiB);
  try{let n;while((n=fs.readSync(fd,b,0,b.length,null)))hash.update(b.subarray(0,n))}
  finally{fs.closeSync(fd)}
  return hash.digest('hex');
}
function prepare([action,engine,input,...argv]){
  const orca=engine==='orca';
  check(['inspect','run'].includes(action)&&(orca||engine==='gaussian')&&typeof input==='string'&&
    (orca?/\.inp$/i:/\.(com|gjf)$/i).test(input),usage);
  const args=Object.create(null),files=[];
  for(let i=0;i<argv.length;i++){
    const flag=argv[i];
    if(flag==='--sidecar'){files.push(argv[++i]);continue}
    check(!Object.hasOwn(args,flag)&&['--exe','--out','--seconds','--engine-sha256','--input-sha256','--sidecars-sha256','--confirm'].includes(flag),usage);
    args[flag]=flag==='--confirm'?true:argv[++i];
    check(args[flag],usage);
  }
  const exe=args['--exe'],exeName=(orca?'orca':'g16')+(win?'.exe':'');
  check(exe&&path.isAbsolute(exe)&&path.basename(exe).toLowerCase()===exeName,'Specify the trusted absolute path to '+exeName);
  regular(exe,8*1024*MiB);fs.accessSync(exe,fs.constants.X_OK);
  regular(input,16*MiB);
  const bytes=fs.readFileSync(input);
  check(!bytes.includes(0)&&bytes.toString('utf8').trim(),'Expected a text deck.');
  const sidecars=[],seen=new Set(['job.inp','job.gjf','job.out','job.log','stderr.txt','scratch']);
  check(files.length<=64,'Up to 64 sidecars.');
  for(const f of files){
    regular(f,8*1024*MiB);
    const name=path.basename(f);
    check(/^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,126}$/.test(name)&&!name.endsWith('.')&&!seen.has(name.toLowerCase())&&
      !/^(con|prn|aux|nul|com[1-9]|lpt[1-9])(?:\.|$)/i.test(name),'Invalid or colliding sidecar name.');
    sidecars.push({name,sha256:sum(f)});seen.add(name.toLowerCase());
  }
  const report={engine,engineSHA256:sum(exe),inputSHA256:sha(bytes),sidecars,warning};
  if(files.length)report.sidecarsSHA256=sha(JSON.stringify(sidecars));
  if(action==='inspect'){
    check(Object.keys(args).length===1,usage);
    return {report};
  }
  check(args['--confirm']===true&&args['--out']&&!/^[/\\]{2}/.test(args['--out']),usage);
  check(report.engineSHA256===args['--engine-sha256']&&report.inputSHA256===args['--input-sha256']&&
    report.sidecarsSHA256===args['--sidecars-sha256'],'SHA-256 mismatch or missing approval. Review all files again.');
  const seconds=args['--seconds']||'3600';
  check(/^[1-9][0-9]{0,4}$/.test(seconds)&&Number(seconds)<=86400,'Use 1–86400 seconds.');
  return {engine,orca,exe,bytes,files,folder:path.resolve(args['--out']),report,seconds:Number(seconds)};
}
async function execute(job,input,output,err,scratch){
  const {orca,exe,seconds}=job;
  const env={...process.env,TMP:scratch,TEMP:scratch,TMPDIR:scratch,LC_ALL:'C'};
  if(!orca)env.GAUSS_SCRDIR=scratch;
  const key=Object.keys(env).find(k=>k.toUpperCase()==='PATH')||'PATH';
  env[key]=[path.dirname(exe),...(env[key]||'').split(path.delimiter).filter(x=>path.isAbsolute(x))].join(path.delimiter);
  const fd=[];
  let child;
  try{
    fd.push(orca?'ignore':fs.openSync(input,'r'));
    fd.push(fs.openSync(output,'wx',0o600));
    fd.push(fs.openSync(err,'wx',0o600));
    check(sum(exe)===job.report.engineSHA256&&sum(input)===job.report.inputSHA256,'Approval changed before launch.');
    child=spawn(exe,orca?['job.inp']:[],{cwd:path.dirname(input),shell:false,windowsHide:true,env,stdio:fd,detached:!win});
  }finally{for(const n of fd)if(typeof n==='number')fs.closeSync(n)}
  let stopped=false;
  function stop(){
    if(!child.pid||stopped||child.exitCode!==null||child.signalCode!==null)return;
    stopped=true;
    if(win)execFile(path.join(process.env.SystemRoot,'System32','taskkill.exe'),['/PID',String(child.pid),'/T','/F'],
      {windowsHide:true,timeout:3500},e=>{if(e&&child.exitCode===null)child.kill()});
    else{try{process.kill(-child.pid,'SIGKILL')}catch{child.kill('SIGKILL')}}
  }
  const timer=setTimeout(stop,seconds*1000);
  process.once('SIGINT',stop);process.once('SIGTERM',stop);
  try{const [code]=await once(child,'close');return {code,stopped}}
  finally{clearTimeout(timer);process.off('SIGINT',stop);process.off('SIGTERM',stop)}
}
function analyze(engine,text,status){
  const diagnostic=Diagnostics.analyze(text,'',engine);
  let parsed=null;
  try{parsed=Formats.parse(text,engine==='orca'?'job.out':'job.log')}catch{}
  const tail=engine==='orca'?/(?:^|\n)[ \t*]*ORCA TERMINATED NORMALLY[ \t*]*(?:\r?\n\s*TOTAL RUN TIME[^\n]*)?\s*$/i:
    /(?:^|\n)[ \t]*Normal termination of Gaussian 16\b[^\n]*\s*$/i;
  const verified=!status.stopped&&status.code===0&&tail.test(text)&&diagnostic.status==='ok'&&
    parsed?.format===engine+'-output'&&parsed.terminated===true&&parsed.converged===true&&Number.isFinite(parsed.energy);
  return {verified:!!verified,diagnostic,parsed};
}
async function run(argv){
  const job=prepare(argv);
  if(!job.folder)return job.report;
  const {folder,orca,report,files,engine}=job;
  const name=orca?'job.inp':'job.gjf',work=path.join(folder,'run'),scratch=path.join(work,'scratch');
  const input=path.join(work,name),output=path.join(work,orca?'job.out':'job.log'),err=path.join(work,'stderr.txt');
  fs.mkdirSync(folder,{mode:0o700});
  fs.mkdirSync(work,{mode:0o700});fs.mkdirSync(scratch,{mode:0o700});
  const write=(file,b)=>fs.writeFileSync(file,b,{flag:'wx',mode:0o600});
  write(path.join(folder,'original'+path.extname(name)),job.bytes);
  write(input,job.bytes);
  write(path.join(folder,'approval.json'),JSON.stringify({...report,seconds:job.seconds},null,2));
  for(const [i,f] of files.entries()){
    const dest=path.join(work,report.sidecars[i].name);
    fs.copyFileSync(f,dest,fs.constants.COPYFILE_EXCL);
    check(sum(dest)===report.sidecars[i].sha256,'Sidecar changed.');
  }
  let result={verified:false};
  try{
    const status=await execute(job,input,output,err,scratch);
    result={...result,...status};
    regular(output,orca?8*1024*MiB:32*MiB);
    const text=orca?await require('./orca-lab.cjs').output(output):fs.readFileSync(output,'utf8');
    Object.assign(result,analyze(engine,text,status),{outputSHA256:sum(output)});
  }catch(e){result.error=e.message}
  write(path.join(folder,'report.json'),JSON.stringify(result,null,2));
  check(result.verified,'Execution or termination, convergence and final energy could not be verified. Check report.json and run/ logs.');
  return {verified:true,folder,energyHa:result.parsed.energy,outputSHA256:result.outputSHA256};
}
if(require.main===module)run(process.argv.slice(2)).then(r=>console.log(JSON.stringify(r,null,2)))
  .catch(e=>{console.error(e.message);process.exitCode=1});
module.exports={run,analyze};
