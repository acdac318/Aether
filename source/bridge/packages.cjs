'use strict';
// Operator-owned registry only. The browser can name a reviewed revision,
// never provide an interpreter, code, command-line flags or a shell.
const fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const {createHash,randomUUID}=require('node:crypto'),{spawn,execFile}=require('node:child_process');
const MiB=1024**2, win=process.platform==='win32';
const check=(ok,msg)=>{if(!ok)throw Error(msg)};
const record=x=>x&&typeof x==='object'&&!Array.isArray(x)&&Object.getPrototypeOf(x)===Object.prototype;
const fields=(d,keys)=>record(d)&&Object.keys(d).every(k=>keys.includes(k));
const keyOK=k=>typeof k==='string'&&/^[a-z][a-z0-9-]{1,63}@[A-Za-z0-9][A-Za-z0-9._+-]{0,63}$/.test(k);
const digest=s=>createHash('sha256').update(s).digest('hex');
const local=file=>typeof file==='string'&&file.length<=4096&&path.isAbsolute(file)&&
  !/[\0\r\n]/.test(file)&&!/^[/\\]{2}/.test(file)&&(!win||/^[a-z]:[\\/][^:]*$/i.test(file));
// Operator policy is pinned to one registered digest. Never read a policy from a job.
const defaults=Object.freeze({trust:'reviewed',maxAtoms:10000,maxParameters:32,maxSeconds:300,
  maxConcurrent:1,inputMiB:8,outputMiB:8,diagnosticMiB:1,adapterKiB:256,cores:1,memoryMB:256});
function policy(raw={}){
  check(fields(raw,Object.keys(defaults)),'Unknown package resource policy field.');
  const p={...defaults,...raw};
  check(['reviewed','trusted'].includes(p.trust),'Expected reviewed or trusted package.');
  for(const name of Object.keys(defaults)){
    if(name==='trust')continue;
    check(Number.isSafeInteger(p[name])&&p[name]>0,'Expected positive integer '+name);
    check(p.trust==='trusted'||p[name]<=defaults[name],'Increasing '+name+' requires an explicit trusted policy.');
  }
  const maxString=require('node:buffer').constants.MAX_STRING_LENGTH;
  check(Number.isSafeInteger((p.maxSeconds+60)*1000)&&Number.isSafeInteger(p.diagnosticMiB*MiB)&&
    (p.inputMiB+1)*MiB<=maxString&&(p.outputMiB+1)*MiB<=maxString&&p.adapterKiB*1024<=maxString,
    'Package timer or buffer exceeds host JSON capacity.');
  check(p.memoryMB>=4*(p.inputMiB+p.outputMiB)+Math.ceil(p.adapterKiB/1024),
    'Reserve more memoryMB for package input, output and adapter buffers.');
  return p;
}
function readPolicy(file){return policy(JSON.parse(read(path.resolve(file)).toString('utf8').replace(/^\uFEFF/,'')))}
function read(file,limit=MiB){
  try{
    const st=fs.lstatSync(file);
    if(st.isFile()&&st.size>0&&st.size<=limit)return fs.readFileSync(file);
  }catch{}
  throw Error('Local registry or adapter must be a regular file within the authorized size limit.');
}
function entry(k,r){
  check(keyOK(k)&&fields(r,['kind','adapter','python','sha256','policy','manifestSHA256'])&&['ase','python'].includes(r.kind)&&
    local(r.adapter)&&/\.py$/i.test(r.adapter)&&local(r.python)&&
    /^python(?:3(?:\.\d+)?)?(?:\.exe)?$/i.test(path.basename(r.python))&&
    typeof r.sha256==='string'&&/^[a-f0-9]{64}$/.test(r.sha256),'Invalid approved package entry.');
  check(r.manifestSHA256===undefined||typeof r.manifestSHA256==='string'&&/^[a-f0-9]{64}$/.test(r.manifestSHA256),'Invalid manifest digest.');
  policy(r.policy);
  return r;
}
function defaultRegistry(){return path.join(os.homedir(),'.aether','approved-packages.json')}
function registry(creating=false){
  const file=process.env.AETHER_PACKAGES;
  if(!file&&!creating)return {};
  check(local(file),'Set AETHER_PACKAGES to an absolute local registry filename.');
  if((creating||file===defaultRegistry())&&!fs.existsSync(file))return {};
  const bytes=read(file);
  let data;
  try{data=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(bytes))}catch{}
  check(record(data)&&Object.keys(data).length<=512,'Invalid AETHER_PACKAGES registry.');
  for(const [k,v] of Object.entries(data))entry(k,v);
  return data;
}
function list(){
  return Object.entries(registry()).map(([key,{sha256,kind}])=>({key,sha256,kind}));
}
// Only operator-registered manifests are discoverable as methods. A legacy
// trust entry still supports packageRun without trusting any sibling file.
function method(key,r){
  check(r?.manifestSHA256,'Install the package with a reviewed manifest first.');
  const data=read(path.join(path.dirname(r.adapter),'aether.json'),256*1024);
  check(digest(data)===r.manifestSHA256,'Manifest SHA-256 mismatch. Review the registered version.');
  const m=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(data));
  require('../src/model.js');require('../src/packages.js');
  const limits=policy(r.policy);
  check(AetherPackages.validate(m,limits)===key&&m.kind===r.kind&&m.adapter.sha256===r.sha256,'Package metadata mismatch.');
  verify(r);
  return m;
}
function methods(){
  const rows=[];
  for(const [key,r] of Object.entries(registry())){
    if(!r.manifestSHA256)continue;
    const entry={key,sha256:r.sha256,kind:r.kind,manifestSHA256:r.manifestSHA256,policy:policy(r.policy)};
    try{
      const {name,parameters={},requirements=[],paper,doi,license,description,category,estimatedMemoryMB}=method(key,r);
      rows.push({...entry,available:true,name,parameters,requirements,paper,doi,license,description,category,estimatedMemoryMB});
    }catch{rows.push({...entry,available:false,error:'Check approved manifest, adapter and interpreter.'})}
  }
  return rows;
}
function methodJob(key,sha256,molecule,options={}){
  check(keyOK(key),'Invalid package key.');
  const r=registry()[key];
  check(r&&r.sha256===sha256,'Package is not approved at this SHA-256.');
  const m=method(key,r);
  check(fields(options,r.kind==='ase'?['parameters','device','task','steps','fmax']:['parameters']),'Unexpected method option.');
  check(record(molecule),'Expected molecule.');
  return AetherPackages.job(m,molecule,options.parameters,options);
}
const active=new Set();
function limits(){
  return Object.entries(registry()).map(([key,{sha256,kind,policy:raw}])=>({
    key,sha256,kind,policy:policy(raw),running:[...active].filter(x=>x.key===key).length
  }));
}
function verify(r){
  let ready=false;
  try{ready=fs.statSync(r.python).isFile();fs.accessSync(r.python,fs.constants.X_OK)}catch{ready=false}
  check(ready,'Approved Python is not executable.');
  const bytes=read(r.adapter,r.policy===undefined?MiB:policy(r.policy).adapterKiB*1024);
  check(digest(bytes)===r.sha256,'Adapter SHA-256 mismatch. Review the local file before approving a new revision.');
  return bytes;
}
const elements=new Set(('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr '+
  'Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os '+
  'Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split(' '));
const vec=v=>Array.isArray(v)&&v.length===3&&v.every(x=>Number.isFinite(x)&&Math.abs(x)<=1e6);
const atoms=(a,n)=>Array.isArray(a)&&a.length>0&&a.length<=n&&a.every(q=>fields(q,['el','x','y','z'])&&elements.has(q.el)&&vec([q.x,q.y,q.z]));
const integer=(x,a,b)=>Number.isInteger(x)&&x>=a&&x<=b;
const string=(s,n=2048)=>typeof s==='string'&&s.length<=n&&!/[\x00-\x1f\x7f-\x9f\u202a-\u202e\u2066-\u2069]/u.test(s);
const line=(s,n)=>string(s,n)&&!!s.trim();
const cellValue=x=>Number.isFinite(x)||string(x);
const scalar=x=>typeof x==='boolean'||cellValue(x);
function parameters(x,n){
  return record(x)&&Object.keys(x).length<=n&&Object.entries(x).every(([k,v])=>
    /^[A-Za-z][A-Za-z0-9_]{0,31}$/.test(k)&&!(k in Object.prototype)&&
    (string(v,256)||Number.isFinite(v)||typeof v==='boolean'));
}
function validate(kind,p,limits){
  const ase=kind==='ase';
  check(fields(p,['format','atoms','charge','multiplicity','cell','pbc','parameters',
      ...(ase?['task','steps','fmax','model','device','label','source']:[])])&&
      p.format===(ase?'aether.model-job.v1':'aether.job.v1')&&atoms(p.atoms,limits.maxAtoms)&&integer(p.charge,-512,512)&&integer(p.multiplicity,1,512)&&
      Array.isArray(p.pbc)&&p.pbc.length===3&&p.pbc.every(x=>typeof x==='boolean')&&parameters(p.parameters,limits.maxParameters),
    'Invalid package job, molecule, charge, spin, periodicity or parameters.');
  if(p.cell!=null){
    check(Array.isArray(p.cell)&&p.cell.length===3&&p.cell.every(vec),'Expected three cell vectors in angstrom.');
    const [[a,b,c],[d,e,f],[g,h,i]]=p.cell;
    check(a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)>1e-8,'Use a positive-volume right-handed cell.');
  }else check(!p.pbc.some(Boolean),'Periodic structures require a cell.');
  if(ase)check(p.model==='custom'&&[undefined,'sp','opt'].includes(p.task)&&[undefined,'cpu','cuda'].includes(p.device)&&
    (p.steps===undefined||integer(p.steps,1,500))&&(p.fmax===undefined||Number.isFinite(p.fmax)&&p.fmax>0&&p.fmax<=100)&&
    ['source','label'].every(k=>p[k]===undefined||string(p[k],2048)),'Expected a custom ASE model with valid calculation settings.');
}
function validateResult(r,job,d){
  const aligned=a=>atoms(a,job.atoms.length)&&a.length===job.atoms.length&&a.every((q,i)=>q.el===job.atoms[i].el);
  if(r.kind==='ase'){
    check(record(d)&&d.format==='aether.model-result.v1'&&d.model==='custom'&&d.sha256===r.sha256&&
      Number.isFinite(d.energyEV)&&Number.isFinite(d.maxForce)&&d.maxForce>=0&&d.forceUnit==='eV/Å'&&
      aligned(d.atoms)&&d.task===(job.task??'sp')&&
      Array.isArray(d.forces)&&d.forces.length===job.atoms.length&&d.forces.every(f=>Array.isArray(f)&&f.length===3&&f.every(Number.isFinite))&&
      typeof d.converged==='boolean'&&Array.isArray(d.trajectory)&&d.trajectory.every(t=>record(t)&&Number.isFinite(t.energyEV)&&Number.isFinite(t.maxForce)),
      'Invalid ASE result.');
  }else{
    check(fields(d,['format','summary','values','atoms','table'])&&d.format==='aether.result.v1'&&line(d.summary,2048)&&
      record(d.values)&&Object.keys(d.values).length<=512&&Object.entries(d.values).every(([k,v])=>
        line(k,160)&&!['__proto__','prototype','constructor'].includes(k)&&scalar(v))&&
      (d.atoms===undefined||aligned(d.atoms)),'Invalid aether.result.v1 response.');
    if(d.table!==undefined){
      const t=d.table;
      check(fields(t,['columns','rows'])&&Array.isArray(t.columns)&&integer(t.columns.length,1,128)&&t.columns.every(s=>line(s,160))&&
        new Set(t.columns).size===t.columns.length&&Array.isArray(t.rows)&&t.rows.length<=100000&&
        t.rows.every(row=>Array.isArray(row)&&row.length===t.columns.length&&row.every(cellValue)),
        'Invalid package result table.');
    }
  }
  return d;
}
function environment(p){
  const env={OMP_NUM_THREADS:'1',OMP_THREAD_LIMIT:'1',MKL_NUM_THREADS:'1',OPENBLAS_NUM_THREADS:'1',
    NUMEXPR_NUM_THREADS:'1',HF_HUB_OFFLINE:'1',TRANSFORMERS_OFFLINE:'1'};
  for(const k of ['OMP_NUM_THREADS','OMP_THREAD_LIMIT','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'])env[k]=String(p.cores);
  env.AETHER_WORKER_POLICY=JSON.stringify(p);
  for(const k of ['PATH','SystemRoot','TEMP','TMP','TMPDIR','HOME','USERPROFILE','LOCALAPPDATA','APPDATA',
      'LANG','LC_ALL','CUDA_VISIBLE_DEVICES','CUDA_PATH','LD_LIBRARY_PATH','DYLD_LIBRARY_PATH'])
    if(process.env[k])env[k]=process.env[k];
  return env;
}
function invoke(python,args,input,cwd,signal,ms,p){
  return new Promise((resolve,reject)=>{
    const child=spawn(python,args,{cwd,env:environment(p),shell:false,windowsHide:true,detached:!win,stdio:'pipe'});
    let bytes=0,errors=0,failed;
    const chunks=[];
    function stop(reason){
      if(failed)return;
      failed=reason;
      if(!child.pid)return;
      if(win){
        const kill=path.join(process.env.SystemRoot,'System32','taskkill.exe');
        execFile(kill,['/PID',String(child.pid),'/T','/F'],{windowsHide:true,timeout:3000},err=>{
          if(err&&child.exitCode===null)child.kill();
        });
      }else{
        try{process.kill(-child.pid,'SIGKILL')}catch{child.kill('SIGKILL')}
      }
      child.stdin.destroy();child.stdout.destroy();child.stderr.destroy();
    }
    const abort=()=>stop('Package cancelled.');
    const cancelTimer=require('./accuracy.cjs').deadline(()=>stop('Package time limit exceeded.'),ms);
    signal?.addEventListener('abort',abort,{once:true});
    child.on('error',()=>stop('Could not start the approved interpreter.'));
    child.stdout.on('data',b=>{
      if((bytes+=b.length)>p.outputMiB*MiB)return stop('Package output exceeds '+p.outputMiB+' MiB.');
      chunks.push(b);
    });
    child.stderr.on('data',b=>{if((errors+=b.length)>p.diagnosticMiB*MiB)stop('Package diagnostics exceed '+p.diagnosticMiB+' MiB.')});
    child.on('close',code=>{
      cancelTimer();signal?.removeEventListener('abort',abort);
      if(failed||code!==0)return reject(Error(failed||'Approved adapter failed. Check its dependencies and run it locally to diagnose.'));
      let output;
      try{output=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(Buffer.concat(chunks)))}
      catch{return reject(Error('Expected one UTF-8 JSON object from the package.'))}
      resolve(output);
    });
    child.stdin.on('error',()=>{});child.stdin.end(input);
  });
}
async function run(key,job,sha256,{signal,timeout=Number.MAX_SAFE_INTEGER,onStart}={}){
  check(!signal?.aborted&&Number.isFinite(timeout)&&timeout>=1,'Package time budget exhausted.');
  check(keyOK(key),'Invalid package key.');
  const r=registry()[key];
  check(r&&r.sha256===sha256,'Package is not approved at this SHA-256.');
  const p=policy(r.policy),running=[...active],slot={key,p};
  const ms=Math.min(Math.floor(timeout),p.maxSeconds*1000);
  check(running.length<p.maxConcurrent&&running.every(x=>running.length<x.p.maxConcurrent),
    'Wait for an available package slot.');
  check(running.reduce((n,x)=>n+x.p.cores,p.cores)<=os.availableParallelism()&&
    running.reduce((n,x)=>n+x.p.memoryMB,p.memoryMB)<=Math.floor(os.totalmem()/MiB),
    'Package CPU or memory reservations exceed this host.');
  validate(r.kind,job,p);
  const input=Buffer.from(JSON.stringify(job));
  check(input.length<=p.inputMiB*MiB,'Job exceeds '+p.inputMiB+' MiB.');
  const source=verify(r);
  let dir,copy;
  try{
    dir=fs.mkdtempSync(path.join(os.tmpdir(),'aether-package-'));
    if(r.kind==='python'){
      // Execute exactly the bytes that passed verification. Do not reopen a mutable source file.
      copy=path.join(dir,'adapter.py');
      fs.writeFileSync(copy,source,{flag:'wx',mode:0o600});
    }
  }catch{throw Error('Could not prepare private package directory.')}
  active.add(slot);
  try{
    onStart?.(p,ms);
    check(!signal?.aborted,'Package cancelled.');
    // model_runner rehashes and compiles the exact plugin bytes in-process.
    const args=['-I','-B','-X','utf8',...(copy?[copy]:[path.join(__dirname,'model_runner.py'),
      '--plugin',r.adapter,'--sha256',r.sha256,'--trust-code'])];
    const d=await invoke(r.python,args,input,dir,signal,ms,p);
    return validateResult(r,job,d);
  }finally{
    active.delete(slot);
    try{if(copy)fs.unlinkSync(copy);fs.rmdirSync(dir)}catch{} // Never delete incidental files from a third-party tool.
  }
}
function trust(args,update=false){
  const [key,...options]=args,r={};
  check((update?options.length===5:[9,11,13].includes(options.length))&&options.pop()==='--confirm','Use trust KEY --kind python|ase --python PATH --adapter PATH --sha256 HEX [--policy PATH] [--manifestSHA256 HEX] --confirm');
  for(let i=0;i<options.length;i+=2){
    const name=options[i].slice(2);
    check((update?['--sha256','--policy']:['--kind','--python','--adapter','--sha256','--policy','--manifestSHA256']).includes(options[i])&&
      !Object.hasOwn(r,name),'Unknown or duplicate approval option.');
    r[name]=name==='policy'?readPolicy(options[i+1]):options[i+1];
  }
  if(!update&&!r.policy)r.policy=policy();
  const file=process.env.AETHER_PACKAGES;
  check(local(file),'Set AETHER_PACKAGES to an absolute local registry filename.');
  const lock=file+'.lock',tmp=file+'.'+randomUUID()+'.tmp';
  const fd=fs.openSync(lock,'wx',0o600);
  try{
    const data=registry(true);
    if(update){
      check(Object.hasOwn(data,key)&&data[key].sha256===r.sha256,'Review the registered key and SHA-256.');
      Object.assign(r,{...data[key],policy:r.policy});
    }else check(!Object.hasOwn(data,key)&&Object.keys(data).length<512,'Choose a new package version or review the registry locally.');
    entry(key,r);verify(r);
    if(r.manifestSHA256)method(key,r);
    data[key]=r;
    const body=JSON.stringify(data,null,2)+'\n';
    check(Buffer.byteLength(body)<=MiB,'Registry exceeds 1 MiB.');
    fs.writeFileSync(tmp,body,{flag:'wx',mode:0o600});
    fs.renameSync(tmp,file);
  }finally{fs.closeSync(fd);fs.unlinkSync(lock)}
  return {key,sha256:r.sha256,kind:r.kind};
}
if(require.main===module){
  try{
    const [op,...args]=process.argv.slice(2);
    if(op==='methods'&&!process.env.AETHER_PACKAGES)process.env.AETHER_PACKAGES=defaultRegistry();
    check(['trust','configure'].includes(op)||op==='policy'&&args.length===1||
      ['list','limits','methods'].includes(op)&&!args.length,'Use list, limits, methods, policy FILE, configure KEY --sha256 HEX --policy PATH --confirm or trust.');
    console.log(JSON.stringify(op==='policy'?readPolicy(args[0]):op==='list'?list():op==='methods'?methods():op==='limits'?limits():trust(args,op==='configure')));
  }catch(e){console.error(e.code?'Could not save the local registry. Check its location and write permissions.':e.message);process.exitCode=1}
}
module.exports={list,limits,policy,readPolicy,run,methods,methodJob,defaultRegistry};
