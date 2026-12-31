#!/usr/bin/env node
'use strict';
// Trusted operator CLI. No executable, path or command comes from an AI job.
const fs = require('node:fs'), path = require('node:path'), os = require('node:os');
const {spawnSync}=require('node:child_process');
const {createHash} = require('node:crypto');
const {performance}=require('node:perf_hooks');
const parser = require('../src/orca-native.js');
const results = require('./orca-results.cjs');
const {parseHessian, compareModes, compareIRC} = require('./orca-modes.cjs');
const existing = require('./orca-lab.cjs');
const win=process.platform==='win32', MB=1024*1024;
const need=(ok,why)=>{if(!ok)throw Error(why)};
const executables=new Map();
function stamp(file){
  const st=fs.statSync(file,{bigint:true});
  return [st.dev,st.ino,st.size,st.mtimeNs,st.ctimeNs].join(':');
}
function engine(file){
  const before=stamp(file),cached=executables.get(file);
  if(cached?.stamp===before)return cached;
  const info={stamp:before,sha256:digest(file),version:existing.version(file,true)};
  need(info.version && before===stamp(file),'Cannot identify a stable local ORCA installation');
  executables.set(file,info);
  return info;
}
function checked(p,dir=false) {
  need(typeof p==='string' && !/^(?:[\\/]{2}|[a-z]+:\/\/)/i.test(p),'Local path required');
  const abs=path.resolve(p);
  need(!/^[\\/]{2}/.test(abs)&&(!win||/^[a-z]:[\\/][^:]*$/i.test(abs)),'Local path required');
  const stat=fs.lstatSync(abs);
  need(!stat.isSymbolicLink() && (dir?stat.isDirectory():stat.isFile()),'No symlinks or special files');
  const real=fs.realpathSync.native(abs);
  need(win?abs.toLowerCase()===real.toLowerCase():abs===real,'Redirected path');
  return abs;
}
function digest(file) {
  const fd=fs.openSync(checked(file),'r'), hash=createHash('sha256'), buf=Buffer.allocUnsafe(MB);
  try { for(let n;(n=fs.readSync(fd,buf,0,buf.length,null));) hash.update(buf.subarray(0,n)); }
  finally { fs.closeSync(fd); }
  return hash.digest('hex');
}
function read(file,cap) {
  const abs=checked(file);
  need(fs.statSync(abs).size<=cap,'File exceeds the local inspection limit');
  return fs.readFileSync(abs,'utf8');
}
function load(file) {
  need(/\.inp$/i.test(file),'Expected .inp');
  const source=read(file,MB);
  const deck=parser.parse(source);
  need(deck.safe,deck.issues.join(' '));
  need(parser.write(deck)===source,'Lossless round trip failed');
  return deck;
}
function audit(file) {
  const deck=load(file);
  return {route:'ORCA Native',lossless:true,sha256:results.hash(deck.source),task:deck.task,
    method:deck.method,reference:deck.reference,solvation:deck.solvation,solvent:deck.solvent,
    atomCount:deck.atoms.length,charge:deck.charge,electrons:deck.electrons,multiplicity:deck.multiplicity,
    basis:deck.basis.default,elementOverrides:Object.keys(deck.basis.byElement),
    atomOverrides:Object.keys(deck.basis.byAtom).length,cores:deck.cores,memoryMB:deck.memoryMB,
    stability:!!deck.blocks.scf?.stabperform,guess:deck.guess,
    files:deck.files.map(({kind,name})=>({kind,name,present:fs.existsSync(path.join(path.dirname(file),name))}))};
}
function review(file,verified={}) {
  const deck=load(file),base=file.slice(0,-4);
  const aux=ext=>fs.existsSync(base+ext)?read(base+ext,32*MB):undefined;
  return results.review(deck,read(base+'.out',128*MB),{engrad:aux('.engrad'),xyz:aux('.xyz'),verified});
}
function modes(file,reference) {
  function loadModes(p) {
    need(/\.hess$/i.test(p),'Expected .hess');
    return parseHessian(read(p,64*MB));
  }
  const a=loadModes(file);
  return {atoms:a.atoms.length,units:a.units,frequencies:a.frequencies,
          negativeIndices:a.imaginary,maxAsymmetry:a.maxAsymmetry,
          stationarityVerified:null,comparison:reference?compareModes(a,loadModes(reference)):null};
}
function endpoints(paths,tol) {
  need(paths.length===4 && paths.every(p=>/\.xyz$/i.test(p)),'Provide forward, backward, reactant and product XYZ files');
  const frames=paths.map(p=>results.parseXYZ(read(p,MB)));
  need(frames.every(a=>a.length<=2048),'Endpoint audit limited to 2048 atoms');
  return compareIRC(...frames,tol);
}
function summarize(r) {
  const {evaluated,proposedXYZ,convergence,occupations,printedBasis,roots,energyHistory,geometricCycles,
         frequencies,finalModes,stabilization,cycles,guesses,...rest}=r;
  return {...rest,geometrySteps:geometricCycles.length,stableChecks:stabilization.length,printedRoots:roots.at(-1)??null,
    rootsChecked:roots.at(-1)?.length??r.solvedRoots,lastGuess:guesses.at(-1)??null,
    occupationSums:occupations.map(set=>set.reduce((v,[occ])=>v+occ,0)),
    lastResiduals:r.residuals.slice(-4),residuals:undefined,
    lastScfCycles:cycles.at(-1),orbitalBlocks:occupations.length,modeCount:frequencies.length,
    finalNegativeModes:r.finalFrequenciesVerified?finalModes.filter(f=>f.imaginary).length:null,
    printedElements:Object.keys(printedBasis)};
}
function sidecars(deck,file,hashes) {
  const attachments=[];
  need(Object.keys(hashes).length===deck.files.length,'Provide one trusted SHA-256 per required GBW or Hessian');
  for (const {kind,name} of deck.files) {
    need(!/^calc\./i.test(name) && path.basename(name)===name,'Sidecar would shadow an ORCA output');
    const full=checked(path.join(path.dirname(file),name));
    const size=fs.statSync(full).size;
    need(size>0 && size<=2**31,'Invalid sidecar size');
    need(Object.hasOwn(hashes,name)&&/^[0-9a-f]{64}$/i.test(hashes[name])&&digest(full)===hashes[name].toLowerCase(),
      'Missing or changed sidecar');
    attachments.push({kind,name,full,hash:hashes[name].toLowerCase(),size});
  }
  return attachments;
}
function reviewPinned(file,hashes) {
  if(!Object.keys(hashes).length)return review(file);
  const items=sidecars(load(file),file,hashes);
  return review(file,Object.fromEntries(items.map(a=>[a.name,a.hash])));
}
function pin(text,hashes) {
  const [name,h,...rest]=(text||'').split('=');
  need(/^[A-Za-z0-9_-]+\.(gbw|hess)$/i.test(name)&&/^[0-9a-f]{64}$/i.test(h)&&
    !rest.length&&!Object.hasOwn(hashes,name),'Invalid sidecar');
  hashes[name]=h;
}
function inspectHost(file,options) {
  const input=checked(file),deck=load(input);
  need(path.isAbsolute(options.exe||''),'Select a trusted ORCA installation by absolute path');
  const exe=checked(options.exe);
  need(path.basename(exe).toLowerCase()===(win?'orca.exe':'orca'),'Expected the ORCA executable');
  const store=checked(options.store,true);
  need(!/(?:^|[\\/])OneDrive(?:[\\/ ]|$)/i.test(store),'Use a private non-synced local run store');
  const rel=path.relative(path.dirname(input),store);
  need(rel==='..'||rel.startsWith('..'+path.sep)||path.isAbsolute(rel),'Never run inside the input tree');
  const {maxCores,memoryMB}=options;
  need(Number.isSafeInteger(maxCores)&&maxCores>0&&deck.cores<=Math.min(maxCores,os.availableParallelism()),
       'CPU allocation insufficient');
  need(Number.isSafeInteger(memoryMB)&&memoryMB>0&&deck.memoryMB>0 &&
       deck.memoryMB<=Math.min(memoryMB,Math.floor(.75*os.freemem()/MB)),
       'Explicit %maxcore and sufficient available RAM required');
  const attachments=sidecars(deck,input,options.hashes||{});
  const stat=fs.statfsSync(store);
  need(stat.bavail*stat.bsize>=attachments.reduce((sum,a)=>sum+a.size,512*MB),'Insufficient free staging space');
  const executable=engine(exe);
  need(executable.version===options.version,'ORCA version differs from the approved version');
  const id={input:results.hash(deck.source),engine:executable.sha256,version:executable.version,
    sidecars:Object.fromEntries(attachments.map(a=>[a.name,a.hash]))};
  return {input,exe,store,deck,attachments,id};
}
function run(file,options={},expectedKey=null) {
  need(options.confirm===true,'Local execution requires operator confirmation');
  const begin=performance.now();
  const {exe,store,deck,attachments,id}=inspectHost(file,options);
  const key=results.hash(JSON.stringify(id)),dir=path.join(store,key);
  need(!expectedKey || key===expectedKey,'Run identity changed after batch preflight');
  const f=name=>path.join(dir,name);
  const write=(name,data)=>fs.writeFileSync(f(name),data,{mode:0o600,flag:'wx'});
  const verified={};
  // mkdir is the atomic claim. A missing receipt is indeterminate, never a retry.
  try {fs.mkdirSync(dir,{mode:0o700})}
  catch(e){
    if(e.code!=='EEXIST')throw e;
    checked(dir,true);
    need(fs.existsSync(f('receipt.json')),'Pending or interrupted attempt. Inspect before retry.');
    const receipt=JSON.parse(read(f('receipt.json'),MB));
    need(receipt.key===key && receipt.accepted===true,'Prior attempt unverified. Preserve it for review.');
    for(const name of ['calc.inp','calc.out','calc.gbw','calc.engrad','calc.hess','calc.xyz','stderr.txt',...Object.keys(id.sidecars)]){
      const expected=receipt.files[name];
      need(fs.existsSync(f(name))===!!expected&&(!expected||digest(f(name))===expected),'Recorded evidence changed');
    }
    need(receipt.files['calc.inp']===id.input && !!receipt.files['calc.out'],'Unverified inputs or outputs');
    for(const [name,h] of Object.entries(id.sidecars)){
      need(receipt.files[name]===h,'Sidecar differs from the approved file');
      verified[name]=h;
    }
    const result=review(f('calc.inp'),verified);
    need(result.verified && result.version===id.version && receipt.status===0,'Previously accepted output failed revalidation');
    return {key,reused:true,accepted:true,result,dir};
  }
  write('intent.json',JSON.stringify({key,id,started:new Date().toISOString()}));
  write('calc.inp',parser.write(deck));
  for(const a of attachments){
    fs.copyFileSync(a.full,f(a.name),fs.constants.COPYFILE_EXCL);
    need(digest(f(a.name))===a.hash,'Seed changed while staging');
  }
  need(digest(f('calc.inp'))===id.input && engine(exe).sha256===id.engine,'Staged input or executable changed');
  const env={...process.env,TMPDIR:dir,TEMP:dir,TMP:dir,OMP_NUM_THREADS:'1',MKL_NUM_THREADS:'1',OPENBLAS_NUM_THREADS:'1',LC_ALL:'C'};
  const pathKey=Object.keys(env).find(k=>k.toUpperCase()==='PATH')||'PATH';
  env[pathKey]=[path.dirname(exe),...(env[pathKey]||'').split(path.delimiter).filter(v=>path.isAbsolute(v)&&!/^[/\\]{2}/.test(v))].join(path.delimiter);
  const out=fs.openSync(f('calc.out'),'wx',0o600),err=fs.openSync(f('stderr.txt'),'wx',0o600);
  const started=performance.now();
  let processResult;
  try {
    processResult=spawnSync(exe,['calc.inp'],{cwd:dir,env,stdio:['ignore',out,err],shell:false,windowsHide:true});
  } finally { fs.closeSync(out);fs.closeSync(err); }
  const ended=performance.now(),files={};
  for(const name of ['calc.inp','calc.out','calc.gbw','calc.engrad','calc.hess','calc.xyz','stderr.txt',...Object.keys(id.sidecars)]){
    if(fs.existsSync(f(name)))files[name]=digest(f(name));
  }
  for(const [name,h] of Object.entries(id.sidecars))verified[name]=files[name]===h?h:null;
  const result=review(f('calc.inp'),verified);
  const accepted=processResult.status===0 && !processResult.error && files['calc.inp']===id.input &&
    engine(exe).sha256===id.engine &&
    result.verified && result.version===id.version && Object.values(verified).every(Boolean);
  const receipt={key,id,accepted,status:processResult.status,files,finished:new Date().toISOString(),
    timingMs:{preparation:started-begin,orca:ended-started,analysisAndIO:performance.now()-ended},
    summary:summarize(result)};
  write('receipt.json',JSON.stringify(receipt,null,2));
  return {key,reused:false,result,accepted,dir};
}
function series(inputs,options,emit) {
  need(options?.confirm===true,'Local execution requires operator confirmation');
  need(Array.isArray(inputs)&&inputs.length>0&&inputs.length<=1024,'Supply 1 to 1024 authorized inputs');
  // Preflight the entire list before the first ORCA calculation, then repeat
  // the resource and identity checks just before each independent calculation.
  const keys=inputs.map(file=>results.hash(JSON.stringify(inspectHost(file,options).id)));
  for(const [index,file] of inputs.entries()){
    const r=run(file,options,keys[index]);
    emit({index,id:r.key,reused:r.reused,accepted:r.accepted,result:summarize(r.result)});
    if(!r.accepted)return false;
  }
  return true;
}
module.exports={audit,load,review,reviewPinned,summarize,run,series,inspectHost,digest,modes,endpoints};
if(require.main===module){
  try{
    const [action,file,...flags]=process.argv.slice(2);
    need(['inspect','review','compare','run','series','modes','endpoints'].includes(action)&&file,
      'Use inspect|review|compare|run FILE.inp, series FILE.inp [MORE.inp ...], modes FILE.hess [REF.hess], or endpoints FORWARD.xyz BACKWARD.xyz REACTANT.xyz PRODUCT.xyz TOL_A');
    if(action==='modes'){
      need(flags.length<=1,'Provide at most one Hessian reference');
      console.log(JSON.stringify(modes(file,flags[0]),null,2));
    }else if(action==='endpoints'){
      need(flags.length===4 && flags[3].trim(),'Provide four XYZ files and a numerical tolerance in angstrom');
      console.log(JSON.stringify(endpoints([file,...flags.slice(0,3)],Number(flags[3])),null,2));
    }else if(action==='run'||action==='series'){
      const opt={hashes:{}};
      const inputs=[file];
      if(action==='series')while(flags.length&&!flags[0].startsWith('--'))inputs.push(flags.shift());
      const keys={'--exe':'exe','--store':'store','--version':'version','--max-cores':'maxCores','--memory-mb':'memoryMB'};
      while(flags.length){
        const f=flags.shift();
        if(f==='--confirm'&&!opt.confirm)opt.confirm=true;
        else if(f==='--sidecar')pin(flags.shift(),opt.hashes);
        else{
          need(Object.hasOwn(keys,f)&&flags.length&&!Object.hasOwn(opt,keys[f]),'Invalid or repeated option');
          opt[keys[f]]=['maxCores','memoryMB'].includes(keys[f])?Number(flags.shift()):flags.shift();
        }
      }
      if(action==='series'){
        if(!series(inputs,opt,row=>console.log(JSON.stringify(row))))process.exitCode=2;
      }else{
        const r=run(file,opt);
        console.log(JSON.stringify({id:r.key,reused:r.reused,accepted:r.accepted,result:summarize(r.result)},null,2));
        if(!r.accepted)process.exitCode=2;
      }
    }else{
      const second=action==='compare'?flags.shift():null;
      need(action!=='compare'||second,'Provide two input paths with adjacent outputs');
      const hashes={};
      while(flags.length){
        need(action!=='inspect'&&flags.shift()==='--sidecar','Unknown inspection flags');
        pin(flags.shift(),hashes);
      }
      const record=action==='inspect'?audit(file):
        second?results.compare(reviewPinned(file,hashes),reviewPinned(second,hashes)):summarize(reviewPinned(file,hashes));
      console.log(JSON.stringify(record,null,2));
      if(record.verified===false||record.numericalAgreement===false)process.exitCode=2;
    }
  }catch(e){console.error(e.message);process.exitCode=1}
}
