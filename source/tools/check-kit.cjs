#!/usr/bin/env node
// Run from the extracted kit. Never execute commands from data or manifests.
'use strict';
const fs=require('node:fs'),path=require('node:path');
const crypto=require('node:crypto'),{execFileSync}=require('node:child_process');
const args=process.argv.slice(2);
const read=name=>fs.readFileSync(path.join(__dirname,name));
const sha=buf=>crypto.createHash('sha256').update(buf).digest('hex');
function check(){
  const install=args[0]==='--install';
  if(install?args.length!==2||!args[1].trim():args.length>1||args.length&&!['--all','--reference'].includes(args[0]))
    throw Error('Usage: node check-kit.cjs [--install NEW_DIRECTORY | --all | --reference < comparison.json]');
  const names=new Set();
  for(const entry of read('SHA256SUMS').toString('utf8').trimEnd().split(/\r?\n/)){
    const parts=/^([a-f0-9]{64})  ([a-zA-Z0-9][a-zA-Z0-9._-]*)$/.exec(entry);
    if(!parts||names.has(parts[2]))throw Error('Invalid checksum list');
    if(sha(read(parts[2]))!==parts[1])throw Error('Changed file '+parts[2]);
    names.add(parts[2]);
  }
  for(const file of ['aether-core.cjs','INSTALL.json','VALIDATION.json','cases.json','validation-pyscf.py','check-kit.cjs'])
    if(!names.has(file))throw Error('Missing checksum for '+file);
  const meta=JSON.parse(read('INSTALL.json')),bytes=read('aether-core.cjs');
  if(sha(bytes)!==meta.singleFile.sha256)throw Error('Installation checksum mismatch');
  const target=install?path.resolve(args[1]):__dirname;
  const core=path.join(target,'aether-core.cjs');
  const results={version:meta.version,filesVerified:names.size};
  if(install){
    fs.mkdirSync(target);
    fs.writeFileSync(core,bytes,{flag:'wx'});
    if(sha(fs.readFileSync(core))!==meta.singleFile.sha256)throw Error('Installed bytes changed');
    results.installed='aether-core.cjs';
  }
  for(const op of ['doctor','self-test']){
    const result=JSON.parse(execFileSync(process.execPath,[core,op],{encoding:'utf8',windowsHide:true}));
    if(result.version!==meta.version||!result.passed)throw Error('Check failed for '+op);
    results[op]=result.tests?.length??result.passed;
  }
  if(!args.length||install)return {...results,passed:true};
  const api=require(core),data=JSON.parse(read('VALIDATION.json'));
  const cases=JSON.parse(read('cases.json'));
  const reference=args[0]==='--reference'?JSON.parse(fs.readFileSync(0,'utf8')):null;
  if(reference&&(reference.engine!=='PySCF'||reference.rows?.length!==data.rows.length))
    throw Error('Expected the complete output from validation-pyscf.py for cases.json');
  if(cases.length!==data.rows.length)throw Error('Case count mismatch');
  const review=[],changed=[],failed=[];
  let matches=0;
  for(const [i,row] of data.rows.entries()){
    const {id,input,aether}=row,tag=[id,input.method,input.basisSet].join(' ');
    if(id!==cases[i].id||JSON.stringify(input)!==JSON.stringify(cases[i].input))throw Error('Case order mismatch at '+i);
    try{
      const r=api.validate({...input,...(aether.retry?{tuning:aether.retry}:{})});
      const ref=(reference?.rows[i]??row.reference).values;
      if(ref.error)throw Error(ref.error);
      if(!r.validation.passed||!(Math.abs(r.values.energy-aether.values.energy)<=1e-9))
        throw Error('Native replay failed the internal checks or energy comparison');
      const outside=[];
      for(const [key,limit] of Object.entries(data.tolerance)){
        if(key==='correlationEnergy'&&input.method!=='mp2'||key==='lumo'&&!(key in r.values)&&!(key in ref))continue;
        const x=[r.values[key]].flat(),y=[ref[key]].flat();
        if(x.length===0||x.length!==y.length||!x.every(Number.isFinite)||!y.every(Number.isFinite))
          throw Error('Missing or invalid '+key);
        const eps=key==='energy'&&input.method==='mp2'?data.mp2EnergyTolerance:limit;
        if(x.some((v,j)=>Math.abs(v-y[j])>eps))outside.push(key);
      }
      if(outside.length)review.push({tag,outside});
      else matches++;
      if(JSON.stringify(outside)!==JSON.stringify(row.failed))changed.push(tag);
    }catch(e){failed.push({tag,error:e.message})}
  }
  return {...results,cases:cases.length,nativeReplays:cases.length-failed.length,
    reference:reference?'User-supplied PySCF output':'Saved PySCF output',referenceVersion:(reference||data.reference).version,
    withinTolerance:matches,review,changed,failed,passed:!failed.length&&!changed.length,
    criterion:'Replay reproduces the recorded comparisons, including exceptions. Review every flagged state.'};
}
try{
  const result=check();
  console.log(JSON.stringify(result,null,2));
  if(!result.passed)process.exitCode=2;
}catch(e){console.error(JSON.stringify({error:e.message}));process.exitCode=1}
