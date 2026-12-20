#!/usr/bin/env node
// Run from the developer tree or GitHub source/. Never fit or initialize either solver from the other.
'use strict';
const fs=require('node:fs'),path=require('node:path');
const {execFileSync}=require('node:child_process'),crypto=require('node:crypto');
const root=path.resolve(__dirname,'..'),docs=fs.existsSync(path.join(root,'docs/reference-db.json'))?path.join(root,'docs'):path.join(root,'../docs');
const data=name=>JSON.parse(fs.readFileSync(path.join(docs,name),'utf8'));
const sha=b=>crypto.createHash('sha256').update(b).digest('hex');
const digest=name=>sha(fs.readFileSync(path.join(root,name),'utf8').replace(/\r\n?/g,'\n'));
const cases=require('./validation-cases.cjs');
require('../src/chem.js');
const {evaluate}=require('../bridge/validation.cjs');
const version=fs.readFileSync(path.join(root,'bridge/VERSION'),'utf8').trim();
const tolerance={energy:1e-8,scfEnergy:1e-8,correlationEnergy:1e-7,electrons:0,nuclearEnergy:1e-9,
  dipole:1e-5,spinSquared:1e-6,charges:1e-6,homo:1e-6,lumo:1e-6,kinetic:1e-6,attraction:1e-6};
function compare(input,a,b){
  const failed=[],errors={};
  if(a.error||b.error)return {status:a.error?(b.error?'both_failed':'aether_failed'):'reference_failed',failed,errors};
  for(const [name,limit] of Object.entries(tolerance)){
    if(name==='correlationEnergy'&&input.method!=='mp2'||name==='lumo'&&!(name in b)&&!(name in a.values))continue;
    const x=[a.values[name]].flat(),y=[b[name]].flat();
    if(!x.length||x.length!==y.length||!x.every(Number.isFinite)||!y.every(Number.isFinite))throw Error('Missing comparable property '+name);
    const err=Math.max(...x.map((v,k)=>Math.abs(v-y[k])));
    errors[name]=err;
    if(err>(name==='energy'&&input.method==='mp2'?1e-7:limit))failed.push(name);
  }
  if(!a.validation.passed)failed.push('internal');
  return {status:failed.length?'mismatch':'passed',failed,errors};
}
function runNative(){
  return cases.map(({input})=>{
    const t=performance.now();
    let result;
    try{result=evaluate(input)}catch(e){
      result={error:e.message};
      if(e.message.startsWith('SCF did not converge')){
        const dampingSteps=65;
        const tuning={maxIterations:320,dampingSteps,levelShift:.7,damping:.55,diis:true,diisStart:dampingSteps+1,diisHistory:12};
        try{result={...evaluate({...input,tuning}),initialFailure:e.message,retry:tuning}}
        catch(retry){result={initialFailure:e.message,retry:tuning,error:retry.message}}
      }
    }
    return {...result,ms:+(performance.now()-t).toFixed(3)};
  });
}
function archived(){
  const db=data('reference-db.json'),saved=data('reference-check.json');
  const lookup=new Map(saved.rows.map(([hash,energy])=>[hash,energy]));
  if(lookup.size!==db.rows.length||sha(fs.readFileSync(path.join(docs,'reference-db.json'),'utf8').replace(/\r\n?/g,'\n'))!==saved.fileSHA256)
    throw Error('Mismatched reference database');
  const groups={};
  for(const [el,x,method,basisSet,source,,id] of db.rows){
    const row=groups[method]??={cases:0,passed:0,maxSavedDifference:0,maxReferenceDifference:0,failures:[]};
    row.cases++;
    const ref=lookup.get(id);
    if(!Number.isFinite(ref))throw Error('Missing PySCF result');
    try{
      const out=Chem.run({atoms:[{el,x:0,y:0,z:0},{el:'H',x,y:0,z:0}],method,basisSet,...db.defaults});
      const savedError=Math.abs(out.energy-source),refError=Math.abs(out.energy-ref);
      row.maxSavedDifference=Math.max(row.maxSavedDifference,savedError);
      row.maxReferenceDifference=Math.max(row.maxReferenceDifference,refError);
      if(!out.converged||!(savedError<=1e-10&&refError<=(method==='mp2'?1e-7:1e-8)))throw Error('Energy or convergence check');
      row.passed++;
    }catch(e){row.failures.push({id,message:e.message})}
  }
  return {groups,reference:saved.engine,source:saved.fileSHA256,mode:'Recomputed Aether against archived PySCF. Three closed-shell diatomics.'};
}
function generate(){
  const args=process.argv.slice(2);
  if(args.length!==1||!args[0].endsWith('.json'))throw Error('Usage: node tools/validate-molecules.cjs OUTPUT.json');
  const py=process.env.AETHER_DOCS_PYTHON||(process.platform==='win32'?'python':'python3');
  const reference=JSON.parse(execFileSync(py,['-I','-B','-X','utf8',path.join(__dirname,'validation-pyscf.py')],
    {input:JSON.stringify(cases),encoding:'utf8',windowsHide:true,maxBuffer:16000000}));
  const native=runNative();
  write(args[0],reference,native,archived());
}
function write(file,{rows:refs,...reference},native,archive){
  if(refs.length!==cases.length||native.length!==cases.length)throw Error('Incomplete validation run');
  const rows=cases.map((c,i)=>{
    const result={...c,aether:native[i],reference:refs[i],...compare(c.input,native[i],refs[i].values)};
    const search=native[i].stateSearch;
    if(search)result.stateCheck={lowerFound:search.accepted>0,status:search.status};
    return result;
  });
  const sources=Object.fromEntries(['src/model.js','src/chem.js','src/molecular-symmetry.js','src/scf-rules.js',
    'bridge/validation.cjs','tools/validation-cases.cjs','tools/validation-pyscf.py','tools/validate-molecules.cjs'].map(k=>[k,digest(k)]));
  const report={schema:'aether.validation.v1',version,node:process.version,platform:process.platform,arch:process.arch,
    generatedUTC:new Date().toISOString(),reference,sources,archive,tolerance,mp2EnergyTolerance:1e-7,
    comparison:'Fixed geometry, coordinates in angstrom / 0.529177210544. Dipole components in D (2.54174647 D per au) at coordinate origin. Mulliken charges in e. Energies in Ha. MP2 properties from its RHF reference. Maximum absolute component errors. Open-shell states follow separate real internal stability searches. For isolated diatomics both solvers independently orient symmetry-related seeds by the spin-density moment and repeat unperturbed SCF. ROHF uses spin-channel occupations of the shared effective Fock spectrum. No spin projection or fitted energies.',
    rows};
  fs.writeFileSync(file,JSON.stringify(report)+'\n',{flag:'wx'});
  console.log(version,rows.length,'cases,',rows.filter(r=>r.status==='passed').length,'passed');
}
if(require.main===module)generate();
module.exports={cases,compare,archived,runNative,write};
