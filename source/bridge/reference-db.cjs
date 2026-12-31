'use strict';
// Reproducible two-atom reference set for browser, CLI and AI. No private inputs.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
require('../src/chem.js');
const filename=path.join(__dirname,'../docs/reference-db.json');
const hash=x=>crypto.createHash('sha256').update(x).digest('hex');
const source=hash(JSON.stringify(['molecular-symmetry','scf-rules','chem'].map(module=>
  fs.readFileSync(path.join(__dirname,'../src/'+module+'.js'),'utf8').replace(/\r\n?/g,'\n'))));
const canonical=x=>JSON.stringify(x,(_,o)=>o&&typeof o==='object'&&!Array.isArray(o)?Object.fromEntries(Object.keys(o).sort().map(k=>[k,o[k]])):o);
function spec(el,distance,method,basisSet){
  return {atoms:[{el,x:0,y:0,z:0},{el:'H',x:distance,y:0,z:0}],method,basisSet,charge:0,multiplicity:1,frozenCore:false,tuning:Chem.tuningDefaults};
}
const driver={engine:'Aether Chem',source,task:'sp',positionUnit:'Å',energyUnit:'Ha'};
const rowKey=(driver,input)=>hash(canonical({driver,input}));
const replayFile=path.join(__dirname,'../docs/reference-replay.json');

// Keep the original method-major order and key. Share the restricted
// determinant only within one validated distance/basis pair.
function calculate(reuse){
  const rows=[],failures=[];
  const solve=reuse?Chem.singlePoints():Chem.run;
  for(const [el,start,step,end] of [['H',40,1,140],['Li',110,2,210],['F',75,1,105]]){
    for(const basis of ['sto-3g','3-21g','6-31g']){
      const groups={rhf:[],mp2:[]};
      for(let i=start;i<=end;i+=step){
        for(const method of ['rhf','mp2']){
          const d=i/100,input=spec(el,d,method,basis);
          try{
            const r=solve(input);
            if(!r.converged||!Number.isFinite(r.energy)||r.basisSet!==basis||canonical(r.tuning)!==canonical(input.tuning))throw Error('convergence or protocol');
            groups[method].push([el,d,method,basis,r.energy,r.iterations,rowKey(driver,input)]);
          }catch(e){failures.push([el,d,method,basis,e.message])}
        }
      }
      rows.push(...groups.rhf,...groups.mp2);
    }
  }
  if(failures.length||rows.length!==1098)throw Error('Incomplete reference grid: '+rows.length+' points. '+JSON.stringify(failures.slice(0,2)));
  return {format:'aether.reference.v1',driver,defaults:{...spec('H',.74,'rhf','sto-3g'),atoms:undefined,method:undefined,basisSet:undefined},geometry:'atom 1 (el,0,0,0), atom 2 (H,x,0,0)',fields:['el','x','method','basisSet','energy','iterations','digest'],rows,failures};
}
function generate(){
  const set=calculate(true);
  fs.writeFileSync(filename,JSON.stringify(set)+'\n');
  return {records:set.rows.length,failures:0,source};
}

// A new driver can serve an archived database only after exact, complete
// recomputation. Preserve the evidence file, source label and original keys.
function archive(){
  const raw=fs.readFileSync(filename),set=JSON.parse(raw);
  if(set.format!=='aether.reference.v1'||set.rows.length!==1098||set.failures.length||
      canonical({...set.driver,source})!==canonical(driver))throw Error('Invalid reference metadata');
  const records=new Map();
  for(const row of set.rows){
    const [el,d,method,basis,energy,iterations,key]=row;
    if(records.has(key)||rowKey(set.driver,spec(el,d,method,basis))!==key||
       !Number.isFinite(energy)||!Number.isInteger(iterations))throw Error('Invalid reference database');
    records.set(key,row);
  }
  const proof={format:'aether.reference-replay.v1',databaseSHA256:hash(raw),archivedSource:set.driver.source,
    currentSource:source,records:records.size,checks:['fresh','shared'],exact:['inputs','energyHa','iterations']};
  return {set,records,proof};
}
function replay(){
  const {set,proof}=archive();
  for(const share of [false,true]){
    const current=calculate(share);
    if(canonical(current.defaults)!==canonical(set.defaults)||canonical(current.fields)!==canonical(set.fields)||
       current.geometry!==set.geometry)throw Error('Reference protocol changed');
    for(const [i,row] of current.rows.entries()){
      if(!row.slice(0,6).every((x,j)=>x===set.rows[i][j]))throw Error('Reference mismatch at row '+i);
    }
  }
  fs.writeFileSync(replayFile,JSON.stringify(proof,null,2)+'\n');
  return proof;
}
let catalog,index,verified;
function load(){
  if(catalog)return catalog;
  const {set,records,proof}=archive();
  if(set.driver.source!==source){
    if(!fs.existsSync(replayFile)||canonical(JSON.parse(fs.readFileSync(replayFile)))!==canonical(proof))
      throw Error('Stale database. Verify exact equivalence with node bridge/reference-db.cjs replay');
    verified=proof;
  }
  index=records;
  return catalog=set;
}
const digest=input=>rowKey(load().driver,input);
function lookup(input){
  const set=load(),key=digest(input),row=index.get(key);
  if(!row)return {hit:false,digest:key};
  return {hit:true,digest:key,driver:set.driver,input,energy:row[4],iterations:row[5],converged:true,
    source:'bundled reference',...(verified?{replay:{...verified}}:{})};
}
if(require.main===module){
  if(process.argv[2]==='generate')console.log(generate());
  else if(process.argv[2]==='replay')console.log(replay());
  else console.log(JSON.stringify(lookup(JSON.parse(fs.readFileSync(0,'utf8')))));
}
module.exports={spec,load,lookup,digest};
