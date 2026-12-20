'use strict';
// Reproducible two-atom reference set for browser, CLI and AI. No private inputs.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
require('../src/chem.js');
const filename=path.join(__dirname,'../docs/reference-db.json');
const hash=x=>crypto.createHash('sha256').update(x).digest('hex');
const source=hash(JSON.stringify(['molecular-symmetry','chem'].map(module=>
  fs.readFileSync(path.join(__dirname,'../src/'+module+'.js'),'utf8').replace(/\r\n?/g,'\n'))));
const canonical=x=>JSON.stringify(x,(_,o)=>o&&typeof o==='object'&&!Array.isArray(o)?Object.fromEntries(Object.keys(o).sort().map(k=>[k,o[k]])):o);
function spec(el,distance,method,basisSet){
  return {atoms:[{el,x:0,y:0,z:0},{el:'H',x:distance,y:0,z:0}],method,basisSet,charge:0,multiplicity:1,frozenCore:false,tuning:Chem.tuningDefaults};
}
const driver={engine:'Aether Chem',source,task:'sp',positionUnit:'Å',energyUnit:'Ha'};
const digest=input=>hash(canonical({driver,input}));
function generate(){
  const rows=[],failures=[];
  for(const [el,start,step,end] of [['H',40,1,140],['Li',110,2,210],['F',75,1,105]]){
    for(const basis of ['sto-3g','3-21g','6-31g'])for(const method of ['rhf','mp2']){
      for(let i=start;i<=end;i+=step){
        const d=i/100,input=spec(el,d,method,basis);
        try{
          const r=Chem.run(input);
          if(!r.converged||!Number.isFinite(r.energy)||r.basisSet!==basis||canonical(r.tuning)!==canonical(input.tuning))throw Error('convergence or protocol');
          rows.push([el,d,method,basis,r.energy,r.iterations,digest(input)]);
        }catch(e){failures.push([el,d,method,basis,e.message])}
      }
    }
  }
  const set={format:'aether.reference.v1',driver,defaults:{...spec('H',.74,'rhf','sto-3g'),atoms:undefined,method:undefined,basisSet:undefined},geometry:'atom 1 (el,0,0,0), atom 2 (H,x,0,0)',fields:['el','x','method','basisSet','energy','iterations','digest'],rows,failures};
  if(rows.length<1000)throw Error('Only '+rows.length+' points. '+JSON.stringify(failures.slice(0,2)));
  fs.writeFileSync(filename,JSON.stringify(set)+'\n');
  return {records:rows.length,failures:failures.length,source};
}
let catalog,index;
function load(){
  if(catalog)return catalog;
  const set=JSON.parse(fs.readFileSync(filename,'utf8'));
  if(set.format!=='aether.reference.v1'||canonical(set.driver)!==canonical(driver))throw Error('Stale database. Regenerate with node bridge/reference-db.cjs generate');
  index=new Map();
  for(const row of set.rows){
    const [el,d,method,basis,energy,iterations,key]=row;
    if(index.has(key)||digest(spec(el,d,method,basis))!==key||!Number.isFinite(energy)||!Number.isInteger(iterations))throw Error('Invalid reference database');
    index.set(key,row);
  }
  return catalog=set;
}
function lookup(input){
  const set=load(),key=digest(input),row=index.get(key);
  if(!row)return {hit:false,digest:key};
  return {hit:true,digest:key,driver:set.driver,input,energy:row[4],iterations:row[5],converged:true,source:'bundled reference'};
}
if(require.main===module){
  if(process.argv[2]==='generate')console.log(generate());
  else console.log(JSON.stringify(lookup(JSON.parse(fs.readFileSync(0,'utf8')))));
}
module.exports={spec,load,lookup,digest};
