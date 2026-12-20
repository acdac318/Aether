'use strict';
// Project clients exchange data only. Never accept scene code, browser state or filesystem paths.
const {sha}=require('./evidence.cjs');
const check=(x,m)=>{if(!x)throw Error(m)};
function view(input){
  const {molecule:m,mode,selected,camera,style,labels,mo,iso,finish,background,fieldIso}=input||{};
  check(m&&Array.isArray(m.atoms)&&m.atoms.length<=4096,'Expected a molecular view');
  const {name,atoms,charge,multiplicity}=globalThis.External.request({...m,format:'aether.project.v1'});
  check(Array.isArray(selected)&&new Set(selected).size===selected.length&&selected.every(i=>Number.isInteger(i)&&i>=0&&i<atoms.length),'Use distinct zero-based atom indices');
  const {m:r,zoom,dx,dy,locked,size,frame}=camera||{};
  const number=(x,n)=>Number.isFinite(x)&&Math.abs(x)<=n;
  check(Array.isArray(r)&&r.length===9&&r.every(x=>number(x,1.001))&&number(zoom,4.01)&&zoom>=.27&&number(dx,1e5)&&number(dy,1e5)&&typeof locked==='boolean','Invalid camera');
  for(let i=0;i<3;i++)for(let j=0;j<3;j++){
    const dot=r[3*i]*r[3*j]+r[3*i+1]*r[3*j+1]+r[3*i+2]*r[3*j+2];
    check(Math.abs(dot-(i===j?1:0))<1e-4,'Expected an orthonormal rotation matrix');
  }
  check(r[0]*(r[4]*r[8]-r[5]*r[7])-r[1]*(r[3]*r[8]-r[5]*r[6])+r[2]*(r[3]*r[7]-r[4]*r[6])>.999,'Reflected camera');
  if(locked)check(['3600x2400','3840x2160','2400x2400','2400x3600','6000x4000'].includes(size)&&number(frame?.x,20)&&number(frame?.y,20)&&number(frame?.scale,30)&&frame.scale>0,'Invalid photo frame');
  check(['orbital','charge','structure','density','esp','spin'].includes(mode)&&['wire','ball','space'].includes(style)&&['matte','gloss','satin'].includes(finish)&&typeof labels==='boolean','Invalid display mode');
  check(Number.isSafeInteger(mo)&&mo>=0&&mo<16384&&[.035,.05,.075,.1,.15,.2].includes(iso)&&number(fieldIso,10)&&fieldIso>0,'Invalid surface');
  check(typeof background==='string'&&/^#[0-9a-f]{6}$/i.test(background),'Invalid background');
  return {molecule:{name,atoms,charge,multiplicity},selected:[...selected],style,labels,mode,mo,iso,finish,fieldIso,background,
    camera:{m:[...r],zoom,dx,dy,locked,...(locked?{size,frame:{x:frame.x,y:frame.y,scale:frame.scale}}:{})}};
}
function apply(data,d){
  const current=data.view?.revision||0;
  check(current===d.expectedRevision,'View changed. Read getView before updating.');
  check(typeof d.actor==='string'&&/^[\p{L}\p{N} ._-]{1,64}$/u.test(d.actor)&&d.actor.trim(),'Invalid client label');
  const value=view(d.view),revision=current+1;
  const entry={actor:d.actor,revision,at:Date.now(),digest:sha(value)};
  data.viewLog=[...(data.viewLog||[]).slice(-199),entry];
  data.view={...entry,value};
  return data.view;
}
function seal(data){
  const payload=JSON.parse(JSON.stringify(data));
  return {...payload,sha256:sha(payload)};
}
function verify(doc){
  const {sha256,...payload}=doc;
  check(payload.format==='aether.study.v1'&&sha(payload)===sha256,'Study content changed or missing integrity information');
  check(Array.isArray(payload.records)&&payload.records.every((j,i)=>j.id===i+1&&j.spec&&(!j.result||sha(j.result)===j.resultDigest)),'Invalid calculation records');
  if(doc.view)check(sha(doc.view.value)===doc.view.digest,'View checksum mismatch');
  return {verified:true,jobs:doc.records.length,revision:doc.revision,sha256};
}
module.exports={apply,seal,verify};
if(require.main===module){
  try{
    const fs=require('node:fs'),file=process.argv[2];
    if(process.argv.length!==3||!file)throw Error('Usage: node bridge/project-state.cjs study.json');
    console.log(JSON.stringify(verify(JSON.parse(fs.readFileSync(file,'utf8')))));
  }catch(e){console.error(e.message);process.exitCode=1}
}
