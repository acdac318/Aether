// One portable package contract for the browser, offline kit and CLI.
;(()=>{
'use strict';
const format='aether.package.v1', utf8=new TextEncoder();
// Public slugs are independent of display names and execution permissions.
const categories=Object.freeze(['electronic-structure','molecular-mechanics','structure','dynamics','reactions','spectroscopy',
  'materials','quantum-computing','machine-learning','analysis','visualization','workflow','interoperability','education','other']);
const check=(ok,message)=>{if(!ok)throw Error(message)};
const obj=x=>!!x&&typeof x==='object'&&!Array.isArray(x);
const shape=(o,keys,field)=>check(obj(o)&&Object.keys(o).every(k=>keys.includes(k)),'Invalid or unexpected field in '+field);
const printable=s=>typeof s==='string'&&!/[\x00-\x1f\x7f-\x9f\u202a-\u202e\u2066-\u2069]/u.test(s);
const line=(s,max)=>printable(s)&&!!s.trim()&&s.length<=max;
const list=(a,max,length)=>Array.isArray(a)&&a.length<=max&&a.every(x=>line(x,length))&&new Set(a).size===a.length;
const triple=(a,test)=>Array.isArray(a)&&a.length===3&&a.every(test);
const number=Number.isFinite;
const atom=a=>obj(a)&&!!a.el&&Molecule.elements.includes(a.el)&&[a.x,a.y,a.z].every(number);
async function hash(bytes){
  check(!!globalThis.crypto?.subtle,'SHA-256 requires HTTPS, localhost or a local file');
  return Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes)),n=>n.toString(16).padStart(2,'0')).join('');
}
// Evidence, never an authorization to redistribute or train on the input.
function licenseReview(declared,text=''){
  const known=['MIT','Apache-2.0','BSD-2-Clause','BSD-3-Clause','ISC','CC0-1.0','CC-BY-4.0','CC-BY-SA-4.0','MPL-2.0',
    'GPL-2.0-only','GPL-3.0-only','GPL-3.0-or-later','LGPL-2.1-only','LGPL-3.0-only','LGPL-3.0-or-later'];
  const normalize=v=>known.find(id=>String(v||'').trim().replaceAll(' ','-').toUpperCase()===id.toUpperCase());
  const found=new Set(Array.from(text.matchAll(/^\s*(?:#\s*)?SPDX-License-Identifier:\s*([^\r\n]+)/gmi),m=>normalize(m[1])||'unrecognized'));
  if(/creativecommons\.org\/licenses\/by\/4\.0\b|Creative Commons Attribution 4\.0 International/i.test(text))found.add('CC-BY-4.0');
  if(/^\s*MIT License\s*$/im.test(text)&&/Permission is hereby granted, free of charge/i.test(text))found.add('MIT');
  if(/Apache License\s+Version 2\.0, January 2004/i.test(text))found.add('Apache-2.0');
  if(/creativecommons\.org\/licenses\/by-nc|non-commercial|research use only|academic use only|all commercial rights reserved/i.test(text))found.add('restricted');
  const spdx=normalize(declared);
  const status=!spdx?'unknown':!text.trim()?'missing':!found.size||found.has('unrecognized')?'review':found.size===1&&found.has(spdx)?'matched':'conflict';
  return {status,declared:declared||null,detected:[...found],spdx:spdx||null,requiresReview:true};
}
function params(m,input={}){
  const defs=m.parameters||{};
  shape(input,Object.keys(defs),'parameters');
  return Object.fromEntries(Object.entries(defs).map(([k,p])=>{
    check(/^[A-Za-z][A-Za-z0-9_]{0,31}$/.test(k)&&!(k in Object.prototype),'Invalid parameter name');
    const numeric=['number','integer'].includes(p?.type);
    shape(p,['label','type','default',...(numeric?['min','max']:p?.type==='choice'?['options']:[])],k);
    const v=Object.hasOwn(input,k)?input[k]:p.default;
    if('label' in p)check(line(p.label,80),'Invalid label for '+k);
    if(numeric){
      const test=p.type==='number'?number:Number.isSafeInteger;
      check(test(v)&&(!('min' in p)||(test(p.min)&&v>=p.min))&&(!('max' in p)||(test(p.max)&&v<=p.max)),'Out of range: '+k);
    }else if(p.type==='boolean')check(typeof v==='boolean','Expected a boolean for '+k);
    else if(p.type==='string')check(printable(v)&&v.length<=256,'Expected a short text value for '+k);
    else check(p.type==='choice'&&list(p.options,32,80)&&p.options.includes(v),'Unknown choice or type: '+k);
    return [k,v];
  }));
}
function validate(m,policy){
  shape(m,['format','id','name','version','toolVersion','description','authors','packagers','year','doi','license','homepage','paper','kind','category','tags','parameters','requirements','estimatedMemoryMB','adapter','extension','circuit'],'aether.json');
  check(m.format===format&&['extension','circuit','python','ase'].includes(m.kind),'Expected aether.package.v1 · circuit, extension, python or ase');
  if('category' in m)check(categories.includes(m.category),'Invalid category. Choose one of '+categories.join(', '));
  if('tags' in m)check(list(m.tags,12,32)&&m.tags.every(s=>/^[a-z0-9]+(?:-[a-z0-9]+)*$/.test(s)),
    'Use up to 12 unique tags, each 1–32 lowercase letters or digits with optional hyphens between words');
  check(line(m.id,64)&&/^[a-z][a-z0-9-]{1,63}$/.test(m.id),'Invalid package id');
  check(line(m.name,80)&&line(m.version,64)&&/^[a-zA-Z0-9][a-zA-Z0-9.+_-]{0,63}$/.test(m.version),'Invalid name or version');
  for(const [key,max] of Object.entries({description:400,license:80,paper:300,toolVersion:80}))if(key in m)check(line(m[key],max),'Invalid '+key);
  for(const key of ['authors','packagers'])if(key in m)check(list(m[key],20,100)&&m[key].length,'Invalid '+key);
  if('estimatedMemoryMB' in m)check(Number.isSafeInteger(m.estimatedMemoryMB)&&m.estimatedMemoryMB>0,'Expected positive estimatedMemoryMB');
  if('year' in m)check(Number.isInteger(m.year)&&m.year>=1500&&m.year<=2100,'Invalid publication year');
  if('doi' in m)check(line(m.doi,200)&&/^10\.[0-9]{4,9}\/\S+$/.test(m.doi),'Enter the DOI without the URL');
  if('homepage' in m){
    check(line(m.homepage,1024)&&/^https:\/\/[^\\\s]+$/.test(m.homepage),'Invalid HTTPS homepage');
    const u=new URL(m.homepage);
    check(!u.username&&!u.password,'No credentials in homepage');
  }
  if(m.kind!=='circuit')check(!('circuit' in m),'Use kind circuit for a circuit definition');
  if(m.kind==='circuit'){
    check(!['adapter','extension','parameters','requirements'].some(k=>k in m),'Circuit packages contain data only');
    NitrogenCircuit.validate(m.circuit);
  }else if(m.kind==='extension'){
    check(!['adapter','parameters','requirements'].some(k=>k in m)&&m.extension?.format===Extensions.format,'Embed an aether.extension.v1 in extension');
  }else{
    check(!('extension' in m),'Do not mix a native adapter and extension');
    shape(m.adapter,['file','sha256'],'adapter');
    check(m.adapter.file==='adapter.py'&&line(m.adapter.sha256,64)&&/^[0-9a-f]{64}$/.test(m.adapter.sha256),'Expected adapter.py and its SHA-256');
    if('requirements' in m)check(list(m.requirements,32,160)&&m.requirements.every(d=>/^[a-zA-Z0-9][a-zA-Z0-9._-]*==[a-zA-Z0-9][a-zA-Z0-9.+!_-]*$/.test(d)),'Use exact dependency pins: name==version');
    if('parameters' in m)check(obj(m.parameters)&&Object.keys(m.parameters).length<=(policy?.maxParameters??32),'Up to '+(policy?.maxParameters??32)+' named parameters');
    params(m);
  }
  return m.id+'@'+m.version;
}
async function parse(raw,{adapter,signal,resolvePolicy}={}){
  const m=JSON.parse(raw.text),policy=m?.adapter&&resolvePolicy?await resolvePolicy(m):null;
  const key=validate(m,policy),cap=policy?policy.adapterKiB*1024:Extensions.maxBytes;
  const source=raw.source,digest=raw.sha256;
  let code=null;
  if(m.kind==='extension')await Extensions.load(m.extension);
  else if(m.kind!=='circuit'){
    if(!adapter&&source!=='local')adapter=await Extensions.adapter(source,signal,cap);
    if(adapter instanceof Blob){
      check(adapter.size<=cap,'adapter.py exceeds '+cap/1024+' KiB');
      adapter=new Uint8Array(await adapter.arrayBuffer());
    }
    check(adapter instanceof Uint8Array,'Select aether.json and adapter.py together');
    check(adapter.length>0&&adapter.length<=cap,'adapter.py must be 1–'+cap+' bytes');
    check(await hash(adapter)===m.adapter.sha256,'SHA-256 mismatch for adapter.py. Check the version and line endings.');
    code=new TextDecoder('utf-8',{fatal:true,ignoreBOM:true}).decode(adapter);
    check(!code.includes('\0'),'Invalid adapter source');
  }
  return {key,source,digest,manifest:m,code,json:new TextDecoder('utf-8',{ignoreBOM:true}).decode(raw.bytes)};
}
async function restore(record,resolvePolicy){
  const raw=await Extensions.read(record.json,{filename:'aether.json',sha256:record.digest});
  const item=await parse(raw,{resolvePolicy,adapter:utf8.encode(record.code??'')});
  check(item.key===record.key,'Invalid package key');
  item.source=record.source;
  // Recompute the displayed license status from saved evidence.
  if(record.licenseText&&record.licenseText.length<=Extensions.maxBytes){
    item.licenseText=record.licenseText;
    item.licenseReview={...licenseReview(item.manifest.license,item.licenseText),sha256:await hash(utf8.encode(item.licenseText))};
  }
  return item;
}
function citation({manifest:m,source,key}){
  return [m.authors?.join(', '),m.year&&'('+m.year+')',m.paper||m.name,m.toolVersion&&m.name+' '+m.toolVersion,m.doi&&'https://doi.org/'+m.doi,m.homepage,'Aether Package '+key,m.packagers&&'Packaged by '+m.packagers.join(', '),source!=='local'&&source].filter(Boolean).join(' · ');
}
function job(m,s,input,options={}){
  check(['python','ase'].includes(m.kind),'Use the browser extension installer');
  check(Array.isArray(s.atoms)&&s.atoms.length>0&&s.atoms.every(atom),'Invalid structure');
  const common={atoms:s.atoms.map(({el,x,y,z})=>({el,x,y,z})),charge:s.charge??0,multiplicity:s.multiplicity??1,pbc:s.pbc??Array(3).fill(!!s.cell),parameters:params(m,input)};
  if(s.cell)common.cell=s.cell;
  check(triple(common.pbc,x=>typeof x==='boolean')&&(s.cell?triple(s.cell,x=>triple(x,number)):!common.pbc.some(Boolean)),'Check periodic cell and boundary conditions');
  check(Number.isInteger(common.charge)&&Number.isInteger(common.multiplicity)&&common.multiplicity>0,'Invalid charge or multiplicity');
  if(m.kind==='python')return {format:'aether.job.v1',...common};
  const {task='sp',device='cpu',steps=50,fmax=.05}=options;
  check(['sp','opt'].includes(task)&&['cpu','cuda'].includes(device)&&Number.isInteger(steps)&&steps>=1&&steps<=500&&number(fmax)&&fmax>0,'Check ASE settings');
  return {format:'aether.model-job.v1',model:'custom',task,device,steps,fmax,...common};
}
function result(m,j,r){
  const val=v=>number(v)||(printable(v)&&v.length<=2048);
  if(r?.atoms)check(Array.isArray(r.atoms)&&r.atoms.length===j.atoms.length&&r.atoms.every((a,i)=>atom(a)&&a.el===j.atoms[i].el),'Element or atom order mismatch');
  if(m.kind==='ase'){
    check(r?.format==='aether.model-result.v1'&&r.model==='custom'&&r.task===j.task&&r.atoms&&number(r.energyEV)&&typeof r.converged==='boolean'&&Array.isArray(r.forces)&&r.forces.length===j.atoms.length&&r.forces.every(v=>triple(v,number)),'Invalid ASE model result');
    return r;
  }
  check(r?.format==='aether.result.v1'&&line(r.summary,2048)&&obj(r.values)&&Object.entries(r.values).every(([k,v])=>line(k,160)&&(val(v)||typeof v==='boolean')),'Expected summary and scalar values in aether.result.v1');
  if('table' in r){
    const {columns,rows}=r.table||{};
    check(list(columns,128,160)&&columns.length&&Array.isArray(rows)&&rows.length<=100000&&rows.every(a=>Array.isArray(a)&&a.length===columns.length&&a.every(val)),'Malformed result table');
  }
  return r;
}
globalThis.AetherPackages=Object.freeze({format,categories,hash,licenseReview,params,validate,parse,restore,citation,job,result});
})();
