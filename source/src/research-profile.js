// Portable data is built from allowlists. Never serialize store, existing grants or a solver session.
;(()=>{
'use strict';
const profile='aether.profile.v1',bundle='aether.bundle.v1',pkg='aether.package.v2';
const check=(v,msg)=>{if(!v)throw Error(msg)};
const isObj=x=>x!==null&&typeof x==='object'&&!Array.isArray(x);
const line=(x,max=128)=>typeof x==='string'&&x.trim()&&x.length<=max&&!/[\u0000-\u001f<>]/.test(x);
const id=x=>line(x,96)&&/^[a-zA-Z][\w-]*(?:\.[\w-]+)*$/.test(x)&&!(x in Object.prototype);
const color=x=>/^#[\da-f]{6}$/i.test(x);
const patterns=/password|token|credential|api[_. -]?key|secret|bearer |access[_. -]?key|private[_. -]?key|authorization|grants?|approvals?|billing|session[_. -]?id/i;
const keyOf=r=>r.id+'@'+r.version;
const validMethod=m=>['rhf','uhf','mp2','scs-mp2','lda'].includes(m);
const validBasis=b=>['sto-3g','3-21g','6-31g'].includes(b);
const registry=()=>AetherRegistry;
const hashPattern=/^[a-f0-9]{64}$/;
function portableSettings(manifest,values){
  const typed=registry().settings(manifest,values||{});
  // Free text might contain credentials or paths. Restore its declared default locally.
  return Object.fromEntries(manifest.contributes.settings?.filter(d=>!patterns.test(d.id)&&d.type!=='string'&&
    !patterns.test(String(typed[d.id]))).map(d=>[d.id,typed[d.id]])||[]);
}
function lock(reg,values){
  return reg.list().filter(r=>r.selected&&!r.builtin).map(r=>({
    id:r.id,version:r.version,sha256:r.hash,enabled:r.enabled&&!r.quarantined,
    settings:portableSettings(r.manifest,values[keyOf(r)])
  })).sort((a,b)=>a.id.localeCompare(b.id));
}
function plan(o){
  const p={};
  for(const k of ['method','basis','task','engine','resources','dispersion','solvent','scf']){
    if(typeof o?.[k]==='string'&&/^[a-zA-Z0-9_+().*:-]{1,64}$/.test(o[k])&&!patterns.test(o[k]))p[k]=o[k];
  }
  for(const k of ['cores','memoryMB','minutes'])if(Number.isSafeInteger(o?.[k])&&o[k]>0)p[k]=o[k];
  return p;
}
function parse(raw){
  check(isObj(raw)&&raw.format===profile&&line(raw.name,80),'Invalid environment');
  const c=raw.calculation,v=raw.view;
  check(isObj(c)&&validMethod(c.method)&&validBasis(c.basis)&&typeof c.frozenCore==='boolean','Invalid local calculation');
  check(isObj(v)&&color(v.accent)&&color(v.color)&&['dark','system','light'].includes(v.appearance)&&
    ['ball','space','wire'].includes(v.style)&&['satin','gloss','matte'].includes(v.finish)&&
    ['on','off','classic','custom','theme'].includes(v.background)&&typeof v.labels==='boolean','Invalid view');
  check(Array.isArray(raw.packages),'Expected a package lock');
  const used=new Set();
  const packages=raw.packages.map(r=>{
    check(isObj(r)&&id(r.id)&&!used.has(r.id)&&registry().satisfies(r.version,r.version)&&hashPattern.test(r.sha256)&&typeof r.enabled==='boolean','Invalid package lock');
    used.add(r.id);
    const settings=Object.entries(r.settings||{});
    check(settings.every(([k,v])=>id(k)&&!patterns.test(k)&&(Number.isFinite(v)||typeof v==='boolean'||line(v,512)&&!patterns.test(v))),'Invalid portable settings');
    return {id:r.id,version:r.version,sha256:r.sha256,enabled:r.enabled,settings:Object.fromEntries(settings)};
  });
  const width=Number.isFinite(v.width)&&v.width>0?v.width:undefined;
  return {format:profile,name:raw.name,packages,calculation:{method:c.method,basis:c.basis,frozenCore:c.frozenCore,
    tuning:SCFTuning.checked(c.tuning||{}),plan:plan(c.plan)},
    view:{accent:v.accent,color:v.color,appearance:v.appearance,style:v.style,labels:v.labels,finish:v.finish,background:v.background,width,
      collapsed:v.collapsed===true,units:['Ha','eV','kcal/mol','kJ/mol'].includes(v.units)?v.units:'Ha',
      palette:['classic','film','diverging','spectrum'].includes(v.palette)?v.palette:'classic',
      opacity:Number.isFinite(v.opacity)&&v.opacity>=0&&v.opacity<=1?v.opacity:.78}};
}
function inspect(p,reg){
  return p.packages.map(r=>{
    const item=reg.get(r.id,r.version);
    const status=!item?(reg.get(r.id)?'version':'missing'):item.builtin||item.hash!==r.sha256?'hash':item.quarantined&&r.enabled?'quarantined':'matched';
    if(status==='matched')portableSettings(item.manifest,r.settings);
    return {...r,status};
  });
}
// A bundle includes only portable geometry and numeric evidence. It is never loaded as a fresh result.
function specimen(raw){
  check(isObj(raw)&&line(raw.name)&&Array.isArray(raw.atoms)&&raw.atoms.length&&
    Number.isSafeInteger(raw.charge)&&Number.isSafeInteger(raw.multiplicity)&&raw.multiplicity>0,'Invalid molecule');
  const atoms=raw.atoms.map(a=>{
    check(isObj(a)&&Molecule.elements.includes(a.el)&&[a.x,a.y,a.z].every(Number.isFinite),'Invalid atom');
    const {el,x,y,z}=a;
    return {el,x,y,z,...(Number.isFinite(a.mass)&&a.mass>0?{mass:a.mass}:{})};
  });
  return {atoms,name:raw.name,charge:raw.charge,multiplicity:raw.multiplicity};
}
function safeManifest(m){
  const validated=registry().validate(m);
  for(const def of validated.contributes.settings||[]){
    check(!patterns.test(def.id)&&!(def.type==='string'&&def.default),'Review private settings in '+m.id);
  }
  // Do not copy URLs with query credentials or embedded bearer tokens into a bundle.
  const unsafe=x=>typeof x==='string'?/Bearer\s+[\w.-]+|-----BEGIN.*PRIVATE KEY|https?:\/\/\S+[?@]|(?:^|\s)(?:sk-|ghp_)[\w-]{12,}/i.test(x):
    !!x&&typeof x==='object'&&Object.entries(x).some(([k,v])=>patterns.test(k)||unsafe(v));
  check(!unsafe(validated),'Private data suspected in '+m.id);
  return validated;
}
async function unpack(raw){
  const p=parse(raw.profile);
  check(raw.format===bundle&&Array.isArray(raw.manifests)&&raw.manifests.length===p.packages.length,'Incomplete environment bundle');
  const manifests=await Promise.all(raw.manifests.map(async (m,i)=>{
    const def=safeManifest(m),r=p.packages[i];
    check(def.id===r.id&&def.version===r.version&&await registry().hash(def)===r.sha256,'Package checksum mismatch');
    portableSettings(def,r.settings);
    return def;
  }));
  const steps=raw.steps??[];
  check(Array.isArray(steps)&&steps.length<=64&&steps.every(s=>line(s,1024)),'Invalid reproduction instructions');
  return {profile:p,manifests,steps,molecule:raw.molecule?specimen(raw.molecule):null,
    referenceHa:Number.isFinite(raw.referenceHa)?raw.referenceHa:null};
}
const units=Object.freeze({Ha:1,'kcal/mol':627.5094740631,'kJ/mol':2625.49963948,eV:27.211386245981});
function convert(value,from='Ha'){
  check(Number.isFinite(value)&&Object.hasOwn(units,from),'Enter a finite energy');
  const entries=Object.entries(units).map(([u,k])=>[u,value/units[from]*k]);
  check(entries.every(([,v])=>Number.isFinite(v)),'Energy out of range');
  return Object.fromEntries(entries);
}
globalThis.AetherProfile=Object.freeze({profile,bundle,pkg,parse,lock,inspect,specimen,safeManifest,unpack,validMethod,validBasis,portableSettings,units,convert});
})();
