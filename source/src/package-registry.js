// Aether Package 2.0. Recognition is data-only. No file loaders, network or code evaluation.
;(() => {
'use strict';
const format='aether.package.v2', apiVersion='2.0.0';
const points=Object.freeze([
  'commands','menus','toolbars','contextMenus','panels','settings','shortcuts','statusBars',
  'tabs','dialogs','search','home','languages','themes','mouseActions','templates',
  'methods','functionals','basisSets','nuclearBases','ecps','dispersion','solvents',
  'integrals','scfSolvers','initialGuesses','diagonalizers','grids','optimizers','hessians',
  'reactionPaths','tunnelling','neo','dynamics','periodic','errorEstimates','postprocessors',
  'circuits','ansatz','statePreparation','mappings','vqeOptimizers','sqdSelectors','measurements',
  'circuitCompression','transpilers','mitigation','noiseModels','backends','simulators','hybrids',
  'circuitViews','potentials','models','datasets','features','predictors','agents','renderers',
  'backgrounds','shaders','effects','cameras','timelines','overlays','exporters','hooks'
]);
const permissions=Object.freeze([
  'molecule.read','molecule.write','results.read','compute.local','ui.theme','files.read',
  'files.write','network','gpu','process.execute','compute.cloud','compute.paid'
]);
const modes=Object.freeze(['add','replace','before','after','wrap','observe','validate']);
const types=Object.freeze([
  'Molecule','Crystal','BasisSet','Wavefunction','DensityMatrix','Hamiltonian','QuantumCircuit',
  'Energy','Gradient','Hessian','Trajectory','Spectrum','ReactionPath','Dataset','Plot','Scene'
]);
const check=(ok,message)=>{if(!ok)throw Error(message)};
const object=v=>v!==null&&typeof v==='object'&&!Array.isArray(v);
const plain=(s,n=160)=>typeof s==='string'&&s.length<=n&&s.trim()&&!/[\x00-\x1f\x7f-\x9f\u202a-\u202e\u2066-\u2069]/u.test(s);
const id=s=>plain(s,96)&&/^[A-Za-z][A-Za-z0-9_-]*(?:\.[A-Za-z0-9_-]+)*$/.test(s)&&!(s in Object.prototype)&&s!=='prototype';
const path=s=>plain(s,256)&&s.split('/').every(p=>/^[A-Za-z0-9_-][A-Za-z0-9_.-]*$/.test(p));
const unique=a=>Array.isArray(a)&&new Set(a).size===a.length;
const color=s=>typeof s==='string'&&/^#[0-9a-f]{6}$/i.test(s);
const own=(o,k)=>Object.hasOwn(o,k);
const keyOf=m=>m.id+'@'+m.version;

// Reject non-JSON values and dangerous property names before copying data into the host.
function jsonCopy(value){
  let budget=32768;
  function copy(v,depth){
    check(depth<=24&&--budget>=0,'Package structure exceeds limits');
    if(v===null||typeof v==='boolean'||typeof v==='string'||Number.isFinite(v))return v;
    check(v&&typeof v==='object','Expected finite JSON data');
    const array=Array.isArray(v),proto=Object.getPrototypeOf(v);
    check(array||proto===null||proto===Object.prototype,'Expected a JSON object');
    const keys=Object.keys(v),out=array?[]:{};
    check(!array||keys.length===v.length,'Invalid array');
    for(const [i,k] of keys.entries()){
      const descriptor=Object.getOwnPropertyDescriptor(v,k);
      check(own(descriptor,'value')&&(!array||String(i)===k)&&!['__proto__','constructor','prototype'].includes(k),'Invalid JSON key');
      out[k]=copy(descriptor.value,depth+1);
    }
    return out;
  }
  return copy(value,0);
}
function canonical(v){
  if(Array.isArray(v))return '['+v.map(canonical).join(',')+']';
  if(object(v))return '{'+Object.keys(v).sort().map(k=>JSON.stringify(k)+':'+canonical(v[k])).join(',')+'}';
  return JSON.stringify(v);
}
async function hash(manifest){
  check(globalThis.crypto?.subtle,'SHA-256 requires a secure context');
  const bytes=new TextEncoder().encode(canonical(validate(manifest)));
  return Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',bytes)),v=>v.toString(16).padStart(2,'0')).join('');
}

// SemVer precedence, with a deliberately small, explicit range grammar.
function semver(s){
  if(!plain(s,96))return null;
  const match=/^(0|[1-9]\d*)\.(0|[1-9]\d*)\.(0|[1-9]\d*)(?:-([0-9A-Za-z-]+(?:\.[0-9A-Za-z-]+)*))?(?:\+[0-9A-Za-z-]+(?:\.[0-9A-Za-z-]+)*)?$/.exec(s);
  if(!match)return null;
  const nums=match.slice(1,4).map(Number),pre=match[4]?.split('.')||[];
  if(!nums.every(Number.isSafeInteger)||pre.some(p=>/^0\d+$/.test(p)))return null;
  return {nums,pre};
}
function compareVersions(a,b){
  for(let i=0;i<3;i++)if(a.nums[i]!==b.nums[i])return a.nums[i]-b.nums[i];
  if(!a.pre.length||!b.pre.length)return b.pre.length-a.pre.length;
  for(let i=0;i<Math.min(a.pre.length,b.pre.length);i++){
    const x=a.pre[i],y=b.pre[i],n=/^\d+$/;
    if(x===y)continue;
    if(n.test(x)!==n.test(y))return n.test(x)?-1:1;
    if(n.test(x)&&x.length!==y.length)return x.length-y.length;
    return x<y?-1:1;
  }
  return a.pre.length-b.pre.length;
}
function parseRange(s){
  if(s==='*')return [];
  if(!plain(s,256))return null;
  const terms=s.trim().split(/ +/).map(term=>{
    const [,op='',version]=/^(>=|<=|>|<|=|\^|~)?(.*)$/.exec(term);
    return {op,v:semver(version)};
  });
  return terms.every(t=>t.v)?terms:null;
}
function satisfies(version,range){
  const a=semver(version),terms=parseRange(range);
  if(!a||!terms)return false;
  if(a.pre.length&&!terms.some(({v})=>v.pre.length&&v.nums.every((n,i)=>n===a.nums[i])))return false;
  return terms.every(({op,v})=>{
    const cmp=compareVersions(a,v);
    switch(op){
      case '>=':return cmp>=0;
      case '>':return cmp>0;
      case '<=':return cmp<=0;
      case '<':return cmp<0;
      case '^':
      case '~':{
        const length=op==='~'?2:v.nums[0]?1:v.nums[1]?2:3;
        return cmp>=0&&v.nums.slice(0,length).every((n,i)=>n===a.nums[i]);
      }
      default:return cmp===0;
    }
  });
}

function setting(def,value){
  const {type,min,max,options}=def;
  const number=type==='integer'?Number.isSafeInteger:Number.isFinite;
  let ok;
  switch(type){
    case 'number':case 'integer':
      ok=number(value)&&(min===undefined||number(min)&&value>=min)&&(max===undefined||number(max)&&value<=max);
      break;
    case 'boolean':ok=typeof value==='boolean';break;
    case 'string':ok=value===''||plain(value,512);break;
    case 'color':ok=color(value);break;
    case 'select':case 'choice':
      ok=unique(options)&&options.length<=64&&options.every(x=>plain(x))&&options.includes(value);
      break;
    default:ok=false;
  }
  check(ok,'Invalid setting '+def.id);
  return value;
}
function settings(manifest,values={}){
  const defs=manifest.contributes.settings||[];
  check(object(values)&&Object.keys(values).every(k=>defs.some(d=>d.id===k)),'Unknown setting');
  return Object.fromEntries(defs.map(d=>[d.id,setting(d,own(values,d.id)?values[d.id]:d.default)]));
}
function validateEntry(point,e,commands){
  check(object(e)&&!own(e,'packageId')&&!own(e,'packageVersion'),'Invalid contribution '+point);
  if(own(e,'id')||!['menus','shortcuts','toolbars','contextMenus'].includes(point))check(id(e.id),'Invalid '+point+' id');
  if(own(e,'title'))check(plain(e.title),'Invalid '+point+' title');
  if(own(e,'command')||['menus','shortcuts','toolbars','contextMenus'].includes(point))
    check(id(e.command)&&commands.has(e.command),'Unknown local command in '+point);
  for(const k of ['entry','handler'])if(own(e,k))check(path(e[k]),'Expected a relative path for '+k);
  switch(point){
    case 'commands':
      check(plain(e.title)&&(id(e.action)||e.handler)&&(!own(e,'action')||id(e.action)),'Invalid command');
      if(own(e,'params'))check(object(e.params),'Invalid command parameters');
      break;
    case 'menus':check(id(e.location)&&plain(e.title),'Invalid menu');break;
    case 'shortcuts':check(plain(e.key,64),'Invalid shortcut');break;
    case 'settings':setting(e,e.default);break;
    case 'panels':check(typeof e.text==='string'&&e.text.length<=8192,'Invalid panel');break;
    case 'templates':check(plain(e.method)&&plain(e.basis),'Invalid template');break;
    case 'scfSolvers':check(own(e,'entry')||object(e.options),'Invalid SCF solver');break;
    case 'circuits':check(object(e.circuit),'Invalid circuit');break;
    case 'languages':check(object(e.labels)&&Object.values(e.labels).every(t=>typeof t==='string'&&t.length<=4096),'Invalid language');break;
    case 'themes':
      check(color(e.accent)&&(!own(e,'background')||color(e.background))&&
        (!own(e,'opacity')||Number.isFinite(e.opacity)&&e.opacity>=0&&e.opacity<=1),'Invalid theme');
      break;
    case 'hooks':check(id(e.stage)&&modes.includes(e.mode),'Invalid pipeline hook');break;
  }
}
function validate(input){
  const m=jsonCopy(input);
  check(object(m)&&m.format===format,'Expected '+format);
  check(new TextEncoder().encode(JSON.stringify(m)).length<=1024*1024,'Package exceeds 1 MiB');
  const keys=['format','id','name','version','apiVersion','description','authors','license','doi','citation',
    'homepage','tags','requirements','platforms','dependencies','conflicts','permissions','contributes'];
  for(const k of Object.keys(m))check(keys.includes(k),'Unknown manifest field '+k);
  check(id(m.id)&&plain(m.name)&&semver(m.version)&&parseRange(m.apiVersion),'Invalid package id, name, version or apiVersion');
  if(!own(m,'permissions'))m.permissions=[];
  check(unique(m.permissions)&&m.permissions.every(p=>permissions.includes(p)),'Unknown or duplicate permission');
  for(const field of ['description','license','doi','citation','homepage'])if(own(m,field))check(plain(m[field],2048),'Invalid '+field);
  if(m.homepage){
    const u=new URL(m.homepage);
    check(u.protocol==='https:'&&!u.username&&!u.password,'Expected an HTTPS homepage without credentials');
  }
  for(const k of ['authors','tags','requirements','platforms'])if(own(m,k))
    check(unique(m[k])&&m[k].length<=64&&m[k].every(x=>plain(x)),'Invalid '+k);
  if(Array.isArray(m.conflicts)){
    check(unique(m.conflicts)&&m.conflicts.every(id),'Invalid conflicts');
    m.conflicts=Object.fromEntries(m.conflicts.map(k=>[k,'*']));
  }
  for(const field of ['dependencies','conflicts'])if(own(m,field)){
    check(object(m[field])&&Object.keys(m[field]).length<=64,'Invalid '+field);
    for(const [k,v] of Object.entries(m[field]))check(id(k)&&k!==m.id&&parseRange(v),'Invalid '+field+' '+k);
  }
  const c=m.contributes;
  check(object(c)&&Object.keys(c).length>0,'Expected contributions');
  const commands=new Set(Array.isArray(c.commands)?c.commands.map(e=>e?.id):[]);
  let count=0;
  for(const [point,items] of Object.entries(c)){
    check(points.includes(point)&&Array.isArray(items),'Unknown or invalid contribution point '+point);
    const used=new Set();
    for(const e of items){
      check(++count<=512,'Too many contributions');
      validateEntry(point,e,commands);
      const key=entryKey(point,e);
      if(key){
        check(!used.has(key),'Duplicate contribution '+key);
        used.add(key);
      }
    }
  }
  check(count>0,'Expected at least one contribution');
  return m;
}
function entryKey(point,e){
  if(point==='shortcuts')return point+'/'+e.key.replace(/\s+/g,'').toLowerCase().split('+').sort().join('+');
  return e.id?point+'/'+e.id:null;
}

// A producer exports full metadata. A consumer can constrain any subset of it.
// Basis definitions and units are compared structurally, never converted implicitly.
const dimensions=['units','atomOrder','frame','basis','precision'];
const descriptor=v=>plain(v,1024)||object(v)&&Object.keys(v).length>0;
function validDimension(field,v){
  if(field==='atomOrder')return v===null||unique(v)&&v.length>0&&v.every(x=>Number.isSafeInteger(x)&&x>=0||plain(x));
  if(field==='units'&&object(v))return Object.keys(v).length>0&&Object.values(v).every(unit=>plain(unit));
  return (field==='frame'||field==='basis')&&v===null||descriptor(v);
}
function compatibility(source,target){
  const issues=[];
  if(!types.includes(source?.type)||source.type!==target?.type)issues.push('type');
  if(!satisfies(source?.version,target?.version??'*'))issues.push('version');
  for(const field of dimensions){
    const value=source?.[field];
    if(!validDimension(field,value)||
      target&&own(target,field)&&canonical(value)!==canonical(target[field]))issues.push(field);
  }
  if(!descriptor(source?.provenance))issues.push('provenance');
  return {ok:!issues.length,issues};
}
function data(type,value,metadata){
  const packet={version:'1.0.0',...jsonCopy(metadata),type,value};
  const {ok,issues}=compatibility(packet,{type,version:packet.version});
  check(ok&&value!==undefined&&(type!=='Energy'||Number.isFinite(value)),'Invalid scientific data '+issues.join(', '));
  return packet;
}

function freeze(v){
  if(v!==null&&typeof v==='object'){
    for(const x of Object.values(v))freeze(x);
    Object.freeze(v);
  }
  return v;
}
function pinsMap(pins){
  check(object(pins)&&Object.entries(pins).every(([k,v])=>id(k)&&semver(v)),'Invalid package pins');
  return new Map(Object.entries(pins));
}
function makeRecord(input,{hash='',builtin=false,quarantined=''}){
  const m=freeze(validate(input));
  check(hash===''||typeof hash==='string'&&/^[0-9a-f]{64}$/.test(hash),'Invalid SHA-256');
  check(typeof builtin==='boolean'&&typeof quarantined==='string'&&quarantined.length<=1024,'Invalid package state');
  const keys=[];
  for(const [point,entries] of Object.entries(m.contributes))
    for(const e of entries){
      const k=entryKey(point,e);
      if(k)keys.push(k);
    }
  return {manifest:m,id:m.id,version:m.version,name:m.name,hash,builtin,quarantined,keys,
    grants:builtin?[...m.permissions]:[],hooks:new Set()};
}
function groupFor(r,enabled){
  check(typeof enabled==='boolean','Expected enabled flag');
  return {builtin:r.builtin,enabled,versions:new Map(),preferred:r.version,manual:false};
}
function sorted(group){
  return [...group.versions.values()].sort((a,b)=>compareVersions(semver(b.version),semver(a.version)));
}
const conflict=(a,b)=>satisfies(b.version,a.manifest.conflicts?.[b.id]);
const deps=r=>Object.entries(r.manifest.dependencies||{});

function resolve(groups,pins,safeMode){
  const chosen=new Map(),active=new Map(),taken=new Map();
  const reasons=r=>{
    const issues=[];
    if(safeMode&&!r.builtin)issues.push('Safe mode');
    if(!r.enabled)issues.push('Disabled');
    if(r.quarantined)issues.push('Quarantined: '+r.quarantined);
    if(pins.has(r.id)&&pins.get(r.id)!==r.version)issues.push('Pinned: '+pins.get(r.id));
    if(!satisfies(apiVersion,r.manifest.apiVersion))issues.push('API '+r.manifest.apiVersion+' required');
    return issues;
  };
  for(const [name,g] of groups){
    chosen.set(name,g.versions.get(pins.get(name))||g.versions.get(g.preferred));
    for(const r of g.versions.values()){
      r.enabled=g.enabled;
      r.active=r.selected=false;
      r.issues=[];
    }
  }
  // Promote an installed version satisfying every requester, unless the user chose a
  // specific release. A bounded pass also covers dependencies of promoted versions.
  for(let pass=0;pass<groups.size;pass++){
    const constraints=new Map();
    for(const r of chosen.values())if(!reasons(r).length){
      for(const [name,range] of deps(r)){
        if(!constraints.has(name))constraints.set(name,new Set());
        constraints.get(name).add(range);
      }
    }
    let changed=false;
    for(const [name,ranges] of constraints){
      const g=groups.get(name);
      if(!g||g.manual||g.builtin||g.versions.size===1||pins.has(name))continue;
      const fits=r=>!reasons(r).length&&[...ranges].every(range=>satisfies(r.version,range));
      if(fits(chosen.get(name)))continue;
      const next=sorted(g).find(fits);
      if(next){chosen.set(name,next);changed=true}
    }
    if(!changed)break;
  }
  const visiting=new Set();
  function visit(r){
    if(r.active||r.issues.length)return;
    if(visiting.has(r)){
      r.issues.push('Dependency cycle: '+[...visiting,r].map(x=>x.id).join(' → '));
      return;
    }
    r.issues=reasons(r);
    if(r.issues.length)return;
    visiting.add(r);
    for(const [name,range] of deps(r)){
      const dep=chosen.get(name);
      if(!dep||!satisfies(dep.version,range)){
        r.issues.push('Requires '+name+' '+range+(dep?' (found '+dep.version+')':''));
      }else{
        visit(dep);
        if(!dep.active)r.issues.push('Inactive dependency: '+name);
      }
    }
    visiting.delete(r);
    if(r.issues.length)return;
    for(const other of active.values())if(conflict(r,other)||conflict(other,r))r.issues.push('Conflict: '+keyOf(other));
    for(const k of r.keys)if(taken.has(k))r.issues.push('Conflict: '+k+' ('+taken.get(k)+')');
    if(!r.issues.length){
      r.active=true;
      active.set(r.id,r);
      for(const k of r.keys)taken.set(k,r.id);
    }
  }
  // Built-ins own their hooks and IDs even if a colliding manifest was read first.
  for(const r of [...chosen.values()].sort((a,b)=>Number(b.builtin)-Number(a.builtin))){
    r.selected=true;
    visit(r);
  }
  for(const g of groups.values())for(const r of g.versions.values()){
    if(!r.active&&!r.builtin)r.grants=[];
  }
  return {chosen,active};
}

function create(options={}){
  let groups=new Map(),pins=pinsMap(options.pins||{}),safeMode=!!options.safeMode;
  let {chosen,active}=resolve(groups,pins,safeMode);
  const listeners=new Set();
  function refresh(){
    ({chosen,active}=resolve(groups,pins,safeMode));
    for(const listener of [...listeners]){
      try{listener()}catch(error){listeners.delete(listener);console.error('Aether registry listener',error)}
    }
  }
  function record(name,version){
    return version===undefined?chosen.get(name):groups.get(name)?.versions.get(version);
  }
  function requireRecord(name,version){
    const r=record(name,version);
    check(r,'Unknown package '+name+(version?'@'+version:''));
    return r;
  }
  function view(r){
    if(!r)return;
    const {id,name,version,hash,manifest,builtin,enabled,selected,active,quarantined,issues,grants}=r;
    return {id,name,version,hash,manifest,builtin,enabled,selected,active,quarantined,issues:[...issues],grants:[...grants]};
  }
  function list(){
    return [...groups.values()].flatMap(g=>sorted(g).map(view));
  }
  function install(input,options={}){
    const r=makeRecord(input,{hash:options.hash,builtin:options.builtin});
    const g=groups.get(r.id)||groupFor(r,options.enabled??true);
    check(g.builtin===r.builtin,'Reserved package id '+r.id);
    const previous=g.versions.get(r.version);
    if(previous){
      check(previous.hash===r.hash&&canonical(previous.manifest)===canonical(r.manifest),'Modified package '+keyOf(r));
      return view(previous);
    }
    check(list().length<256,'Package limit of 256 versions reached');
    g.versions.set(r.version,r);
    if(options.activate!==false){g.preferred=r.version;g.manual=false}
    groups.set(r.id,g);
    refresh();
    return view(r);
  }
  function select(name,version){
    const r=requireRecord(name,version),g=groups.get(name);
    check(!pins.has(name)||pins.get(name)===version,'Pinned: '+pins.get(name));
    g.preferred=r.version;
    g.manual=true;
    refresh();
    return view(r);
  }
  function enable(name,enabled=true){
    requireRecord(name);
    check(typeof enabled==='boolean','Expected enabled flag');
    groups.get(name).enabled=enabled;
    refresh();
    return view(chosen.get(name));
  }
  function remove(name,version){
    const r=requireRecord(name,version),g=groups.get(name);
    check(!r.builtin,'Cannot remove a built-in package');
    g.versions.delete(r.version);
    if(!g.versions.size)groups.delete(name);
    else if(g.preferred===r.version){g.preferred=sorted(g)[0].version;g.manual=false}
    refresh();
  }
  function grant(name,requested){
    const r=requireRecord(name);
    check(unique(requested)&&requested.every(p=>r.manifest.permissions.includes(p)),'Undeclared permission');
    check(r.active||!requested.length,'Inactive package '+name);
    r.grants=[...requested];
    refresh();
    return view(r);
  }
  function can(name,permission){
    return !!active.get(name)?.grants.includes(permission);
  }
  function isolate(r,message){
    r.quarantined=String(message||'Hook failed').slice(0,1024);
    refresh();
    return view(r);
  }
  function entries(point){
    check(points.includes(point),'Unknown contribution point '+point);
    return [...active.values()].flatMap(r=>(r.manifest.contributes[point]||[]).map(e=>({
      ...e,packageId:r.id,packageVersion:r.version
    })));
  }
  function exportState(){
    return list().filter(r=>!r.builtin).map(({manifest,hash,enabled,selected,quarantined})=>
      ({manifest:structuredClone(manifest),hash,enabled,selected,quarantined}));
  }
  function restore(state){
    // Validate in isolation and never take trust, grants or callbacks from an import.
    check(Array.isArray(state)&&state.length+list().filter(r=>r.builtin).length<=256,'Invalid registry state');
    const next=new Map([...groups].filter(([,g])=>g.builtin));
    const selected=new Set();
    for(const item of state){
      const r=makeRecord(item.manifest,{hash:item.hash,quarantined:item.quarantined});
      const g=next.get(r.id)||groupFor(r,item.enabled??true);
      check(!g.builtin&&!g.versions.has(r.version),'Duplicate or reserved package '+keyOf(r));
      check((item.enabled??true)===g.enabled&&(!own(item,'selected')||typeof item.selected==='boolean'),'Invalid version state');
      if(item.selected){
        check(!selected.has(r.id),'Multiple selected versions of '+r.id);
        selected.add(r.id);
        g.preferred=r.version;
        g.manual=true;
      }
      g.versions.set(r.version,r);
      next.set(r.id,g);
    }
    groups=next;
    refresh();
    return list();
  }
  async function restoreVerified(state){
    check(Array.isArray(state)&&state.length<=256,'Invalid registry state');
    const snapshot=structuredClone(state);
    for(const item of snapshot)check(await hash(item.manifest)===item.hash,'Package checksum mismatch');
    return restore(snapshot);
  }
  function subscribe(listener){
    check(typeof listener==='function','Expected a listener');
    listeners.add(listener);
    return ()=>listeners.delete(listener);
  }
  // Only host code may supply a callback. Registration is scoped to this exact
  // record, so switching releases or restoring a profile cannot reuse it.
  function hook(name,spec,callback){
    const r=requireRecord(name);
    check(id(spec?.stage)&&id(spec.id)&&modes.includes(spec.mode)&&typeof callback==='function','Invalid hook');
    const required=spec.permissions??r.manifest.permissions;
    check(unique(required)&&required.every(p=>r.manifest.permissions.includes(p)),'Undeclared hook permission');
    const h={owner:r,stage:spec.stage,id:spec.id,mode:spec.mode,required:[...required],callback,
      input:spec.input&&jsonCopy(spec.input),output:spec.output&&jsonCopy(spec.output)};
    check(![...r.hooks].some(x=>x.stage===h.stage&&x.id===h.id),'Duplicate hook '+h.id);
    r.hooks.add(h);
    return ()=>r.hooks.delete(h);
  }
  function run(stage,input,standard,{choice,compare}={}){
    check(id(stage)&&typeof standard==='function','Invalid pipeline stage');
    const allowed=h=>active.get(h.owner.id)===h.owner&&h.required.every(p=>can(h.owner.id,p));
    const hooks=[...active.values()].flatMap(r=>[...r.hooks].filter(h=>h.stage===stage&&allowed(h)));
    const of=mode=>hooks.filter(h=>h.mode===mode);
    const providers=choice?of('add').filter(h=>h.id===choice):of('replace');
    check(!choice||providers.length,'Unavailable pipeline choice '+choice);
    check(providers.length<=1,'Conflicting providers for '+stage);
    if(!hooks.length)return standard(input);
    const provider=providers[0];
    let changedBy=null,baseline,computed=false,coreError;
    const baselineRun=()=>{
      if(!computed){baseline=standard(structuredClone(input));computed=true}
      return baseline;
    };
    class Failure extends Error{
      constructor(h,message){super(message);this.owner=h.owner}
    }
    function accepts(v,spec){
      if(!spec)return;
      const result=compatibility(v,spec);
      check(result.ok,'Incompatible data '+result.issues.join(', '));
    }
    function invoke(h,value,next){
      try{
        check(allowed(h),'Inactive hook '+h.id);
        accepts(value,h.input);
        const result=h.callback(value,next);
        if(result&&typeof result.then==='function'){
          Promise.resolve(result).catch(()=>{});
          throw Error('Only synchronous pipeline hooks are supported');
        }
        if(h.mode!=='observe'&&h.mode!=='validate'){
          check(result!==undefined,'Missing hook output '+h.id);
          accepts(result,h.output);
          changedBy=h;
        }
        return result;
      }catch(error){
        if(error instanceof Failure||error===coreError)throw error;
        throw new Failure(h,error?.message||String(error));
      }
    }
    try{
      let value=structuredClone(input);
      for(const h of of('before'))value=invoke(h,value);
      const wrappers=of('wrap');
      let operation=provider?v=>invoke(provider,v):v=>{
        try{return changedBy||wrappers.length?standard(v):structuredClone(baselineRun())}
        catch(error){coreError=error;throw error}
      };
      for(const h of wrappers.reverse()){
        const next=operation;
        operation=v=>invoke(h,v,next);
      }
      value=operation(value);
      for(const h of of('after'))value=invoke(h,value);
      for(const h of of('validate')){
        if(invoke(h,structuredClone(value))!==true)throw new Failure(changedBy||h,'Validation failed '+h.id);
      }
      if(compare&&changedBy&&compare(structuredClone(value),structuredClone(baselineRun()))!==true)
        throw new Failure(changedBy,'Standard result mismatch at '+stage);
      for(const h of of('observe')){
        if(!allowed(h))continue;
        try{invoke(h,structuredClone(value))}
        catch(error){
          if(!(error instanceof Failure))throw error;
          isolate(error.owner,error.message);
        }
      }
      return value;
    }catch(error){
      if(!(error instanceof Failure))throw error;
      isolate(error.owner,error.message);
      return baselineRun();
    }
  }
  return Object.freeze({
    install,list,get:(name,version)=>view(record(name,version)),entries,enable,select,remove,grant,can,
    quarantine:(name,reason)=>isolate(requireRecord(name),reason),
    retry(name){const r=requireRecord(name);r.quarantined='';refresh();return view(r)},
    setSafeMode(value){check(typeof value==='boolean','Invalid safe mode');safeMode=value;refresh()},
    get safeMode(){return safeMode},
    setPins(values){pins=pinsMap(values);refresh()},
    get pins(){return Object.fromEntries(pins)},
    exportState,restore,restoreVerified,subscribe,hook,run
  });
}
globalThis.AetherRegistry=Object.freeze({
  format,apiVersion,points,permissions,modes,types,create,validate,hash,satisfies,settings,compatibility,data
});
})();
