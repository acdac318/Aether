'use strict';
// Successful PySCF jobs only. Unsigned exchange records never become local cache entries.
const fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const {createHash,createHmac,timingSafeEqual,randomBytes}=require('node:crypto');
const {execFile}=require('node:child_process'),{promisify}=require('node:util');
const {gzipSync,gunzipSync}=require('node:zlib');
require('../src/external.js');
require('../src/pyscf-options.js');
const {PySCFOptions,External}=globalThis;
const MAX=1024*1024,EXPANDED=8*MAX,FORMAT='aether.reuse.v1',ANON='Aether';
const sha=x=>createHash('sha256').update(x).digest('hex');
const check=(ok,message='Invalid PySCF reuse record.')=>{if(!ok)throw Error(message)};
const own=(x,fields)=>check(x&&typeof x==='object'&&!Array.isArray(x)&&Object.keys(x).every(k=>fields.includes(k)));
const hex=x=>typeof x==='string'&&/^[0-9a-f]{64}$/.test(x);
const nested=(base,child)=>{const rel=path.relative(base,child);return !rel||(!path.isAbsolute(rel)&&rel!=='..'&&!rel.startsWith('..'+path.sep))};
// JS shortest round-trip numeric representation. Preserve array and atom order. No tolerance or rounding.
function canon(x,depth=0){
  check(depth<=20);
  if(x===null||typeof x==='string'||typeof x==='boolean')return JSON.stringify(x);
  if(typeof x==='number'){check(Number.isFinite(x));return JSON.stringify(x)}
  if(Array.isArray(x))return '['+x.map(v=>canon(v,depth+1)).join(',')+']';
  check(x&&typeof x==='object'&&[null,Object.prototype].includes(Object.getPrototypeOf(x)));
  return '{'+Object.keys(x).sort().map(k=>JSON.stringify(k)+':'+canon(x[k],depth+1)).join(',')+'}';
}
const equal=(a,b)=>canon(a)===canon(b);
function validateVersions(v){
  own(v,['python','pyscf','numpy','scipy','driver']);
  for(const key of ['python','pyscf','numpy','scipy'])check(typeof v[key]==='string'&&/^\d+(?:\.\d+){1,4}(?:[a-zA-Z0-9.+_-]{0,20})$/.test(v[key]));
  check(hex(v.driver));
  return Object.freeze({...v});
}
function driverDigest(){
  const hashes={};
  function add(name){
    if(Object.hasOwn(hashes,name))return;
    const text=fs.readFileSync(path.join(__dirname,name),'utf8').replace(/\r\n/g,'\n');
    hashes[name]=sha(text);
    if(name.endsWith('.py'))for(const m of text.matchAll(/^\s*(?:from|import)\s+([a-zA-Z_]\w*)/gm)){
      const local=m[1]+'.py';
      if(fs.existsSync(path.join(__dirname,local)))add(local);
    }
  }
  const fitted=fs.readdirSync(path.join(__dirname,'fitted')).filter(f=>f.endsWith('.py')).sort().map(f=>'fitted/'+f);
  ['jobs.py','internal_opt.py','../src/pyscf-options.js','../src/external.js','reuse.cjs',...fitted].forEach(add);
  return sha(canon(hashes));
}
async function probe(engine){
  const wsl=!!engine?.wsl;
  const command=wsl?path.join(process.env.SystemRoot,'System32','wsl.exe'):engine;
  check(typeof command==='string'&&path.isAbsolute(command),'A configured local PySCF installation is required.');
  const script='import json,platform,pyscf,numpy,scipy;print(json.dumps(dict(python=platform.python_version(),pyscf=pyscf.__version__,numpy=numpy.__version__,scipy=scipy.__version__)))';
  const args=[...(wsl?['--exec',engine.wsl]:[]),'-I','-X','utf8','-B','-c',script];
  try{
    const {stdout}=await promisify(execFile)(command,args,{shell:false,windowsHide:true,timeout:25000,maxBuffer:16384});
    return JSON.parse(stdout.trim().split('\n').at(-1));
  }catch{throw Error('Unable to verify Python, PySCF, NumPy and SciPy versions.')}
}
const calc=s=>PySCFOptions.calculation({...s,name:ANON,format:'aether.pyscf.v1'});
function cleanSpec(s){
  own(s,['name','id','engine','atoms','charge','multiplicity','method','basis','task','cores','memoryMB','scratchMB','autoRetry','pyscf']);
  check(s.engine==='pyscf','Only PySCF jobs can be reused.');
  const {format,...base}=calc(s);
  const {scratchMB=0,autoRetry=false}=s;
  check(Number.isSafeInteger(scratchMB)&&scratchMB>=0&&scratchMB<=1e9&&typeof autoRetry==='boolean');
  check(equal(base.atoms,s.atoms));
  return {...base,scratchMB,autoRetry};
}
function cleanResult(spec,r,v){
  check(r?.format==='aether.external.v1'&&r.reuse===undefined&&r.converged===true&&r.energyUnit==='Ha'&&r.task===spec.task&&
    r.charge===spec.charge&&r.multiplicity===spec.multiplicity&&r.calculation?.format==='aether.pyscf.v1',
    'A complete, converged PySCF result with its original settings is required.');
  const calculation=calc(spec);
  check(equal(calc(r.calculation),calculation),'PySCF settings do not match.');
  const x=External.readResult({...r,name:ANON,calculation});
  const {task,method:m,basis,pyscf:o}=spec;
  const dft=!PySCFOptions.correlated.includes(m)&&!['rhf','uhf','rohf','ghf'].includes(m);
  const imom=o.swapAlpha.length||o.swapBeta.length;
  const unrestricted=m==='uhf'||spec.multiplicity>1&&['mp2','scs-mp2','sos-mp2','ccsd','ccsd(t)','eom-ee'].includes(m)||dft&&(spec.multiplicity>1||o.spinSeed.length||imom);
  const label=m==='eom-ee'&&unrestricted?'EOM-EE-UCCSD (dMs=0)':(dft?(unrestricted?'UKS ':'RKS '):'')+(m==='custom-xc'?o.functional:m.toUpperCase());
  const xc=dft?(m==='custom-xc'?o.functional:m.toUpperCase()):m==='b2plyp'?'0.53*HF+0.47*B88,0.73*LYP':null;
  const rohf=m==='rohf'||PySCFOptions.casscf.includes(m)&&spec.multiplicity>1;
  const reference=m==='ghf'?'GHF':rohf?'ROHF':(unrestricted?'U':'R')+(xc?'KS':'HF');
  check((x.execution?.aether?.mode??'off')===(o.aetherSCF??'off'),'Aether SCF mode changed');
  check(x.execution?.aether?.state!=='review','Electronic solution requires review');
  check(!x.newtonFallback||o.autoNewton||o.adaptiveSCF);
  const parts=['PySCF '+v.pyscf,label+' / '+basis,task==='tddft'&&['rhf','uhf'].includes(m)?'TDHF':task.toUpperCase(),
    Object.keys(o.basisMap).length?'mixed':'',o.ecp!=='none'?o.ecp+'-ECP':'',o.x2c?'SFX2C-1e':'',o.sgx?'DF-J/SGX-K':'',o.ri?'DF':'',x.electronicSettings?.integrals==='fitted'?'fitted':'',
    o.frozen?'frozen='+o.frozen:'',o.solvent==='ddcosmo'?'ddCOSMO':'',o.newton||x.newtonFallback?'Newton':'',imom?'IMOM':'',o.soc?'SOC':''];
  check(x.method===parts.filter(Boolean).join(' · '),'PySCF version or method label does not match.');
  const es=x.electronicSettings;
  if(es)check(es.pyscfVersion===v.pyscf&&es.basis===basis&&es.xc===xc&&es.reference===reference&&
    (o.integrals==='fitted'?['fitted','conventional']:[o.sgx?'DF-J/SGX-K':o.ri?'DF':'conventional']).includes(es.integrals));
  const near=(a,b)=>Array.isArray(a)&&Array.isArray(b)&&a.length===b.length&&a.every((p,i)=>
    p.el===b[i].el&&['x','y','z'].every(k=>Math.abs(p[k]-b[i][k])<1e-6));
  if(task.startsWith('opt')){
    check(near(x.trajectory?.[0]?.atoms,spec.atoms)&&near(x.trajectory.at(-1).atoms,x.atoms),'Optimization trajectory does not match.');
  }else check(near(x.atoms,spec.atoms),'PySCF geometry does not match.');
  if(task.endsWith('freq'))check(x.frequencies?.length>0&&x.modes?.length===x.frequencies.length);
  if(task==='tda'||task==='tddft')check(x.excitations?.length>0&&x.excitations.length<=o.roots);
  if(x.scfEnergy!=null&&x.correlationEnergy!=null)check(Math.abs(x.energy-x.scfEnergy-x.correlationEnergy)<1e-7);
  return x;
}
const digestOf=(spec,versions)=>sha(canon({format:FORMAT,spec,versions}));
function pack(payload){
  const data=Buffer.from(canon({...payload,integrity:sha(canon(payload))}));
  check(data.length<=EXPANDED,'Result exceeds 8 MiB.');
  const buf=gzipSync(data,{level:9});
  check(buf.length<=MAX,'Compressed result exceeds 1 MiB.');
  return buf;
}
function unpack(buf){
  check(Buffer.isBuffer(buf)&&buf.length>0&&buf.length<=MAX);
  const text=new TextDecoder('utf-8',{fatal:true}).decode(gunzipSync(buf,{maxOutputLength:EXPANDED}));
  const packet=JSON.parse(text);
  own(packet,['format','digest','spec','result','versions','created','integrity']);
  const {integrity,...p}=packet;
  check(text===canon(packet)&&p.format===FORMAT&&hex(integrity)&&integrity===sha(canon(p)),'Invalid reuse checksum or encoding.');
  check(Number.isSafeInteger(p.created)&&p.created>=0&&p.created<8640000000000000);
  const versions=validateVersions(p.versions),spec=cleanSpec(p.spec);
  check(equal(p.spec,spec)&&p.digest===digestOf(spec,versions),'Calculation digest mismatch.');
  const result=cleanResult(spec,p.result,versions);
  check(equal(p.result,result),'Unsupported data in result.');
  return {...p,result,spec,versions};
}
function provenance(p,source){
  return {digest:p.digest,recordHash:sha(canon(p)),source,created:p.created,versions:p.versions};
}
function directory(dir){
  fs.mkdirSync(dir,{recursive:true,mode:0o700});
  const st=fs.lstatSync(dir);
  check(st.isDirectory()&&!st.isSymbolicLink(),'Invalid reuse directory.');
}
function read(file,max){
  const st=fs.lstatSync(file);
  check(st.isFile()&&!st.isSymbolicLink()&&st.size>0&&st.size<=max);
  const fd=fs.openSync(file,fs.constants.O_RDONLY|(fs.constants.O_NOFOLLOW||0));
  try{
    const s=fs.fstatSync(fd);
    check(s.isFile()&&s.size===st.size);
    const buf=Buffer.alloc(s.size);
    check(fs.readSync(fd,buf,0,buf.length,0)===buf.length);
    return buf;
  }finally{fs.closeSync(fd)}
}
function put(file,buf){
  const tmp=file+'.'+randomBytes(12).toString('hex')+'.tmp';
  fs.writeFileSync(tmp,buf,{flag:'wx',mode:0o600});
  try{fs.renameSync(tmp,file)}catch(e){try{fs.unlinkSync(tmp)}catch{}throw e}
}
function create({root,engine,library,probeVersions=probe}={}){
  root=path.resolve(root||path.join(os.homedir(),'.aether','reuse-v1'));
  const local=path.join(root,'local'),foreign=path.join(root,'imported');
  const keyFile=path.join(root,'authentication.key');
  if(library){library=path.resolve(library);check(!nested(library,root)&&!nested(root,library),'Choose separate cache and shared library directories.')}
  let runtime;
  async function identity(){
    runtime??=Promise.resolve().then(()=>probeVersions(engine)).then(values=>validateVersions({...values,driver:driverDigest()}));
    try{return await runtime}catch(e){runtime=null;throw e}
  }
  function key(createIfMissing=false){
    if(createIfMissing){
      directory(root);
      try{fs.writeFileSync(keyFile,randomBytes(32),{flag:'wx',mode:0o600})}catch(e){if(e.code!=='EEXIST')throw e}
    }
    const k=read(keyFile,32);check(k.length===32);return k;
  }
  const mac=(buf,init=false)=>createHmac('sha256',key(init)).update(buf).digest();
  const file=(dir,digest)=>{check(hex(digest));return path.join(dir,digest+'.aether-reuse')};
  async function save(s,r){
    if(s.pyscf?.autoRI||(s.pyscf?.device||'cpu')!=='cpu')return null;
    const spec=cleanSpec(s),versions=await identity(),result=cleanResult(spec,r,versions);
    const p={format:FORMAT,digest:digestOf(spec,versions),created:Date.now(),versions,spec,result};
    const buf=pack(p),signature=mac(buf,true);
    directory(local);put(file(local,p.digest),Buffer.concat([signature,buf]));
    return provenance(p,'local');
  }
  function find(dir,digest,source){
    const trusted=source==='local';
    const st=fs.lstatSync(dir);check(st.isDirectory()&&!st.isSymbolicLink());
    const raw=read(file(dir,digest),MAX+(trusted?32:0)),buf=trusted?raw.subarray(32):raw;
    if(trusted)check(raw.length>32&&timingSafeEqual(mac(buf),raw.subarray(0,32)),'Invalid local result authentication.');
    const p=unpack(buf);check(p.digest===digest);
    return {p,buf,provenance:provenance(p,source)};
  }
  async function lookup(s,{allowImported=false,recordHash}={}){
    if(s.pyscf?.autoRI||(s.pyscf?.device||'cpu')!=='cpu')return null;
    if(recordHash!==undefined&&!hex(recordHash))return null;
    const spec=cleanSpec(s),versions=await identity(),digest=digestOf(spec,versions);
    const dirs=[[local,'local']];
    if(allowImported===true){dirs.push([foreign,'imported']);if(library)dirs.push([library,'library'])}
    for(const [dir,source] of dirs){
      try{
        const {p,provenance}=find(dir,digest,source);
        check(equal(p.spec,spec)&&equal(p.versions,versions));
        if(recordHash!==undefined&&provenance.recordHash!==recordHash)continue;
        const name=s.name??ANON;
        const result=External.readResult({...p.result,name,calculation:{...p.result.calculation,name}});
        return {result,provenance};
      }catch{ /* Missing, stale, malformed or tampered entries are misses. */ }
    }
    return null;
  }
  async function exportRecord(s){
    const spec=cleanSpec(s),digest=digestOf(spec,await identity());
    let hit;
    try{hit=find(local,digest,'local')}catch{throw Error('No matching locally computed PySCF result is available.')}
    return {digest,recordHash:hit.provenance.recordHash,data:hit.buf.toString('base64')};
  }
  async function importRecord(data){
    check(typeof data==='string'&&data.length<=4*Math.ceil(MAX/3)&&/^[A-Za-z0-9+/]+={0,2}$/.test(data));
    const buf=Buffer.from(data,'base64');check(buf.toString('base64')===data);
    const p=unpack(buf);
    directory(root);directory(foreign);put(file(foreign,p.digest),pack(p));
    const {name,method,basis,task,atoms}=p.spec;
    return {...provenance(p,'imported'),spec:p.spec,summary:{name,method,basis,task,atoms:atoms.length,energy:p.result.energy}};
  }
  return Object.freeze({identity,lookup,save,export:exportRecord,import:importRecord});
}
// The catalogue never promotes an exchange record into a locally authenticated result.
function inspect(buf){
  const packet=unpack(buf);
  return {...packet,recordHash:provenance(packet,'library').recordHash};
}
module.exports={create,inspect};
