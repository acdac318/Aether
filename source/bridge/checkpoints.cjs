'use strict';
// Read only operator-owned files in numeric job directories. A job-specific
// signing key binds the engine, driver, input and ID, including on crash recovery.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const check=(ok,msg='Invalid or changed checkpoint.')=>{if(!ok)throw Error(msg)};
const sum=b=>crypto.createHash('sha256').update(b).digest('hex');
const mac=(key,b)=>crypto.createHmac('sha256',key).update(b).digest('hex');
const finite=n=>Number.isFinite(n)&&Math.abs(n)<=10000;
function file(filename,max=256*1024*1024){
  const st=fs.lstatSync(filename);
  check(st.isFile()&&st.nlink===1&&st.size>0&&st.size<=max);
  return st;
}
function digest(filename){
  file(filename,4*1024**3);
  return require('./orca-lab.cjs').checkpoint(filename,path.basename(filename)).digest;
}
const canon=o=>o&&typeof o==='object'?(Array.isArray(o)?o.map(canon):
  Object.fromEntries(Object.keys(o).sort().map(k=>[k,canon(o[k])]))):o;
const same=(a,b)=>JSON.stringify(canon(a))===JSON.stringify(canon(b));
function compatible(source,target,project=false){
  const base=s=>{
    const family=['rhf','mp2','ccsd','ccsd(t)','eom-ee','eom-ip','eom-ea','rpa'].includes(s.method)&&s.multiplicity===1?'rhf':s.method;
    return {engine:s.engine,method:family,charge:s.charge,multiplicity:s.multiplicity,
      basis:project?null:s.basis,pyscf:s.pyscf};
  };
  check(target.engine==='pyscf'&&same(base(source),base(target))&&
    same(source.atoms.map(a=>a.el),target.atoms.map(a=>a.el)), 'Different reference, spin, atom order or SCF options.');
  if(!project)check(same(source.atoms,target.atoms),'Require identical input geometry, or explicitly request projection.');
  else check(source.pyscf.ecp==='none'&&!source.pyscf.x2c&&['rhf','uhf'].includes(source.method),
    'Projection supports all-electron RHF/UHF references only.');
}
function create({root,engines,mode=process.env.AETHER_WAVE_ASSETS||'scf'}){
  check(['scf','all','off'].includes(mode),'AETHER_WAVE_ASSETS must be off, scf or all.');
  let secret;
  const keyfile=path.join(root,'.aether-wave-key');
  function key(j){
    if(!secret){
      if(!fs.existsSync(keyfile))fs.writeFileSync(keyfile,crypto.randomBytes(32),{flag:'wx',mode:0o600});
      check(file(keyfile,32).size===32);
      secret=fs.readFileSync(keyfile);
    }
    const engine=engines[j.spec.engine],st=fs.statSync(engine);
    const driver=j.spec.engine==='pyscf'?['jobs.py','wave_asset.py',...fs.readdirSync(path.join(__dirname,'fitted')).filter(f=>f.endsWith('.py')).sort().map(f=>'fitted/'+f)].map(f=>sum(fs.readFileSync(path.join(__dirname,f)))):[];
    return Buffer.from(mac(secret,JSON.stringify(canon([j.id,j.spec,engine,st.size,st.mtimeMs,driver]))),'hex');
  }
  const folder=j=>path.join(root,String(j.id));
  function nativePath(j,name){
    check(typeof name==='string'&&/^aether-(orca|gaussian)-[A-Za-z0-9]{6}$/.test(name)&&name.startsWith('aether-'+j.spec.engine+'-'));
    const dir=path.join(folder(j),name);
    check(fs.lstatSync(dir).isDirectory());
    return path.join(dir,j.spec.engine==='orca'?'job.gbw':'job.chk');
  }
  function recordNative(j){
    if(!j.log||j.status!=='done'||!['orca','gaussian'].includes(j.spec.engine))return;
    const name=path.basename(path.dirname(j.log)),f=nativePath(j,name);
    const bytes=file(f,4*1024**3).size;
    const body=JSON.stringify({kind:j.spec.engine==='orca'?'gbw':'chk',sha256:digest(f),bytes,name});
    fs.writeFileSync(path.join(folder(j),'wave-index.json'),JSON.stringify({body,signature:mac(key(j),body)}),{flag:'wx',mode:0o600});
  }
  function get(j,verify=false){
    check(j&&Number.isSafeInteger(j.id)&&j.id>0&&!['queued','running','stopping'].includes(j.status));
    check(fs.lstatSync(folder(j)).isDirectory());
    const index=path.join(folder(j),'wave-index.json');
    file(index,512*1024);
    const {body,signature}=JSON.parse(fs.readFileSync(index,'utf8'));
    check(typeof body==='string'&&mac(key(j),body)===signature,'Checkpoint signature or engine version changed.');
    const {name,kind,sha256,bytes,step,energy,arrays,nao,atoms}=JSON.parse(body);
    const wave=j.spec.engine==='pyscf';
    const src=wave?path.join(folder(j),'wave.h5'):nativePath(j,name);
    check(file(src,wave?256*1024**2:4*1024**3).size===bytes&&/^[a-f0-9]{64}$/.test(sha256));
    check(kind===({pyscf:'hdf5',gaussian:'chk',orca:'gbw'})[j.spec.engine]);
    if(verify)check(digest(src)===sha256);
    if(wave)check(atoms.length===j.spec.atoms.length&&atoms.every((a,i)=>a.el===j.spec.atoms[i].el&&[a.x,a.y,a.z].every(finite)));
    return {src,atoms,info:{kind,sha256,bytes,step,energy,arrays,nao}};
  }
  function detect(j,completed=false){
    delete j.checkpoint;
    try{
      if(completed)recordNative(j);
      const v=get(j);
      j.checkpoint=v.info;
      if(v.info.kind==='gbw')j.gbw={source:v.src,digest:v.info.sha256};
    }catch{}
  }
  function prepare(j){
    const s=j.spec;
    if(s.engine!=='pyscf'||mode==='off'||engines.pyscf?.wsl||j.policy==='private')return;
    const p=s.pyscf;
    if(!p||['rohf','ghf'].includes(s.method)||p.sgx||p.spinSeed?.length||p.swapAlpha?.length||p.swapBeta?.length)return;
    j.assets={mode,key:key(j).toString('hex')};
  }
  function copy(record,destination){
    file(record.src,4*1024**3);
    fs.copyFileSync(record.src,destination,fs.constants.COPYFILE_EXCL);
    check(digest(destination)===record.info.sha256,'Checkpoint changed before execution.');
  }
  function attach(j){
    if(!j.sourceAsset)return;
    const r=j.sourceAsset;
    if(r.info.kind==='hdf5'){
      check(j.assets,'HDF5 restart is disabled for this job.');
      copy(r,path.join(j.dir,'previous.h5'));
      Object.assign(j.assets,{sha256:r.info.sha256,project:!!j.project});
    }else if(r.info.kind==='gbw'&&j.spec.orcaLab)j.sourceGbw={source:r.src,digest:r.info.sha256};
  }
  function template(j,input){
    if(j.spec.engine==='gaussian'){
      if(j.sourceAsset)input=input.replace(/^#.*$/m,line=>line+' Guess=Read');
      return (j.sourceAsset?'%OldChk=previous.chk\n':'')+'%Chk=job.chk\n'+input;
    }
    return j.sourceAsset?'! MORead\n%moinp "previous.gbw"\n'+input:input;
  }
  return {mode,get,detect,prepare,attach,template,copy,compatible};
}
module.exports={create,compatible};
