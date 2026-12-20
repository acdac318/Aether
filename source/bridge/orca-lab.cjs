'use strict';
// The job server owns the executable, process group, cancellation and fresh job directory.
const fs=require('node:fs');
const path=require('node:path');
const native=require('./native.cjs');
require('../src/formats.js');
require('../src/orca-lab.js');
const {OrcaLab,Formats}=globalThis;
const versions=new Map();
function version(exe,fresh=false){
  // Only the trusted executable selected by the local operator may be probed.
  if(typeof exe!=='string'||!path.isAbsolute(exe)||/^[/\\]{2}/.test(exe))return null;
  let cwd;
  try{
    const st=fs.statSync(exe);
    if(!st.isFile())return null;
    const stamp=[st.size,st.mtimeMs,st.ino].join('|'),hit=versions.get(exe);
    if(!fresh&&hit?.stamp===stamp)return hit.version;
    cwd=fs.mkdtempSync(path.join(require('node:os').tmpdir(),'aether-orca-version-'));
    // Versions before 7 may treat -v as a missing input file. Use a fresh
    // empty directory so there can never be a deck named "-v" to execute.
    const probe=require('node:child_process').spawnSync(exe,['-v'],{
      cwd,encoding:'utf8',windowsHide:true,timeout:6000,maxBuffer:512*1024,shell:false,stdio:['ignore','pipe','pipe']});
    const value=!probe.error&&/^\s*Program Version\s+(\d+\.\d+(?:\.\d+)?)\b/im.exec(probe.stdout||'')?.[1]||null;
    versions.set(exe,{stamp,version:value});return value;
  }catch{return null}
  finally{if(cwd)try{fs.rmdirSync(cwd)}catch{}}
}
function compatible(spec,exe,fresh=false){
  if(!OrcaLab.requires7(spec))return;
  const v=version(exe,fresh);
  if(!v||!v.startsWith('7.'))throw Error('ORCA 7.x is required by the selected options. Detected '+(v||'unknown')+'. Input export only.');
}
function validate(spec,engines,machine){
  if(!Object.hasOwn(engines,'orca')||!engines.orca)throw Error('ORCA was not enabled at startup.');
  const clean=OrcaLab.validate(spec);
  compatible(clean,engines.orca);
  if(!Number.isInteger(machine.cores)||clean.cores>machine.cores)throw Error('Check available CPU cores.');
  if(!Number.isFinite(machine.memoryMB)||clean.memoryMB>Math.floor(machine.memoryMB*.75))
    throw Error('Total ORCA memory must be within 75% of available RAM.');
  return clean;
}
function result(spec,log){
  const s=OrcaLab.validate(spec),r=Formats.parse(log,'job.out');
  if(r.format!=='orca-output'||!r.terminated||!r.converged||!Number.isFinite(r.energy)||
     /(?:CCSD|MDCI|AMPLITUDES|COUPLED[- ]CLUSTER)\s+(?:ITERATIONS\s+)?(?:HAVE\s+|DID\s+)?NOT\s+CONVERGE/i.test(log))
    throw Error('A converged ORCA total energy could not be verified. Check job.out.');
  if(s.charge!==r.charge||s.multiplicity!==r.multiplicity||r.atoms.length!==s.atoms.length||
     r.atoms.some((a,i)=>a.el!==s.atoms[i].el))throw Error('ORCA output does not match the requested molecule.');
  if(!s.task.startsWith('opt')){
    const distance=(a,b)=>Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);
    for(let i=0;i<r.atoms.length;i++)for(let j=0;j<i;j++)
      if(Math.abs(distance(r.atoms[i],r.atoms[j])-distance(s.atoms[i],s.atoms[j]))>1e-5)
        throw Error('Unexpected change of geometry in the ORCA output.');
  }
  if(s.task.endsWith('freq')&&!r.frequencies.length)throw Error('Requested frequencies missing from job.out.');
  const o=s.orcaLab,labels=OrcaLab.choices;
  if(OrcaLab.requires7(s)){
    if(!r.programVersion?.startsWith('7.'))throw Error('ORCA 7.x program version missing from output.');
    const words=new Set((r.route||'').toLowerCase().split(/\s+/));
    for(const kw of [s.method,o.pno,o.solver,o.cosx26?'cosx26':null,o.largeOpt?'l-opt':null,o.fit,o.jfit,o.cfit])
      if(kw&&!words.has(kw))throw Error('ORCA 7.x input echo is missing '+kw+'.');
    if(/(?:unknown|unrecogni[sz]ed|ignored|not supported)\s+(?:input |simple )?(?:keyword|option)/i.test(log))
      throw Error('Check ignored keywords in ORCA output.');
  }
  const level=[labels.method[s.method],s.basis==='none'?'':labels.basis[s.basis],o.basisMap?'NewGTO':'',labels.fit[o.fit],o.cosx26?'COSX26':'',labels.pno[o.pno],labels.solver[o.solver],labels.dispersion[o.dispersion],s.task.toUpperCase(),labels.property[o.property],o.tda?'TDA':'',o.property==='td-opt'?'root '+(o.iRoot||1):''].filter(Boolean);
  const marker={nmr:/CHEMICAL SHIELDING SUMMARY/i,'nmr-j':/SUMMARY OF ISOTROPIC COUPLING CONSTANTS/i,hirshfeld:/HIRSHFELD ANALYSIS/i,chelpg:/^\s*CHELPG Charges\s*$/im,raman:/^\s*RAMAN SPECTRUM\s*$/im,'uv-vis':/ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC/i,epr:/g\(tot\).*iso=/i,'td-opt':/OPTIMIZATION HAS CONVERGED/i};
  marker['td-freq']=/(?:CIS|TD-?DFT|TDA)\b[^\n]{0,66}EXCITED STATES/i;
  if(o.property&&!marker[o.property].test(log))throw Error('Missing requested property table in job.out.');
  if(s.task.startsWith('opt')&&!/OPTIMIZATION HAS CONVERGED/i.test(log))throw Error('Geometry convergence could not be verified.');
  if(o.property==='uv-vis'){
    // ORCA may print energy of root 1 as FINAL SINGLE POINT ENERGY.
    const ref=[...log.matchAll(/^\s*Total Energy\s+:\s*([-\d.]+)\s+Eh/gmi)].at(-1);
    if(!ref||!Number.isFinite(+ref[1]))throw Error('Ground reference energy was not printed.');
    r.energy=+ref[1];r.trajectory=[];
  }
  const ecpElectrons=s.method==='surff'?0:OrcaLab.ecpElectrons(s.atoms);
  return {format:'aether.external.v1',name:s.name,atoms:r.atoms,charge:s.charge,multiplicity:s.multiplicity,
    task:s.task,...(r.frequencies.length?{frequencies:r.frequencies}:{}),
    orcaEvidence:{version:r.programVersion??null,requested:OrcaLab.route(s),echoed:r.route||null,
      basisMap:o.basisMap||{},response:['uv-vis','td-opt','td-freq'].includes(o.property)?(o.tda?'TDA':'full'):null,
      nRoots:o.nRoots??(['uv-vis','td-opt','td-freq'].includes(o.property)?5:null),iRoot:['td-opt','td-freq'].includes(o.property)?(o.iRoot||1):null},
    ...(o.property==='uv-vis'&&r.excitations?{excitations:r.excitations}:{}),
    ...(s.task.startsWith('opt')?{optimizationConverged:true}:{}),
    propertyOrigins:{energy:labels.method[s.method],frequencies:labels.method[s.method]},
    method:'ORCA · '+level.join(' · '),energy:r.energy,energyUnit:'Ha',converged:true,
    energies:r.trajectory.map(frame=>frame.energy).filter(Number.isFinite),
    ...(ecpElectrons?{ecp:'def2',ecpElectrons}:{})};
}
const crypto=require('node:crypto');
function checkpoint(log,name='job.gbw'){
  const source=path.join(path.dirname(log),name);
  if(!fs.existsSync(source))return null;
  const st=fs.lstatSync(source);
  if(!st.isFile()||st.isSymbolicLink()||st.size<=0)return null;
  const hash=crypto.createHash('sha256'),chunk=Buffer.alloc(1024*1024),fd=fs.openSync(source,'r');
  try{let n;while((n=fs.readSync(fd,chunk,0,chunk.length,null)))hash.update(chunk.subarray(0,n))}
  finally{fs.closeSync(fd)}
  return {source,digest:hash.digest('hex')};
}
async function output(file){
  if(fs.statSync(file).size<=32*1024*1024)return fs.readFileSync(file,'utf8');
  // Retain chemistry and termination records from every part of the logfile.
  const read=fs.createReadStream(file,{encoding:'utf8'});
  const lines=require('node:readline').createInterface({input:read,crlfDelay:Infinity});
  let bytes=0,run=0;
  const out=['[Aether extracted records. Full ORCA log remains in the job directory.]'];
  try{
    for await(const line of lines){
      if(line.length>1024*1024)throw Error('Oversize line in ORCA output.');
      if(/^(?:\s*CARTESIAN COORDINATES|\s*VIBRATIONAL FREQUENCIES|\s*(?:CHELPG|MULLIKEN|HIRSHFELD|LOEWDIN)|\s*(?:IR|RAMAN|ABSORPTION) SPECTRUM|\s*CHEMICAL SHIELDING SUMMARY)/i.test(line))run=3;
      const take=run>0||/^\s*(?:\*+\s*O\s+R\s+C\s+A|JOB NUMBER|Total Charge|Total Energy\s+:|Multiplicity|Number of atoms|g\(tot\)|SUMMARY OF ISOTROPIC COUPLING|FINAL SINGLE POINT ENERGY|\|\s*\d+>|\*\*\*)|\b(?:SCF|ERROR|CONVERG\w*|FAILED|TERMINATED|ABORT\w*|NOT CONVERGED|TIMINGS)\b/i.test(line);
      if(run>0&&line.trim()==='')run--;
      if(take||/^\s*Program Version\s+|EXCITED STATES|ignored keyword|unknown keyword/i.test(line)){
        bytes+=line.length+1;
        if(bytes>24*1024*1024)throw Error('Extracted ORCA records exceed 24 MiB. Inspect the full log locally.');
        out.push(line);
      }
    }
  }finally{read.destroy()}
  return out.join('\n');
}
async function run(job,exe,localLaunch){
  if(typeof localLaunch!=='function'||job.recovered)throw Error('Only manual validated ORCA runs are supported.');
  const file=path.join(job.dir,'input.inp');
  // Validate again at the actual process boundary, including manual retries.
  let text=OrcaLab.write(job.spec);
  compatible(job.spec,exe,true);
  if(job.sourceGbw)text='! MORead\n%moinp "previous.gbw"\n'+text;
  fs.writeFileSync(file,text,{flag:'wx',mode:0o600});
  await native.run(['orca',file,'--confirm','--exe',exe],{launch:(cmd,args,options)=>{
    job.log=path.join(options.cwd,'job.out');
    if(job.sourceGbw){
      const record=job.sourceGbw,st=fs.lstatSync(record.source);
      if(!st.isFile()||st.isSymbolicLink())throw Error('Invalid GBW checkpoint.');
      const dest=path.join(options.cwd,'previous.gbw');
      fs.copyFileSync(record.source,dest,fs.constants.COPYFILE_EXCL);
      if(checkpoint(job.log,'previous.gbw')?.digest!==record.digest)throw Error('GBW checkpoint changed. Recompute the source job.');
    }
    job.err=path.join(options.cwd,'stderr.txt');
    return localLaunch(job,cmd,args,options);
  }});
  return result(job.spec,await output(job.log));
}
module.exports={validate,run,result,output,checkpoint,version};
