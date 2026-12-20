#!/usr/bin/env node
'use strict';
// Run only regenerated PWscf decks. User-uploaded text and arbitrary paths
// in a settings file never become command lines.
const fs=require('node:fs'),path=require('node:path'),{spawnSync}=require('node:child_process'),zlib=require('node:zlib');
require('../src/model.js');require('../src/qe.js');
const check=(ok,m)=>{if(!ok)throw Error(m)};
function run(argv){
  const [project,...args]=argv;
  const arg=key=>args.includes(key)?args[args.indexOf(key)+1]:null;
  const pw=arg('--pw'),pseudo=arg('--pseudo'),wsl=args.includes('--wsl');
  check(project&&pw&&pseudo,'Usage: node bridge/qe.cjs case.aether --pw /path/to/pw.x --pseudo /dir [--wsl] [--confirm] [--retry-scf]');
  check(wsl?process.platform==='win32'&&pw.startsWith('/')&&pw.endsWith('/pw.x'):path.isAbsolute(pw)&&fs.existsSync(pw)&&/^pw(?:\.x)?(?:\.exe)?$/i.test(path.basename(pw)),'Choose your installed pw.x by absolute path.');
  check(fs.statSync(project).size<=16777216,'Project is too large.');
  const buf=fs.readFileSync(project),input=JSON.parse(buf[0]===31?zlib.gunzipSync(buf,{maxOutputLength:16777216}):buf);
  check(input.format==='aether.bundle.v1'&&input.conditions?.qe,'Save the Quantum ESPRESSO setup as .aether first.');
  const m={...input.project,cell:input.cell},jobs=QE.plan(m,input.conditions.qe),files=[];
  for(const [el,f] of Object.entries(jobs[0].options.pseudo)){
    const file=path.join(pseudo,f);
    check(fs.lstatSync(file).isFile(),'UPF file required: '+f);
    const head=QE.header(fs.readFileSync(file).subarray(0,65536).toString(),f);
    check(head.el===el,'UPF element mismatch for '+el);
    files.push({...head,file});
  }
  check(new Set(files.map(h=>h.xc).filter(Boolean)).size<=1,'Inconsistent UPF exchange and correlation.');
  if(!args.includes('--confirm'))return {executed:false,jobs:jobs.map(j=>j.options),pseudo:files};
  const root=fs.mkdtempSync(path.resolve('aether-pw-')),points=[];
  const report={format:'aether.qe.v1',points};
  for(const [index,job] of jobs.entries()){
    const {k,ecut}=job.options;
    let parsed,err='',attempt=0;
    for(const text of [job.text,job.retry]){
      const cwd=path.join(root,'run-'+(index+1)+(attempt?'-retry':''));
      fs.mkdirSync(cwd);fs.mkdirSync(path.join(cwd,'pseudo'));fs.mkdirSync(path.join(cwd,'scratch'));
      for(const f of files)fs.copyFileSync(f.file,path.join(cwd,'pseudo',path.basename(f.file)));
      fs.writeFileSync(path.join(cwd,'case.pwi'),text);
      const [out,error]=['case.pwo','stderr.txt'].map(n=>fs.openSync(path.join(cwd,n),'wx'));
      let child;
      try{
        child=spawnSync(wsl?'wsl.exe':pw,[...(wsl?['--exec',pw]:[]),'-in','case.pwi'],{cwd,windowsHide:true,shell:false,stdio:['ignore',out,error],env:{...process.env,OMP_NUM_THREADS:'1'}});
      }finally{fs.closeSync(out);fs.closeSync(error)}
      const log=fs.readFileSync(path.join(cwd,'case.pwo'),'utf8');
      if(child.error)throw child.error;
      try{parsed=QE.parse(log);if(!child.status&&parsed.energy!=null&&parsed.converged)break}catch(e){err=e.message}
      parsed=null;
      if(attempt++||!args.includes('--retry-scf')||!/convergence NOT achieved/i.test(log)||/Error in routine/i.test(log))break;
    }
    if(!parsed)throw Error('Calculation failed at step '+(index+1)+' in '+root+'. '+err);
    const energy=parsed.energy,delta=index?Math.abs(energy-points[index-1].energy)*27211.386245981/m.atoms.length:null;
    points.push({cut:ecut,k,energy,delta,retried:attempt===1});
    fs.writeFileSync(path.join(root,'convergence.json'),JSON.stringify(report));
  }
  return {directory:root,...report};
}
if(require.main===module)try{console.log(JSON.stringify(run(process.argv.slice(2))))}catch(e){console.error(e.message);process.exitCode=1}
module.exports={run};
