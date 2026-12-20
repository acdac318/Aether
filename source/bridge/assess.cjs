#!/usr/bin/env node
'use strict';
// Local read-only inspection. No solver, shell, job or network dependency.
const fs=require('node:fs');
const path=require('node:path');
for(const name of ['formats','pyscf-options','migrate'])require('../src/'+name+'.js');
const usage='Usage: node bridge/assess.cjs <directory> [--recursive] [--json | --csv]';
const MiB=1024**2;
const clean=s=>String(s??'').replace(/[\u0000-\u001f\u007f-\u009f\u2028\u2029\u202a-\u202e\u2066-\u2069]/g,' ');
const compare=(a,b)=>a<b?-1:a>b?1:0;
const increment=(counts,key)=>counts[key]=(counts[key]||0)+1;
const keyOf=name=>{
  const stem=name.slice(0,name.lastIndexOf('.'));
  return process.platform==='win32'?stem.toLowerCase():stem;
};
function checkedPath(root){
  if(typeof root!=='string'||!root||root.includes('\0'))throw Error(usage);
  const absolute=path.resolve(root),prefix=path.parse(absolute).root;
  if(process.platform==='win32'&&(!/^[A-Za-z]:[\\/]/.test(absolute)||absolute.slice(2).includes(':')))
    throw Error('Choose a local directory on a drive.');
  let here=prefix;
  for(const name of absolute.slice(prefix.length).split(path.sep).filter(Boolean)){
    here=path.join(here,name);
    if(fs.lstatSync(here).isSymbolicLink())throw Error('Choose a directory without symbolic links or junctions.');
  }
  if(!fs.lstatSync(absolute).isDirectory())throw Error(usage);
  return absolute;
}

function assess(directory,{recursive=false}={}){
  const root=checkedPath(directory);
  const files=[],skipped=[],issues=[];
  let entries=0,bytes=0;
  const relative=file=>clean(path.relative(root,file).split(path.sep).join('/'));
  const summary={total:0,mapped:0,review:0,blocked:0,unreadable:0};
  const capabilities={features:{mapped:0,review:0,blocked:0},methods:Object.create(null),
    bases:Object.create(null),tasks:Object.create(null),blockers:Object.create(null),logs:Object.create(null)};
  function read(file,limit){
    const pre=fs.lstatSync(file);
    if(!pre.isFile()||pre.isSymbolicLink())throw Error('Only regular files are supported.');
    if(pre.size>limit)throw Error('File exceeds '+(limit/MiB)+' MiB. Check a smaller copy.');
    if(bytes+pre.size>512*MiB)throw Error('Read budget exceeded. Assess a smaller directory.');
    const fd=fs.openSync(file,fs.constants.O_RDONLY|(fs.constants.O_NOFOLLOW||0)|(fs.constants.O_NONBLOCK||0));
    try{
      const info=fs.fstatSync(fd);
      if(!info.isFile()||info.dev!==pre.dev||info.ino!==pre.ino||info.size!==pre.size)
        throw Error('File changed during assessment. Retry on a stable copy.');
      const buffer=Buffer.alloc(info.size);
      let offset=0;
      while(offset<buffer.length){
        const n=fs.readSync(fd,buffer,offset,buffer.length-offset,null);
        if(!n)throw Error('File was truncated. Retry on a stable copy.');
        offset+=n;bytes+=n;
      }
      if(fs.fstatSync(fd).mtimeMs!==info.mtimeMs)throw Error('File changed during assessment. Retry on a stable copy.');
      let text;
      try{text=new TextDecoder('utf-8',{fatal:true}).decode(buffer)}
      catch(e){
        // A Windows ORCA log can contain a locale-encoded working directory.
        // Ignore encoding issues only in that banner, never in the input echo.
        if(limit===MiB)throw e;
        text=buffer.toString('utf8').replace(/^[ \t]*\*[ \t]*Working dir\.[ \t]*:[^\r\n]*/gmi,'');
        if(text.includes('\ufffd'))throw e;
      }
      if(text.includes('\0'))throw Error('Expected UTF-8 text. Convert binary or UTF-16 files first.');
      let lines=1;
      for(const c of buffer)if((c===10||c===13)&&++lines>500000)throw Error('Too many line breaks. Inspect a smaller log.');
      return text;
    }finally{fs.closeSync(fd)}
  }
  const problem=e=>e.code==='ERR_ENCODING_INVALID_ENCODED_DATA'?'Convert the file to UTF-8 text.':
    e.code?'Could not read the file ('+e.code+'). Check permissions and file type.':clean(e.message).slice(0,512);
  function reference(mapping,logs){
    if(!logs.length)return {status:'missing'};
    if(logs.length>1)return {status:'ambiguous',files:logs.map(relative),warnings:['Keep one same-stem .out or .log for comparison.']};
    const file=relative(logs[0]);
    if(!mapping?.spec)return {file,status:'unchecked',warnings:['Resolve the input issues before comparing.']};
    try{
      const r=Migration.compare(mapping,read(logs[0],32*MiB));
      return {file,status:r.compatible?'matched':'mismatch',energyHa:r.compatible?r.energy:null,
        maxDistanceChangeAngstrom:r.maxDistanceChange,warnings:r.warnings.map(clean)};
    }catch(e){return {file,status:'unreadable',warnings:[problem(e)]}}
  }
  function inspect(file,logs){
    if(files.length>=4096)throw Error('More than 4096 inputs. Assess smaller directories.');
    const row={file:relative(file),route:'',mapped:[],reviews:[],blockers:[]};
    let mapping;
    try{
      const text=read(file,MiB);
      row.route=clean(text.split(/\r\n?|\n/).map(x=>x.split('#',1)[0].trim()).filter(x=>x.startsWith('!')).join(' ')).slice(0,4096);
      mapping=Migration.map(text,path.basename(file));
      const {source,spec,features}=mapping;
      Object.assign(row,{route:clean(source.route),atoms:source.atoms,charge:source.charge,multiplicity:source.multiplicity});
      for(const f of features){
        increment(capabilities.features,f.status);
        const info={source:clean(f.source),target:clean(f.target)};
        if(f.note)info.action=clean(f.note);
        if(f.status==='mapped')row.mapped.push(info);
        else if(f.status==='review')row.reviews.push(info);
        else row.blockers.push(info);
      }
      row.status=mapping.blocked?'blocked':row.reviews.length?'review':'mapped';
      if(spec){
        row.target={method:spec.method,basis:spec.basis,task:spec.task};
        increment(capabilities.methods,spec.method);
        increment(capabilities.bases,spec.basis);
        increment(capabilities.tasks,spec.task);
      }
    }catch(e){
      row.status='unreadable';
      row.blockers.push({source:'Input',action:problem(e)+' Check the route and include Cartesian * xyz coordinates directly.'});
    }
    for(const source of new Set(row.blockers.map(b=>b.source)))increment(capabilities.blockers,source);
    row.reference=reference(mapping,logs);
    increment(capabilities.logs,row.reference.status);
    summary.total++;
    summary[row.status]++;
    files.push(row);
  }
  function walk(dir,depth){
    if(depth>64)throw Error('Directory nesting exceeds 64 levels.');
    const names=[];
    try{
      const info=fs.lstatSync(dir);
      if(!info.isDirectory()||info.isSymbolicLink()){skipped.push(relative(dir));return}
      const handle=fs.opendirSync(dir);
      try{
        let item;
        while((item=handle.readSync())){
          if(++entries>50000)throw Error('More than 50000 entries. Assess smaller directories.');
          names.push(item.name);
        }
      }finally{handle.closeSync()}
    }catch(e){
      if(!e.code||depth===0)throw e;
      issues.push({file:relative(dir),message:problem(e)});return;
    }
    const inputs=[],logs=new Map(),folders=[];
    for(const name of names.sort(compare)){
      const file=path.join(dir,name);
      let info;
      try{info=fs.lstatSync(file)}
      catch(e){issues.push({file:relative(file),message:problem(e)});continue}
      if(info.isSymbolicLink()){skipped.push(relative(file));continue}
      if(info.isDirectory()){if(recursive)folders.push(file);continue}
      if(!info.isFile()){skipped.push(relative(file));continue}
      if(/\.inp$/i.test(name))inputs.push(file);
      if(/\.(out|log)$/i.test(name)){
        const key=keyOf(name);
        if(!logs.has(key))logs.set(key,[]);
        logs.get(key).push(file);
      }
    }
    for(const file of inputs)inspect(file,logs.get(keyOf(path.basename(file)))||[]);
    for(const folder of folders)walk(folder,depth+1);
  }
  walk(root,0);
  return {format:'aether.assessment.v1',recursive,summary,capabilities,files,skipped,issues};
}

function csvCell(value){
  if(typeof value==='number'&&Number.isFinite(value))return String(value);
  let s=clean(value);
  // Quote delimiters, and defuse text that spreadsheet software might evaluate.
  if(/^[\p{White_Space}\p{Cf}]*[=+\-@]/u.test(s.normalize('NFKC')))s="'"+s;
  return '"'+s.replaceAll('"','""')+'"';
}
function csv(report){
  const headings=['file','status','route','atoms','charge','multiplicity','method','basis','task',
    'mapped','review','blockers','log','logStatus','referenceHa','logNotes'];
  const list=rows=>rows.map(f=>f.source+(f.target&&f.target!=='—'?' → '+f.target:'')+
    (f.action?' · '+f.action:'')).join(' | ');
  const lines=report.files.map(r=>[r.file,r.status,r.route,r.atoms,r.charge,r.multiplicity,
    r.target?.method,r.target?.basis,r.target?.task,list(r.mapped),list(r.reviews),list(r.blockers),
    r.reference.file||r.reference.files?.join(' | '),r.reference.status,r.reference.energyHa,
    r.reference.warnings?.join(' | ')]);
  for(const i of report.issues)lines.push([i.file,'scan-error','','','','','','','','','',i.message,'','','','']);
  return [headings,...lines].map(row=>row.map(csvCell).join(',')).join('\r\n')+'\r\n';
}
function main(argv){
  if(argv.length===1&&argv[0]==='--help')return process.stdout.write(usage+'\n');
  const args=argv.filter(x=>!x.startsWith('--')),flags=argv.filter(x=>x.startsWith('--'));
  if(args.length!==1||flags.some(k=>!['--recursive','--json','--csv'].includes(k))||
     flags.includes('--csv')&&flags.includes('--json'))throw Error(usage);
  const result=assess(args[0],{recursive:flags.includes('--recursive')});
  process.stdout.write(flags.includes('--csv')?csv(result):JSON.stringify(result,null,2)+'\n');
}
if(require.main===module){
  try{main(process.argv.slice(2))}
  catch(e){console.error(e.code?'Cannot assess directory ('+e.code+'). Check the local path and permissions.':clean(e.message));process.exitCode=1}
}
module.exports={assess,csv};
