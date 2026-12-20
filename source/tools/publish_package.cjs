#!/usr/bin/env node
'use strict';
// Author-side CLI only. No network until all local checks and explicit --publish.
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
const {spawnSync}=require('node:child_process');
require('../src/model.js');
require('../src/extensions.js');
require('../src/nitrogen-circuit.js');
require('../src/packages.js');

const usage='node tools/publish_package.cjs FOLDER [--init --original | --publish --owner USER --repo NAME]';
const check=(ok,message)=>{if(!ok)throw Error(message)};
const digest=bytes=>crypto.createHash('sha256').update(bytes).digest('hex');
const gitBlob=b=>crypto.createHash('sha1').update('blob '+b.length+'\0').update(b).digest('hex');
const commitId=s=>typeof s==='string'&&/^[0-9a-f]{40}$/.test(s);
const allowed=['aether.json','README.md','LICENSE','adapter.py','.gitattributes','check.py'];
const license='CC-BY-4.0';
function options([folder,...args]){
  check(folder&&!folder.startsWith('-')&&!/^[/\\]{2}/.test(folder),usage);
  const base={folder:path.resolve(folder)};
  if(!args.length)return {...base,mode:'dry-run'};
  if(args.length===2&&args.includes('--init')&&args.includes('--original'))return {...base,mode:'init'};
  check(args.length===5&&args[0]==='--publish'&&args[1]==='--owner'&&args[3]==='--repo',usage);
  const owner=args[2],repo=args[4];
  check(/^[a-z0-9](?:[a-z0-9-]{0,37}[a-z0-9])?$/i.test(owner)&&!owner.includes('--')&&
    /^[a-z0-9][a-z0-9._-]{0,99}$/i.test(repo)&&!repo.endsWith('.')&&!repo.includes('..')&&!/\.git$/i.test(repo),
    'Invalid GitHub user or repository name.');
  return {...base,mode:'publish',owner,repo};
}
function decode(bytes){
  try{return new TextDecoder('utf-8',{fatal:true,ignoreBOM:true}).decode(bytes)}
  catch{throw Error('Only UTF-8 text files are allowed.')}
}
function inspect(name,s){
  check(s.trim()&&!/[\x00-\x08\x0b\x0c\x0e-\x1f\x7f\u202a-\u202e\u2066-\u2069]/u.test(s),'Empty or unsafe text in '+name);
  // Conservative blockers, not a replacement for reviewing every byte.
  const secret=/(?:-----BEGIN [A-Z0-9 ]*PRIVATE KEY-----|gh[pousr]_[a-z0-9]{20,}|github_pat_[a-z0-9_]{18,}|(?:AKIA|ASIA)[A-Z0-9]{16}|(?:sk|rk)-[a-z0-9_-]{18,}|xox[baprs]-[a-z0-9-]{10,}|https?:\/\/[^/\s]+@|(?:password|passwd|token|client_secret|api[_-]?key|authorization)["']?\s*[:=]\s*["']?\S{4,}|bearer\s+[a-z0-9._-]{12,}|[?&](?:signature|sig|access_token)=|(?:\/Users\/|\/home\/|[a-z]:[\\/]+Users[\\/]+)[^/\s\\]+)/i;
  check(!secret.test(s),'Possible credential or private path in '+name+'. Stop and review locally.');
}
async function stage({folder,mode}){
  check(fs.lstatSync(folder).isDirectory(),'Use a real directory, not a symbolic link.');
  const names=fs.readdirSync(folder).sort();
  check(names.every(n=>allowed.includes(n)),'Unexpected entries. Use a dedicated folder containing only '+allowed.join(', ')+'.');
  check(names.includes('aether.json')&&names.includes('README.md'),'Provide aether.json and README.md.');
  const files={};
  for(const name of names){
    const file=path.join(folder,name),stat=fs.lstatSync(file);
    check(stat.isFile()&&stat.nlink===1&&stat.size>0&&stat.size<=Extensions.maxBytes,'Expected unlinked regular files up to 256 KiB each.');
    const bytes=fs.readFileSync(file);
    check(bytes.length===stat.size,'File changed while reading. Retry after review.');
    inspect(name,decode(bytes));files[name]=bytes;
  }
  let m;
  try{m=JSON.parse(decode(files['aether.json']).replace(/^\uFEFF/,''))}
  catch{throw Error('Invalid manifest JSON.')}
  const key=AetherPackages.validate(m);
  check(m.authors?.length&&m.packagers?.length,'Credit the original authors and the package creators separately.');
  // Scan decoded manifest values too, including Unicode escapes in JSON strings.
  inspect('aether.json',JSON.stringify(m));
  const placeholder=s=>/^(?:todo|tbd|unknown|n\/a|your name|your license|placeholder|未定|不明)$/i.test(s.trim());
  check(![...m.authors,...m.packagers].some(placeholder),'Replace placeholder credits with verified attribution.');
  check((['python','ase'].includes(m.kind))===!!files['adapter.py'],'Only Python and ASE packages require adapter.py.');
  if(files['.gitattributes']){
    const text=decode(files['.gitattributes']).trim().replaceAll('\r\n','\n');
    check(/^adapter\.py -text(?:\naether\.json text eol=lf)?$/.test(text)&&['python','ase'].includes(m.kind),'Unsupported .gitattributes. Use only adapter.py -text and optional aether.json text eol=lf.');
  }
  if(mode==='init'){
    check(!files.LICENSE&&(m.license===undefined||m.license===license),'Original-only init cannot replace an existing license.');
    m.license=license;
    files['aether.json']=Buffer.from(JSON.stringify(m,null,2)+'\n');
    files.LICENSE=Buffer.from([
      'Creative Commons Attribution 4.0 International ('+license+')','',
      m.name+' — '+key,
      'Original authors: '+m.authors.join(', '),
      'Packaged by: '+m.packagers.join(', '),'',
      'The original material in this package is licensed under Creative Commons Attribution 4.0 International.',
      'https://creativecommons.org/licenses/by/4.0/',
      'Legal code: https://creativecommons.org/licenses/by/4.0/legalcode','',
      'Credit the creators, link to the license and indicate changes. No endorsement is implied.',
      'This notice does not grant rights to third-party code, papers, datasets, models or dependencies.',''
    ].join('\n'));
  }
  check(m.license&&files.LICENSE,'Provide a verified license in the manifest and a LICENSE file.');
  if(mode==='publish')check(AetherPackages.licenseReview(m.license,decode(files.LICENSE)).status==='matched','Unverified or conflicting license. Review rights and add a matching SPDX-License-Identifier to LICENSE before automated publication.');
  check(!placeholder(m.license)&&!placeholder(decode(files.LICENSE))&&!placeholder(decode(files['README.md'])),
    'Replace placeholder license or README text.');
  for(const [name,b] of Object.entries(files)){
    check(b.length<=Extensions.maxBytes,'File too large after initialization.');
    inspect(name,decode(b));
  }
  const raw=await Extensions.read(files['aether.json'],{filename:'aether.json'});
  await AetherPackages.parse(raw,{adapter:files['adapter.py']});
  if(mode==='publish')check(m.category,'Choose one primary category before publication. Run node tools/check_package.cjs --categories.');
  if(mode==='init'){
    const dest=folder+'-cc-by-4.0';
    fs.mkdirSync(dest,{mode:0o700});
    for(const [name,b] of Object.entries(files))fs.writeFileSync(path.join(dest,name),b,{flag:'wx',mode:0o600});
  }
  return {files,summary:{key,category:m.category??null,tags:m.tags??[],
    ...(!m.category?{warning:'Legacy package. Set category before publishing. Run node tools/check_package.cjs --categories.'}:{}),
    license:m.license,authors:m.authors,packagers:m.packagers,
    sha256:Object.fromEntries(Object.entries(files).map(([name,b])=>[name,digest(b)]))}};
}
function github(){
  const executable=process.platform==='win32'?'gh.exe':'gh';
  const exe=(process.env.PATH||'').split(path.delimiter).filter(dir=>path.isAbsolute(dir)&&!/^[/\\]{2}/.test(dir))
    .map(dir=>path.join(dir,executable)).find(p=>fs.statSync(p,{throwIfNoEntry:false})?.isFile());
  check(exe,'Install and authenticate GitHub CLI for github.com first.');
  const env={...process.env,GH_HOST:'github.com',GH_PROMPT_DISABLED:'1',GH_NO_UPDATE_NOTIFIER:'1',NO_COLOR:'1'};
  delete env.GH_DEBUG;delete env.GH_REPO;
  return (method,endpoint,body)=>{
    const args=['api','--hostname','github.com','--method',method,endpoint];
    if(body)args.push('--input','-');
    const r=spawnSync(exe,args,{shell:false,windowsHide:true,env,cwd:path.dirname(exe),
      input:body?JSON.stringify(body):'',encoding:'utf8',timeout:45000,maxBuffer:2**21});
    check(!r.error&&r.status===0,'GitHub '+method+' failed. Check authentication, permissions and repository availability.');
    try{return JSON.parse(r.stdout)}catch{throw Error('Invalid GitHub response.')}
  };
}
function publish({owner,repo},{files,summary},api){
  const user=api('GET','user');
  check(user?.login?.toLowerCase()===owner.toLowerCase()&&user.type==='User'&&Number.isSafeInteger(user.id),
    'The owner must match the authenticated personal GitHub account.');
  const full=owner+'/'+repo,root='repos/'+full,url='https://github.com/'+full;
  const verify=(r,id,branch)=>check(r?.id===id&&Number.isSafeInteger(id)&&r.owner?.id===user.id&&
    r.full_name?.toLowerCase()===full.toLowerCase()&&r.private===false&&r.visibility==='public'&&
    r.default_branch===branch,
    'Public repository identity check failed.');
  // Only a successful CREATE supplies the repository ID. No existing-repo fallback.
  try{
    const created=api('POST','user/repos',{name:repo,private:false,auto_init:true});
    const branch=created.default_branch;
    verify(created,created.id,branch);
    check(typeof branch==='string'&&/^[A-Za-z0-9][A-Za-z0-9_.-]{0,99}$/.test(branch)&&!branch.includes('..'),
      'Unsupported GitHub default branch.');
    const ref='heads/'+branch;
    const first=api('GET',root+'/commits/'+branch);
    check(commitId(first.sha)&&first.parents?.length===0&&first.files?.length===1&&first.files[0].filename==='README.md',
      'Expected only the GitHub initial README commit. No package commit created.');
    const tree=Object.entries(files).map(([name,b])=>({path:name,type:'blob',mode:'100644',content:decode(b)}));
    verify(api('GET',root),created.id,branch);
    const snapshot=api('POST',root+'/git/trees',{tree});
    check(commitId(snapshot.sha),'Missing tree identifier.');
    const confirmTree=t=>check(t.sha===snapshot.sha&&!t.truncated&&t.tree?.length===tree.length&&
      tree.every(f=>t.tree.some(x=>x.path===f.path&&x.mode===f.mode&&x.type==='blob'&&x.sha===gitBlob(files[x.path]))),
      'GitHub tree differs from the reviewed files.');
    confirmTree(snapshot);
    const c=api('POST',root+'/git/commits',{message:'Publish '+summary.key,tree:snapshot.sha,parents:[first.sha]});
    check(commitId(c.sha)&&c.tree?.sha===snapshot.sha&&c.parents?.length===1&&c.parents[0].sha===first.sha,'Invalid commit response.');
    verify(api('GET',root),created.id,branch);
    check(api('GET',root+'/git/ref/'+ref).object?.sha===first.sha,'Default branch changed. Stopping.');
    api('PATCH',root+'/git/refs/'+ref,{sha:c.sha,force:false});
    verify(api('GET',root),created.id,branch);
    check(api('GET',root+'/git/ref/'+ref).object?.sha===c.sha,'Published commit not found on the default branch.');
    const saved=api('GET',root+'/git/commits/'+c.sha);
    check(saved.sha===c.sha&&saved.tree?.sha===snapshot.sha,'Read-back commit mismatch.');
    confirmTree(api('GET',root+'/git/trees/'+snapshot.sha));
    for(const [name,b] of Object.entries(files)){
      const remote=api('GET',root+'/contents/'+name+'?ref='+c.sha);
      check(remote.type==='file'&&remote.encoding==='base64'&&typeof remote.content==='string'&&
        Buffer.from(remote.content,'base64').equals(b),'Downloaded file mismatch for '+name);
    }
    return {repository:url,commit:c.sha,aetherURL:url+'/blob/'+c.sha+'/aether.json',verified:true};
  }catch(error){
    throw Error(error.message+' Publication not verified. Check '+url+' before any retry. No automatic cleanup or overwrite.');
  }
}
async function main(argv,api){
  const opts=options(argv),bundle=await stage(opts);
  const report={mode:opts.mode,...bundle.summary};
  if(opts.mode==='init')report.destination=opts.folder+'-cc-by-4.0';
  if(opts.mode==='publish')Object.assign(report,publish(opts,bundle,api||github()));
  else report.network=false;
  return report;
}
if(require.main===module)main(process.argv.slice(2)).then(result=>console.log(JSON.stringify(result,null,2))).catch(e=>{
  console.error(e.code?'Local package file error ('+e.code+'). Check files, permissions and destination.':e.message);
  process.exitCode=1;
});
module.exports={main};
