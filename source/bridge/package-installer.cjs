'use strict';
// Only local Research can request a native approval window. No HTTP argument
// can grant consent, set a path, inject arguments or change the local policy.
const fs=require('node:fs'),os=require('node:os'),path=require('node:path');
const {execFile}=require('node:child_process');
let pending=false;
function choices(){
  if(process.env.AETHER_PACKAGE_PYTHON)return [process.env.AETHER_PACKAGE_PYTHON];
  const list=[];
  const win=process.platform==='win32';
  if(win){
    const directory=path.join(os.homedir(),'AppData','Local','Python');
    try{
      for(const version of fs.readdirSync(directory).sort().reverse()){
        if(/^pythoncore-3\.\d+(?:-arm64)?$/i.test(version))list.push(path.join(directory,version,'python.exe'));
      }
    }catch{}
  }
  if(process.env.AETHER_PYSCF)list.push(process.env.AETHER_PYSCF);
  for(const dir of (process.env.PATH||'').split(path.delimiter)){
    if(!path.isAbsolute(dir)||/\\WindowsApps(?:\\|$)/i.test(dir))continue;
    for(const exe of win?['python.exe']:['python3','python'])list.push(path.join(dir,exe));
  }
  return [...new Set(list)];
}
function launch(exe,args,env,timeout){
  return new Promise((resolve,reject)=>{
    execFile(exe,['-I','-B','-X','utf8',...args],{cwd:path.resolve(__dirname,'..'),env,encoding:'utf8',
      timeout,shell:false,windowsHide:true,maxBuffer:128*1024},(error,out,err)=>{
      if(error){
        let reason;
        try{reason=JSON.parse(err).error}catch{}
        reject(Error(reason||'Local package installer unavailable. Set AETHER_PACKAGE_PYTHON to a Python installation with pip, venv and Tk.'));
      }else resolve(out);
    });
  });
}
async function review(message){
  if(!message||Object.keys(message).sort().join()!=='action,digest,language,url'||message.action!=='package-review'||
      !['ja','en'].includes(message.language)||typeof message.url!=='string'||message.url.length>2048||
      !/^https:\/\/(?:github\.com|raw\.githubusercontent\.com)\/[a-zA-Z0-9._/@+-]+$/.test(message.url)||
      typeof message.digest!=='string'||!/^[a-f0-9]{64}$/.test(message.digest))
    throw Error('Supply a public GitHub package URL and a reviewed manifest digest.');
  if(pending)throw Error('Finish the active package review first.');
  const env={AETHER_PACKAGES:process.env.AETHER_PACKAGES||require('./packages.cjs').defaultRegistry()};
  for(const name of ['SystemRoot','HOME','USERPROFILE','TEMP','TMP','TMPDIR','LOCALAPPDATA','APPDATA',
    'PATH','LC_ALL','LANG','DISPLAY','WAYLAND_DISPLAY','XAUTHORITY','XDG_RUNTIME_DIR'])
    if(process.env[name])env[name]=process.env[name];
  pending=true;
  try{
    let python;
    for(const exe of choices()){
      if(!path.isAbsolute(exe)||/^[/\\]{2}/.test(exe)||!/^python(?:3(?:\.\d+)?)?(?:\.exe)?$/i.test(path.basename(exe))||
         !fs.statSync(exe,{throwIfNoEntry:false})?.isFile())continue;
      try{
        await launch(exe,['-c','import sys, venv, ensurepip, pip, tkinter; sys.exit(int(sys.version_info < (3, 12)))'],env,10000);
        python=exe;break;
      }catch{}
    }
    if(!python)throw Error('Set AETHER_PACKAGE_PYTHON to local Python 3.12+ with pip, ensurepip, venv and Tk. See docs/package-install.md.');
    const result=JSON.parse(await launch(python,[path.join(__dirname,'install_package.py'),'github',message.url,
      '--desktop','--language',message.language,'--manifest',message.digest],env,1800000));
    if(result.manifestSHA256!==message.digest||!result.registered||!result.tested)throw Error('Approval or package test failed.');
    return result;
  }finally{pending=false}
}
module.exports={review,busy:()=>pending};
