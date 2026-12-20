#!/usr/bin/env node
'use strict';
// No shell, installation or saved configuration during startup.
// Extra engines require explicit operator configuration.
const fs=require('node:fs');
const os=require('node:os');
const path=require('node:path');
const {spawn,spawnSync}=require('node:child_process');
const readline=require('node:readline/promises');
const {once}=require('node:events');

const usage=[
  'Aether Research · Local PySCF',
  '  node bridge/research.cjs --check    Check the Kit and Python only',
  '  node bridge/research.cjs            Start a private Job Center',
  '  node bridge/research.cjs --edge     Also open Microsoft Edge on Windows',
  '  node bridge/research.cjs --edge-app Open a maximized Windows InPrivate app window',
  'AETHER_PYSCF = /absolute/path/to/venv/bin/python3',
  '  --orca enables a separately installed ORCA. AETHER_PSI4 can select a Psi4 interpreter.',
  'Windows supports the bundled Python, a local python.exe or WSL. See docs/research-start.md.'
].join('\n');

const probe=[
  'import json, sys',
  'try:',
  '    import pyscf, scipy, numpy',
  '    from scipy.optimize import minimize',
  '    from pyscf import gto, scf, dft',
  'except Exception as error:',
  '    print("AETHER_IMPORT " + type(error).__name__ + " " + str(getattr(error, "name", "") or ""))',
  '    sys.exit(3)',
  'print("AETHER_READY " + json.dumps([sys.version.split()[0], pyscf.__version__, scipy.__version__, numpy.__version__]))'
].join('\n');

function options(args){
  if(args.length===1&&args[0]==='--desktop-pipe')return {desktop:true};
  const orca=args.includes('--orca');
  if(orca)args=args.filter(x=>x!=='--orca');
  if(args.length>1||args.length&&!['--check','--edge','--edge-app','--mac','--help'].includes(args[0]))throw Error(usage);
  const app=args[0]==='--edge-app';
  return {orca,mac:args[0]==='--mac',check:args[0]==='--check',edge:app||args[0]==='--edge',app,help:args[0]==='--help'};
}
// The native desktop app holds a private stdin pipe. Wait for pending work
// when its last tracked window closes or if the supervisor exits unexpectedly.
function watchDesktop(input,queue,server,stop){
  let closing=false,finished=false,last=Date.now();
  const activity=()=>{last=Date.now()};
  const poll=()=>{
    if(finished||queue.active()||(!closing&&Date.now()-last<3600000))return;
    finished=true;
    clearInterval(timer);
    server.off('request',activity);
    input.pause();
    stop();
  };
  const close=()=>{closing=true;poll()};
  const timer=setInterval(poll,1000);
  timer.unref();
  server.on('request',activity);
  input.once('end',close);input.once('error',close);input.once('close',close);
  input.on('data',close);
  input.resume();
}
function pythonPath(value){
  if(typeof value==='string'&&value.length<=2048&&/^[a-z]:\\(?:[^<>:"|?*\\/\x00-\x1f]+\\)+python\.exe$/i.test(value)&&path.win32.normalize(value)===value)return value;
  if(typeof value!=='string'||value.length>2048||!/^\/(?:[^/\u0000-\u001f\u007f\\]+\/)*python(?:3(?:\.\d+)?)?$/.test(value)||
      path.posix.normalize(value)!==value)
    throw Error('AETHER_PYSCF must be an absolute Linux path ending in python, python3 or python3.x. On Windows use an absolute path to python.exe or a path inside WSL.');
  return value;
}
function systemWsl(env){
  if(!/^[a-z]:\\/i.test(env.SystemRoot||''))throw Error('Missing Windows SystemRoot. Check your Windows environment.');
  return path.win32.join(env.SystemRoot,'System32','wsl.exe');
}
function invoke(exe,args,{env=process.env,win=process.platform==='win32',run=spawnSync}={}){
  win=win&&exe.startsWith('/');
  const cmd=win?systemWsl(env):exe;
  const result=run(cmd,win?['--exec',exe,...args]:args,{
    shell:false,windowsHide:true,timeout:45000,maxBuffer:256*1024,
    cwd:os.tmpdir(),stdio:['ignore','pipe','pipe'],encoding:'utf8'
  });
  if(result.error?.code==='ETIMEDOUT')throw Error('The local Python check timed out after 45 seconds. Verify the environment and retry.');
  if(result.error)throw Error(win?'Could not start WSL. Check wsl --status and wsl -l -v.':'Could not start Python. Verify the executable and its permissions.');
  return result;
}
function inspect(python,context){
  const {status,stdout}=invoke(pythonPath(python),['-I','-B','-c',probe],context);
  const marker=String(stdout).split(/\r?\n/).find(l=>l.startsWith('AETHER_READY '));
  if(status!==0||!marker){
    const reason=/AETHER_IMPORT ([A-Za-z0-9._ ]{1,100})/.exec(String(stdout));
    if(reason)throw Error('Python import failed ('+reason[1].trim()+'). Choose an environment with PySCF, SciPy and NumPy available under python -I.');
    throw Error('Python did not complete the isolated check. Verify AETHER_PYSCF and the default WSL distribution with wsl -l -v on Windows.');
  }
  let versions;
  try{versions=JSON.parse(marker.slice('AETHER_READY '.length))}catch{}
  if(!Array.isArray(versions)||versions.length!==4||!versions.every(s=>typeof s==='string'&&/^[a-zA-Z0-9.+_-]{1,60}$/.test(s)))
    throw Error('Unexpected package version report from Python.');
  return versions;
}
function defaultPython(context){
  let home;
  if(context.win){
    const {status,stdout}=invoke('/usr/bin/printenv',['HOME'],context);
    if(status!==0||!stdout.trim().startsWith('/'))
      throw Error('Cannot read the default WSL home. Check wsl -l -v and the AETHER_PYSCF setting.');
    home=stdout.trim();
  }else home=os.homedir();
  return pythonPath(path.posix.join(home,'.venvs','aether','bin','python3'));
}
async function choose({env=process.env,win=process.platform==='win32',run=spawnSync,check=false,ask,log=console.log}={}){
  const context={env,win,run};
  function verify(python){return {python,versions:inspect(python,context)}}
  // A configured interpreter is authoritative. Never substitute one silently.
  if(env.AETHER_PYSCF)return verify(pythonPath(env.AETHER_PYSCF));
  try{return verify(defaultPython(context))}
  catch(e){
    if(check||!ask)throw Error('Default ~/.venvs/aether/bin/python3 unavailable. '+e.message+' Set AETHER_PYSCF and retry.');
    log('Default ~/.venvs/aether/bin/python3 unavailable. '+e.message);
  }
  const input=(await ask()).trim();
  if(!input)throw Error('Cancelled. Set AETHER_PYSCF or start again to enter a path.');
  return verify(pythonPath(input));
}
async function prompt(){
  const terminal=readline.createInterface({input:process.stdin,output:process.stdout});
  try{return await terminal.question('Enter the absolute path to your trusted Python inside '+(process.platform==='win32'?'WSL':'the virtual environment')+' (Enter cancels): ')}
  finally{terminal.close()}
}
function edgePath(env,exists=file=>fs.statSync(file,{throwIfNoEntry:false})?.isFile()){
  for(const name of ['ProgramFiles(x86)','ProgramFiles','ProgramW6432']){
    const dir=env[name];
    if(!/^[a-z]:\\/i.test(dir||''))continue;
    const exe=path.win32.join(dir,'Microsoft','Edge','Application','msedge.exe');
    try{if(exists(exe))return exe}catch{}
  }
  return null;
}
function startEdge(url,exe,launch=spawn,report=console.error,app=false){
  if(!/^http:\/\/127\.0\.0\.1:4317\/#jobs=[a-f0-9]{64}$/.test(url)||
      !/^[a-z]:\\(?:[^\\]+\\)*Microsoft\\Edge\\Application\\msedge\.exe$/i.test(exe||'')){
    report('Microsoft Edge was not found. Open the private URL above manually.');return false;
  }
  const fallback=()=>report('Could not open Microsoft Edge. Open the private URL above manually.');
  try{
    const args=app?['--inprivate','--start-maximized','--app='+url]:['--inprivate','--new-window',url];
    const child=launch(exe,args,{shell:false,windowsHide:true,detached:true,stdio:'ignore'});
    child.once('error',fallback);
    child.unref();
    return true;
  }catch{fallback();return false}
}
// The packaged EXE recognizes its own newly opened window even when an
// existing Edge process disregards the startup switch. Source-only Kits
// still get Edge's normal maximized-app request without the native helper.
function startResearchApp(url,exe,helper,launch=spawn,report=console.error){
  const fallback=()=>startEdge(url,exe,launch,report,true);
  if(!/^http:\/\/127\.0\.0\.1:4317\/#jobs=[a-f0-9]{64}$/.test(url)||!exe||!helper)return fallback();
  let pending=true;
  const retry=()=>{if(pending){pending=false;fallback()}};
  try{
    const child=launch(helper,['--research-app'],{shell:false,windowsHide:true,stdio:['pipe','ignore','ignore']});
    child.once('error',retry);
    child.once('exit',code=>{
      if(code===2||code===5)retry();
      else if(code!==0&&pending)report('Open the private URL above manually.');
      pending=false;
    });
    child.stdin.once('error',()=>{}); // An older EXE may exit before reading.
    child.stdin.end(url+'\n');
    return true;
  }catch{retry();return false}
}
function kit(){
  try{
    const jobs=require('./jobs.cjs');
    const html=fs.readFileSync(path.join(__dirname,'../dist/index.html'));
    fs.accessSync(path.join(__dirname,'jobs.py'),fs.constants.R_OK);
    if(!html.includes('jobsAdd')||!html.includes('PySCFOptions'))throw Error();
    return {jobs,html};
  }catch{throw Error('The Aether Kit is incomplete. Extract the full archive first and keep bridge, src and dist together.')}
}
async function main(args){
  const flags=options(args);
  if(flags.help){console.log(usage);return}
  const {jobs,html}=kit();
  const win=process.platform==='win32';
  if(flags.desktop&&(!(win||process.platform==='linux')||process.stdin.isTTY||process.stdout.isTTY))
    throw Error('Use Aether Desktop with its private launcher pipe.');
  if(flags.mac&&process.platform!=='darwin')throw Error('Use --mac on macOS only.');
  console.log('Aether Research · Checking Python in isolated mode…');
  const {python,versions}=await choose({check:flags.check,ask:process.stdin.isTTY?prompt:null});
  const psi=process.env.AETHER_PSI4;
  const config=jobs.settings([win&&python.startsWith('/')?'--pyscf-wsl':'--pyscf',python,
    ...(flags.orca?['--orca']:[]),...(psi?[win&&psi.startsWith('/')?'--psi4-wsl':'--psi4',pythonPath(psi)]:[])]);
  console.log(['Python','PySCF','SciPy','NumPy'].map((name,i)=>name+' '+versions[i]).join(' · '));
  if(flags.check){console.log('Check passed. No server, browser or calculation was started.');return}
  const root=path.resolve(process.env.AETHER_PROJECT||path.join(process.env.AETHER_CACHE||path.join(os.homedir(),'.aether'),'workspace'));
  fs.mkdirSync(root,{recursive:true,mode:0o700});
  if(!process.env.AETHER_PACKAGES)process.env.AETHER_PACKAGES=require('./packages.cjs').defaultRegistry();
  const queue=jobs.createQueue({...config,root,persistent:true});
  const {server,url}=jobs.createJobsServer(html,queue);
  server.listen(4317,'127.0.0.1');
  try{await once(server,'listening')}
  catch(e){
    queue.shutdown();
    if(e.code==='EADDRINUSE')throw Error('Port 4317 is busy. Reuse an existing Aether Job Center or stop its terminal with Ctrl+C. The AI bridge uses the same port.');
    throw e;
  }
  const links=require('./links.cjs')(html);
  links.on('error',()=>console.error('Could not start the separate link page on port 4318. Check for an existing Aether link server.'));
  links.listen(4318,'127.0.0.1',()=>console.log('Chat links · http://127.0.0.1:4318/#run=H2/curve'));
  const stop=()=>{
    queue.shutdown();server.close();server.closeAllConnections();
    if(links.listening){links.close();links.closeAllConnections()}
  };
  for(const sig of ['SIGINT','SIGTERM'])process.once(sig,stop);
  console.log('Job files  '+root);
  if(flags.desktop){
    watchDesktop(process.stdin,queue,server,stop);
    console.log('AETHER_DESKTOP '+url);
  }else if(!flags.mac)console.log('Private URL · do not share. Keep this terminal open. Stop with Ctrl+C.\n'+url);
  if(flags.mac){
    let last=Date.now();
    const seen=()=>{last=Date.now()};
    server.on('request',seen);links.on('request',seen);
    setInterval(()=>{if(Date.now()-last>=3600000&&!queue.active())stop()},60000).unref();
    const launcher=path.join(__dirname,'../macos/open.sh');
    const open=spawn('/bin/sh',[launcher,'--research'],{shell:false,stdio:['pipe','ignore','ignore']});
    let failed=false;
    const unavailable=()=>{
      if(failed)return;
      failed=true;process.exitCode=1;stop();
    };
    open.on('error',unavailable);
    open.once('exit',code=>{if(code!==0)unavailable()});
    open.stdin.on('error',unavailable);
    open.stdin.end(url+'\n');
  }
  if(flags.edge){
    const edge=win?edgePath(process.env):null;
    const helper=path.join(__dirname,'../dist/Aether.exe');
    if(flags.app)startResearchApp(url,edge,win&&fs.statSync(helper,{throwIfNoEntry:false})?.isFile()?helper:null);
    else startEdge(url,edge);
  }
}
if(require.main===module)main(process.argv.slice(2)).catch(e=>{
  console.error('\nAether Research · '+e.message+'\nSee docs/research-start.md for manual startup and checks.');
  process.exitCode=1;
});
module.exports={options,pythonPath,choose,edgePath,startEdge,startResearchApp,watchDesktop,kit,main};
