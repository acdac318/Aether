#!/usr/bin/env node
'use strict';
// Explicitly requested local conversion only. Never exposed via browser, AI or MCP.
const fs=require('node:fs');
const path=require('node:path');
const {spawnSync}=require('node:child_process');
const usage=[
  'Aether · ローカル波動関数変換',
  '  node bridge/wave.cjs file.gbw --exe /absolute/path/to/orca_2mkl',
  '  node bridge/wave.cjs file.chk --exe /absolute/path/to/formchk',
  '  Append --project to validate the orbitals and also create an Aether project JSON.',
  'Windows では .exe の絶対パスを指定してください。',
  '手元で作成した信頼できるデータと正規の変換プログラムだけを使用してください。'
].join('\n');
const windows=process.platform==='win32';
const local=p=>windows?/^[a-z]:[\\/][^:]*$/i.test(p):path.isAbsolute(p)&&!p.startsWith('//');
function inspect(p) {
  if(!local(p))throw Error('ローカルファイルの絶対パスを指定してください。');
  const f=fs.lstatSync(p);
  if(!f.isFile()||!f.size||!local(fs.realpathSync(p)))throw Error('空でない通常ファイルが必要です。');
}
function convert(argv) {
  const project=argv.length===4&&argv.at(-1)==='--project';
  if(project)argv=argv.slice(0,-1);
  const [input,flag,exe]=argv;
  if(argv.length!==3||flag!=='--exe'||!input||!exe||!/\.(gbw|chk)$/i.test(input))throw Error(usage);
  const orca=/\.gbw$/i.test(input);
  const program=(orca?'orca_2mkl':'formchk')+(windows?'.exe':'');
  if(path.basename(exe).toLowerCase()!==program)throw Error('必要な変換プログラムは '+program+' です。');
  inspect(exe);
  fs.accessSync(exe,fs.constants.X_OK);
  const src=path.resolve(input);
  inspect(src);
  const dir=fs.mkdtempSync(path.join(path.dirname(src),'aether-wave-'));
  const copy=orca?'job.gbw':'job.chk',out=orca?'job.molden.input':'job.fchk';
  fs.copyFileSync(src,path.join(dir,copy),fs.constants.COPYFILE_EXCL);
  const result=spawnSync(exe,orca?['job','-molden']:['-3',copy,out],{
    cwd:dir,windowsHide:true,shell:false,stdio:['ignore','pipe','pipe'],timeout:180000,
    encoding:'utf8',maxBuffer:4*1024*1024
  });
  const log=path.join(dir,'conversion.log');
  fs.writeFileSync(log,[result.stdout,result.stderr,result.error?.message].filter(Boolean).join('\n'),{flag:'wx'});
  const output=path.join(dir,out);
  if(result.error||result.status!==0||!fs.existsSync(output))throw Error('変換に失敗しました。ログ '+log);
  inspect(output);
  if(project)return toProject(output);
  return output;
}
function toProject(output){
  inspect(output);
  if(fs.statSync(output).size>64*1024*1024)throw Error('Converted wavefunction exceeds 64 MiB.');
  require('../src/wave.js');
  const {m,result}=globalThis.Wave.read(fs.readFileSync(output,'utf8'),path.basename(output));
  const wave=globalThis.Wave.molden(m,result);
  const roundtrip=globalThis.Wave.read(wave,'job.molden');
  if(roundtrip.result.orbitals.length!==result.orbitals.length)throw Error('Wavefunction round trip failed.');
  const target=path.join(path.dirname(output),'job.aether.json');
  const text=JSON.stringify({format:'aether.project.v1',...m,method:result.unrestricted?'uhf':'rhf',wave});
  if(Buffer.byteLength(text)>64*1024*1024)throw Error('Aether project exceeds 64 MiB.');
  fs.writeFileSync(target,text,{flag:'wx',mode:0o600});
  return target;
}
module.exports={convert,toProject};
if(require.main===module) {
  try{
    if(process.argv[2]==='--help')console.log(usage);
    else console.log(convert(process.argv.slice(2)));
  }catch(error){console.error(error.message);process.exitCode=1;}
}
