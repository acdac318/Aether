#!/usr/bin/env node
'use strict';
// Run only an explicitly supplied local argv. Projects cannot supply commands.
const {spawnSync}=require('node:child_process');
const {openSync,readSync,closeSync}=require('node:fs');
require('../src/external.js');
const limit=2*1024*1024;
function parse(bytes,what) {
  try {return JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(bytes));}
  catch {throw Error(what+' は UTF-8 の JSON オブジェクト 1 件にしてください。');}
}
function readProject(path) {
  const fd=path==='-'?0:openSync(path,'r');
  const buffer=Buffer.alloc(limit+1);
  let size=0;
  try {
    while (size<=limit) {
      const count=readSync(fd,buffer,size,buffer.length-size,null);
      if (!count) break;
      size+=count;
    }
  } finally {if (path!=='-') closeSync(fd);}
  if (size>limit) throw Error('プロジェクトの上限は 2 MiB です。');
  return parse(buffer.subarray(0,size),'入力');
}
function run() {
  const [file,sep,exe,...args]=process.argv.slice(2);
  if (!file || sep!=='--' || !exe) throw Error('node bridge/method.cjs <project.json | -> -- <program> [args...]');
  const input=globalThis.External.request(readProject(file));
  const child=spawnSync(exe,args,{shell:false,windowsHide:true,maxBuffer:limit,timeout:300000,
    input:JSON.stringify(input)+'\n',env:{...process.env,PYTHONIOENCODING:'utf-8'}});
  if (child.error) throw Error('外部計算の実行に失敗しました。 '+child.error.code);
  if (child.stderr?.length) process.stderr.write(child.stderr);
  if (child.status!==0) throw Error('外部計算が正常終了しませんでした。 '+(child.signal||child.status));
  const result=globalThis.External.fromSolver(input,parse(child.stdout,'計算プログラムの出力'));
  process.stdout.write(JSON.stringify(result)+'\n');
}
try {run();}
catch(e) {process.stderr.write(e.message+'\n');process.exitCode=1;}
