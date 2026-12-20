#!/usr/bin/env node
'use strict';
// JSON transfer of small AO integral tensors. Larger calculations should
// retain their Float64Arrays in the worker via Chem.integrals(input).
require('../src/model.js');
require('../src/chem.js');
const {Molecule,Chem}=globalThis;
const MAX_BASIS=24;
function check(ok,message) { if(!ok) throw Error(message); }

function calculate(data) {
  const keys=['sample','xyz','atoms','charge','basisSet'];
  check(data && typeof data==='object' && !Array.isArray(data) && Object.keys(data).every(k=>keys.includes(k)),
    '入力に使用できる項目は sample、xyz、atoms、charge、basisSet です。');
  check(keys.slice(0,3).filter(k=>Object.hasOwn(data,k)).length===1,'sample、xyz、atoms のうち一つを指定してください。');
  const {sample,xyz,charge=0,basisSet='sto-3g'}=data;
  check(Number.isInteger(charge)&&Math.abs(charge)<=99,'電荷は −99 から 99 までの整数です。');
  check(typeof basisSet==='string'&&Chem.basisSets.includes(basisSet.toLowerCase()),'対応する基底は '+Chem.basisSets.join(', ')+' です。');
  let atoms=data.atoms;
  if(sample!==undefined) {
    check(typeof sample==='string','サンプル名を指定してください。');
    atoms=Molecule.library.find(m=>m.name.toLowerCase()===sample.trim().toLowerCase() || m.jp===sample.trim())?.atoms;
    check(atoms,'サンプル名を確認してください。');
  }
  if(xyz!==undefined) {
    check(typeof xyz==='string','座標は XYZ テキストで指定してください。');
    atoms=Molecule.parseXYZ(xyz).atoms;
  }
  check(Array.isArray(atoms) && atoms.length>0 && atoms.length<=256,'原子数は 1〜256 個にしてください。');
  for(const a of atoms) {
    check(a && typeof a.el==='string' && Object.hasOwn(Chem.atomicNumbers,a.el) &&
      Object.keys(a).every(k=>['el','x','y','z'].includes(k)) &&
      [a.x,a.y,a.z].every(v=>Number.isFinite(v)&&Math.abs(v)<=1e4),'原子は H〜Ar と数値の x, y, z で指定してください。');
  }
  const n=Chem.countBasis(atoms,basisSet);
  check(n<=MAX_BASIS,'積分の JSON 出力は基底関数が '+MAX_BASIS+' 個までです。この入力は '+n+' 個です。');
  const electrons=Molecule.electrons({atoms,charge});
  check(electrons>=0 && electrons<=2*n,'電子数と基底関数の数が一致しません。');
  const result=Chem.integrals({atoms,charge,basisSet});
  return {format:'aether.integrals.v1',atoms,charge,electrons,basisSet:basisSet.toLowerCase(),
    coordinateUnit:'angstrom',integralUnits:'atomic',layout:'row-major',eriOrder:'(ij|kl)',...result};
}

async function main() {
  const chunks=[];
  let size=0;
  for await(const chunk of process.stdin) {
    size+=chunk.length;
    check(size<=2*1024*1024,'入力上限は 2 MiB です。');
    chunks.push(chunk);
  }
  let data;
  try {data=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(Buffer.concat(chunks)));}
  catch {throw Error('標準入力に UTF-8 の JSON を 1 件渡してください。');}
  const out=calculate(data);
  process.stdout.write(JSON.stringify(out,(_,v)=>ArrayBuffer.isView(v)?Array.from(v):v)+'\n');
}
main().catch(e=>{process.stderr.write(JSON.stringify({error:e.message})+'\n');process.exitCode=1;});
