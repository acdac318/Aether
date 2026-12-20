#!/usr/bin/env node
'use strict';
// Build directory data from explicit local folders only. check() verifies
// declarative syntax and adapter bytes and never imports or runs adapters.
const check=require('./check_package.cjs');
const order=(a,b)=>a<b?-1:a>b?1:0;
async function build(folders,{strict=false}={}){
  if(!Array.isArray(folders)||!folders.length||folders.length>1000||folders.some(x=>typeof x!=='string'||x.startsWith('-')))
    throw Error('Usage: node tools/package_index.cjs [--strict] FOLDER [FOLDER ...] (up to 1000)');
  const keys=new Set(),packages=[],tags=new Map();
  const counts=Object.fromEntries([...AetherPackages.categories,'uncategorized'].map(k=>[k,0]));
  for(const folder of folders){
    const {key,manifest:m,digest}=await check(folder,{strict,quiet:true});
    if(keys.has(key))throw Error('Duplicate package version '+key);
    keys.add(key);
    const category=m.category??'uncategorized';
    counts[category]++;
    for(const tag of m.tags||[])tags.set(tag,(tags.get(tag)||0)+1);
    // No local paths, external URLs, parameters, adapter sources or extension definitions.
    const entry={key,id:m.id,name:m.name,version:m.version,kind:m.kind,category,
      tags:[...(m.tags||[])].sort(),manifestSHA256:digest};
    for(const k of ['description','authors','packagers','toolVersion','license','year','doi'])if(Object.hasOwn(m,k))entry[k]=m[k];
    if(m.adapter)entry.adapterSHA256=m.adapter.sha256;
    packages.push(entry);
  }
  return {format:'aether.package-index.v1',categories:counts,tags:Object.fromEntries([...tags].sort(([a],[b])=>order(a,b))),
    packages:packages.sort((a,b)=>order(a.key,b.key))};
}
if(require.main===module){
  const args=process.argv.slice(2),strict=args[0]==='--strict';
  build(strict?args.slice(1):args,{strict}).then(index=>{
    const text=JSON.stringify(index,null,2).replace(/[<>&\u2028\u2029]/g,c=>'\\u'+c.charCodeAt(0).toString(16).padStart(4,'0'));
    console.log(text);
  }).catch(e=>{console.error(e.code?'Cannot read a local package ('+e.code+')':e.message);process.exitCode=1});
}
module.exports=build;
