// Optional, read-only snapshot for an offline Pages build. Never register a visit.
import {readFileSync, writeFileSync, mkdirSync} from 'node:fs';
const {ga4Report:endpoint}=JSON.parse(readFileSync(new URL('./site.json',import.meta.url)));
if(!/^https:\/\/script\.google\.com\/macros\/s\/[\w-]+\/exec$/.test(endpoint))throw Error('Missing public aggregate URL');
const start=performance.now();
const response=await fetch(endpoint+'?report=public',{credentials:'omit',referrerPolicy:'no-referrer',signal:AbortSignal.timeout(25000)});
if(!response.ok)throw Error('Public report HTTP '+response.status);
const {status,total,countries}=await response.json();
if(status!=='ok'||!Number.isSafeInteger(total)||total<0||!Array.isArray(countries)||countries.length>676)throw Error('Invalid public totals');
const seen=new Set();
let sum=0;
const data=countries.map(({country,count})=>{
  if(!/^[A-Z]{2}$/.test(country)||seen.has(country)||!Number.isSafeInteger(count)||count<=0||(sum+=count)>total)throw Error('Invalid public counts');
  seen.add(country);
  return {country,count};
});
const out=new URL('../work/visitor-preview.json',import.meta.url);
mkdirSync(new URL('.',out),{recursive:true});
writeFileSync(out,JSON.stringify({endpoint,hour:Math.floor(Date.now()/3600000),total,countries:data})+'\n');
console.log('Public snapshot only',total,'views in',Math.round(performance.now()-start),'ms');
