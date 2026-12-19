// One parsed rule list per run. No JavaScript source or per-element callbacks.
;(()=>{
'use strict';
function parse(input){
  const rules=typeof input==='string'?JSON.parse(input):input;
  if(!Array.isArray(rules)||!rules.length||rules.length>64)throw Error('Expected 1–64 SCF control rules.');
  const valid=(v,min,max)=>Number.isFinite(v)&&v>=min&&v<=max;
  for(const r of rules){
    if(!r||typeof r!=='object'||Array.isArray(r)||
       !['early','oscillating','growing','contracting'].includes(r.when)||
       !Object.keys(r).every(k=>['when','threshold','damping','diis','clear'].includes(k))||
       !['damping','diis','clear'].some(k=>Object.hasOwn(r,k))||
       (r.when==='early'?(!Number.isSafeInteger(r.threshold)||!valid(r.threshold,1,1000)):!valid(r.threshold,0,1000))||
       (Object.hasOwn(r,'damping')&&!valid(r.damping,0,.95))||
       ['diis','clear'].some(k=>Object.hasOwn(r,k)&&typeof r[k]!=='boolean'))throw Error('Invalid SCF control rule.');
  }
  return rules;
}
function match(rules,iteration,energies,tolerance){
  const delta=iteration>2?energies.at(-1)-energies.at(-2):0;
  const prev=iteration>2?energies.at(-2)-energies.at(-3):0;
  for(const rule of rules){
    if(rule.when==='early'){
      if(iteration<=rule.threshold)return rule;
    }else if(Math.abs(delta)>tolerance*10&&Math.abs(prev)>tolerance){
      const ratio=Math.abs(delta/prev);
      if(rule.when==='contracting'?ratio<=rule.threshold:ratio>=rule.threshold&&(rule.when==='growing'||delta*prev<0))return rule;
    }
  }
}
// Keep the same 128 MiB per-worker integral budget as the original dense
// 64-AO kernel. A real HF quartet needs just one of eight permutations.
const triangular=n=>n*(n+1)/2;
let maxHF=64;
while(triangular(triangular(maxHF+1))<=64**4)maxHF++;
function basisLimit(method,task='sp'){
  if(method==='lda'||task==='sqd')return 24;
  if((task==='sp'||task==='scan')&&(method==='rhf'||method==='uhf'))return maxHF;
  return 64;
}
globalThis.AetherSCFRules=Object.freeze({parse,match,basisLimit});
})();
