'use strict';
// node tests/neo-coupled101.cjs [--previous path/to/previous/src]
const fs=require('fs'),assert=require('node:assert/strict'),path=require('path');
const ref=require('./neo_reference101.json');
for(const name of ['model','scf-rules','molecular-symmetry','chem','rust-kernels','browser-neo'])require('../src/'+name+'.js');
const solver=BrowserNEO,wasm=AetherRust;
const prev=process.argv.indexOf('--previous');
let old;
if(prev>0){
  require(path.resolve(process.argv[prev+1],'browser-neo.js'));
  old=global.BrowserNEO;global.BrowserNEO=solver;
}
function job(name,basis,isotope){
  const {atoms}=Molecule.library.find(m=>m.name===name);
  return {kind:'NEO-HF',name,atoms,basis,nuclei:[{atom:atoms.findIndex(a=>a.el==='H')+1,isotope}]};
}
const values=r=>{const p=r.nuclei[0];return [r.energyHa,r.clampedEnergyHa,p.rmsA,p.kineticHa,p.offsetA[0],p.profile.densityBohr3[0][64]]};
let count=0;
const max=[0,0,0,0,0,0];
function verify(r){
  const {name,basis,nuclei:[p]}=r,ts=r.trace,last=ts.at(-1);
  const expected=ref[name][basis][p.isotope==='H'?0:1];
  assert.ok(expected.error<2e-11);
  values(r).forEach((x,i)=>{
    const d=Math.abs(x-expected.values[i]);max[i]=Math.max(d,max[i]);
    assert.ok(d<(i===5?1e-6:1e-9),JSON.stringify([name,basis,p.isotope,i,d,x,expected.values[i]]));
  });
  assert.ok(r.converged&&Math.abs(p.normalization-1)<1e-10);
  assert.ok(ts.every(t=>t.electronicResidual<1e-9));
  assert.ok(Math.abs(last.energyHa-ts.at(-2).energyHa)<1e-9&&last.nuclearResidual<1e-9);
  assert.ok(Math.abs(r.energyHa-Object.values(r.components).reduce((s,v)=>s+v,0))<1e-10);
  count++;
}
if(!old){
 for(const native of [wasm,null]){
   global.AetherRust=native;
   for(const name in ref)for(const basis in ref[name]){
     const j=job(name,basis,'H'),original=structuredClone(j);
     const pair=solver.solveIsotopes(j);
     for(const isotope of ['H','D']){
       const sample=job(name,basis,isotope);
       const single=solver.solve(sample);
       assert.equal(pair[isotope].energyHa,single.energyHa);
       assert.deepEqual(pair[isotope].nuclei,single.nuclei);
       verify(single);
       verify(solver.solve({...sample,neoSolver:'staged'}));
     }
     assert.equal(pair.deltaHa,pair.D.energyHa-pair.H.energyHa);
     assert.deepEqual(j,original);
   }
 }
 console.log('Pass',count,max);
}else{
 const out=[],median=a=>{const b=a.slice().sort((x,y)=>x-y);return (b[(a.length-1)>>1]+b[a.length>>1])/2};
 function measure(fn){
    const start=performance.now(),result=fn();
    return [performance.now()-start,result];
 }
 const summarize=rs=>rs.map(r=>({energy:r.energyHa,rms:r.nuclei[0].rmsA,
    outer:r.trace.length,steps:r.coupledSCF?.electronicSteps??r.trace.reduce((s,t)=>s+t.electronicIterations,0),
    residual:r.trace.at(-1).nuclearResidual,solver:r.coupledSCF?.solver??'legacy'}));
 for(const name of ['Water','Ammonia','Methane'])for(const basis of ['sto-3g','6-31g']){
   const jobs=['H','D'].map(i=>job(name,basis,i));
   for(const iso of ['H','D','HD']){
     const js=jobs.filter(j=>iso.includes(j.nuclei[0].isotope));
     const run=(s,neoSolver)=>()=>js.map(j=>s.solve({...j,neoSolver}));
     const refFn=run(old,'alternating');
     const methods={coupled:run(solver,'coupled'),staged:run(solver,'staged')};
     if(iso==='HD')methods.shared=()=>{const p=solver.solveIsotopes(js[0]);return [p.H,p.D]};
     for(let i=0;i<2;i++){refFn();for(const fn of Object.values(methods))fn().forEach(verify)}
     const reference=refFn(),times=Array.from({length:7},()=>measure(refFn)[0]);
     const threshold=median(times);
     const results=Object.fromEntries(Object.keys(methods).map(k=>[k,{times:[]}]));
     for(let i=0;i<7;i++){
       const keys=Object.keys(methods);
       for(const k of (i%2?keys.reverse():keys)){
         const d=results[k];if(d.stopped)continue;
         const [ms,r]=measure(methods[k]);r.forEach(verify);
         const delta=Math.max(...r.map((s,i)=>Math.abs(s.energyHa-reference[i].energyHa)));
         assert.ok(delta<1e-9);
         d.times.push(ms);d.median=median(d.times);d.ratio=threshold/d.median;
         d.deltasHa=delta;d.jobs=summarize(r);
         d.stopped=d.median>threshold;
       }
     }
     out.push({name,basis,iso,baselineMs:threshold,times,baseline:summarize(reference),results});
     console.log(name,basis,iso,threshold.toFixed(2),Object.entries(results).map(([k,d])=>k+' '+d.ratio.toFixed(2)+(d.stopped?'*':'')));
   }
 }
 fs.writeFileSync(path.resolve(__dirname,'../docs/web-neo101.json'),JSON.stringify({node:process.version,max,count,out},null,1));
}
