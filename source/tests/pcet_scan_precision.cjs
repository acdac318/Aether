'use strict';
const assert = require('node:assert/strict');
require('../src/pcet.js');
const {calculate,study}=globalThis.AetherPCET;
const pcet={donorCm:3000,acceptorCm:2800,couplingEV:.001,deltaGEV:-.1,lambdaEV:.5,temperature:298.15,levels:24,displacementA:.4};
for (const [parameter,values] of Object.entries({
  temperature:[15,100,298.15,500,980],deltaGEV:[-1,.25,-.15,.8],lambdaEV:[.1,.5,.7,1.],
  couplingEV:[1.e-9,.001,.1],levels:[2,4,16,24,32],donorCm:[2500,2800,3000],
  acceptorCm:[2400,2800,3000],displacementA:[0,.2,.4,.6]
})) {
  const progress=[];
  const output=study({mode:'pcetScan',pcet,parameter,values},(k,n)=>progress.push([k,n]));
  assert.deepEqual(progress,values.map((v,i)=>[i+1,values.length]));
  assert.deepEqual(output.rows,values.map(v=>{
    const r=calculate({...pcet,[parameter]:v});
    return [v,r.H.log10Rate,r.D.log10Rate,r.kie,r.converged];
  }));
}
const prof=study({kind:'PCET',pcet});
for(const row of prof.scan) {
  const r=calculate({...pcet,displacementA:row.d});
  assert.ok(Math.abs(row.H-r.H.log10Rate)<1.e-12);
  assert.ok(Math.abs(row.D-r.D.log10Rate)<1.e-12);
  assert.equal(row.converged,r.converged);
}
const x=3000*100*299792458*6.62607015e-34/(1.380649e-23*170);
const exact=Math.exp(-2*x)*Math.expm1(-8*x)/Math.expm1(-10*x);
const id=calculate({...pcet,acceptorCm:3000,displacementA:0,levels:2,temperature:170});
assert.ok(Math.abs(id.H.truncationChange/exact-1)<3.e-14);
assert.equal(id.H.overlap00Squared,1);
assert.ok(id.H.missingOverlapWeight>=id.H.omittedPopulation);
const sweep=study({mode:'pcetScan',pcet,parameter:'couplingEV',values:[.001,.002,.004]});
for(const row of sweep.rows.slice(1)){
  for(const spin of [1,2])assert.ok(Math.abs(row[spin]-sweep.rows[0][spin]-2*Math.log10(row[0]/.001))<1e-13);
  assert.ok(Math.abs(row[3]/sweep.rows[0][3]-1)<1e-13);
}
assert.throws(()=>study({mode:'pcetScan',pcet,parameter:'couplingEV',values:[.001,0]}));
assert.throws(()=>study({mode:'pcetScan',pcet,parameter:'temperature',values:[250,0]}));
console.log('PCET • eight scan parameters, profile, analytic tail and validation passed');
