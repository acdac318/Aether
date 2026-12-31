'use strict';
const {test}=require('node:test');
const assert=require('node:assert/strict');
require('../src/chem.js');
const water={atoms:[{el:'O',x:0,y:0,z:0},{el:'H',x:0,y:.758,z:.586},{el:'H',x:0,y:-.758,z:.586}],basisSet:'6-31g'};
const withoutDiagnostic=({diagnostics,...r})=>r;
function compare(actual,expected){
  assert.deepEqual(withoutDiagnostic(actual),withoutDiagnostic(expected));
  for(const k of ['energyResidual','densityResidual','guess','diisSteps'])
    assert.equal(actual.diagnostics[k],expected.diagnostics[k]);
}
test('RHF, MP2 and SCS-MP2 share only identical reference and occupied-space work',()=>{
  const run=Chem.singlePoints(), events=[];
  const first=run({...water,method:'rhf'},p=>events.push(p));
  assert.equal(events.length,first.iterations);
  first.restart.matrices[0].fill(7);
  first.energies.fill(0);
  first.orbitals[0].coefficients.fill(0);
  first.diagnostics.symmetryOperations.length=0;
  const next={...water,method:'mp2'};
  const mp2=run(next,()=>assert.fail('no invented SCF cycles on a cache hit'));
  compare(mp2,Chem.run(next));
  assert.equal(mp2.diagnostics.referenceCacheHit,true);
  assert.equal(mp2.diagnostics.totalCycles,0);
  assert.ok(!mp2.diagnostics.correlationCacheHit);
  const scs={...water,method:'scs-mp2'};
  const r=run(scs);
  assert.equal(r.diagnostics.correlationCacheHit,true);
  compare(r,Chem.run(scs));
  const frozen={...scs,frozenCore:true},f=run(frozen);
  assert.ok(!f.diagnostics.correlationCacheHit);
  assert.equal(f.diagnostics.referenceCacheHit,true);
  compare(f,Chem.run(frozen));
  const unfrozen=run(next);
  assert.ok(!unfrozen.diagnostics.correlationCacheHit);
  compare(unfrozen,Chem.run(next));
  assert.throws(()=>run({...next,frozenCore:5}));
});
test('session reuse preserves explicit restart, integral export, spin and convergence controls',()=>{
  const seed=Chem.run(water);
  for(const delta of [
    {restart:seed.restart},{basisSet:'sto-3g'},{includeIntegrals:true},
    {tuning:{energyTolerance:1e-11}},{tuning:{densityTolerance:5e-10}},
    {tuning:{diisHistory:6}},{tuning:{guess:'core'}},{tuning:{symmetry:'off'}},
    {maxIterations:90},{method:'uhf'},{charge:2},
    {atoms:water.atoms.map((a,i)=>i?{...a,x:.04}:a)},
    {pointCharges:[{x:3,y:0,z:2,q:-.1}]}
  ]){
    const run=Chem.singlePoints(),q={...water,...delta};
    run(water);
    const result=run(q);
    assert.ok(!result.diagnostics.referenceCacheHit);
    compare(result,Chem.run(q));
  }
  const run=Chem.singlePoints();
  run(water);
  assert.throws(()=>run({...water,maxIterations:1}));
  assert.ok(!Chem.singlePoints()(water).diagnostics.referenceCacheHit);
});
test('a nested request cannot place one geometry under another key',()=>{
  const next={...water,atoms:water.atoms.map((a,i)=>i?{...a,x:.15}:a)};
  const run=Chem.singlePoints();
  run(water,p=>{if(p.iteration===1)run(next)});
  compare(run(next),Chem.run(next));
});
