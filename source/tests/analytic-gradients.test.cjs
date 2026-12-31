'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
for(const module of ['model','scf-rules','molecular-symmetry','rust-kernels','chem','basis-catalog',
    'aether-core','internal-opt','dynamics','md','pathways'])require('../src/'+module+'.js');
const atoms=Molecule.library.find(m=>m.name==='Water').atoms;
const near=(x,y,t)=>assert.ok(Math.abs(x-y)<t,x+' vs '+y);
const bomd={atoms,mode:'bomd',steps:3,dt:.1};
const path={atoms,task:'opt',constraints:'D(1,2)=1'};

test('Mass-weighted gradient differences reproduce energy curvatures for H2O and D2O',()=>{
  for(const mass of [1.008,2.014]){
    const input={task:'freq',atoms:atoms.map(a=>a.el==='H'?{...a,mass}:a)};
    const next=Dynamics.run(input),ref=Dynamics.run({...input,analyticGradients:false});
    assert.equal(next.derivatives,'aether-core-analytic');
    assert.equal(next.evaluations,13);
    assert.equal(ref.evaluations,25);
    near(next.energy,ref.energy,1e-9);
    next.modes.forEach((m,i)=>{
      near(m.frequency,ref.modes[i].frequency,.1);
      near(m.intensity,ref.modes[i].intensity,.02);
    });
  }
});

test('Open shells are verified; unsupported models retain the reference solver',()=>{
  const ion={atoms,charge:1,multiplicity:2,method:'uhf',task:'freq'};
  const r=Dynamics.run(ion);
  assert.equal(r.derivatives,'aether-core-analytic');
  assert.equal(r.evaluations,26);
  near(r.energy,Chem.run(ion).energy,1e-9);
  for(const opts of [{method:'lda',grid:2},{method:'mp2',frozenCore:true},
    {method:'scs-mp2',frozenCore:1},{method:'cis'},{tuning:{}},{custom:{}},{quantum:[{}]}]){
    assert.equal(Dynamics.analytic(opts),null);
  }
  const frozen={atoms,task:'freq',method:'mp2',frozenCore:true};
  const result=Dynamics.run(frozen);
  assert.equal(result.derivatives,'chem-energy-differences');
  assert.equal(result.frozenCore,true);
  near(result.energy,Chem.run(frozen).energy,1e-10);
});

test('UHF optimization retains spin-resolved accepted seeds and reports the state',()=>{
  const ion={atoms:[{el:'N',x:0,y:0,z:0},{el:'O',x:0,y:0,z:1.15}],
    task:'opt',method:'uhf',basisSet:'6-31g',multiplicity:2};
  const r=Dynamics.run(ion);
  assert.ok(r.converged);
  assert.equal(r.derivatives,'aether-core-analytic');
  assert.ok(Number.isFinite(r.electronicState.spinSquared));
  assert.ok(r.electronicState.projectorDistanceSquared<1e-9);
  near(r.electronicState.referenceEnergyHa,r.energy,1e-9);
  assert.equal(r.optimization.accepted,r.trajectory.length-1);
  assert.equal(r.optimization.accepted+1+r.optimization.rejected,r.optimization.evaluations);
});

test('UHF force references retain the full stability search without a reporting-only ROHF calculation',()=>{
  const input={atoms:[{el:'N',x:0,y:0,z:0},{el:'N',x:0,y:0,z:1.11}],
    method:'uhf',multiplicity:2,charge:1,basisSet:'sto-3g'};
  const full=Chem.run(input),force=Chem.uhfGradientReference(input);
  assert.ok(full.spinPureReference?.converged);
  assert.equal(force.spinPureReference,undefined);
  assert.ok(force.diagnostics.totalCycles<full.diagnostics.totalCycles);
  for(const field of ['energy','spinSquared','restart','stateSearch','energies','charges'])
    assert.deepEqual(force[field],full[field]);
});

test('UHF forces reject mismatched occupied spaces even at identical energies',()=>{
  const core=AetherCore,input={atoms,method:'uhf',charge:1,multiplicity:2};
  try{
    globalThis.AetherCore={...core,point(q){
      const result=core.point(q);
      result.density.reverse();
      return result;
    }};
    assert.throws(()=>Dynamics.analytic(input)(atoms),/occupied space/);
  }finally{globalThis.AetherCore=core}
});

test('BOMD forces and energy use one surface, including the classical restraints',()=>{
  for(const method of ['rhf','mp2','scs-mp2']){
    const req={...bomd,method,springs:[[0,1,.7,50]]};
    const next=MD.evaluate(req),ref=MD.evaluate({...req,analyticGradients:false});
    assert.equal(next.electronicEvaluations,1);
    near(next.potential,ref.potential,1e-6);
    next.forces.flat().forEach((v,i)=>near(v,ref.forces.flat()[i],.001));
  }
  const next=MD.run(bomd),ref=MD.run({...bomd,analyticGradients:false});
  assert.equal(next.electronicEvaluations,4);
  assert.equal(ref.electronicEvaluations,52);
  next.frames.forEach((f,i)=>near(f.potential,ref.frames[i].potential,1e-5));
});

test('Project analytic forces onto constrained coordinates and retain frame energies',()=>{
  for(const q of [path,{atoms,task:'scan',lo:1,hi:.8,points:3}]){
    const r=Pathways.run(q),ref=Pathways.run({...q,analyticGradients:false});
    assert.ok(r.converged&&ref.converged&&r.evaluations<ref.evaluations);
    assert.equal(r.derivatives,'aether-core-analytic');
    for(const f of r.frames)near(f.energy,Chem.run({atoms:f.atoms}).energy,1e-9);
    near(r.frames.at(-1).energy,ref.frames.at(-1).energy,1e-9);
  }
});

test('A failed second gradient restarts the complete job without retaining partial data',()=>{
  const core=AetherCore;
  for(const [run,input,field] of [[Dynamics.run,{atoms,task:'freq'},'frequencies'],
    [Pathways.run,path,'frames'],[MD.run,bomd,'frames']]){
    const ref=run({...input,analyticGradients:false});
    let calls=0;
    try{
      globalThis.AetherCore={...core,point(spec){
        if(++calls===2)return {energy:NaN,converged:false};
        return core.point(spec);
      }};
      const failed=run(input);
      assert.equal(failed.derivatives,'chem-energy-differences');
      assert.deepEqual(failed[field],ref[field]);
    }finally{globalThis.AetherCore=core}
  }
});
