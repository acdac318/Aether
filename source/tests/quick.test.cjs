'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
for(const k of ['model','chem','quantum','builder','formula','materials','cells','tuning','sqd','md','dynamics','excited','chat-plan','quick','manuscript'])require('../src/'+k+'.js');
const near=(x,y)=>assert.ok(Math.abs(x-y)<1e-10);
const water=Molecule.library.find(m=>m.name==='Water');
test('Self-contained AI plan links preserve controls and reject implicit state',()=>{
  const q={format:Research.format,xyz:'O 0 0 0\nH .757 0 .586\nH -.757 0 .586',charge:0,multiplicity:1,steps:[{task:'sp',basisSet:'6-31g',method:'rhf',tuning:{maxIterations:88}}]};
  const decode=input=>QuickRun.parse(decodeURIComponent(new URL(QuickRun.link(input)).hash.slice(5)));
  assert.equal(decode(q).auto,true);
  assert.equal(decode(q).plan.steps[0].tuning.maxIterations,88);
  assert.equal(decode({...q,steps:[...q.steps,...q.steps]}).auto,false);
  for(const change of [{charge:null},{multiplicity:2},{xyz:undefined},{xyz:'Br 0 0 0\nH 0 0 1.4'},{steps:[{task:'sp',engine:'remote'}]},{command:'run'}])assert.throws(()=>decode({...q,...change}));
});
test('Same geometry integrals reused, changed inputs invalidate them',()=>{
  const run=Chem.singlePoints(),a={atoms:water.atoms,method:'rhf'};
  assert.equal(run(a).diagnostics.integralCacheHit,false);
  const b={...a,method:'mp2'},cached=run(b);
  assert.equal(cached.diagnostics.integralCacheHit,true);near(cached.energy,Chem.run(b).energy);
  for(const next of [{tuning:{symmetry:'off'}},{basisSet:'3-21g'},{atoms:a.atoms.map((p,i)=>i?{...p,x:p.x+.05}:p)}]){
    const input={...a,...next},r=run(input);assert.equal(r.diagnostics.integralCacheHit,false);near(r.energy,Chem.run(input).energy);
  }
});
test('Coordinate math, dependency validation, rigid rotation',()=>{
  near(CellMath.value('+60',10),70);near(CellMath.value('-60',10),-60);near(CellMath.value('=OLD-60',10),-50);
  near(CellMath.value('=cos(RADIANS(60))'),.5);
  const m=CellMath.solve(water.atoms,{A1:'=3',A2:'=A1*2',A3:'=AVERAGE(A1:A2)'});
  near(m[2].x,4.5);
  const copy=CellMath.rotate(m,[0,1],'z',60);near(Molecule.distance(...copy),Molecule.distance(...m));assert.deepEqual(m[2],copy[2]);
  for(const text of ['=1/0','=OLD/(3-3)','=this.constructor()','=SUM(A1:A999)','=A2','=B99'])assert.throws(()=>CellMath.solve(m,{A1:text,A2:'=A1'}));
});
test('One-click jobs have fixed inputs, no stored settings, shell or network options',()=>{
  for(const code of Object.keys(QuickRun.samples))assert.ok(QuickRun.parse(code+'/rhf').plan);
  for(const code of ['C2H6O/rhf','H2/download','H2/rhf?key','H2/curve/curve','H2/https://a.com','H2/scan:1:2:0.1:12:400','protein/fetch','interface/NaCl/constructor','H2/sqd:9999999','../secret/rhf'])assert.throws(()=>QuickRun.parse(code),code);
  assert.equal(QuickRun.parse('C2H6O~1/rhf').type,'local');
  assert.equal(QuickRun.parse('C6H6/optfreq').auto,false);
  assert.equal(QuickRun.parse('interface/SrTiO3/LaAlO3').options.film,'LaAlO3');
  assert.equal(QuickRun.parse('protein/demo').type,'protein');
  for(const code of ['H2/curve','H2O/rhf/mp2','H2O/md','CH2O/photo','H2O/optfreq/mp2']){
    const info=QuickRun.parse(code);assert.ok(info.auto,code);
    const study=Research.run(info.plan);assert.ok(study.complete,JSON.stringify(study.rows.at(-1)).slice(-240));
    const {html,md}=Manuscript.draft(study,()=>'<svg></svg>');
    for(const draft of [html,md]){
      assert.ok(draft.includes('['+AetherCitation.parts.map((_,i)=>i+1).join(', ')+'] on the local CPU'));
      for(const [index,part] of AetherCitation.parts.entries())assert.ok(draft.includes('['+(index+1)+'] '+(draft===html?part.replaceAll('&','&amp;'):part)));
    }
    assert.doesNotMatch(html+md,/undefined|NaN|\[object Object\]/);assert.ok(html.includes('DRAFT'));
  }
});
