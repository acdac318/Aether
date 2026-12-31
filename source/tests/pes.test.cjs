'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
for(const m of ['model','chem','fields','pes'])require('../src/'+m+'.js');
const water=[{el:'O',x:0,y:0,z:0},{el:'H',x:.757,y:.587,z:0},{el:'H',x:-.757,y:.587,z:0}];
const axis=(pair,steps=3)=>({pair,lo:.8,hi:1.2,steps});
const distance=Molecule.distance;
const close=(a,b,tol=1e-10)=>assert.ok(Math.abs(a-b)<tol,a+' vs '+b);
test('analytic S/P intergeometry overlap, orthogonality and phase inversion',()=>{
  const r=PES.run({atoms:water,axes:[axis([0,1])],basisSet:'3-21g'});
  const {basis,orbitals}=r.points[0];
  for(const [i,a] of orbitals.entries())for(const [j,b] of orbitals.entries())
    close(PES.moOverlap(basis,a.coefficients,basis,b.coefficients),i===j?1:0,1e-7);
  const original=PES.report(r,{kind:'mo',orbital:'homo',size:31});
  const idx=original.points[1].mo.number-1;
  r.points[1].orbitals[idx].coefficients=r.points[1].orbitals[idx].coefficients.map(x=>-x);
  const inverted=PES.report(r,{kind:'mo',orbital:'homo',size:31});
  assert.equal(original.points[1].mo.sign,-inverted.points[1].mo.sign);
  assert.ok(inverted.points[1].mo.overlap>.9);
  for(const [i,p] of inverted.points.entries())assert.deepEqual(p.field,original.points[i].field);
  assert.match(PES.csv(inverted),/absolute_overlap/);
});
test('density difference compares common positions, with exact zero at the reference',()=>{
  const r=PES.run({atoms:water,axes:[axis([0,1])]});
  const d=PES.report(r,{kind:'difference',size:39,reference:1});
  const rho=PES.report(r,{kind:'density',size:39});
  assert.equal(d.reference,1);assert.ok(d.points[1].field.every(v=>v===0));
  for(const [i,v] of d.points[2].field.entries())close(v,rho.points[2].field[i]-rho.points[1].field[i],1e-5);
  assert.throws(()=>PES.report(r,{kind:'difference',reference:99}),/converged reference/);
  const grid=PES.differenceGrid(r.points[2],r.points[1],'draft');
  const mesh=Fields.isoSurface(grid,[0,0,0],.01);
  for(const sign of [-1,1])assert.ok(mesh.points.some((v,i)=>i%7===6&&v===sign));
  assert.ok(PES.differenceGrid(r.points[1],r.points[1],'draft').field.every(v=>v===0));
  assert.match(PES.csv(d),/density_reference_point/);
});
test('difference evaluates each valid grid once and subtracts before display rounding',()=>{
  const scan=PES.run({atoms:water,axes:[axis([0,1],5)]}),size=25,reference=3;
  scan.points[2].error='unconverged';
  const saved=globalThis.Chem, counts=Array(5).fill(0);
  try{
    globalThis.Chem={...saved,makeDensityEvaluator(basis){
      const i=scan.points.findIndex(p=>p.basis===basis);
      return ()=>{counts[i]++;return 1+i*2**-30};
    }};
    for(const angle of [0,23]){
      counts.fill(0);
      const result=PES.report(scan,{kind:'difference',reference,size,angle});
      assert.deepEqual(counts,[625,625,0,625,625]);
      for(const p of result.points){
        if(p.error)assert.equal(p.field,undefined);
        else assert.ok(p.field.every(v=>v===(p.index-reference)*2**-30));
      }
    }
  }finally{globalThis.Chem=saved}
});
test('shared-pivot rigid 2D distance scan satisfies every coordinate simultaneously',()=>{
  const plan=PES.prepare({atoms:water,axes:[axis([1,0]),axis([0,2])]});
  assert.deepEqual(plan.order,[0,1,2,5,4,3,6,7,8]);
  for(let i=0;i<9;i++){
    const p=PES.point(plan,i);assert.deepEqual(p.atoms[0],water[0]);
    close(distance(p.atoms[0],p.atoms[1]),.8+i%3*.2);
    close(distance(p.atoms[0],p.atoms[2]),.8+Math.floor(i/3)*.2);
  }
});
test('nested disjoint edges preserve the fixed link, cycles use a terminal atom',()=>{
  const atoms=[0,1,2,3].map(x=>({el:'C',x,y:.1,z:0}));
  const s=PES.prepare({atoms,links:[[0,1],[1,2],[2,3]],axes:[axis([0,1]),axis([2,3])]});
  for(const i of s.order){
    const p=PES.point(s,i);
    close(distance(p.atoms[1],p.atoms[2]),1);
    close(distance(p.atoms[0],p.atoms[1]),p.distances[0]);
    close(distance(p.atoms[2],p.atoms[3]),p.distances[1]);
  }
  const r=PES.prepare({atoms,links:[[0,1],[1,2],[2,0]],axes:[axis([0,1]),axis([0,2])]});
  assert.ok(r.axes.every(a=>a.ring&&a.move.length===1));r.order.forEach(i=>PES.point(r,i));
});
test('energies, contour input, slice density, signed MO and ESP agree with the standalone evaluators',()=>{
  const r=PES.run({atoms:water,axes:[axis([0,1]),axis([0,2])],method:'rhf'});
  assert.equal(r.best,4);assert.equal(r.points.length,9);assert.equal(r.points[4].delta,0);
  close(r.points[2].energy,r.points[6].energy,1e-8);
  const independent=Chem.run({atoms:r.points[3].atoms,method:'rhf'});
  close(r.points[3].energy,independent.energy);
  for(const kind of ['density','esp','mo']){
    const data=PES.report(r,{kind,size:39});
    const p=data.points[3],pos=PES.coordinates(data.plane,14/38,1-7/38),field=p.field[7*39+14];
    assert.ok(p.field instanceof Float32Array);assert.ok(!p.basis);assert.ok(!p.orbitals);
    const expected=kind==='density'?Chem.makeDensityEvaluator(independent.basis,independent.orbitals)(...pos):
      kind==='esp'?Chem.makePotentialEvaluator({...independent,atoms:p.atoms})(...pos):
      Chem.evaluate(independent.basis,independent.orbitals[p.mo.number-1].coefficients,...pos)*p.mo.sign;
    close(field,expected,1e-6);
    if(kind==='mo'){assert.ok(Math.max(...p.field)>.05);assert.ok(Math.min(...p.field)<-.05)}
    assert.equal(PES.csv(data).trim().split('\n').length,10);
  }
});
test('1D H2 reference and rejection of degenerate axes and oversized grids',()=>{
  const atoms=[{el:'H',x:0,y:0,z:0},{el:'H',x:.74,y:0,z:0}];
  const r=PES.run({atoms,axes:[{pair:[0,1],lo:.54,hi:.94,steps:3}]});
  close(r.points[1].energy,-1.1167593074,1e-6);
  const field=PES.report(r,{kind:'mo',orbital:'lumo',angle:90,size:32});
  assert.equal(field.points[1].mo.number,2);
  assert.throws(()=>PES.report(r,{kind:'mo',orbital:3}));
  assert.throws(()=>PES.prepare({atoms,axes:[axis([0,1]),axis([1,0])]}));
  assert.throws(()=>PES.prepare({atoms:water,axes:[axis([0,1],16),axis([0,2],16)]}));
  assert.throws(()=>PES.prepare({atoms,axes:[axis([0,0])]}));
});
