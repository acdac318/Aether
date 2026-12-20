'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const {cases}=require('../tools/validate-molecules.cjs');

// Construct different starting determinants without using an external solver.
for(const {id,input} of cases.filter(({id,input})=>id==='N2+'||id==='CH'&&input.method==='uhf')){
  test([id,input.method,input.basisSet,'recovers the same lab-frame state'].join(' '),()=>{
    const base=Chem.run(input), b=base.basis,n=b.length;
    assert.ok(base.stateSearch.frame.accepted);
    // CH lies on z: a quarter turn maps (px,py) to (-py,px).
    // N2+ lies on x: invert through its midpoint, with odd p parity.
    const perm=b.map(({axis},k)=>id==='N2+'?[(k+n/2)%n,axis===-1?1:-1]:
      axis===0?[k+1,-1]:axis===1?[k-1,1]:[k,1]);
    const matrices=base.restart.matrices.map(p=>perm.flatMap(([i,u])=>perm.map(([j,v])=>u*v*p[i*n+j])));
    const restart={...base.restart,matrices};
    const other=Chem.run({...input,restart,tuning:{stateSearch:'first'}});
    assert.ok(Math.abs(other.energy-base.energy)<1e-9);
    assert.ok(Math.max(...other.dipole.map((v,k)=>Math.abs(v-base.dipole[k])))>1e-3);
    const restored=Chem.run({...input,restart});
    assert.ok(restored.converged&&restored.stateSearch.frame.accepted);
    assert.equal(restored.diagnostics.guess,'spin-frame');
    assert.ok(Math.abs(restored.energy-base.energy)<1e-9);
    assert.ok(Math.abs(restored.spinSquared-base.spinSquared)<1e-6);
    for(const property of ['dipole','charges'])restored[property].forEach((x,i)=>
      assert.ok(Math.abs(x-base[property][i])<1e-7));
    restored.restart.matrices.forEach((p,s)=>p.forEach((x,k)=>
      assert.ok(Math.abs(x-base.restart.matrices[s][k])<1e-7)));
    if(id==='N2+'){
      const flipped=Chem.run({...input,atoms:input.atoms.slice().reverse()});
      flipped.charges.forEach((x,i)=>assert.ok(Math.abs(x-base.charges[1-i])<1e-7));
      flipped.dipole.forEach((x,i)=>assert.ok(Math.abs(x-base.dipole[i])<1e-7));
    }
  });
}
test('point charges disable the isolated diatomic spin convention',()=>{
  const {input}=cases.find(r=>r.id==='CH'&&r.input.method==='uhf');
  const r=Chem.run({...input,pointCharges:[{x:2,y:.25,z:0,q:.12}]});
  assert.ok(r.converged);
  assert.equal(r.stateSearch.frame,undefined);
});

for (const {input} of cases.filter(t=>t.id==='ONO' && t.input.method==='uhf')){
  test('NO2 follows a downhill orbital mode and retains both spin models · '+input.basisSet,()=>{
    const first=Chem.run({...input,tuning:{stateSearch:'first'}});
    const point=Chem.run(input);
    const s=point.stateSearch;
    assert.ok(first.converged && point.converged);
    assert.ok(Math.abs(s.first.energy-first.energy)<1e-9);
    assert.ok(s.checks[0].curvatureHa<-.05 && s.checks.at(-1).curvatureHa>.01);
    assert.ok(s.accepted>=1 && first.energy-point.energy>.003);
    assert.equal(s.status,'no_negative_mode_found');
    assert.ok(point.spinSquared>1);
    const ro=Chem.run({...input,method:'rohf'});
    assert.ok(ro.converged && point.spinPureReference.converged);
    assert.ok(Math.abs(ro.spinSquared-.75)<1e-9);
    assert.equal(point.spinPureReference.stateSearch.status,'no_negative_mode_found');
    assert.ok(Math.abs(point.spinPureReference.energy-ro.energy)<1e-9);
    const rotated=input.atoms.map(({el,x,y,z})=>({el,x:1+.6*x-.8*y,y:z-1,z:.8*x+.6*y})).reverse();
    for(const variant of [{restart:first.restart},{atoms:rotated}]){
      const other=Chem.run({...input,...variant});
      assert.ok(other.converged);
      assert.ok(Math.abs(other.energy-point.energy)<1e-8,JSON.stringify([other.energy,point.energy]));
      assert.ok(Math.abs(other.spinSquared-point.spinSquared)<1e-6);
    }
  });
}
