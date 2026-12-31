// node --test tests/aether-core.test.cjs
'use strict';
const test=require('node:test'),assert=require('node:assert/strict'),path=require('node:path');
const src=path.resolve(__dirname,'../src');
for(const n of ['model','scf-rules','molecular-symmetry','rust-kernels','chem','basis-catalog','aether-core','internal-opt','dynamics','md','excited','browser-neo'])require(path.join(src,n+'.js'));
const get=n=>Molecule.library.find(m=>m.name===n).atoms.map(a=>({...a}));
const near=(a,b,t)=>assert.ok(Math.abs(a-b)<t,a+' vs '+b);
const scale=(d,f)=>d.map(v=>v*f);
test('The standalone Wasm decoder also works without native Base64 support',()=>{
  const vm=require('node:vm'),fs=require('node:fs');
  const context=vm.createContext({atob,Chem,BasisCatalog});
  vm.runInContext('Uint8Array.fromBase64=undefined;',context);
  vm.runInContext(fs.readFileSync(path.join(src,'aether-core.js'),'utf8'),context);
  const q={atoms:get('Water'),basisSet:'6-31g'};
  const a=context.AetherCore.point(q),b=AetherCore.point(q);
  assert.equal(a.energy,b.energy);
  assert.deepEqual(Array.from(a.gradient),Array.from(b.gradient));
});
test('RHF energies match chem.js',()=>{
  for(const [n,b] of [['Hydrogen','sto-3g'],['Water','6-31g'],['Ethanol','sto-3g'],['Carbon dioxide','3-21g']]){
    const input={atoms:get(n),basisSet:b};near(Chem.run(input).energy,AetherCore.point(input).energy,1e-9);
  }
});
test('J, K and orbital transformation agree with the dense integrals of chem.js',()=>{
  const input={atoms:get('Water'),basisSet:'6-31g'},dense=Chem.integrals(input),core=AetherCore.open(input),n=core.n;
  const D=Float64Array.from({length:n*n},(_,i)=>Math.sin(i*1.7)),J=new Float64Array(n*n),K=new Float64Array(n*n);
  for(let a=0;a<n;a++)for(let b=0;b<n;b++)for(let c=0;c<n;c++)for(let d=0;d<n;d++){const x=dense.eri[((a*n+b)*n+c)*n+d];J[a*n+b]+=x*D[c*n+d];K[a*n+c]+=x*D[b*n+d]}
  for(const tolerance of [0,1e-9,-1]){
    core.store(tolerance);const r=core.jk([D]);
    for(let i=0;i<n*n;i++){near(r.J[0][i],J[i],2e-7);near(r.K[0][i],K[i],2e-7)}
  }
  core.store(0);
  const unit=Float64Array.from({length:n*n},(_,i)=>+(i%(n+1)===0)),all=core.transform(unit,unit,unit,unit);
  for(let i=0;i<all.length;i+=7)near(all[i],dense.eri[i],1e-10);
  core.close();
});
test('gradients of every method match central differences',()=>{
  for(const spec of [{method:'rhf',basisSet:'6-31g*'},{method:'uhf',basisSet:'6-31g',charge:1,multiplicity:2},{method:'mp2',basisSet:'6-31g'},{method:'scs-mp2',basisSet:'sto-3g'},
    {method:'pbe0',basisSet:'6-31g*'},{method:'b3lyp',basisSet:'6-31g'},{method:'lda',basisSet:'sto-3g'},{method:'cis',basisSet:'6-31g',state:1},{method:'cis',basisSet:'6-31g',state:1,triplet:true},
    {quantum:[{atom:2,isotope:'H'}],basisSet:'6-31g'},{quantum:[{atom:2,isotope:'D'},{atom:3}],basisSet:'6-31g'}]){
    const atoms=get('Formaldehyde'),input={...spec,tolerance:1e-10,gradientCutoff:1e-12},h=1e-3;
    atoms[1].y+=.03;
    const g=AetherCore.point({...input,atoms}).gradient,name=JSON.stringify(spec);
    for(const i of [1,2]){
      const e=d=>AetherCore.point({...input,atoms:atoms.map((a,k)=>k===i?{...a,y:a.y+d}:a),gradient:false}).energy;
      const fd=(e(-2*h)-8*e(-h)+8*e(h)-e(2*h))/(12*h);
      assert.ok(Math.abs(fd-g[3*i+1])<3e-6,name+' '+(fd-g[3*i+1]));
    }
    for(let k=0;k<3;k++)near(g.reduce((s,v,i)=>s+(i%3===k?v:0),0),0,1e-7);
  }
});
test('NEO-HF matches the records of browser-neo',()=>{
  const {s,p}=BrowserNEO.basis,atom=get('Water').findIndex(a=>a.el==='H');
  for(const [isotope,e] of [['H',-75.9458365695],['D',-75.95722676884]])near(AetherCore.point({atoms:get('Water'),basisSet:'6-31g',quantum:[{atom,isotope,basis:{s,p}}]}).energy,e,2e-9);
});
test('Projected NEO guesses survive Wasm growth across larger calculations',()=>{
  const vm=require('node:vm'),fs=require('node:fs');
  const ctx=vm.createContext({atob,Chem,BasisCatalog});
  vm.runInContext(fs.readFileSync(path.join(src,'aether-core.js'),'utf8'),ctx);
  const {s,p}=BrowserNEO.basis;
  const basis={s,p,d:[10.524,19.016]};
  const first={atoms:get('Hydrogen fluoride'),quantum:[{atom:1,basis:{s,p}}]};
  const water={atoms:get('Water'),quantum:[{atom:1,basis}]};
  const hdo={...water,quantum:[...water.quantum,{atom:2,isotope:'D',basis}]};
  for(const input of [first,water,hdo]){
    const r=ctx.AetherCore.point({...input,basisSet:'6-31g',screening:1e-14,tolerance:1e-10,gradientCutoff:1e-12});
    assert.ok(r.converged&&Number.isFinite(r.energy)&&r.gradient.every(Number.isFinite));
  }
});
test('J retains nuclear self integrals while the coupled map excludes them',()=>{
  const {s,p}=BrowserNEO.basis;
  for(const [name,isotope,energy] of [['Hydrogen fluoride','H',-99.94794185244322],['Water','D',-75.95722676884]]){
    const atoms=get(name),atom=atoms.findIndex(a=>a.el==='H');
    const c=AetherCore.open({atoms,basisSet:'6-31g',quantum:[{atom,isotope,basis:{s,p}}]});
    try{
      const r=c.neo({tolerance:1e-10});
      near(r.energy,energy,2e-9);
      const d=new Float64Array(c.n*c.n),ii=c.electrons*(c.n+1);
      d[ii]=1;
      const {J}=c.jk([d],{symmetric:true,exchange:false});
      assert.ok(J[0][ii]>0);
      assert.deepEqual(c.neo({tolerance:1e-10}),r);
    }finally{c.close()}
  }
});
test('compressed integrals give the packed energy',()=>{
  const input={atoms:get('Ethanol'),basisSet:'6-31g'},a=AetherCore.point(input),b=AetherCore.point({...input,compress:true});
  near(a.energy,b.energy,1e-10);assert.ok(b.integralBytes<a.integralBytes/3);
});
test('optimisation, frequencies and constraints',()=>{
  const r=Dynamics.run({atoms:get('Water'),basisSet:'6-31g',task:'optfreq'});
  assert.equal(r.converged,true);near(r.energy,-75.9853591764,2e-9);assert.ok(r.evaluations<20&&r.frequencies.every(v=>v>0));
  const c=Dynamics.run({atoms:get('Ethanol'),task:'opt',fixed:[0],distances:[{i:1,j:2,value:1.5}],maxSteps:60}),[a,b,d]=c.atoms,s=get('Ethanol')[0];
  assert.equal(c.converged,true);near(Math.hypot(b.x-d.x,b.y-d.y,b.z-d.z),1.5,1e-6);near(a.x,s.x,1e-9);
});
test('reject inconsistent nuclear sites, spin, orbitals and matrix dimensions',()=>{
  const atoms=get('Water'),atom=atoms.findIndex(a=>a.el==='H');
  for(const quantum of [[{atom},{atom}],[{atom,isotope:'invalid'}],[{atom:atoms.length}]])
    assert.throws(()=>AetherCore.point({atoms,quantum}));
  const c=AetherCore.open({atoms});
  try{
    assert.throws(()=>c.run({multiplicity:2}));
    assert.throws(()=>c.run({method:'pbe',grid:5}));
    assert.throws(()=>c.run({method:'mp2',frozenCore:true}));
    assert.throws(()=>AetherCore.point({atoms,quantum:[{atom}],method:'pbe0'}));
    assert.throws(()=>c.run({method:'cis',roots:1,state:2}));
    assert.throws(()=>c.run({orbitals:[[1]]}));
    assert.throws(()=>c.jk([new Float64Array(c.n)]));
    assert.throws(()=>c.transform([1],[1]));
    assert.throws(()=>AetherCore.eigh([0],2));
  }finally{c.close()}
});
