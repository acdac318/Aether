'use strict';
// This suite checks the Japanese diagnostics emitted by the workspace.
globalThis.interfaceLanguage='ja';
const {test}=require('node:test');
const assert=require('node:assert/strict');
require('../src/model.js');
require('../src/chem.js');
const xyz=lines=>Molecule.parseXYZ(lines.replaceAll(';','\n')).atoms;
const near=(value,expected,tol=1e-8)=>assert.ok(Math.abs(value-expected)<=tol,
  value+' differs from '+expected+' by more than '+tol);
const water=xyz('O 0 0 0; H 0 -.757 .587; H 0 .757 .587');
const oxygen=xyz('O 0 0 0; O 0 0 1.208');
// Independent reference values from PySCF 2.14.0, unpolarized Pople series,
// molecular coordinates in Å, conv_tol=1e-10 to 1e-13. See docs/chemistry.md.
test('toluene exceeds the old 36-function cap and agrees with PySCF RHF and frozen-core MP2',()=>{
  const atoms=xyz('C 1.396 0 0;C 0.698 1.2089715 0;C -0.698 1.2089715 0;C -1.396 0 0;C -0.698 -1.2089715 0;C 0.698 -1.2089715 0;C 2.9 0 0;H 1.239 2.146011 0;H -1.239 2.146011 0;H -2.478 0 0;H -1.239 -2.146011 0;H 1.239 -2.146011 0;H 3.264 1.028 0;H 3.264 -0.514 0.890274;H 3.264 -0.514 -0.890274');
  const r=Chem.run({atoms,method:'mp2',frozenCore:true});
  assert.equal(r.basis.length,43);
  assert.equal(r.electrons,50);
  assert.equal(r.frozenCore,7);
  near(r.scfEnergy,-266.4739472590182,1e-9);
  near(r.energy,-266.87333853980545,3e-8);
  near(r.sameSpinEnergy,-.07746532801429,3e-8);
  near(r.oppositeSpinEnergy,-.32192595277295,3e-8);
});
test('H through Ar and split valence basis dimensions',()=>{
  for (const [z,el] of Object.entries(Object.keys(Chem.atomicNumbers))) {
    const expected=+z<2?[1,2,2]:+z<10?[5,9,9]:[9,13,13];
    assert.deepEqual(Chem.basisSets.map(b=>Chem.countBasis([{el}],b)),expected);
  }
  assert.equal(Chem.maxBasis,64);
  assert.throws(()=>Chem.run({atoms:water,basisSet:'6-31g*'}),/基底/);
});
test('SCS-MP2 spin components, frozen core and total energies for water',()=>{
  const ref=[
    ['sto-3g',-74.96306312972914,-.03344512734058,-.00202200431698,-75.00387128397682],
    ['3-21g',-75.5854013693264,-.0934200108117,-.02721900264533,-75.70657838318222],
    ['6-31g',-75.98394849810573,-.0979835860304,-.02984790974782,-76.11147810459144]
  ];
  for(const [basisSet,scf,os,ss,total] of ref) {
    const r=Chem.run({atoms:water,method:'scs-mp2',basisSet,frozenCore:1});
    near(r.scfEnergy,scf);
    near(r.oppositeSpinEnergy,os);
    near(r.sameSpinEnergy,ss);
    near(r.energy,total);
    near(r.correlationEnergy,ss/3+1.2*os);
  }
  const all=Chem.run({atoms:water,method:'mp2',basisSet:'6-31g'});
  near(all.energy,-76.11281709251867,2e-8);
  assert.throws(()=>Chem.run({atoms:water,method:'mp2',frozenCore:5}),/凍結/);
});
test('third-period frozen cores and ionic bonding',()=>{
  const hcl=xyz('H 0 0 0; Cl 0 0 1.275'),salt=xyz('Na 0 0 0; Cl 0 0 2.36');
  for (const [basisSet,mp2,hf] of [
    ['sto-3g',-455.1476490228312,-614.5242273941117],
    ['3-21g',-457.9212524495074,-618.2426991809581],
    ['6-31g',-460.08486076927187,-621.3908583915286]
  ]) {
    const r=Chem.run({atoms:hcl,basisSet,method:'mp2',frozenCore:true});
    assert.equal(r.frozenCore,5);
    near(r.energy,mp2);
    near(Chem.run({atoms:salt,basisSet}).energy,hf);
  }
});
test('UHF energies, spin contamination, alpha/beta counts and Mulliken populations',()=>{
  for(const [coords,multiplicity,basisSet,energy,s2] of [
    ['H 0 0 0',2,'sto-3g',-.46658184955727533,.75],
    ['O 0 0 0; H 0 0 .97',2,'sto-3g',-74.36266919476725,.7532619427],
    ['N 0 0 0;H 0 0 1;H 0 1 0',2,'3-21g',-55.234662767521144,.75605293],
    ['C 0 0 0;H 1.08 0 0;H -.54 .9353 0;H -.54 -.9353 0',2,'6-31g',-39.546514242301164,.76199166],
    ['O 0 0 0; O 0 0 1.208',3,'6-31g',-149.54555367096356,2.03346831],
    ['H 0 0 0; H 0 0 3',1,'sto-3g',-.9332846583338112,.99859072]
  ]) {
    const r=Chem.run({atoms:xyz(coords),method:'uhf',multiplicity,basisSet});
    near(r.energy,energy);
    near(r.spinSquared,s2,1e-5);
    near(r.spinPopulations.reduce((s,v)=>s+v,0),multiplicity-1);
    near(r.charges.reduce((s,v)=>s+v,0),0);
    assert.equal(r.orbitals.length,2*r.basis.length);
    assert.equal(r.nAlpha,r.orbitals.filter(o=>o.spin==='alpha'&&o.occupation).length);
    assert.equal(r.nBeta,r.orbitals.filter(o=>o.spin==='beta'&&o.occupation).length);
  }
  assert.throws(()=>Chem.run({atoms:oxygen,method:'uhf',multiplicity:2}),/電子数/);
});
test('AO, spin and exact Coulomb fields match PySCF eval_gto and int1e_rinv',()=>{
  const point=[.21,.26,-.13];
  for(const [atoms,method,multiplicity,basisSet,rho,spin,esp] of [
    [water,'rhf',1,'6-31g',.803183708944855,0,2.8902249916258285],
    [oxygen,'uhf',3,'sto-3g',.8654756280790633,.1926928452104222,2.8987009842087588]
  ]) {
    // The original PySCF off-axis triplet data here are for the first
    // stationary point. Keep testing that state as well as the lower one.
    const {basis,orbitals}=Chem.run({atoms,method,multiplicity,basisSet,tuning:{stateSearch:'first'}});
    near(Chem.density(basis,orbitals,...point),rho);
    near(Chem.spinDensity(basis,orbitals,...point),spin);
    near(Chem.makeDensityEvaluator(basis,orbitals)(...point),rho);
    near(Chem.makeDensityEvaluator(basis,orbitals,true)(...point),spin);
    const V=Chem.makePotentialEvaluator({atoms,basis,orbitals});
    near(V(...point),esp);
    assert.equal(V(0,0,0),Infinity);
  }
});
test('automatic O2 triplet search agrees with independent PySCF stability search on the bond axis',()=>{
  // PySCF 2.15.1, dense internal Hessian, 1.208 Å. The lower solution
  // breaks cylindrical symmetry. A point on the axis is azimuth invariant.
  const r=Chem.run({atoms:oxygen,method:'uhf',multiplicity:3,basisSet:'sto-3g'});
  assert.ok(r.stateSearch.checks[0].curvatureHa<-.06);
  assert.ok(r.stateSearch.accepted>0);
  near(r.energy,-147.63529635197335,1e-9);
  near(r.spinSquared,2.003324690828168);
  const q=[0,0,-.13];
  near(Chem.density(r.basis,r.orbitals,...q),7.099182778837735);
  near(Chem.spinDensity(r.basis,r.orbitals,...q),-.0025451394016583412);
  near(Chem.makePotentialEvaluator({atoms:oxygen,basis:r.basis,orbitals:r.orbitals})(...q),18.427040646032072);
});
test('AO integrals in row-major chemist order agree with PySCF',()=>{
  const m=Chem.integrals({atoms:water,basisSet:'6-31g'}),n=m.n;
  assert.equal(n,13);
  for(const [key,first,second,norm] of [
    ['overlap',1,.23368990605916293,4.947021594294716],
    ['kinetic',29.540139797820466,-2.185402729908697,30.80311456242057],
    ['attraction',-62.586042727017414,-5.182033919920141,74.67449991853063],
    ['eri',4.78044570811138,.598378451450974,16.098810157526177]
  ]) {
    near(m[key][0],first); near(m[key][1],second);
    near(Math.sqrt(m[key].reduce((s,v)=>s+v*v,0)),norm);
  }
  near(m.core[2],m.kinetic[2]+m.attraction[2]);
  assert.equal(m.eri.length,n**4);
  near(m.eri[1],m.eri[n**3]);
  near(m.eri[1],Chem.run({atoms:water,basisSet:'6-31g',includeIntegrals:true}).integrals.eri[1]);
});
test('serialized RHF and UHF restarts, geometry changes and incompatibility checks',()=>{
  for(const [atoms,method,multiplicity] of [[water,'rhf',1],[oxygen,'uhf',3]]) {
    const input={atoms,method,multiplicity};
    const start=Chem.run(input),restart=JSON.parse(JSON.stringify(start.restart));
    const resumed=Chem.run({...input,restart});
    near(resumed.energy,start.energy);
    assert.ok(resumed.iterations<start.iterations);
    const moved=atoms.map((a,i)=>({...a,z:a.z+.01*i}));
    near(Chem.run({...input,atoms:moved,restart}).energy,Chem.run({...input,atoms:moved}).energy);
    assert.throws(()=>Chem.run({...input,basisSet:'6-31g',restart}),/再開/);
    restart.matrices[0][1]=Infinity;
    assert.throws(()=>Chem.run({...input,restart}),/再開/);
  }
});
test('exchange-only RKS energies and potentials agree with PySCF level-5 grids',()=>{
  // dft.RKS(mol), xc = 'LDA_X,', grids.level = 5, conv_tol = 1e-12.
  // Angular and radial quadrature rules differ, so compare with a grid tolerance.
  const hydrogen=xyz('H 0 0 0;H 0 0 .74');
  for(const [atoms,basisSet,energy,exchange,homo,tol] of [
    [hydrogen,'sto-3g',-1.025008126439376,-.5830047458573987,-.2924677635886787,1e-8],
    [water,'6-31g',-75.15382611692668,-8.093173297498156,-.17731038791510256,5e-7],
    [xyz('H 0 0 0;Cl 0 0 1.275'),'sto-3g',-452.82153954519,-25.603552071036248,-.15395852409188232,1e-6]
  ]) {
    const r=Chem.run({atoms,basisSet,method:'lda'});
    assert.equal(r.functional,'LDA_X');
    assert.equal(r.correlationEnergy,null);
    assert.equal(r.scfEnergy,r.energy);
    near(r.energy,energy,tol);
    near(r.exchangeEnergy,exchange,tol);
    near(r.orbitals[r.nAlpha-1].energy,homo,tol);
    near(r.gridElectrons,r.electrons,tol);
    assert.ok(r.gridPoints>1000);
  }
  assert.throws(()=>Chem.run({atoms:oxygen,method:'lda',multiplicity:3}),/一重項/);
  assert.throws(()=>Chem.run({atoms:xyz('Na 0 0 0;Cl 0 0 2.36'),basisSet:'6-31g',method:'lda'}),/24/);
  assert.throws(()=>Chem.run({atoms:hydrogen,method:'lda',restart:Chem.run({atoms:hydrogen}).restart}),/再開/);
});
