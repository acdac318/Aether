'use strict';
// This suite checks the Japanese diagnostics emitted by the workspace.
globalThis.interfaceLanguage='ja';
const test = require('node:test');
const assert = require('node:assert/strict');
require('../src/chem.js');
require('../src/model.js');
const {run, evaluate} = globalThis.Chem;
const atom = (el, x=0, y=0, z=0) => ({el,x,y,z});
const h2 = [atom('H',-.37), atom('H',.37)];
const water = [atom('O'), atom('H',0,-.757,.587), atom('H',0,.757,.587)];

function near(actual, expected, tolerance = 1e-8) {
  assert.ok(Math.abs(actual-expected) <= tolerance, actual + ' differs from ' + expected + ' by more than ' + tolerance);
}

test('H₂ RHF, occupation, σ bonding and σ* node', () => {
  // https://pnnl.github.io/NWQLib/api/algorithms/gcim/ (R = 0.74 Å).
  const r = run({atoms:h2});
  near(r.energy, -1.116759, 5e-7);
  near(r.energy, r.scfEnergy, 0);
  assert.equal(r.correlationEnergy, null);
  near(r.nuclearEnergy, 0.529177210544 / 0.74, 1e-12);
  near(r.dipoleDebye, 0);
  assert.deepEqual(r.orbitals.map(o => o.occupation), [2,0]);
  const mo = (n,x) => evaluate(r.basis,r.orbitals[n].coefficients,x,0,0);
  near(mo(0,.37), mo(0,-.37));
  assert.ok(Math.abs(mo(0,0)) > 0.1);
  near(mo(1,.37), -mo(1,-.37));
  near(mo(1,0), 0);
});

test('MolSSI water RHF benchmark, true SCF trace and MP2 total', () => {
  // https://molssi.github.io/molssi-hub/compchem/pyscf_example.html
  const events = [], atoms = [atom('O'),atom('H',0,1),atom('H',0,0,1)];
  const r = run({atoms, method:'mp2'}, event => events.push(event));
  near(r.scfEnergy, -74.9611711378677, 1e-9);
  near(r.energy, -75.00308450473943);
  near(r.energy, r.electronicEnergy+r.nuclearEnergy, 1e-12);
  near(r.energy, r.scfEnergy+r.correlationEnergy, 1e-12);
  assert.equal(r.iterations, events.length);
  assert.equal(events[0].delta, null);
  assert.deepEqual(r.energies, events.map(e => e.energy));
  assert.equal(r.energies.at(-1), r.scfEnergy);
  assert.equal(events.at(-1).iteration,r.iterations);
  assert.ok(Math.abs(events.at(-1).delta) < 1e-10);
  assert.ok(r.converged);
});

test('RHF orbital samples, Mulliken populations and dipole match PySCF 2.14.0', () => {
  const r = JSON.parse(JSON.stringify(run({atoms:water})));
  near(r.energy,-74.96306312972914,1e-9);
  near(r.charges[0],-0.3655097694430989);
  near(r.charges[1],0.1827548847215491);
  near(r.charges[2],r.charges[1]);
  near(r.dipole[0],0);
  near(r.dipole[1],0);
  near(r.dipole[2],1.7255138500937086,1e-6);
  near(r.dipoleDebye, r.dipole[2]);
  const eps = [-20.2419669721,-1.2681610476,-.6173854403,-.4531532824,-.3912742190,.6051359610,.7412409353];
  // Absolute values from m.eval_gto('GTOval',points) @ mf.mo_coeff at ±x.
  // A global sign per orbital does not affect the wavefunction density.
  const amplitude = [.0740847062,.2821544713,.2998038635,.3279450424,.3658712913,.0385607500,.4012513793];
  r.orbitals.forEach((mo,k) => {
    near(mo.energy,eps[k],1e-7);
    const a = evaluate(r.basis,mo.coefficients,.21,.26,-.13);
    const b = evaluate(r.basis,mo.coefficients,-.21,.26,-.13);
    near(Math.abs(a),amplitude[k],1e-7);
    near(a, k === 4 ? -b : b);
  });
});

test('translation, general rotation and permutation preserve energy and neutral dipole magnitude', () => {
  const atoms = water.map(({el,x,y,z}) => atom(el,
    1.23 + (x-2*y+2*z)/3, -3.41+(2*x+2*y+z)/3, 0.13+(-2*x+y+2*z)/3)).reverse();
  const a = run({atoms:water, method:'mp2'}), b = run({atoms, method:'mp2'});
  near(a.scfEnergy,b.scfEnergy,1e-10);
  near(a.correlationEnergy,b.correlationEnergy,1e-9);
  near(a.dipoleDebye,b.dipoleDebye);
  a.charges.forEach((q,k) => near(q,b.charges[2-k]));
});

// The 12 numerical references below were generated independently with
// PySCF 2.14.0, conv_tol=1e-13, using the XYZ coordinates in model.js.
// Each pair is the RHF total and the all-electron RMP2 correlation correction.
const reference = {
  'Ethanol': [-152.12869704211653,-.1375027860797187],
  'Water': [-74.96299161474917,-.03552813378187957],
  'Hydrogen': [-1.1167593073964253,-.01313807358953297],
  'Methane': [-39.72672424094055,-.056507405581542866],
  'Ammonia': [-55.45382293390564,-.046991364859462224],
  'Carbon dioxide': [-185.06469568222175,-.1995082583812966],
  'Ethylene': [-77.07217838871921,-.12356534170799449],
  'Formaldehyde': [-112.35399270165065,-.11669901833279538],
  'Hydrogen fluoride': [-98.57077998601423,-.017344318160023766],
  'Nitrogen': [-107.49597503059042,-.1541985647265082],
  'Methanol': [-113.54334349497165,-.08695177228607226],
  'Benzene': [-227.89074491418316,-.350614964172424]
};
for (const [name,[rhf,corr]] of Object.entries(reference)) {
  test(name + ' matches independent RHF and MP2 results', () => {
    const m = Molecule.library.find(item => item.name === name);
    assert.ok(m, 'Missing sample ' + name);
    const r = run({...m,method:'mp2'});
    near(r.scfEnergy,rhf,1e-9);
    near(r.correlationEnergy,corr);
    near(r.energy,rhf+corr);
    near(r.charges.reduce((a,b)=>a+b,0),m.charge);
    assert.equal(r.orbitals.reduce((s,o)=>s+o.occupation,0),r.electrons);
    assert.equal(r.orbitals.length,r.basis.length);
  });
}

test('CO closed-shell correlation and charge sign', () => {
  const r = run({atoms:[atom('C'),atom('O',1.128)],method:'mp2'});
  near(r.scfEnergy,-111.22455869560959,1e-9);
  near(r.correlationEnergy,-.12852254442251146);
  assert.ok(r.charges[0] > 0 && r.charges[1] < 0);
});

test('ionic electron counting and additional H–Ne elements', () => {
  for (const [el,charge] of [['H',-1],['He',0],['Li',1],['Be',0],['B',1],['Ne',0]]) {
    const r = run({atoms:[atom(el)],charge});
    near(r.charges[0],charge);
    near(r.dipoleDebye,0);
  }
});

test('invalid, unsupported, and unconverged input cannot masquerade as results', () => {
  assert.throws(()=>run({atoms:h2,method:'DFT'}),/RHF/);
  assert.throws(()=>run({atoms:[]}),/原子/);
  assert.throws(()=>run({atoms:[atom('H')]}),/電子数/);
  assert.throws(()=>run({atoms:[atom('H'),atom('H')]}),/間隔/);
  assert.throws(()=>run({atoms:[atom('He',NaN)]}),/座標/);
  assert.throws(()=>run({atoms:[atom('Fe')]}),/未対応/);
  assert.throws(()=>run({atoms:h2,charge:0.5}),/整数/);
  assert.throws(()=>run({atoms:h2,multiplicity:3}),/一重項/);
  assert.throws(()=>run({atoms:Array.from({length:14},(_,i)=>atom('C',i)),method:'mp2'}),/上限/);
  assert.throws(()=>run({atoms:Array.from({length:22},(_,i)=>atom('C',i))}),/上限/);
  assert.throws(()=>run({atoms:water,maxIterations:1}),/収束/);
  assert.throws(()=>run({atoms:[atom('He')],method:'mp2'}),/空軌道/);
});

test('custom correction retains the RHF baseline, uppercase MP2 selects the correlated energy', () => {
  const baseline = run({atoms:h2,method:'custom',custom:{type:'correction'}});
  const correlated = run({atoms:h2,method:'MP2'});
  near(baseline.energy,correlated.scfEnergy,1e-12);
  assert.ok(correlated.energy < baseline.energy);
});
