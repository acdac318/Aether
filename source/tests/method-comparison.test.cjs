'use strict';
const {test}=require('node:test');
const assert=require('node:assert/strict');
for(const f of ['model','chem','rust-ci','sqd','method-comparison'])require('../src/'+f+'.js');
const q={...require('../examples/method-comparison.json'),methods:['RHF','MP2','CASCI','VQE','SQD']};
const near=(x,y,tol=2e-8)=>assert.ok(Math.abs(x-y)<tol,x+' vs '+y);
test('LiH, STO-3G matches independent singlet references across spaces',async()=>{
 const r=await AetherMethods.calculate(q);
 assert.equal(r.hardwareSubmission,false);
 assert.equal(r.rows.length,5);
 assert.equal(r.converged,true);
 near(r.rows[0].energyHa,-7.861864769809);
 near(r.rows[1].energyHa,-7.874768866261);
 near(r.rows[2].energyHa,-7.862128833439);
 assert.equal(r.rows[3].withinActiveTolerance,true);
 assert.equal(r.activeSweep.twoStepPlateau,false);
 near(r.reference.fullCI.energyHa,-7.882324378884);
 for(const x of r.rows){
   assert.equal(x.hamiltonianId,x.scope==='full'?r.fullHamiltonianId:r.hamiltonianId);
   if(x.scope==='active'){
     assert.ok(x.deltaMilliHa>=-1e-6);
     assert.ok(x.deltaFullCIMilliHa>20);
   }
   assert.ok(x.standaloneSeconds>=x.seconds);
 }
 assert.equal(Object.values(r.rows[4].counts).reduce((a,b)=>a+b),4096);
});
test('seeded sampling replay and changes in physical inputs',async()=>{
 const run=p=>AetherMethods.calculate({...q,activeSweep:[],...p});
 const r=await run({}),s=await run({toleranceMilliHa:1e-5}),v=await run({atoms:[q.atoms[0],{...q.atoms[1],z:1.55}]});
 assert.equal(s.hamiltonianId,r.hamiltonianId);
 assert.notEqual(v.hamiltonianId,r.hamiltonianId);
 assert.equal(s.rows[3].withinActiveTolerance,false);
 assert.deepEqual(s.rows[4].counts,r.rows[4].counts);
 assert.equal(r.activeSweep.withinTolerance,null);
 await assert.rejects(run({backend:'ibm'}));
 await assert.rejects(run({methods:['CCSD']}));
 await assert.rejects(run({activeElectrons:3}));
});
test('N2 warns for a partially retained degenerate pair at 2.2 Å',async()=>{
 const r=await AetherMethods.calculate({...q,atoms:Molecule.parseXYZ('N 0 0 0\nN 0 0 2.2').atoms,activeSweep:[{activeElectrons:6,activeOrbitals:6}]});
 assert.match(r.warnings.join(' '),/degenerate/);
 assert.equal(r.activeSweep.withinTolerance,null);
 assert.equal(r.activeSweep.points.at(-1).degenerateCuts.length,0);
});
test('full MP2 from shared orbitals matches standalone all-electron MP2 for water',async()=>{
 const atoms=Molecule.parseXYZ('O 0 0 0\nH 0 -.757 .587\nH 0 .757 .587').atoms;
 const r=await AetherMethods.calculate({...q,atoms,activeSweep:[]});
 near(r.rows[1].energyHa,Chem.run({atoms,method:'mp2',basisSet:'sto-3g',frozenCore:false}).energy,1e-10);
});
