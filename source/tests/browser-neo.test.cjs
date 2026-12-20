'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
globalThis.actions={};
for(const name of ['model','molecular-symmetry','chem','browser-neo','quantum-study'])require('../src/'+name+'.js');
const near=(a,b,tol=1e-9)=>assert.ok(Math.abs(a-b)<tol,a+' vs '+b);
function job(name='Hydrogen',basis='6-31g',isotope='H'){
  const m=Molecule.library.find(entry=>entry.name===name);
  return QuantumStudy.jobFor(m,'NEO-HF',{basis,nuclearBasis:structuredClone(BrowserNEO.basis),
    nuclei:[{atom:m.atoms.findIndex(a=>a.el==='H')+1,isotope}]});
}
// Independent PySCF 2.15.1 integrals and Aether multicomponent.py with
// scf.RHF(mol).conv_tol=1e-12 and the same uncontracted s,p exponents.
// Records are [total Ha, clamped Ha, RMS Å, T Ha, offset X Å, central ρ].
const references={
  Hydrogen:{
    'sto-3g':[[-1.07617091899,-1.1167593074,.09258625999,.02008173999,-.01809808168,65.09016701071],
      [-1.08802060043,-1.1167593074,.0771926371,.01445910689,-.01744117296,111.76353851413]],
    '3-21g':[[-1.08540896747,-1.12294025685,.09691763109,.01845189198,-.03333347401,56.67104135372],
      [-1.09639900967,-1.12294025685,.08039780719,.01344815837,-.0295146036,98.83773444364]],
    '6-31g':[[-1.08697495523,-1.1267553172,.0951241601,.01916345437,-.03275940726,60.02235694159],
      [-1.09843673374,-1.1267553172,.07851732588,.01410152999,-.02866393121,106.01984806554]]
  },
  Water:{
    'sto-3g':[[-74.92387718332,-74.96299161475,.09284802125,.02008903052,-.02948690947,64.04642105804],
      [-74.93574019839,-74.96299161475,.07768950596,.01440905073,-.02743461137,108.8441891995]],
    '3-21g':[[-75.55114811285,-75.58540535413,.09851311637,.01827563256,-.04185222163,54.13369462422],
      [-75.56201783222,-75.58540535413,.08230894708,.01322536059,-.03703106759,92.62779039627]],
    '6-31g':[[-75.9458365695,-75.98398454379,.09596585999,.01904014067,-.03757845294,58.49864685458],
      [-75.95722676884,-75.98398454379,.07945413872,.01396884295,-.03291608443,102.48525332331]]
  }
};
for(const [molecule,sets] of Object.entries(references))for(const [basis,pair] of Object.entries(sets)){
  test(molecule+' '+basis+' H/D coupled solutions match the Python implementation',()=>{
    for(const [i,isotope] of ['H','D'].entries()){
      const spec=job(molecule,basis,isotope),before=structuredClone(spec),progress=[];
      const r=BrowserNEO.solve(spec,x=>progress.push(x)),p=r.nuclei[0];
      assert.deepEqual(spec,before);
      assert.deepEqual(progress,r.trace.map(t=>({iteration:t.iteration,energy:t.energyHa})));
      assert.ok(r.converged&&progress.length>2&&r.trace.at(-1).nuclearResidual<1e-7);
      assert.ok(r.trace.every(t=>t.electronicResidual<1e-9));
      near(Object.values(r.components).reduce((s,x)=>s+x,0),r.energyHa,1e-10);
      near(p.normalization,1,1e-10);
      const a=[r.energyHa,r.clampedEnergyHa,p.rmsA,p.kineticHa,p.offsetA[0]];
      const strict=require('./neo_reference101.json')[molecule][basis][i].values;
      a.forEach((v,j)=>near(v,strict[j]));
      const legacy=BrowserNEO.solve({...spec,neoSolver:'alternating'}),q=legacy.nuclei[0];
      [legacy.energyHa,legacy.clampedEnergyHa,q.rmsA,q.kineticHa,q.offsetA[0]].forEach((v,j)=>near(v,pair[i][j]));
      for(const row of q.profile.densityBohr3)near(row[64],pair[i][5],1e-6);
      for(const row of p.profile.densityBohr3){
        assert.equal(row.length,129);
        near(row[64],strict[5],1e-6);
        assert.ok(row.every(v=>Number.isFinite(v)&&v>=-1e-12));
      }
      near(p.covarianceA2.reduce((s,row,k)=>s+row[k],0),p.rmsA**2,1e-12);
    }
  });
}
test('Nuclear profile follows the actual geometry and basis. CUBE integrates to one.',()=>{
  const original=job(),r=BrowserNEO.solve(original),p=r.nuclei[0];
  const atoms=original.atoms.map(({el,x,y,z})=>({el,x:z+1,y:x-3,z:y+2}));
  const moved=BrowserNEO.solve({...original,atoms}),q=moved.nuclei[0];
  near(r.energyHa,moved.energyHa);
  near(p.rmsA,q.rmsA);
  near(p.offsetA[0],q.offsetA[1]);
  near(q.offsetA[0],0);
  p.profile.densityBohr3[0].forEach((v,i)=>near(v,q.profile.densityBohr3[1][i],1e-7));
  const lines=QuantumStudy.nuclearCube(r).trim().split('\n');
  const step=Number(lines[3].split(' ')[1]),v=lines.slice(6+r.atoms.length).join(' ').trim().split(/\s+/).map(Number);
  assert.equal(v.length,49**3);
  near(v.reduce((s,x)=>s+x,0)*step**3,1,2e-6);
  const changed=BrowserNEO.solve({...original,nuclearBasis:{s:[4,13,20]}});
  assert.ok(Math.abs(changed.energyHa-r.energyHa)>1e-4);
  near(changed.nuclei[0].offsetA[0],0);
});
test('An unusable joint predictor returns to the original alternating seed',()=>{
  const engine=globalThis.Chem,s=job('Water','sto-3g');
  const reference=BrowserNEO.solve({...s,neoSolver:'alternating'});
  try{
    globalThis.Chem={...engine,neo:{...engine.neo,mixResidual(){throw Error('trial eigensolve failed')}}};
    const result=BrowserNEO.solve(s);
    assert.equal(result.coupledSCF.fallback,true);
    assert.equal(result.coupledSCF.solver,'alternating');
    near(result.energyHa,reference.energyHa);
    near(result.nuclei[0].rmsA,reference.nuclei[0].rmsA);
    globalThis.Chem.neo.mixResidual=()=>{throw new TypeError('broken call')};
    assert.throws(()=>BrowserNEO.solve(s),/broken call/);
  }finally{globalThis.Chem=engine}
});
test('Unsupported settings and insufficient convergence never produce a result',()=>{
  const s=job('Water');
  for(const change of [
    {kind:'NEO-DFT'},{basis:'cc-pvdz'},{method:'pbe0'},{multiplicity:3},{gradient:true},{optimize:true},{neoOptimize:true},
    {nuclearBasis:'PB4-D'},{nuclearBasis:{s:[2,3],d:[5]}},{nuclearBasis:{s:[2,2]}},{nuclearBasis:{s:[1,NaN]}},
    {nuclei:[]},{nuclei:[{atom:2,isotope:'T'}]},{nuclei:[{atom:1,isotope:'H'}]},
    {nuclei:[{atom:2,isotope:'H'},{atom:3,isotope:'D'}]},{cores:3},{memoryMB:.01},{maxSeconds:0}
  ])assert.throws(()=>BrowserNEO.solve({...s,...change}));
  assert.throws(()=>BrowserNEO.solve({...s,maxCycle:1}),/did not converge/);
});
