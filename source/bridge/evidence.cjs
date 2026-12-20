'use strict';
const crypto=require('node:crypto');
const sha=x=>crypto.createHash('sha256').update(JSON.stringify(x)).digest('hex');
const canonical=x=>Array.isArray(x)?x.map(canonical):x&&typeof x==='object'?Object.fromEntries(Object.keys(x).sort().map(k=>[k,canonical(x[k])])):x;
const same=(a,b)=>JSON.stringify(canonical(a))===JSON.stringify(canonical(b));
const none='none';
function conditions(j){
  const s=j.spec,r=j.result||{},e=r.electronicSettings||{},o=s.pyscf||{},a=s.orcaLab||{},p=s.psi4||{},d=s.advanced||{};
  const method=String(s.method).toLowerCase(),local=method.startsWith('dlpno'),hf=/^(r|u|ro|g)?hf$/.test(method);
  const post=/mp2|ccsd|cas|eom|nevpt|rpa|b2plyp/.test(method),dft=!hf&&!post||method==='b2plyp';
  const py=s.engine==='pyscf',orca=s.engine==='orca',psi=s.engine==='psi4';
  const ref=e.reference||a.ref?.toUpperCase()||(hf&&method!=='hf'?method.toUpperCase():null);
  const fit=e.integrals??a.fit??d.fit??p.scfType??(py?(o.ri?'DF':o.sgx?'DF-J/SGX-K':'conventional'):null);
  const solvent=o.solvent||a.solvation||p.solvent||d.solvation||d.solvent||s.solvent||none;
  let triples=none;
  if(method.includes('(t'))triples=local?
    (method.endsWith('(t0)')||orca&&method.endsWith('(t)')?'semicanonical':method.endsWith('(t1)')||psi&&method.endsWith('(t)')?'iterative':null):'canonical';
  const values={
    task:s.task,charge:s.charge,multiplicity:s.multiplicity,method,triples,reference:ref,
    targetState:[a.property||'ground',a.iRoot||0,o.swapAlpha||[],o.swapBeta||[],o.spinSeed||[]],
    basis:[s.basis,o.basisMap||a.basisMap||{}],basisDefinition:r.basisDigest||null,
    orcaSolver:a.solver||none,cosx26:!!a.cosx26,
    responseModel:['uv-vis','td-opt','td-freq'].includes(a.property)?[a.tda?'TDA':'full',a.nRoots||5,!!a.triplets,!!a.noFollowIRoot]:none,
    auxiliaryBasis:[a.jfit??o.auxBasis??p.auxBasis??(fit==='conventional'?none:null),a.cfit??(local?null:none)],
    frozenCore:r.frozen??o.frozen??a.core??p.freezeCore??d.frozenCore??(post?null:0),
    hamiltonian:e.hamiltonian??s.hamiltonian??d.hamiltonian??(o.x2c?'SFX2C-1e':o.ecp&&o.ecp!==none?o.ecp+'-ECP':py?'nonrelativistic':null),
    relativity:[!!(r.x2c||o.x2c),!!(r.soc||o.soc),d.relativity||none],
    ecp:[r.ecp??o.ecp??s.ecp??none,r.ecpElectrons??0,o.ecpMap||{}],
    solvent:solvent===none?none:[solvent,a.solvent||d.solvent||null,o.epsilon??d.epsilon??null],
    dispersion:a.dispersion??o.dispersion??d.dispersion??none,integrals:fit,
    grid:dft||fit==='rijcosx'?(o.grid??a.grid??p.grid??d.grid??s.grid??null):none,
    scfConvergence:o.convTol??a.convergence??p.eConvergence??d.convergence??null,
    densityThresholds:[a.tolE,a.tolRMSP,a.tolMaxP].map(x=>x??none),
    correlationThresholds:post?[a.pno,p.pno,a.tCutPairs,a.tCutPNO,a.tCutMKN,a.tCutDO,p,p.convTol??o.convTol].map(x=>x??null):none,
    activeSpace:r.activeSpace?[r.activeSpace.electrons,r.activeSpace.orbitals,r.activeSpace.indices]:none,
    xc:dft?e.xc??null:none,advanced:d
  };
  const unresolved=Object.entries(values).filter(([k,v])=>v==null||k==='auxiliaryBasis'&&v.includes(null)||k==='correlationThresholds'&&Array.isArray(v)&&v.includes(null)).map(([k])=>k);
  // A preset name does not describe its actual quadrature, solvent cavity or numerical thresholds.
  if(dft)unresolved.push('quadratureDefinition');
  if(solvent!==none)unresolved.push('solventParameters');
  if(local)unresolved.push('localCorrelationDomain');
  if(!py||!e.pyscfVersion)unresolved.push('effectiveSettings');
  if(r.converged!==true||r.stability?.internal===false||r.stability?.external===false)unresolved.push('convergedStableSolution');
  if(j.spec.task!=='sp')unresolved.push('singlePointRequired');
  if(r.reuse?.hit||j.restartFrom||j.intermediateFrom||j.reuse?.hit)unresolved.push('freshExecution');
  return {values,unresolved,signature:sha(canonical(values))};
}
function compare(jobs,reference,toleranceHa=1e-6){
  if(!Array.isArray(jobs)||!jobs.length||jobs.length>256||!jobs.every(j=>j.status==='done'&&Number.isFinite(j.result?.energy)))throw Error('Completed jobs only');
  if(!Number.isFinite(toleranceHa)||toleranceHa<0||toleranceHa>.01)throw Error('Invalid absolute tolerance in Ha');
  const base=jobs[0],ref=reference??base.result.energy;
  if(!Number.isFinite(ref))throw Error('Expected a reference energy in Ha');
  const rows=jobs.map(j=>({id:j.id,engine:j.spec.engine,method:j.spec.method,basis:j.spec.basis,energy_hartree:j.result.energy,
    delta_kJmol:(j.result.energy-ref)*2625.49963948,elapsed_ms:j.ended-j.started,cache_hit:!!j.result.reuse?.hit,conditions:conditions(j)}));
  const first=rows[0].conditions,values=rows.map(x=>x.energy_hartree);
  const pairs=jobs.slice(1).map((j,i)=>{
    const a=base.result.atoms,b=j.result.atoms,c=rows[i+1].conditions;
    const mismatch=Object.keys(first.values).filter(k=>first.values[k]!=null&&c.values[k]!=null&&!same(first.values[k],c.values[k]));
    if(!a?.length||a.length!==b?.length||a.some((x,n)=>x.el!==b[n].el||['x','y','z'].some(k=>!(Math.abs(x[k]-b[n][k])<=1e-7))))mismatch.push('geometry');
    const missing=[...new Set([...first.unresolved,...c.unresolved])];
    if(j.spec.engine===base.spec.engine)missing.push('differentEngine');
    const deltaHa=Math.abs(j.result.energy-base.result.energy),eligible=!mismatch.length&&!missing.length;
    return {ids:[base.id,j.id],mismatch,missing,deltaHa,eligible,status:mismatch.length?'different_conditions':missing.length?'unverified':deltaHa<=toleranceHa?'agreement':'disagreement'};
  });
  return {rows,pairs,reference_hartree:ref,toleranceHa,spread_kJmol:(Math.max(...values)-Math.min(...values))*2625.49963948,
    cross_engine_pair:pairs.length>0&&pairs.every(p=>p.eligible),independent_verification:pairs.length&&pairs.every(p=>p.status==='agreement')?'agreement':'unverified',
    notice:'Differences in total energy alone do not verify the calculation. Compare each row to the first. Missing evidence blocks automatic approval.'};
}
function minimum(j){
  const r=j.result||{},a=r.atoms||[],n=a.length,issues=[],missing=[];
  let expected=null;
  if(n>=2){
    const v=t=>['x','y','z'].map(k=>t[k]-a[0][k]),[x,y,z]=v(a[1]);
    const linear=a.slice(2).every(t=>{const [u,vv,w]=v(t);return Math.hypot(y*w-z*vv,z*u-x*w,x*vv-y*u)<1e-6*Math.hypot(x,y,z)*Math.hypot(u,vv,w)});
    expected=3*n-(linear?5:6);
  }
  const f=r.frequencies||r.modes?.map(x=>x.frequency)||[];
  if(j.status!=='done'||r.converged!==true)missing.push('scf');
  if(j.spec.task!=='optfreq'||r.optimizationConverged!==true)missing.push('optimization');
  if(!Number.isFinite(r.maxGradientHaBohr))missing.push('gradient');
  else if(r.maxGradientHaBohr>3e-5||r.maxGradientHaBohr<0)issues.push('gradient');
  if(!expected||f.length!==expected||!f.every(Number.isFinite))missing.push('completeVibrations');
  if(f.some(x=>x<0))issues.push('imaginary');
  if(f.some(x=>x>=0&&x<20))missing.push('softModes');
  const spin=(j.spec.multiplicity-1)*.5;
  if(!Number.isFinite(r.spinSquare))missing.push('spin');
  else if(Math.abs(r.spinSquare-spin*(spin+1))>.1)issues.push('spin');
  for(const k of ['internal','external'])if(r.stability?.[k]===false)issues.push(k+'Stability');else if(r.stability?.[k]!==true)missing.push(k+'Stability');
  return {status:issues.length?'rejected':missing.length?'unverified':'candidate',expectedModes:expected,observedModes:f.length,issues,missing};
}
module.exports={minimum,compare,conditions,sha};
