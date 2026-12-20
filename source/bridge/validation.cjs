// Independent consistency checks on the returned SCF density, AO integrals
// and canonical orbitals. Do not equate stationarity with solution stability.
'use strict';
const limits = Object.freeze({orthogonality:1e-8, electronCount:1e-8, fockSymmetry:1e-10,
  commutator:1e-7, eriSymmetry:1e-10, energyClosure:1e-9,chargeSum:1e-8});
function assess(input,r) {
  const d=r.diagnostics,t=r.tuning;
  const converged=r.converged===true && Number.isFinite(r.energy) &&
    d.energyResidual<t.energyTolerance && d.densityResidual<t.densityTolerance;
  const s=((input.multiplicity||1)-1)/2;
  const unrestricted=['uhf','rohf'].includes(input.method);
  const excess=unrestricted?r.spinSquared-s*(s+1):null;
  const warnings=[];
  const spin=unrestricted?(Number.isFinite(excess)&&Math.abs(excess)<=.05?'passed':'review'):'not_applicable';
  if(!converged)warnings.push('SCF residuals exceed the requested thresholds.');
  if(spin==='review')warnings.push('Spin contamination. Check the target multiplicity and electronic state.');
  if(['unstable','inconclusive','near_zero'].includes(r.stateSearch?.status))
    warnings.push('Real internal orbital stability requires review ('+r.stateSearch.status+').');
  if(r.spinPureReference?.converged===false)warnings.push('Spin-pure comparison did not converge.');
  if(input.charge<0)warnings.push('The built-in basis has no diffuse augmentation. Test the anion with a diffuse basis.');
  if(r.orbitals){
    for(const channel of unrestricted?['alpha','beta']:[undefined]){
      const subset=r.orbitals.filter(o=>o.spin===channel);
      const occ=subset.filter(o=>o.occupation>0),vir=subset.filter(o=>o.occupation===0);
      if(occ.length&&vir.length&&Math.min(...vir.map(o=>o.energy))-Math.max(...occ.map(o=>o.energy))<.01){
        warnings.push('Orbital gap below 0.01 Ha. Inspect state ordering and perturbative denominators.');
        break;
      }
    }
  }
  return {numericalConvergence:converged?'passed':'failed',wavefunctionStability:r.stateSearch?.status??'not_tested',
    spinContamination:spin,spinExcess:excess,basisConvergence:'not_tested',physicalConvergence:'unresolved',
    recommendation:warnings.length?'review_required':'numerical_checks_only',warnings};
}
function audit(input,r){
  const {n,overlap:S,kinetic,attraction,core,eri}=r.integrals;
  const {dot,matmul:mm,fock}=Chem.neo;
  const P=r.restart.matrices;
  const Fs=fock(r.integrals,...P);
  const D=P.length===1?P[0]:P[0].map((x,i)=>x+P[1][i]);
  const error={orthogonality:0,electronCount:Math.abs(dot(D,S)-r.electrons),fockSymmetry:0,
    commutator:0,eriSymmetry:0,chargeSum:Math.abs(r.charges.reduce((a,b)=>a+b,0)-(input.charge||0))};
  // ROHF varies the same orbital frame for both spins.
  const shared=input.method==='rohf'?new Float64Array(n*n):null;
  let electronic=0;
  P.forEach((p,k)=>{
    const orbitals=r.orbitals.filter(o=>P.length===1||o.spin===(k?'beta':'alpha'));
    if(orbitals.length!==n)throw Error('Missing canonical orbital');
    const C=Float64Array.from({length:n*n},(_,i)=>orbitals[i%n].coefficients[Math.floor(i/n)]);
    const gram=mm(C,mm(S,C),true), F=Fs[k], fps=mm(F,mm(p,S)), spf=mm(S,mm(p,F));
    electronic+=.5*(dot(p,core)+dot(p,F));
    for(let i=0;i<n;i++)for(let j=0;j<n;j++){
      const ij=i*n+j;
      error.orthogonality=Math.max(error.orthogonality,Math.abs(gram[ij]-(i===j?1:0)));
      error.fockSymmetry=Math.max(error.fockSymmetry,Math.abs(F[ij]-F[j*n+i]));
      if(shared)shared[ij]+=fps[ij]-spf[ij];
      else error.commutator=Math.max(error.commutator,Math.abs(fps[ij]-spf[ij]));
    }
  });
  if(shared)for(const x of shared)error.commutator=Math.max(error.commutator,Math.abs(x));
  // Two generating permutations suffice for the eightfold real AO symmetry.
  const n2=n*n;
  for(let i=0;i<n;i++)for(let j=0;j<n;j++)for(let kl=0;kl<n2;kl++){
    const ij=i*n+j,x=eri[ij*n2+kl];
    error.eriSymmetry=Math.max(error.eriSymmetry,Math.abs(x-eri[(j*n+i)*n2+kl]),Math.abs(x-eri[kl*n2+ij]));
  }
  error.energyClosure=Math.abs(electronic+r.nuclearEnergy+(r.correlationEnergy??0)-r.energy);
  const failed=Object.keys(limits).filter(k=>!(error[k]<=limits[k]));
  const props={kinetic:dot(D,kinetic),attraction:dot(D,attraction)};
  const result=assess(input,r);
  if(failed.length || result.numericalConvergence!=='passed')result.recommendation='review_required';
  return {...result,passed:!failed.length&&result.numericalConvergence==='passed',failed,error,limits,
    minOverlapEigenvalue:Chem.eigen(S).values[0],...props};
}
function evaluate(input){
  if(!['rhf','uhf','rohf','mp2','scs-mp2'].includes(input.method??'rhf')||input.custom)
    throw Error('AO consistency checks require a built-in HF or MP2 calculation.');
  const result=Chem.run({...input,includeIntegrals:true});
  const validation=audit(input,result);
  const values={};
  for(const key of ['energy','scfEnergy','nuclearEnergy','electrons','spinSquared','dipole','charges','correlationEnergy'])
    if(result[key]!=null)values[key]=result[key];
  const occ=result.orbitals.filter(o=>o.occupation),vir=result.orbitals.filter(o=>!o.occupation);
  values.homo=Math.max(...occ.map(o=>o.energy));
  if(vir.length)values.lumo=Math.min(...vir.map(o=>o.energy));
  values.kinetic=validation.kinetic;
  values.attraction=validation.attraction;
  return {values,validation,iterations:result.iterations,converged:result.converged,
    energyUnit:'Ha',dipoleUnit:'D',propertyMethod:['uhf','rohf'].includes(input.method)?input.method:'rhf',
    ...(result.stateSearch?{stateSearch:result.stateSearch,totalCycles:result.diagnostics.totalCycles}:{}),
    ...(result.diagnostics.recovery?{recovery:result.diagnostics.recovery}:{}),
    ...(result.spinPureReference?{spinPureReference:result.spinPureReference}:{})};
}
// Return both stationary points for diagnostics. Selection uses no reference values.
function explore(input){
  if(!['uhf','rohf'].includes(input.method))throw Error('State comparison requires UHF or ROHF.');
  const run=stateSearch=>evaluate({...input,tuning:{...input.tuning,stateSearch}});
  const initial=run('first'),selected=run('auto'),attempts=selected.stateSearch?.attempts??[];
  const lowerFound=selected.values.energy<initial.values.energy-1e-9;
  return {initial,selected,attempts,lowerFound,conclusiveStabilityTest:false,
    decision:selected.validation.wavefunctionStability};
}
module.exports={evaluate,assess,limits,explore};
