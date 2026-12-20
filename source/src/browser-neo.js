// Fixed-center, single quantum nucleus NEO-HF. The electronic state is
// restricted and closed shell. All integrals are in atomic units.
;(()=>{
'use strict';
// Uncontracted s,p subset of the PB4-D exponents used by multicomponent.py.
// The two d shells of PB4-D are deliberately absent from this browser basis.
const basis=Object.freeze({s:Object.freeze([1.957,8.734,16.010,31.997]),p:Object.freeze([9.438,13.795,24.028])});
const masses={H:1836.152673426,D:3670.482967655};
const tr=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const check=(v,en,ja)=>{if(!v)throw Error(tr(en,ja))};
function shells(spec){
  check(spec&&Array.isArray(spec.s)&&spec.s.length&&Object.keys(spec).every(k=>k==='s'||k==='p'),
    'Enter an s,p nuclear basis as JSON. PB4-D with d shells requires the local solver.',
    '核基底の s と p の指数を JSON で入力してください。d を含む PB4-D はローカル版で利用できます。');
  const {s,p=[]}=spec;
  for(const row of [s,p])check(Array.isArray(row)&&row.length<=12&&new Set(row).size===row.length&&
    row.every(x=>Number.isFinite(x)&&x>=.85&&x<=120),
    'Use up to 12 distinct exponents per shell from 0.85 to 120 bohr⁻².',
    '各殻に 0.85〜120 bohr⁻² の重複しない指数を最大12個入力してください。');
  const n=s.length+3*p.length;
  check(n>=2&&n<=40,'Use 2–40 nuclear basis functions.','核基底関数の数は2〜40個です。');
  return {s:[...s],p:[...p]};
}
function functions(spec,site,mass,origin){
  const aos=[];
  for(const row of ['s','p'])for(const value of spec[row]){
    const a=value*Math.sqrt(mass/masses.H),w=(2*a/Math.PI)**.75*(row==='s'?1:Math.sqrt(4*a));
    for(const axis of row==='s'?[-1]:[0,1,2])aos.push({atom:site,r:origin,axis,alpha:[a],w:[w]});
  }
  return aos;
}
// The AO products are symmetric within each species. An off-diagonal
// density element is counted twice when contracting a packed pair.
function pairs(aos,fixed){
  const list=[],n=aos.length;
  for(let i=0;i<n;i++)for(let j=0;j<=i;j++)list.push({
    ij:i*n+j,ji:j*n+i,pair:Chem.neo.makePair(aos[i],aos[j],fixed)
  });
  return list;
}
function symmetric(n,pairs,value){
  const a=new Float64Array(n*n);
  for(let k=0;k<pairs.length;k++){
    const {ij,ji,pair}=pairs[k];
    a[ij]=a[ji]=value(pair,k);
  }
  return a;
}
// Every member of one shell pair has the same Gaussian product centres
// and radial exponents. Angular coefficients and pair weights stay distinct.
function mixedBlocks(e,p,basis,paos,ep){
  const groups=(pairs,aos)=>{
    const ids=aos.map(a=>a.atom+':'+a.alpha.join(','));
    const blocks=new Map();
    for(let i=0;i<pairs.length;i++){
      const {ij}=pairs[i],key=ids[Math.floor(ij/aos.length)]+'|'+ids[ij%aos.length];
      if(!blocks.has(key))blocks.set(key,{pairs:[],indices:[]});
      const block=blocks.get(key);
      block.pairs.push(pairs[i]);block.indices.push(i);
    }
    return Array.from(blocks.values(),Chem.neo.assemble);
  };
  const left=groups(e,basis),right=groups(p,paos),all=left.concat(right);
  const width=Math.max(...all.map(b=>b.pairs.length)),buf=new Float64Array(width*width);
  const native=Chem.neo.eriBlocks(all,width);
  for(let i=0;i<left.length;i++)for(let j=0;j<right.length;j++){
    const a=left[i],b=right[j];
    if(!native?.(i,left.length+j,buf))Chem.neo.contractBlock(a,b,buf);
    for(let l=0;l<a.indices.length;l++)for(let r=0;r<b.indices.length;r++)
      ep[a.indices[l]*p.length+b.indices[r]]=buf[l*b.indices.length+r];
  }
  return native?'wasm-blocks':'js-blocks';
}
function coupledTerms(data,paos,fixed,mass,blocks){
  const e=pairs(data.basis,fixed),p=pairs(paos,fixed),n=data.n,m=paos.length;
  // Rebuild one-body terms with only the classical nuclei. In particular
  // the selected proton is never counted both as a point and as a density.
  const he=symmetric(n,e,q=>q.core);
  const s=symmetric(m,p,q=>q.overlap),k=symmetric(m,p,q=>q.kineticEnergy/mass);
  const hp=symmetric(m,p,q=>q.kineticEnergy/mass+(q.kineticEnergy-q.core));
  const ep=new Float64Array(e.length*p.length);
  const route=blocks?mixedBlocks(e,p,data.basis,paos,ep):'direct';
  if(!blocks)for(let i=0;i<e.length;i++)for(let j=0;j<p.length;j++)ep[i*p.length+j]=Chem.neo.repulsion(e[i].pair,p[j].pair);
  const pack=(pairs,d)=>{
    const out=new Float64Array(pairs.length);
    for(let i=0;i<pairs.length;i++){
      const {ij,ji}=pairs[i];
      out[i]=ij===ji?d[ij]:d[ij]+d[ji];
    }
    return out;
  };
  function electronicCore(dp){
    const weights=pack(p,dp);
    return symmetric(n,e,(_,i)=>{
      let v=he[e[i].ij];
      for(let j=0;j<p.length;j++)v-=weights[j]*ep[i*p.length+j];
      return v;
    });
  }
  const x=Chem.neo.orthogonalizer(s);
  function nuclearFock(de){
    const weights=pack(e,de);
    const row=new Float64Array(p.length);
    for(let j=0;j<p.length;j++)row[j]=hp[p[j].ij];
    for(let i=0;i<e.length;i++)for(let j=0;j<p.length;j++)row[j]-=weights[i]*ep[i*p.length+j];
    return symmetric(m,p,(_,j)=>row[j]);
  }
  const native=globalThis.AetherRust?.scf?.(m,x,s);
  const solve=f=>native?.solve(f,1,1)??Chem.neo.solveOrbitals(f,x,1,1);
  const nuclearDensity=de=>solve(nuclearFock(de)).P;
  return {he,hp,s,k,electronicCore,nuclearDensity,nuclearFock,solve,route};
}
function electrons(data,x,ne,core,d,clock,native,energyTol=1e-11,densityTol=1e-9){
  const {fock,extrapolate,solveOrbitals,dot}=Chem.neo;
  const h={...data,core},history=[];
  const nativeFock=globalThis.AetherRust?.prepare(h);
  const orbitals=f=>native?.solve(f,ne/2)??solveOrbitals(f,x,ne/2);
  let previous=Infinity;
  for(let cycle=1;cycle<=90;cycle++){
    clock();
    const f=nativeFock?nativeFock(d):fock(h,d);
    const energy=.5*(dot(core,d)+dot(f[0],d));
    if(Math.abs(energy-previous)<energyTol){
      // Always check the physical Fock matrix after DIIS.
      const projected=orbitals(f[0]).P;
      const residual=projected.reduce((r,v,k)=>Math.max(r,Math.abs(v-d[k])),0);
      if(residual<densityTol)return {energy,d,cycle,residual};
    }
    previous=energy;
    const next=extrapolate(history,f,[d],data.overlap,x,8,native);
    d=orbitals(next[0]).P;
  }
  throw Error(tr('Electronic SCF did not converge inside NEO-HF.','NEO-HF の電子状態が収束しませんでした。'));
}
// Inexact inner solves for predicting only. Project the extrapolated field
// back to a normalized ground-state density, then start a fresh strict SCF.
function staged(data,x,ne,terms,de,dp,clock,native,limit,historyLog){
  const {dot,matmul,mixResidual}=Chem.neo;
  const history=[],s=terms.s;
  let last=Infinity;
  for(let i=0;i<limit;i++){
    const [et,dt]=last>1e-2?[1e-5,1e-4]:last>1e-4?[1e-7,1e-6]:last>1e-6?[1e-9,1e-8]:[1e-11,1e-9];
    const e=electrons(data,x,ne,terms.electronicCore(dp),de,clock,native,et,dt);
    de=e.d;
    const f=terms.nuclearFock(de),p=terms.solve(f);
    const r=matmul(s,matmul(dp.map((v,j)=>p.P[j]-v),s)),norm=Math.sqrt(dot(r,r));
    historyLog.push({energyTolerance:et,electronicResidual:e.residual,electronicIterations:e.cycle,nuclearResidual:norm});
    if(!Number.isFinite(norm)||p.values[1]-p.values[0]<1e-7)return null;
    if(norm<5e-9&&et===1e-11)return [de,dp];
    if(norm>last*1.5){
      history.length=0;
      dp=dp.map((v,j)=>.5*(p.P[j]+v));
    }else{
      const [mixed]=mixResidual(history,[f],r,6);
      dp=mixed===f?p.P:terms.solve(mixed).P;
    }
    last=norm;
  }
  return null;
}
// Solve the two projector equations simultaneously. Use a shared Pulay
// coefficient vector on the *Fock* blocks, never on the output densities.
// The energy and residual checks below always run again with empty history.
function predict(data,x,ne,terms,de,dp,clock,native,limit,historyLog,scale){
  const {dot,matmul,mixResidual,solveOrbitals,fock}=Chem.neo;
  const history=[],occ=ne/2,weights=terms.s;
  const orbitals=f=>native?.solve(f,occ)??solveOrbitals(f,x,occ);
  let best=Infinity,stale=0;
  for(let i=0;i<limit;i++){
    clock();
    const h={...data,core:terms.electronicCore(dp)};
    const op=globalThis.AetherRust?.prepare(h);
    const fe=(op?op(de):fock(h,de))[0],fp=terms.nuclearFock(de);
    const e=orbitals(fe),p=terms.solve(fp);
    if(e.values[occ]-e.values[occ-1]<1e-5||p.values[1]-p.values[0]<1e-7)return null;
    const delta=matmul(weights,matmul(dp.map((v,j)=>v-p.P[j]),weights));
    const err=new Float64Array(de.length+dp.length);
    let ed=0;
    for(let j=0;j<de.length;j++){
      const v=de[j]-e.P[j];
      ed=Math.max(ed,Math.abs(v));err[j]=v;
    }
    for(let j=0;j<dp.length;j++)err[de.length+j]=scale*delta[j];
    const pd=Math.sqrt(dot(delta,delta)),norm=Math.max(ed,pd);
    historyLog.push({electronicResidual:ed,nuclearResidual:pd});
    if(!Number.isFinite(norm)||norm>Math.max(1,10*best))return null;
    if(ed<5e-9&&pd<5e-9)return [de,dp];
    if(norm<best){best=norm;stale=0}else if(++stale>=5)return null;
    const [a,b]=mixResidual(history,[fe,fp],err,9);
    de=a===fe?e.P:orbitals(a).P;
    dp=b===fp?p.P:terms.solve(b).P;
  }
  return null;
}
function observables(paos,d,{s,k},entry,mass){
  const {dot,BOHR}=Chem.neo;
  const n=paos.length,origin=paos[0].r,axes=[0,1,2];
  const offset=[0,0,0],second=axes.map(()=>[0,0,0]);
  // Even Cartesian moments of a centered Gaussian are (2k-1)!! σ^(2k).
  // Products of two s,p functions times x_i x_j reach degree four.
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    const a=paos[i],b=paos[j],sum=a.alpha[0]+b.alpha[0],v=.5/sum;
    const scale=d[i*n+j]*a.w[0]*b.w[0]*(Math.PI/sum)**1.5;
    const moment=(x,y=-2)=>{
      let term=scale;
      for(const l of axes){
        const power=(a.axis===l)+(b.axis===l)+(x===l)+(y===l);
        if(power%2)return 0;
        if(power>0)term*=power===2?v:3*v*v;
      }
      return term;
    };
    for(const l of axes){
      offset[l]+=moment(l);
      for(const r of axes)second[l][r]+=moment(l,r);
    }
  }
  const covarianceA2=second.map((row,i)=>row.map((v,j)=>(v-offset[i]*offset[j])*BOHR**2));
  const normalization=dot(s,d);
  check(Math.abs(normalization-1)<1e-8&&Chem.eigen(Float64Array.from(covarianceA2.flat())).values[0]>-1e-9,
    'Invalid quantum nuclear density.','量子核の確率密度に問題があります。');
  const densityBohr3=axes.map(axis=>Array.from({length:129},(_,l)=>{
    const r=offset.slice();r[axis]+=(l-64)*.005/BOHR;
    const rr=dot(r,r);
    const phi=paos.map(a=>a.w[0]*(a.axis<0?1:r[a.axis])*Math.exp(-a.alpha[0]*rr));
    let rho=0;
    for(let i=0;i<n;i++)for(let j=0;j<n;j++)rho+=phi[i]*phi[j]*d[i*n+j];
    return rho;
  }));
  return {...entry,massElectron:mass,profile:{halfWidthA:.32,densityBohr3},normalization,kineticHa:dot(k,d),
    centroidA:origin.map((x,i)=>(x+offset[i])*BOHR),offsetA:offset.map(x=>x*BOHR),
    rmsA:Math.sqrt(axes.reduce((a,i)=>a+covarianceA2[i][i],0)),covarianceA2,
    densityAO:paos.map((_,i)=>Array.from(d.slice(i*n,(i+1)*n))),
    densityBasis:{originBohr:origin,exponents:paos.map(a=>a.alpha[0]),bohrA:BOHR,
      coefficients:paos.map(a=>Array.from({length:10},(_,i)=>i===a.axis+1?a.w[0]:0))}};
}
function solve(job,progress=()=>{}){
  return solveOne(job,progress,null);
}
// One immutable geometry, one clamped solve. Never reuse mass-dependent
// nuclear functions, electron–nucleus integrals or a converged NEO solution.
function solveIsotopes(job,progress=()=>{}){
  const shared={started:Date.now()};
  job=structuredClone(job);
  check(job.nuclei?.length===1,'Select one quantum nucleus.','量子核を1個選択してください。');
  const pair={};
  for(const isotope of ['H','D']){
    const input={...job,nuclei:[{...job.nuclei[0],isotope}]};
    pair[isotope]=solveOne(input,t=>progress({...t,isotope}),shared);
  }
  return {...pair,deltaHa:pair.D.energyHa-pair.H.energyHa};
}
function solveOne(job,progress,shared){
  const {atoms,charge=0,multiplicity=1,method='rhf',kind,nuclei,maxCycle=80,basis:level='6-31g'}=job;
  check(kind==='NEO-HF'&&method==='rhf'&&multiplicity===1&&Chem.basisSets.includes(level)&&
    !job.gradient&&!job.neoOptimize&&!job.optimize&&!job.optimizeNuclearBasis&&(!job.epc||job.epc==='none')&&!job.pointCharges,
    'Browser NEO-HF requires a closed-shell RHF single point with STO-3G, 3-21G or 6-31G.',
    'ブラウザ版 NEO-HF は閉殻 RHF の一点計算に対応しています。電子基底は STO-3G、3-21G、6-31G から選んでください。');
  const entry=nuclei?.[0],site=entry?.atom-1;
  check(Array.isArray(atoms)&&atoms.length>=2&&Array.isArray(nuclei)&&nuclei.length===1&&Number.isInteger(entry?.atom)&&
    atoms[site]?.el==='H'&&['H','D'].includes(entry.isotope),
    'Select exactly one H or D nucleus and leave another atom fixed.','H または D を1個だけ選択し、他の原子を固定してください。');
  check(Number.isSafeInteger(maxCycle)&&maxCycle>0,'Invalid NEO cycle limit.','NEO の反復上限を確認してください。');
  check((job.cores??1)===1&&(job.maxSeconds===undefined||Number.isFinite(job.maxSeconds)&&job.maxSeconds>0),
    'Select one browser worker and a positive time limit.','ブラウザ版では CPU は1、制限時間は正の値を指定してください。');
  const nuclearBasis=shells(job.nuclearBasis===undefined?basis:job.nuclearBasis),mass=masses[entry.isotope];
  const {BOHR,dot,matmul,orthogonalizer}=Chem.neo;
  const n=Chem.countBasis(atoms,level),m=nuclearBasis.s.length+3*nuclearBasis.p.length;
  const arrayBytes=8*(n**4+n*(n+1)*m*(m+1)/4+64*(n*n+m*m));
  check(job.memoryMB===undefined||Number.isFinite(job.memoryMB)&&arrayBytes<=.7*job.memoryMB*1024**2,
    'The NEO arrays exceed the selected memory budget.','NEO の配列が設定したメモリ上限を超えています。');
  const started=shared?.started??Date.now(),clock=()=>check(!(Date.now()-started>job.maxSeconds*1000),
    'NEO-HF exceeded the time budget.','NEO-HF の制限時間を超えました。');
  const fixed=atoms.map(({el,x,y,z})=>({r:[x/BOHR,y/BOHR,z/BOHR],Z:Chem.atomicNumbers[el]}));
  const origin=fixed.splice(site,1)[0].r;
  const paos=functions(nuclearBasis,site,mass,origin);
  const clamped=shared?.clamped??Chem.run({atoms,charge,basisSet:level,method,includeIntegrals:true,tuning:{energyTolerance:1e-11}},clock);
  if(shared)shared.clamped=clamped;
  const data=clamped.integrals,ne=clamped.electrons,x=orthogonalizer(data.overlap);
  let classicalHa=0;
  for(let i=0;i<fixed.length;i++)for(let j=0;j<i;j++)
    classicalHa+=fixed[i].Z*fixed[j].Z/Math.hypot(...fixed[i].r.map((r,k)=>r-fixed[j].r[k]));
  const strategy=job.neoSolver??'auto';
  check(['auto','alternating','coupled','staged'].includes(strategy),'Unknown NEO solver.','未対応の NEO 解法です。');
  const optimized=strategy!=='alternating';
  const blocks=optimized&&n>=5;
  const native=optimized?globalThis.AetherRust?.scf?.(n,x,data.overlap):null;
  const terms=coupledTerms(data,paos,fixed,mass,blocks),{he,hp,s}=terms;
  let de=Float64Array.from(clamped.restart.matrices[0]),dp=terms.nuclearDensity(de);
  const predictorTrace=[];
  const budget=Math.min(32,Math.floor(maxCycle/2));
  let seed=null,fallback=false;
  if(optimized&&maxCycle>=32){
    try{
      seed=strategy==='staged'?
        staged(data,x,ne,terms,de,dp,clock,native,budget,predictorTrace):
        predict(data,x,ne,terms,de,dp,clock,native,budget,predictorTrace,1);
    }catch(error){
      // A failed trial eigensolve is recoverable. Never extend the time
      // budget or swallow programming errors or a failed final verification.
      clock();
      if(error?.constructor!==Error)throw error;
    }
    fallback=!seed;
  }
  if(seed)[de,dp]=seed;
  const trace=[];
  for(let iteration=1;iteration<=maxCycle-predictorTrace.length;iteration++){
    const core=terms.electronicCore(dp),el=electrons(data,x,ne,core,de,clock,native);
    de=el.d;
    const next=terms.nuclearDensity(de);
    const delta=matmul(s,matmul(dp.map((v,i)=>v-next[i]),s));
    const nuclearResidual=Math.sqrt(dot(delta,delta));
    const nuclearOneBodyHa=dot(dp,hp),energyHa=classicalHa+el.energy+nuclearOneBodyHa;
    const change=Math.abs(energyHa-trace.at(-1)?.energyHa);
    trace.push({iteration,energyHa,nuclearResidual,electronicIterations:el.cycle,electronicResidual:el.residual});
    progress({iteration,energy:energyHa});
    // A predictor is only a starting guess. Require two consecutive
    // accepted energy changes after fresh electronic solves, and tighten
    // the nuclear residual for predicted states.
    if(iteration>1&&change<1e-9&&nuclearResidual<1e-7&&(!seed||
      (iteration>2&&Math.abs(trace.at(-2).energyHa-trace.at(-3).energyHa)<1e-9&&nuclearResidual<1e-9))){
      const electronNuclearHa=dot(core,de)-dot(he,de);
      return {name:job.name||'Molecule',kind,method:kind,referenceMethod:'RHF',engine:'Aether browser · NEO-HF',basis:level,
        charge,multiplicity,atoms,nuclearBasis,energyHa,clampedEnergyHa:clamped.energy,converged:true,trace,
        coupledSCF:{solver:seed?(strategy==='staged'?'staged':'coupled-diis'):'alternating',
          predictorTrace,fallback,integrals:terms.route,sharedClamped:!!shared,
          electronicSteps:predictorTrace.reduce((n,t)=>n+(t.electronicIterations??1),0)+trace.reduce((n,t)=>n+t.electronicIterations,0)},
        components:{classicalHa,electronicHa:el.energy-electronNuclearHa,electronNuclearHa,nuclearOneBodyHa,quantumRepulsionHa:0},
        nuclei:[observables(paos,dp,terms,entry,mass)],
        warnings:[tr('Single quantum nucleus in a fixed-center s,p basis. Mean-field coupling omits dynamical correlation.',
          '量子核1個を固定中心の s、p 基底で計算しました。平均場近似のため動的相関は含みません。'),
          tr('Use Compare H/D to compare nuclear distributions at the same geometry.',
          '「H/D を比較」で同じ構造のまま核の広がりを比べられます。')]};
    }
    dp=dp.map((v,i)=>.8*next[i]+.2*v);
  }
  throw Error(tr('Coupled NEO-HF densities did not converge.','NEO-HF の電子密度と核密度が収束しませんでした。'));
}
globalThis.BrowserNEO=Object.freeze({solve,solveIsotopes,basis});
})();
