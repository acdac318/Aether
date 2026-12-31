// Fixed-distance, weak electronic coupling. Distinct harmonic wells, thermal initial state.
// JS uses a normalized overlap recurrence independently of Python's quadrature.
;(()=>{
'use strict';
const mp=1.67262192595e-27,md=3.3435837768e-27,hbar=1.0545718176461565e-34,e=1.602176634e-19,hEv=hbar/e;
const logsum=(a,b)=>a===-Infinity?b:b===-Infinity?a:Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
const finite=x=>Number.isFinite(x)&&x>0?x:null;
const ranges={couplingEV:[1e-12,1],lambdaEV:[.001,20],deltaGEV:[-20,20],donorCm:[100,5000],acceptorCm:[100,5000],displacementA:[0,2],temperature:[10,2000],levels:[2,64]};
// A scan may reuse overlaps for a fixed mass, pair of frequencies, level
// count and displacement. Keep this table local to the synchronous study.
function overlapTable(p,mass,scale){
  const donor=p.donorCm*scale,acceptor=p.acceptorCm*scale;
  const a=mass*donor/hbar,b=mass*acceptor/hbar,d=p.displacementA*1e-10;
  const A=Math.sqrt(2*a)*b*d/(a+b),B=-Math.sqrt(2*b)*a*d/(a+b),C=(a-b)/(a+b),D=2*Math.sqrt(a*b)/(a+b);
  const N=p.levels+8,norm=Math.log(D)-d*d*a*b/(a+b);
  const logs=new Float64Array(N*N);
  // Factor S00 out to avoid early underflow.
  const S=Array.from({length:N},()=>new Float64Array(N));S[0][0]=1;
  for(let j=1;j<N;j++)S[0][j]=(B*S[0][j-1]-(j>1?C*Math.sqrt(j-1)*S[0][j-2]:0))/Math.sqrt(j);
  for(let i=0;i<N;i++){
    let normRow=0;
    for(let j=0;j<N;j++){
      if(i)S[i][j]=(A*S[i-1][j]+(i>1?C*Math.sqrt(i-1)*S[i-2][j]:0)+(j?D*Math.sqrt(j)*S[i-1][j-1]:0))/Math.sqrt(i);
      const l=norm+2*Math.log(Math.abs(S[i][j]));
      logs[i*N+j]=l;
      normRow+=Math.exp(l);
    }
    if(!Number.isFinite(normRow)||normRow>1.00001)throw Error('Overlap recurrence unstable. Reduce levels or use the Python solver.');
  }
  return logs;
}
// Fold the largest weight in last. This preserves tiny thermal corrections.
function logWeights(a,lo,hi){
  let peak=lo;
  for(let i=lo+1;i<hi;i++)if(a[i]>a[peak])peak=i;
  const largest=a[peak];
  if(largest===-Infinity)return largest;
  let sum=0,c=0;
  for(let i=lo;i<hi;i++)if(i!==peak){
    const y=Math.exp(a[i]-largest)-c,t=sum+y;
    c=(t-sum)-y;
    sum=t;
  }
  return largest+Math.log1p(sum);
}
function isotope(p,mass,summary=false,cache=null){
  const scale=2*Math.PI*299792458*100*Math.sqrt(mp/mass);
  const donor=p.donorCm*scale,acceptor=p.acceptorCm*scale;
  const kT=1.380649e-23*p.temperature/e,lambda=p.lambdaEV,n=p.levels,N=n+8;
  const spacing=hEv*donor/kT;
  const thermal=spacing>Math.LN2?Math.log1p(-Math.exp(-spacing)):Math.log(-Math.expm1(-spacing));
  const logPref=Math.log(2*Math.PI/hEv)+2*Math.log(p.couplingEV)-.5*Math.log(4*Math.PI*lambda*kT);
  // For a coupling-only sweep the common |V|² prefactor is the only
  // quantity that changes. Never reuse an absolute rate or a convergence
  // test from a different temperature, well, or reorganization energy.
  const saved=cache?.couplingOnly?.[mass];
  if(saved)return {...saved,log10Rate:(logPref+saved.weight)/Math.LN10};
  const logs=cache?(cache[mass]??=overlapTable(p,mass,scale)):overlapTable(p,mass,scale);
  const rates=new Float64Array(N*N);
  let inside=0,outside=n*n,retained=-Infinity,channels=[],base;
  for(let i=0;i<N;i++){
    const pop=thermal-i*hEv*donor/kT;
    for(let j=0;j<N;j++){
      const l=logs[i*N+j];
      const gap=p.deltaGEV+hEv*((j+.5)*acceptor-(i+.5)*donor);
      const barrier=(gap+lambda)**2/(4*lambda*kT),logRate=pop+l-barrier;
      if(i>=n||j>=n){rates[outside++]=logRate;continue;}
      rates[inside++]=logRate;
      if(summary||l===-Infinity)continue;
      if(!i&&!j)base={zeroPoint:-barrier,overlap:l,population:pop,origin:logRate};
      retained=logsum(retained,pop+l);
      channels.push({fromLevel:i,toLevel:j,overlapSquared:Math.exp(l),deltaGEV:gap,logRate});
    }
  }
  const weight=logWeights(rates,0,inside),excess=logWeights(rates,inside,outside)-weight;
  const total=logPref+weight;
  const truncationChange=excess>0?1/(1+Math.exp(-excess)):Math.exp(excess)/(1+Math.exp(excess));
  const common={log10Rate:total/Math.LN10,truncationChange,omittedPopulation:Math.exp(-n*hEv*donor/kT)};
  if(cache?.couplingOnly)cache.couplingOnly[mass]={weight,truncationChange,omittedPopulation:common.omittedPopulation};
  if(summary)return common;
  const terms=channels.filter(x=>x.logRate-weight>=-40).sort((a,b)=>b.logRate-a.logRate).slice(0,32)
    .map(({logRate,...row})=>({...row,fraction:Math.exp(logRate-weight),ratePerSecond:finite(Math.exp(logPref+logRate))}));
  const {origin,...factors}=base;
  factors.excitedChannels=weight-origin<1e-6?Math.log1p(Math.exp(logWeights(rates,1,inside)-origin)):weight-origin;
  return {...common,massKg:mass,ratePerSecond:finite(Math.exp(total)),overlap00Squared:Math.exp(logs[0]),
    missingOverlapWeight:Math.max(common.omittedPopulation,-Math.expm1(retained)),channels:terms,factors};
}
function validate(options){
  if(!options||Object.keys(options).some(key=>!Object.hasOwn(ranges,key)))throw Error('Unexpected PCET option');
  const p={levels:24,temperature:298.15,...options};
  for(const [k,[lo,hi]] of Object.entries(ranges)){
    if(!Number.isFinite(p[k])||p[k]<lo||p[k]>hi||k==='levels'&&!Number.isInteger(p[k]))throw Error(k+' ∈ ['+lo+', '+hi+']');
  }
  const ratio=p.donorCm/p.acceptorCm;
  if(ratio<.25||ratio>4)throw Error('Frequency ratio outside 0.25–4');
  return p;
}
function compute(options,summary,cache){
  const p=validate(options);
  const H=isotope(p,mp,summary,cache),D=isotope(p,md,summary,cache),log10Kie=H.log10Rate-D.log10Rate;
  const converged=[H,D].every(x=>x.truncationChange<1e-4&&x.omittedPopulation<1e-6);
  if(summary)return {H,D,kie:finite(10**log10Kie),converged};
  const kieFactors=Object.fromEntries(Object.keys(H.factors).map(k=>[k,finite(Math.exp(H.factors[k]-D.factors[k]))]));
  return {format:'aether.pcet-model.v1',model:'nonadiabatic, fixed-distance, displaced harmonic wells',input:p,H,D,kie:finite(10**log10Kie),log10Kie,kieFactors,converged};
}
function calculate(options){return compute(options,false,null);}
// The reference point and the plotted profile use exactly the same solver.
// Keep results separate from rendering so a saved task never re-evaluates them.
function study(job,progress=()=>{}){
  const {pcet,values,parameter}=job;
  if(job.mode==='pcetScan'){
    if(!Object.hasOwn(ranges,parameter)||!Array.isArray(values)||values.length<2)throw Error('Invalid PCET scan');
    const fixed={...pcet};
    const cache=['temperature','deltaGEV','lambdaEV','couplingEV'].includes(parameter)?Object.create(null):null;
    if(parameter==='couplingEV')cache.couplingOnly=Object.create(null);
    const rows=values.map((v,i)=>{
      const r=compute({...fixed,[parameter]:v},true,cache);
      progress(i+1,values.length);
      return [v,r.H.log10Rate,r.D.log10Rate,r.kie,r.converged];
    });
    return {rows,converged:rows.every(row=>row[4])};
  }
  if(job.kind!=='PCET')throw Error('Invalid PCET request');
  const result=calculate(pcet),d0=pcet.displacementA;
  const extent=Math.max(.09,Math.min(.24,d0*.6)),from=Math.max(0,d0-extent),to=Math.min(2,d0+extent);
  const scan=Array.from({length:37},(_,i)=>{
    const d=from+i*(to-from)/36,r=Math.abs(d-d0)<1e-14?result:compute({...pcet,displacementA:d},true,null);
    progress(i+1,37);
    return {d,H:r.H.log10Rate,D:r.D.log10Rate,converged:r.converged};
  });
  return {...result,scan,referenceConverged:result.converged,converged:result.converged&&scan.every(r=>r.converged)};
}
globalThis.AetherPCET=Object.freeze({calculate,ranges,study,validate});
})();
