// Fixed-distance, weak electronic coupling. Distinct harmonic wells, thermal initial state.
// JS uses a normalized overlap recurrence independently of Python's quadrature.
;(()=>{
'use strict';
const mp=1.67262192595e-27,md=3.3435837768e-27,hbar=1.0545718176461565e-34,e=1.602176634e-19,hEv=hbar/e;
const logsum=(a,b)=>a===-Infinity?b:b===-Infinity?a:Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
const finite=x=>Number.isFinite(x)&&x>0?x:null;
const ranges={couplingEV:[1e-12,1],lambdaEV:[.001,20],deltaGEV:[-20,20],donorCm:[100,5000],acceptorCm:[100,5000],displacementA:[0,2],temperature:[10,2000],levels:[2,64]};
function isotope(p,mass){
  const scale=2*Math.PI*299792458*100*Math.sqrt(mp/mass);
  const donor=p.donorCm*scale,acceptor=p.acceptorCm*scale;
  const a=mass*donor/hbar,b=mass*acceptor/hbar,d=p.displacementA*1e-10;
  const A=Math.sqrt(2*a)*b*d/(a+b),B=-Math.sqrt(2*b)*a*d/(a+b),C=(a-b)/(a+b),D=2*Math.sqrt(a*b)/(a+b);
  const kT=1.380649e-23*p.temperature/e,lambda=p.lambdaEV,n=p.levels,N=n+8;
  const norm=Math.log(D)-d*d*a*b/(a+b),thermal=Math.log(-Math.expm1(-hEv*donor/kT));
  const logPref=Math.log(2*Math.PI/hEv)+2*Math.log(p.couplingEV)-.5*Math.log(4*Math.PI*lambda*kT);
  let total=-Infinity,retained=-Infinity,extended=-Infinity,channels=[],base;
  // Factor S00 out to avoid early underflow.
  const S=Array.from({length:N},()=>new Float64Array(N));S[0][0]=1;
  for(let j=1;j<N;j++)S[0][j]=(B*S[0][j-1]-(j>1?C*Math.sqrt(j-1)*S[0][j-2]:0))/Math.sqrt(j);
  for(let i=0;i<N;i++){
    const pop=thermal-i*hEv*donor/kT;
    let normRow=0;
    for(let j=0;j<N;j++){
      if(i)S[i][j]=(A*S[i-1][j]+(i>1?C*Math.sqrt(i-1)*S[i-2][j]:0)+(j?D*Math.sqrt(j)*S[i-1][j-1]:0))/Math.sqrt(i);
      if(!S[i][j])continue;
      const l=norm+2*Math.log(Math.abs(S[i][j]));
      normRow+=Math.exp(l);
      const gap=p.deltaGEV+hEv*((j+.5)*acceptor-(i+.5)*donor);
      const barrier=(gap+lambda)**2/(4*lambda*kT),logRate=logPref+pop+l-barrier;
      extended=logsum(extended,logRate);
      if(i>=n||j>=n)continue;
      if(!i&&!j)base={zeroPoint:-barrier,overlap:norm,population:pop,origin:logRate};
      retained=logsum(retained,pop+l);
      total=logsum(total,logRate);
      channels.push({fromLevel:i,toLevel:j,overlapSquared:Math.exp(l),deltaGEV:gap,logRate});
    }
    if(!Number.isFinite(normRow)||normRow>1.00001)throw Error('Overlap recurrence unstable. Reduce levels or use the Python quadrature solver.');
  }
  const terms=channels.filter(x=>x.logRate-total>=-40).sort((a,b)=>b.logRate-a.logRate).slice(0,32)
    .map(({logRate,...row})=>({...row,fraction:Math.exp(logRate-total),ratePerSecond:finite(Math.exp(logRate))}));
  const {origin,...factors}=base;
  factors.excitedChannels=total-origin;
  return {massKg:mass,log10Rate:total/Math.LN10,ratePerSecond:finite(Math.exp(total)),overlap00Squared:Math.exp(norm),
    truncationChange:Math.max(0,-Math.expm1(total-extended)),missingOverlapWeight:Math.max(0,-Math.expm1(retained)),
    omittedPopulation:Math.exp(-n*hEv*donor/kT),channels:terms,factors};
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
function calculate(options){
  const p=validate(options);
  const H=isotope(p,mp),D=isotope(p,md),log10Kie=H.log10Rate-D.log10Rate;
  const kieFactors=Object.fromEntries(Object.keys(H.factors).map(k=>[k,finite(Math.exp(H.factors[k]-D.factors[k]))]));
  const converged=[H,D].every(x=>x.truncationChange<1e-4&&x.omittedPopulation<1e-6);
  return {format:'aether.pcet-model.v1',model:'nonadiabatic, fixed-distance, displaced harmonic wells',input:p,H,D,kie:finite(10**log10Kie),log10Kie,kieFactors,converged};
}
// The reference point and the plotted profile use exactly the same solver.
// Keep results separate from rendering so a saved task never re-evaluates them.
function study(job,progress=()=>{}){
  const {pcet,values,parameter}=job;
  if(job.mode==='pcetScan'){
    if(!Object.hasOwn(ranges,parameter)||!Array.isArray(values)||values.length<2)throw Error('Invalid PCET scan');
    const rows=values.map((v,i)=>{
      const r=calculate({...pcet,[parameter]:v});
      progress(i+1,values.length);
      return [v,r.H.log10Rate,r.D.log10Rate,r.kie,r.converged];
    });
    return {rows,converged:rows.every(row=>row[4])};
  }
  if(job.kind!=='PCET')throw Error('Invalid PCET request');
  const result=calculate(pcet),d0=pcet.displacementA;
  const extent=Math.max(.09,Math.min(.24,d0*.6)),from=Math.max(0,d0-extent),to=Math.min(2,d0+extent);
  const scan=Array.from({length:37},(_,i)=>{
    const d=from+i*(to-from)/36,r=Math.abs(d-d0)<1e-14?result:calculate({...pcet,displacementA:d});
    progress(i+1,37);
    return {d,H:r.H.log10Rate,D:r.D.log10Rate,converged:r.converged};
  });
  return {...result,scan,referenceConverged:result.converged,converged:result.converged&&scan.every(r=>r.converged)};
}
globalThis.AetherPCET=Object.freeze({calculate,ranges,study,validate});
})();
