// One-dimensional active sampling. The output is a proposal, never a computed energy.
;(()=>{
'use strict';
const requireOk=(ok,msg)=>{if(!ok)throw Error(msg)};
const dot=(a,b)=>a.reduce((v,x,i)=>v+x*b[i],0);
function propose({observations,candidates,length,noise=.02,tolerance=.1,mode='explore',beta=2}){
  requireOk(Array.isArray(observations)&&observations.length>=2&&observations.length<=256&&observations.every(x=>Array.isArray(x)&&x.length===2&&x.every(Number.isFinite)),'Supply 2–256 observations (q in Å, energy in Ha).');
  requireOk(Array.isArray(candidates)&&candidates.length<=4096&&candidates.every(Number.isFinite)&&['explore','min','max'].includes(mode),'Check candidate coordinates and acquisition mode.');
  const xs=observations.map(r=>r[0]),lo=Math.min(...xs),hi=Math.max(...xs);
  requireOk(new Set(xs).size===xs.length&&hi>lo,'Each observed coordinate must occur once.');
  const ell=length??(hi-lo)/4;
  requireOk([ell,noise,tolerance,beta].every(Number.isFinite)&&ell>0&&noise>0&&tolerance>=0&&beta>0,'Length scale, noise, tolerance or beta is invalid.');
  const ref=observations.reduce((s,r)=>s+r[1]/xs.length,0),y=observations.map(r=>(r[1]-ref)*2625.49963948);
  const variance=Math.max(1,dot(y,y)/y.length);
  const k=(a,b)=>variance*Math.exp(-.5*((a-b)/ell)**2);
  const L=[];
  for(let i=0;i<xs.length;i++){
    const row=[];
    for(let j=0;j<=i;j++){
      const a=k(xs[i],xs[j])-dot(row,L[j]||row);
      if(i===j){requireOk(a+noise*noise>0,'Ill-conditioned data. Increase noise.');row.push(Math.sqrt(a+noise*noise))}
      else row.push(a/L[j][j]);
    }
    L.push(row);
  }
  const solve=b=>{
    const x=[];for(let i=0;i<L.length;i++)x.push((b[i]-dot(x,L[i]))/L[i][i]);
    return x;
  };
  const alpha=solve(y);
  const ranked=[...new Set(candidates)].filter(q=>xs.every(x=>Math.abs(x-q)>1e-9)).map(q=>{
    const v=solve(xs.map(x=>k(x,q))),mean=dot(v,alpha),std=Math.sqrt(Math.max(0,variance-dot(v,v)));
    const score=mode==='explore'?std:(mode==='max'?mean:-mean)+beta*std;
    return {q,estimatedHa:ref+mean/2625.49963948,sigmaKJmol:std,score};
  }).sort((a,b)=>b.score-a.score||a.q-b.q);
  const maxSigma=Math.max(0,...ranked.map(x=>x.sigmaKJmol));
  return {mode,length:ell,tolerance,maxSigma,stop:maxSigma<=tolerance,next:maxSigma<=tolerance?null:ranked[0],ranked,
    warning:'Gaussian process posterior with an RBF kernel. The uncertainty depends on model assumptions. Verify proposed points with the electronic engine.'};
}
globalThis.Acquisition=Object.freeze({propose});
})();

