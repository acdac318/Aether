// QML educational solver. Jordan-Wigner determinant amplitudes ordered
// by (occupied alpha, occupied beta). See docs/kernel-pes.md for target conventions.
;(()=>{
'use strict';
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const ix=n=>Array.from({length:n},(_,i)=>i);
function prepare([a,b,d]){
  const x=Math.cos(a)*Math.cos(b),z=Math.sin(a)*Math.sin(b);
  return [x*Math.cos(d)-z*Math.sin(d),Math.cos(a)*Math.sin(b),
    Math.sin(a)*Math.cos(b),x*Math.sin(d)+z*Math.cos(d)];
}
function expectation(lower,theta){
  const v=prepare(theta);
  let e=0,k=0;
  for(let i=0;i<4;i++)for(let j=0;j<=i;j++)e+=(i===j?1:2)*lower[k++]*v[i]*v[j];
  return e;
}
function factor(K,ridge){
  const L=K.map(a=>a.map(()=>0));
  for(let i=0;i<K.length;i++)for(let j=0;j<=i;j++){
    let v=K[i][j]+(i===j?ridge:0);
    for(let k=0;k<j;k++)v-=L[i][k]*L[j][k];
    if(i===j&&!(v>0))throw Error('Ill-conditioned kernel');
    L[i][j]=i===j?Math.sqrt(v):v/L[j][j];
  }
  return y=>{
    const a=y.slice();
    for(let i=0;i<a.length;i++){for(let j=0;j<i;j++)a[i]-=L[i][j]*a[j];a[i]/=L[i][i]}
    for(let i=a.length-1;i>=0;i--){for(let j=i+1;j<a.length;j++)a[i]-=L[j][i]*a[j];a[i]/=L[i][i]}
    return a;
  };
}
const gram=(xs,f)=>xs.map(x=>xs.map(y=>f(x,y)));
const sub=(K,T)=>T.map(i=>T.map(j=>K[i][j]));
const fidelity=(x,y)=>Math.min(1,dot(x,y)**2);
const candidates=[.1,.25,.5,1,2,5];
function fit(K,T,y,ridge){
  const solve=factor(sub(K,T),ridge),alpha=solve(T.map(i=>y[i]));
  const means=[],sd=[];
  K.forEach((row,i)=>{
    const k=T.map(j=>row[j]);means.push(dot(k,alpha));
    sd.push(Math.sqrt(Math.max(0,K[i][i]-dot(k,solve(k)))));
  });
  const errors=means.map((v,i)=>v-y[i]);
  // Exact leave-one-out residuals for zero-mean GP with fixed noise.
  const loo=Math.sqrt(alpha.reduce((s,v,i)=>{
    const diag=solve(T.map((_,j)=>+(j===i)))[i];
    return s+(v/diag)**2;
  },0)/T.length);
  return {means,sd,errors,loo};
}
function features(data,{molecule='LiH',split='inner',trial=0,gamma='auto',target='qml',ridge=1e-6}={}){
  if(!['LiH','BeH2'].includes(molecule)||!['inner','outer'].includes(split)||
    !Number.isInteger(trial)||trial<0||trial>=10||!['qml','total'].includes(target)||
    !(Number.isFinite(ridge)&&ridge>=1e-12&&ridge<=.1)||
    !(gamma==='auto'||candidates.includes(gamma)))throw Error('Check PES parameters');
  const group=data[molecule],{samples}=group;
  const {training:T,optimized,angles,seed}=group[split][trial];
  const test=ix(samples.length).filter(i=>!T.includes(i));
  const states=angles.map(prepare);
  const F=gram(states,fidelity),x=samples.map(s=>s.r);
  return {molecule,split,trial,seed,target,x,training:T,test,F,ridge,gamma,
    vqe:T.map((i,k)=>expectation(samples[i].lower,optimized[k]))};
}
function run(data,options){
  const r=features(data,options);
  const {molecule,target,training:T,test,F,x,ridge,gamma}=r;
  const samples=data[molecule].samples;
  const base=samples.map(s=>target==='qml'?s.electronic:s.fixed+s.constant);
  // Training labels set the zero so no validation label controls a prediction.
  const origin=Math.min(...T.map(i=>base[i])),y=base.map(e=>(e-origin)*219474.63);
  const best=(widths,kernel)=>widths.map(width=>{
    const f=fit(kernel(width),T,y,ridge);
    return {...f,width,rmse:Math.sqrt(test.reduce((s,i)=>s+f.errors[i]**2,0)/test.length)};
  }).reduce((a,b)=>b.loo<a.loo?b:a);
  const quantum=best(gamma==='auto'?candidates:[gamma],g=>F.map(row=>row.map(v=>Math.exp((v-1)/g))));
  const classical=best([.1,.15,.25,.4,.6,1,2,4],ell=>gram(x.map(r=>Math.exp(-r)),(a,b)=>Math.exp(-.5*((a-b)/ell)**2)));
  return {...r,y,origin,quantum,classical};
}
// Optional multi-fidelity extension. Training geometries only can be acquired.
// The 15 optimized circuits are a sunk cost even when fewer labels are queried.
function adaptive(data,options={},budget=8,costs=Array(30).fill(1)){
  if(!Number.isInteger(budget)||budget<3||budget>15||costs.length!==30||
    !costs.every(c=>Number.isFinite(c)&&c>0))throw RangeError('Check label budget and costs');
  const r=features(data,options),g=data[r.molecule],pool=r.training;
  const {angles}=g[r.split][r.trial];
  const coarse=g.samples.map((s,i)=>expectation(s.lower,angles[i])+(r.target==='total'?s.constant:0));
  const abs=Array(30).fill(null),delta=Array(30).fill(null);
  function reveal(i){
    const s=g.samples[i];
    abs[i]=r.target==='total'?s.fixed+s.constant:s.electronic;
    delta[i]=(abs[i]-coarse[i])*219474.63;
  }
  const x=r.x.map(v=>Math.exp(-v));
  // Distance component protects against two geometries mapping to very similar states.
  const K=r.F.map((row,i)=>row.map((v,j)=>.5*Math.exp((v-1)/.25)+.5*Math.exp(-.5*((x[i]-x[j])/.12)**2)));
  const selected=[pool[0],pool[7],pool[14]];
  const history=[];
  let f;
  for(;;){
    for(const i of selected)if(abs[i]===null)reveal(i);
    f=fit(K,selected,delta,r.ridge);
    const remain=pool.filter(i=>!selected.includes(i));
    const solve=factor(sub(K,selected),r.ridge);
    const scores=remain.map(i=>{
      const v=solve(selected.map(j=>K[j][i]));
      let gain=0;
      for(const row of K)gain+=(row[i]-dot(selected.map(j=>row[j]),v))**2;
      return {i,gainPerCost:gain/(f.sd[i]**2+r.ridge)/costs[i]};
    }).sort((a,b)=>b.gainPerCost-a.gainPerCost);
    history.push({count:selected.length,next:scores[0]||null});
    if(selected.length===budget)break;
    selected.push(scores[0].i);
  }
  const origin=Math.min(...selected.map(i=>abs[i]));
  r.test.forEach(reveal);
  const y=abs.map(v=>v===null?null:(v-origin)*219474.63);
  const assess=means=>{
    const errors=means.map((v,i)=>y[i]===null?null:v-y[i]);
    return {means,errors,rmse:Math.sqrt(r.test.reduce((s,i)=>s+errors[i]**2,0)/r.test.length)};
  };
  const means=coarse.map((v,i)=>(v-origin)*219474.63);
  return {...r,origin,y,training:selected,quantum:assess(means.map((v,i)=>v+f.means[i])),
    classical:assess(means),adaptive:true,history,labelCost:selected.reduce((a,i)=>a+costs[i],0)};
}
globalThis.KernelPES=Object.freeze({run,adaptive,expectation,prepare,fidelity});
})();

