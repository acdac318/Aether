// Ideal phase estimation for the H2 even singlet model. Counting bit zero is least significant.
;(()=>{
'use strict';
function run(options={}){
  const allowed=['hardware','distance','bits','seed','shots','initial','minHa','maxHa'];
  if(!options||Object.keys(options).some(k=>!allowed.includes(k)))throw Error('Unexpected QPE option');
  const {distance=.74,bits=9,seed=42,shots=4096,initial='hf',minHa=-3,maxHa=3}=options;
  if(![bits,shots,seed].every(Number.isInteger)||bits<2||bits>12||seed<0||seed>2147483647||shots<1||shots>100000||!['hf','vqe'].includes(initial))throw Error('QPE requires 2–12 bits, 1–100000 shots, seed 0–2147483647 and hf or vqe');
  const model=Quantum.run(distance),{i,x,z}=model.hamiltonian,r=Math.hypot(x,z);
  if(![minHa,maxHa].every(Number.isFinite)||minHa>=i-r||maxHa<=i+r||minHa< -100||maxHa>100)throw Error('QPE window must contain both energies strictly and lie in [-100,100] Ha');
  const n=2**bits,gap=maxHa-minHa,binHa=gap/n,angle=Math.atan2(x,z),theta=initial==='hf'?0:model.theta;
  const p=Math.cos((theta-angle)/2)**2;
  const levels=[{energy:i-r,weight:1-p},{energy:i+r,weight:p}];
  const gates=[],target=bits;
  if(theta)gates.push(['ry',target,theta]);
  gates.push(['ry',target,-angle]);
  const phase=v=>2*Math.PI*(v-Math.round(v));
  for(let a=0;a<bits;a++){
    gates.push(['h',a],['p',a,phase((i+r-minHa)*2**a/gap)],['cp',a,target,phase(-2*r*2**a/gap)]);
  }
  gates.push(['ry',target,angle]);
  for(let a=0;a<Math.floor(bits/2);a++)gates.push(['swap',a,bits-1-a]);
  for(let a=0;a<bits;a++){
    for(let b=0;b<a;b++)gates.push(['cp',b,a,-Math.PI/2**(a-b)]);
    gates.push(['h',a]);
  }
  // Squared inverse-DFT kernel. Different target eigenstates add incoherently.
  const cdf=[],probabilities=[];
  let total=0;
  for(let a=0;a<n;a++){
    let prob=0;
    for(const l of levels){
      const t=(l.energy-minHa)/gap-a/n,u=Math.PI*(t-Math.round(t));
      prob+=l.weight*(Math.abs(u)<1e-14?1:(Math.sin(n*u)/(n*Math.sin(u)))**2);
    }
    total+=prob;cdf.push(total);probabilities.push(prob);
  }
  if(Math.abs(total-1)>1e-9)throw Error('QPE normalization failed');
  let rng=seed;
  let counts={};
  if(!options.hardware)for(let a=0;a<shots;a++){
    rng=(Math.imul(1664525,rng)+1013904223)>>>0;
    const u=(rng/4294967296)*total;
    let l=0,h=n-1;
    while(l<h){const m=(l+h)>>1;if(u<cdf[m])h=m;else l=m+1}
    const word=l.toString(2).padStart(bits,'0');counts[word]=(counts[word]||0)+1;
  }

  const qasm=['OPENQASM 2.0;','include "qelib1.inc";','qreg q['+(bits+1)+'];','creg c['+bits+'];'];
  const num=a=>a.toFixed(17);
  for(const [op,a,b,c] of gates){
    if(op==='h')qasm.push('h q['+a+'];');
    if(op==='ry'||op==='p')qasm.push((op==='p'?'u1':'ry')+'('+num(b)+') q['+a+'];');
    if(op==='cp')qasm.push('cu1('+num(c)+') q['+a+'],q['+b+'];');
    if(op==='swap')qasm.push('cx q['+a+'],q['+b+'];','cx q['+b+'],q['+a+'];','cx q['+a+'],q['+b+'];');
  }
  for(let a=0;a<bits;a++)qasm.push('measure q['+a+'] -> c['+a+'];');
  const twoQubitGates=qasm.filter(line=>/^(?:cx|cu1)\b/.test(line)).length;
  if(options.hardware){
    const request=Quantum.job('QPE',shots,[distance,bits,initial,minHa,maxHa]);
    Quantum.addCircuit(request,'phase',qasm.join('\n')+'\n',bits);
    if(options.hardware==='prepare')return request;
    counts=Quantum.measured(request,options.hardware,0).counts;
  }
  const peaks=Object.entries(counts).map(([word,count])=>({word,count,energyHa:minHa+parseInt(word,2)*binHa})).sort((a,b)=>b.count-a.count||a.energyHa-b.energyHa);
  return {format:'aether.qpe.v1',twoQubitGates,measurements:options.hardware,simulation:!options.hardware,model:'H2 STO-3G even singlet, one target qubit',distance,bits,seed,shots,initial,minHa,maxHa,binHa,
    modeHa:peaks[0].energyHa,levels,counts,peaks:peaks.slice(0,12),probabilities,gates,qasm:qasm.join('\n')+'\n',
    caution:'Analytic one-qubit evolution. A sampled mode need not be the ground state. Phases wrap at the energy window.'};
}
globalThis.AetherQPE=Object.freeze({run});
})();
