;(()=>{
'use strict';
// Rončević et al., Science, DOI 10.1126/science.aea3321, supplementary
// section 3.1, eqs. 1–15 and Fig. S3. Orbitals on a doubly substituted
// cyclocarbon. Atomic indices are zero-based internally.
const doi='10.1126/science.aea3321';
const tr=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const need=(test,msg)=>{if(!test)throw Error(msg)};
function topology(m){
  const {atoms,links}=m;
  const hint=tr('Draw one neutral carbon ring with two substituents and double bonds on one arc, alternating single and triple bonds on the other. Try C13Cl2 or C11Cl2.',
    '炭素の輪を描き、2か所に塩素などを付けます。片側は二重結合、反対側は単結合と三重結合を交互に。例 C13Cl2、C11Cl2');
  need(!m.charge&&Array.isArray(links),hint);
  const neighbors=atoms.map(()=>[]);
  for(const [a,b,k] of links){
    need(a!==b&&neighbors[a]&&neighbors[b]&&[1,2,3].includes(k),hint);
    neighbors[a].push([b,k]);neighbors[b].push([a,k]);
  }
  const carbon=i=>atoms[i].el==='C';
  const ring=atoms.map((a,i)=>i).filter(carbon);
  const ends=atoms.map((a,i)=>i).filter(i=>!carbon(i));
  need(ends.length===2&&ends.every(i=>['H','F','Cl','Br','I'].includes(atoms[i].el)&&neighbors[i].length===1&&neighbors[i][0][1]===1),hint);
  const [a,b]=ends.map(i=>neighbors[i][0][0]);
  need(a!==b&&carbon(a)&&carbon(b)&&ring.every(i=>neighbors[i].filter(([j])=>carbon(j)).length===2),hint);
  const order=[],bonds=[];
  let i=a,prev=-1;
  do{
    need(!order.includes(i),hint);
    order.push(i);
    const edge=neighbors[i].find(([j,k])=>carbon(j)&&j!==prev&&(prev!==-1||k===2));
    need(edge,hint);
    bonds.push(edge[1]);prev=i;i=edge[0];
  }while(i!==a);
  const n=order.length,split=order.indexOf(b);
  need(n===ring.length&&split>=2&&n-split>=3&&(n-split)%2===1&&
    bonds.every((k,j)=>k===(j<split?2:(j-split)%2?3:1)),hint);
  return {order,bonds,ends,split,n,size:2*n-2,qubits:Math.ceil(Math.log2(2*n-2)),
    paper:n===13&&split===6&&ends.every(i=>atoms[i].el==='Cl')};
}
function localAxes({split,bonds},degrees){
  // The two p orbitals on an sp atom span a plane, so their local basis
  // may be rotated to the same axes at every sp atom. Only the two lone
  // p orbitals on sp² atoms need explicit opposite rotations.
  const theta=degrees*Math.PI/180;
  let idx=0;
  return bonds.map((_,i)=>i===0||i===split?[[idx++,i===0?-theta:theta]]:[[idx++,0],[idx++,Math.PI/2]]);
}
function hopping(graph,degrees,{delta,across}){
  const {n,split,bonds,size}=graph,axes=localAxes(graph,degrees);
  const h=Array.from({length:size},()=>new Float64Array(size));
  function link(i,j,t){
    for(const [p,x] of axes[i])for(const [q,y] of axes[j])
      h[p][q]=h[q][p]=-t*Math.cos(x-y);
  }
  bonds.forEach((k,i)=>link(i,(i+1)%n,1+(k-2)*delta));
  for(const center of [0,split])link((center+n-1)%n,(center+1)%n,across);
  return h;
}
// Prepare a real normalized one-particle state with uniformly controlled
// RY rotations, decomposed via a Walsh transform and cyclic Gray code.
// Padding never introduces extra levels in the orbital eigensolver.
function prepare(vector){
  const qubits=Math.ceil(Math.log2(vector.length)),gates=[];
  const gray=i=>i^(i>>1);
  let v=new Float64Array(2**qubits);
  v.set(vector);
  for(let w=0;w<qubits;w++){
    const n=v.length/2,angles=new Float64Array(n),norms=new Float64Array(n),layer=[];
    for(let i=0;i<n;i++){
      const x=v[2*i],y=v[2*i+1];
      angles[i]=2*Math.atan2(y,x);norms[i]=Math.hypot(x,y);
    }
    for(let step=1;step<n;step*=2)for(let i=0;i<n;i+=2*step)for(let j=i;j<i+step;j++){
      const x=angles[j],y=angles[j+step];
      angles[j]=x+y;angles[j+step]=x-y;
    }
    for(let i=0;i<n;i++){
      layer.push({op:'RY',angle:angles[gray(i)]/n,wires:[w]});
      if(n>1)layer.push({op:'CX',wires:[w+1+Math.log2(gray(i)^gray((i+1)%n)),w]});
    }
    gates.unshift(...layer);v=norms;
  }
  return {format:'aether.circuit.v1',id:'ring-orbital',name:'Ring orbital',qubits,initial:'zero',parameters:{},gates};
}
// Embed the *same* local frames as in hopping(). No assumed winding is
// applied to the eigenvectors. The SI uses an orthogonal site basis. The
// normalized STO-3G 2p radial part (as in chem.js) is a plotting convention
// only: it never enters the Hamiltonian, nor does it give an SCF density.
function orbitalBasis(m,graph,degrees){
  const {order,ends,n,split}=graph;
  const atoms=m.atoms.map(a=>({...a})),basis=[];
  const xyz=i=>[atoms[i].x,atoms[i].y,atoms[i].z];
  const dot=(a,b)=>a.reduce((s,x,j)=>s+x*b[j],0);
  const add=(a,b,w=1)=>a.map((x,j)=>x+w*b[j]);
  const mix=(a,b,t)=>a.map((x,j)=>Math.cos(t)*x+Math.sin(t)*b[j]);
  const cross=([x,y,z],[a,b,c])=>[y*c-z*b,z*a-x*c,x*b-y*a];
  const unit=v=>{
    const len=Math.hypot(...v);
    need(Number.isFinite(len)&&len>1e-9,tr('Check the 3D ring coordinates.','輪の3D座標を確認してください。'));
    return v.map(x=>x/len);
  };
  // Orient the least-squares normal by the actual traversal of the ring.
  // This makes the reconstruction covariant even after a rigid rotation.
  const center=order.map(xyz).reduce((s,r)=>add(s,r,1/n),[0,0,0]);
  const ring=order.map(i=>add(xyz(i),center,-1));
  const area=unit(ring.reduce((s,x,i)=>add(s,cross(x,ring[(i+1)%n])),[0,0,0]));
  const fit=Dynamics.eigen([0,1,2].map(j=>[0,1,2].map(k=>ring.reduce((s,x)=>s+x[j]*x[k],0))));
  const normal=fit[0].vector.map(x=>dot(fit[0].vector,area)<0?-x:x);
  const alpha=[2.9412494,.6834831,.2222899],c=[.15591627,.60768372,.39195739];
  const norm2=alpha.reduce((s,a,i)=>s+c[i]*alpha.reduce((v,b,j)=>v+c[j]*(2*Math.sqrt(a*b)/(a+b))**2.5,0),0);
  const w=alpha.map((a,i)=>c[i]*(2*a/Math.PI)**.75*Math.sqrt(4*a/norm2));
  const axes=localAxes(graph,degrees);
  for(let i=0;i<n;i++){
    const atom=order[i],r=xyz(atom);
    let outward;
    if(i===0||i===split){
      const end=ends[+(i===split)],bond=add(xyz(end),r,-1);
      outward=unit(add(bond,normal,-dot(bond,normal)));
      // Tilt the C–X bond without changing its length. Its lone π axis
      // stays perpendicular to that bond. Keep the user's input untouched.
      const [x,y,z]=add(r,mix(outward,normal,-axes[i][0][1]),Math.hypot(...bond));
      Object.assign(atoms[end],{x,y,z});
    }else{
      const tangent=add(ring[(i+1)%n],ring[(i+n-1)%n],-1);
      outward=unit(cross(tangent,normal));
    }
    for(const [k,angle] of axes[i]){
      const [x,y,z]=mix(normal,outward,angle);
      basis[k]={atom,r:r.map(v=>v/.529177210544),axis:-2,l:1,label:'C 2pπ',alpha,w,
        terms:[[x,1,0,0],[y,0,1,0],[z,0,0,1]]};
    }
  }
  return {atoms,basis};
}
function orbitals(m,config,degrees){
  const graph=topology(m),{delta,across}=config;
  need(Number.isFinite(degrees)&&Math.abs(degrees)<=90&&Number.isFinite(delta)&&delta>=0&&delta<1&&
    Number.isFinite(across)&&Math.abs(across)<=1,tr('Check tilt and hopping parameters.','傾きと結合の設定を確認してください。'));
  const h=hopping(graph,degrees,config),{atoms,basis}=orbitalBasis(m,graph,degrees),lumo=graph.n-1;
  let maxResidual=0;
  const levels=Dynamics.eigen(h).map(({vector,value},k)=>{
    const {re,im}=NitrogenCircuit.statevector(prepare(vector));
    const coefficients=Array.from(re.slice(0,h.length));
    const hv=h.map(row=>row.reduce((s,v,j)=>s+v*coefficients[j],0));
    const energy=hv.reduce((s,x,i)=>s+x*coefficients[i],0);
    const residual=Math.hypot(...hv.map((x,i)=>x-energy*coefficients[i]));
    maxResidual=Math.max(maxResidual,residual,Math.abs(energy-value),Math.abs(Math.hypot(...coefficients)-1),
      Math.hypot(...im),Math.hypot(...re.slice(h.length)));
    return {energy,occupation:k<lumo?2:0,coefficients};
  });
  need(maxResidual<1e-9,tr('Circuit orbital consistency check failed.','回路で求めた軌道の照合に失敗しました。'));
  return {atoms,links:m.links.map(e=>e.slice()),basis,orbitals:levels,homo:lumo-1,lumo,degrees,
    unit:'t₀',model:'π tight-binding',maxResidual,simulations:levels.length};
}
function evaluate(graph,degrees,config){
  const h=hopping(graph,degrees,config),occ=graph.n-1;
  // Classical Ritz vectors provide state-preparation angles. Energies
  // below are the actual statevector expectation values, checked against
  // the classical spectrum. This is not variational quantum chemistry.
  const orbitals=Dynamics.eigen(h);
  let residual=0;
  const levels=orbitals.slice(0,occ+1).map(({vector,value})=>{
    const {re}=NitrogenCircuit.statevector(prepare(vector));
    let energy=0;
    for(let i=0;i<h.length;i++)for(let j=0;j<i;j++)energy+=2*h[i][j]*re[i]*re[j];
    residual=Math.max(residual,Math.abs(energy-value));
    return energy;
  });
  need(residual<1e-9,tr('Circuit consistency check failed.','回路のエネルギーの照合に失敗しました。'));
  const bending=config.stiffness*Math.sin(degrees*Math.PI/180)**2;
  const paired=2*levels.slice(0,occ).reduce((s,x)=>s+x,0)+bending;
  return {degrees,paired,promoted:paired+levels[occ]-levels[occ-1],levels,residual};
}
async function scan(m,config,progress=()=>{}){
  const graph=topology(m);
  const {stiffness,delta,across,step}=config;
  need([stiffness,delta,across,step].every(Number.isFinite)&&stiffness>=0&&stiffness<=100&&delta>=0&&delta<1&&Math.abs(across)<=1&&step>=.1&&step<=5,
    tr('Use 0–100 for stiffness, 0 ≤ δ < 1, −1 to 1 for hopping and 0.1°–5° for spacing.',
       '曲げにくさは0～100、δ は0以上1未満、飛び越す強さは−1～1、角度の間隔は0.1～5°です。'));
  const rows=[],total=Math.ceil(25/step)+1;
  let last=performance.now();
  for(let i=0;i<total;i++){
    rows.push(evaluate(graph,Math.min(i*step,25),config));
    if(performance.now()-last>30||i===total-1){
      progress(i+1,total);
      await new Promise(r=>setTimeout(r,0));last=performance.now();
    }
  }
  const min=k=>rows.reduce((a,b)=>b[k]<a[k]-1e-12?b:a);
  const a=min('paired'),b=min('promoted');
  const h=hopping(graph,a.degrees,config);
  const homo=prepare(Dynamics.eigen(h)[graph.n-2].vector);
  return {doi,model:'SI Eq. 15 · independent electrons · tilt in degrees · energies in units of t0',
    backend:'Aether statevector · classical Jacobi eigenvectors · RY/CX preparation · exact expectation values',
    graph,config,rows,paired:a,promoted:b,homo,simulations:total*graph.n,
    maxError:Math.max(...rows.map(x=>x.residual))};
}
function csv(r){
  return ['tilt_deg,paired_t0,promoted_t0,residual_t0,k_over_t0,delta,tnnn_over_t0',
    ...r.rows.map(p=>[p.degrees,p.paired,p.promoted,p.residual,r.config.stiffness,r.config.delta,r.config.across].join(','))].join('\r\n')+'\r\n';
}
globalThis.RingCircuit=Object.freeze({topology,hopping,prepare,evaluate,orbitals,scan,csv});
})();
