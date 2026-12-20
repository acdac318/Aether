// Periodic, equal-weight, Gamma-centred spin-restricted samples. Energies in eV.
;(()=>{
'use strict';
const check=(v,m)=>{if(!v)throw Error(m)};
const dot=(a,b)=>a.reduce((s,x,j)=>s+x*b[j],0),cross=([x,y,z],[a,b,c])=>[y*c-z*b,z*a-x*c,x*b-y*a];
const at=(r,keys)=>keys.map(i=>r[i]);
function grid(r){
  const n=r.mesh,m=new Map(),bands=r.points[0]?.energiesEV.length;
  check(n.length===3&&n.every(i=>Number.isSafeInteger(i)&&i>=1)&&n[0]*n[1]*n[2]===r.points.length&&bands>1,'Invalid regular k mesh');
  const id=v=>v.map((q,i)=>(q%n[i]+n[i])%n[i]).join('/');
  for(const p of r.points){
    check(p.k.length===3&&p.k.every((x,j)=>Number.isFinite(x)&&Math.abs(n[j]*x-Math.round(n[j]*x))<1e-6)&&p.energiesEV.length===bands&&p.energiesEV.every(Number.isFinite),'Expected a Gamma-centered grid');
    m.set(id(p.k.map((v,i)=>Math.round(v*n[i]))),p);
  }
  check(m.size===r.points.length,'Duplicate k points');return {n,get:k=>m.get(id(k)),bands};
}
function dos(r,sigma=.12){
  check(Number.isFinite(sigma)&&sigma>=.005&&sigma<=2,'Broadening in eV');
  const n=r.points[0]?.weights?.[0]?.length||0;
  let lo=Infinity,hi=-Infinity;
  for(const p of r.points)for(const e of p.energiesEV){lo=Math.min(lo,e);hi=Math.max(hi,e)}
  lo-=6*sigma;hi+=6*sigma;
  const count=Math.ceil((hi-lo)/(sigma/4))+1,step=(hi-lo)/(count-1);
  check(Number.isFinite(count)&&count*(n+2)<2e6,'Increase DOS width');
  const values=Array.from({length:count},(_,i)=>[lo+i*step,...Array(n+1).fill(0)]);
  for(const p of r.points)p.energiesEV.forEach((v,j)=>{
    const w=p.weights?.[j];
    if(n)check(w?.length===n&&w.every(Number.isFinite)&&Math.abs(w.reduce((s,t)=>s+t,0)-1)<1e-4,'Unnormalized projections');
    for(let i=Math.max(0,Math.floor((v-lo-6*sigma)/step));i<=Math.min(count-1,Math.ceil((v-lo+6*sigma)/step));i++){
      const row=values[i],z=2*Math.exp(-.5*((row[0]-v)/sigma)**2)/(sigma*Math.sqrt(2*Math.PI)*r.points.length);
      row[1]+=z;
      for(let a=0;a<n;a++)row[2+a]+=z*w[a];
    }
  });
  return {sigmaEV:sigma,values,states:values.reduce((s,row)=>s+row[1]*step,0)};
}
function masses(r,cell){
  const {n,get}=grid(r);
  if(n.some(k=>k<3)||r.metallic||r.gapEV<=0)return null;
  // B=2pi A^-T. Cartesian second derivatives from a fractional Hessian.
  if([r.vbmK,r.cbmK].some(k=>k.some((x,i)=>Math.abs(x*n[i]-Math.round(x*n[i]))>1e-6)))return null;
  const transform=v=>cell[0].map((_,i)=>cell.map(a=>a[i]/(2*Math.PI))).map(a=>dot(a,v));
  const eye=[0,1,2].map(j=>[0,1,2].map(i=>+(i===j)));
  function mass(valence){
    const band=r.edgeIndex-(valence?1:0),k=(valence?r.vbmK:r.cbmK).map((x,i)=>Math.round(x*n[i]));
    const at=(a=3,b=3,d=0,f=0)=>get(k.map((v,i)=>v+(a===i?d:0)+(b===i?f:0))).energiesEV;
    const energies=at(),e=energies[band];
    if(!Number.isFinite(e)||energies.some((x,i)=>i!==band&&Math.abs(x-e)<1e-4))return {status:'degenerate'};
    const E=(...v)=>at(...v)[band];
    const H=eye.map((_,i)=>eye.map((_,j)=>i===j?n[i]**2*(E(i,3,1)+E(i,3,-1)-2*e):
      n[i]*n[j]*(E(i,j,1,1)-E(i,j,1,-1)-E(i,j,-1,1)+E(i,j,-1,-1))/4));
    const M=eye.map((_,i)=>transform(H.map(col=>transform(col)[i])).map(v=>v*(valence?-1:1)));
    const curv=M.map((row,i)=>row[i]);
    return {status:curv.every(v=>v>1e-8)?'sampled':'check curvature',cartesianCurvatureEVAngstrom2:M,axisMassMe:curv.map(v=>v>1e-8?7.61996423/v:null)};
  }
  return {electron:mass(false),hole:mass(true)};
}
function surface(r,cell,iso=r.fermiEV){
  const {n,get,bands}=grid(r);
  if(n.some(k=>k<2))return [];
  const vol=dot(cell[0],cross(cell[1],cell[2]));check(Math.abs(vol)>1e-7,'Check cell');
  const b=cell.map((_,i)=>cross(cell[(i+1)%3],cell[(i+2)%3]).map(v=>2*Math.PI*v/vol));
  const map=v=>b[0].map((_,i)=>dot(v,b.map(a=>a[i])));
  const tris=[],cells=[[0,1,3,7],[0,3,2,7],[0,2,6,7],[0,6,4,7],[0,4,5,7],[0,5,1,7]];
  for(let i=0;i<n[0];i++)for(let j=0;j<n[1];j++)for(let k=0;k<n[2];k++){
    const u=Array.from({length:8},(_,m)=>[i,j,k].map((l,a)=>l-Math.floor(n[a]/2)+((m>>a)&1)));
    const p=u.map(get),v=u.map(q=>map(q.map((x,a)=>x/n[a])));
    for(let s=0;s<bands;s++){
      const e=p.map(x=>x.energiesEV[s]-iso);
      if(!e.some(x=>x<0)||e.every(x=>x<0))continue;
      for(const t of cells){
        const a=t.filter(m=>e[m]<0),c=t.filter(m=>e[m]>=0);
        if(!a.length||!c.length)continue;
        const cut=(m,l)=>v[m].map((x,i)=>x+e[m]/(e[m]-e[l])*(v[l][i]-x));
        const z=a.flatMap(m=>c.map(l=>cut(m,l)));
        tris.push([z[0],z[1],z[2]]);
        if(z.length===4)tris.push([z[1],z[3],z[2]]);
        check(tris.length<=150000,'Fermi mesh too large');
      }
    }
  }
  return tris;
}
globalThis.CrystalAnalysis=Object.freeze({grid,dos,masses,surface});
})();
