// Small real generalized eigensystems shared by the nuclear and band lessons.
// Inputs are integrals, operators and (where stated) frozen fields. No sampled outcomes.
;(()=>{
'use strict';
const series=(n,fn)=>Array.from({length:n},(_,i)=>fn(i));
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
const required=(ok,reason)=>{if(!ok)throw Error(reason)};
function solve(h,s){
  const n=Math.sqrt(h.length);
  required(Number.isInteger(n)&&s.length===h.length,'Inconsistent operator dimensions');
  // S = L Lᵀ. Use triangular solves for the congruence and back-transform.
  const l=new Float64Array(n*n);
  for(let i=0;i<n;i++)for(let j=0;j<=i;j++){
    let v=s[n*i+j];
    for(let k=0;k<j;k++)v-=l[n*i+k]*l[n*j+k];
    if(i===j){required(v>1e-12,'Overlap lost rank');l[n*i+j]=Math.sqrt(v)}
    else l[n*i+j]=v/l[n*j+j];
  }
  const a=Float64Array.from(h),v=new Float64Array(n*n);
  for(let j=0;j<n;j++){
    v[j*n+j]=1;
    for(let i=0;i<n;i++){
      for(let k=0;k<i;k++)a[i*n+j]-=l[i*n+k]*a[k*n+j];
      a[i*n+j]/=l[i*n+i];
    }
  }
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    for(let k=0;k<j;k++)a[i*n+j]-=l[j*n+k]*a[i*n+k];
    a[i*n+j]/=l[j*n+j];
  }
  for(let sweep=0;sweep<60;sweep++){
    let off=0;
    for(let p=0;p<n;p++)for(let q=p+1;q<n;q++){
      const b=a[p*n+q];
      if(Math.abs(b)<2e-14)continue;
      off++;
      const z=(a[q*n+q]-a[p*n+p])/(2*b);
      const t=(z<0?-1:1)/(Math.abs(z)+Math.hypot(z,1));
      const c=1/Math.hypot(1,t),d=c*t;
      a[p*n+p]-=t*b;a[q*n+q]+=t*b;a[p*n+q]=a[q*n+p]=0;
      for(let i=0;i<n;i++){
        if(i!==p&&i!==q){
          const x=a[i*n+p],y=a[i*n+q];
          a[i*n+p]=a[p*n+i]=c*x-d*y;
          a[i*n+q]=a[q*n+i]=d*x+c*y;
        }
        const x=v[i*n+p],y=v[i*n+q];
        v[i*n+p]=c*x-d*y;v[i*n+q]=d*x+c*y;
      }
    }
    if(!off)break;
    required(sweep<59,'Jacobi diagonalization failed');
  }
  const order=series(n,i=>i).sort((i,j)=>a[i*n+i]-a[j*n+j]);
  const eigenvalues=order.map(i=>a[i*n+i]);
  const vector=series(n,i=>v[i*n+order[0]]);
  for(let i=n-1;i>=0;i--){
    for(let j=i+1;j<n;j++)vector[i]-=l[j*n+i]*vector[j];
    vector[i]/=l[i*n+i];
  }
  required(eigenvalues.every(Number.isFinite)&&vector.every(Number.isFinite),'Non-finite eigensystem');
  return {eigenvalues,vector};
}
const projector=(c,k=1)=>c.flatMap(x=>c.map(y=>k*x*y));
function nuclei(distance=.74,df=false,data=packageResources.lessonMatrices,report=()=>{}){
  const m=data.molecular[Math.round(100*distance)];
  required(m&&Math.abs(distance*100-Math.round(100*distance))<1e-8,'Unsupported H₂ distance');
  const bohr=data.bohr;
  function one(p,isotope){
    const history=[];
    let de=df?p.electronicDensity:m.overlap.map(()=>2/m.overlap.reduce((a,b)=>a+b,0));
    for(let i=0;i<120;i++){
      const f=p.h.map((x,j)=>x+(df?p.epcPotential[j]:0)-de.reduce((s,y,k)=>s+y*p.mixed[k*81+j],0));
      const {vector:c,eigenvalues}=solve(f,p.s);
      const dp=projector(c);
      let energy=null,residual=null;
      if(!df){
        const core=m.core.map((x,j)=>x-dp.reduce((s,y,k)=>s+y*p.mixed[j*81+k],0));
        const eri=(a,b,r,s)=>m.ee[8*a+4*b+2*r+s];
        const electronic=core.map((x,j)=>{
          const a=j>>1,b=j%2;
          for(let r=0;r<2;r++)for(let s=0;s<2;s++)
            x+=de[2*r+s]*(eri(a,b,r,s)-.5*eri(a,r,b,s));
          return x;
        });
        const next=projector(solve(electronic,m.overlap).vector,2);
        residual=Math.max(...de.map((x,k)=>Math.abs(x-next[k])));
        energy=dot(dp,p.h)+.5*(dot(de,core)+dot(de,electronic));
        const cycle={iteration:i+1,residual,energy,isotope};
        history.push(cycle);report(cycle);
        if(residual>1e-11){de=de.map((x,k)=>.25*x+.75*next[k]);continue}
      }
      const eigenResidual=Math.max(...c.map((_,j)=>Math.abs(c.reduce((sum,x,k)=>
        sum+x*(f[c.length*j+k]-eigenvalues[0]*p.s[c.length*j+k]),0))));
      required(eigenResidual<1e-9,'Nuclear eigenvector residual too large');
      const norm=dot(dp,p.s),variance=dot(dp,p.r2)-dot(dp,p.z)**2;
      required(Math.abs(norm-1)<1e-9&&variance>0,'Invalid nuclear density');
      const xs=series(51,k=>distance+(k-25)*.01);
      const density=xs.map(x=>{
        const z=(x-distance)/bohr;
        return c.reduce((sum,y,k)=>sum+y*Math.exp(-p.exponents[k]*z*z)*
          (p.polynomial[3*k]+z*(p.polynomial[3*k+1]+z*p.polynomial[3*k+2])),0)**2;
      });
      required(density.every(Number.isFinite),'Invalid density slice');
      return {xs,density,norm,rms:bohr*Math.sqrt(variance),cycles:i+1,energy,residual,eigenResidual,
        history,peak:density.indexOf(Math.max(...density))};
    }
    throw Error('Coupled nuclear and electronic densities did not converge');
  }
  return {H:one(m.H,'H'),D:df?null:one(m.D,'D')};
}

function diamond(intervals=2,input=packageResources.lessonMatrices.diamond,progress=()=>{},refine=false){
  required(Number.isInteger(intervals)&&intervals>=2&&intervals<=48,'Invalid Γ–X sampling');
  const {order,L}=input;
  let count=0;
  const total=intervals*(refine?4:1)+2;
  function sample(name,x){
    const re=name==='L'?L:order[0].slice(),im=new Float64Array(128);
    if(name!=='L')for(let n=1;n<order.length;n++){
      const r=order[n],c=Math.cos(Math.PI*n*x),s=Math.sin(Math.PI*n*x);
      for(let j=0;j<128;j++){
        const transpose=(j&64)+8*(j%8)+((j%64)>>3);
        re[j]+=c*(r[j]+r[transpose]);
        im[j]+=s*(r[j]-r[transpose]);
      }
    }
    // Real form of a Hermitian pencil. Every eigenvalue appears twice.
    function block(start){
      return series(256,i=>{
        const a=i>>4,b=i%16,j=start+8*(a%8)+b%8;
        return (a<8)===(b<8)?re[j]:a<8?-im[j]:im[j];
      });
    }
    const e=solve(block(0),block(64)).eigenvalues;
    for(let i=0;i<16;i+=2)required(Math.abs(e[i]-e[i+1])<1e-8,'Broken complex band pair');
    progress(++count,total);
    return {name,x,v:e[7],c:e[8]};
  }
  const coarse=[sample('Γ',0),sample('X',1),sample('L',null)];
  const fine=coarse.concat(series(intervals-1,j=>sample('Γ–X',(j+1)/intervals)));
  function edges(samples){
    const hi=samples.reduce((u,v)=>u.v>v.v?u:v),lo=samples.reduce((u,v)=>u.c<v.c?u:v);
    const gap=lo.c-hi.v;
    required(gap>0,'Band gap not resolved');
    return {samples,hi,lo,gap};
  }
  const levels=[edges(coarse),edges(fine)];
  // Double the path resolution twice using only new midpoints. Distinguish
  // sensitivity to this path from convergence of the density or basis.
  if(refine)for(const n of [intervals,2*intervals]){
    const added=series(n,i=>sample('Γ–X',(i+.5)/n));
    levels.push(edges(levels.at(-1).samples.concat(added)));
  }
  return levels;
}
function transfer(temperature=298.15,settings={},progress=()=>{}){
  const options={couplingEV:.001,lambdaEV:.5,deltaGEV:-.1,donorCm:3000,acceptorCm:2800,...settings,temperature};
  return series(21,i=>{
    const point=AetherPCET.calculate({...options,displacementA:.2+i*.01});
    required(point.converged&&point.kie>0&&point.H.ratePerSecond>0&&point.D.ratePerSecond>0,'Unresolved transfer channels');
    progress(i+1,21);
    return point;
  });
}
function strain(film=3.79){
  const base=3.905;
  required(Number.isFinite(film)&&film>=3.7&&film<=3.89,'Invalid film spacing');
  return series(101,i=>{
    const a=film+(base-film)*i/100;
    return {a,base,strain:100*(a/film-1),offset:14*(base-a),areaChange:100*((a/film)**2-1)};
  });
}
// Enumerate commensurate square surface cells. This compares geometry only.
function filmMatch(film,base,progress){
  let best;
  for(let n=1;n<=40;n++){
    for(let m=1;m<=40;m++){
      const stretch=100*(n*base/(m*film)-1);
      if(!best||Math.abs(stretch)<Math.abs(best.stretch)-1e-12)best={film:m,substrate:n,stretch};
    }
    progress(n,40);
  }
  return best;
}
function contacts(positions,gap,progress){
  required(Number.isInteger(gap)&&gap>0&&gap<=Math.floor(positions.length/2),'Invalid sequence separation');
  const matrix=series(positions.length,()=>Array(positions.length).fill(0));
  for(let i=0;i<positions.length;i++){
    const p=positions[i];
    required(p.length===3&&p.every(Number.isFinite),'Invalid coordinates');
    for(let j=0;j<i;j++)
      matrix[i][j]=matrix[j][i]=Math.hypot(...p.map((x,k)=>x-positions[j][k]));
    progress(i+1,positions.length);
  }
  // Search only eligible residues, even if an excluded residue is tied.
  const closest=matrix.map((d,i)=>d.reduce((best,v,j)=>
    Math.abs(i-j)>=gap&&(best<0||v<d[best])?j:best,-1));
  return {matrix,closest,positions};
}
function run({key,parameter,data,pcet,kernel},progress=()=>{}){
  const snapshot={key,parameter};
  if(key==='nitrogen'){
    const {points,cfg,signature,shots,seed,tex,sha,live}=data;
    const plans=data.plans||points.map(p=>NitrogenCircuit.compile(p,cfg));
    const aer=data.aer||NitrogenCircuit.sample(plans,seed,shots,sha);
    required(aer.shots===shots&&aer.seed===seed&&aer.sourceSHA256===sha&&
      aer.measurements.length===points.length,'Mismatched N₂ measurements');
    const standard=ENExpression.parse(ENExpression.standard).score;
    const edited=tex===ENExpression.standard?null:ENExpression.parse(tex).score;
    const rows=[],base=edited?[]:rows;
    for(const [i,p] of points.entries()){
      const evaluate=score=>ActiveSQD.nitrogen(p,score,shots,seed+1009*i,4,5,aer.measurements[i]);
      rows.push(evaluate(edited||standard));
      if(edited)base.push(evaluate(standard));
      progress(i+1,points.length);
    }
    return {...snapshot,rows,base,used:{cfg,signature,shots,seed,tex,live,aer,plans}};
  }
  if(key==='isotope'||key==='neo'){
    // Both exercises solve for a coupled NEO-HF reference. A frozen field
    // NEO-DFT solve is a separate, explicitly labelled comparison.
    const reference=nuclei(parameter,false,data,p=>progress(p.isotope==='H'?0:1,key==='neo'?3:2,p));
    if(key==='isotope'){progress(2,2);return {...snapshot,...reference}}
    progress(2,3);
    const {H}=nuclei(parameter,true,data);
    progress(3,3);
    return {...snapshot,H,reference};
  }
  if(key==='diamond')return {...snapshot,levels:diamond(parameter,data,progress,true)};
  if(key==='pcet')return {...snapshot,series:transfer(parameter,pcet,progress)};
  if(key==='interface'){
    const samples=strain(parameter);
    return {...snapshot,samples,match:filmMatch(parameter,samples[0].base,progress)};
  }
  if(key==='protein')return {...snapshot,...contacts(data,parameter,progress)};
  if(key==='kernel'){
    const {molecule='LiH',target='qml',split='inner',budget=15}=kernel||{};
    const trial=parameter-1;
    const splits=kernel?[split]:['inner','outer'];
    const runs={};
    for(const [i,mode] of splits.entries()){
      const options={molecule,target,split:mode,trial};
      const r=budget===15?KernelPES.run(data,options):KernelPES.adaptive(data,options,budget);
      required(r.training.length===budget&&r.test.every(k=>!r.training.includes(k))&&
        [r.quantum,r.classical].every(model=>Number.isFinite(model.rmse)&&model.means.every(Number.isFinite)),
        'Invalid kernel test result');
      runs[mode]=r;
      progress(i+1,splits.length);
    }
    return {...snapshot,runs,split};
  }
  throw Error('Unsupported lesson calculation');
}
function receive(input){
  const result=run(input,(done,total,detail)=>postMessage({progress:{done,total,detail}}));
  postMessage({result});
}
globalThis.AetherLessonPhysics=Object.freeze({nuclei,diamond,transfer,strain,run,receive});
})();

