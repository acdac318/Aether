// Quasi-Newton minimiser in redundant internal coordinates. Bohr and hartree inside.
// Lindh model Hessian, rational-function step, trust radius and BFGS updates.
;(() => {
  'use strict';
  const {sqrt,abs,exp,acos,atan2,PI,max,min,hypot,round}=Math,BOHR=.529177210544;
  const cov={H:.31,He:.28,Li:1.28,Be:.96,B:.84,C:.76,N:.71,O:.66,F:.57,Ne:.58,Na:1.66,Mg:1.41,Al:1.21,Si:1.11,P:1.07,S:1.05,Cl:1.02,Ar:1.06};
  const row=s=>s==='H'||s==='He'?0:['Li','Be','B','C','N','O','F','Ne'].includes(s)?1:2;
  const alpha=[[1,.3949,.3949],[.3949,.28,.28],[.3949,.28,.28]],rref=[[1.35,2.10,2.53],[2.10,2.87,3.40],[2.53,3.40,3.40]];
  const sub=(x,i,j)=>[x[3*i]-x[3*j],x[3*i+1]-x[3*j+1],x[3*i+2]-x[3*j+2]];
  const dot=(a,b)=>{let s=0;for(let i=0;i<a.length;i++)s+=a[i]*b[i];return s};
  const cross=([a,b,c],[x,y,z])=>[b*z-c*y,c*x-a*z,a*y-b*x];
  const norm=v=>sqrt(dot(v,v)),scale=(v,t)=>v.map(a=>a*t);
  const inf=v=>v.reduce((m,x)=>max(m,abs(x)),0);

  function angle(x,i,j,k){
    let u=sub(x,i,j),v=sub(x,k,j);
    const a=norm(u),b=norm(v);
    u=scale(u,1/a);v=scale(v,1/b);
    const c=max(-1,min(1,dot(u,v))),s=max(sqrt(1-c*c),1e-8);
    const gi=u.map((p,t)=>(c*p-v[t])/(a*s)),gk=v.map((p,t)=>(c*p-u[t])/(b*s));
    return {value:acos(c),gi,gk,gj:gi.map((p,t)=>-p-gk[t])};
  }
  function coordinates(symbols,x){
    const n=symbols.length,links=Array.from({length:n},()=>new Set()),r=(i,j)=>norm(sub(x,i,j));
    for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(r(i,j)<1.3*((cov[symbols[i]]??1.4)+(cov[symbols[j]]??1.4))/BOHR){links[i].add(j);links[j].add(i)}
    for(;;){ // join fragments through their closest contacts
      const label=Array.from({length:n},(_,i)=>i);
      for(let moved=true;moved;){moved=false;for(let i=0;i<n;i++)for(const j of links[i])if(label[j]<label[i]){label[i]=label[j];moved=true}}
      if(new Set(label).size===1)break;
      let best=Infinity;
      for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(label[i]!==label[j])best=min(best,r(i,j));
      for(let i=0;i<n;i++)for(let j=0;j<i;j++)if(label[i]!==label[j]&&r(i,j)<1.15*best){links[i].add(j);links[j].add(i)}
    }
    const nb=links.map(s=>[...s].sort((a,b)=>a-b)),c=[],deg=(i,j,k)=>angle(x,i,j,k).value;
    for(let i=0;i<n;i++)for(const j of nb[i])if(j>i)c.push({t:'r',a:[i,j]});
    for(let j=0;j<n;j++)nb[j].forEach((i,u)=>nb[j].slice(u+1).forEach(k=>{
      if(deg(i,j,k)<2.97){c.push({t:'a',a:[i,j,k]});return}
      const v=sub(x,k,i),e=scale(v,1/norm(v)),m=e.map(abs).indexOf(min(...e.map(abs)));
      let w=cross(e,[0,1,2].map(q=>+(q===m)));w=scale(w,1/norm(w));
      c.push({t:'l',a:[i,j,k],w},{t:'l',a:[i,j,k],w:cross(e,w)});
    }));
    const open=v=>v>.17&&v<2.97;
    for(let j=0;j<n;j++)for(const k of nb[j])if(k>j)for(const i of nb[j])for(const l of nb[k])
      if(i!==k&&l!==j&&i!==l&&open(deg(i,j,k))&&open(deg(j,k,l)))c.push({t:'t',a:[i,j,k,l]});
    for(let j=0;j<n;j++)if(nb[j].length===3){
      const [i,k,l]=nb[j];
      if(deg(i,j,k)+deg(k,j,l)+deg(i,j,l)>6)c.push({t:'o',a:[j,i,k,l]},{t:'o',a:[j,k,l,i]},{t:'o',a:[j,l,i,k]});
    }
    return c;
  }
  // Values and the Wilson B matrix (row major, coordinates x 3N)
  function evaluate(c,x,derivatives=true){
    const m=c.length,d=x.length,q=new Float64Array(m),B=derivatives?new Float64Array(m*d):null;
    const put=(k,i,g)=>{if(B)for(let t=0;t<3;t++)B[k*d+3*i+t]+=g[t]};
    c.forEach(({t,a,w},k)=>{
      if(t==='r'){const v=sub(x,a[0],a[1]),r=norm(v);q[k]=r;put(k,a[0],scale(v,1/r));put(k,a[1],scale(v,-1/r))}
      else if(t==='a'){const g=angle(x,...a);q[k]=g.value;put(k,a[0],g.gi);put(k,a[1],g.gj);put(k,a[2],g.gk)}
      else if(t==='l'){
        const u=sub(x,a[0],a[1]),v=sub(x,a[2],a[1]),p=norm(u),s=norm(v);
        q[k]=dot(w,u)/p+dot(w,v)/s;
        const gi=w.map((z,j)=>(z-dot(w,u)*u[j]/p**2)/p),gk=w.map((z,j)=>(z-dot(w,v)*v[j]/s**2)/s);
        put(k,a[0],gi);put(k,a[2],gk);put(k,a[1],gi.map((z,j)=>-z-gk[j]));
      }else if(t==='t'){
        const b1=sub(x,a[1],a[0]),b2=sub(x,a[2],a[1]),b3=sub(x,a[3],a[2]),n1=cross(b1,b2),n2=cross(b2,b3),r=norm(b2);
        q[k]=atan2(r*dot(b1,n2),dot(n1,n2));
        const gi=scale(n1,-r/dot(n1,n1)),gl=scale(n2,r/dot(n2,n2)),s=dot(b1,b2)/r**2,u=dot(b3,b2)/r**2;
        put(k,a[0],gi);put(k,a[3],gl);put(k,a[1],gi.map((z,j)=>-z*(1+s)+gl[j]*u));put(k,a[2],gl.map((z,j)=>-z*(1+u)+gi[j]*s));
      }else{
        const f=y=>{const [e,g,h]=[a[1],a[2],a[3]].map(i=>{const v=sub(y,i,a[0]);return scale(v,1/norm(v))}),z=cross(g,h);return dot(e,z)/norm(z)};
        q[k]=f(x);
        if(B)for(const i of a)for(let z=0;z<3;z++){const y=x.slice();y[3*i+z]+=1e-5;const p=f(y);y[3*i+z]-=2e-5;B[k*d+3*i+z]=(p-f(y))/2e-5}
      }
    });
    return {q,B};
  }
  const difference=(c,a,b)=>a.map((v,k)=>{const d=v-b[k];return c[k].t==='t'?d-2*PI*round(d/(2*PI)):d});
  function model(c,symbols,x){
    const rho=(i,j)=>{const a=row(symbols[i]),b=row(symbols[j]),v=sub(x,i,j);return exp(alpha[a][b]*(rref[a][b]**2-dot(v,v)))};
    return c.map(({t,a})=>max(.002,t==='r'?.45*rho(a[0],a[1]):t==='t'?.005*rho(a[0],a[1])*rho(a[1],a[2])*rho(a[2],a[3]):t==='o'?.045:.15*rho(a[0],a[1])*rho(a[1],a[2])));
  }
  // matrices are row major: y = A x, y = A^T x, C = A B
  const mv=(A,x,m,n)=>{const y=new Float64Array(m);for(let i=0;i<m;i++){let s=0;for(let j=0;j<n;j++)s+=A[i*n+j]*x[j];y[i]=s}return y};
  const tv=(A,x,m,n)=>{const y=new Float64Array(n);for(let i=0;i<m;i++){const s=x[i];if(s)for(let j=0;j<n;j++)y[j]+=s*A[i*n+j]}return y};
  function mm(A,B,m,k,n){const C=new Float64Array(m*n);for(let i=0;i<m;i++)for(let l=0;l<k;l++){const s=A[i*k+l];if(s)for(let j=0;j<n;j++)C[i*n+j]+=s*B[l*n+j]}return C}
  function spectral(B,m,d,frozen=[]){ // non-redundant space of G = B B^T, without frozen coordinates
    const G=new Float64Array(m*m);
    for(let i=0;i<m;i++)for(let j=0;j<=i;j++){let s=0;for(let k=0;k<d;k++)s+=B[i*d+k]*B[j*d+k];G[i*m+j]=G[j*m+i]=s}
    const {values,vectors}=AetherCore.eigh(G,m),cut=1e-7*values[m-1];
    let first=0;while(values[first]<=cut)first++;
    const full=m-first,W=vectors.subarray(first*m); // rows are vectors
    const inverse=y=>{const c=mv(W,y,full,m);for(let k=0;k<full;k++)c[k]/=values[first+k];return tv(W,c,full,m)};
    let rank=full,V=W;
    if(frozen.length){
      const P=new Float64Array(full*full),done=[];
      for(let i=0;i<full;i++)P[i*full+i]=1;
      for(const k of frozen){
        let u=Float64Array.from({length:full},(_,i)=>W[i*m+k]);
        for(const v of done){const t=dot(u,v);u=u.map((z,i)=>z-t*v[i])}
        const size=norm(u);if(size<1e-7)continue;
        u=scale(u,1/size);done.push(u);
        for(let i=0;i<full;i++)for(let j=0;j<full;j++)P[i*full+j]-=u[i]*u[j];
      }
      const {vectors:U}=AetherCore.eigh(P,full);
      rank=full-done.length;V=mm(U.subarray(done.length*full),W,rank,full,m);
    }
    return {rank,V,inverse,project:y=>tv(V,mv(V,y,rank,m),rank,m),all:y=>tv(W,mv(W,y,full,m),full,m)};
  }
  // solve(x) -> {energy, gradient}. gmax applies to Cartesian components in hartree / bohr.
  function minimise({symbols,x,solve,gmax,maxSteps=200,trust=.3,fixed=[],distances=[],accept=()=>{}}){
    x=Float64Array.from(x);
    const d=x.length;
    // constraints: fixed atoms lose their columns of B, fixed distances become frozen coordinates
    const constrained=fixed.length>0||distances.length>0;
    let frozen=[];
    const setup=()=>{
      const c=coordinates(symbols,x);
      frozen=distances.map(({i,j})=>{let k=c.findIndex(v=>v.t==='r'&&v.a.includes(i)&&v.a.includes(j));if(k<0)k=c.push({t:'r',a:[i,j]})-1;return k});
      return c;
    };
    const wilson=y=>{const r=evaluate(c,y);for(const i of fixed)for(let k=0;k<m;k++)r.B.fill(0,k*d+3*i,k*d+3*i+3);return r};
    let c=setup(),m=c.length,H=null,state=solve(x),rebuilds=0;
    const residual=(S,B,g)=>constrained?inf(tv(B,S.project(g),m,d)):inf(state.gradient);
    accept(x,state,0);
    for(let step=0;step<maxSteps;step++){
      const {q,B}=wilson(x),S=spectral(B,m,d,frozen),g=S.inverse(mv(B,state.gradient,m,d)),left=residual(S,B,g);
      state.residual=left;
      if(left<gmax)return {x,...state,converged:true,steps:step};
      if(!H){H=new Float64Array(m*m);model(c,symbols,x).forEach((v,k)=>{H[k*m+k]=v})}
      const {rank:r,V}=S,h=mm(mm(V,H,r,m,m),transpose(V,r,m),r,m,r),{values:e,vectors:U}=AetherCore.eigh(h,r),gy=mv(U,mv(V,g,r,m),r,r);
      // lowest root of the augmented Hessian by bisection: lambda = sum g^2 / (lambda - e)
      let hi=min(0,e[0]),lo=hi-1-norm(gy)*4;
      for(let i=0;i<80;i++){const t=.5*(lo+hi);let s=0;for(let k=0;k<r;k++)s+=gy[k]*gy[k]/(t-e[k]);if(s>t)lo=t;else hi=t}
      const move=s=>gy.map((v,k)=>-v/(e[k]-lo+s));
      let y=move(0);
      if(norm(y)>trust){let a=0,b=1;while(norm(move(b))>trust)b*=2;for(let i=0;i<60;i++){const t=.5*(a+b);if(norm(move(t))>trust)a=t;else b=t}y=move(b)}
      let dq=tv(V,tv(U,y,r,r),r,m),next=null,z,real,predicted;
      for(let tries=0;tries<12;tries++){
        z=x.slice();
        let ok=false;
        for(let i=0,last=Infinity;i<50;i++){ // chord iterations keep the starting B matrix
          const got=difference(c,evaluate(c,z,false).q,q),dx=tv(B,S.inverse(dq.map((v,k)=>v-got[k])),m,d),size=norm(dx);
          if(size>4*last)break;
          for(let k=0;k<d;k++)z[k]+=dx[k];
          last=min(last,size);
          if(inf(dx)<1e-9){ok=true;break}
        }
        if(!ok){const dx=tv(B,S.inverse(dq),m,d);z=x.map((v,k)=>v+dx[k])}
        real=difference(c,evaluate(c,z,false).q,q);
        predicted=dot(g,real)+.5*dot(real,mv(H,real,m,m));
        try{next=solve(z)}catch(error){next=null;if(tries===11)throw error}
        if(next&&(next.energy<=state.energy+1e-10||next.energy-state.energy<2e-7&&inf(next.gradient)<inf(state.gradient)))break;
        next=null;dq=dq.map(v=>v*.35);trust=max(.5*norm(dq),1e-3);
      }
      if(!next)return {x,...state,converged:false,steps:step};
      const ratio=predicted<0?(next.energy-state.energy)/predicted:1,size=norm(dq);
      if(ratio>.75&&size>.8*trust)trust=min(1,2*trust);else if(ratio<.25)trust=max(1e-3,.5*size);
      const now=wilson(z),gn=spectral(now.B,m,d).inverse(mv(now.B,next.gradient,m,d));
      const s=difference(c,now.q,q),Hs=mv(H,s,m,m),sHs=dot(s,Hs);
      let t=gn.map((v,k)=>v-g[k]),sy=dot(s,t);
      if(sHs>0){
        if(sy<.2*sHs){const w=.8*sHs/(sHs-sy);t=t.map((v,k)=>w*v+(1-w)*Hs[k]);sy=dot(s,t)} // damped update stays positive
        for(let i=0;i<m;i++)for(let j=0;j<m;j++)H[i*m+j]+=t[i]*t[j]/sy-Hs[i]*Hs[j]/sHs;
      }
      x=z;state=next;accept(x,state,step+1);
      if(rebuilds<3&&c.some(({t},k)=>t==='a'&&now.q[k]>3.05)){c=setup();m=c.length;H=null;rebuilds++}
    }
    const {B}=wilson(x),S=spectral(B,m,d,frozen);
    state.residual=residual(S,B,S.inverse(mv(B,state.gradient,m,d)));
    return {x,...state,converged:state.residual<gmax,steps:maxSteps};
  }
  const transpose=(A,m,n)=>{const T=new Float64Array(m*n);for(let i=0;i<m;i++)for(let j=0;j<n;j++)T[j*m+i]=A[i*n+j];return T};
  globalThis.InternalOpt=Object.freeze({minimise,coordinates,evaluate,model});
})();
