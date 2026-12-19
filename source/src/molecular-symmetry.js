// Orthogonal point operations with explicit atom maps. All distances use input units.
;(()=>{
'use strict';
const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const cross=([a,b,c],[x,y,z])=>[b*z-c*y,c*x-a*z,a*y-b*x];
const scale=(v,s)=>[v[0]*s,v[1]*s,v[2]*s];
const unit=v=>scale(v,1/Math.sqrt(dot(v,v)));
const sub=(v,w)=>[v[0]-w[0],v[1]-w[1],v[2]-w[2]];
const distance=(v,w)=>Math.hypot(v[0]-w[0],v[1]-w[1],v[2]-w[2]);
const transform=(R,v)=>[dot(R[0],v),dot(R[1],v),dot(R[2],v)];
const identity=[[1,0,0],[0,1,0],[0,0,1]];
const transpose=R=>identity.map((_,k)=>R.map(v=>v[k]));
const product=(R,S)=>transpose(transpose(S).map(v=>transform(R,v)));
const largest=(values)=>values.reduce((best,n,i)=>n>values[best]?i:best,0);
const canonical=v=>v[largest(v.map(Math.abs))]<0?scale(v,-1):v;
const label=a=>a.el+'|'+(a.mass??a.isotope??'');
const check=(x,message)=>{if(!x)throw Error(message)};

// Uniform bins, nearest image, then an exact Euclidean distance test.
// The hash is only a shortlist. A collision never establishes a match.
function index(points,labels,tol){
  const inv=.125/tol,hash=(x,y,z)=>Math.imul(x,73856093)^Math.imul(y,19349663)^Math.imul(z,83492791);
  const bins=new Map(),next=new Int32Array(points.length);
  for(let i=0;i<points.length;i++){
    const [x,y,z]=points[i],key=hash(Math.floor(x*inv),Math.floor(y*inv),Math.floor(z*inv));
    check(Math.max(Math.abs(x),Math.abs(y),Math.abs(z))*inv<1e15,'Check the coordinate scale and tolerance.');
    next[i]=bins.get(key)??-1;bins.set(key,i);
  }
  return (v,k,r=tol)=>{
    const x=v[0],y=v[1],z=v[2];
    let best=-1,min=r*r;
    const xmax=Math.floor((x+r)*inv),ymax=Math.floor((y+r)*inv),zmax=Math.floor((z+r)*inv);
    for(let i=Math.floor((x-r)*inv);i<=xmax;i++)
      for(let j=Math.floor((y-r)*inv);j<=ymax;j++)
        for(let l=Math.floor((z-r)*inv);l<=zmax;l++)
          for(let t=bins.get(hash(i,j,l))??-1;t>=0;t=next[t]){
            if(labels[t]!==labels[k])continue;
            const p=points[t],d=(p[0]-x)**2+(p[1]-y)**2+(p[2]-z)**2;
            if(d<=min&&(d<min||best<0||t<best)){min=d;best=t}
          }
    return best;
  };
}

function frame(v,w){
  const x=unit(v),z=unit(cross(x,w));
  return [x,cross(z,x),z];
}

// Minimize sum |Q R x_i - x_{map(i)}|² by left-multiplying proper
// rotations. The initial pair-frame map fixes the determinant.
function refine(q,map,R){
  for(let iter=0;iter<5;iter++){
    const M=[[0,0,0],[0,0,0],[0,0,0]];
    for(let i=0;i<q.length;i++){
      const p=transform(R,q[i]),t=q[map[i]];
      for(let j=0;j<3;j++)for(let k=0;k<3;k++)M[j][k]+=p[j]*t[k];
    }
    const tr=M[0][0]+M[1][1]+M[2][2];
    const g=[M[1][2]-M[2][1],M[2][0]-M[0][2],M[0][1]-M[1][0]];
    const [x,y,z]=M.map((row,j)=>row.map((v,k)=>(j===k?tr:0)-(v+M[k][j])/2));
    const a=cross(y,z),det=dot(x,a);
    if(!(det>0))break;
    const w=scale([dot(a,g),dot(cross(z,x),g),dot(cross(x,y),g)],1/det);
    const angle=Math.sqrt(dot(w,w));
    if(angle<1e-14||angle>.5)break;
    const sin=Math.sin(angle),cos=Math.cos(angle),axis=scale(w,1/angle);
    const inc=identity.map((v,i)=>{
      const b=cross(v,axis);
      return v.map((d,k)=>cos*d+sin*b[k]+(1-cos)*axis[k]*axis[i]);
    });
    R=product(inc,R);
  }
  return R;
}

function describe(matrix,det,map,worst){
  const trace=matrix[0][0]+matrix[1][1]+matrix[2][2];
  const angle=Math.acos(Math.min(1,Math.max(-1,(det*trace-1)/2)));
  let axis=null;
  if(angle>1e-6){
    const rows=matrix.map((row,i)=>sub(row,scale(identity[i],det)));
    const candidates=rows.map((r,i)=>cross(r,rows[(i+1)%3]));
    axis=canonical(unit(candidates[largest(candidates.map(v=>dot(v,v)))]));
  }
  let order=1;
  const visited=new Uint8Array(map.length);
  for(let i=0;i<map.length;i++)if(!visited[i]){
    let n=0,j=i;
    while(!visited[j]){visited[j]=1;j=map[j];n++}
    let a=order,b=n;
    while(b)[a,b]=[b,a%b];
    order=order/a*n;
  }
  if(det<0&&order%2)order*=2;
  const kind=det>0?(order===1?'identity':'rotation'):!axis?'inversion':order===2?'mirror':'improper';
  return {matrix,det,map,axis,order,kind,worst};
}

function classify(ops){
  const rotations=ops.filter(o=>o.det===1),p=rotations.length;
  const inversion=ops.some(o=>o.kind==='inversion');
  const planes=ops.filter(o=>o.kind==='mirror');
  const main=rotations[largest(rotations.map(o=>o.order))],n=main.order;
  if(p===1)return ops.length===1?'C1':inversion?'Ci':'Cs';
  if(p===12&&n===3)return ops.length===12?'T':inversion?'Th':'Td';
  if(p===24&&n===4)return inversion?'Oh':'O';
  if(p===60&&n===5)return inversion?'Ih':'I';
  const horizontal=planes.some(o=>Math.abs(dot(o.axis,main.axis))>.99999);
  if(p===n){
    if(ops.length===p)return 'C'+n;
    if(!planes.length)return 'S'+(n*2);
    return 'C'+n+(horizontal?'h':'v');
  }
  if(p===2*n)return 'D'+n+(ops.length===p?'':(n===2?inversion:horizontal)?'h':'d');
  return null;
}

// Check all generator edges instead of enumerating all triples of operations.
// The sign distinguishes planar operations inducing the same atom permutation.
function closed(ops){
  const key=(det,map)=>det+':'+map.join(','),all=new Set(ops.map(o=>key(o.det,o.map)));
  if(all.size!==ops.length)return false;
  const known=new Set([key(1,ops[0].map)]),gens=[];
  for(const op of ops){
    if(known.has(key(op.det,op.map)))continue;
    gens.push(op);
    const seen=new Set(),queue=[ops[0]];
    for(const a of queue){
      for(const b of gens){
        const det=a.det*b.det,map=a.map.map(i=>b.map[i]),k=key(det,map);
        if(!all.has(k))return false;
        if(!seen.has(k)){seen.add(k);known.add(k);queue.push({det,map})}
      }
    }
  }
  return true;
}

function analyze(atoms,{tol=.005,exact=false,origin,labels}={}){
  check(Array.isArray(atoms)&&atoms.length>0&&atoms.length<=50000,'Use 1 to 50,000 atoms.');
  check(Number.isFinite(tol)&&tol>0&&tol<=1,'Choose a positive tolerance up to 1.');
  const points=atoms.map(a=>[a.x,a.y,a.z]),n=points.length;
  check(points.every(v=>v.every(Number.isFinite)),'Check the atomic coordinates.');
  labels??=atoms.map(label);
  const center=origin??identity.map((_,k)=>points.reduce((s,v)=>s+v[k],0)/n);
  const q=points.map(v=>sub(v,center)),r=q.map(v=>Math.sqrt(dot(v,v)));
  check(new Set(q.map(v=>v.join(','))).size===n,'Remove duplicate atom positions.');
  const a=largest(r),base=Array.from(q.keys());
  const ops=[describe(identity,1,base,0)];
  const result=(group,sigma,axis,linear=false)=>{
    const done=new Uint8Array(n),equivalent=[];
    for(const i of base)if(!done[i]){
      const ids=[...new Set(ops.map(o=>o.map[i]))].sort((a,b)=>a-b);
      for(const j of ids)done[j]=1;
      equivalent.push(ids);
    }
    return {group,center,axis,linear,sigma,order:linear||n===1?null:ops.length,tolerance:tol,
      worst:ops.reduce((s,o)=>Math.max(s,o.worst),0),equivalent,operations:ops};
  };
  if(n===1)return result('Kh',1,null);
  check(r[a]>tol,'Coincident atoms or overly large tolerance.');
  const u=unit(q[a]),height=q.map(p=>Math.hypot(...cross(u,p))),b=largest(height);
  const find=index(q,labels,tol),linear=height[b]<=tol/2;
  const test=(R,det)=>{
    const map=[],seen=new Uint8Array(n);
    let worst=0;
    for(let i=0;i<n;i++){
      const v=transform(R,q[i]),j=find(v,i,exact?tol:tol*4);
      if(j<0||seen[j])return;
      seen[j]=1;map.push(j);
      worst=Math.max(worst,distance(v,q[j]));
    }
    if(!exact&&!linear&&worst>1e-12){
      R=refine(q,map,R);
      worst=0;
      for(let i=0;i<n;i++)worst=Math.max(worst,distance(transform(R,q[i]),q[map[i]]));
    }
    if(worst<=tol)ops.push(describe(R,det,map,worst));
  };
  if(linear){
    test(identity.map(v=>scale(v,-1)),-1);
    return result(ops.length===2?'D∞h':'C∞v',ops.length,canonical(u),true);
  }
  const ref=frame(q[a],q[b]),d=distance(q[a],q[b]);
  const candidates=i=>base.filter(j=>labels[i]===labels[j]&&Math.abs(r[i]-r[j])<=tol);
  const first=candidates(a),second=candidates(b);
  check(first.length*second.length<=4e6,'Too many equivalent anchors. Split the assembly.');
  let count=0;
  for(const i of first)for(const j of second){
    if(i===j||Math.abs(distance(q[i],q[j])-d)>2*tol||Math.hypot(...cross(q[i],q[j]))<1e-15)continue;
    check(++count*n<=5e6&&ops.length<4096,'Too many symmetry candidates. Reduce tolerance.');
    const target=frame(q[i],q[j]);
    for(const det of [1,-1]){
      if(i===a&&j===b&&det===1)continue;
      test(product(transpose([target[0],target[1],scale(target[2],det)]),ref),det);
    }
  }
  const regular=closed(ops),group=regular?classify(ops):null;
  check(group,'Operations do not close at this tolerance. Try a tighter tolerance.');
  const rotations=ops.filter(o=>o.det===1);
  const best=rotations[largest(rotations.map(o=>o.order))];
  const axis=group==='Cs'?ops[1].axis:group==='D2d'?ops.find(o=>o.kind==='improper')?.axis:best.axis;
  return result(group,rotations.length,axis);
}
globalThis.MolecularSymmetry=Object.freeze({analyze,index,label,transform});
})();
