// Coordinate operations. Distances in Å. Group axes are expressed in the molecular frame.
;(()=>{
'use strict';
if(!globalThis.MolecularSymmetry&&typeof require==='function')require('./molecular-symmetry.js');
const ok=(x,msg)=>{if(!x)throw Error(msg)};
const pt=a=>[a.x,a.y,a.z],xyz=([x,y,z])=>({x,y,z});
const add=(a,b,k=1)=>a.map((x,i)=>x+k*b[i]),sub=(a,b)=>add(a,b,-1),mul=(a,k)=>a.map(x=>x*k),norm=a=>Math.hypot(...a);
const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
function centroid(atoms,ids=atoms.map((_,i)=>i)){
  ok(ids.length,'Select one or more atoms.');
  return mul(ids.reduce((s,k)=>add(s,pt(atoms[k])),[0,0,0]),1/ids.length);
}
const groups={Ci:'Ci',Cs:'Cs',C2:'C₂',C2v:'C₂ᵥ',D2h:'D₂ₕ',C3:'C₃',C3v:'C₃ᵥ',D3h:'D₃ₕ',C4v:'C₄ᵥ',D4h:'D₄ₕ',D6h:'D₆ₕ'};
function operations(group,axis){
  ok(Object.hasOwn(groups,group)&&[0,1,2].includes(axis),'Unknown point group or axis.');
  const n=Number(group[1])||1,ops=[];
  for(let i=0;i<n;i++){
    const angle=i*2*Math.PI/n,c=Math.cos(angle),s=Math.sin(angle);
    for(const v of /[vh]/.test(group)?[1,-1]:[1])for(const h of /h|Ci|Cs/.test(group)?[1,-1]:[1]){
      const m=h===-1&&group==='Ci'?-1:1;
      const x=(axis+1)%3,y=(axis+2)%3;
      ops.push((p,q=[0,0,0])=>{
        q[x]=m*(p[x]*c-p[y]*v*s);q[y]=m*(p[x]*s+p[y]*v*c);q[axis]=h*p[axis];return q;
      });
    }
  }
  return ops;
}
function project(atoms,{group='C2v',axis=2,tol=.15,target=-1,move=[0,0,0]}={}){
  ok(atoms.length>0&&atoms.length<=512&&tol>0&&tol<=1&&move.length===3&&move.every(Number.isFinite)&&Number.isInteger(target)&&target>=-1&&target<atoms.length,'Check target, tolerance or displacement.');
  const c=centroid(atoms),q=atoms.map(a=>sub(pt(a),c)),ops=operations(group,axis);
  const avg=atoms.map(()=>[0,0,0]),shift=atoms.map(()=>[0,0,0]),hits=atoms.map(()=>0);
  const p=[0,0,0];
  let worst=0;
  const {index,label}=MolecularSymmetry,partner=index(q,atoms.map(label),tol);
  const maps=ops.map(f=>{
    const seen=new Uint8Array(q.length);
    return q.map((v,i)=>{
      f(v,p);
      const j=partner(p,i);
      if(j<0||seen[j])throw Error('No unique symmetry partner for '+atoms[i].el+(i+1)+'. Align axes or adjust tolerance.');
      seen[j]=1;
      const u=q[j];
      worst=Math.max(worst,Math.hypot(p[0]-u[0],p[1]-u[1],p[2]-u[2]));
      avg[j][0]+=p[0];avg[j][1]+=p[1];avg[j][2]+=p[2];
      if(i===target){shift[j]=add(shift[j],f(move));hits[j]++}
      return j;
    });
  });
  const points=avg.map((a,i)=>add(mul(a,1/ops.length),mul(shift[i],1/(hits[i]||1))));
  for(let k=0;k<ops.length;k++)for(let i=0;i<points.length;i++){
    ops[k](points[i],p);
    const v=points[maps[k][i]];
    ok((p[0]-v[0])**2+(p[1]-v[1])**2+(p[2]-v[2])**2<1e-12,'Ambiguous orbit. Reduce the tolerance.');
  }
  return {atoms:atoms.map((a,i)=>({...a,...xyz(add(points[i],c))})),worst,order:ops.length,orbit:hits.flatMap((x,i)=>x?[i]:[])};
}
function invert(m,center){
  const neighbors=i=>m.links.filter(b=>b[0]===i||b[1]===i).map(([a,b])=>a===i?b:a);
  const near=neighbors(center),p=pt(m.atoms[center]);
  ok(near.length===4,'Select a tetrahedral center with four explicit neighbors.');
  const branches=near.map(i=>{
    const b=new Set([i]);for(const k of b)for(const j of neighbors(k))if(j!==center)b.add(j);
    return [...b];
  }).filter(b=>near.filter(i=>b.includes(i)).length===1).sort((a,b)=>a.length-b.length);
  ok(branches.length>=2,'Two independently rotatable branches are required.');
  const unit=v=>mul(v,1/norm(v)),d=branches.slice(0,2).map(b=>unit(sub(pt(m.atoms[b[0]]),p)));
  ok(norm(add(...d))>1e-5&&norm(sub(...d))>1e-5,'Degenerate bond angle.');
  const axis=unit(add(...d));
  // A proper half-turn exchanges the two ligand directions without reflecting either branch.
  for(const b of branches.slice(0,2))for(const i of b){
    const v=sub(pt(m.atoms[i]),p);
    Object.assign(m.atoms[i],xyz(add(p,sub(mul(axis,2*dot(v,axis)),v))));
  }
}
function query(m,{element='',anchor=-1,distance=Infinity,bonded=false,ids=null,degree=-1}={}){
  const links=m.links||Molecule.bonds(m.atoms);
  ok((!bonded&&distance===Infinity)||(anchor>=0&&anchor<m.atoms.length),'Select a reference atom.');
  const adjacent=m.atoms.map(()=>[]);
  for(const [i,j] of links){adjacent[i].push(j);adjacent[j].push(i)}
  return m.atoms.flatMap((a,i)=>(!ids||ids.includes(i))&&(!element||element===a.el)&&
    (degree===-1||adjacent[i].length===degree)&&(!bonded||adjacent[i].includes(anchor))&&
    (distance===Infinity||Molecule.distance(a,m.atoms[anchor])<=distance)?[i]:[]);
}
function crystal(m,i,f,group){
  const c=m.cell;
  ok(c?.length===3&&c.every(v=>v.length===3&&v.every(Number.isFinite))&&f.length===3&&f.every(Number.isFinite),'A unit cell and three fractional coordinates are required.');
  const ops={'P1':[[1,1,1,0,0,0]],'P-1':[[1,1,1,0,0,0],[-1,-1,-1,0,0,0]],'P212121':[[1,1,1,0,0,0],[1,-1,-1,.5,.5,0],[-1,1,-1,0,.5,.5],[-1,-1,1,.5,0,.5]]};
  ok(Object.hasOwn(ops,group),'Unsupported space group.');
  if(group==='P212121')ok(c.every((a,j)=>Math.abs(dot(a,c[(j+1)%3]))<1e-6),'P212121 requires orthogonal cell vectors.');
  const wrap=t=>t-Math.floor(t),pts=[];
  for(const op of ops[group]){
    const frac=f.map((v,k)=>wrap(op[k]*v+op[k+3]));
    if(pts.some(a=>a.every((x,k)=>Math.abs(x-frac[k]-Math.round(x-frac[k]))<1e-7)))continue;
    pts.push(frac);
  }
  return pts.map(p=>({...m.atoms[i],...xyz(c.reduce((a,v,k)=>add(a,v,p[k]),[0,0,0]))}));
}
function combine(a,b,sign=-1){
  ok([1,-1].includes(sign)&&a.field.length===b.field.length&&['counts','delta','origin'].every(key=>a[key].every((v,i)=>Math.abs(v-b[key][i])<1e-7)),'Incompatible grids. Re-export with identical origin, orientation, spacing and counts.');
  const field=new Float32Array(a.field.length);let sum=0,absolute=0,peak=0;
  for(let i=0;i<field.length;i++){
    const v=field[i]=a.field[i]+sign*b.field[i];sum+=v;peak=Math.max(peak,Math.abs(v));absolute+=Math.abs(v);
  }
  const volume=a.delta.reduce((s,x)=>s*x/.529177210903,1);
  return {...a,kind:sign===1?'sum':'difference',field,integral:sum*volume,absolute:absolute*volume,peak};
}
function cavity(atoms,probe=1.4,scale=1){
  const radii={H:1.2,He:1.4,Li:1.82,B:1.92,C:1.7,N:1.55,O:1.52,F:1.47,Ne:1.54,Na:2.27,Mg:1.73,Si:2.1,P:1.8,S:1.8,Cl:1.75,Ar:1.88,K:2.75,Br:1.85,I:1.98};
  ok(atoms.length&&atoms.length<=512&&probe>=0&&probe<=5&&scale>=.5&&scale<=2,'Check radius, scale or number of atoms.');
  const r=atoms.map(a=>{ok(radii[a.el],'No cavity radius for '+a.el);return radii[a.el]*scale+probe});
  const p=atoms.map(pt),bound=sign=>[0,1,2].map(j=>sign*Math.max(...p.map((v,i)=>sign*v[j]+r[i]))),lo=bound(-1),hi=bound(1);
  const d=Math.max(.09,...sub(hi,lo).map(x=>x/105)),origin=lo.map(x=>x-4*d),counts=sub(hi,lo).map(x=>Math.ceil(x/d)+9);
  const [nx,ny,nz]=counts,field=new Float32Array(nx*ny*nz);let volume=0;
  for(let i=0;i<p.length;i++){
    const v=mul(sub(p[i],origin),1/d),r0=r[i]/d,lower=v.map(x=>Math.floor(x-r0-2)),upper=v.map(x=>Math.ceil(x+r0+2));
    for(let z=lower[2];z<=upper[2];z++)for(let y=lower[1];y<=upper[1];y++)for(let x=lower[0];x<=upper[0];x++){
      const k=x+nx*(y+ny*z),s=r0-Math.sqrt((x-v[0])**2+(y-v[1])**2+(z-v[2])**2);
      if(s>=0&&field[k]<.5)volume++;
      field[k]=Math.max(field[k],Math.min(1,.5+s/4));
    }
  }
  return {atoms,origin,counts,delta:[d,d,d],field,kind:'SAS',volume:volume*d**3};
}
globalThis.Precision={centroid,project,groups,invert,query,crystal,combine,cavity,
  analyze:(atoms,options)=>MolecularSymmetry.analyze(atoms,options)};
})();
