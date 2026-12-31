'use strict';
// Read ORCA Cartesian Hessians in memory. Never infer a stationary point from a file alone.
const BOHR = 0.529177210903;
const elements=new Set(('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn '+
  'Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu '+
  'Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split(' '));
const check = (condition, msg) => { if (!condition) throw Error(msg); };
function num(token) {
  check(typeof token==='string' && /^[+-]?(?:\d+\.?\d*|\.\d+)(?:[dDeE][+-]?\d+)?$/.test(token),
    'Malformed ORCA Hessian number');
  const value=Number(token.replace(/[dD]/,'e'));
  check(Number.isFinite(value),'Nonfinite ORCA Hessian number');
  return value;
}
function matrix(rows,n,headerSize,columns) {
  check(rows && rows[0]?.length===headerSize && rows[0].every(t=>num(t)===n) &&
        rows.reduce((length,row)=>length+row.length,0)>=n*n,
    'Inconsistent matrix size');
  const data=Array.from({length:n},()=>new Array(n));
  let cursor=1;
  for (let k=0;k<n;) {
    const indices=rows[cursor++];
    check(indices && k+indices.length<=n && indices.every((x,j)=>num(x)===k+j),
      'Invalid Hessian matrix column order');
    for (let i=0;i<n;i++) {
      const row=rows[cursor++];
      check(row?.length===indices.length+1 && num(row[0])===i,'Invalid Hessian matrix row');
      for (let j=0;j<indices.length;j++) {
        const v=num(row[j+1]);
        if (columns) data[k+j][i]=v;
        else data[i][k+j]=v;
      }
    }
    k+=indices.length;
  }
  check(cursor===rows.length,'Unexpected Hessian matrix rows');
  return data;
}
function parseHessian(text) {
  check(typeof text==='string','Expected ORCA .hess text');
  const sections=new Map();
  let name;
  for (const line of text.split(/\r?\n/)) {
    const s=line.split('#',1)[0].trim();
    if (!s) continue;
    if (s.startsWith('$')) {
      name=s.slice(1).toLowerCase();
      check(!sections.has(name),'Duplicate .hess section');
      sections.set(name,[]);
    } else if (name) sections.get(name).push(s.split(/\s+/));
  }
  const rows=sections.get('atoms');
  check(rows?.[0]?.length===1 && rows.length>=2 && rows.length-1===num(rows[0][0]),
    'Invalid $atoms header');
  const atoms=rows.slice(1).map(row=>{
    check(row.length===5 && /^[A-Za-z]{1,2}$/.test(row[0]),'Invalid Hessian atom');
    const [mass,x,y,z]=row.slice(1).map(num);
    const el=row[0][0].toUpperCase()+row[0].slice(1).toLowerCase();
    check(mass>0 && elements.has(el),'Invalid Hessian element or mass');
    return {el,mass,x:x*BOHR,y:y*BOHR,z:z*BOHR};
  });
  const n=3*atoms.length;
  const freq=sections.get('vibrational_frequencies');
  check(freq?.length===n+1 && freq[0].length===1 && num(freq[0][0])===n,
    'Expected 3N vibrational rows');
  const frequencies=freq.slice(1).map((r,i)=>{
    check(r.length===2 && num(r[0])===i,'Invalid frequency row');
    return num(r[1]);
  });
  const modes=matrix(sections.get('normal_modes'),n,2,true);
  const hessian=matrix(sections.get('hessian'),n,1,false);
  let maxAsymmetry=0;
  for (let i=0;i<n;i++) {
    check(frequencies[i]===0 || modes[i].some(v=>v!==0),'Missing vibrational displacement');
    for (let j=0;j<i;j++) maxAsymmetry=Math.max(maxAsymmetry,Math.abs(hessian[i][j]-hessian[j][i]));
  }
  return {atoms,frequencies,modes,hessian,maxAsymmetry,
    imaginary:frequencies.flatMap((f,i)=>f<0?[i]:[]),
    units:{geometry:'angstrom',mass:'u',frequencies:'cm^-1',hessian:'Eh/bohr^2'}};
}

// Hungarian assignment. Match modes one-to-one rather than assigning one
// nearly degenerate eigenvector to several reference displacements.
function assign(cost) {
  const n=cost.length;
  const u=new Float64Array(n+1),v=new Float64Array(n+1);
  const p=new Int32Array(n+1),prev=new Int32Array(n+1);
  for (let i=1;i<=n;i++) {
    const used=new Uint8Array(n+1),best=new Float64Array(n+1).fill(Infinity);
    p[0]=i;
    let j=0;
    do {
      used[j]=1;
      let delta=Infinity,next=0;
      for (let k=1;k<=n;k++) if (!used[k]) {
        const r=cost[p[j]-1][k-1]-u[p[j]]-v[k];
        if (r<best[k]) { best[k]=r; prev[k]=j; }
        if (best[k]<delta) { delta=best[k]; next=k; }
      }
      check(Number.isFinite(delta),'Invalid mode assignment');
      for (let k=0;k<=n;k++) {
        if (used[k]) { u[p[k]]+=delta; v[k]-=delta; }
        else best[k]-=delta;
      }
      j=next;
    } while (p[j]);
    do {
      const k=prev[j]; p[j]=p[k]; j=k;
    } while (j);
  }
  const perm=new Array(n);
  for (let j=1;j<=n;j++) perm[p[j]-1]=j-1;
  return perm;
}
function dot(x,y) { return x.reduce((s,a,i)=>s+a*y[i],0); }
function compareModes(left,right) {
  const fail=reason=>({comparable:false,reason,matches:[],minAbsOverlap:null,maxDeltaCm:null});
  if (left.atoms.length!==right.atoms.length ||
      !left.atoms.every((a,i)=>a.el===right.atoms[i].el && a.mass===right.atoms[i].mass))
    return fail('atom-order-or-mass');
  const active=data=>data.frequencies.flatMap((f,i)=>{
    if (f===0) return [];
    const x=data.modes[i],norm=Math.hypot(...x);
    check(norm>0 && Number.isFinite(norm),'Invalid displacement norm');
    return [{i,f,x:x.map(v=>v/norm)}];
  });
  const a=active(left),b=active(right);
  if (a.length!==b.length || !a.length) return fail('active-mode-count');
  const overlaps=a.map(x=>b.map(y=>dot(x.x,y.x)));
  const perm=assign(overlaps.map(row=>row.map(r=>1-Math.abs(r))));
  const matches=perm.map((j,i)=>({left:a[i].i,right:b[j].i,absOverlap:Math.min(1,Math.abs(overlaps[i][j])),
    sign:Math.sign(overlaps[i][j]),deltaCm:b[j].f-a[i].f,
    bothImaginary:a[i].f<0 && b[j].f<0,signChange:(a[i].f<0)!==(b[j].f<0)}));
  return {comparable:true,reason:null,matches,
    minAbsOverlap:Math.min(...matches.map(x=>x.absOverlap)),
    maxDeltaCm:Math.max(...matches.map(x=>Math.abs(x.deltaCm))),
    scope:'Cartesian directions in a common frame. Degenerate subspaces require separate review.'};
}

const minus=(a,b)=>[a.x-b.x,a.y-b.y,a.z-b.z];
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
function endpoint(a,b,tolerance) {
  let maxDeltaA=0;
  for (let i=1;i<a.length;i++) for (let j=0;j<i;j++) {
    const delta=Math.abs(Math.hypot(...minus(a[i],a[j]))-Math.hypot(...minus(b[i],b[j])));
    maxDeltaA=Math.max(maxDeltaA,delta);
  }
  check(Number.isFinite(maxDeltaA),'Nonfinite endpoint distance');
  if (!(maxDeltaA<=tolerance)) return {ok:false,maxDeltaA};
  // A complete distance matrix permits reflections. Reject opposite
  // handedness using a well-spread basis whenever the geometry spans 3D.
  const x=a.map(t=>minus(t,a[0])), y=b.map(t=>minus(t,b[0]));
  const largest=fn=>x.reduce((k,r,i)=>fn(r)>fn(x[k])?i:k,0);
  const i=largest(v=>dot(v,v));
  const j=largest(v=>Math.hypot(...cross(x[i],v)));
  const normal=cross(x[i],x[j]),other=cross(y[i],y[j]);
  const k=largest(v=>Math.abs(dot(normal,v)));
  const p=dot(normal,x[k]),q=dot(other,y[k]);
  const epsilon=128*Number.EPSILON*Math.max(Math.hypot(...x[i]),Math.hypot(...y[i]))**3;
  const reflected=Math.abs(p)>epsilon && Math.abs(q)>epsilon && Math.sign(p)!==Math.sign(q);
  return {ok:!reflected,maxDeltaA,reflected};
}
function compareIRC(forward,backward,reactant,product,toleranceA) {
  check(Number.isFinite(toleranceA) && toleranceA>=0,'Set an explicit endpoint tolerance in angstrom');
  const frames=[forward,backward,reactant,product];
  check(frames.every(atoms=>Array.isArray(atoms) && atoms.length>0 &&
    atoms.every(a=>a && typeof a.el==='string' && a.el && [a.x,a.y,a.z].every(Number.isFinite))),
    'Expected complete atom frames in angstrom');
  if (!frames.every(f=>f.length===forward.length && f.every((a,i)=>a.el===forward[i].el)))
    return {matched:false,assignment:null,reason:'atom-order'};
  const pairs={forwardReactant:endpoint(forward,reactant,toleranceA),
    forwardProduct:endpoint(forward,product,toleranceA),
    backwardReactant:endpoint(backward,reactant,toleranceA),
    backwardProduct:endpoint(backward,product,toleranceA)};
  const normal=pairs.forwardProduct.ok && pairs.backwardReactant.ok;
  const swapped=pairs.forwardReactant.ok && pairs.backwardProduct.ok;
  const matched=normal!==swapped;
  return {matched,assignment:matched?(normal?'forward-product':'forward-reactant'):null,
    reason:matched?null:normal?'ambiguous':'endpoint-mismatch',pairs,toleranceA,
    scope:'Pair distances only. Verify both terminal gradients, minima and path continuity separately.'};
}
module.exports={parseHessian,compareModes,compareIRC};
