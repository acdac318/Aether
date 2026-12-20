'use strict';
// Editing uses explicit topology. Geometry-based inference is only the starting point.
(()=>{
  const p=a=>[a.x,a.y,a.z],put=(a,[x,y,z])=>Object.assign(a,{x,y,z});
  const sub=(a,b)=>a.map((x,i)=>x-b[i]),add=(a,b)=>a.map((x,i)=>x+b[i]),mul=(a,k)=>a.map(x=>x*k);
  const dot=(a,b)=>a.reduce((v,x,i)=>v+x*b[i],0),cross=([a,b,c],[x,y,z])=>[b*z-c*y,c*x-a*z,a*y-b*x];
  const len=v=>Math.hypot(...v),norm=v=>{const l=len(v);if(l<1e-9)throw Error('原子が重なるか一直線に並んでいます。');return mul(v,1/l)};
  const rad=Math.PI/180;
  const rotate=(v,n,a)=>add(add(mul(v,Math.cos(a)),mul(cross(n,v),Math.sin(a))),mul(n,dot(n,v)*(1-Math.cos(a))));
  const perp=u=>norm(cross(u,Math.abs(u[2])<.88?[0,0,1]:[0,1,0]));
  const valence={H:1,C:4,N:3,O:2,F:1,B:3,Si:4,P:3,S:2,Cl:1};
  const radii={H:.31,C:.76,N:.71,O:.66,F:.57,B:.84,P:1.07,S:1.05,Cl:1.02};
  const dist=(a,b,k=1)=>((a==='H'||b==='H')?({H:.74,C:1.09,N:1.01,O:.96,F:.92,Cl:1.27}[a==='H'?b:a]||1.4):((radii[a]||.9)+(radii[b]||.9))*(k===2?.886:k===3?.8:1));
  const other=(bond,i)=>bond[0]===i?bond[1]:bond[1]===i?bond[0]:-1;
  const near=(m,i)=>m.links.map(b=>other(b,i)).filter(k=>k>=0);
  const has=(m,a,b)=>m.links.find(t=>other(t,a)===b);
  function validate(atoms,links){
    if(!Array.isArray(links)||links.length>atoms.length*8)throw Error('結合の一覧を確認してください。');
    const seen=new Set();
    return links.map(b=>{
      if(!Array.isArray(b))throw Error('結合情報が不正です。');
      const [i,j,k=1]=b,key=[Math.min(i,j),Math.max(i,j)].join(':');
      if(![i,j].every(n=>Number.isInteger(n)&&n>=0&&n<atoms.length)||i===j||![1,2,3].includes(k)||seen.has(key))throw Error('結合の番号・次数・重複を確認してください。');
      seen.add(key);return [i,j,k];
    });
  }
  function prepare(m){
    const a=structuredClone(m);
    a.links=validate(a.atoms,a.links||Molecule.bonds(a.atoms));
    if(!m.links)for(const b of a.links){
      const u=a.atoms[b[0]],v=a.atoms[b[1]],d=Molecule.distance(u,v);
      if(['C','N','O'].includes(u.el)&&['C','N','O'].includes(v.el)){
        const kinds=[u.el,v.el].sort().join('');
        if((kinds==='NN'&&d<1.16)||(kinds==='CC'&&d<1.26)||(kinds==='CN'&&d<1.22))b[2]=3;
        else if(d<({CO:1.31,CC:1.36,OO:1.28,CN:1.32,NN:1.3,NO:1.26}[kinds]||0))b[2]=2;
      }
    }
    if(!m.links&&m.name==='Benzene'&&m.atoms.length===12)for(const b of a.links)if(b[0]%2===0&&b[1]===b[0]+1&&b[1]<6)b[2]=2;
    return a;
  }
  function bond(m,i,j,k){
    if(i===j||!m.atoms[i]||!m.atoms[j]||![0,1,2,3].includes(k))throw Error('結合する原子を 2 つ選択してください。');
    m.links=m.links.filter(t=>other(t,i)!==j);
    if(k)m.links.push([i,j,k]);
  }
  function remove(m,ids){
    const map=new Map();m.atoms=m.atoms.filter((a,i)=>{if(ids.includes(i))return false;map.set(i,map.size);return true});
    m.links=m.links.filter(([a,b])=>map.has(a)&&map.has(b)).map(([i,j,k,...style])=>[map.get(i),map.get(j),k,...style]);
    return map;
  }
  function measure(m,ids){
    const [a,b,c,d]=ids.map(i=>p(m.atoms[i]));
    if(!b)return null;
    if(!c)return len(sub(a,b));
    const u=norm(sub(a,b)),v=norm(sub(c,b));
    if(!d)return Math.acos(Math.min(1,Math.max(-1,dot(u,v))))/rad;
    const n=norm(cross(v,u)),o=norm(cross(v,sub(d,c)));
    return Math.atan2(dot(v,cross(n,o)),dot(n,o))/rad;
  }
  function adjust(m,ids,value){
    const n=ids.length,old=measure(m,ids),[a,b,c]=ids.map(i=>p(m.atoms[i]));
    if(!Number.isFinite(value)||n<2||n>4||(n===2&&(value<.15||value>100))||(n===3&&(value<=0||value>180)))throw Error('距離は 0.15〜100 Å、結合角は 0 より大きく 180° 以下です。');
    const anchor=ids[n===2?0:1],start=ids[n===2?1:2],group=new Set([start]);
    if(has(m,anchor,start)){
      for(const i of group)for(const j of near(m,i))if(!(i===start&&j===anchor))group.add(j);
      if(group.has(anchor))throw Error('環の途中を切って移動できません。結合を一度外してください。');
    }else if(n===4)throw Error('二面角を変えるには中央の結合が必要です。');
    if(n===4&&!group.has(ids[3]))throw Error('結合に沿って原子を順に選択してください。');
    const delta=value-old,u=n===2?norm(sub(b,a)):norm(sub(c,b)),axis=n===3?cross(sub(a,b),u):u;
    for(const i of group){
      const q=m.atoms[i];
      put(q,n===2?add(p(q),mul(u,delta)):add(b,rotate(sub(p(q),b),len(axis)<1e-8?perp(u):norm(axis),delta*rad)));
    }
  }
  // An out-of-plane bend moves terminal atoms only. Unlike a dihedral edit
  // it does not cut or rotate a fragment of a cyclic backbone.
  function terminalBonds(m){
    const neighbors=m.atoms.map(()=>[]);
    for(const [a,b] of m.links){
      neighbors[a].push(b);
      neighbors[b].push(a);
    }
    return neighbors.flatMap((group,i)=>group.length===1&&neighbors[group[0]].length>1?[i]:[]);
  }
  function tilt(m,first,opposite,degrees){
    const ends=terminalBonds(m),ids=opposite==null?[first]:[first,opposite];
    const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
    if(ids.some(i=>!ends.includes(i))||first===opposite)throw Error(t('Choose distinct terminal atoms.','異なる末端原子を選んでください。'));
    if(!Number.isFinite(degrees)||Math.abs(degrees)>90)throw Error(t('Use an angle from −90° to 90°.','角度は −90° から 90° の範囲です。'));
    const connected=new Set([first]);
    for(const i of connected)for(const j of near(m,i))connected.add(j);
    if(!ids.every(i=>connected.has(i)))throw Error(t('Choose atoms on one connected molecule.','同じ分子の原子を選んでください。'));
    const backbone=Array.from(connected).filter(i=>near(m,i).length>1).sort((i,j)=>i-j).map(i=>p(m.atoms[i]));
    const ambiguous=t('The backbone needs at least three noncollinear atoms defining a plane.','平面を決めるには、一直線に並んでいない骨格原子が3個以上必要です。');
    if(backbone.length<3)throw Error(ambiguous);
    const center=mul(backbone.reduce(add,[0,0,0]),1/backbone.length);
    const q=backbone.map(v=>sub(v,center)),axes=[0,1,2];
    const fit=Dynamics.eigen(axes.map(i=>axes.map(j=>q.reduce((s,v)=>s+v[i]*v[j],0))));
    if(fit[1].value-fit[0].value<1e-9*Math.max(1,fit[2].value))throw Error(ambiguous);
    // Choose the sign by atom order, so rigid rotations preserve the edit.
    let n=fit[0].vector;
    const u=sub(backbone[1],backbone[0]);
    const orient=backbone.slice(2).map(v=>dot(n,cross(u,sub(v,backbone[0])))).find(v=>Math.abs(v)>1e-8);
    if(!orient)throw Error(ambiguous);
    if(orient<0)n=mul(n,-1);
    const atoms=m.atoms.map(a=>({...a}));
    for(const [k,i] of ids.entries()){
      const anchor=p(atoms[near(m,i)[0]]),v=sub(p(atoms[i]),anchor);
      const flat=sub(v,mul(n,dot(n,v))),angle=(k?-1:1)*degrees*rad;
      if(len(flat)<1e-9)throw Error(t('A perpendicular bond needs an in-plane direction first.','面に垂直な結合は、先に面内の向きを指定してください。'));
      const direction=add(mul(norm(flat),Math.cos(angle)),mul(n,Math.sin(angle)));
      put(atoms[i],add(anchor,mul(direction,len(v))));
    }
    return atoms;
  }
  function direction(m,i){
    const u=p(m.atoms[i]),r=near(m,i).map(j=>norm(sub(p(m.atoms[j]),u)));
    const maxOrder=Math.max(1,...m.links.filter(b=>other(b,i)>=0).map(b=>b[2]));
    const cos=maxOrder===3?-1:maxOrder===2?-.5:-1/3;
    let best,score=Infinity;
    for(let j=0;j<420;j++){
      const z=(j+.5)/210-1,l=Math.sqrt(1-z*z),v=[l*Math.cos(j*2.399963),l*Math.sin(j*2.399963),z];
      const q=add(u,mul(v,1.12));
      const loss=r.reduce((s,w)=>s+(dot(w,v)-cos)**2,0)+m.atoms.reduce((s,a,t)=>t===i?s:s+.003/Math.max(1e-6,len(sub(p(a),q))**6),0);
      if(loss<score){score=loss;best=v}
    }
    return best;
  }
  function hydrogen(m,ids,missing){
    const targets=ids?.length?ids:m.atoms.map((_,i)=>i);
    for(const i of targets){
      const a=m.atoms[i];if(a.el==='H')continue;
      const count=missing?.[i]??(valence[a.el]||0)-m.links.reduce((s,b)=>s+(other(b,i)>=0?b[2]:0),0);
      for(let j=0;j<count;j++){
        const v=direction(m,i);m.links.push([i,m.atoms.length,1]);m.atoms.push(put({el:'H'},add(p(a),mul(v,dist(a.el,'H')))));
      }
    }
  }
  function fragment(type){
    const groups={OH:[['O',0,0,0],['H',.32,.905,0]],NH2:[['N',0,0,0],['H',.46,.89,0],['H',.46,-.89,0]],COOH:[['C',0,0,0],['O',.61,1.055,0],['O',.67,-1.16,0],['H',1.63,-1.16,0]],CH3:[['C',0,0,0],['H',.36,1.03,0],['H',.36,-.515,.892],['H',.36,-.515,-.892]]};
    if(type==='Ph'||type==='Py'){
      const atoms=[],links=[];
      for(let i=0;i<6;i++){
        const a=i*Math.PI/3;atoms.push({el:type==='Py'&&i===3?'N':'C',x:1.396*(1-Math.cos(a)),y:1.396*Math.sin(a),z:0});
        links.push([i,(i+1)%6,i%2?1:2]);
      }
      const m={atoms,links};hydrogen(m,[1,2,3,4,5]);return m;
    }
    if(!Object.hasOwn(groups,type))throw Error('フラグメントを指定してください。');
    return prepare({atoms:groups[type].map(([el,x,y,z])=>({el,x,y,z}))});
  }
  function clip(m,ids){
    const copy=prepare(m);remove(copy,copy.atoms.map((_,i)=>i).filter(i=>!ids.includes(i)));
    const anchor=p(copy.atoms[0]);copy.atoms.forEach(a=>put(a,sub(p(a),anchor)));return {atoms:copy.atoms,links:copy.links};
  }
  function append(m,part,i,pos){
    const frag=structuredClone(part);
    let axis=[1,0,0],base=pos||[0,0,0];
    if(i!=null){
      if(m.atoms[i].el==='H'&&near(m,i).length===1){
        const j=near(m,i)[0];axis=norm(sub(p(m.atoms[i]),p(m.atoms[j])));i=remove(m,[i]).get(j);
      }else axis=direction(m,i);
      base=add(p(m.atoms[i]),mul(axis,dist(m.atoms[i].el,frag.atoms[0].el)));
    }
    const n=m.atoms.length,y=perp(axis),z=cross(axis,y);
    for(const a of frag.atoms)m.atoms.push(put(a,add(base,add(mul(axis,a.x),add(mul(y,a.y),mul(z,a.z))))));
    for(const [a,b,k] of frag.links)m.links.push([a+n,b+n,k]);
    if(i!=null)m.links.push([i,n,1]);
    return n;
  }
  function tidy(m){
    // Position-based bond length and 1-3 angle restraints. No electronic energy.
    const a=m.atoms,pairs=new Map(),id=(i,j)=>[Math.min(i,j),Math.max(i,j)].join(':');
    for(const [i,j,k] of m.links)pairs.set(id(i,j),[dist(a[i].el,a[j].el,k),.42]);
    for(let i=0;i<a.length;i++){
      const adj=near(m,i),multi=m.links.filter(b=>other(b,i)>=0).map(b=>b[2]);
      const cos=multi.includes(3)||multi.filter(k=>k===2).length===2?-1:multi.includes(2)?-.5:a[i].el==='O'?-.25:-1/3;
      for(const j of adj)for(const k of adj)if(j<k&&!pairs.has(id(j,k))){
        const u=pairs.get(id(i,j))[0],v=pairs.get(id(i,k))[0];
        pairs.set(id(j,k),[Math.sqrt(u*u+v*v-2*u*v*cos),.11]);
      }
    }
    const constraints=[];
    a.forEach((x,i)=>{for(let j=0;j<i;j++)constraints.push([i,j,...(pairs.get(id(i,j))||[1.35*dist(x.el,a[j].el),.06,true])])});
    if(a.every(t=>t.z===a[0].z)&&a.some((_,i)=>near(m,i).length===4))a.forEach((t,i)=>t.z+=.025*Math.sin(i*2));
    for(let loop=0;loop<110;loop++)for(const [i,j,d,r,repel] of constraints){
      const v=sub(p(a[i]),p(a[j])),l=len(v);if(!l||repel&&l>d)continue;
      const dx=mul(v,r*(d/l-1));put(a[i],add(p(a[i]),dx));put(a[j],sub(p(a[j]),dx));
    }
  }
  globalThis.Builder={validate,prepare,measure,adjust,terminalBonds,tilt,remove,bond,hydrogen,fragment,append,clip,tidy};
})();
