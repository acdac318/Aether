// Publication drawing geometry. Layout units are independent of the 3D atom coordinates.
;(()=>{
'use strict';
const check=(x,s='Invalid drawing')=>{if(!x)throw Error(s)};
const escape=s=>String(s).replace(/&/g,'&amp;').replace(/</g,'&lt;').replace(/>/g,'&gt;').replace(/"/g,'&quot;');
const distance=(a,b)=>Math.hypot(b.x-a.x,b.y-a.y);
const angle=(a,b)=>Math.atan2(b.y-a.y,b.x-a.x);
const radial=(a,t,r)=>({x:a.x+r*Math.cos(t),y:a.y+r*Math.sin(t)});
const n=v=>+v.toFixed(3);
const point=p=>n(p.x)+','+n(p.y);
const colors={O:'#cb2937',N:'#1754bf',Br:'#903227',F:'#267147',Cl:'#267147',S:'#987100',I:'#673aa1',P:'#b44c0d'};
const baseLength=g=>{
  const s=g.links.map(([i,j])=>distance(g.atoms[i],g.atoms[j])).filter(x=>x>0).sort((a,b)=>a-b);
  return s[s.length>>1]||64;
};
function checked(g){
  check(Array.isArray(g?.atoms)&&g.atoms.length<=512&&g.atoms.every(a=>a&&Molecule.elements.includes(a.el)&&a.el&&
    Number.isFinite(a.x)&&Number.isFinite(a.y)&&Math.max(Math.abs(a.x),Math.abs(a.y))<1e5&&
    Number.isInteger(a.charge??0)&&Math.abs(a.charge??0)<=3&&Number.isInteger(a.isotope??0)&&(a.isotope??0)>=0&&(a.isotope??0)<400));
  Builder.validate(g.atoms,g.links);
  check(g.links.every(([a,b,o,s])=>distance(g.atoms[a],g.atoms[b])>.001&&(!s||o===1&&['up','down','either'].includes(s))),'Invalid wedge or coincident atoms');
  check(!g.notes||Array.isArray(g.notes)&&g.notes.length<=512&&g.notes.every(a=>['text','arrow','equilibrium','plus'].includes(a.kind)&&
    [a.x,a.y,a.x2,a.y2].every(v=>Number.isFinite(v)&&Math.abs(v)<1e5)&&typeof a.text==='string'&&a.text.length<=160));
  return g;
}
function bbox(g){
  const points=[...g.atoms,...(g.notes||[]).flatMap(a=>[a,{x:a.x2,y:a.y2},...(a.kind==='text'?[{x:a.x+11*a.text.length,y:a.y}]:[])])];
  if(!points.length)return [0,0,660,365];
  const xs=points.map(a=>a.x),ys=points.map(a=>a.y);
  return [Math.min(...xs)-64,Math.min(...ys)-38,Math.max(...xs)-Math.min(...xs)+128,Math.max(...ys)-Math.min(...ys)+76];
}
function ringSide(g,idx,adj){
  const [i,j]=g.links[idx],queue=[[i]],visited=new Set([i]);
  for(const path of queue){
    const u=path.at(-1);
    for(const v of adj[u])if(!(u===i&&v===j)&&!visited.has(v)){
      if(v===j){
        const a=g.atoms[i],b=g.atoms[j];
        return Math.sign(path.reduce((s,k)=>s+(b.x-a.x)*(g.atoms[k].y-a.y)-(b.y-a.y)*(g.atoms[k].x-a.x),0));
      }
      queue.push([...path,v]);visited.add(v);
    }
  }
  return 0;
}
function art(g,o={}){
  // Interactive ink follows the editor. Standalone artwork keeps its print palette.
  const {atoms,links}=g,adj=atoms.map(()=>[]),ink=o.interactive?'currentColor':'#111317',z=Math.min(1.32,Math.max(.32,baseLength(g)/68));
  const weight=(o.bold?2.8:2.15)*z;
  for(const [i,j] of links){adj[i].push(j);adj[j].push(i)}
  let missing=[];
  try{missing=Formula.validate(g,false).missing}catch{}
  const labels=atoms.map((a,i)=>{
    const hide=a.el==='C'&&adj[i].length&&!a.charge&&!a.isotope&&!o.explicit;
    if(hide)return null;
    const h=o.hydrogen===false?0:missing[i]||0;
    const neighbors=adj[i].map(k=>atoms[k]),left=neighbors.length===1&&neighbors[0].x>a.x;
    const isotope=a.isotope?String(a.isotope):'',charge=a.charge?(Math.abs(a.charge)===1?'':Math.abs(a.charge))+(a.charge<0?'−':'+'):'';
    const r=(a.el.length===1?8:12)*z,hw=(h===0?0:h>1?22:15)*z;
    // Put an internal N–H or P–H on the uncrowded side of the vertex.
    const vertical=h&&neighbors.length>=2?(neighbors.reduce((s,b)=>s+b.y-a.y,0)>0?-1:1):0;
    const leftW=r+(left?hw:0)+isotope.length*8*z,rightW=r+(!left&&!vertical?hw:0)+charge.length*8*z;
    return {a,h,r,hw,left,isotope,charge,vertical,leftW,rightW};
  });
  const trim=(i,dx,dy)=>{
    const a=labels[i];if(!a)return 0;
    return Math.min(((dx>=0?a.rightW:a.leftW)+3*z)/(Math.abs(dx)||1e-8),11*z/(Math.abs(dy)||1e-8));
  };
  let s='<g font-family="Arial, Helvetica, sans-serif" fill="'+ink+'" stroke-linejoin="round" stroke-linecap="round">';
  for(const [k,[i,j,order,style]] of links.entries()){
    const a=atoms[i],b=atoms[j],d=distance(a,b)||1,dx=(b.x-a.x)/d,dy=(b.y-a.y)/d;
    const P=(x,h=0)=>({x:a.x+x*dx-h*dy,y:a.y+x*dy+h*dx});
    const from=Math.min(.44*d,trim(i,dx,dy)),to=d-Math.min(.44*d,trim(j,-dx,-dy));
    const line=(h,l=from,r=to)=>'<path d="M'+point(P(l,h))+'L'+point(P(r,h))+'"/>';
    s+='<g '+(o.interactive?'data-link="'+k+'" ':'')+'stroke="'+ink+'" fill="none" stroke-width="'+n(weight)+'">';
    if(o.interactive)s+='<path stroke="transparent" stroke-width="15" d="M'+point(a)+'L'+point(b)+'"/>';
    if(style==='up')s+='<path fill="'+ink+'" stroke="none" d="M'+point(P(from))+'L'+point(P(to,-7*z))+'L'+point(P(to,7*z))+'Z"/>';
    else if(style==='down'){
      for(let f=1;f<=8;f++){const x=from+(to-from)*f/8,w=f*.78*z;s+='<path d="M'+point(P(x,w))+'L'+point(P(x,-w))+'"/>'}
    }else if(style==='either'){
      let w='M'+point(P(from));
      for(let f=0;f<10;f++)w+='Q'+point(P(from+(to-from)*(f+.5)/10,(f%2?4:-4)*z))+' '+point(P(from+(to-from)*(f+1)/10));
      s+='<path d="'+w+'"/>';
    }else if(order===2){
      const side=ringSide(g,k,adj);
      s+=side?line(0)+line(side*7*z,from+.14*(to-from),to-.14*(to-from)):line(-3.25*z)+line(3.25*z);
    }else s+=line(0)+(order===3?line(-6*z)+line(6*z):'');
    s+='</g>';
  }
  atoms.forEach((a,i)=>{
    const l=labels[i],element=o.color&&colors[a.el];
    const color=element&&o.interactive?'var(--atom-'+a.el+','+element+')':element||ink;
    s+='<g transform="translate('+n(a.x)+' '+n(a.y)+')" '+(o.interactive?'data-node="'+i+'" ':'')+'text-anchor="middle" fill="'+color+'">';
    if(o.interactive)s+='<circle class="hit" r="13" fill="transparent"/>'+(o.chosen===i?'<circle r="12" fill="#1e64ff" opacity=".14"/>':'');
    const text=(str,x,y,size)=>str?'<text x="'+n(x)+'" y="'+n(y+size*.35*z)+'" font-size="'+n(size*z)+'">'+escape(str)+'</text>':'';
    if(l){
      const {r,left,h,vertical}=l;
      s+=text(a.el,0,0,21)+text(l.charge,l.rightW-4*z,-9*z,14)+text(l.isotope,-r-4*z*l.isotope.length,-9*z,13);
      if(h){
        const x=vertical?0:left?-r-l.hw+7*z:r+7*z,y=vertical*20*z;
        s+=text('H',x,y,21)+text(h>1?h:'',x+11*z,y+5*z,13.5);
      }
    }
    if(o.numbers)s+=text(i+1,10*z,-20*z,11);
    s+='</g>';
  });
  for(const [i,a] of (g.notes||[]).entries()){
    s+='<g '+(o.interactive?'data-note="'+i+'" ':'')+'transform="translate('+point(a)+')">';
    if(a.kind==='text'||a.kind==='plus')s+='<text font-size="'+(a.kind==='plus'?27:19)+'" y="6">'+escape(a.kind==='plus'?'+':a.text)+'</text>';
    else{
      const b={x:a.x2,y:a.y2},d=distance(a,b),arrow=(dy,half)=>'<path d="M0 '+dy+'h'+n(d-1)+'" stroke="'+ink+'" stroke-width="2"/><path d="M'+n(d)+' '+dy+'l-14 -5 3 5 '+(half?'':'-3 5')+'Z"/>';
      s+='<g transform="rotate('+n(180*angle(a,b)/Math.PI)+')">'+(a.kind==='arrow'?arrow(0,false):arrow(-3,true)+'<g transform="translate('+n(d)+' 0) rotate(180)">'+arrow(-3,true)+'</g>')+'</g>';
    }
    s+='</g>';
  }
  return s+'</g>';
}
function svg(g,o={}){
  checked(g);
  const box=bbox(g);
  return '<svg xmlns="http://www.w3.org/2000/svg" width="'+Math.ceil(box[2])+'" height="'+Math.ceil(box[3])+'" viewBox="'+box.map(n).join(' ')+'">'+art(g,{...o,interactive:false})+'</svg>';
}
function smiles(g){
  checked(g);
  check(g.atoms.length&&!g.links.some(b=>b[3]),'Use MOL for stereobonds.');
  const adj=g.atoms.map(()=>[]),children=adj.map(()=>[]),tags=adj.map(()=>''),visited=new Set(),edges=new Set();
  for(const [k,[i,j,b]] of g.links.entries()){adj[i].push([k,j,b]);adj[j].push([k,i,b])}
  const symbol=b=>['','','=','#'][b],roots=[];
  let next=1;
  function dfs(i){
    visited.add(i);
    for(const [k,j,b] of adj[i])if(!edges.has(k)){
      edges.add(k);
      if(visited.has(j)){
        check(next<=99,'Too many ring closures. Use MOL.');
        const code=(next>=10?'%':'')+(next++);
        tags[i]+=symbol(b)+code;tags[j]+=code;
      }else{children[i].push([j,b]);dfs(j)}
    }
  }
  for(let i=0;i<adj.length;i++)if(!visited.has(i)){roots.push(i);dfs(i)}
  const {missing}=Formula.validate(g,false);
  function emit(i){
    const {charge=0,isotope=0,el}=g.atoms[i],h=missing[i];
    const cat=charge>0?'+':charge<0?'-':'';
    const label=charge||isotope||el==='H'||el==='Si'?'['+(isotope||'')+el+(h?'H'+(h===1?'':h):'')+cat+(Math.abs(charge)>1?Math.abs(charge):'')+']':el;
    return label+tags[i]+children[i].map(([j,b],k)=>{
      const child=symbol(b)+emit(j);return k===children[i].length-1?child:'('+child+')';
    }).join('');
  }
  return roots.map(emit).join('.');
}
function mol(g){
  checked(g);
  check(g.atoms.length&&g.links.length<1000,'No structure or too many bonds');
  const fixed=x=>x.toFixed(4).padStart(10,' '),f=x=>String(x).padStart(3,' '),scale=1.5/baseLength(g);
  const a=[String(g.name||'Sketch').replace(/[\r\n]/g,' ').slice(0,70),'  Aether            2D','',f(g.atoms.length)+f(g.links.length)+'  0  0  0  0            999 V2000'];
  for(const p of g.atoms)a.push(fixed((p.x-g.atoms[0].x)*scale)+fixed((g.atoms[0].y-p.y)*scale)+fixed(0)+' '+p.el.padEnd(3)+' 0  0  0  0  0  0  0  0  0  0  0  0');
  for(const [i,j,o,s] of g.links)a.push(f(i+1)+f(j+1)+f(o)+f(({up:1,down:6,either:4})[s]||0)+'  0  0  0');
  for(const [key,code] of [['charge','CHG'],['isotope','ISO']]){
    const pairs=g.atoms.flatMap((p,i)=>p[key]?[f(i+1)+' '+f(p[key])]:[]);
    while(pairs.length){const group=pairs.splice(0,8);a.push('M  '+code+f(group.length)+' '+group.join(' '))}
  }
  return a.join('\n')+'\nM  END\n';
}
function readMol(text){
  const a=text.replace(/\r/g,'').split('\n'),line=a[3]||'',na=+line.slice(0,3),nb=+line.slice(3,6);
  check(line.includes('V2000')&&na>=1&&na<=512&&nb>=0&&nb<1000&&a.includes('M  END'),'Use an ordinary V2000 molfile.');
  const atoms=a.slice(4,4+na).map(s=>{
    const c=+s.slice(36,39);check(!+s.slice(34,36)&&c!==4&&c>=0&&c<=7&&!+s.slice(39,42),'Unsupported mass, radical or parity field');
    return {el:s.slice(31,34).trim(),x: +s.slice(0,10),y:-s.slice(10,20),...(c?{charge:4-c}:{})};
  });
  const links=a.slice(4+na,4+na+nb).map(s=>{
    const code=+s.slice(9,12);check([0,1,4,6].includes(code),'Unsupported stereochemistry');
    return [+s.slice(0,3)-1,+s.slice(3,6)-1,+s.slice(6,9),...(code?[({1:'up',4:'either',6:'down'})[code]]:[])];
  });
  for(const s of a.slice(4+na+nb)){
    if(s==='M  END')break;
    check(/^M  (CHG|ISO)\s/.test(s),'Unsupported molfile property.');
    const [,code,num,...v]=s.trim().split(/\s+/);check(+num*2===v.length);
    for(let k=0;k<v.length;k+=2)atoms[+v[k]-1][code==='CHG'?'charge':'isotope']=+v[k+1];
  }
  return checked({name:a[0],atoms,links});
}
function ring(g,size,aromatic,p,node=-1,edge=-1){
  check(Number.isInteger(size)&&size>=3&&size<=8);
  const {atoms,links}=g,joined=edge>=0,anchor=node>=0||joined;
  let step=baseLength(g),b=joined?links[edge][0]:node,c=joined?links[edge][1]:-1;
  if(joined)step=distance(atoms[b],atoms[c]);
  const r=step/(2*Math.sin(Math.PI/size));
  let center=p,first=-Math.PI/2,sign=1;
  if(joined){
    const u=atoms[b],v=atoms[c],mid={x:(u.x+v.x)/2,y:(u.y+v.y)/2};
    const t=angle(u,v),height=r*Math.cos(Math.PI/size);
    const opts=[1,-1].map(s=>{
      const m=radial(mid,t+s*Math.PI/2,height);
      const clearance=Math.min(...atoms.filter((_,i)=>i!==b&&i!==c).map(a=>distance(a,m)));
      return {m,s,score:(isFinite(clearance)?clearance:0)-.01*distance(m,p)};
    }).sort((a,b)=>b.score-a.score);
    center=opts[0].m;sign=opts[0].s;first=angle(center,u);
  }else if(anchor){
    const a=atoms[node],other=links.flatMap(([i,j])=>i===node?[j]:j===node?[i]:[]);
    const dx=other.reduce((s,i)=>s+a.x-atoms[i].x,0),dy=other.reduce((s,i)=>s+a.y-atoms[i].y,0);
    const t=Math.round(Math.atan2(dy,dx)*6/Math.PI)*Math.PI/6;
    center=radial(a,t,r);first=t+Math.PI;
  }
  const ids=[];
  for(let k=0;k<size;k++){
    if(k===0&&anchor)ids.push(b);
    else if(k===1&&joined)ids.push(c);
    else ids.push(atoms.push({el:'C',...radial(center,first+sign*k*2*Math.PI/size,r)})-1);
  }
  for(let k=joined?1:0;k<size;k++){
    const pair=[ids[k],ids[(k+1)%size]];
    const order=aromatic&&k%2===0&&pair.every(i=>!links.some(([a,b,m])=>m>1&&(i===a||i===b)))?2:1;
    links.push([...pair,order]);
  }
  return g;
}
globalThis.Drawing=Object.freeze({art,svg,smiles,mol,readMol,checked,ring,baseLength,bbox});
})();

