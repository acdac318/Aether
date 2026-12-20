;(function(){
'use strict';
// Occupations read from right to left in each 6-bit field, alpha modes 0..5.
// The simulation retains the entire 20 x 20 determinant basis until projection.
const ABC='ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/';
const bits=x=>{let n=0;for(;x;x&=x-1)n++;return n};
const strs=Array.from({length:64},(_,i)=>i).filter(i=>bits(i)===3);
const det=strs.flatMap(a=>strs.map(b=>a|(b<<6)));
const pos=new Map(det.map((d,i)=>[d,i]));
const key=s=>parseInt(s.slice(0,6),2)|(parseInt(s.slice(6),2)<<6);
const transitions=new Map();
const nitrogen={det,pos,transitions};
function check(ok,msg){if(!ok)throw Error(msg)}
// Apply a†_a a†_b a_j a_i (or a†_a a_i), rightmost first.
function edges(orb,{det,pos,transitions}){
  const name=orb.join(' ');
  if(!transitions.has(name)){
    const pairs=[];
    for(const [index,d] of det.entries()){
      let z=d,sign=1;
      for(let j=0;j<orb.length;j++){
        const source=j<orb.length/2,bit=1<<orb[source?j:orb.length-1-(j-orb.length/2)];
        if(!!(z&bit)!==source){sign=0;break}
        if(bits(z&(bit-1))%2)sign*=-1;
        z^=bit;
      }
      if(sign)pairs.push([index,pos.get(z),sign]);
    }
    transitions.set(name,pairs);
  }
  return transitions.get(name);
}
function apply(re,im,{op,orb,angle},sector){
  const {det}=sector;
  if(angle===0)return;
  const c=Math.cos(angle),s=Math.sin(angle);
  if(op==='J'){
    const mask=(1<<orb[0])|(1<<orb[1]);
    for(let i=0;i<det.length;i++)if((det[i]&mask)===mask){
      const r=re[i],v=im[i];re[i]=c*r-s*v;im[i]=s*r+c*v;
    }
  }else for(const [i,j,sign] of edges(orb,sector)){
    const t=sign*s,ri=re[i],ii=im[i];
    re[i]=c*ri-t*re[j];re[j]=t*ri+c*re[j];
    im[i]=c*ii-t*im[j];im[j]=t*ii+c*im[j];
  }
}
function parse(text,m=6){
  check(typeof text==='string'&&text.length*128<=(globalThis.navigator?.deviceMemory||2)*2**26,'Gate program exceeds browser memory budget');
  const ops=[];
  for(const [i,line] of text.split(/\r?\n/).entries()){
    const raw=line.split('#')[0].trim();
    if(!raw)continue;
    const tokens=raw.split(/\s+/),op=tokens.shift(),angle=Number(tokens.pop()),orb=tokens.map(Number);
    const valid=orb.every(x=>Number.isInteger(x)&&x>=0&&x<2*m)&&new Set(orb).size===orb.length;
    const balance=orb.reduce((s,j,k)=>s+(j<m?0:(k<orb.length/2?1:-1)),0);
    check(valid&&Number.isFinite(angle)&&Math.abs(angle)<=100&&
      (op==='J'&&orb.length===2||balance===0&&((op==='S'&&orb.length===2)||(op==='D'&&orb.length===4))),
      'Gate '+(i+1)+' · S i a θ / D i j a b θ / J i j θ');
    ops.push({op,orb,angle});
  }
  return ops;
}
// Public extension boundary. The data document is declarative. It contains
// only wire indices, finite constants and affine references to named angles.
const registered=new Map();
const own=(o,k)=>Object.prototype.hasOwnProperty.call(o,k);
const plain=o=>o&&typeof o==='object'&&!Array.isArray(o)&&(Object.getPrototypeOf(o)===Object.prototype||Object.getPrototypeOf(o)===null);
const allowed=(o,keys)=>plain(o)&&Object.keys(o).every(k=>keys.includes(k));
const attr=k=>/^[A-Za-z][A-Za-z0-9_]*$/.test(k)&&!['constructor','prototype'].includes(k);
const fixed=['X','Y','Z','H','S','SDG','T','TDG','CX','CY','CZ','SWAP','CCX'];
const rotating=['RX','RY','RZ','P','CRX','CRY','CRZ','CP','RXX','RYY','RZZ'];
function angleValue(x,params){
  if(Number.isFinite(x))return x;
  if(typeof x==='string')x={parameter:x};
  check(allowed(x,['parameter','scale','offset'])&&typeof x.parameter==='string'&&own(params,x.parameter)&&
      (!own(x,'scale')||Number.isFinite(x.scale))&&(!own(x,'offset')||Number.isFinite(x.offset)),'Check the gate angle');
  const angle=(x.scale??1)*params[x.parameter]+(x.offset??0);
  check(Number.isFinite(angle),'Nonfinite angle');return angle;
}
function validate(def){
  check(allowed(def,['format','id','name','qubits','initial','parameters','gates'])&&def.format==='aether.circuit.v1','Expected aether.circuit.v1');
  check(typeof def.id==='string'&&/^[a-zA-Z0-9][a-zA-Z0-9._-]*$/.test(def.id)&&typeof def.name==='string'&&def.name.trim(),'Invalid circuit identity');
  check(['hf','zero'].includes(def.initial)&&Number.isSafeInteger(def.qubits)&&def.qubits>0,'Invalid initial state or width');
  check(plain(def.parameters)&&Object.entries(def.parameters).every(([k,v])=>attr(k)&&Number.isFinite(v)),'Check the parameter names and values');
  check(Array.isArray(def.gates)&&def.gates.length,'Supply gates');
  for(const [i,g] of def.gates.entries()){
    const valid=allowed(g,['op','wires','angle'])&&Array.isArray(g.wires);
    check(valid&&(fixed.includes(g.op)||rotating.includes(g.op)),'Unknown gate '+(i+1));
    const n=g.op==='CCX'?3:g.op.startsWith('C')||g.op==='SWAP'||/^R(XX|YY|ZZ)$/.test(g.op)?2:1;
    check(g.wires.length===n&&new Set(g.wires).size===n&&g.wires.every(q=>Number.isSafeInteger(q)&&q>=0&&q<def.qubits),'Check wires at gate '+(i+1));
    if(rotating.includes(g.op))angleValue(g.angle,def.parameters);
    else check(!own(g,'angle'),'Unexpected angle at gate '+(i+1));
  }
  return JSON.parse(JSON.stringify(def));
}
// OpenQASM 2 input subset. Parse angle expressions into affine form. Runtime
// parameter values come only from the caller or opt-in Aether @param comments.
function qasmAngle(text,params){
  const token=/\s*(?:(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?|[A-Za-z][A-Za-z0-9_]*|[()+*/^-])/y;
  const items=[];
  text=text.trim();
  while(token.lastIndex<text.length){
    const part=token.exec(text);
    check(part,'Invalid angle token');items.push(part[0].trim());
  }
  let index=0,depth=0;
  function value(scale,offset,parameter){
    check(Number.isFinite(scale)&&Number.isFinite(offset),'Invalid angle arithmetic');
    return {scale,offset,parameter:scale?parameter:undefined};
  }
  const num=x=>value(0,x);
  function expr(min=0){
    check(++depth<=128,'Too many nested angle operations');
    const t=items[index++];let a;
    if(t==='('){
      a=expr();check(items[index++]===')','Unclosed angle parentheses');
    }else if(t==='+'||t==='-'){
      a=expr(3);if(t==='-')a=value(-a.scale,-a.offset,a.parameter);
    }else if(t==='pi')a=num(Math.PI);
    else if(Number.isFinite(Number(t)))a=num(Number(t));
    else if(own(params,t))a=value(1,0,t);
    else if(['sqrt','sin','cos','tan','ln','exp'].includes(t)&&items[index++]==='('){
      const arg=expr();
      check(!arg.parameter&&items[index++]===')','Functions require constant arguments');
      a=num(Math[t==='ln'?'log':t](arg.offset));
    }else throw Error('Unknown angle '+(t||'')+'. Declare // @param theta = pi/4');
    const prec={'+':1,'-':1,'*':2,'/':2,'^':4};
    while(own(prec,items[index])&&prec[items[index]]>=min){
      const op=items[index++],b=expr(prec[op]+(op==='^'?0:1));
      check(!a.parameter||!b.parameter||a.parameter===b.parameter,'Use one named angle per gate');
      const name=a.parameter||b.parameter;
      if(op==='+'||op==='-'){
        const sign=op==='+'?1:-1;
        a=value(a.scale+sign*b.scale,a.offset+sign*b.offset,name);
      }else if(op==='*'){
        check(!(a.parameter&&b.parameter),'Nonlinear parameter product');
        a=value(a.scale*b.offset+b.scale*a.offset,a.offset*b.offset,name);
      }else if(op==='/'){
        check(!b.parameter&&b.offset!==0,'Use a nonzero constant denominator');
        a=value(a.scale/b.offset,a.offset/b.offset,name);
      }else{
        check(!name,'Powers require constants');a=num(a.offset**b.offset);
      }
    }
    --depth;return a;
  }
  const out=expr();
  check(index===items.length,'Unexpected angle token');
  return out.parameter?out:out.offset;
}
function fromQasm(text,{id='qasm-input',name='OpenQASM 2',parameters={}}={}){
  check(typeof text==='string'&&plain(parameters),'Expected QASM text and named parameters');
  const d={format:'aether.circuit.v1',id,name,qubits:0,initial:'zero',parameters:{...parameters},gates:[]};
  const regs=new Map(),measured=new Set(),declared=new Set();
  let classical=0,header=false,part='',start=1,used=0;
  const fail=(line,message)=>{throw Error('OpenQASM · line '+line+' · '+message)};
  const available=Math.floor((globalThis.navigator?.deviceMemory||2)*2**27/512);
  function arg(raw,type){
    const ref=/^([a-z][A-Za-z0-9_]*)(?:\s*\[\s*(\d+)\s*\])?$/.exec(raw.trim());
    const reg=ref&&regs.get(ref[1]);
    check(reg?.type===type,'Unknown '+type+' operand '+raw);
    if(ref[2]===undefined)return reg;
    const i=Number(ref[2]);check(i<reg.n,'Index out of range '+raw);
    return {start:reg.start+i,n:1};
  }
  function statement(s){
    if(!header){check(/^OPENQASM\s+2\.0$/.test(s),'Expected OPENQASM 2.0');header=true;return}
    const opname=/^[a-zA-Z][a-zA-Z0-9_]*/.exec(s)?.[0];
    check(opname,'Expected a gate or register');
    if(opname==='measure'){
      const t=/^measure\s+(.+?)\s*->\s*(.+)$/.exec(s);
      check(t,'Expected a terminal measurement');
      const q=arg(t[1],'qreg'),c=arg(t[2],'creg');
      check(q.n===c.n&&q.start===c.start,'Only full identity measurement is supported');
      check(q.n<=available,'Measurement map exceeds available memory');
      for(let j=0;j<q.n;j++){
        check(!measured.has(j+q.start),'Duplicate measurement');measured.add(j+q.start);
      }
      return;
    }
    check(!measured.size,'Mid-circuit measurement is unsupported');
    if(opname==='include'){
      check(/^include\s+"qelib1\.inc"$/.test(s),'Only qelib1.inc is recognized');return;
    }
    if(opname==='qreg'||opname==='creg'){
      const m=/^(qreg|creg)\s+([a-z][A-Za-z0-9_]*)\s*\[\s*(\d+)\s*\]$/.exec(s);
      check(m&&!regs.has(m[2]),'Invalid or repeated register');
      const n=Number(m[3]),start=opname==='qreg'?d.qubits:classical;
      check(n>0&&Number.isSafeInteger(n+start),'Invalid register size');
      regs.set(m[2],{type:opname,n,start});
      if(opname==='qreg')d.qubits+=n;else classical+=n;
      return;
    }
    if(opname==='barrier'){
      s.slice(opname.length).split(',').forEach(v=>arg(v,'qreg'));return;
    }
    const original=opname.toUpperCase(),op=original==='U1'?'P':original==='CU1'?'CP':original;
    check([...fixed,...rotating,'U','U2','U3','ID'].includes(op),'Unsupported operation '+opname);
    let tail=s.slice(opname.length).trim(),angles=[];
    if(tail.startsWith('(')){
      const end=tail.lastIndexOf(')');
      check(end>0,'Missing closing parenthesis');
      angles=tail.slice(1,end).split(',').map(a=>qasmAngle(a,d.parameters));tail=tail.slice(end+1);
    }
    const count=op==='U'||op==='U3'?3:op==='U2'?2:rotating.includes(op)?1:0;
    check(angles.length===count,'Expected '+count+' angles for '+opname);
    const refs=tail.split(',').map(v=>arg(v,'qreg'));
    const width=refs.reduce((max,v)=>Math.max(max,v.n),0);
    check(refs.every(x=>x.n===1||x.n===width),'Register widths do not agree');
    check((used+=width*(count>1?3:1))<=available,'Expanded circuit exceeds memory budget');
    const arity=op==='CCX'?3:op.startsWith('C')||op==='SWAP'||/^R(XX|YY|ZZ)$/.test(op)?2:1;
    check(refs.length===arity,'Unexpected wire count for '+opname);
    for(let i=0;i<width;i++){
      const wires=refs.map(x=>x.start+(x.n===1?0:i));
      check(new Set(wires).size===arity,'Repeated gate wire');
      if(count>1){
        const [theta,phi,lambda]=count===2?[Math.PI/2,...angles]:angles;
        d.gates.push({op:'P',wires,angle:lambda},{op:'RY',wires,angle:theta},{op:'P',wires,angle:phi});
      }else if(op!=='ID')d.gates.push(count?{op,wires,angle:angles[0]}:{op,wires});
    }
  }
  const lines=text.replace(/^\uFEFF/,'').split(/\r?\n/);
  for(const [index,line] of lines.entries()){
    const n=index+1,source=line.split('//')[0];
    if(/^\s*\/\/\s*@param\b/.test(line)){
      const m=/^\s*\/\/\s*@param\s+([a-zA-Z][a-zA-Z0-9_]*)\s*=\s*(.+)$/.exec(line);
      if(!m||!attr(m[1])||m[1]==='pi'||declared.has(m[1]))fail(n,'Use // @param theta = pi/4');
      declared.add(m[1]);
      try{const x=qasmAngle(m[2],{});if(!own(parameters,m[1]))d.parameters[m[1]]=x}catch(e){fail(n,e.message)}
    }
    const pieces=source.split(';');
    for(let i=0;i<pieces.length;i++){
      const x=pieces[i].trim();if(x&&!part)start=n;
      if(x)part+=(part?' ':'')+x;
      if(i===pieces.length-1)break;
      try{statement(part)}catch(e){fail(start,e.message)}
      part='';
    }
  }
  if(part)fail(start,'Missing semicolon');
  check(header,'Missing OPENQASM 2.0 header');
  if(measured.size)check(measured.size===d.qubits&&classical===d.qubits,'OpenQASM · expected all qubits and classical bits in terminal measurement');
  return validate(d);
}
// Export the unprojected elementary gate sequence with current angles bound.
// Do not confuse this file with qasm(), the projected measurement circuit.
function inputQasm(def,parameters={},hfIndices=[]){
  const d=validate(def);
  check(plain(parameters)&&Object.entries(parameters).every(([k,x])=>own(d.parameters,k)&&Number.isFinite(x)),'Check parameter values');
  const bound={...d.parameters,...parameters};
  const lines=['OPENQASM 2.0;','include "qelib1.inc";','qreg q['+d.qubits+'];'];
  const emit=(op,wires,a)=>lines.push(op+(a===undefined?'':'('+a.toString()+')')+' '+wires.map(i=>'q['+i+']').join(',')+';');
  if(d.initial==='hf'){
    check(hfIndices.length&&new Set(hfIndices).size===hfIndices.length&&hfIndices.every(i=>Number.isSafeInteger(i)&&i>=0&&i<d.qubits),'Specify the occupied Hartree–Fock wires');
    hfIndices.forEach(i=>emit('x',[i]));
  }
  for(const g of d.gates){
    const w=g.wires,op=g.op.toLowerCase(),a=own(g,'angle')?angleValue(g.angle,bound):undefined;
    if(/^r(xx|yy|zz)$/.test(op)){
      if(op==='rxx')w.forEach(q=>emit('h',[q]));
      if(op==='ryy')w.forEach(q=>emit('rx',[q],Math.PI/2));
      emit('cx',w);emit('rz',[w[1]],a);emit('cx',w);
      if(op==='rxx')w.forEach(q=>emit('h',[q]));
      if(op==='ryy')w.forEach(q=>emit('rx',[q],-Math.PI/2));
    }else if(op==='crx'||op==='cry'){
      if(op==='crx')emit('rz',[w[1]],Math.PI/2);
      emit('ry',[w[1]],a/2);emit('cx',w);emit('ry',[w[1]],-a/2);emit('cx',w);
      if(op==='crx')emit('rz',[w[1]],-Math.PI/2);
    }else if(op==='swap'){
      emit('cx',w);emit('cx',[w[1],w[0]]);emit('cx',w);
    }else emit(op==='p'?'u1':op==='cp'?'cu1':op,w,a);
  }
  return lines.join('\n')+'\n';
}
function changed(){
  if(typeof window!=='undefined')window.dispatchEvent(new Event('aether-circuits'));
}
const storageKey='aether.circuit.v1/';
function register(def,{persist=false,replace=false}={}){
  const copy=validate(def);
  check(replace||!registered.has(copy.id)||JSON.stringify(copy)===JSON.stringify(registered.get(copy.id)),'Duplicate circuit ID. Change id in the file.');
  if(persist)localStorage.setItem(storageKey+copy.id,JSON.stringify(copy));
  registered.set(copy.id,copy);changed();return 'ext/'+copy.id;
}
function unregister(id){
  if(typeof window!=='undefined')try{localStorage.removeItem(storageKey+id)}catch{}
  const removed=registered.delete(id);changed();return removed;
}
const list=()=>Array.from(registered.values(),d=>validate(d));
if(typeof window!=='undefined'){
  try{
    for(const k of Object.keys(localStorage))if(k.startsWith(storageKey)){
      try{const def=validate(JSON.parse(localStorage.getItem(k)));if(k===storageKey+def.id)registered.set(def.id,def)}catch{}
    }
  }catch{}
}
// Reference statevector engine for imported elementary gates; little-endian wires.
function statevector(def,params={},hf){
  const d=validate(def);
  check(plain(params)&&Object.entries(params).every(([k,v])=>own(d.parameters,k)&&Number.isFinite(v)),'Check parameter values');
  const p={...d.parameters,...params},n=2**d.qubits;
  check(d.qubits<31&&n*16<=(globalThis.navigator?.deviceMemory||2)*2**27,'Statevector memory or wire index overflow');
  if(d.initial==='hf')check(Number.isSafeInteger(hf)&&hf>=0&&hf<n,'Specify the Hartree–Fock bitstring');
  const r=new Float64Array(n),im=new Float64Array(n);
  r[d.initial==='hf'?hf:0]=1;
  for(const g of d.gates){
    const op=g.op,w=g.wires,t=1<<w.at(-1),a=1<<w[0],theta=own(g,'angle')?angleValue(g.angle,p):0;
    let c=Math.cos(theta/2),s=Math.sin(theta/2);
    if(op==='SWAP'){
      for(let i=0;i<n;i++)if(i&a&&!(i&t)){
        const j=i^a^t;
        [r[i],r[j]]=[r[j],r[i]];[im[i],im[j]]=[im[j],im[i]];
      }
      continue;
    }
    if(op==='RXX'||op==='RYY'){
      for(let i=0;i<n;i++)if(!(i&t)){
        const j=i^a^t,u=op==='RYY'&&!(i&a)?-s:s,x=r[i],y=im[i];
        r[i]=c*x+u*im[j];im[i]=c*y-u*r[j];r[j]=c*r[j]+u*y;im[j]=c*im[j]-u*x;
      }
      continue;
    }
    const mask=op.startsWith('C')?w.slice(0,-1).reduce((m,q)=>m|(1<<q),0):0;
    const base=op.replace(/^C+/,'');
    if(base==='P'){c=Math.cos(theta);s=Math.sin(theta)}
    for(let i=0;i<n;i++)if(!(i&t)&&(i&mask)===mask){
      const j=i|t,x=r[i],y=im[i],z=r[j],v=im[j];
      switch(base){
        case 'X': r[i]=z;im[i]=v;r[j]=x;im[j]=y;break;
        case 'Y': r[i]=v;im[i]=-z;r[j]=-y;im[j]=x;break;
        case 'H': r[i]=(x+z)*Math.SQRT1_2;im[i]=(y+v)*Math.SQRT1_2;r[j]=(x-z)*Math.SQRT1_2;im[j]=(y-v)*Math.SQRT1_2;break;
        case 'RX': r[i]=c*x+s*v;im[i]=c*y-s*z;r[j]=c*z+s*y;im[j]=c*v-s*x;break;
        case 'RY': r[i]=c*x-s*z;im[i]=c*y-s*v;r[j]=c*z+s*x;im[j]=c*v+s*y;break;
        case 'RZZ':
        case 'RZ': {
          const u=base==='RZZ'&&(i&a)?-s:s;
          r[i]=c*x+u*y;im[i]=c*y-u*x;r[j]=c*z-u*v;im[j]=c*v+u*z;break;
        }
        case 'Z':r[j]=-z;im[j]=-v;break;
        case 'S':case 'SDG':r[j]=base==='S'?-v:v;im[j]=base==='S'?z:-z;break;
        case 'T':case 'TDG':{
          const q=base==='T'?1:-1;r[j]=(z-q*v)*Math.SQRT1_2;im[j]=(v+q*z)*Math.SQRT1_2;break;
        }
        case 'P': r[j]=c*z-s*v;im[j]=c*v+s*z;break;
        default:throw Error('Unsupported gate');
      }
    }
  }
  return {re:r,im};
}
const families=['HEA','RealAmplitudes','EfficientSU2'];
function template(ansatz,layers=1,scale=1,qubits=12){
  check(Number.isInteger(qubits)&&qubits>=2&&qubits<=30&&qubits%2===0,'Provide an even number of spin orbitals');
  check(families.includes(ansatz)&&Number.isSafeInteger(layers)&&layers>=1,'Check circuit family and layers');
  check(Number.isFinite(scale)&&layers*128*128*20<=(globalThis.navigator?.deviceMemory||2)*2**27,'Check strength and available memory');
  const gates=[];
  const rotate=(q,op,x)=>gates.push({op,wires:[q],angle:{parameter:'strength',scale:x}});
  const layer=(i,post)=>{
    for(let q=0;q<qubits;q++){
      const v=(.23+.065*((3*q+i)%5))*(post?-.83:1);
      rotate(q,'RY',v);
      if(ansatz!=='RealAmplitudes')rotate(q,'RZ',v*(q%2?1.54:-1.17));
    }
  };
  for(let i=0;i<layers;i++){
    layer(i,false);
    if(ansatz==='HEA'){
      for(let start=0;start<2;start++)for(let q=start;q<qubits;q+=2)gates.push({op:'CZ',wires:[q,(q+1)%qubits]});
    }else{
      for(let q=0;q<qubits-1;q++)gates.push({op:'CX',wires:[q,q+1]});
    }
  }
  layer(layers,true);
  return {format:'aether.circuit.v1',id:'custom-'+ansatz+'-'+layers,name:ansatz+' · '+layers,qubits,initial:'hf',parameters:{strength:scale},gates};
}
const defaultDesign={ansatz:'EN',scale:1,layers:1,singles:0,phase:1.55,compress:false,custom:''};
function compile(p,options={}){
  // The N₂ archive uses an Ag subset of the CAS(6,6) sector. An editable
  // molecule supplies all determinants of its own Nα,Nβ sector instead.
  const sector=p.dets?{det:p.dets,pos:new Map(p.dets.map((d,i)=>[d,i])),transitions:new Map()}:nitrogen;
  const {det,pos}=sector,m=p.space?.orbitals??6,o=p.space?.occupied??3,N=det.length;
  const indices=Array.from({length:2*m},(_,i)=>i);
  const occupied=indices.filter(i=>i%m<o),virtual=indices.filter(i=>i%m>=o);
  const cfg={...defaultDesign,...options};
  const {ansatz,scale,layers,singles,phase,compress,custom}=cfg;
  const ext=typeof ansatz==='string'&&ansatz.startsWith('ext/')&&(options.source||registered.get(ansatz.slice(4)));
  check(ext||['EN','LUCJ','UCCSD','HF','PairUCCD',...families].includes(ansatz),'Unknown ansatz');
  if(ext)check(ext.qubits===2*m,'Circuit requires '+2*m+' spin orbitals');
  check(Number.isSafeInteger(layers)&&layers>=1,'Check layer count');
  check(layers*128*128*20<=(globalThis.navigator?.deviceMemory||2)*2**27,'Reduce layers for available memory');
  check([scale,singles,phase].every(x=>Number.isFinite(x))&&typeof compress==='boolean','Check angles');
  const extra=parse(custom,m);
  const k=p.dets||p.labels.map(key),h=new Float64Array(k.length),diag=new Float64Array(k.length);
  if(p.dets){
    for(let i=0;i<N;i++){h[i]=p.H[i];diag[i]=p.H[i*N+i]}
  }else for(const [i,j,v] of p.upper){if(i===0)h[j]=v;if(i===j)diag[j]=v}
  const re=new Float64Array(N),im=new Float64Array(N);
  re[0]=1;
  const ops=[];
  for(let j=1;j<k.length;j++){
    const t=h[j]/Math.min(diag[0]-diag[j],-1e-6);
    if(ansatz==='EN')re[pos.get(k[j])]=scale*t;
    if((ansatz==='UCCSD'||ansatz==='PairUCCD')&&t){
      const occ=occupied.filter(x=>!(k[j]&(1<<x))),vir=virtual.filter(x=>k[j]&(1<<x)),orb=[...occ,...vir];
      if(occ.length>2||ansatz==='PairUCCD'&&!(occ[1]===occ[0]+m&&vir[1]===vir[0]+m))continue;
      const sign=edges(orb,sector)[0][2]; // determinant zero is the HF state
      ops.push({op:occ.length===1?'S':'D',orb,angle:sign*t*scale/layers});
    }
  }
  if(ansatz==='UCCSD'||ansatz==='PairUCCD'){
    // Slater-Condon and spatial symmetry make the other amplitudes zero.
    const delta=ansatz==='PairUCCD'?0:singles/layers;
    const one=delta===0?[]:occupied.flatMap(i=>virtual.filter(a=>(a<m)===(i<m)).map(a=>({op:'S',orb:[i,a],angle:delta/(1+(a-i))})));
    const block=one.concat(ops);ops.length=0;
    for(let r=0;r<layers;r++)ops.push(...block);
  }
  if(ansatz==='LUCJ'){
    // Locally connected on-site opposite-spin phases between equal modes.
    for(let layer=0;layer<layers;layer++){
      const rot=[];
      for(let i=0;i<o;i++)for(let a=o;a<m;a++){
        const pair=k[0]^(1<<i)^(1<<a)^(1<<(i+m))^(1<<(a+m)),j=k.indexOf(pair);
        const ratio=Math.abs(h[j]/Math.min(diag[0]-diag[j],-1e-6));
        const angle=scale*Math.atan(Math.sqrt(ratio))/(1+Math.abs(a-i-o)+layer);
        for(const spin of [0,m])rot.push({op:'S',orb:[i+spin,a+spin],angle});
      }
      ops.push(...rot);
      for(let i=0;i<m;i++)ops.push({op:'J',orb:[i,i+m],angle:phase/layers});
      ops.push(...rot.reverse().map(g=>({...g,angle:-g.angle})));
    }
  }
  ops.push(...extra);
  const norm=Math.hypot(...re);
  for(let j=0;j<N;j++)re[j]/=norm;
  const source=ext||(families.includes(ansatz)?template(ansatz,layers,scale,2*m):null);
  if(source){
    const vector=statevector(source,cfg.parameters||{},k[0]);
    for(let i=0;i<det.length;i++){re[i]=vector.re[det[i]];im[i]=vector.im[det[i]]}
  }
  for(const op of ops)apply(re,im,op,sector);
  const mass=k.map(d=>re[pos.get(d)]**2+im[pos.get(d)]**2);
  const kept=mass.reduce((sum,v)=>sum+v,0);
  check(kept>1e-13,p.dets?'The circuit has no component with this electron count.':'No Ag component · D₂h Ag ≈ 0');
  const prob=mass.map(v=>v/kept);
  const raw=prepare(prob,false),packed=compress?prepare(prob,true):raw;
  const circuit=packed.gates.length<=raw.gates.length?packed:raw;
  const simulated=simulate(circuit);
  const error=.5*simulated.reduce((acc,q,i)=>acc+Math.abs(q-prob[i]),0);
  check(error<2e-12,'State preparation mismatch');
  return {cfg,source:source?validate(source):null,ops,kept,prob,raw:raw.gates.length,rawTwoQubitGates:raw.gates.filter(g=>g[0]==='cx').length,twoQubitGates:circuit.gates.filter(g=>g[0]==='cx').length,circuit,simulated,error};
}

// RY multiplexors in cyclic Gray order. For compression, only encode states
// with support. Intermediate zeros let us skip pairs of cancelling CNOTs.
function prepare(prob,compress){
  const map=prob.map((_,i)=>i).filter(i=>!compress||prob[i]>1e-30);
  const qubits=Math.max(1,Math.ceil(Math.log2(map.length)));
  const amps=Array.from({length:1<<qubits},(_,i)=>Math.sqrt(prob[map[i]]||0));
  const gates=[];
  for(let bit=qubits-1;bit>=0;bit--){
    const stride=1<<bit,m=1<<(qubits-bit-1),angles=[];
    for(let i=0;i<m;i++){
      const lo=2*stride*i,hi=lo+stride;
      angles.push(2*Math.atan2(Math.hypot(...amps.slice(hi,hi+stride)),Math.hypot(...amps.slice(lo,hi))));
    }
    // A spectator control string beyond the packed support has zero amplitude.
    // Its angle can cancel a Walsh coefficient without changing this state.
    // For power-of-two tail length the Gray/tail minor is a signed Hadamard.
    const tail=m-Math.ceil(map.length/(2*stride));
    if(compress&&tail>0&&(tail&(tail-1))===0){
      for(let j=m-tail;j<m;j++){
        const g=j^(j>>1);
        let value=0;
        for(let k=0;k<m-tail;k++)value+=bits(k&g)%2?-angles[k]:angles[k];
        for(let k=m-tail;k<m;k++)angles[k]+=(bits(k&g)%2?1:-1)*value/tail;
      }
    }
    let pending=0;
    function flush(){
      for(let j=0;j<qubits-bit-1;j++)if(pending&(1<<j))gates.push(['cx',bit+j+1,bit]);
      pending=0;
    }
    for(let j=0;j<m;j++){
      const g=j^(j>>1),next=(j+1)%m;
      const theta=angles.reduce((s,v,k)=>s+(bits(k&g)%2?-v:v),0)/m;
      if(Math.abs(theta)>(compress?1e-15:0)){
        flush();gates.push(['ry',bit,theta]);
      }
      pending^=g^(next^(next>>1));
      if(!compress)flush();
    }
    flush();
  }
  return {map,qubits,gates,...(prob.length===56?{}:{dimension:prob.length})};
}
function simulate({qubits,gates,map,dimension=56}){
  const vec=new Float64Array(1<<qubits);vec[0]=1;
  for(const [op,a,b] of gates){
    if(op==='cx'){
      for(let i=0;i<vec.length;i++)if(i&(1<<a)&&!(i&(1<<b))){
        const j=i|(1<<b),u=vec[i];vec[i]=vec[j];vec[j]=u;
      }
    }else{
      const c=Math.cos(b/2),s=Math.sin(b/2);
      for(let i=0;i<vec.length;i++)if(!(i&(1<<a))){
        const j=i|(1<<a),u=vec[i];vec[i]=u*c-vec[j]*s;vec[j]=u*s+vec[j]*c;
      }
    }
  }
  const prob=Array(dimension).fill(0);
  for(let j=0;j<vec.length;j++){
    if(j>=map.length){check(Math.abs(vec[j])<1e-12,'Invalid state');continue}
    prob[map[j]]=vec[j]*vec[j];
  }
  return prob;
}
function sample(plans,seed,shots,sourceSHA256){
  check(Number.isSafeInteger(seed)&&Number.isSafeInteger(shots)&&shots>0&&shots<=100000,'Invalid measurements');
  const measurements=plans.map(({simulated},point)=>{
    let state=(seed+1009*point)>>>0,res='';
    for(let j=0;j<shots;j++){
      state=(state+0x6d2b79f5)>>>0;
      let v=Math.imul(state^(state>>>15),1|state);
      v^=v+Math.imul(v^(v>>>7),61|v);
      let u=((v^(v>>>14))>>>0)/4294967296;
      let i=0;
      while(i<simulated.length-1&&u>=simulated[i])u-=simulated[i++];
      res+=ABC[i];
    }
    return res;
  });
  return {backend:'Aether Web · statevector',sourceSHA256,seed,shots,measurements,aer:'',qiskit:''};
}
function qasm(plan,point){
  const {qubits:n,map,gates}=plan.circuit;
  const lines=['OPENQASM 2.0;','include "qelib1.inc";',
    (point.space?'// Molecular sector. Sampling only. ':'// N2 '+point.r+' Angstrom. Sampling only, normalized Ag probabilities. ')+plan.cfg.ansatz,
    ...map.map((i,j)=>'// '+j.toString(2).padStart(n,'0')+' -> '+point.labels[i]),'qreg q['+n+'];','creg c['+n+'];'];
  for(const [op,a,b] of gates)lines.push(op==='ry'?'ry('+b.toFixed(18)+') q['+a+'];':'cx q['+a+'],q['+b+'];');
  return lines.concat('measure q -> c;','').join('\n');
}
globalThis.NitrogenCircuit=Object.freeze({compile,prepare,sample,qasm,simulate,parse,register,unregister,list,validate,statevector,template,fromQasm,inputQasm});
})();
