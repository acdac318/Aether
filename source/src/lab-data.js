// Property records use atomic energies (Ha), cm^-1, nm, ppm, e and Hz as printed.
;(()=>{
'use strict';
const R=.00831446261815324,Eh=2625.49963948;
const check=(cond,msg)=>{if(!cond)throw Error(msg)};
const rows=s=>s.trim().split(/\r?\n/).map(x=>x.trim()).filter(x=>x&&!x.startsWith('#'));
const nums=s=>s.trim().split(/[\s,;]+/).map(x=>Number(x.replace(/[dD]/,'e')));
function weights(energies,T=298.15,degen=[]){
  check(energies.length>0&&energies.length<=10000&&energies.every(Number.isFinite)&&T>0&&T<=10000,'Check energies (Ha) and temperature.');
  const low=Math.min(...energies),a=energies.map((e,i)=>(degen[i]??1)*Math.exp(-(e-low)*Eh/(R*T)));
  check(a.every(x=>Number.isFinite(x)&&x>=0)&&Math.max(...a)>0,'Invalid statistical weights.');
  const s=a.reduce((x,y)=>x+y,0);
  return a.map(v=>v/s);
}
function combine(text,T,width){
  // Identical energies do not imply identical conformers. Group by explicit ID.
  const groups=new Map();
  for(const row of rows(text)){
    const [id,E,x,y,g=1,...extra]=nums(row);
    check(!extra.length&&[id,E,x,y,g].every(Number.isFinite)&&Number.isSafeInteger(id)&&Number.isSafeInteger(g)&&g>0&&Math.abs(x)<1e6&&Math.abs(y)<1e12,'Rows: numeric conformer ID, energy in Ha, peak position, intensity, optional multiplicity.');
    if(!groups.has(id))groups.set(id,{id,E,g,lines:[]});
    const a=groups.get(id);
    check(a.E===E&&a.g===g,'Energy and statistical count must agree within a conformer.');
    a.lines.push([x,y]);
  }
  const conformers=[...groups.values()],p=weights(conformers.map(a=>a.E),T,conformers.map(a=>a.g));
  const lines=conformers.flatMap((a,i)=>a.lines.map(([x,y])=>[x,y*p[i]]));
  check(width>=.0001&&width<1e5&&lines.length<=20000,'Use 1–20000 peaks and positive FWHM.');
  const lo=Math.min(...lines.map(x=>x[0]))-3*width,hi=Math.max(...lines.map(x=>x[0]))+3*width;
  const n=Math.max(800,Math.ceil((hi-lo)*6/width));
  check(n<=50000,'Narrow the range or increase FWHM.');
  const dx=(hi-lo)/n,values=Array.from({length:n+1},(_,i)=>[lo+i*dx,0]),k=4*Math.log(2)/width**2;
  for(const [x,y] of lines){
    const first=Math.max(0,Math.floor((x-lo-4*width)/dx)),last=Math.min(n,Math.ceil((x-lo+4*width)/dx));
    for(let i=first;i<=last;i++)values[i][1]+=y*Math.sqrt(k/Math.PI)*Math.exp(-k*(values[i][0]-x)**2);
  }
  return {weights:conformers.map((a,i)=>[a.id,p[i]]),values,lines};
}
function entropy(freq,T=298.15,cutoff=100){
  check(freq.length>0&&freq.every(x=>Number.isFinite(x)&&x>0)&&T>0&&T<=10000&&cutoff>=0&&cutoff<=1000,'Supply positive real vibrational frequencies and T.');
  function s(f){const x=1.438776877*f/T;return 1000*R*(x/Math.expm1(x)-Math.log(-Math.expm1(-x)))}
  const sum=list=>list.reduce((a,b)=>a+b,0);
  const harmonic=sum(freq.map(s)),corrected=sum(freq.map(v=>s(Math.max(v,cutoff))));
  return {harmonic,corrected,deltaG:-T*(corrected-harmonic)/1000};
}
function rotor(text,T,I,sym){
  const data=rows(text).map(nums);
  check(T>0&&T<=10000&&I>0&&I<1e8&&Number.isSafeInteger(sym)&&sym>0&&data.length>=4&&data.every(r=>r.length===2&&r.every(Number.isFinite)),'Use at least four angle, kJ/mol samples, T, moment of inertia and symmetry number.');
  const d=360/data.length;
  check(data.every(([a],i)=>Math.abs(a-data[0][0]-i*d)<1e-4),'Use an equally spaced full turn without repeating the endpoint.');
  const low=Math.min(...data.map(a=>a[1])),E=data.map(a=>a[1]-low);
  const w=E.map(x=>Math.exp(-x/(R*T))),sum=w.reduce((x,y)=>x+y,0);
  const qFree=Math.sqrt(8*Math.PI**3*I*1.66053906892e-47*1.380649e-23*T)/(sym*6.62607015e-34);
  const q=qFree*sum/E.length,U=.5*R*T+E.reduce((s,x,i)=>s+x*w[i]/sum,0);
  return {q,U,S:1000*(R*Math.log(q)+U/T),F:-R*T*Math.log(q)};
}
function parse(text){
  check(typeof text==='string'&&text.length<67108864,'Read up to 64 MiB of text.');
  const raw=text.split(/\r?\n/),data={IR:[],Raman:[],UV:[],NMR:[],Hirshfeld:[],Mulliken:[],CHELPG:[],J:[],g:[]};
  let part='',gap=0,frequencies=[],heads=[],E,complete=false;
  const header=/^(?:IR SPECTRUM|RAMAN SPECTRUM|HIRSHFELD ANALYSIS|CHELPG CHARGES|MULLIKEN ATOMIC CHARGES(?: AND SPIN POPULATIONS)?|CHEMICAL SHIELDING SUMMARY \(ppm\)|ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS|SUMMARY OF ISOTROPIC COUPLING CONSTANTS J \(Hz\))$/i;
  for(const line of raw){
    let m;const s=line.trim();
    if(/(?:ORCA TERMINATED NORMALLY|Normal termination of Gaussian)/i.test(s))complete=true;
    if(/(?:error termination|aborting the run|SCF NOT CONVERGED)/i.test(s))complete=false;
    if((m=s.match(/^(?:FINAL SINGLE POINT ENERGY|SCF Done:\s+\S+\s+=)\s+([+\-\d.EeDd]+)/)))E=Number(m[1].replace(/D/i,'e'));
    if((m=s.match(/^Frequencies\s+--+\s+(.+)$/)))frequencies=nums(m[1]);
    if((m=s.match(/^(IR Inten|Raman Activ)\s+--+\s+(.+)$/))){
      nums(m[2]).forEach((v,i)=>{if(frequencies[i]>0)data[m[1]==='IR Inten'?'IR':'Raman'].push([frequencies[i],v])});
    }
    if((m=s.match(/^Excited State\s+\d+:.+?([\d.]+)\s+nm\s+f=([\d.]+)/)))data.UV.push([+m[1],+m[2]]);
    if((m=s.match(/^(\d+)\s+([A-Z][a-z]?)\s+Isotropic\s*=\s*([-\d.]+)/)))data.NMR.push([+m[1],m[2],+m[3]]);
    if((m=s.match(/^g\(tot\)\s+(.+?)\s+iso=\s*([\d.]+)/i)))data.g=[...nums(m[1]),+m[2]];
    if(header.test(s)){
      part=/^IR /i.test(s)?'IR':/^RAMAN/i.test(s)?'Raman':/^ABSORP/i.test(s)?'UV':/^CHEMICAL/i.test(s)?'NMR':/^SUMMARY/i.test(s)?'J':/^MULL/i.test(s)?'Mulliken':/^HIRS/i.test(s)?'Hirshfeld':'CHELPG';
      gap=0;heads=[];data[part]=[];continue;
    }
    if(part==='UV'&&data.UV.length&&(!s||!s.includes('->')))part='';
    if(!part||++gap>12)continue;
    if(part==='IR'||part==='Raman'){
      if(!(m=s.match(/^\d+:\s+(.+)/)))continue;
      const n=nums(m[1]);if(n[0]>0)data[part].push([n[0],n[part==='IR'?2:1]]);
    }else if(part==='UV'){
      if(!(m=s.match(/^\S+\s+->\s+\S+\s+(.+)/)))continue;
      const n=nums(m[1]);data.UV.push([n[2],n[3]]);
    }else if(part==='J'){
      if(/^(?:\d+\s+[A-Z][a-z]?\s*)+$/.test(s)){heads=[...s.matchAll(/(\d+)\s+[A-Z][a-z]?/g)].map(m=>1+ +m[1]);continue}
      if(!(m=s.match(/^(\d+)\s+[A-Z][a-z]?\s+(.+)/)))continue;
      const i=1+ +m[1];nums(m[2]).forEach((v,k)=>{if(heads[k]>i)data.J.push([i,heads[k],v])});
    }else{
      if(!(m=s.match(/^(\d+)\s+([A-Z][a-z]?)\s*:?\s+([-+]?\d+\.\d+)/)))continue;
      data[part].push([1+ +m[1],m[2],+m[3]]);
    }
    gap=0;
  }
  for(const a of Object.values(data))check(a.every(r=>Array.isArray(r)?r.every(x=>typeof x==='string'||Number.isFinite(x)):Number.isFinite(r)),'Unreadable property column.');
  return {data,E,complete};
}
function audit(m,r,expected='min'){
  const checks=[];
  function add(item,value,pass){checks.push({item,value,level:pass===undefined?'unknown':pass?'ok':'review'})}
  const n=Molecule.electrons(m),s=((m.multiplicity||1)-1)/2;
  add('Electron count / spin',n+' e⁻ · 2S + 1 = '+(2*s+1),n>0&&n>=2*s&&((n-2*s)%2===0));
  let nearest=Infinity;
  for(let i=0;i<m.atoms.length;i++)for(let j=0;j<i;j++)nearest=Math.min(nearest,Molecule.distance(m.atoms[i],m.atoms[j]));
  if(nearest<Infinity)add('Closest pair',nearest.toFixed(4)+' Å',nearest>=.4);
  if(r){
    add('Electronic energy',Number.isFinite(r.energy)?r.energy+' Ha':'unavailable',Number.isFinite(r.energy)?true:undefined);
    add('Convergence',String(r.converged??'not reported'),r.converged??undefined);
    const q=r.charges;
    if(q?.length){const sum=q.reduce((x,y)=>x+y,0);add('Σ q',sum.toFixed(5),q.length===m.atoms.length&&Math.abs(sum-(m.charge||0))<.001)}
    const ss=r.spinSquare??r.s2;
    add('⟨S²⟩',Number.isFinite(ss)?ss.toFixed(5)+' / '+(s*(s+1)).toFixed(3):'not reported',Number.isFinite(ss)?Math.abs(ss-s*(s+1))<.1:undefined);
    const f=r.frequencies?.length?r.frequencies:r.modes?.map(x=>x.frequency);
    const count=f?.filter(x=>x< -20).length;
    add('Imaginary modes < −20 cm⁻¹',count===undefined?'not reported':String(count),f?.length?count===(expected==='ts'?1:0):undefined);
    if(f?.some(x=>x<0&&x>=-20))add('Small negative modes','Check grid and optimization',false);
    if(r.stationary!==undefined)add('Stationarity',String(r.stationary),r.stationary);
    if(r.orbitals?.length&&r.orbitals.every(o=>Number.isFinite(o.occupation))){
      const e=r.orbitals.reduce((s,o)=>s+o.occupation,0);
      add('Σ occupations',e.toFixed(4),Math.abs(e-(n-(r.ecpElectrons||0)))<.001);
    }
    if(r.terminated!==undefined&&r.terminated!==null)add('Normal termination',String(r.terminated),r.terminated);
  }
  return checks;
}
globalThis.LabData=Object.freeze({weights,combine,entropy,rotor,parse,audit});
})();
