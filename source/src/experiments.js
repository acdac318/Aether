// Experimental signals, mass hypotheses and transparent peak matching. No remote data services.
;(()=>{
'use strict';
const check=(ok,m)=>{if(!ok)throw Error(m)},finite=Number.isFinite,maxPoints=524288;
const pairs=['COSY','NOESY','HSQC','HMBC'];
const units={NMR:'ppm',IR:'cm⁻¹',RAMAN:'cm⁻¹',UVVIS:'nm',FL:'nm',XRD:'° 2θ',MS:'m/z',XPS:'eV',XAS:'eV',EXAFS:'Å⁻¹',R:'Å'};
const widths={IR:20,RAMAN:15,UVVIS:10,FL:15,XRD:.2,MS:5,'1H':.2,'13C':2,COSY:.2,HSQC:.2,NOESY:.2,HMBC:.2};
const channel=s=>s.kind==='NMR'?(s.element==='C'?'13C':'1H'):s.kind;
const labelMap={'1H':'¹H NMR','13C':'¹³C NMR',RAMAN:'Raman',UVVIS:'UV-Vis',FL:'Fluorescence',XRD:'XRD'};
const n=(v,label='number')=>{
  check(typeof v==='number'||(typeof v==='string'&&/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?$/.test(v.trim())),'Invalid '+label+'.');
  const x=Number(String(v).replace(/[dD]/,'E'));check(finite(x)&&Math.abs(x)<1e100,'Invalid '+label+'.');return x;
};
const bounded=(v,lo,hi,label)=>{v=n(v,label);check(v>=lo&&v<=hi,'Out of range: '+label);return v};
function fft(real,imag,zero=1){
  check(real.length>=8&&real.length<=maxPoints&&(!imag||imag.length===real.length),'Use 8–524288 uniformly sampled points.');
  const N=2**Math.ceil(Math.log2(real.length*bounded(zero,1,4,'zero filling')));
  const a=new Float64Array(N),b=new Float64Array(N);
  a.set(real);if(imag)b.set(imag);
  for(let i=1,j=0;i<N;i++){
    let bit=N>>1;while(j&bit){j^=bit;bit>>=1}j^=bit;
    if(i<j){[a[i],a[j]]=[a[j],a[i]];[b[i],b[j]]=[b[j],b[i]]}
  }
  for(let len=2;len<=N;len*=2){
    const theta=-2*Math.PI/len,c=Math.cos(theta),s=Math.sin(theta);
    for(let i=0;i<N;i+=len){
      let x=1,y=0;
      for(let j=i;j<i+len/2;j++){
        const k=j+len/2,re=x*a[k]-y*b[k],im=x*b[k]+y*a[k];
        a[k]=a[j]-re;b[k]=b[j]-im;a[j]+=re;b[j]+=im;
        const tmp=x*c-y*s;y=x*s+y*c;x=tmp;
      }
    }
  }
  return {a,b,N};
}
function uniform(rows){
  check(rows.length>=8&&rows.length<=maxPoints,'Use 8–524288 uniformly sampled points.');
  const dx=(rows.at(-1)[0]-rows[0][0])/(rows.length-1);
  check(dx>0&&rows.every(([x],i)=>Math.abs(x-rows[0][0]-dx*i)<dx*.005),'Provide a uniformly increasing sample axis.');
  return dx;
}
function peaks(x,y,{threshold=.035,sticks=false,noise=0}={}){
  const fraction=bounded(threshold,0,1,'peak threshold');
  const max=y.reduce((a,b)=>Math.max(a,b),0);
  const limit=Math.max(fraction*max,noise);
  const out=[];
  for(let i=0;i<x.length;i++){
    if(y[i]<limit||y[i]<=0)continue;
    if(sticks){out.push({x:x[i],y:y[i],i});continue}
    if(i===0||i===x.length-1||y[i]<=y[i-1]||y[i]<y[i+1])continue;
    const left=y[i-1],right=y[i+1],den=left-2*y[i]+right;
    const delta=den?(left-right)/den/2:0;
    const pos=x[i]+(Math.abs(x[i-1]+x[i+1]-2*x[i])<Math.abs(x[i+1]-x[i])*.01?delta*(x[i+1]-x[i]):0);
    let l=i,r=i;
    while(l>0&&y[l-1]<y[l]&&y[l-1]>=0)l--;
    while(r+1<x.length&&y[r+1]<y[r]&&y[r+1]>=0)r++;
    let area=0;
    for(let j=l;j<r;j++)area+=.5*(y[j]+y[j+1])*(x[j+1]-x[j]);
    out.push({x:pos,y:y[i],i,area});
  }
  return out.sort((a,b)=>b.y-a.y).slice(0,256).sort((a,b)=>a.x-b.x);
}
function signal(kind,rows,opt={},details={}){
  check(Object.hasOwn(units,kind)&&rows.length>0&&rows.length<=(details.resolution?4:1)*maxPoints,'Choose a spectrum type and supply numeric data.');
  check(rows.every(r=>r.length>=2&&finite(r[0])&&finite(r[1])),'Non-finite sample.');
  const sticks=opt.sticks??(kind==='MS'||details.sticks||rows.length<=3);
  const sorted=rows.slice().sort((a,b)=>a[0]-b[0]);
  const x=sorted.map(r=>r[0]),y=sorted.map(r=>r[1]);
  check(sticks||x.every((v,i)=>!i||v>x[i-1]),'Duplicate x values. Separate scans or use a peak table.');
  if(kind==='MS'||kind==='IR')check(x[0]>0,'Use positive m/z and wavenumber.');
  if(['UVVIS','FL'].includes(kind))check(x[0]>0,'Use wavelengths in nm.');
  if(kind==='XRD')check(x[0]>=0&&x.at(-1)<=180,'Use 2θ in degrees from 0 to 180.');
  if(opt.baseline==='line'&&!sticks&&x.length>2){
    const left=y[0],step=(y.at(-1)-left)/(x.at(-1)-x[0]);
    for(let i=0;i<y.length;i++)y[i]-=left+step*(x[i]-x[0]);
  }
  const out={kind,unit:units[kind],name:opt.filename||kind,...details,x,y,sticks,threshold:opt.threshold??.035,peaks:peaks(x,y,{...opt,sticks})};
  if(kind==='NMR'){
    out.element=opt.element??(/(?:13c|¹³c)/i.test(opt.filename||'')?'C':'H');
    check(['H','C'].includes(out.element),'Set the NMR nucleus to H or C.');
  }
  if(kind==='XAS'&&!sticks&&x.length>4){
    let best=-Infinity;
    for(let i=1;i<x.length-1;i++){
      const slope=(y[i+1]-y[i-1])/(x[i+1]-x[i-1]);
      if(slope>best){best=slope;out.edge=x[i]}
    }
    if(best<=0)delete out.edge;
  }
  return out;
}
// t in seconds, I and Q in arbitrary units; positive complex rotation maps to higher ppm before optional reversal.
function fid(rows,opt={}){
  const dt=uniform(rows),freq=bounded(opt.mhz,.1,5000,'spectrometer MHz'),carrier=n(opt.carrier,'carrier ppm');
  const lb=bounded(opt.lb??0,0,1e5,'line broadening Hz'),phase=n(opt.phase??0)*Math.PI/180;
  const a=[],b=[];
  rows.forEach(([t,r,i])=>{
    const w=Math.exp(-Math.PI*lb*(t-rows[0][0]));
    a.push(n(r)*w);b.push(n(i)*w);
  });
  const f=fft(a,b,opt.zero??2),out=[];
  for(let k=-f.N/2;k<f.N/2;k++){
    const i=(k+f.N)%f.N,hz=k/(dt*f.N);
    const angle=phase+2*Math.PI*k*(opt.fractionalDelay||0)/f.N;
    const v=opt.absorption?f.a[i]*Math.cos(angle)-f.b[i]*Math.sin(angle):Math.hypot(f.a[i],f.b[i]);
    out.push([carrier+(opt.reverse?-1:1)*hz/freq,v]);
  }
  return signal('NMR',out,{...opt,sticks:false},{processing:opt.absorption?'FT · phased real':'FT · magnitude',mhz:freq,carrier,
    resolution:1/(dt*rows.length*freq)});
}
// Bruker acqus scalar fields per https://nmrglue.readthedocs.io/en/latest/reference/bruker.html
function bruker(acqus,buffer,opt={}){
  const scalars={};
  for(const m of acqus.matchAll(/^##\$([A-Za-z0-9_]+)=\s*([^\s]+)/gm))scalars[m[1]]=m[2];
  const val=k=>n(scalars[k],'acqus '+k);
  check((scalars.PARMODE===undefined||val('PARMODE')===0)&&[1,3].includes(val('AQ_mod')),'Only 1D complex Bruker QSIM/DMX data are supported.');
  const td=val('TD'),sf=val('SFO1'),bw=val('SW_h'),type=val('DTYPA'),endian=val('BYTORDA');
  const delay=val('GRPDLY'),trim=Math.floor(delay);
  const step=type===0?4:8;
  check((type===0||type===2)&&[0,1].includes(endian)&&Number.isInteger(td)&&td%2===0&&td<=2*maxPoints&&
    td*step<=buffer.byteLength&&bw>0&&sf>0&&delay>=0&&td/2>trim+7,'Unsupported or truncated Bruker FID, or unknown digital filter delay.');
  const view=new DataView(buffer);
  const read=i=>view[type===0?'getInt32':'getFloat64'](i*step,!endian);
  const rows=[];
  for(let j=trim;j<td/2;j++)rows.push([(j-trim)/bw,read(2*j),read(2*j+1)]);
  const result=fid(rows,{...opt,mhz:sf,carrier:opt.carrier??val('O1')/sf,fractionalDelay:delay-trim});
  result.processing+=' · Bruker, GRPDLY '+delay;
  return result;
}
// Positive-frequency transform on an OPD (cm) or k (Å^-1) grid.
function transform(rows,opt={}){
  const ex=opt.kind==='EXAFS',dx=uniform(rows),result=[];
  const power=ex?bounded(opt.power??2,0,3,'k weight'):0;
  const column=key=>{
    const data=rows.map(r=>n(r[key])*(ex?r[0]**power:1));
    const avg=ex?0:data.reduce((a,b)=>a+b,0)/data.length;
    const win=ex||opt.hann===true;
    const f=fft(data.map((y,i)=>(y-avg)*(win?.5-.5*Math.cos(2*Math.PI*i/(data.length-1)):1)),null,opt.zero??2);
    return f.a.slice(0,f.N/2+1).map((v,i)=>Math.hypot(v,f.b[i])*dx);
  };
  const y=column(1),bg=!ex&&rows[0].length===3?column(2):null;
  const floor=bg?bg.reduce((a,b)=>Math.max(a,b),0)*1e-7:0;
  for(let i=1;i<y.length;i++){
    const x=i/(2*(y.length-1)*dx)*(ex?Math.PI:1);
    if(bg&&(bg[i]<=floor||y[i]<=0))continue;
    result.push([x,bg?-Math.log10(y[i]/bg[i]):y[i]]);
  }
  return signal(ex?'R':'IR',result,{...opt,sticks:false},{
    processing:ex?'|FT| · k^'+power+' χ(k), Hann, uncorrected R':bg?'FT · absorbance from sample / background':'FT · single-beam magnitude, not absorbance',
    resolution:(ex?Math.PI:1)/(rows.length*dx)});
}
function kindFor(hint,requested){
  if(requested&&requested!=='auto')return requested;
  if(/raman/i.test(hint))return 'RAMAN';
  if(/fluorescen|\bphotoluminescen/i.test(hint))return 'FL';
  if(/uv[-_ ]?vis/i.test(hint))return 'UVVIS';
  if(/xrd|2θ|2[-_ ]?theta/i.test(hint))return 'XRD';
  for(const k of ['NOESY','COSY','HSQC','HMBC','EXAFS','XAS','XPS','FID'])if(hint.toUpperCase().includes(k))return k;
  if(/interferogram|\bopd\b/i.test(hint))return 'IFG';
  if(/ppm|nmr|chemical.?shift/i.test(hint))return 'NMR';
  if(/m\/?z|mass spectrum|mass spectrom|\.mgf|\.msp/i.test(hint))return 'MS';
  if(/infrared|cm\s*[-^⁻]/i.test(hint)||/(?:^|[._\s-])(?:ft[-_ ]?)?ir(?:\b|_)/i.test(hint))return 'IR';
  throw Error('Choose a signal type for unlabelled data.');
}
// IUPAC JCAMP-DX ASDF pseudo-digits, tables VI–VII. Includes differential checkpoints.
// https://iupac.org/wp-content/uploads/2021/08/JCAMP-DX_IR_1988.pdf
function asdf(line){
  const output=[];
  let i=0;
  while(i<line.length){
    const c=line[i];
    if(/[\s,;()]/.test(c)){i++;continue}
    const token=/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]\d+)?/.exec(line.slice(i));
    if(token){output.push({v:n(token[0])});i+=token[0].length;continue}
    const sq='@ABCDEFGHI',neg=' abcdefghi',dif='%JKLMNOPQR',dn=' jklmnopqr',dup=' STUVWXYZs';
    check(/[A-IZJ-Ra-isj-rS-Y@%]/.test(c),'Unsupported JCAMP encoding or missing value.');
    const family=[sq,neg,dif,dn,dup].find(x=>x.includes(c));
    check(family,'Unrecognized ASDF prefix.');
    i++;
    const tail=/^\d*(?:\.\d*)?/.exec(line.slice(i))[0];i+=tail.length;
    output.push({v:n(String(family.indexOf(c))+tail)*([neg,dn].includes(family)?-1:1),diff:family===dif||family===dn,dup:family===dup});
  }
  return output;
}
function jcamp(text,opt={}){
  const h={},data=[];
  let mode='',table='',reading=false;
  for(const raw of text.split(/\r?\n/)){
    const line=raw.split('$$')[0].trim();if(!line)continue;
    if(line.startsWith('##')){
      const k=line.indexOf('=');
      check(k>=2,'Malformed JCAMP header.');
      const key=line.slice(2,k).toUpperCase().replace(/[ ._-]/g,''),value=line.slice(k+1).trim();
      h[key]=value;reading=false;
      if(['XYDATA','XYPOINTS','PEAKTABLE'].includes(key)){
        check(!mode,'Separate multi-block JCAMP files first.');
        mode=key;table=value;reading=true;
      }
      continue;
    }
    if(reading)data.push(line);
  }
  check(mode&&data.length,'Use a single JCAMP XYDATA, XYPOINTS or PEAK TABLE.');
  const kind=kindFor([h.DATATYPE,h.XUNITS,opt.filename].join(' '),opt.kind);
  if(kind==='RAMAN')check(/^(?:1\/CM|CM[-^⁻]?-?[1¹]|WAVENUMBER)/i.test(h.XUNITS||''),'Use Raman shift in cm⁻¹.');
  if(kind==='UVVIS'||kind==='FL')check(/^nm$/i.test(h.XUNITS||''),'Use wavelengths in nm.');
  if(kind==='XRD')check(/degree|deg|°/i.test(h.XUNITS||''),'Use 2θ in degrees.');
  const fx=n(h.XFACTOR??1),fy=n(h.YFACTOR??1),rows=[];
  check(fx!==0&&fy!==0,'Invalid JCAMP scaling.');
  if(/X\+\+/i.test(table)){
    const points=n(h.NPOINTS),start=n(h.FIRSTX);
    const dx=n(h.DELTAX??((n(h.LASTX)-start)/(points-1)));
    check(Number.isInteger(points)&&points<=maxPoints&&points>=2&&dx!==0,'Invalid JCAMP regular grid.');
    let last;
    for(const line of data){
      const items=asdf(line),anchor=items.shift();
      check(anchor&&!anchor.diff&&!anchor.dup&&items.length>0,'Invalid XYDATA line.');
      const index=(anchor.v*fx-start)/dx,overlap=rows.length>0&&Math.abs(index-(rows.length-1))<.1;
      check(overlap||Math.abs(index-rows.length)<.55,'Inconsistent JCAMP line positions.');
      let prev;
      for(const [i,item] of items.entries()){
        const count=item.dup?item.v-1:1;
        if(!item.dup)prev=item;
        check(prev&&count>=0&&Number.isInteger(count)&&count<=maxPoints,'Invalid JCAMP repeat.');
        for(let k=0;k<count;k++){
          const value=prev.diff?last+prev.v:prev.v;
          check(finite(value)&&Math.abs(value)<1e100,'Invalid differential value.');
          if(i===0&&overlap){
            check(!prev.diff&&Math.abs(value-last)<1e-7,'JCAMP Y checkpoint mismatch.');continue;
          }
          check(rows.length<points,'Too many JCAMP data points.');
          rows.push([start+dx*rows.length,value*fy]);last=value;
        }
      }
    }
    check(rows.length===points,'Truncated or incompatible JCAMP data.');
  }else{
    for(const line of data){
      const items=asdf(line);
      check(items.length%2===0&&items.every(t=>!t.dup&&!t.diff),'Expected JCAMP XY pairs.');
      for(let i=0;i<items.length;i+=2)rows.push([fx*items[i].v,fy*items[i+1].v]);
    }
    if(h.NPOINTS)check(rows.length===n(h.NPOINTS),'JCAMP peak count mismatch.');
  }
  if(kind==='NMR'&&/^HZ$/i.test(h.XUNITS||'')){
    const freq=bounded(opt.mhz??h.OBSERVEFREQUENCY,.1,5000,'observe frequency MHz');
    for(const row of rows)row[0]=row[0]/freq+n(opt.offset??0);
  }else if(kind==='NMR')check(/^PPM$/i.test(h.XUNITS||''),'Use JCAMP ppm or Hz coordinates.');
  if(kind==='IR'){
    check(/^(?:1\/CM|CM[-^⁻]?-?[1¹]|WAVENUMBER)/i.test(h.XUNITS||''),'Use an IR wavenumber axis in cm⁻¹.');
    if(/TRANSMITTANCE|%T\b/i.test(h.YUNITS||'')){
      const scale=h.YUNITS.includes('%')?100:1;
      for(const row of rows){check(row[1]>0,'Transmittance must be positive.');row[1]=-Math.log10(row[1]/scale)}
    }
  }
  return signal(kind,rows,opt,{sticks:mode==='PEAKTABLE',processing:'JCAMP-DX · '+mode,name:h.TITLE||opt.filename||kind});
}
function parse(text,opt={}){
  check(typeof text==='string'&&text.length<=24*1024**2,'Use a text spectrum up to 24 MiB.');
  text=text.replace(/^\uFEFF/,'').trim();
  if(/^##[A-Za-z ._-]+\s*=/mi.test(text))return jcamp(text,opt);
  const ms=/BEGIN IONS|Num Peaks\s*:/i.test(text);
  check((text.match(/^BEGIN IONS/gmi)||[]).length<=1&&(text.match(/^Num Peaks\s*:/gmi)||[]).length<=1,
    'Export a single MGF/MSP spectrum.');
  const rows=[];let hint=opt.filename||'',mz;
  for(let s of text.split(/\r?\n/)){
    s=s.trim();if(!s||/^[#!$]/.test(s))continue;
    if(ms&&/^PEPMASS=/i.test(s)){mz=n(s.slice(8).split(/\s/)[0]);continue}
    if(ms&&(/^(?:BEGIN|END) IONS/i.test(s)||/^\w+\s*=/.test(s)||/^[^0-9+-][^:]*:/.test(s)))continue;
    if(!rows.length&&/^[A-Za-z"'αμ]/.test(s)&&!/^(?:NaN|Infinity)\b/i.test(s)){hint+=' '+s;continue}
    if(ms)s=s.replace(/\s+".*$/,'');
    const fields=s.split(/\s*[,;\t]\s*|\s+/);
    check((fields.length===2||fields.length===3)&&rows.length<maxPoints,'Use two numeric columns or a supported three-column signal.');
    rows.push(fields.map(v=>n(v)));
  }
  const kind=ms?'MS':kindFor(hint,opt.kind);
  if(kind==='NMR'&&!opt.element&&/(?:13c|¹³c)/i.test(hint))opt={...opt,element:'C'};
  check(rows.length&&rows.every(r=>r.length===rows[0].length),'Inconsistent data columns.');
  if(kind==='FID')return fid(rows,opt);
  if(kind==='IFG'||kind==='EXAFS')return transform(rows,{...opt,kind});
  if(pairs.includes(kind)){
    check(rows.length<=50000&&rows[0].length===3,'Use processed F2 ppm, F1 ppm, intensity triples (≤ 50000).');
    return {kind,name:opt.filename||kind,unit:'ppm',pairs:true,peaks:rows.map(([x,x2,y],i)=>({x,x2,y,i})),processing:'2D cross-peaks'};
  }
  check(rows[0].length===2,'Expected an axis and signal.');
  if(kind==='IR'&&(opt.percentT||/%T\b|%transmittance/i.test(hint))){
    rows.forEach(r=>{check(r[1]>0,'Positive %T required.');r[1]=-Math.log10(r[1]/100)});
  }
  return signal(kind,rows,opt,{processing:ms?'MS peak list':'XY',precursor:mz,sticks:ms||/peak.?list/i.test(hint)});
}

// Monoisotopic masses and representative natural abundances (NIST, not sample-specific enrichments).
// https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ascii=ascii&isotype=all
const isotope={
 H:[[1.00782503223,.999885],[2.01410177812,.000115]],C:[[12,.9893],[13.00335483507,.0107]],
 N:[[14.00307400443,.99636],[15.00010889888,.00364]],O:[[15.99491461957,.99757],[16.9991317565,.00038],[17.99915961286,.00205]],
 F:[[18.99840316273,1]],Si:[[27.97692653465,.92223],[28.9764946649,.04685],[29.973770136,.03092]],
 P:[[30.97376199842,1]],S:[[31.9720711744,.9499],[32.9714589098,.0075],[33.967867004,.0425],[35.96708071,.0001]],
 Cl:[[34.968852682,.7576],[36.965902602,.2424]],Br:[[78.9183376,.5069],[80.9162897,.4931]],I:[[126.9044719,1]]
};
const adducts=Object.freeze({H:1.00727646662,minusH:-1.00727646662,Na:22.989769282-.000548579909,M:-.000548579909});
function formulaCandidates(mz,{ppm=5,adduct='H',sulfur=false,halogens=false}={}){
  check(Object.hasOwn(adducts,adduct),'Select an ion form.');
  mz=bounded(mz,2,1200,'precursor m/z');ppm=bounded(ppm,.01,500,'mass tolerance ppm');
  const target=mz-adducts[adduct],list=[],mass=k=>isotope[k][0][0];
  const base=halogens?[{}, {Cl:1},{Cl:2},{Br:1},{Br:2},{Cl:1,Br:1}]:[{}];
  for(const extra of base)for(let S=0;S<=(sulfur?2:0);S++)for(let N=0;N<=10;N++)for(let O=0;O<=16;O++){
    const other=N*mass('N')+O*mass('O')+S*mass('S')+(extra.Cl||0)*mass('Cl')+(extra.Br||0)*mass('Br');
    for(let C=0;C<=60&&C*12+other<=target+.7;C++){
      const H=Math.round((target-12*C-other)/mass('H'));
      const dbe=1+C+(N-H-(extra.Cl||0)-(extra.Br||0))/2;
      if(H<0||dbe<0||!Number.isInteger(dbe)||(!C&&!N&&!O&&!S)||adduct==='minusH'&&H<1)continue;
      const predicted=12*C+other+H*mass('H')+adducts[adduct],error=(mz-predicted)/mz*1e6;
      if(Math.abs(error)>ppm)continue;
      const formula=Object.entries({C,H,...extra,N,O,S}).filter(([,v])=>v).map(([k,v])=>k+(v===1?'':v)).join('');
      list.push({formula,predicted,ppm:error,dbe});
    }
  }
  return list.sort((a,b)=>Math.abs(a.ppm)-Math.abs(b.ppm)).slice(0,50);
}
function isotopes(atoms,{adduct='H',orders=6}={}){
  check(Object.hasOwn(adducts,adduct)&&Number.isInteger(orders)&&orders>=1&&orders<=12,'Invalid ion or isotope order.');
  check(Array.isArray(atoms)&&atoms.length>0&&atoms.length<=1000,'Expected 1–1000 atoms.');
  let bins=[{p:1,m:0}],removed=false;
  for(const atom of atoms){
    const {el}=atom;
    check(Object.hasOwn(isotope,el)&&atom.mass===undefined,'Use a natural-abundance molecule with supported elements.');
    if(el==='H'&&adduct==='minusH'&&!removed){removed=true;continue}
    const next=[];
    bins.forEach(({p,m},i)=>{
      for(const [mass,abundance] of isotope[el]){
        const j=i+Math.round(mass-isotope[el][0][0]);
        if(j>orders)continue;
        const v=next[j]??={p:0,m:0};
        v.p+=p*abundance;v.m+=(m+mass*p)*abundance;
      }
    });
    bins=next;
  }
  check(adduct!=='minusH'||removed,'No H is available to remove.');
  const add=adducts[adduct]+(removed?isotope.H[0][0]:0);
  return bins.map(({p,m},i)=>({x:m/p+add,y:p,order:i,atoms:[]})).filter(p=>p.y>1e-10);
}
function structures(text){
  const parsed=Formula.parse({text});
  return parsed.candidates.map((_,isomer)=>Formula.build({text,isomer}));
}
function validateModel(m){
  check(m&&typeof m.name==='string'&&m.name.length<=160&&Array.isArray(m.atoms)&&m.atoms.length>0&&m.atoms.length<=1000&&
    m.atoms.every(a=>a&&Molecule.elements.includes(a.el)&&a.el&&[a.x,a.y,a.z].every(v=>finite(v)&&Math.abs(v)<1e6)),'Invalid candidate geometry.');
  if(m.energy!=null)check(finite(m.energy),'Invalid energy.');
  if(m.spectra!==undefined){
    check(m.spectra&&typeof m.spectra==='object'&&!Array.isArray(m.spectra),'Supply spectra by channel.');
    for(const [key,data] of Object.entries(m.spectra)){
      const kind=['1H','13C'].includes(key)?'NMR':key;
      check(key!=='NMR'&&(Object.hasOwn(units,kind)||pairs.includes(kind))&&data?.unit===(units[kind]||'ppm')&&typeof data.method==='string'&&data.method.trim()&&
        Array.isArray(data.peaks)&&data.peaks.length>0&&data.peaks.length<=5000&&data.peaks.every(p=>p&&finite(p.x)&&Math.abs(p.x)<1e8&&
        (pairs.includes(kind)?finite(p.x2)&&Math.abs(p.x2)<1e8:p.x2===undefined)&&(p.y==null||finite(p.y))&&
        (!['UVVIS','FL','MS'].includes(kind)||p.x>0)&&(kind!=='XRD'||p.x>=0&&p.x<=180)),
        'Invalid peak list or axis unit for '+key+'. Use 1H and 13C as separate keys.');
    }
  }
  if(m.links!==undefined)Builder.validate(m.atoms,m.links);
  if(m.modes)check(Array.isArray(m.modes)&&m.modes.length<=3*m.atoms.length&&m.modes.every(v=>
    finite(v.frequency)&&(v.intensity==null||finite(v.intensity)&&v.intensity>=0)&&
    (!v.displacements||Array.isArray(v.displacements)&&v.displacements.length===3*m.atoms.length&&v.displacements.every(finite))),
    'Invalid normal modes, intensities or displacement vectors.');
  if(m.shieldings)check(Array.isArray(m.shieldings)&&m.shieldings.length<=m.atoms.length&&
    new Set(m.shieldings.map(v=>v.atom)).size===m.shieldings.length&&m.shieldings.every(v=>Number.isInteger(v.atom)&&
      m.atoms[v.atom-1]?.el===v.el&&finite(v.sigma)),'Check 1-based shielding assignments and elements.');
  return m;
}
function shifts(model,el,opt){
  const ref=opt.references?.[el]??opt.reference;
  check(finite(ref),'Set a reference shielding for '+el+' (ppm).');
  const list=(model.shieldings||[]).filter(v=>v.el===el).map(v=>({x:ref-v.sigma,y:1,atoms:[v.atom]}));
  check(list.length,'Missing calculated shielding for '+el+'.');
  return list.sort((a,b)=>a.x-b.x);
}
function crossPeaks(model,kind,opt){
  const first=shifts(model,'H',opt),second=['COSY','NOESY'].includes(kind)?first:shifts(model,opt.partner||'C',opt);
  const links=model.links||Molecule.bonds(model.atoms),adj=model.atoms.map(()=>[]);
  for(const [a,b] of links){adj[a].push(b);adj[b].push(a)}
  const result=[];
  for(const a of first){
    const i=a.atoms[0]-1,d=adj.map(()=>Infinity),q=[i];d[i]=0;
    for(const j of q)if(d[j]<3)for(const k of adj[j])if(d[k]===Infinity){d[k]=d[j]+1;q.push(k)}
    for(const b of second){
      const k=b.atoms[0]-1;if(k===i)continue;
      const distance=Molecule.distance(model.atoms[i],model.atoms[k]);
      if(kind==='NOESY'?distance<=(opt.radius??5):kind==='HSQC'?d[k]===1:[2,3].includes(d[k])){
        result.push({x:a.x,x2:b.x,atoms:[i+1,k+1],bonds:d[k],distance});
        check(result.length<=5000,'Limit the number of nuclei in the 2D assignment.');
      }
    }
  }
  return result;
}
function theory(model,kind,opt={}){
  validateModel(model);
  let predicted=[],method='',warning='';
  const saved=model.spectra?.[channel({kind,element:opt.element})];
  if(saved){
    predicted=saved.peaks.map(({x,x2,y})=>({x,x2,y,atoms:[]}));
    method=saved.method;warning=saved.warning||'Candidate reference. Verify sample conditions, assignment and units.';
  }else if(kind==='MS'){
    check((model.charge??0)===0,'Enter a neutral structure for the selected ion convention.');
    predicted=isotopes(model.atoms,opt);method='Nominal isotope centroids';
    warning='Natural abundances, singly charged ion. No fragmentation model or isomer discrimination.';
  }else if(kind==='IR'){
    const scale=bounded(opt.scale??1,.4,1.6,'IR scale factor');
    method=(model.irMethod||model.method||'Imported')+' · harmonic × '+scale;
    const modes=model.modes||[];
    predicted=modes.map((mode,i)=>({x:mode.frequency*scale,y:mode.intensity,mode:i,atoms:[]}))
      .filter(p=>p.x>0&&p.y!==0);
    const messages=[];
    if(modes.some(m=>m.frequency<=0))messages.push('Nonpositive modes excluded. Check stationarity.');
    if(model.stationary===false)messages.push('Geometry is not stationary.');
    if(modes.some(m=>m.intensity==null))messages.push('No calculated intensity for some modes. Positions only.');
    warning=messages.join(' ');
  }else if(kind==='NMR'){
    const isolated=shifts(model,opt.element||'H',opt);
    const merge=bounded(opt.merge??.01,0,20,'NMR merge width');
    for(const item of isolated){
      const prev=predicted.at(-1);
      if(prev&&item.x-prev.x<=merge){prev.x=(prev.x*prev.y+item.x)/(prev.y+1);prev.y++;prev.atoms.push(...item.atoms)}
      else predicted.push(item);
    }
    method=(model.nmrMethod||model.method||'Imported')+' · δ ≈ σref − σ';
    warning='Stick heights count sites. No J splitting, relaxation or conformer averaging.';
  }else if(pairs.includes(kind)){
    predicted=crossPeaks(model,kind,opt);method=kind+' · structural hypotheses';
    warning=(model.links?'':'Connectivity inferred from distances. ')+'Geometry filters only. No coupling, transfer or cross-relaxation intensities.';
  }
  check(predicted.length,'No usable '+kind+' predictions for this structure.');
  return {kind,name:model.name,unit:units[kind]||'ppm',peaks:predicted.sort((a,b)=>a.x-b.x),method,warning,pairs:pairs.includes(kind)};
}
function strongest(input,cap){
  return input.length>cap?[...input].sort((a,b)=>Math.abs(b.y??1)-Math.abs(a.y??1)).slice(0,cap).sort((a,b)=>a.x-b.x):[...input].sort((a,b)=>a.x-b.x);
}
// 1D order-preserving one-to-one alignment, no tuning against unknown targets.
// Equal contribution per peak keeps position scores independent of unreported intensities.
function match(obs,ref,opt={}){
  check(obs.kind===ref.kind&&obs.peaks.length&&ref.peaks.length,'Match nonempty signals of the same kind.');
  const sigma=bounded(opt.sigma??widths[channel(obs)]??.25,1e-9,1e6,'combined uncertainty');
  const sigma2=bounded(opt.sigma2??(['HSQC','HMBC'].includes(obs.kind)?2:sigma),1e-9,1e6,'F1 uncertainty');
  const shift=n(opt.shift??0);
  let subset=ref.peaks;
  if(obs.kind==='MS'&&subset.some(p=>p.order===0)){
    const cutoff=(obs.threshold??0)*subset.reduce((a,p)=>Math.max(a,p.y),0);
    subset=subset.filter(p=>p.y>=cutoff);
  }
  const a=strongest(obs.peaks,256),b=strongest(subset,obs.pairs?5000:512);
  const err=(p,q)=>obs.kind==='MS'?((p.x-q.x)/q.x*1e6)-shift:p.x-q.x-shift;
  const z=(p,q)=>Math.hypot(err(p,q)/sigma,obs.pairs?(p.x2-q.x2)/sigma2:0);
  function compare(scale,details){
    const assignments=[];
    const weight=d=>d<=3*scale?Math.exp(-.5*(d/scale)**2):0;
    if(obs.pairs){
      const edges=[];
      for(const p of a)for(const q of b){
        const r=z(p,q);
        if(r<=3*scale)edges.push({p,q,r});
        check(edges.length<=150000,'Too many ambiguous cross-peaks. Narrow the tolerance.');
      }
      edges.sort((x,y)=>x.r-y.r);
      const seen=new Set();
      for(const {p,q,r} of edges)if(!seen.has(p)&&!seen.has(q)){assignments.push({p,q,z:r});seen.add(p);seen.add(q)}
    }else{
      const w=b.length+1,scores=new Float64Array((a.length+1)*w),dir=new Uint8Array(scores.length);
      for(let i=1;i<=a.length;i++)for(let j=1;j<=b.length;j++){
        const k=i*w+j,up=scores[k-w],left=scores[k-1],d=z(a[i-1],b[j-1]),hit=weight(d);
        const pair=scores[k-w-1]+hit;
        if(hit&&pair>=up&&pair>=left){scores[k]=pair;dir[k]=3}
        else if(up>left){scores[k]=up;dir[k]=1}else{scores[k]=left;dir[k]=2}
      }
      for(let i=a.length,j=b.length;i&&j;){
        const d=dir[i*w+j];
        if(d===3){const p=a[--i],q=b[--j];assignments.push({p,q,z:z(p,q)})}
        else if(d===1)i--;else j--;
      }
      assignments.reverse();
    }
    if(details)for(const row of assignments){
      row.error=err(row.p,row.q);
      row.alternatives=b.filter(other=>other!==row.q&&z(row.p,other)<=2);
    }
    const score=100*assignments.reduce((sum,r)=>sum+weight(r.z),0)*(obs.pairs?1/a.length:2/(a.length+b.length));
    return {score,assignments};
  }
  const {score,assignments}=compare(1,true);
  const sensitivity=[compare(.75,false).score,compare(1.25,false).score];
  const rmse=assignments.length?Math.sqrt(assignments.reduce((s,r)=>s+r.error*r.error,0)/assignments.length):null;
  let cosine=null;
  if(assignments.length>1&&assignments.every(r=>r.q.y!=null)){
    let aa=0,bb=0,ab=0;
    for(const {p,q} of assignments){aa+=p.y*p.y;bb+=q.y*q.y;ab+=p.y*q.y}
    if(aa*bb>0)cosine=ab/Math.sqrt(aa*bb);
  }
  return {score,sensitivity,assignments,rmse,cosine,observed:a.length,predicted:b.length,
    ambiguous:assignments.filter(x=>x.alternatives.length).length,sigma,sigma2,shift};
}
// Evidence is grouped by observable, not by the number of repeated acquisitions.
// Exclude a scan for every candidate if any prediction is missing. A missing
// prediction must neither erase a bad score nor be mistaken for a contradiction.
function fuse(signals,models,options={}){
  check(Array.isArray(signals)&&signals.length>=1&&signals.length<=12,'Use 1–12 measured spectra.');
  check(Array.isArray(models)&&models.length>=1&&models.length<=24,'Use 1–24 candidate structures.');
  models.forEach(validateModel);
  const scans=signals.map((s,i)=>{
    check(s?.peaks?.length<=50000&&Array.isArray(s.peaks)&&s.peaks.every(p=>finite(p.x)&&(!s.pairs||finite(p.x2)))&&
      !!s.pairs===pairs.includes(s.kind)&&(s.pairs||Object.hasOwn(units,s.kind))&&s.unit===(units[s.kind]||'ppm'),'Invalid observed signal or unit.');
    const key=channel(s),opt={...options.shared,...options.channels?.[key],...options.scans?.[i],element:s.element||'H'};
    const weight=bounded(opt.weight??1,0,100,'measurement weight');
    return {name:s.name||key,key,i,weight,opt};
  });
  const rows=models.map((model,index)=>({index,name:model.name,scans:scans.map(({opt,i,key})=>{
    const obs=signals[i];
    try{
      const ref=theory(model,obs.kind,opt),fit=match(obs,ref,opt);
      const assigned=new Map(fit.assignments.map(hit=>[hit.p,hit]));
      const predictions=new Set(fit.assignments.map(hit=>hit.q));
      const conflicts=[];
      for(const p of strongest(obs.peaks,256)){
        const a=assigned.get(p);
        if(!a||a.z>2)conflicts.push({reason:a?'beyond-2sigma':'unassigned',x:p.x,x2:p.x2,y:p.y,z:a?.z});
      }
      const unobserved=obs.pairs?[]:strongest(ref.peaks.filter(p=>p.order==null||p.y>=(obs.threshold??0)*ref.peaks.reduce((a,v)=>Math.max(a,v.y),0)),512)
        .filter(p=>!predictions.has(p)).map(p=>p.x);
      return {i,key,score:fit.score,sensitivity:fit.sensitivity,observed:fit.observed,predicted:fit.predicted,
        omittedObserved:obs.peaks.length-fit.observed,matched:assigned.size,ambiguous:fit.ambiguous,conflicts,unobserved,
        sigma:fit.sigma,sigma2:fit.sigma2,shift:fit.shift,method:ref.method,warning:ref.warning,
        hits:fit.assignments.map(({p,q,z,error})=>({x:p.x,x2:p.x2,expected:q.x,expected2:q.x2,error,z,atoms:q.atoms,mode:q.mode}))};
    }catch(e){return {i,key,score:null,missing:e.message}}
  })}));
  const groups=new Map(),missing=[];
  for(const s of scans){
    s.included=s.weight>0&&rows.every(r=>r.scans[s.i].score!==null);
    if(!s.included){
      if(s.weight>0)for(const r of rows)if(r.scans[s.i].missing)missing.push({index:r.index,name:r.name,i:s.i,key:s.key,reason:r.scans[s.i].missing});
      continue;
    }
    if(!groups.has(s.key))groups.set(s.key,[]);
    groups.get(s.key).push(s);
  }
  const channels=[...groups.keys()],included=scans.filter(s=>s.included);
  const mean=(r,field=null,omit='')=>{
    let sum=0,total=0;
    for(const s of included)if(s.key!==omit){
      const w=s.weight/groups.get(s.key).length,fit=r.scans[s.i];
      sum+=w*(field===null?fit.score:fit.sensitivity[field]);total+=w;
    }
    return total?Math.round(sum/total*1e12)/1e12:null;
  };
  for(const r of rows){
    r.score=mean(r);r.sensitivity=[mean(r,0),mean(r,1)];
    r.coverage=r.scans.filter(s=>s.score!=null&&scans[s.i].weight>0).length;
    r.omit=Object.fromEntries(channels.map(key=>[key,mean(r,null,key)]));
    r.conflicts=r.scans.filter(s=>scans[s.i].included).flatMap(s=>s.conflicts.map(p=>({...p,i:s.i,key:s.key})));
  }
  rows.sort((a,b)=>b.score-a.score||a.index-b.index);
  const first=rows[0],rivals=rows.slice(1);
  const gap=rivals.length&&included.length?first.score-rivals[0].score:null;
  const worstGap=gap==null?null:first.sensitivity[0]-Math.max(...rivals.map(r=>r.sensitivity[1]));
  const reversals=channels.filter(k=>rivals.some(r=>r.omit[k]>first.omit[k]+1e-7));
  const status=!included.length?'insufficient':!rivals.length?'single-candidate':missing.length?'incomplete':
    first.score<60?'poor-fit':gap<=5?'indistinguishable':worstGap<=5||reversals.length?'sensitive':'separated';
  const next=[];
  if(rivals.length){
    // Prospective comparisons use only independent reference/prediction lists.
    // No synthetic spectra are generated for a candidate with missing evidence.
    for(const key of Object.keys(widths)){
      if(scans.some(s=>s.key===key&&s.weight>0))continue;
      const kind=['1H','13C'].includes(key)?'NMR':key;
      const opt={...options.shared,...options.channels?.[key],element:key==='13C'?'C':'H',shift:0};
      try{
        const pair=rows.slice(0,2).map(r=>theory(models[r.index],kind,opt));
        for(const p of pair)p.element=opt.element;
        const scores=pair.map((p,i)=>match(p,pair[1-i],opt));
        const contrast=100-Math.max(...scores.map(s=>s.sensitivity[1]));
        if(contrast>5)next.push({key,contrast,indices:rows.slice(0,2).map(r=>r.index),unit:pair[0].unit,
          positions:pair.map((p,i)=>p.peaks.filter(x=>!scores[i].assignments.some(a=>a.p===x&&a.z<=1.25)).slice(0,6).map(({x,x2})=>({x,x2})))});
      }catch{/* Both candidates need a valid compatible prediction. */}
    }
  }
  next.sort((a,b)=>b.contrast-a.contrast);
  // If no spectra are available to compare prospectively, report graph
  // environments only. Color refinement cannot predict resolved NMR shifts.
  if(!next.length&&rivals.length){
    const environments=(m,element)=>{
      if(!m.links?.length||m.atoms.length>256)return null;
      const adj=m.atoms.map(()=>[]);
      for(const [i,j,order] of m.links){adj[i].push([j,order]);adj[j].push([i,order])}
      let colors=m.atoms.map(a=>a.el);
      for(let k=0;k<m.atoms.length;k++){
        const labels=colors.map((c,i)=>JSON.stringify([c,adj[i].map(([j,o])=>o+'/'+colors[j]).sort()]));
        const distinct=new Map([...new Set(labels)].map((name,i)=>[name,i]));
        const done=distinct.size===new Set(colors).size;
        colors=labels.map(l=>distinct.get(l));
        if(done)break;
      }
      return new Set(colors.filter((c,i)=>m.atoms[i].el===element)).size;
    };
    for(const key of ['13C','1H']){
      if(scans.some(s=>s.key===key&&s.weight>0))continue;
      const indices=rows.slice(0,2).map(r=>r.index);
      const counts=indices.map(i=>environments(models[i],key==='13C'?'C':'H'));
      if(counts.every(x=>x>0)&&counts[0]!==counts[1]){
        next.push({key,indices,counts,contrast:null,reason:'Distinct connectivity environments '+counts.join(' vs ')+'. Heuristic only. Check equivalence, dynamics and peak overlap.'});
        break;
      }
    }
  }
  return {format:'aether.fusion.v1',status,scans,channels,rows,missing,gap,worstGap,reversals,next,
    limitations:'Unitless position scores on common evidence only. Replicates share one channel weight. Range varies all σ by ±25%. A 5-point margin and 60-point minimum are screening heuristics, not calibrated uncertainty or proof of identity. Next tests compare only the leading pair.'};
}

// Convert supported Aether outputs to comparable peak references. Never infer
// diffraction from isolated molecules or fluorescence from absorption maxima.
function peakSource(data,kind){
  let peaks=[],warning='',method=data.method||data.format;
  if(kind==='UVVIS'){
    const states=data.states||[];
    peaks=states.filter(s=>s.oscillatorStrength>0).map(s=>({x:s.wavelengthNm??1239.841984332/(s.excitationEV??s.energyEV),y:s.oscillatorStrength}));
    warning='Vertical transitions only. Check state coverage, basis, medium and broadening.';
  }else if(kind==='FL'&&data.converged===true&&data.verticalEmissionEV>0){
    peaks=[{x:1239.841984332/data.verticalEmissionEV,y:1}];
    warning='One vertical emission estimate at a relaxed root. No vibronic envelope or yield.';
  }else if(kind==='RAMAN'){
    peaks=(data.lines||[]).filter(m=>m.frequency>0&&m.relative>0).map(m=>({x:m.frequency,y:m.relative}));
    warning='Calculated Raman lines. Check laser wavelength and stationarity.';
  }
  check(peaks.length&&peaks.every(p=>finite(p.x)&&p.x>0&&finite(p.y)),'No usable '+kind+' lines.');
  return {peaks,method:String(method||'Imported'),warning,unit:units[kind]};
}

// This function is also serialized into a worker with the bundled chemistry code.
function localPrediction(m,task){
  if((m.multiplicity??1)!==1)throw Error('Use a closed-shell singlet for the Web screen.');
  const spec={atoms:m.atoms,links:m.links,charge:m.charge??0,multiplicity:1,method:'rhf',basisSet:'sto-3g'};
  if(task==='UVVIS')return Excited.run({...spec,task:'vertical',spin:'singlet',roots:6});
  if(task==='IR'){
    if(m.atoms.length>12)throw Error('Web IR allows at most 12 atoms.');
    const r=Dynamics.run({...spec,task:'optfreq'});
    if(!r.converged||!r.modes?.length)throw Error('IR optimization did not converge.');
    return {atoms:r.atoms,modes:r.modes,energyHa:r.energy,stationary:r.stationary,warnings:r.warnings,method:'RHF / STO-3G'};
  }
  if(task!=='geometry')throw Error('Import '+task+' predictions or enable the corresponding Desktop calculation.');
  if(Ensemble.rotors(m.atoms,m.links).length){
    const r=Ensemble.run({...spec,task:'conformers',samples:6,seed:41,relax:false});
    return {atoms:r.frames[0].atoms,energyHa:r.frames[0].energy,method:'RHF / STO-3G',search:{samples:6,seed:41,
      failed:r.failed,duplicates:r.duplicates,energiesHa:r.frames.map(p=>p.energy),angles:r.frames.map(p=>p.angles)}};
  }
  const r=Chem.run(spec);
  if(!r.converged)throw Error('Unconverged RHF.');
  return {atoms:m.atoms,energyHa:r.energy,method:'RHF / STO-3G',search:{samples:1,reason:'No eligible non-ring rotor'}};
}
async function screen({signals,models=[],formula,mz,options={},predict=localPrediction,progress=()=>{},cancelled=()=>false}){
  check(Array.isArray(signals)&&signals.length&&signals.length<=12,'Choose measured spectra.');
  models=models.slice();
  if(!models.length&&formula)models=structures(formula);
  if(!models.length&&mz){
    const hits=formulaCandidates(mz,options.shared);
    for(const hit of hits){
      try{
        const items=structures(hit.formula);
        if(items.every(m=>m.formula===hit.formula))models.push(...items);
      }catch{/* No templates for this formula. */}
      check(models.length<=8,'Too many structures. Narrow the formula or provide reviewed candidates.');
    }
  }
  check(models.length&&models.length<=8,'Supply 1–8 candidates or a supported formula.');
  const needs=new Set(signals.filter((s,i)=>options.scans?.[i]?.weight!==0).map(s=>s.kind));
  const results=[],failures=[];
  for(const [i,input] of models.entries()){
    validateModel(input);
    const m=structuredClone(input);
    // Keep previously calculated data and explicit reference peaks. Torsion
    // screening applies to fresh candidates only, before computing properties.
    const geometryKnown=m.modes?.length||m.shieldings?.length||m.search||m.spectra?.UVVIS||m.spectra?.FL;
    const tasks=[];
    if(!geometryKnown)tasks.push('geometry');
    if(!geometryKnown&&needs.has('IR')&&!m.spectra?.IR)tasks.push('IR');
    if(!m.shieldings?.length&&[...needs].some(k=>k==='NMR'||pairs.includes(k)))tasks.push('NMR');
    if(needs.has('UVVIS')&&!m.spectra?.UVVIS)tasks.push('UVVIS');
    if(needs.has('FL')&&!m.spectra?.FL)tasks.push('FL');
    for(const task of tasks){
      if(cancelled())throw Error('Screening stopped.');
      progress({i,task,name:m.name,count:models.length});
      try{
        const r=await predict(structuredClone(m),task);
        check(r?.atoms?.length===m.atoms.length&&r.atoms.every((a,j)=>a.el===m.atoms[j].el),'Changed atom order.');
        if(task!=='geometry'&&task!=='IR')check(r.atoms.every((a,j)=>Molecule.distance(a,m.atoms[j])<1e-5),'Changed molecular geometry.');
        if(task==='UVVIS'||task==='FL'){
          m.spectra={...m.spectra,[task]:peakSource(r,task)};
        }else if(task==='NMR'){
          check(r.shieldings?.length,'No shielding results.');
          Object.assign(m,validateModel({...m,shieldings:r.shieldings,nmrMethod:r.method}));
        }else{
          if(task==='IR')check(r.modes?.length&&r.converged!==false,'No converged IR output.');
          Object.assign(m,validateModel({...m,...r}));
          if(task==='IR')m.irMethod=r.method;
        }
        validateModel(m);
      }catch(e){failures.push({index:i,name:m.name,task,reason:e.message})}
    }
    results.push(m);
  }
  check(!cancelled(),'Screening stopped.');
  return {models:results,failures,analysis:fuse(signals,results,options)};
}

function rank(obs,refs,opt={}){
  return refs.map(ref=>({name:ref.name,...match(obs,ref,opt)})).sort((a,b)=>b.score-a.score);
}
// Relative non-negative profile contributions on explicitly supplied comparable reference peak lists.
function mixture(obs,refs,opt={}){
  check(!obs.pairs&&obs.peaks.length>0&&refs.length>=2&&refs.length<=12&&refs.every(r=>r.kind===obs.kind&&r.peaks.length&&
    r.peaks.every(p=>finite(p.y)&&p.y>=0)),'Provide 2–12 non-negative peak lists of the same kind.');
  const sigma=bounded(opt.sigma??1,1e-9,1e6,'peak width');
  const group=[obs,...refs].map(r=>strongest(r.peaks,128));
  const axis=Array.from(new Set(group.flat().map(p=>p.x)));
  const profiles=group.map(ps=>{
    const profile=axis.map(x=>ps.reduce((s,p)=>s+p.y*Math.exp(-.5*((p.x-x)/(obs.kind==='MS'?sigma*p.x/1e6:sigma))**2),0));
    const max=Math.max(...profile);check(max>0,'Empty mixture profile.');return profile.map(v=>v/max);
  });
  const y=profiles.shift(),left=y.slice(),coeff=refs.map(()=>0);
  const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
  for(let iteration=0;iteration<500;iteration++){
    let change=0;
    profiles.forEach((a,j)=>{
      const delta=Math.max(-coeff[j],dot(a,left)/dot(a,a));
      coeff[j]+=delta;change=Math.max(change,Math.abs(delta));
      for(let i=0;i<a.length;i++)left[i]-=delta*a[i];
    });
    if(change<1e-9)break;
  }
  const sum=coeff.reduce((a,b)=>a+b,0);
  check(sum>0,'No reference overlap.');
  let similarity=0;
  for(let j=1;j<profiles.length;j++)for(let k=0;k<j;k++){
    const a=profiles[j],b=profiles[k];similarity=Math.max(similarity,dot(a,b)/Math.sqrt(dot(a,a)*dot(b,b)));
  }
  return {weights:coeff.map(x=>x/sum),relativeResidual:Math.sqrt(dot(left,left)/dot(y,y)),similarity};
}

// TopSpin processed real spectra split into XDIM tiles, direct axis fastest. Intensities are relative.
function pdata(buffer,procs,proc2s,opt={}){
  const read=text=>Object.fromEntries([...text.matchAll(/^##\$([A-Za-z0-9_]+)=\s*([^\s]+)/gm)].map(m=>[m[1],m[2]]));
  const p=read(procs);
  const axis=fields=>{
    const length=n(fields.SI),block=n(fields.XDIM||fields.SI)||length;
    check(Number.isInteger(length)&&length>=2&&length<=maxPoints&&Number.isInteger(block)&&block>0&&length%block===0,
      'Expected complete SI × XDIM blocks.');
    const first=n(fields.OFFSET),delta=n(fields.SW_p)/n(fields.SF)/length;
    check(finite(delta)&&delta>0,'Invalid TopSpin spectral width.');
    return {length,block,ppm:i=>first-i*delta};
  };
  const X=axis(p),Y=proc2s?axis(read(proc2s)):{length:1,block:1};
  const bytes=n(p.DTYPP)===2?8:4,little=n(p.BYTORDP)===0;
  check(['0','2'].includes(p.DTYPP)&&['0','1'].includes(p.BYTORDP)&&X.length*Y.length<=8000000&&
        buffer.byteLength>=X.length*Y.length*bytes,'Truncated or unsupported TopSpin data.');
  const view=new DataView(buffer);
  const value=(x,y)=>{
    const start=(Math.floor(y/Y.block)*X.length+Math.floor(x/X.block)*X.block)*Y.block;
    const i=start+(y%Y.block)*X.block+x%X.block;
    const v=bytes===4?view.getInt32(bytes*i,little):view.getFloat64(bytes*i,little);
    check(finite(v),'Invalid TopSpin value.');return v;
  };
  if(!proc2s)return signal('NMR',Array.from({length:X.length},(_,x)=>[X.ppm(x),value(x,0)]),opt,{processing:'Bruker 1r'});
  check(pairs.includes(opt.kind),'Choose COSY, NOESY, HSQC or HMBC for a processed 2rr plane.');
  let maximum=0;
  for(let y=0;y<Y.length;y++)for(let x=0;x<X.length;x++)maximum=Math.max(maximum,Math.abs(value(x,y)));
  const limit=bounded(opt.threshold??.035,0,1,'threshold')*maximum,list=[];
  for(let y=1;y<Y.length-1;y++)for(let x=1;x<X.length-1;x++){
    const v=value(x,y);if(!v||Math.abs(v)<limit)continue;
    let high=true;
    for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++)if((j||i)&&Math.abs(value(x+i,y+j))>=Math.abs(v))high=false;
    if(high)list.push({x:X.ppm(x),x2:Y.ppm(y),y:v,i:list.length});
    check(list.length<=50000,'Raise the cross-peak threshold.');
  }
  check(list.length,'No resolved cross-peaks. Check axes and threshold.');
  return {name:opt.filename||'2rr',kind:opt.kind,unit:'ppm',processing:'Bruker 2rr · local extrema',pairs:true,peaks:list};
}
// HUPO-PSI mzML 1.1, little-endian float arrays. Reject ambiguous or unsupported CV descriptors.
async function mzml(text,opt={}){
  check(text.length<=24*1024**2&&!/<!DOCTYPE|<!ENTITY/i.test(text),'Unsupported XML or file size.');
  const doc=new DOMParser().parseFromString(text,'application/xml'),scans=doc.getElementsByTagNameNS('*','spectrum');
  const index=Number(opt.scan??1)-1;
  check(Number.isInteger(index)&&index>=0&&index<scans.length&&!doc.querySelector('parsererror'),'Select an available mzML spectrum (1–'+scans.length+').');
  const scan=scans[index],length=Number(scan.getAttribute('defaultArrayLength')),arrays={};
  check(Number.isInteger(length)&&length>0&&length<=maxPoints,'Invalid mzML array length.');
  const has=(node,term)=>!!node.querySelector('[accession="MS:'+term+'"]');
  for(const array of scan.getElementsByTagNameNS('*','binaryDataArray')){
    const key=has(array,1000514)?'x':has(array,1000515)?'y':null;
    if(!key)continue;
    const bytes=has(array,1000523)?8:4,zlib=has(array,1000574);
    check(!arrays[key]&&has(array,1000523)!==has(array,1000521)&&zlib!==has(array,1000576)&&
      ![1002312,1002313,1002314,1002746,1002747,1002748].some(i=>has(array,i)),
      'Use uncompressed or zlib-compressed mzML float32/64 arrays with explicit CV terms.');
    const raw=atob(array.getElementsByTagNameNS('*','binary')[0].textContent.replace(/\s+/g,''));
    let data=Uint8Array.from(raw,ch=>ch.charCodeAt(0));
    if(zlib){
      const reader=new Blob([data]).stream().pipeThrough(new DecompressionStream('deflate')).getReader();
      data=new Uint8Array(bytes*length);let offset=0;
      while(true){
        const {done,value}=await reader.read();if(done)break;
        if(offset+value.length>data.length){await reader.cancel();throw Error('Oversized mzML array.')}
        data.set(value,offset);offset+=value.length;
      }
      check(offset===data.length,'Truncated mzML array.');
    }
    check(data.length===bytes*length,'mzML peak count mismatch.');
    const view=new DataView(data.buffer);
    arrays[key]=Array.from({length},(_,i)=>bytes===8?view.getFloat64(i*8,true):view.getFloat32(i*4,true));
  }
  check(arrays.x&&arrays.y,'Missing m/z or intensity data.');
  return signal('MS',arrays.x.map((x,i)=>[x,arrays.y[i]]),{...opt,sticks:!has(scan,1000128)},
    {processing:'mzML · '+(index+1)+' / '+scans.length});
}
globalThis.Experiments=Object.freeze({parse,signal,fid,bruker,pdata,transform,peaks,fft,jcamp,mzml,
  formulaCandidates,isotopes,structures,theory,validateModel,match,rank,mixture,adducts,pairs,units,
  widths,channel,labelMap,fuse,screen,localPrediction,peakSource});
})();
