// Import only values actually printed at the last frequency geometry.
;(() => {
  'use strict';
  const elements=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const number=s=>/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[ed][+-]?\d+)?$/i.test(s)?Number(s.replace(/[dD]/,'e')):NaN;
  const tokens=line=>line.trim().split(/\s+/);
  const valid=v=>Number.isFinite(v)&&Math.abs(v)<1e7;
  const make=frequency=>({frequency,intensity:null,reducedMass:null,displacements:null});
  function vector(mode,values,n){
    if(values.length===3*n&&values.every(valid)&&values.some(v=>Math.abs(v)>1e-12))mode.displacements=values;
  }
  function orca(lines,atoms,frequencies) {
    const start=lines.findLastIndex(l=>/^\s*VIBRATIONAL FREQUENCIES\s*$/i.test(l));
    const ids=[],modes=frequencies.map(make);
    const n=3*atoms.length;
    let table=-1,infrared=-1;
    for(let i=start+1;i<lines.length;i++){
      const l=lines[i];
      if(/^\s*NORMAL MODES\s*$/i.test(l))table=i;
      if(/^\s*IR SPECTRUM\s*$/i.test(l)){infrared=i;break;}
      const match=l.match(/^\s*(\d+)\s*:\s*(\S+)\s+cm(?:\*\*|\^)?-1\b/i);
      if(table===-1&&match)ids.push({id:+match[1],frequency:/imaginary/i.test(l)?-Math.abs(number(match[2])):number(match[2])});
    }
    // Formats may have dropped five or six zero translation/rotation entries.
    const records=ids.slice(-modes.length);
    if(records.length!==modes.length||records.some((r,i)=>r.frequency!==modes[i].frequency||r.id>=n)||
        new Set(records.map(r=>r.id)).size!==modes.length)return modes;
    const byId=new Map(records.map((r,i)=>[r.id,modes[i]]));
    for(let i=table+1;table>=0&&i<(infrared>=0?infrared:lines.length);i++){
      if(!/^\s*\d+(?:\s+\d+)*\s*$/.test(lines[i]))continue;
      const columns=tokens(lines[i]).map(Number);
      if(columns.length>n||columns.some((c,j)=>c>=n||(j&&c!==columns[j-1]+1)))continue;
      const data=columns.map(()=>[]);
      for(let row=0;row<n&&i+1<lines.length;row++){
        const v=tokens(lines[i+1]);
        if(v.length!==columns.length+1||+v[0]!==row)break;
        i++;
        for(let j=0;j<columns.length;j++)data[j].push(number(v[j+1]));
      }
      columns.forEach((id,j)=>{if(byId.has(id))vector(byId.get(id),data[j],atoms.length)});
    }
    if(infrared>=0){
      let col=-1,units=false;
      for(let i=infrared+1;i<Math.min(lines.length,infrared+20+n);i++){
        if(/^\s*Mode\s+freq\b/i.test(lines[i]))col=tokens(lines[i]).findIndex(k=>/^int$/i.test(k));
        if(/km\s*\/\s*mol/i.test(lines[i]))units=true;
        const match=lines[i].match(/^\s*(\d+)\s*:\s*(.*)$/);
        if(!match||col<2||!units)continue;
        const m=byId.get(+match[1]),v=tokens(match[2]);
        const intensity=number(v[col-1]);
        if(m&&Math.abs(m.frequency-number(v[0]))<.02&&valid(intensity)&&intensity>=0)m.intensity=intensity;
      }
    }
    return modes;
  }
  function gaussian(lines,atoms,frequencies) {
    const starts=[],header=/^\s*Frequencies\s+--+\s+(.+)$/i;
    // Work backwards so a prior Link1 job or previous orientation cannot
    // contribute a displacement to the current result.
    let remaining=frequencies.length;
    for(let i=lines.length-1;i>=0&&remaining>0;i--){
      if(/^\s*(?:(?:Standard|Input|Z-Matrix)\s+orientation\s*:|Harmonic frequencies\b)/i.test(lines[i]))break;
      const h=header.exec(lines[i]);
      if(!h)continue;
      const values=tokens(h[1]).map(number);
      remaining-=values.length;
      if(remaining<0||values.some((v,k)=>v!==frequencies[remaining+k]))return frequencies.map(make);
      starts.unshift({line:i,values});
    }
    if(remaining!==0)return frequencies.map(make);
    const modes=[];
    for(const [group,block] of starts.entries()){
      const a=block.values.map(make),end=Math.min(starts[group+1]?.line??lines.length,block.line+80+3*atoms.length);
      const columns=a.map(()=>[]);
      for(let i=block.line+1;i<end;i++){
        const info=lines[i].match(/^\s*(IR\s+Inten(?:sities)?|Red(?:uced)?\.\s*masses|Reduced masses)\s*--+\s+(.+)$/i);
        if(info){
          const v=tokens(info[2]).map(number),ir=/^IR/i.test(info[1]);
          if(v.length===a.length)v.forEach((x,j)=>{if(valid(x)&&(ir?x>=0:x>0))a[j][ir?'intensity':'reducedMass']=x});
        }
        // Standard Atom AN X Y Z blocks and high precision Coord Atom Element blocks.
        const hp=/^\s*Coord\s+Atom\s+Element\b/i.test(lines[i]);
        if(!hp&&!/^\s*Atom\s+AN\s+X\s+Y\s+Z\b/i.test(lines[i]))continue;
        for(let r=0;r<(hp?3:1)*atoms.length&&i+1<end;r++){
          const row=tokens(lines[++i]),k=hp?Math.floor(r/3):r;
          if(hp&&+row.shift()!==r+1)break;
          if(+row.shift()!==k+1||elements[+row.shift()]!==atoms[k].el||row.length!==a.length*(hp?1:3))break;
          for(let j=0;j<a.length;j++){
            if(hp)columns[j].push(number(row[j]));
            else columns[j].push(...row.slice(j*3,j*3+3).map(number));
          }
        }
        break;
      }
      a.forEach((m,j)=>vector(m,columns[j],atoms.length));
      modes.push(...a);
    }
    return modes;
  }
  function parse(text,filename='') {
    const x=Formats.parse(text,filename),{atoms,charge,multiplicity,format,energy,frequencies}=x;
    if(!frequencies.length||!frequencies.every(f=>Number.isFinite(f)&&Math.abs(f)<50000))
      throw Error('最後の構造に対応する振動数が見つかりません。出力ファイルを確認してください。');
    const lines=text.split(/\r\n?|\n/),isOrca=format==='orca-output';
    const modes=(isOrca?orca:gaussian)(lines,atoms,frequencies);
    const warnings=[...x.warnings];
    if(modes.some(m=>!m.displacements))warnings.push('変位ベクトルを確認できないモードは静止画で表示します。');
    if(modes.some(m=>m.frequency>0&&m.intensity==null))warnings.push('IR 強度のないモードは曲線に含めません。');
    return {task:'logmodes',external:isOrca?'ORCA':'Gaussian',method:x.method,basisSet:x.basis,atoms,charge,multiplicity,
      energy,frequencies,modes,warnings,trajectory:[]};
  }
  globalThis.LogModes=Object.freeze({parse});
})();
