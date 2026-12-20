// Native input is text. Only geometry leaves this parser. No directive is executed.
;(()=>{
  'use strict';
  const check=(ok,message)=>{if(!ok)throw Error(message)};
  const isName=file=>/\.(?:com|gjf|gau|inp)$/i.test(file);
  const limit=16*1024**2;
  const orcaMarker=/^[ \t]*(?:\*\s*(?:xyz(?:file)?|int(?:ernal)?|gzmt)\b|%coords\b|\$new_job\b)/im;
  const detect=(text,file='')=>{
    if(/^\s*&CONTROL\b|Program PWSCF/im.test(text)||/\.(?:out|log|pwo|pwi|cube|cub|xyz|mol2?|sdf|pdb|cif|rxn|fchk?|molden|json|aether)$/i.test(file))return false;
    if(/^\s*(?:SCF Done:|Entering Gaussian System|FINAL SINGLE POINT ENERGY|O\s+R\s+C\s+A\b|CARTESIAN COORDINATES\s*\()/im.test(text))return false;
    return isName(file)||orcaMarker.test(text)||/^\s*(?:%[a-z][^\r\n]*\r?\n\s*)*#(?:[pnt]?\s|[a-z0-9]+\/)/i.test(text);
  };
  async function decode(file){
    check(file?.size>0&&file.size<=limit,'Select a UTF-8 native input up to 16 MiB.');
    return new TextDecoder('utf-8',{fatal:true,ignoreBOM:true}).decode(await file.arrayBuffer());
  }
  const plain=s=>s.replace(/\r\n?/g,'\n');
  const lineEnd=s=>s.match(/\r\n|\n|\r/)?.[0]||'\n';
  const separator=type=>type==='orca'?/^[\t ]*\$new_job[ \t]*(?:#[^\r\n]*)?(?:\r\n|\n|\r|$)/gim:/^[\t ]*--link1--[ \t]*(?:![^\r\n]*)?(?:\r\n|\n|\r|$)/gim;
  function sections(text,type){
    const lines=[...text.matchAll(/[^\r\n]*(?:\r\n|\r|\n)|[^\r\n]+$/g)];
    const boundaries=new Map([[0,type==='orca'?'Preamble':'Link 0']]);
    const mark=(i,label)=>{if(i<lines.length)boundaries.set(lines[i].index,label)};
    if(type==='orca'){
      let inGeometry=false,after=false;
      for(const [i,match] of lines.entries()){
        const l=match[0].trim();
        if(after&&l){mark(i,'Additional');after=false}
        if(inGeometry){if(/^\*\s*(?:#.*)?$/.test(l)){inGeometry=false;after=true}continue}
        if(/^!/.test(l))mark(i,'Keywords');
        const b=/^%([a-z0-9_]+)/i.exec(l);
        if(b)mark(i,'%'+b[1]);
        if(/^\*\s*(?:xyzfile|gzmtfile)\b/i.test(l)){mark(i,'External coordinates');after=true}
        if(/^\*\s*(?:xyz|int(?:ernal)?|gzmt)\b/i.test(l)){mark(i,'Coordinates');inGeometry=true}
      }
    }else{
      const labels=['Route','Title','Molecule','Additional'];
      let group=-1,gap=false;
      for(const [i,match] of lines.entries()){
        const l=match[0].trim();
        if(group<0){if(l.startsWith('#'))mark(i,labels[++group]);continue}
        if(!l){gap=true;continue}
        if(gap&&!l.startsWith('!')){
          group++;
          const geometry=/\bgeom\s*(?:=\s*)?\(?\s*allcheck\b/i.test(text);
          mark(i,geometry?'Additional':labels[group]||'Additional');gap=false;
        }
      }
    }
    const starts=[...boundaries.keys()];
    return starts.map((start,i)=>({name:boundaries.get(start),start,end:starts[i+1]??text.length,
      text:text.slice(start,starts[i+1])}));
  }
  function parse(source,filename='',kind=''){
    check(typeof source==='string'&&source.length<=limit&&!source.includes('\0'),'Expected native text up to 16 MiB.');
    const bom=source.startsWith('\ufeff')?'\ufeff':'',text=source.slice(bom.length);
    const type=kind||(/\.inp$/i.test(filename)||!/\.(?:gjf|com|gau)$/i.test(filename)&&orcaMarker.test(text)?'orca':'gaussian');
    check(type==='gaussian'||type==='orca','Unknown native input format.');
    const jobs=[],eol=lineEnd(text);
    let start=0;
    function push(end,delimiter){
      check(jobs.length<256,'At most 256 job sections can be edited together.');
      const raw=text.slice(start,end);
      jobs.push({raw,delimiter,parts:sections(raw,type)});
      start=end+delimiter.length;
    }
    for(const match of text.matchAll(separator(type)))push(match.index,match[0]);
    push(text.length,'');
    return {filename,type,jobs,bom,eol};
  }
  const stringify=d=>d.bom+d.jobs.map(j=>j.raw+j.delimiter).join('');
  const reparse=d=>parse(stringify(d),d.filename,d.type);
  function replace(d,j,part,value){
    const node=d.jobs[j],range=part<0?{text:node.raw,start:0,end:node.raw.length}:node.parts[part];
    check(typeof value==='string'&&range,'Invalid native section.');
    if(plain(value)===plain(range.text))return d;
    const eol=/[\n\r]/.test(range.text)?lineEnd(range.text):d.eol;
    const raw=node.raw.slice(0,range.start)+plain(value).replace(/\n/g,eol)+node.raw.slice(range.end);
    const jobs=d.jobs.slice();
    jobs[j]={...node,raw};
    return reparse({...d,jobs});
  }
  function append(d,text=''){
    const s=stringify(d),e=d.eol;
    const sep=d.type==='orca'?'$new_job':'--Link1--';
    return parse(s+(/(?:\r\n|\r|\n)$/.test(s)?'':e)+sep+e+plain(text).replace(/\n/g,e),d.filename,d.type);
  }
  const xyzfile=/^[\t ]*\*\s*xyzfile\s+([+-]?\d+)\s+(\d+)[ \t]+(?:"([^"\n\r]+)"|'([^'\n\r]+)'|([^#\n\r]+?))[ \t]*(?:#.*)?$/im;
  function reference(job){
    const m=xyzfile.exec(job.raw);
    return m?{path:m[3]||m[4]||m[5],charge:+m[1],multiplicity:+m[2],index:m.index,header:m[0]}:null;
  }
  function bindXYZ(d,index,text,filename){
    const job=d.jobs[index],ref=reference(job);
    check(d.type==='orca'&&ref,'Select a job containing * xyzfile.');
    const base=ref.path.split(/[\\/]/).at(-1);
    check(base===filename,'Choose the exact referenced XYZ file: '+base);
    const lines=plain(text.replace(/^\ufeff/,'')).split('\n'),n=Number(lines[0]);
    check(Number.isInteger(n)&&n>0&&n<=256&&lines.length>=n+2&&lines.slice(n+2).every(s=>!s.trim()),
      'Use a single XYZ record containing 1–256 atoms.');
    const coords=lines.slice(2,n+2);
    check(coords.every(l=>/^\s*[a-z]{1,2}(?:\s+[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?){3}\s*$/i.test(l)),
      'Use four XYZ columns: element, X, Y, Z.');
    const block=['* xyz '+ref.charge+' '+ref.multiplicity,...coords,'*'].join(d.eol);
    const raw=job.raw.slice(0,ref.index)+block+job.raw.slice(ref.index+ref.header.length);
    const result=Formats.parse(raw,'input.inp');
    return {result,inline:replace(d,index,-1,raw),ref};
  }
  function geometry(d,index){
    const job=d.jobs[index];
    check(job,'Choose a job.');
    const name=d.type==='orca'?'a.inp':'a.gjf';
    try{return Formats.parse(job.raw,name)}
    catch(e){
      if(d.type==='gaussian'&&globalThis.Structures&&/Z-matrix/.test(e.message)){
        const part=job.parts.find(p=>p.name==='Molecule');
        const m=part?.text.match(/^[ \t]*([+-]?\d+)\s+(\d+)[ \t]*\r?\n/);
        if(m){
          check(!/\bUnits\s*=\s*(?:Bohr|au)/i.test(job.raw),'Z-matrix preview requires Å.');
          const molecule=Structures.read(job.raw.slice(part.start+m[0].length),'preview.zmat')[0];
          return {...molecule,charge:+m[1],multiplicity:+m[2]};
        }
      }
      throw e;
    }
  }
  const checks=[
    ['external XYZ',/^\s*\*\s*xyzfile\b/im],
    ['checkpoint or guess',/^\s*%(?:oldchk|chk|moinp)\b|\bMORead\b|\bguess\s*=\s*read/im],
    ['custom basis / ECP',/\b(?:NewGTO|AddGTO|NewECP|GenECP|Gen|pseudo|ExtraBasis)\b/i],
    ['frozen core',/\b(?:FrozenCore|NoFrozenCore|NewNCore|FC_EWIN|FC_ELECTRONS|FC_NONE)\b/i],
    ['internal coordinates',/\*\s*(?:gzmt|int(?:ernal)?)\b|\bctyp\w*\s+int/i],
    ['external dependencies',/^\s*(?:@|\$|%pointcharges|%include|%rwf|%oldchk)/im],
    ['constraints / scan',/\b(?:modredundant|constraints|scan|geom=connectivity)\b/i]
  ];
  function audit(d,index){
    const job=d.jobs[index],raw=job.raw;
    const sections=job.parts.map(p=>p.name);
    const flags=checks.filter(([,re])=>re.test(raw)).map(([label])=>label);
    let structure,error;
    try{structure=geometry(d,index)}catch(e){error=e.message}
    return {index,engine:d.type,sections,flags,reference:reference(job),structure,error,
      coordinates:structure?.atoms?.length??0,preserved:true,executable:false,
      omittedOnGeometryImport:sections.filter(s=>!['Coordinates','Molecule'].includes(s))};
  }
  const safe=(name,ext)=>typeof name==='string'&&/^[a-z0-9][a-z0-9._-]{0,100}$/i.test(name)&&!name.includes('..')&&name.toLowerCase().endsWith(ext);
  function restart(d,index,file,target='aether-next.chk'){
    const job=d.jobs[index],raw=job.raw,e=d.eol;
    let s;
    if(d.type==='orca'){
      check(safe(file,'.gbw'),'Use a simple local .gbw basename without spaces or directory components.');
      check(!/\b(?:moread|moinp|guess|autostart|noautostart)\b/i.test(raw),'Review the existing guess or restart directive before adding MORead.');
      check(file.toLowerCase()!==d.filename.split(/[\\/]/).at(-1).replace(/\.inp$/i,'.gbw').toLowerCase(),
        'Rename the prior GBW copy before adding MORead so the new run cannot overwrite it.');
      s='! MORead'+e+'%moinp "'+file+'"'+e+raw;
    }else{
      check(safe(file,'.chk')&&safe(target,'.chk')&&file.toLowerCase()!==target.toLowerCase(),
        'Use distinct, simple .chk basenames for source and destination.');
      check(!/^\s*%oldchk\b/im.test(raw)&&!/\bguess\b/i.test(raw),'Review the existing OldChk or Guess before adding a restart.');
      const route=job.parts.find(p=>p.name==='Route');
      check(route,'A Gaussian route beginning with # is required.');
      const modified=route.text.replace(/^([ \t]*#(?:[pnt](?=\s))?)/i,(s)=>s+' Guess=Read ');
      s=raw.slice(0,route.start)+modified+raw.slice(route.end);
      const old=/^[ \t]*%chk\s*=[^\r\n]*/im;
      s='%OldChk='+file+e+(old.test(s)?s.replace(old,'%Chk='+target):'%Chk='+target+e+s);
    }
    return replace(d,index,-1,s);
  }
  function orcaBlock(d,index,kind,el,value){
    check(d.type==='orca','Select an ORCA input first.');
    const z=globalThis.Molecule?.elements?.indexOf(el)??-1;
    check(z>0&&/^[A-Z][a-z]?$/.test(el),'Choose an element symbol.');
    const raw=d.jobs[index].raw;
    const core=kind==='NewNCore';
    check(core||['NewGTO','AddGTO'].includes(kind),'Choose a valid ORCA directive.');
    const block=core?'method':'basis';
    let line;
    if(core){
      check(/^\d+$/.test(value)&&+value<=z&&+value%2===0,'Choose an even number of core electrons up to Z.');
      check(!/\bFrozenCore\s+(?:FC_EWIN|FC_NONE)|\bNoFrozenCore\b/i.test(raw),'Existing settings conflict with FC_ELECTRONS.');
      line='  NewNCore '+el+' '+value+' end';
    }else{
      check(/^[A-Za-z0-9][A-Za-z0-9_.+(),*-]{0,60}$/.test(value),'Use a named basis without quotes, spaces or paths.');
      line='  '+kind+' '+el+' "'+value+'" end';
    }
    const re=new RegExp('^[ \\t]*%'+block+'\\b','im'),exists=re.test(raw);
    const entries=(core&&!/\bFrozenCore\s+FC_ELECTRONS\b/i.test(raw)?'  FrozenCore FC_ELECTRONS'+d.eol:'')+line;
    const next=exists?raw.replace(re,m=>m+d.eol+entries+d.eol):'%'+block+d.eol+entries+d.eol+'end'+d.eol+raw;
    return replace(d,index,-1,next);
  }
  globalThis.InputDeck=Object.freeze({isName,detect,decode,parse,stringify,replace,append,reference,bindXYZ,geometry,restart,orcaBlock,audit});
})();
