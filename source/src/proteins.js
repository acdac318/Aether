// Coordinate-only PDB and PDBx/mmCIF reader. No symmetry expansion, remote
// services, sequence annotation or chemical model completion.
;(function installProteins(){
  'use strict';
  const MAX=300000,LIMIT=64*1024*1024;
  const aa=new Set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL ASX GLX SEC PYL MSE HYP'.split(' '));
  const nucleic=new Set('A C G U I T DA DC DG DT DU DI ADE CYT GUA URA THY'.split(' '));
  const water=new Set(['HOH','WAT','DOD','H2O','TIP','TIP3','SOL']);
  const elements=new Set('H D T He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split(' '));
  const hydrogen=el=>el==='H'||el==='D'||el==='T';
  const check=(v,m)=>{if(!v)throw Error(m)};
  const clean=s=>String(s??'').replace(/[\x00-\x1f\x7f\u202a-\u202e\u2066-\u2069]/g,'').trim();
  const missing=s=>s==null||s===''||s==='?'||s==='.';
  const present=(v,alt='')=>missing(v)?alt:v;
  const value=s=>missing(s)||!/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?$/.test(s)?null:Number.isFinite(+s)?+s:null;
  const normal=s=>s[0]?.toUpperCase()+s.slice(1).toLowerCase();
  const squared=(a,b)=>(a.x-b.x)**2+(a.y-b.y)**2+(a.z-b.z)**2;
  const kindOf=(name,het)=>water.has(name)?'water':aa.has(name)?'protein':nucleic.has(name)?'nucleic':het?'ligand':'other';
  function detect(text,filename=''){
    if(typeof text!=='string')return false;
    if(/\b_atom_site\.Cartn_x\b/i.test(text))return true;
    if(!/\.(?:pdb|ent)$/i.test(filename)&&!/^(?:HEADER|MODEL |ATOM  |HETATM)/m.test(text))return false;
    let rows=0;
    for(const m of text.matchAll(/^(?:ATOM  |HETATM).{21}/gm)){
      const name=m[0].slice(17,20).trim();
      if(++rows>256||aa.has(name)||nucleic.has(name))return true;
    }
    return false;
  }
  function pdb(text,accept,info){
    let offset=0,model='1',segment=0;
    while(offset<text.length){
      let end=text.indexOf('\n',offset);
      if(end<0)end=text.length;
      const l=text.slice(offset,end);
      offset=end+1;
      const rec=l.slice(0,6).trim();
      if(rec==='TER'){segment++;continue}
      if(rec==='MODEL'){model=l.slice(6).trim();segment=0;continue}
      if(rec==='HEADER'){info.id=clean(l.slice(62,66));continue}
      if(rec==='REMARK'&&l.startsWith('REMARK   2 RESOLUTION.')){
        const r=value(l.slice(22).trim().split(/\s+/)[0]);
        if(r>0)info.resolution=r;
      }
      if(rec!=='ATOM'&&rec!=='HETATM')continue;
      const raw=l.slice(12,16),name=raw.trim(),res=l.slice(17,20).trim();
      let el=l.slice(76,78).trim();
      if(!el){
        const stem=raw.replace(/^\d+/,'').trim().match(/^[a-z]{1,2}/i)?.[0]||'';
        el=/^[A-Za-z]/.test(raw)&&!aa.has(res)&&elements.has(normal(stem))?stem:stem.slice(0,1);
        info.inferred++;
      }
      accept(model,segment,rec==='HETATM',name,el,res,l.slice(21,22).trim(),l.slice(22,26).trim(),
        l.slice(26,27).trim(),l.slice(16,17).trim(),l.slice(6,11).trim(),
        l.slice(30,38).trim(),l.slice(38,46).trim(),l.slice(46,54).trim(),l.slice(54,60).trim(),l.slice(60,66).trim());
    }
  }
  // CIF tokens can span lines, include quoted spaces and '#' inside values.
  // A quoted token never starts a new loop even if its text resembles a tag.
  function* tokens(text){
    let i=0;
    while(i<text.length){
      const c=text[i];
      if(c<=' '){i++;continue}
      const start=i;
      if(c==='#'){
        i=text.indexOf('\n',i);
        if(i<0)break;
        continue;
      }
      if(c===';'&&(!i||text[i-1]==='\n')){
        const end=text.indexOf('\n;',i+1);
        check(end>=0,'Unterminated mmCIF text field.');
        yield {s:text.slice(i+1,end),quoted:true};
        i=end+2;continue;
      }
      if(c==='"'||c==="'"){
        i++;
        while(i<text.length&&(text[i]!==c||i+1<text.length&&text[i+1]>' '))i++;
        check(i<text.length,'Unterminated mmCIF string.');
        yield {s:text.slice(start+1,i++),quoted:true};continue;
      }
      while(i<text.length&&text[i]>' ')i++;
      yield {s:text.slice(start,i),quoted:false};
    }
  }
  function cif(text,accept,info){
    const stream=tokens(text),next=()=>stream.next().value;
    const mark=t=>!t.quoted&&/^(?:_|loop_$|stop_$|data_|save_|global_$)/i.test(t.s);
    let t=next(),found=false;
    while(t){
      const key=t.quoted?'':t.s.toLowerCase();
      if(key.startsWith('data_')&&found){info.extra=true;break}
      if(key==='_entry.id'||key==='_refine.ls_d_res_high'||key==='_em_3d_reconstruction.resolution'){
        const v=next()?.s;
        if(key==='_entry.id')info.id=clean(v).slice(0,32);
        else if(value(v)>0)info.resolution=+v;
      }
      if(key!=='loop_'){t=next();continue}
      const cols=[];t=next();
      while(t&&!t.quoted&&t.s.startsWith('_')){
        cols.push(t.s.toLowerCase());t=next();
        check(cols.length<2048,'Too many mmCIF columns.');
      }
      check(cols.length,'Empty mmCIF loop.');
      const atomLoop=cols.some(c=>c.startsWith('_atom_site.'));
      const row=new Array(cols.length),idx=Object.create(null);
      if(atomLoop){
        check(!found,'More than one atom_site loop in the same data block.');
        found=true;
        for(let i=0;i<cols.length;i++){
          const label=cols[i].slice(11);
          check(cols[i].startsWith('_atom_site.')&&!Object.hasOwn(idx,label),'Invalid or duplicate atom_site column.');
          idx[label]=i;
        }
        check(['cartn_x','cartn_y','cartn_z','type_symbol'].every(k=>Object.hasOwn(idx,k)),'mmCIF requires atom_site Cartesian coordinates and element symbols.');
      }
      const get=k=>present(row[idx[k]]);
      while(t&&!mark(t)){
        for(let j=0;j<cols.length;j++){
          check(t&&!mark(t),'Incomplete mmCIF loop row.');
          if(atomLoop)row[j]=t.s;
          t=next();
        }
        if(!atomLoop)continue;
        const seq=get('auth_seq_id')||get('label_seq_id'),chain=get('auth_asym_id')||get('label_asym_id');
        const res=get('auth_comp_id')||get('label_comp_id');
        const het=get('group_pdb')?get('group_pdb').toUpperCase()==='HETATM':!get('label_seq_id');
        accept(get('pdbx_pdb_model_num')||'1',get('label_asym_id'),het,get('auth_atom_id')||get('label_atom_id'),
          get('type_symbol'),res,chain,seq,get('pdbx_pdb_ins_code'),get('label_alt_id')||get('auth_alt_id'),get('id'),
          get('cartn_x'),get('cartn_y'),get('cartn_z'),get('occupancy'),get('b_iso_or_equiv'));
      }
    }
    check(found,'No atom_site loop was found in the mmCIF file.');
  }
  function parse(text,filename='',options={}){
    check(typeof text==='string'&&text.length&&text.length<=LIMIT&&!text.includes('\0'),'Use a PDB or mmCIF text file up to 64 MiB.');
    text=text.replace(/^\uFEFF/,'');
    if(text.includes('\r')&&!text.includes('\n'))text=text.replaceAll('\r','\n');
    const format=/\.(?:cif|mmcif)$/i.test(filename)||/^\s*(?:data_|_atom_site\.)/im.test(text)?'mmcif':'pdb';
    const models=new Set(),chains=new Set(),groups=new Map(),residues=[],atoms=[],warnings=[],trace=[];
    const info={id:'',resolution:null,inferred:0,extra:false};
    const quality={missingBackbone:0,gaps:0,lowOccupancy:0,invalidOccupancy:0,missingOccupancy:0,missingB:0,
      meanB:null,altRecords:0,duplicates:0,hydrogensRemoved:0,unknownElements:0,inferredElements:0};
    const counts={protein:0,nucleic:0,ligand:0,water:0,ion:0,other:0};
    let model=options.model==null?null:String(options.model),records=0;
    function accept(mid,segment,het,name,symbol,res,chain,seq,ins,alt,serial,sx,sy,sz,occ,b){
      check(/^\d{1,8}$/.test(mid),'Invalid model number.');
      models.add(mid);check(models.size<=5000,'Too many coordinate models.');
      if(model===null)model=mid;
      if(mid!==model)return;
      check(++records<=MAX*2,'Too many atom records in one model.');
      const el=normal(symbol);
      if(options.includeHydrogens===false&&hydrogen(el)){quality.hydrogensRemoved++;return}
      check(name&&res&&seq&&[name,res,chain,seq,ins,alt,serial,String(segment)].every(v=>v.length<=80&&clean(v)===v),
        'Atom, residue or chain identifiers are missing or invalid.');
      const x=value(sx),y=value(sy),z=value(sz);
      check([x,y,z].every(v=>v!==null&&Math.abs(v)<1e6),'Missing or invalid Cartesian coordinates at atom '+serial.slice(0,15)+'.');
      const name3=res.toUpperCase(),key=chain+'\x1f'+seq+'\x1f'+ins+'\x1f'+segment+'\x1f'+name3;
      let r=groups.get(key);
      if(!r){
        const index=residues.length;
        r={index,key:(chain||'–')+':'+name3+' '+seq+ins,name:name3,chain,seq,insertion:ins,segment,
          kind:kindOf(name3,het),atoms:[],marker:null,altloc:''};
        groups.set(key,r);residues.push(r);chains.add(chain);
      }
      if(alt)quality.altRecords++;
      r.atoms.push({index:-1,residue:r.index,name,el:elements.has(el)?el:'X',serial,het,x,y,z,altloc:alt,
        occupancy:value(occ),bfactor:value(b)});
    }
    (format==='pdb'?pdb:cif)(text,accept,info);
    check(residues.length,'No readable atoms in this model. Check the file format and model number.');
    groups.clear();
    const altlocs=new Set(),last=new Map();
    let bsum=0;
    for(const r of residues){
      if(r.atoms.some(a=>a.altloc)){
        const scores=new Map();
        for(const a of r.atoms)if(a.altloc){
          altlocs.add(a.altloc);
          scores.set(a.altloc,(scores.get(a.altloc)||0)+(a.occupancy??1));
        }
        r.altloc=scores.has(options.altloc)?options.altloc:[...scores.keys()].sort((a,b)=>scores.get(b)-scores.get(a)||a.localeCompare(b))[0];
      }
      const seen=new Map();
      for(const a of r.atoms){
        if(a.altloc&&a.altloc!==r.altloc)continue;
        const other=seen.get(a.name);
        if(other){
          quality.duplicates++;
          if((other.occupancy??1)>=(a.occupancy??1))continue;
        }
        seen.set(a.name,a);
      }
      r.atoms=[];
      for(const a of seen.values()){
        a.index=atoms.length;atoms.push(a);r.atoms.push(a.index);
        check(atoms.length<=MAX,'Use a model with at most 300,000 selected atoms.');
        if(a.occupancy==null)quality.missingOccupancy++;
        else if(a.occupancy<0||a.occupancy>1)quality.invalidOccupancy++;
        else if(a.occupancy<1)quality.lowOccupancy++;
        if(a.bfactor==null)quality.missingB++;else bsum+=a.bfactor;
        if(a.el==='X')quality.unknownElements++;
      }
      if(r.kind==='ligand'&&r.atoms.length===1&&r.name===atoms[r.atoms[0]].el.toUpperCase())r.kind='ion';
      counts[r.kind]++;
      const protein=r.kind==='protein';
      if(protein&&!['N','CA','C','O'].every(k=>seen.has(k)))quality.missingBackbone++;
      const marker=protein?seen.get('CA'):r.kind==='nucleic'?seen.get('P')||seen.get("C4'"):null;
      r.marker=marker?.index??null;
      if(protein||r.kind==='nucleic'){
        const id=r.chain+'\x1f'+r.segment+'\x1f'+r.kind,prev=last.get(id);
        if(marker&&prev){
          if(squared(marker,prev)<(protein?4.6:9.5)**2)trace.push([prev.index,marker.index]);
          else quality.gaps++;
        }
        last.set(id,marker);
      }
    }
    quality.inferredElements=info.inferred;
    if(quality.missingB<atoms.length)quality.meanB=bsum/(atoms.length-quality.missingB);
    if(info.extra)warnings.push('Only the first coordinate block is shown.');
    if(models.size>1)warnings.push('One coordinate model is shown at a time.');
    if(quality.altRecords)warnings.push('One alternate location per residue was selected.');
    if(quality.duplicates)warnings.push('Duplicate atom names were resolved using occupancy.');
    if(quality.unknownElements)warnings.push('Unknown element symbols are marked X.');
    if(quality.invalidOccupancy)warnings.push('Some occupancy values are outside 0–1.');
    return {name:clean(filename).split(/[\\/]/).pop().slice(0,100)||info.id||'Structure',format,id:info.id,
      resolution:info.resolution,models:[...models],model,chains:[...chains],altlocs:[...altlocs].sort(),
      atoms,residues,counts,trace,quality,warnings};
  }
  function summary(data){
    const {name,format,id,resolution,models,model,chains,counts,quality,warnings}=data;
    return {name,format,id,resolution,models,model,chains,counts,quality,warnings,
      atomCount:data.atoms.length,residueCount:data.residues.length,chainCount:chains.length};
  }
  const cache=new WeakMap(),gridKey=(x,y,z)=>x+','+y+','+z;
  function grid(data){
    if(cache.has(data))return cache.get(data);
    const g=new Map();
    for(const a of data.atoms){
      if(hydrogen(a.el))continue;
      const k=gridKey(Math.floor(a.x/5),Math.floor(a.y/5),Math.floor(a.z/5));
      if(!g.has(k))g.set(k,[]);
      g.get(k).push(a);
    }
    cache.set(data,g);
    return g;
  }
  function distance(data,i,j){
    check(Number.isInteger(i)&&Number.isInteger(j)&&data.atoms[i]&&data.atoms[j],'Select two valid atom indices.');
    return Math.sqrt(squared(data.atoms[i],data.atoms[j]));
  }
  function contacts(data,index,cutoff=4.5){
    check(Number.isInteger(index)&&data.residues[index]&&Number.isFinite(cutoff)&&cutoff>=.1&&cutoff<=20,'Select a valid residue and a radius from 0.1 to 20 Å.');
    const g=grid(data),best=new Map(),limit=cutoff*cutoff;
    let pairs=0;
    for(const ai of data.residues[index].atoms){
      const a=data.atoms[ai];
      if(hydrogen(a.el))continue;
      for(let x=Math.floor((a.x-cutoff)/5);x<=Math.floor((a.x+cutoff)/5);x++)
      for(let y=Math.floor((a.y-cutoff)/5);y<=Math.floor((a.y+cutoff)/5);y++)
      for(let z=Math.floor((a.z-cutoff)/5);z<=Math.floor((a.z+cutoff)/5);z++){
        const cell=g.get(gridKey(x,y,z));
        if(!cell)continue;
        for(const b of cell){
          check(++pairs<=12000000,'Too many contact pairs. Select a smaller radius.');
          if(b.residue===index)continue;
          const rr=squared(a,b),old=best.get(b.residue);
          if(rr<=limit&&(!old||rr<old.rr))best.set(b.residue,{rr,atomA:ai,atomB:b.index});
        }
      }
    }
    return [...best].map(([residue,v])=>({residue,key:data.residues[residue].key,kind:data.residues[residue].kind,
      atomA:v.atomA,atomB:v.atomB,distance:Math.sqrt(v.rr)})).sort((a,b)=>a.distance-b.distance||a.residue-b.residue);
  }
  function region(data,indices,radius=0){
    check(Array.isArray(indices)&&indices.length&&indices.every(i=>Number.isInteger(i)&&data.residues[i]),'Choose at least one valid residue.');
    const out=new Set(indices);
    if(radius!==0){
      check(out.size<=64,'Select at most 64 center residues.');
      for(const i of [...out])for(const a of contacts(data,i,radius))out.add(a.residue);
    }
    return [...out].sort((a,b)=>a-b);
  }
  function write(data,indices,format='pdb'){
    const res=region(data,indices).map(i=>data.residues[i]);
    const count=res.reduce((n,r)=>n+r.atoms.length,0);
    const note='Aether coordinate selection. Uncapped fragment. Check valence, charge and hydrogens.';
    check(['pdb','xyz'].includes(format),'Use pdb or xyz.');
    if(format==='xyz'){
      const rows=[count,note];
      for(const r of res)for(const i of r.atoms){
        const a=data.atoms[i];
        check(a.el!=='X','A selected atom has no element symbol. Use PDB or correct the source.');
        rows.push([a.el,a.x,a.y,a.z].join(' '));
      }
      return rows.join('\n')+'\n';
    }
    check(count<=99999,'PDB supports up to 99,999 atoms. Use a smaller selection.');
    const lines=['REMARK 950 AETHER SELECTION. UNCAPPED FRAGMENT. CHECK VALENCE AND CHARGE.'];
    const free=[...'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789'].filter(c=>!res.some(r=>r.chain===c));
    const chainMap=new Map();
    let serial=0,prev;
    const fixed=(v,w,n)=>{
      const s=v==null?'':v.toFixed(n);
      check(s.length<=w,'A number exceeds a PDB column width. Use XYZ.');
      return s.padStart(w);
    };
    for(const r of res){
      if(prev&&(r.chain!==prev.chain||r.segment!==prev.segment)&&['protein','nucleic'].includes(prev.kind))lines.push('TER');
      prev=r;
      let c=r.chain;
      if(c.length>1){
        if(!chainMap.has(c)){
          check(free.length,'Too many chains for PDB. Use a smaller selection.');
          chainMap.set(c,free.shift());lines.push('REMARK 950 CHAIN '+chainMap.get(c)+' = '+c.slice(0,50));
        }
        c=chainMap.get(c);
      }
      check(r.name.length<=3&&r.seq.length<=4&&r.insertion.length<=1,'A residue identifier exceeds PDB column widths. Use XYZ.');
      for(const i of r.atoms){
        const a=data.atoms[i];
        check(a.name.length<=4&&a.altloc.length<=1,'An atom identifier exceeds PDB column widths. Use XYZ.');
        const atomName=(a.el.length===1&&a.name.length<4&&!/^\d/.test(a.name)?' ':'')+a.name;
        lines.push((a.het?'HETATM':'ATOM  ')+String(++serial).padStart(5)+' '+atomName.padEnd(4)+
          a.altloc.padEnd(1)+r.name.padStart(3)+' '+c.padEnd(1)+r.seq.padStart(4)+r.insertion.padEnd(1)+'   '+
          [a.x,a.y,a.z].map(v=>fixed(v,8,3)).join('')+fixed(a.occupancy,6,2)+fixed(a.bfactor,6,2)+
          '          '+a.el.toUpperCase().padStart(2)+'  ');
      }
    }
    lines.push('END');
    return lines.join('\n')+'\n';
  }
  function workerSource(){
    return '('+installProteins.toString()+')();\nself.onmessage=({data})=>{try{postMessage({result:Proteins.parse(data.text,data.filename,data.options)})}catch(e){postMessage({error:e.message})}}';
  }
  globalThis.Proteins=Object.freeze({detect,parse,summary,distance,contacts,region,write,workerSource});
})();
