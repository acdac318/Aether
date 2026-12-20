// Coordinate and connectivity interchange. No external libraries, code execution,
// symmetry expansion or force-field geometry generation. See docs/structures.md.
;(() => {
  'use strict';
  const elements=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const number=/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?$/;
  const check=(ok,message)=>{if(!ok)throw Error(message)};
  const title=v=>String(v||'').replace(/[\x00-\x1f\x7f\u202a-\u202e\u2066-\u2069]/gu,' ').trim().slice(0,64);
  const warn=(m,msg)=>{if(!m.warnings.includes(msg))m.warnings.push(msg)};
  const pair=(i,j)=>Math.min(i,j)*256+Math.max(i,j);
  const sum=a=>a.reduce((s,v)=>s+v,0);
  function num(value){
    const raw=String(value).trim();
    const n=Number(raw.replace(/[dD]/,'e'));
    check(number.test(raw)&&Number.isFinite(n),'有限な数値を指定してください。');
    return n;
  }
  function int(value,min,max){
    const s=String(value).trim(),v=Number(s);
    check(/^[+-]?\d+$/.test(s)&&Number.isInteger(v)&&v>=min&&v<=max,'整数の値または番号が範囲外です。');
    return v;
  }
  function element(s){
    const raw=String(s).trim();
    const el=raw.charAt(0).toUpperCase()+raw.slice(1).toLowerCase();
    check(elements.indexOf(el)>0,'元素記号を確認してください。H〜Ar に対応しています。');
    return el;
  }
  function topology(links,n){
    check(Array.isArray(links)&&links.length<=n*8,'結合数が上限を超えています。');
    const seen=new Set();
    return links.map(link=>{
      check(Array.isArray(link),'結合データを確認してください。');
      const [a,b,k=1]=link,id=pair(a,b);
      check([a,b].every(i=>Number.isInteger(i)&&i>=0&&i<n)&&a!==b&&!seen.has(id)&&[1,2,3].includes(k),
        '結合の原子番号、次数、重複を確認してください。');
      seen.add(id);return [a,b,k];
    });
  }
  function validate(m){
    const {atoms}=m;
    check(Array.isArray(atoms)&&atoms.length>=1&&atoms.length<=256,'構造ごとの原子数は 1〜256 個です。');
    const warnings=[];
    let q=m.formalCharges??atoms.map(()=>0);
    if(Array.isArray(q)&&q.length!==atoms.length&&q.every(v=>v===0))q=atoms.map(()=>0);
    check(Array.isArray(q)&&q.length===atoms.length&&q.every(n=>Number.isInteger(n)&&Math.abs(n)<=15),
      '原子の形式電荷を確認してください。');
    if(atoms.length===1&&!q[0]&&m.charge&&Number.isInteger(m.charge)&&Math.abs(m.charge)<=15)q=[m.charge];
    const net=sum(q);
    m.charge=m.charge??net;
    check(Number.isInteger(m.charge)&&Math.abs(m.charge)<=512,'分子電荷を確認してください。');
    check(!q.some(Boolean)||m.charge===net,'原子の形式電荷と分子全体の電荷が一致しません。');
    let electrons=-m.charge;
    for(let i=0;i<atoms.length;i++){
      const a=atoms[i],z=elements.indexOf(a?.el);
      check(z>0&&[a.x,a.y,a.z].every(x=>Number.isFinite(x)&&Math.abs(x)<=10000),
        '元素と原子座標を確認してください。座標は ±10,000 Å 以内です。');
      for(let j=0;j<i;j++){
        const b=atoms[j];
        check(Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z)>=.1,'距離が 0.1 Å 未満の原子対があります。');
      }
      electrons+=z;
    }
    check(electrons>=0,'電子数が負になっています。');
    m.multiplicity=m.multiplicity??(1+electrons%2);
    check(Number.isInteger(m.multiplicity)&&m.multiplicity>=1&&m.multiplicity<=electrons+1&&
      (electrons-m.multiplicity+1)%2===0,'電荷とスピン多重度が一致しません。');
    if(m.links!=null)m.links=topology(m.links,atoms.length);
    m.formalCharges=q;
    m.name=title(m.name)||'Molecule';
    m.warnings=m.warnings||warnings;
    return m;
  }
  function stateLine(line,m){
    const a=/^AETHER CHARGE ([+-]?\d+) MULTIPLICITY (\d+)$/i.exec(line.trim());
    if(a){m.charge=+a[1];m.multiplicity=+a[2]}
  }
  const state=m=>'AETHER CHARGE '+m.charge+' MULTIPLICITY '+m.multiplicity;
  const pad=(v,n)=>String(v).padStart(n);
  function coord(v,width,digits){
    const s=v.toFixed(digits);
    check(s.length<=width,'このファイル形式の座標欄に収まりません。分子の位置を調整してください。');
    return s.padStart(width);
  }

  // V2000 fixed columns. M CHG supersedes atom-block charge codes.
  function mol(text,fallback){
    const l=text.split('\n'),counts=l[3]||'';
    check(!/V3000/i.test(counts),'V3000 は未対応です。V2000 形式で保存してください。');
    check(/V2000/i.test(counts),'MOL のヘッダーと V2000 の原子数行を確認してください。');
    const n=int(counts.slice(0,3),1,256),b=int(counts.slice(3,6),0,n*8);
    check(l.length>=n+b+5,'MOL の原子表または結合表が不完全です。');
    const m={name:title(l[0])||fallback,atoms:[],links:[],formalCharges:[],warnings:[]};
    stateLine(l[2],m);
    if(/\b2D\b/i.test(l[1]))warn(m,'2D の座標です。量子化学計算の前に水素と立体構造を確認してください。');
    let i=4;
    for(;i<4+n;i++){
      const row=l[i];
      const [x,y,z]=[0,10,20].map(j=>num(row.slice(j,j+10)));
      const el=element(row.slice(31,34));
      const code=int(row.slice(36,39).trim()||0,0,7);
      m.atoms.push({el,x,y,z});
      m.formalCharges.push([0,3,2,1,0,-1,-2,-3][code]);
      if(code===4)warn(m,'ラジカルを含みます。スピン多重度を確認してください。');
      if(+row.slice(34,36))warn(m,'同位体指定は保持されません。');
    }
    for(;i<4+n+b;i++){
      const row=l[i];
      const a=int(row.slice(0,3),1,n)-1,c=int(row.slice(3,6),1,n)-1,order=int(row.slice(6,9),1,4);
      m.links.push([a,c,order===4?1:order]);
      if(order===4){
        (m.aromatic??=[]).push([a,c]);
        warn(m,'芳香族結合は単線で表示します。');
      }
      if(+row.slice(9,12))warn(m,'くさび線などの立体指定は保持されません。');
    }
    const charged=new Set();
    for(;i<l.length&&!/^M\s+END\s*$/.test(l[i]);i++){
      const tokens=l[i].trim().split(/\s+/);
      if(tokens[0]==='M'&&tokens[1]==='CHG'){
        if(!charged.size)m.formalCharges.fill(0);
        const count=int(tokens[2],1,8);
        check(tokens.length===count*2+3,'M CHG の件数が一致しません。');
        for(let p=0;p<count;p++){
          const a=int(tokens[3+p*2],1,n)-1;
          check(!charged.has(a),'M CHG に同じ原子が複数回記載されています。');
          charged.add(a);
          m.formalCharges[a]=int(tokens[4+p*2],-15,15);
        }
      }else if(tokens[0]==='M'&&tokens[1]==='RAD')warn(m,'ラジカルを含みます。スピン多重度を確認してください。');
      else if(tokens[0]==='M')warn(m,'M CHG 以外の追加指定は保持されません。');
      else check(!l[i].trim(),'未対応の MOL 追加指定があります。');
    }
    check(i<l.length,'M END がありません。');
    const props=Object.create(null);
    for(i++;i<l.length;i++){
      if(!l[i].trim())continue;
      const tag=/^>\s*[^<]*<([^<>\r\n]{1,128})>/.exec(l[i]);
      check(tag,'SDF のデータ項目を確認してください。');
      const value=[];
      while(i+1<l.length&&l[i+1].trim())value.push(l[++i]);
      if(Object.hasOwn(props,tag[1]))warn(m,'同じ名前のデータ項目は末尾の値を保持します。');
      props[tag[1]]=value.join('\n');
    }
    if(Object.keys(props).length)m.properties=props;
    return validate(m);
  }
  function writeMol(m,sdf){
    const n=m.atoms.length,b=m.links.length;
    check(b<=999,'V2000 の結合数は 999 以下です。');
    const lines=[m.name,'  Aether            3D',state(m),
      pad(n,3)+pad(b,3)+'  0  0  0  0            999 V2000'];
    for(const a of m.atoms)lines.push([a.x,a.y,a.z].map(v=>coord(v,10,4)).join('')+
      ' '+a.el.padEnd(3)+' 0  0  0  0  0  0  0  0  0  0  0  0');
    const aromatic=new Set((m.aromatic||[]).map(([a,b])=>pair(a,b)));
    for(const [i,j,k] of m.links)lines.push(pad(i+1,3)+pad(j+1,3)+pad(k===1&&aromatic.has(pair(i,j))?4:k,3)+'  0  0  0  0');
    const charges=m.formalCharges.map((q,j)=>q?pad(j+1,4)+pad(q,4):'').filter(Boolean);
    for(let j=0;j<charges.length;j+=8){
      const block=charges.slice(j,j+8);
      lines.push('M  CHG'+pad(block.length,3)+block.join(''));
    }
    lines.push('M  END');
    if(sdf){
      for(const [tag,value] of Object.entries(m.properties||{})){
        check(/^[^<>\x00-\x1f]{1,128}$/.test(tag)&&typeof value==='string'&&!/[\r\0]|\n\s*\n|^\${4}\s*$/m.test(value),
          'SDF データの項目名と値を確認してください。');
        lines.push('>  <'+tag+'>',value,'');
      }
      lines.push('$$$$');
    }
    return lines.join('\n')+'\n';
  }

  // PDB atom serials may be sparse. Treat alternate conformers separately
  // from MODEL/ENDMDL frames. Resolve connections from serials, not row order.
  function chargeCode(s){
    s=s.trim();
    if(!s||s==='.'||s==='?')return 0;
    if(/^\d+[+-]$/.test(s))s=s.slice(-1)+s.slice(0,-1);
    return int(s,-15,15);
  }
  function pdb(text,fallback){
    const models=[],common=[],metadata={};
    const frame=()=>({rows:[],links:[]});
    let current=frame(),inModel=false,hasModels=false,noBonds=false,name='';
    for(const line of text.split('\n')){
      const tag=line.slice(0,6).trim();
      if(tag==='TITLE'&&!name)name=title(line.slice(10,80));
      if(tag==='REMARK'&&line.startsWith('REMARK 999 '))stateLine(line.slice(11),metadata);
      if(line.trimEnd()==='REMARK 999 AETHER NO BONDS')noBonds=true;
      if(tag==='MODEL'){
        check(!inModel&&!current.rows.length,'MODEL の開始位置が不正です。');
        inModel=hasModels=true;
      }else if(tag==='ENDMDL'){
        check(inModel&&current.rows.length,'空の MODEL または不正な ENDMDL です。');
        models.push(current);current=frame();inModel=false;
      }else if(tag==='ATOM'||tag==='HETATM'){
        check(!hasModels||inModel,'MODEL の外側に原子座標があります。');
        check(current.rows.length<1024,'1 構造に対して原子行が多すぎます。');
        current.rows.push(line);
      }else if(tag==='CONECT'){
        const links=inModel?current.links:common;
        check(links.length<4096,'CONECT が多すぎます。');
        links.push(line);
      }
      check(models.length<=256,'構造数は 256 以下です。');
    }
    check(!inModel,'ENDMDL がありません。');
    if(current.rows.length)models.push(current);
    check(models.length,'ATOM または HETATM がありません。');
    return models.map((data,index)=>{
      const m={...metadata,name:(name||fallback)+(models.length>1?' '+(index+1):''),atoms:[],formalCharges:[],warnings:[]};
      const ids=new Map(),alternate=new Map();
      for(const line of data.rows){
        const id=int(line.slice(6,11),1,99999);
        check(!ids.has(id),'PDB の原子番号が重複しています。');
        const alt=line.slice(16,17).trim(),key=line.slice(12,16)+line.slice(17,27);
        const previous=alt&&alternate.get(key);
        const i=previous?previous.i:m.atoms.length;
        ids.set(id,i);
        if(alt){
          warn(m,'代替位置は A を優先し、1 箇所だけを選択しました。');
          if(previous&&(previous.alt==='A'||alt!=='A'))continue;
          alternate.set(key,{i,alt});
        }
        const label=line.slice(12,16);
        const guess=/^[\s\d]/.test(label)?label.replace(/^[\s\d]+/,'').slice(0,1):label.match(/^[a-z]{1,2}/i)?.[0];
        const symbol=line.slice(76,78).trim();
        if(!symbol)warn(m,'元素欄が空の原子は原子名から推定しました。');
        const el=element(symbol||guess);
        const [x,y,z]=[30,38,46].map(start=>num(line.slice(start,start+8)));
        m.atoms[i]={el,x,y,z};m.formalCharges[i]=chargeCode(line.slice(78,80));
      }
      const directed=new Map(),links=new Map();
      for(const line of [...data.links,...common]){
        const serial=int(line.slice(6,11),1,99999),a=ids.get(serial);
        check(a!=null,'CONECT に存在しない原子番号があります。');
        for(let pos=11;pos<31;pos+=5){
          const token=line.slice(pos,pos+5).trim();
          if(!token)continue;
          const b=ids.get(int(token,1,99999));
          check(b!=null&&b!==a,'CONECT の結合先が不正です。');
          const key=a*256+b,count=(directed.get(key)||0)+1;
          directed.set(key,count);
          const id=pair(a,b);
          if(!links.has(id))links.set(id,[Math.min(a,b),Math.max(a,b),1]);
          links.get(id)[2]=Math.max(links.get(id)[2],count);
        }
      }
      if(links.size||noBonds)m.links=[...links.values()];
      else warn(m,'CONECT がないため、結合は原子間距離から推定します。');
      return validate(m);
    });
  }
  function writePdb(m){
    const lines=['TITLE     '+m.name,'REMARK 999 '+state(m)];
    if(!m.links.length)lines.push('REMARK 999 AETHER NO BONDS');
    const edges=m.atoms.map(()=>[]);
    for(const [i,j,k] of m.links)for(let n=0;n<k;n++){edges[i].push(j+1);edges[j].push(i+1)}
    m.atoms.forEach((a,i)=>{
      const q=m.formalCharges[i];
      check(Math.abs(q)<=9,'PDB の原子電荷欄は 1 桁です。');
      const serial=pad(i+1,5);
      const symbol=a.el.toUpperCase();
      const name=(symbol.length===1?' ':'')+symbol+(i+1).toString(36).toUpperCase();
      lines.push('HETATM'+serial+' '+name.padEnd(4)+' LIG A   1    '+
        [a.x,a.y,a.z].map(v=>coord(v,8,3)).join('')+'  1.00  0.00          '+symbol.padStart(2)+
        (q?Math.abs(q)+(q<0?'-':'+'):'  '));
    });
    edges.forEach((targets,i)=>{
      for(let j=0;j<targets.length;j+=4)lines.push('CONECT'+pad(i+1,5)+targets.slice(j,j+4).map(v=>pad(v,5)).join(''));
    });
    return lines.concat('END','').join('\n');
  }

  // CIF 1.x lexer. Quoted and semicolon fields are values even when they
  // contain a reserved word. Dot-delimited mmCIF names are accepted too.
  function cifTokens(text){
    const rows=text.split('\n'),out=[];
    function push(v,quoted=false){
      check(out.length<500000,'CIF の項目数が上限を超えています。');
      out.push({v,key:quoted?'':v.startsWith('_')?v.toLowerCase().replaceAll('.','_'):v.toLowerCase()});
    }
    for(let n=0;n<rows.length;n++){
      const row=rows[n];
      if(row.startsWith(';')){
        const block=[row.slice(1)];
        while(++n<rows.length&&!rows[n].startsWith(';'))block.push(rows[n]);
        check(n<rows.length,'CIF の複数行テキストが閉じていません。');
        push(block.join('\n'),true);continue;
      }
      let i=0;
      while(i<row.length){
        if(/\s/.test(row[i])){i++;continue}
        if(row[i]==='#')break;
        const start=i,quote=row[i++];
        if(quote==="'"||quote==='"'){
          while(i<row.length&&(row[i]!==quote||(i+1<row.length&&!/\s/.test(row[i+1]))))i++;
          check(i<row.length,'CIF の引用符が閉じていません。');
          push(row.slice(start+1,i++),true);
        }else{
          while(i<row.length&&!/\s/.test(row[i]))i++;
          push(row.slice(start,i));
        }
      }
    }
    return out;
  }
  const cifNumber=s=>num(String(s).replace(/\(\d+\)(?=(?:[Ee][+-]?\d+)?$)/,''));
  function lattice(tags){
    const [a,b,c]=['a','b','c'].map(k=>cifNumber(tags.get('_cell_length_'+k)));
    const [alpha,beta,gamma]=['alpha','beta','gamma'].map(k=>cifNumber(tags.get('_cell_angle_'+k))*Math.PI/180);
    check([a,b,c].every(v=>v>0)&&[alpha,beta,gamma].every(v=>v>0&&v<Math.PI),'CIF の格子定数を確認してください。');
    const ca=Math.cos(alpha),cb=Math.cos(beta),cg=Math.cos(gamma),sg=Math.sin(gamma);
    const cy=(ca-cb*cg)/sg,cz=Math.sqrt(1-cb*cb-cy*cy);
    check(cz>1e-8&&sg>1e-8,'格子の体積がゼロまたは格子角が不正です。');
    return [[a,0,0],[b*cg,b*sg,0],[c*cb,c*cy,c*cz]];
  }
  function cif(text,fallback){
    const tokens=cifTokens(text),records=[];
    const reserved=t=>t&&/^(?:_|loop_$|stop_$|data_|save_|global_$)/.test(t.key);
    let current={tags:new Map()},i=0;
    function flush(){
      if(!current.rows)return;
      const {tags,rows}=current;
      const models=new Map();
      const frac=!Object.hasOwn(rows[0],'_atom_site_cartn_x');
      const cell=frac?lattice(tags):undefined;
      for(const row of rows){
        const id=row._atom_site_pdbx_pdb_model_num||'1';
        if(!models.has(id)){
          const name=title(tags.get('_chemical_name_common'))||title(current.name)||fallback;
          models.set(id,{name,atoms:[],formalCharges:[],warnings:[],cell});
          check(models.size+records.length<=256,'構造数は 256 以下です。');
        }
        const m=models.get(id);
        const alt=row._atom_site_label_alt_id;
        if(alt&&!['?','.','A','1'].includes(alt)){warn(m,'代替位置の一部を省略しました。');continue}
        const occ=row._atom_site_occupancy;
        if(occ&&!['?','.'].includes(occ)&&cifNumber(occ)!==1){
          warn(m,'部分占有を含みます。占有率は計算に反映しません。');
          if(cifNumber(occ)===0)continue;
        }
        const symbol=row._atom_site_type_symbol||row._atom_site_label||row._atom_site_label_atom_id;
        if(!row._atom_site_type_symbol)warn(m,'元素記号は原子名から推定しました。');
        if(row._atom_site_charge||/[+-]/.test(row._atom_site_type_symbol||''))warn(m,'pdbx_formal_charge 以外の原子電荷は計算に反映しません。分子電荷を確認してください。');
        const el=element(symbol?.match(/^[a-z]{1,2}/i)?.[0]);
        const raw=['x','y','z'].map(k=>cifNumber(row[(frac?'_atom_site_fract_':'_atom_site_cartn_')+k]));
        const [x,y,z]=frac?[0,1,2].map(j=>sum(raw.map((v,i)=>v*cell[i][j]))):raw;
        m.atoms.push({el,x,y,z});
        check(m.atoms.length<=256,'CIF の各構造は 256 原子までです。');
        m.formalCharges.push(chargeCode(row._atom_site_pdbx_formal_charge||''));
        if(frac)warn(m,'記載された分率座標を Å に変換しました。対称操作と周期境界は適用していません。');
      }
      for(const [id,m] of models){
        if(models.size>1)m.name+=' '+id;
        records.push(validate(m));
      }
    }
    while(i<tokens.length){
      const t=tokens[i++];
      if(t.key.startsWith('data_')){
        flush();current={name:t.v.slice(5),tags:new Map()};
      }else if(t.key==='loop_'){
        const keys=[];
        while(tokens[i]?.key.startsWith('_'))keys.push(tokens[i++].key);
        check(keys.length>0&&new Set(keys).size===keys.length,'CIF の loop_ 見出しを確認してください。');
        const start=i;
        while(i<tokens.length&&!reserved(tokens[i]))i++;
        check(i>start&&(i-start)%keys.length===0,'CIF の loop_ の列数とデータが一致しません。');
        if(keys.includes('_atom_site_cartn_x')||keys.includes('_atom_site_fract_x')){
          check(!current.rows,'同じ CIF ブロックに複数の座標表があります。');
          current.rows=[];
          for(let j=start;j<i;j+=keys.length){
            const row=Object.create(null);
            keys.forEach((key,k)=>row[key]=tokens[j+k].v);
            current.rows.push(row);
          }
        }
      }else if(t.key.startsWith('_')){
        check(i<tokens.length&&!reserved(tokens[i]),'CIF の項目に値がありません。');
        current.tags.set(t.key,tokens[i++].v);
      }else check(t.key==='stop_','未対応の CIF ファイル構造です。');
    }
    flush();
    check(records.length,'CIF の atom_site 座標表がありません。');
    return records;
  }

  function zmat(text,fallback,fixed=new Map()){
    const m={name:fallback,atoms:[],warnings:[]},lines=[],vars=new Map(),labels=new Map(),positions=[];
    for(const row of text.split('\n')){
      check(row.length<=4096,'Z-matrix の行が長すぎます。');
      const s=row.split(/[#!]/,1)[0].trim().replace(/,/g,' ');
      if(!s||/^(?:variables?|constants?|zmat(?:rix)?):?$/i.test(s))continue;
      const val=/^([a-z]\w*)(?:\s*=\s*|\s+)(\S+)$/i.exec(s);
      if(val&&number.test(val[2])){
        const key=val[1].toUpperCase();
        check(!vars.has(key),'変数が重複しています。');
        vars.set(key,num(val[2]));
      }else lines.push(s.split(/\s+/));
      check(lines.length<=513&&vars.size<=1536,'Z-matrix の行数または変数が多すぎます。');
    }
    if(lines[0]?.length===2&&/^[+-]?\d+$/.test(lines[0][0])){
      const [q,s]=lines.shift();m.charge=int(q,-512,512);m.multiplicity=int(s,1,1024);
    }
    check(lines.length&&lines.length<=512,'Z-matrix の原子行を確認してください。');
    const add=(a,b)=>a.map((v,i)=>v+b[i]),sub=(a,b)=>a.map((v,i)=>v-b[i]);
    const mul=(a,k)=>a.map(v=>v*k),dot=(a,b)=>sum(a.map((v,i)=>v*b[i]));
    function unit(v){
      const len=Math.hypot(...v);
      check(len>1e-10,'Z-matrix の参照点が重なるか、一直線上にあります。');
      return mul(v,1/len);
    }
    function value(s){
      if(number.test(s))return num(s);
      const x=vars.get(s.replace(/^[+-]/,'').toUpperCase());
      check(x!==undefined,'Z-matrix の変数が未定義です。数式の実行には対応しません。');
      return s.startsWith('-')?-x:x;
    }
    function ref(s){
      const index=/^\d+$/.test(s)?+s-1:labels.get(s.toUpperCase());
      check(Number.isInteger(index)&&index>=0&&index<positions.length,'前の行の原子番号または一意なラベルを指定してください。');
      return index;
    }
    lines.forEach((row,i)=>{
      check(row.length===(fixed.has(i)?1:1+2*Math.min(i,3)),'Z-matrix の '+(i+1)+' 行目の項目数が不正です。');
      const atom=row[0].match(/^([a-z]{1,2})\d*$/i);
      check(atom,'Z-matrix の原子ラベルが不正です。');
      let point=fixed.get(i)||[0,0,0];
      if(i&&!fixed.has(i)){
        const idx=ref(row[1]),a=positions[idx],r=value(row[2]);
        check(r>0&&r<=20000,'結合長は正の Å 単位の値を指定してください。');
        let direction=[1,0,0];
        if(i>=2){
          const j=ref(row[3]),b=positions[j],angle=value(row[4]);
          check(angle>=0&&angle<=180,'結合角を 0〜180 度で指定してください。');
          const u=unit(sub(b,a));
          let axis=Math.abs(u[1])<.9?[0,1,0]:[0,0,1],phi=0;
          if(i>=3){
            const k=ref(row[5]);
            check(k!==idx&&k!==j,'二面角には異なる参照点を指定してください。');
            axis=sub(positions[k],b);
            phi=value(row[6])*Math.PI/180;
          }
          const v=unit(sub(axis,mul(u,dot(axis,u))));
          const w=[u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];
          const theta=angle*Math.PI/180;
          const radial=sub(mul(v,Math.cos(phi)),mul(w,Math.sin(phi)));
          direction=add(mul(u,Math.cos(theta)),mul(radial,Math.sin(theta)));
        }
        point=add(a,mul(direction,r));
      }
      positions.push(point);
      const tag=row[0].toUpperCase();
      labels.set(tag,labels.has(tag)?-1:i);
      if(atom[1].toUpperCase()==='X'){warn(m,'ダミー点 X は座標の変換だけに使いました。');return}
      const [x,y,z]=point;
      m.atoms.push({el:element(atom[1]),x,y,z});
    });
    return validate(m);
  }

  function orcaCoordinates(data,notation,scale=1){
    check(Array.isArray(data)&&data.length>0&&data.length<=512&&Number.isFinite(scale)&&scale>0,'Z-matrix: invalid size or scale.');
    if(notation==='gzmt'){
      check(scale===1,'Use Å for GZMT preview.');
      return zmat(data.join('\n'),'GZMT');
    }
    const fixed=new Map();
    const rows=data.map((line,i)=>{
      const row=line.trim().split(/[\s,]+/);
      check(row.length===7,'Z-matrix: expected element, three references and three values.');
      const [a,b,c]=row.slice(1,4).map(s=>int(s,0,512));
      const [r,t,p]=row.slice(4).map(num);
      if(i===0&&a===1&&b===1&&c===1||i>0&&!a&&!b&&!c){
        fixed.set(i,[r*scale,t*scale,p*scale]);
        return row[0];
      }
      check((i>=1?a>0&&a<=i:a===0)&&(i>=2?b>0&&b<=i:b===0)&&(i>=3?c>0&&c<=i:c===0),
        'Z-matrix: each reference must point to an earlier row.');
      return [row[0],a,r*scale,b,t,c,p].slice(0,1+2*Math.min(i,3)).join(' ');
    });
    return zmat(rows.join('\n'),'ORCA internal coordinates',fixed);
  }
  function mol2(source,fallback){
    const chunks=source.split(/^[ \t]*@<TRIPOS>MOLECULE[ \t]*\n/im);
    check(chunks.length>1&&chunks.length<=257,'MOL2 requires 1–256 molecule records.');
    return chunks.slice(1).map((text,k)=>{
      const sections={head:[]};let key='head';
      for(const raw of text.split('\n')){
        const line=raw.trim();
        if(!line||line.startsWith('#'))continue;
        const tag=/^@<TRIPOS>([a-z_]+)$/i.exec(line);
        if(tag){key=tag[1].toUpperCase();check(!Object.hasOwn(sections,key),'Duplicate MOL2 section.');sections[key]=[]}
        else sections[key].push(line);
      }
      const head=sections.head;
      check(head.length>=4,'Incomplete MOL2 molecule header.');
      const counts=head[1].split(/\s+/),n=int(counts[0],1,256),b=int(counts[1],0,n*8);
      check(sections.ATOM?.length===n&&(sections.BOND?.length||0)===b,'MOL2 record counts do not match.');
      const atoms=[],links=[],index=new Map(),aromatic=[],amides=[],types=[],charges=[],serials=new Set();
      const m={name:title(head[0])||fallback+' '+(k+1),atoms,links,aromatic,amides,mol2Types:types,warnings:[]};
      for(const row of sections.ATOM){
        const [id,name,x,y,z,type,,,q]=row.split(/\s+/);
        const serial=int(id,1,1e9);
        check(name&&type&&!index.has(serial)&&/^[A-Za-z]{1,2}(?:\.[a-z0-9]+)?$/i.test(type),'Invalid or duplicate MOL2 atom.');
        const el=element(type.split('.')[0]);index.set(serial,atoms.length);
        atoms.push({el,x:num(x),y:num(y),z:num(z)});types.push(type);
        if(q!=null)charges.push(num(q));
      }
      for(const row of sections.BOND||[]){
        const [serial,from,to,kind]=row.split(/\s+/);
        const a=index.get(int(from,1,1e9)),c=index.get(int(to,1,1e9));
        const s=int(serial,1,1e9);
        check(!serials.has(s)&&/^(?:1|2|3|ar|am)$/i.test(kind),'Unsupported or duplicate MOL2 bond.');
        serials.add(s);
        if(kind.toLowerCase()==='ar')aromatic.push([a,c]);
        if(kind.toLowerCase()==='am')amides.push([a,c]);
        links.push([a,c,Number(kind)||1]);
      }
      const explicit=head.find(s=>/^AETHER CHARGE /.test(s));
      if(explicit)stateLine(explicit,m);
      if(!/^NO_CHARGES$/i.test(head[3])){
        check(charges.length===n,'Expected a partial charge for each MOL2 atom.');
        m.partialCharges=charges;
        const net=sum(charges);
        if(!explicit&&Math.abs(net-Math.round(net))<.005)m.charge=Math.round(net);
        warn(m,'MOL2 partial charges are metadata. Check total charge and spin before calculation.');
      }
      if(aromatic.length)warn(m,'芳香族結合は単線で表示します。');
      return validate(m);
    });
  }
  function writeMol2(m){
    const n=m.atoms.length,b=m.links.length;
    const q=m.partialCharges;
    check(!q||Array.isArray(q)&&q.length===n&&q.every(Number.isFinite),'Invalid MOL2 partial charges.');
    const ar=new Set((m.aromatic||[]).map(([a,b])=>pair(a,b)));
    const am=new Set((m.amides||[]).map(([a,b])=>pair(a,b)));
    const rows=['@<TRIPOS>MOLECULE',/^[@#]/.test(m.name)?'Aether '+m.name:m.name,n+' '+b+' 0 0 0','SMALL',
      q?'USER_CHARGES':'NO_CHARGES','****',state(m),'@<TRIPOS>ATOM'];
    m.atoms.forEach((a,i)=>{
      const type=m.mol2Types?.[i]||a.el;
      check(typeof type==='string'&&/^[A-Za-z]{1,2}(?:\.[a-z0-9]+)?$/i.test(type)&&element(type.split('.')[0])===a.el,
        'Inconsistent MOL2 atom types. Check the edited geometry.');
      rows.push([i+1,a.el+(i+1),a.x,a.y,a.z,type,1,'MOL',q?.[i]??0].join(' '));
    });
    rows.push('@<TRIPOS>BOND');
    m.links.forEach(([a,c,order],i)=>{
      rows.push([i+1,a+1,c+1,ar.has(pair(a,c))?'ar':am.has(pair(a,c))?'am':order].join(' '));
    });
    return rows.join('\n')+'\n';
  }
  function rxn(source,fallback){
    const chunks=source.split(/^\$MOL[ \t]*\n/m),header=chunks.shift().split('\n');
    check(header[0].trim()==='$RXN'&&header.length>=5,'Expected an MDL RXN V2000 header.');
    const counts=header[4];
    const n=int(counts.slice(0,3),1,255),p=int(counts.slice(3,6),1,255),a=int(counts.slice(6,9).trim()||0,0,254);
    check(n+p+a===chunks.length&&chunks.length<=256,'RXN component counts do not match.');
    const roles=['reactant','product','agent'];
    return chunks.map((text,i)=>{
      const m=mol(text,fallback+' '+(i+1));
      m.reactionRole=roles[i<n?0:i<n+p?1:2];m.reactionName=title(header[1])||fallback;
      const lines=text.split('\n');
      m.atomMap=m.atoms.map((_,j)=>int(lines[4+j].slice(60,63).trim()||0,0,999));
      return m;
    });
  }
  function writeRxn(records){
    check(Array.isArray(records)&&records.length>=2&&records.length<=256,'RXN requires reactants and products.');
    const groups=['reactant','product','agent'].map(role=>records.filter(m=>m.reactionRole===role));
    check(groups[0].length&&groups[1].length&&sum(groups.map(g=>g.length))===records.length,'Missing RXN component role.');
    const rows=['$RXN',title(records[0].reactionName)||'Aether','  Aether','',groups.map(g=>pad(g.length,3)).join('')];
    for(const m of groups.flat()){
      const lines=write(m,'mol').trimEnd().split('\n');
      check(!m.atomMap||m.atomMap.length===m.atoms.length,'RXN atom mapping count differs.');
      m.atomMap?.forEach((k,i)=>{
        const s=lines[4+i].padEnd(69);lines[4+i]=s.slice(0,60)+pad(int(k,0,999),3)+s.slice(63);
      });
      rows.push('$MOL',...lines);
    }
    return rows.join('\n')+'\n';
  }
  function read(text,filename=''){
    check(typeof text==='string'&&text.length<=16*1024*1024&&text.trim()&&!text.includes('\0'),
      '16 Mi 文字以下の構造テキストを指定してください。');
    const source=text.replace(/^\uFEFF/,'').replace(/\r\n?/g,'\n');
    const fallback=title(String(filename).split(/[\\/]/).at(-1).replace(/\.[^.]+$/,''))||'Molecule';
    if(/\.mol2$/i.test(filename)||/^@<TRIPOS>MOLECULE/im.test(source))return mol2(source,fallback);
    if(/\.rxn$/i.test(filename)||/^\$RXN\b/.test(source))return rxn(source,fallback);
    if(/\.(?:mol|sdf)$/i.test(filename)||(!filename&&/V[23]000/.test(source.split('\n',4)[3]||''))){
      const records=source.split(/^\${4}[ \t]*(?:\n|$)/m);
      if(!records.at(-1).trim())records.pop();
      check(records.length&&records.length<=256,'MOL / SDF の構造数は 1〜256 個です。');
      return records.map((s,i)=>mol(s,fallback+(records.length>1?' '+(i+1):'')));
    }
    if(/\.pdb$/i.test(filename)||(!filename&&/^(?:HETATM|ATOM  )/m.test(source)))return pdb(source,fallback);
    if(/\.(?:cif|mmcif)$/i.test(filename)||(!filename&&/^data_/im.test(source)))return cif(source,fallback);
    if(/\.zmat$/i.test(filename))return [zmat(source,fallback)];
    throw Error('MOL、SDF、PDB、CIF、ZMAT のファイルを選んでください。');
  }
  function write(m,format){
    if(format==='rxn')return writeRxn(m);
    check(['mol','sdf','pdb','mol2'].includes(format),'MOL、MOL2、SDF、PDB の形式を指定してください。');
    if(Array.isArray(m)){
      check(['sdf','mol2'].includes(format)&&m.length>=1&&m.length<=256,'複数の構造は SDF または MOL2 で保存してください。');
      return m.map(record=>write(record,format)).join('');
    }
    const clean=validate({...m});
    if(!clean.links){
      const links=globalThis.Builder?.prepare(clean)?.links??globalThis.Molecule?.bonds(clean.atoms)??[];
      clean.links=topology(links,clean.atoms.length);
    }
    if(clean.name==='$$$$')clean.name='Molecule';
    return format==='mol2'?writeMol2(clean):format==='pdb'?writePdb(clean):writeMol(clean,format==='sdf');
  }
  globalThis.Structures=Object.freeze({read,write,orcaCoordinates});
})();
