// Real Cartesian and pure S through G Gaussian wavefunctions. See docs/wave.md.
;(() => {
  'use strict';
  const BOHR=.529177210544;
  const elements=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const fields=s=>s.trim().split(/\s+/);
  const check=(ok,message)=>{if(!ok)throw Error(message)};
  const range=(n,f)=>Array.from({length:n},(_,i)=>f(i));
  const sum=a=>a.reduce((x,y)=>x+y,0);
  const primitive=(a,l)=>(2*a/Math.PI)**.75*(4*a)**(l/2);
  const HIGH='Supported shells: S, P, SP, D, F, G. For higher shells use Cube.';
  function real(s) {
    const n=typeof s==='string' && /^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?$/.test(s)
      ?Number(s.replace(/[dD]/,'e')):NaN;
    check(Number.isFinite(n),'入力の数値が不正です。テキスト形式の波動関数を確認してください。');
    return n;
  }
  function integer(s) {
    const n=real(s);
    check(Number.isSafeInteger(n),'原子番号、個数、添字には整数が必要です。');
    return n;
  }
  function validateAtoms(atoms) {
    check(Array.isArray(atoms)&&atoms.length>0&&atoms.length<=256,'原子数は 1〜256 に対応しています。');
    atoms.forEach((a,i)=>{
      check(elements.indexOf(a?.el)>0 && [a.x,a.y,a.z].every(x=>Number.isFinite(x)&&Math.abs(x)<=1e4),
        '元素は H〜Ar に対応しています。ゴースト原子や不正な座標は扱えません。');
      for(let j=0;j<i;j++){
        const b=atoms[j];
        check(Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z)>=.1,'原子間距離が 0.1 Å 未満です。座標単位を確認してください。');
      }
    });
  }
  function xyz(a){return [a.x/BOHR,a.y/BOHR,a.z/BOHR]}
  // Real solid harmonics use the Gaussian/Molden 0,+1,-1,... convention.
  // Rows are [coefficient, x power, y power, z power]. Moment normalization
  // leaves the radial factor N_s(a)*(4a)^(l/2) common to the entire shell.
  const cartesian={2:'xx yy zz xy xz yz',3:'xxx yyy zzz xyy xxy xxz xzz yzz yyz xyz',
    4:'xxxx yyyy zzzz xxxy xxxz xyyy yyyz xzzz yzzz xxyy xxzz yyzz xxyz xyyz xyzz'};
  const fchkG='zzzz yzzz yyzz yyyz yyyy xzzz xyzz xyyz xyyy xxzz xxyz xxyy xxxz xxxy xxxx'.split(' ');
  const fact=n=>n<2?1:n*fact(n-1);
  const moment=n=>n===0?1:n%2?0:(n-1)*moment(n-2);
  function normalize(terms){
    let s=0;
    for(const [u,a,b,c] of terms)for(const [v,x,y,z] of terms)
      s+=u*v*moment(a+x)*moment(b+y)*moment(c+z);
    check(s>0,'Invalid angular normalization');
    return terms.map(([k,...powers])=>[k/Math.sqrt(s),...powers]);
  }
  function solid(l,m,sine){
    // Rodrigues expansion of r^l P_l^m(z/r), without Condon–Shortley phase.
    const poly=new Map();
    for(let k=0;2*k<=l-m;k++){
      const a=(-1)**k*fact(2*l-2*k)/(fact(k)*fact(l-k)*fact(l-2*k-m));
      for(let j=+sine;j<=m;j+=2)for(let u=0;u<=k;u++)for(let v=0;v<=k-u;v++){
        const c=a*(-1)**Math.floor(j/2)*fact(m)/fact(j)/fact(m-j)*fact(k)/fact(u)/fact(v)/fact(k-u-v);
        const key=[m-j+2*u,j+2*v,l-m-2*(u+v)].join(',');
        poly.set(key,(poly.get(key)||0)+c);
      }
    }
    return normalize([...poly].filter(([,c])=>c).map(([key,c])=>[c,...key.split(',').map(Number)]));
  }
  function angular(l,pure){
    if(pure)return range(2*l+1,i=>{
      const m=Math.ceil(i/2),negative=i>0&&i%2===0;
      return {terms:solid(l,m,negative),suffix:(m?negative?'-':'+':'')+m};
    });
    return cartesian[l].split(' ').map(suffix=>({suffix,terms:normalize([[1,...[...'xyz'].map(ch=>suffix.split(ch).length-1)]])}));
  }
  function basisBuilder(atoms,orca=false,fchk=false) {
    const basis=[],indices=atoms.map(()=>[0,1,2,3,4]),permutation=[],sign=[];
    function shell(atom,l,alpha,coefficients,pure=false) {
      check(atoms[atom] && Number.isInteger(atom),'殻の中心原子が不正です。');
      check(alpha.length>0 && alpha.length<=128 && alpha.every(a=>Number.isFinite(a)&&a>0) &&
        alpha.length===coefficients.length && coefficients.every(Number.isFinite),'プリミティブの指数、係数、個数を確認してください。');
      const d=coefficients.map((c,i)=>orca?c/primitive(alpha[i],l):c);
      let norm=0;
      for(let i=0;i<alpha.length;i++)for(let j=0;j<alpha.length;j++){
        const a=alpha[i],b=alpha[j];
        norm+=d[i]*d[j]*(2*Math.sqrt(a*b)/(a+b))**(l+1.5);
      }
      check(Number.isFinite(norm)&&norm>1e-20,'基底関数の縮約係数を規格化できません。');
      const w=d.map((v,i)=>v*primitive(alpha[i],l)/Math.sqrt(norm));
      check(w.every(Number.isFinite),'基底関数の重みが有限値ではありません。');
      const r=xyz(atoms[atom]),num=++indices[atom][l],start=basis.length;
      if(l<=1)for(const axis of l?[0,1,2]:[-1]){
        permutation.push(basis.length);sign.push(1);
        basis.push({atom,r,axis,alpha,w,label:num+(l?'p'+'xyz'[axis]:'s')});
      }
      else for(const [component,{terms,suffix}] of angular(l,pure).entries()){
        const label=num+'spdfg'[l]+suffix;
        permutation.push(fchk&&l===4&&!pure?start+fchkG.indexOf(suffix):basis.length);
        sign.push(orca&&pure&&component>=5?-1:1);
        basis.push({atom,r,axis:-2,alpha,w,l,pure,component,terms,label});
      }
      check(basis.length<=1024,'読み込める基底関数は 1024 個までです。');
    }
    const convert=raw=>permutation.map((j,i)=>sign[i]*raw[j]);
    return {basis,shell,convert};
  }
  function checkOrbital(o,n) {
    check(Number.isFinite(o.energy) && Number.isFinite(o.occupation) && o.occupation>=0 && o.occupation<=2 &&
      o.coefficients?.length===n && o.coefficients.every(Number.isFinite) && o.coefficients.some(v=>v!==0),
      '軌道エネルギー、占有数、係数の値または個数が不正です。');
  }
  function finish({name,atoms,charge,multiplicity,energy,method,basisSet,charges=[],basis,orbitals,warnings,source}) {
    check(basis.length && orbitals.length && orbitals.length<=2*basis.length,'軌道数と基底関数の数が一致しません。');
    const electrons=sum(atoms.map(a=>elements.indexOf(a.el)))-charge;
    const nAlpha=(electrons+multiplicity-1)/2, nBeta=electrons-nAlpha;
    check(Number.isInteger(charge)&&Number.isInteger(multiplicity)&&multiplicity>0&&
      Number.isInteger(nAlpha)&&nAlpha<=basis.length&&nBeta>=0&&electrons>0,'電子数、電荷、多重度を確認してください。');
    for(const o of orbitals)checkOrbital(o,basis.length);
    check(Math.abs(sum(orbitals.map(o=>o.occupation))-electrons)<.001,'電子数と軌道占有数が一致しません。');
    const unrestricted=orbitals.some(o=>o.spin==='beta');
    if(unrestricted) {
      check(orbitals.every(o=>o.occupation<=1)&&
        Math.abs(sum(orbitals.filter(o=>o.spin==='alpha').map(o=>o.occupation))-nAlpha)<.001,
        'α・β 軌道の占有数と多重度が一致しません。');
    }
    orbitals.sort((a,b)=>Number(b.occupation>0)-Number(a.occupation>0)||a.energy-b.energy);
    return {m:{name,atoms,charge,multiplicity},source,warnings,result:{
      format:'wave',source,energy,method,basisSet,basis,orbitals,charges,energies:[],
      electrons,nAlpha,nBeta,unrestricted,warnings
    }};
  }

  function fchk(lines,name) {
    const keys=new Set(['number of atoms','charge','multiplicity','number of alpha electrons','number of beta electrons',
      'number of basis functions','number of electrons','atomic numbers','nuclear charges','current cartesian coordinates',
      'shell types','number of primitives per shell','shell to atom map','primitive exponents','contraction coefficients',
      'p(s=p) contraction coefficients','coordinates of each shell','alpha orbital energies','alpha mo coefficients',
      'beta orbital energies','beta mo coefficients','total energy','scf energy','mulliken charges',
      'alpha orbital occupation numbers','beta orbital occupation numbers','alpha orbital occupations','beta orbital occupations',
      'alpha orbital occupancies','beta orbital occupancies','natural orbital occupancies','natural orbital occupations',
      'etran scalars','etran state values','etran spin','etran sym','etran state spin','etran state sym']);
    const fieldsByName=new Map();
    for(let i=0;i<lines.length;i++) {
      const m=lines[i].match(/^([a-z][a-z 0-9()=]{0,42}?)\s+([IR])\s+(?:N=\s*(\d+)|(\S+))\s*$/i);
      if(!m)continue;
      const key=m[1].trim().toLowerCase();
      if(!keys.has(key))continue;
      check(!fieldsByName.has(key),'FCHK のフィールドが重複しています。'+key);
      const parse=m[2].toUpperCase()==='I'?integer:real;
      if(m[3]===undefined){fieldsByName.set(key,parse(m[4]));continue;}
      const count=integer(m[3]),values=[];
      check(count<=1024*1024,'FCHK 配列が大きすぎます。');
      while(i+1<lines.length && values.length<count) {
        const row=lines[++i].trim();
        if(row)for(const value of fields(row))values.push(parse(value));
      }
      check(values.length===count,'FCHK 配列の個数が合いません。'+key);
      fieldsByName.set(key,values);
    }
    const get=k=>fieldsByName.get(k);
    function array(key,count) {
      const v=get(key);
      check(Array.isArray(v)&&v.length>0&&(count==null||v.length===count),'FCHK の必須配列または個数を確認してください。'+key);
      return v;
    }
    const ids=array('atomic numbers',get('number of atoms')), coords=array('current cartesian coordinates',3*ids.length);
    const atoms=ids.map((z,i)=>({el:elements[z],x:coords[i*3]*BOHR,y:coords[i*3+1]*BOHR,z:coords[i*3+2]*BOHR}));
    validateAtoms(atoms);
    if(get('nuclear charges'))check(array('nuclear charges',ids.length).every((z,i)=>Math.abs(z-ids[i])<1e-6),
      '有効内殻ポテンシャルまたは変更された核電荷は未対応です。');
    const types=array('shell types');
    check(types.every(v=>Number.isInteger(v)&&Math.abs(v)<=4),HIGH);
    const count=array('number of primitives per shell',types.length);
    check(count.every(v=>Number.isInteger(v)&&v>0&&v<=128),'各殻のプリミティブ数が不正です。');
    const center=array('shell to atom map',types.length);
    const positions=get('coordinates of each shell')&&array('coordinates of each shell',3*types.length);
    const exponents=array('primitive exponents',sum(count)),coeff=array('contraction coefficients',exponents.length);
    const pcoeff=types.includes(-1)?array('p(s=p) contraction coefficients',exponents.length):null;
    const {basis,shell,convert}=basisBuilder(atoms,false,true);
    let start=0;
    types.forEach((type,i)=>{
      const atom=center[i]-1,end=start+count[i],alpha=exponents.slice(start,end);
      if(positions)check([0,1,2].every(k=>Math.abs(positions[3*i+k]-coords[3*atom+k])<1e-5),
        '原子の位置と異なる中心に置かれた殻は未対応です。');
      shell(atom,type===-1?0:Math.abs(type),alpha,coeff.slice(start,end),type < -1);
      if(type===-1)shell(atom,1,alpha,pcoeff.slice(start,end));
      start=end;
    });
    check(get('number of basis functions')===basis.length,'FCHK の基底関数数と殻の展開が合いません。D 殻などの種類を確認してください。');
    const charge=get('charge'), multiplicity=get('multiplicity'), electrons=sum(ids)-charge;
    const nAlpha=(electrons+multiplicity-1)/2,nBeta=electrons-nAlpha;
    for(const [key,value] of [['number of electrons',electrons],['number of alpha electrons',nAlpha],['number of beta electrons',nBeta]])
      check(get(key)==null || get(key)===value,'FCHK の電子数が一致しません。'+key);
    const split=get('beta mo coefficients')!=null || get('beta orbital energies')!=null;
    const orbitals=[],explicit=[];
    for(const spin of split?['alpha','beta']:['alpha']){
      const eps=array(spin+' orbital energies');
      const coefficients=array(spin+' mo coefficients',basis.length*eps.length);
      const names=[spin+' orbital occupancies',spin+' orbital occupations',spin+' orbital occupation numbers'];
      if(!split)names.push('natural orbital occupancies','natural orbital occupations');
      const key=names.find(k=>fieldsByName.has(k));
      const occ=key?array(key,eps.length):null;
      if(occ)explicit.push(key);
      check(eps.length<=basis.length,'FCHK の軌道数が基底関数数を超えています。');
      eps.forEach((energy,i)=>{
        const occupation=occ?occ[i]:split?+(i<(spin==='alpha'?nAlpha:nBeta)):+(i<nAlpha)+(i<nBeta);
        orbitals.push({energy,occupation,...(split||occupation===1?{spin}:{}),
          coefficients:convert(coefficients.slice(i*basis.length,(i+1)*basis.length))});
      });
    }
    const info=fields(lines[1]||'').map(s=>s.replace(/[^a-z0-9().+*,/-]/gi,'').slice(0,40));
    const method=(info[1]||'FCHK')+(info[2]?' / '+info[2]:'');
    const energy=get('total energy')??get('scf energy')??null,warnings=[];
    check(energy===null||Number.isFinite(energy),'FCHK のエネルギー値が不正です。');
    if(energy===null)warnings.push('全エネルギーが記録されていません。');
    else if(!fieldsByName.has('total energy'))warnings.push('全エネルギーの欄には SCF エネルギーを使用しました。');
    check(!split||explicit.length!==1,'Missing spin-specific orbital occupations.');
    if(!explicit.length&&!split&&nAlpha!==nBeta)warnings.push('共通空間軌道をエネルギー順に二重・一重占有として扱いました。');
    const charges=get('mulliken charges')?array('mulliken charges',atoms.length):[];
    const record=finish({name,atoms,charge,multiplicity,energy,method,basisSet:info[2]||'FCHK',
      basis,orbitals,charges,warnings,source:'fchk'});
    record.result.occupationSource=explicit.join(', ')||'electron counts';
    const transitions=Object.fromEntries([...fieldsByName].filter(([k])=>k.startsWith('etran ')));
    if(Object.keys(transitions).length){
      record.result.etran=transitions;
      const values=transitions['etran state values'],spin=transitions['etran spin'],ground=get('scf energy');
      if(Array.isArray(spin)&&spin.length&&Array.isArray(values)&&Number.isFinite(ground)&&
          [16*spin.length,16*spin.length+48+48*atoms.length].includes(values.length)){
        const states=spin.map((s,i)=>{
          const k=16*i,delta=values[k]-ground,energyEV=delta*27.211386245981;
          const transitionDipole=values.slice(k+1,k+4);
          return {state:i+1,spin:s===0?'singlet':s===2?'triplet':'unknown',energyEV,
            wavelengthNM:1239.841984332/energyEV,transitionDipole,
            oscillatorStrength:2*delta*sum(transitionDipole.map(x=>x*x))/3};
        });
        if(states.every(s=>s.energyEV>0&&[s.energyEV,s.oscillatorStrength,s.wavelengthNM].every(Number.isFinite)))
          record.result.excitations=states;
      }
      warnings.push(record.result.excitations?'FCHK ETran transitions available. Configuration amplitudes were not inferred.':
        'FCHK ETran fields retained without inferring a transition model.');
    }
    return record;
  }

  function moldenText(lines,name) {
    const blocks=new Map();
    let current;
    for(const raw of lines){
      const line=raw.trim();
      if(!line || /^[!#;]/.test(line))continue;
      const m=line.match(/^\[([^\]]+)\]\s*(.*)$/);
      if(m){
        const key=m[1].trim().toLowerCase();
        current={label:m[2].trim(),data:[]};
        if(['atoms','gto','mo'].includes(key))check(!blocks.has(key),'重複する Molden セクションです。'+key);
        blocks.set(key,current);
      } else if(current)current.data.push(line);
    }
    for(const key of ['atoms','gto','mo'])check(blocks.get(key)?.data.length,'Molden の ['+key+'] を確認してください。');
    const names=blocks.get('atoms'),units=names.label.replace(/[()]/g,'');
    check(/^(?:angs?(?:troms?)?|a\.?u\.?|bohrs?)$/i.test(units),'[Atoms] には Angs または AU を指定してください。');
    const scale=/^ang/i.test(units)?1:BOHR;
    const atoms=names.data.map((row,i)=>{
      const v=fields(row);
      check(v.length===6 && integer(v[1])===i+1,'[Atoms] は 1 から順番に原子を並べてください。');
      return {el:elements[integer(v[2])],x:real(v[3])*scale,y:real(v[4])*scale,z:real(v[5])*scale};
    });
    validateAtoms(atoms);
    const title=blocks.get('title')?.data[0]||'';
    const orca=/\borca_2mkl\b/i.test(title);
    const {basis,shell,convert}=basisBuilder(atoms,orca);
    const tags=[...blocks.keys()].map(k=>k.replace(/\s/g,''));
    const pure=tags.some(s=>/5d/.test(s));
    const isPure=[false,false,pure,tags.some(s=>/7f/.test(s))||(pure&&!tags.some(s=>/10f/.test(s))),tags.some(s=>/9g/.test(s))];
    for(const [yes,no] of [['5d','6d'],['7f','10f'],['9g','15g']])
      check(!(tags.some(s=>s.includes(yes))&&tags.some(s=>s.includes(no))),'Conflicting Molden angular conventions.');
    let atom=-1;
    const rows=blocks.get('gto').data;
    for(let i=0;i<rows.length;i++){
      const toks=fields(rows[i]);
      if(/^\d+$/.test(toks[0])) {
        check(toks.length<=2 && (toks.length<2||toks[1]==='0'),'[GTO] の中心番号を確認してください。');
        atom=integer(toks[0])-1;
        continue;
      }
      const type=toks[0].toLowerCase();
      check(['s','p','sp','d','f','g'].includes(type),HIGH);
      check(toks.length<=3&&(toks.length<3||real(toks[2])===1),'[GTO] の殻のスケールは 1 のみ対応しています。');
      const count=integer(toks[1]);
      check(count>0&&count<=128&&i+count<rows.length,'[GTO] のプリミティブ数を確認してください。');
      const a=[],s=[],p=[];
      for(let j=0;j<count;j++) {
        const v=fields(rows[++i]).map(real);
        check(v.length===(type==='sp'?3:2),type.toUpperCase()+' 殻 [GTO] の縮約係数が不足または過剰です。');
        a.push(v[0]);s.push(v[1]);p.push(v[2]);
      }
      const l=type==='sp'?0:'spdfg'.indexOf(type);
      shell(atom,l,a,s,isPure[l]);
      if(type==='sp')shell(atom,1,a,p);
    }
    const orbitals=[];
    let mo={},seen=new Set();
    function flush() {
      if(!Object.keys(mo).length)return;
      checkOrbital(mo,basis.length);
      mo.coefficients=convert(mo.coefficients);
      check(orbitals.length<2*basis.length,'[MO] の軌道数が大きすぎます。');
      orbitals.push(mo);mo={};seen=new Set();
    }
    for(const line of blocks.get('mo').data){
      const header=line.match(/^(sym|ene|spin|occup)\s*=\s*(.*)$/i);
      if(header){
        if(seen.size)flush();
        const key=header[1].toLowerCase(), value=header[2].trim();
        if(key==='ene')mo.energy=real(value);
        if(key==='spin'){
          mo.spin=value.toLowerCase();
          check(['alpha','beta'].includes(mo.spin),'Molden のスピン指定を確認してください。');
        }
        if(key==='occup')mo.occupation=real(value);
        continue;
      }
      const pair=fields(line), index=integer(pair[0])-1;
      check(pair.length===2&&index>=0&&index<basis.length&&!seen.has(index),'[MO] の基底関数番号や係数を確認してください。');
      seen.add(index);
      if(!mo.coefficients)mo.coefficients=range(basis.length,()=>0);
      mo.coefficients[index]=real(pair[1]);
    }
    flush();
    const split=orbitals.some(o=>o.spin==='beta');
    const occ=sum(orbitals.map(o=>o.occupation));
    const unpaired=split?sum(orbitals.map(o=>o.spin==='beta'?-o.occupation:o.occupation)):
      orbitals.filter(o=>o.occupation===1).length;
    const own=title.match(/^Aether charge=([+-]?\d+) multiplicity=(\d+)(?: energy=(\S+))?$/i);
    const charge=own?integer(own[1]):sum(atoms.map(a=>elements.indexOf(a.el)))-Math.round(occ);
    const multiplicity=own?integer(own[2]):Math.round(unpaired)+1;
    const energy=own?.[3]?real(own[3]):null;
    const warnings=[];
    if(!own)warnings.push('Molden の軌道占有数から電荷と多重度を推定しました。全占有軌道が含まれるか確認してください。');
    if(energy===null)warnings.push('分子の全エネルギーは記録されていません。');
    for(const o of orbitals) {
      if(!split&&o.occupation!==1)delete o.spin;
      else if(!o.spin)o.spin='alpha';
    }
    return finish({name,atoms,charge,multiplicity,energy,method:orca?'ORCA · Molden':'Molden',
      basisSet:'Molden',basis,orbitals,warnings,source:'molden'});
  }

  function read(text,filename='') {
    check(typeof text==='string' && text.trim() && !text.includes('\0'),'テキストの FCHK または Molden を指定してください。CHK・GBW は先に変換してください。');
    const name=String(filename).split(/[\\/]/).pop().replace(/\.(?:fch[k]?|molden(?:\.input)?)$/i,'').replace(/[<>\x00-\x1f]/g,'').trim().slice(0,64)||'Orbitals';
    const lines=text.replace(/^\uFEFF/,'').split(/\r\n?|\n/);
    if(lines.some(l=>/^\s*\[(?:Molden Format|Atoms)\]/i.test(l)))return moldenText(lines,name);
    if(/\.fchk?$/i.test(filename)||lines.some(l=>/^Number of atoms\s+I\b/i.test(l)))return fchk(lines,name);
    throw Error('FCHK または Molden の波動関数を確認してください。');
  }

  function molden(m,result) {
    const {atoms,charge=0,multiplicity=1}=m;
    validateAtoms(atoms);
    const {basis,orbitals,energy}=result;
    check(basis?.length && orbitals?.length,'軌道係数のある計算結果が必要です。');
    check(Number.isSafeInteger(charge)&&Number.isSafeInteger(multiplicity)&&multiplicity>0,'電荷と多重度を確認してください。');
    const fmt=v=>{check(Number.isFinite(v),'数値が有限ではありません。');return v.toExponential(14).toUpperCase()};
    const rows=['[Molden Format]','[Title]','Aether charge='+charge+' multiplicity='+multiplicity+
      (energy==null?'':' energy='+fmt(energy)),'[Atoms] AU'];
    atoms.forEach((a,i)=>rows.push([a.el,i+1,elements.indexOf(a.el),...xyz(a).map(fmt)].join(' ')));
    const flags=[2,3,4].map(l=>new Set(basis.filter(b=>b.l===l).map(b=>b.pure)));
    check(flags.every(f=>f.size<=1),'Mixed pure and Cartesian functions of the same angular momentum cannot be exported as Molden.');
    if(flags.some(f=>f.size)){
      rows.push('['+(flags[0].has(true)?'5D':'6D')+(flags[1].has(true)?'7F':'10F')+']',flags[2].has(true)?'[9G]':'[15G]');
    }
    rows.push('[GTO]');
    let center=-1;
    for(let i=0;i<basis.length;i++) {
      const b=basis[i],p=b.axis===0,l=b.l??+p;
      check(Number.isInteger(b.atom)&&atoms[b.atom]&&([0,-1].includes(b.axis)||b.axis===-2&&b.component===0&&[2,3,4].includes(l))&&b.alpha?.length===b.w?.length&&b.alpha.length,
        'Expected a complete S through G shell.');
      check(xyz(atoms[b.atom]).every((v,j)=>Math.abs(v-b.r[j])<1e-6),'基底の中心と分子構造が一致しません。');
      if(center!==b.atom) {
        if(center!==-1)rows.push('');
        center=b.atom;
        rows.push((center+1)+' 0');
      }
      if(p)for(const axis of [1,2]){
        const mate=basis[++i];
        check(mate?.atom===b.atom&&mate.axis===axis&&mate.alpha?.length===b.alpha.length&&
          b.alpha.every((a,k)=>a===mate.alpha[k]&&b.w[k]===mate.w[k]),'P 殻は Px、Py、Pz の順に並べてください。');
      }
      if(l>=2)for(let j=1;j<(b.pure?2*l+1:(l+1)*(l+2)/2);j++){
        const mate=basis[++i];
        check(mate?.atom===b.atom&&mate.l===l&&mate.pure===b.pure&&mate.component===j,'Incomplete D/F/G shell.');
      }
      rows.push(' '+'spdfg'[l]+' '+b.alpha.length+' 1.00');
      b.alpha.forEach((a,k)=>rows.push('   '+fmt(a)+'  '+fmt(b.w[k]/primitive(a,l))));
    }
    rows.push('','[MO]');
    const ordered=orbitals.some(o=>o.spin==='beta')?
      [...orbitals.filter(o=>o.spin!=='beta'),...orbitals.filter(o=>o.spin==='beta')]:orbitals;
    for(const o of ordered){
      checkOrbital(o,basis.length);
      rows.push(' Sym= A',' Ene= '+fmt(o.energy),' Spin= '+(o.spin==='beta'?'Beta':'Alpha'),' Occup= '+fmt(o.occupation));
      o.coefficients.forEach((value,k)=>rows.push('  '+(k+1)+'  '+fmt(value)));
    }
    return rows.join('\n')+'\n';
  }
  globalThis.Wave=Object.freeze({read,molden});
})();
