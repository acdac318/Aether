// Geometry is in ångström. Bonds are visual guides, independent of the Hamiltonian.
'use strict';
(() => {
  const elements=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split(' ');
  const radii=[0,.32,.28,1.28,.96,.84,.76,.71,.66,.57,.58,1.66,1.41,1.21,1.11,1.07,1.05,1.02,1.06];
  const colors=['','#ced0d6','#b3f7fa','#b26feb','#79deaa','#f6af83','#737373','#1e45d4','#df100c','#5fcf8b','#89dfe3','#9b6fe2','#82c459','#b88e84','#f18e60','#ef832a','#f1c330','#4ab551','#71c4e9'];
  radii.push(2.03,1.76,1.70,1.60,1.53,1.39,1.39,1.32,1.26,1.24,1.32,1.22,1.22,1.20,1.19,1.20,1.20,1.16,
    2.20,1.95,1.90,1.75,1.64,1.54,1.47,1.46,1.42,1.39,1.45,1.44,1.42,1.39,1.39,1.38,1.39,1.40,
    2.44,2.15,2.07,2.04,2.03,2.01,1.99,1.98,1.98,1.96,1.94,1.92,1.92,1.89,1.90,1.87,1.87,
    1.75,1.70,1.62,1.51,1.44,1.41,1.36,1.36,1.32,1.45,1.46,1.48,1.40,1.50,1.50,2.60,2.21,2.15,2.06,2.00,1.96,1.90,1.87,1.80,1.69,1.68,1.68,1.65,1.67,1.73,1.76,1.61);
  const metalColors={K:'#9766bf',Ca:'#60ab69',Ti:'#7891af',Cr:'#609c95',Mn:'#b277bd',Fe:'#cf633c',Co:'#5575bf',Ni:'#51967c',Cu:'#c77b46',Zn:'#8d96bd',Br:'#9e392a',Pd:'#95a4b5',Ag:'#b1bac8',I:'#8343ad',Pt:'#99a5b4',Au:'#e5af30',Pb:'#667289'};
  for(const el of elements.slice(19))colors.push(metalColors[el]||'#7c96aa');
  const library=[
    ['Ethanol','エタノール','C 0 0 0;C 1.52 0 0;O 2.02 1.333 0;H -0.365 -1.03 0;H -0.365 0.515 0.892;H -0.365 0.515 -0.892;H 1.885 -0.515 0.892;H 1.885 -0.515 -0.892;H 2.98 1.315 0',[-.57,.36,-.47]],
    ['Water','水','O 0 0 0;H -.75716 -.58626 0;H .75716 -.58626 0',[.22,.3,-.14]],
    ['Hydrogen','水素','H -.37 0 0;H .37 0 0',[0,.14,.25]],
    ['Methane','メタン','C 0 0 0;H .629 .629 .629;H .629 -.629 -.629;H -.629 .629 -.629;H -.629 -.629 .629',[.42,-.24,.3]],
    ['Ammonia','アンモニア','N 0 .381 0;H -.81 0 -.468;H .81 0 -.468;H 0 0 .935',[.55,.12,-.13]],
    ['Carbon dioxide','二酸化炭素','O -1.16 0 0;C 0 0 0;O 1.16 0 0',[0,-.3,.25]],
    ['Ethylene','エチレン','C -.669 0 0;C .669 0 0;H -1.233 .929 0;H -1.233 -.929 0;H 1.233 .929 0;H 1.233 -.929 0',[.63,-.32,.23]],
    ['Formaldehyde','ホルムアルデヒド','C 0 0 0;O 1.207 0 0;H -.59 .939 0;H -.59 -.939 0',[.36,.25,.49]],
    ['Hydrogen fluoride','フッ化水素','F 0 0 0;H .917 0 0',[0,.2,-.37]],
    ['Nitrogen','窒素','N -.549 0 0;N .549 0 0',[0,.2,-.27]],
    ['Methanol','メタノール','C 0 0 0;H -.36 1.03 0;H -.36 -.515 .892;H -.36 -.515 -.892;O 1.427 0 0;H 1.737 .910 0',[.72,.3,-.35]],
    ['Benzene','ベンゼン',[1.396,2.478].flatMap((r,j)=>Array.from({length:6},(_,i)=>[j?'H':'C',(r*Math.cos(i*Math.PI/3)).toFixed(7),(r*Math.sin(i*Math.PI/3)).toFixed(7),0].join(' '))).join(';'),[.76,.26,.14]]
  ].map(([name,jp,lines,angle])=>({name,jp,xyz:lines.split(';').join('\n'),angle,atoms:parseXYZ(lines.split(';').join('\n')).atoms,charge:0}));
  function distance(a,b) {return Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z)}
  function nearby(atoms,side,visit){
    const grid=new Map();
    for(const [i,p] of atoms.entries()){
      const x=Math.floor(p.x/side),y=Math.floor(p.y/side),z=Math.floor(p.z/side),indices=[];
      for(let a=x-1;a<=x+1;a++)for(let b=y-1;b<=y+1;b++)for(let c=z-1;c<=z+1;c++){
        const bucket=grid.get(a+','+b+','+c);if(bucket)indices.push(...bucket);
      }
      for(const j of indices.sort((a,b)=>a-b))visit(p,i,atoms[j],j);
      const key=x+','+y+','+z;
      if(!grid.has(key))grid.set(key,[]);
      grid.get(key).push(i);
    }
  }
  function bonds(atoms){
    const out=[],r=atoms.map(a=>radii[elements.indexOf(a.el)]);
    nearby(atoms,2.46*Math.max(...radii),(p,i,q,j)=>{
      if(distance(p,q)<=(r[i]+r[j])*1.23) out.push([j,i]);
    });
    return out;
  }
  function parseXYZ(text){
    const rows=text.replace(/\r/g,'').trim().split('\n');
    const count=/^\d+$/.test(rows[0].trim())?Number(rows.shift()):null;
    const name=count!==null ? (rows.shift()||'').trim().slice(0,64):'';
    const lines=rows.filter(l=>l.trim());
    if(count!==null && lines.length!==count) throw Error('先頭の原子数と座標行の数が一致しません。2行目にはコメントか空行が必要です。');
    if(!lines.length||lines.length>4096) throw Error('1〜4096 個の原子を入力してください。');
    const atoms=lines.map((line,i)=>{
      const [el,...v]=line.trim().split(/\s+/);
      if(elements.indexOf(el)<1)throw Error(`原子 ${i+1} の元素記号を確認してください。対応範囲は H〜Lr です。`);
      if(v.length!==3||v.some(x=>!/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$/i.test(x)||Math.abs(Number(x))>1e4))
        throw Error(`原子 ${i+1} に X Y Z 座標を半角数字で指定してください。`);
      return {el,x:+v[0],y:+v[1],z:+v[2]};
    });
    nearby(atoms,.1,(a,i,b,j)=>{if(distance(a,b)<.1)throw Error(`原子 ${j+1} と ${i+1} が近すぎます。`)});
    return {name, atoms};
  }
  function toXYZ(m){return [m.atoms.length,m.name.replace(/[\r\n]/g,' '),...m.atoms.map(a=>[a.el,a.x,a.y,a.z].join(' '))].join('\n')+'\n'}
  function counts(atoms){
    const count={};
    for(const {el} of atoms)count[el]=(count[el]||0)+1;
    const priority=e=>count.C&&e==='C'?0:count.C&&e==='H'?1:2;
    return Object.entries(count).sort(([a],[b])=>priority(a)-priority(b)||a.localeCompare(b));
  }
  function formula(atoms){return counts(atoms).map(([e,n])=>e+(n>1?(''+n).replace(/\d/g,x=>'₀₁₂₃₄₅₆₇₈₉'[x]):'')).join('')}
  function electrons(m){return m.atoms.reduce((s,a)=>s+elements.indexOf(a.el),0)-m.charge}
  globalThis.Molecule={library,parseXYZ,toXYZ,counts,formula,bonds,electrons,distance,elements,color:e=>colors[elements.indexOf(e)]};
})();

// Deliberately small expression grammar. A method file is data, never executable JS.
(() => {
  const funcs={sqrt:Math.sqrt,abs:Math.abs,exp:Math.exp,cos:Math.cos,sin:Math.sin,log:Math.log};
  const vars=['r','Zi','Zj','pi'];
  function compile(s) {
    if(typeof s!=='string'||!s.trim()||s.length>360)throw Error('計算式は 1〜360 文字で指定してください。');
    const tokens=s.match(/(?:\d+\.?\d*|\.\d+)(?:[Ee][-+]?\d+)?|[a-zA-Z]\w*|\S/g);
    let pos=0;
    function expression(min=0){
      const t=tokens[pos++]; let f;
      if(t==='-'||t==='+'){
        const p=expression(3); f=t==='-'?(...a)=>-p(...a):p;
      } else if(t==='('||Object.hasOwn(funcs,t)){
        if(t!=='('&&tokens[pos++]!=='(')throw Error('関数名の後に ( が必要です。');
        const p=expression();
        if(tokens[pos++]!==')')throw Error('式の括弧を確認してください。');
        f=t==='('?p:(...a)=>funcs[t](p(...a));
      } else if(vars.includes(t)) f=(...a)=>a[vars.indexOf(t)];
      else if(Number.isFinite(Number(t))) f=()=>+t;
      else throw Error('使用できない記号か、不完全な式です。 '+(t||''));
      for(;;){
        const op=tokens[pos],prec={'+':1,'-':1,'*':2,'/':2,'^':4}[op];
        if(!Number.isInteger(prec)||prec<min)break;
        pos++;
        const g=f,h=expression(prec+(op==='^'?0:1));
        f=(...a)=>{const x=g(...a),y=h(...a);return op==='+'?x+y:op==='-'?x-y:op==='*'?x*y:op==='/'?x/y:x**y};
      }
      return f;
    }
    const fn=expression();
    if(pos!==tokens.length)throw Error('演算子や括弧を確認してください。');
    return fn;
  }
  function validate(m){
    if(!m||typeof m.name!=='string'||!m.name.trim()||m.name.length>48||!['pairs','correction'].includes(m.type))throw Error('手法の名前または形式を確認してください。');
    compile(m.expression);
    return {name:m.name.trim(),type:m.type,expression:m.expression.trim()};
  }
  function evaluate(m,atoms){
    const f=compile(m.expression);
    let value=0;
    for(let i=0;i<atoms.length;i++)for(let j=0;j<i;j++){
      const [a,b]=[atoms[i],atoms[j]],za=Molecule.elements.indexOf(a.el),zb=Molecule.elements.indexOf(b.el);
      value+=f(Molecule.distance(a,b),Math.min(za,zb),Math.max(za,zb),Math.PI);
      if(!Number.isFinite(value))throw Error('計算式の結果が有限値になりません。ゼロ除算や定義域を確認してください。');
    }
    return value;
  }
  globalThis.Methods={evaluate,validate};
})();
