// Browser and bridge share the same closed vocabulary. No path, script, filename, free-form
// keyword, input fragment or molecule title is inserted in the executable ORCA document.
;(() => {
  'use strict';
  const tr=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const check=(ok,en,ja=en)=>{if(!ok)throw Error(tr(en,ja))};
  const elements=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn'.split(' ');
  const vocabulary={
    method:'HF RHF UHF ROHF PBE PBE0 B3LYP B3LYP/G BP86 BLYP TPSS TPSSh M06-2X CAM-B3LYP wB97X wB97X-D4 MP2 RI-MP2 DLPNO-MP2 CCSD CCSD(T) DLPNO-CCSD DLPNO-CCSD(T) DLPNO-CCSD(T1) RIJK-MP2 RIJK-SCS-MP2 SURFF',
    basis:'STO-3G 6-31G 6-31G(d) 6-31G(d,p) cc-pVDZ cc-pVTZ cc-pVQZ aug-cc-pVDZ aug-cc-pVTZ def2-SV(P) def2-SVP def2-TZVP def2-TZVPP def2-QZVP def2-QZVPP def2-SVPD def2-TZVPD def2-TZVPPD ma-def2-SVP ma-def2-TZVP',
    task:'SP Opt Freq OptFreq',
    property:'NMR NMR-J Hirshfeld CHELPG Raman UV-Vis TD-Opt TD-Freq EPR',
    
    ref:'RHF UHF ROHF RKS UKS',
    fit:'RIJCOSX RIJK RIJONX NoRI NoCOSX',
    jfit:'def2/J def2/JK def2-TZVP/JK cc-pVDZ/JK cc-pVTZ/JK AutoAux',
    cfit:'def2-SVP/C def2-TZVP/C def2-TZVPP/C def2-QZVP/C def2-QZVPP/C cc-pVDZ/C cc-pVTZ/C cc-pVQZ/C aug-cc-pVDZ/C aug-cc-pVTZ/C',
    pno:'LoosePNO NormalPNO TightPNO NormalPNO/2026 TightPNO/2026',
    core:'FrozenCore NoFrozenCore',
    dispersion:'D3BJ D3ZERO D4',
    grid:'DefGrid1 DefGrid2 DefGrid3',
    convergence:'LooseSCF NormalSCF StrongSCF TightSCF VeryTightSCF',
    solver:'TRAH SOSCF KDIIS DIIS SlowConv VerySlowConv SmartSCF SmartSCF(AH) SmartSCF(BFGS) SmartSCF(DIIS) SmartSCF(MODIIS)',
    guess:'HCore Hueckel PAtom',
    optLevel:'LooseOpt TightOpt VeryTightOpt',
    solvent:'Water Acetonitrile Methanol Ethanol Acetone Toluene Benzene Dichloromethane Chloroform THF DMSO',
    solvation:'CPCM SMD',
    print:'SmallPrint NormalPrint LargePrint',
    symmetry:'NoSym UseSym'
  };
  const choices={};
  vocabulary.basis+=' None';
  for(const [k,s] of Object.entries(vocabulary)){
    const pairs=s.split(' ').map(x=>[x.toLowerCase(),x]);
    choices[k]=Object.freeze(Object.fromEntries(pairs));
  }
  const numeric={
    nRoots:[1,50,1],iRoot:[1,50,1],maxIter:[1,2000,1],tolE:[1e-14,1e-3],tolRMSP:[1e-14,1e-2],tolMaxP:[1e-14,1e-2],
    optSteps:[1,1000,1],mdciIter:[1,1000,1],tCutPairs:[1e-14,.1],tCutPNO:[1e-14,.1],
    tCutMKN:[1e-14,.5],tCutDO:[1e-14,.5]
  };
  const blocks={
    scf:{maxIter:'MaxIter',tolE:'TolE',tolRMSP:'TolRMSP',tolMaxP:'TolMaxP',guess:'Guess'},
    geom:{optSteps:'MaxIter'},mdci:{mdciIter:'MaxIter',tCutPairs:'TCutPairs',tCutPNO:'TCutPNO',tCutMKN:'TCutMKN',tCutDO:'TCutDO'}
  };
  const primary=['method','basis','task'];
  const enums=Object.keys(vocabulary).filter(k=>!primary.includes(k));
  const flags=['numFreq','noAutoStart','printBasis','cosx26','largeOpt','tda','triplets','noFollowIRoot'];
  const requires7=({method,orcaLab:o={}})=>method==='surff'||method?.startsWith('rijk-')||o.property==='td-freq'||
    !!o.cosx26||!!o.pno?.endsWith('/2026')||!!o.solver?.startsWith('smartscf');
  const allowed=['engine','name','atoms','charge','multiplicity','cores','memoryMB','scratchMB','autoRetry','orcaLab',...primary];
  const plain=(obj,keys)=>{
    check(obj&&typeof obj==='object'&&!Array.isArray(obj)&&[null,Object.prototype].includes(Object.getPrototypeOf(obj))&&
      Object.keys(obj).every(k=>keys.includes(k)),'Unsupported ORCA fields.','未対応の項目があります。');
  };
  const int=(x,lo,hi,label)=>{check(Number.isSafeInteger(x)&&x>=lo&&x<=hi,label+' · '+lo+'–'+hi);return x};
  const isPost=m=>/mp2|ccsd/.test(m);
  const isHF=m=>/^(?:u|ro|r)?hf$/.test(m);
  const coreCount=z=>z<=36?0:z<=54?28:z<=57?46:60;
  function ecpElectrons(atoms){return atoms.reduce((n,a)=>n+coreCount(elements.indexOf(a.el)),0)}
  const number=v=>{
    check(/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[de][+-]?\d+)?$/i.test(v),'Invalid number.','数値を確認してください。');
    const n=Number(v.replace(/d/i,'e'));
    check(Number.isFinite(n),'Non-finite number.','有限の数値を指定してください。');return n;
  };
  function validate(spec){
    plain(spec,allowed);
    check(spec.engine==='orca'&&(spec.autoRetry===undefined||spec.autoRetry===false),'A manual ORCA job is required.','手動の ORCA ジョブ専用です。');
    const {name='Molecule',method,basis,task='sp',atoms,charge=0,multiplicity=1,cores=1,memoryMB=1024*cores,scratchMB=0,orcaLab:o}=spec;
    check(typeof name==='string'&&name.trim()&&name.length<=64&&!/[\x00-\x1f\x7f\u202a-\u202e\u2066-\u2069]/u.test(name),'Invalid name.','分子名を確認してください。');
    plain(o,[...enums,...flags,...Object.keys(numeric),'basisMap']);
    const lab={};
    for(const [k,v] of Object.entries({method,basis,task,...o})){
      if(k==='basisMap')continue;
      if(flags.includes(k)){check(typeof v==='boolean',k);if(v)lab[k]=true}
      else if(Object.hasOwn(numeric,k)){
        const [min,max,integer]=numeric[k];
        check(Number.isFinite(v)&&v>=min&&v<=max&&(!integer||Number.isInteger(v)),k+' · '+min+'–'+max);
        lab[k]=v;
      }else{
        check(typeof v==='string'&&Object.hasOwn(choices,k)&&Object.hasOwn(choices[k],v),
          'Invalid ORCA option · '+k,'ORCA 設定を確認してください · '+k);
        if(!primary.includes(k))lab[k]=v;
      }
    }
    int(cores,1,1024,'CPU');int(memoryMB,cores*256,16777216,'RAM (MB)');int(scratchMB,0,1e9,'Scratch (MB)');
    check(memoryMB%cores===0,'Total memory must be divisible by core count.','合計メモリはコア数の整数倍で指定してください。');
    int(charge,-512,512,'Charge');int(multiplicity,1,1024,'Multiplicity');
    check(Array.isArray(atoms)&&atoms.length>0&&atoms.length<=256,'1–256 atoms','1〜256 原子');
    const clean=[];
    let active=-charge;
    for(const a of atoms){
      plain(a,['el','x','y','z']);
      const {el,x,y,z}=a,znum=elements.indexOf(el);
      check(znum>0&&(znum<58||znum>71),'Elements H–La and Hf–Rn only.','対応元素は H〜La と Hf〜Rn です。');
      check(method==='surff'||znum<=18||/^(ma-)?def2-/.test(basis),'Use a def2 basis for elements beyond Ar.','Ar より重い元素には def2 基底を選択してください。');
      check([x,y,z].every(v=>Number.isFinite(v)&&Math.abs(v)<=10000)&&
        clean.every(b=>Math.hypot(x-b.x,y-b.y,z-b.z)>=.1),'Check Å coordinates and interatomic distances.','Å 単位の座標と原子間距離を確認してください。');
      clean.push({el,x,y,z});active+=znum-coreCount(znum);
    }
    if(o.basisMap!==undefined){
      const ids=clean.map((a,i)=>String(i+1));
      plain(o.basisMap,[...ids,...clean.map(a=>a.el)]);
      const map={};
      for(const [tag,b] of Object.entries(o.basisMap)){
        const el=ids.includes(tag)?clean[Number(tag)-1].el:tag;
        check(elements.indexOf(el)<=18,'ORCA basis overrides are limited to H–Ar to avoid changing ECPs.');
        check(typeof b==='string'&&b!=='none'&&Object.hasOwn(choices.basis,b),'Unsupported ORCA basis override · '+tag);
        map[tag]=b;
      }
      if(Object.keys(map).length)lab.basisMap=map;
      check(!lab.basisMap||lab.jfit!=='autoaux','Specify an explicit auxiliary basis for mixed ORCA assignments.');
    }
    check(active>0&&multiplicity<=active+1&&(active+multiplicity)%2===1,
      'Check charge, spin and active electron count.','電荷・多重度・有効電子数を確認してください。');
    const post=isPost(method),hf=isHF(method),local=method.startsWith('dlpno-'),cc=method.includes('ccsd'),opt=task.startsWith('opt'),rijk=method.startsWith('rijk-');
    check((basis==='none')===(method==='surff'),'Only SURFF uses no orbital basis. Select None for SURFF.');
    if(method==='surff'){
      check(['sp','opt'].includes(task)&&Object.keys(lab).every(k=>['largeOpt','optSteps','print'].includes(k)),
        'SURFF is a force field. Use SP, Opt or L-Opt without electronic settings.');
    }
    check(!lab.largeOpt||method==='surff'&&task==='opt','Use L-Opt with SURFF optimization.');
    check(!lab.cosx26||lab.fit==='rijcosx'&&!rijk,'COSX26 requires explicit RIJCOSX in this adapter.');
    check(!rijk||!lab.fit&&lab.jfit?.endsWith('/jk')&&lab.cfit?.endsWith('/c'),
      'RIJK-MP2 needs /JK and /C bases here. RIJK + RI-MP2 selects another backend.');
    check(!lab.pno?.endsWith('/2026')||local&&cc&&multiplicity===1&&(!lab.ref||lab.ref==='rhf'),
      'PNO/2026 requires closed-shell DLPNO-CCSD in this adapter.');
    check(!lab.ref||!hf&&(post?/hf$/:/ks$/).test(lab.ref),'Reference and method conflict.','参照波動関数と手法が一致しません。');
    check(multiplicity===1||!(method==='rhf'||lab.ref==='rhf'||lab.ref==='rks'),
      'RHF / RKS requires a singlet.','RHF・RKS は一重項専用です。');
    const mp2=['mp2','ri-mp2','dlpno-mp2'].includes(method);
    check(!post||task==='sp'||(rijk||mp2&&multiplicity===1&&(!lab.ref||lab.ref==='rhf'))&&(!task.endsWith('freq')||lab.numFreq),'Use supported MP2 gradients for optimization, and NumFreq for MP2 frequencies.');
    const td=['uv-vis','td-opt','td-freq'].includes(lab.property),tdRoot=['td-opt','td-freq'].includes(lab.property);
    check(td||!(lab.tda||lab.triplets||lab.noFollowIRoot),'Select UV-Vis or TD-Opt for TD settings.');
    check(!lab.triplets||multiplicity===1&&lab.property==='uv-vis'&&!['uhf','uks','rohf'].includes(lab.ref||method),'Triplets require a closed-shell spectrum.');
    check(!lab.noFollowIRoot||tdRoot,'Root tracking only applies to a TD target.');
    check(lab.property!=='td-freq'||lab.tda||lab.numFreq,'For full TDDFT/RPA frequencies use NumFreq. TDA/CIS supports analytic frequencies in ORCA 7.');
    check(!tdRoot||!['rohf','uhf','uks'].includes(lab.ref||method),'TD gradients and Hessians here use closed-shell references.');
    check(!lab.property||!post,'Properties here require HF or DFT.');
    check(!lab.property||(['raman','td-freq'].includes(lab.property)?task.endsWith('freq'):lab.property==='td-opt'?task==='opt':task==='sp'),'For Raman or TD-Freq use Freq, for TD-Opt use Opt, otherwise use SP.');
    check(!lab.nRoots||td,'nRoots requires UV-Vis or TD-Opt.');
    check(!lab.iRoot||tdRoot&&lab.iRoot<=(lab.nRoots||5),'Select a TD root within nRoots.');
    check(!['nmr','nmr-j','raman','td-opt','td-freq'].includes(lab.property)||multiplicity===1,'Use a closed shell for this property.');
    check(lab.property!=='nmr-j'||atoms.filter(a=>a.el==='H').length>1,'NMR-J requests proton pairs.');
    check(lab.property!=='epr'||multiplicity>1,'EPR requires open shell.');
    check(task==='sp'||atoms.length>=2,'Use at least two atoms.','2 原子以上が必要です。');
    check(opt||!(lab.optSteps||lab.optLevel),'Select optimization first.','構造最適化を選択してください。');
    check(!lab.numFreq||task.endsWith('freq'),'NumFreq requires frequencies.','NumFreq には振動計算を選択してください。');
    check(post||!(lab.core||lab.cfit),'Core and /C settings require correlation.','凍結内殻と /C は相関法専用です。');
    check(!lab.pno||local,'PNO requires DLPNO.','PNO は DLPNO 専用です。');
    check(!lab.mdciIter||cc,'MDCI requires CCSD.','MDCI は CCSD 用です。');
    check(local&&cc||Object.keys(lab).every(k=>!k.startsWith('tCut')),'TCut requires DLPNO-CCSD.','TCut は DLPNO-CCSD 専用です。');
    check(!lab.dispersion||!post&&!method.endsWith('-d4'),'Check dispersion choice.','分散補正の組み合わせを確認してください。');
    check(!(lab.solvent||lab.solvation)||(lab.solvent&&lab.solvation),'Select a model and solvent.','モデルと溶媒を両方選択してください。');
    check(!lab.solvation||!post||rijk&&lab.solvation==='cpcm','Use HF or DFT for solvation, or RIJK-MP2 with CPCM.');
    check(!lab.fit||lab.fit!=='nori'||!lab.jfit,'NoRI and auxiliary basis conflict.','NoRI と補助基底が競合しています。');
    check(lab.fit!=='rijk'||!lab.jfit||lab.jfit.endsWith('/jk')||lab.jfit==='autoaux','RIJK requires /JK.','RIJK には /JK が必要です。');
    check(lab.fit!=='rijcosx'||!lab.jfit||['def2/j','autoaux'].includes(lab.jfit),'RIJCOSX requires /J.','RIJCOSX には /J を使用してください。');
    return {engine:'orca',name:name.trim(),method,basis,task,charge,multiplicity,atoms:clean,cores,memoryMB,scratchMB,autoRetry:false,orcaLab:lab};
  }
  function keywords(s){
    const o=s.orcaLab;
    const get=k=>o[k]?choices[k][o[k]]:'';
    const route=[get('ref'),choices.method[s.method],s.basis==='none'?'':choices.basis[s.basis]];
    for(const k of ['fit','jfit','cfit','pno','core','dispersion','grid','convergence','solver','symmetry','print'])route.push(get(k));
    if(['nmr','nmr-j'].includes(o.property))route.push('NMR');
    if(['hirshfeld','chelpg'].includes(o.property))route.push(get('property'));
    if(o.printBasis)route.push('PrintBasis');
    if(o.cosx26)route.push('COSX26');
    if(o.noAutoStart)route.push('NoAutoStart');
    if(o.solvation==='cpcm')route.push('CPCM('+get('solvent')+')');
    if(s.task==='sp')route.push('SP');
    if(s.task.startsWith('opt'))route.push(o.largeOpt?'L-Opt':get('optLevel')||'Opt');
    if(s.task.endsWith('freq'))route.push(o.numFreq?'NumFreq':'Freq');
    return route.filter(Boolean).join(' ');
  }
  const route=spec=>keywords(validate(spec));
  function write(spec){
    const s=validate(spec),o=s.orcaLab;
    const get=k=>o[k]?choices[k][o[k]]:'';
    const lines=['! '+keywords(s),'%maxcore '+s.memoryMB/s.cores];
    if(s.cores>1)lines.push('%pal','  nprocs '+s.cores,'end');
    for(const [group,keys] of Object.entries(blocks)){
      const body=Object.entries(keys).filter(([k])=>o[k]!=null).map(([k,label])=>'  '+label+' '+(k==='guess'?get(k):o[k]));
      if(body.length)lines.push('%'+group,...body,'end');
    }
    if(o.property==='raman')lines.push('%elprop Polar 1 end');
    if(o.property==='epr')lines.push('%eprnmr','  gtensor true','end');
    if(['uv-vis','td-opt','td-freq'].includes(o.property)){
      lines.push('%tddft','  nroots '+(o.nRoots||5),'  tda '+!!o.tda);
      if(o.triplets)lines.push('  triplets true');
      if(['td-opt','td-freq'].includes(o.property))lines.push('  iroot '+(o.iRoot||1),'  followiroot '+!o.noFollowIRoot);
      lines.push('end');
    }
    if(o.solvation==='smd')lines.push('%cpcm','  smd true','  SMDsolvent "'+get('solvent').toLowerCase()+'"','end');
    lines.push('','* xyz '+s.charge+' '+s.multiplicity);
    s.atoms.forEach(({el,x,y,z},i)=>{
      const b=o.basisMap?.[i+1]||o.basisMap?.[el];
      lines.push([el,x,y,z].join('  ')+(b?' NewGTO "'+choices.basis[b]+'" end':''));
    });
    lines.push('*');
    if(o.property==='nmr-j')lines.push('%eprnmr','  Nuclei = all H {shift, ssall}','end');
    return lines.concat('','').join('\n');
  }
  function parseDocument(text,filename='input.inp',base=null){
    const issues=[];
    try{
      check(typeof text==='string'&&text.trim()&&text.length<=1048576&&!text.includes('\0'),'Plain text .inp ≤ 1 MiB','1 MiB 以下のテキストを指定してください。');
      const lines=text.replace(/^\uFEFF/,'').split(/\r\n?|\n/).map(x=>x.split('#',1)[0].trim()).filter(Boolean);
      check(lines.length<=4096&&lines.every(x=>x.length<=4096),'Too many input directives.','入力指定が多すぎます。');
      const name=String(filename).split(/[\\/]/).pop().replace(/\.[^.]+$/,'').replace(/[^\p{L}\p{N} ._()-]/gu,'_').trim().slice(0,64)||'Molecule';
      const vals={},methods=[],tasks=new Set(),atoms=[];
      let charge,multiplicity;
      function put(k,v){
        check(!Object.hasOwn(vals,k),'Duplicate setting · '+k,'設定の重複 · '+k);vals[k]=v;
      }
      function taskPart(k){
        check(!tasks.has(k),'Duplicate task · '+k,'計算の種類が重複 · '+k);
        tasks.add(k);
      }
      const bad=s=>{if(issues.length<20)issues.push(tr('Unsupported · ','未対応 · ')+s.slice(0,80))};
      function word(s){
        const token=s.normalize('NFKC').toLowerCase().replace(/^ω/,'w').replace(/[‐‑‒–—−]/g,'-');
        const v=token==='6-31g*'?'6-31g(d)':token==='6-31g**'?'6-31g(d,p)':token;
        if(v==='none'){bad(s);return}
        if(v==='l-opt'){put('largeOpt',true);taskPart('opt');return}
        if(v==='cosx26'){put('cosx26',true);return}
        if(Object.hasOwn(choices.method,v)){methods.push(v);return}
        if(['nmr','hirshfeld','chelpg'].includes(v)){put('property',v);return}
        if(v==='optfreq'){taskPart('opt');taskPart('freq');return}
        if(['sp','opt','freq'].includes(v)){taskPart(v);return}
        if(v==='numfreq'){put('numFreq',true);taskPart('freq');return}
        if(/^cpcm\([a-z]+\)$/.test(v)){put('solvation','cpcm');put('solvent',v.slice(5,-1));return}
        if(/^pal\d+$/.test(v)){check(!base,'Set CPU in Resources, not PAL.','CPU は計算資源欄で指定してください。');put('cores',+v.slice(3));return}
        if(v==='noautostart'||v==='printbasis'){put(v==='noautostart'?'noAutoStart':'printBasis',true);return}
        for(const k of ['basis','ref','fit','jfit','cfit','pno','core','dispersion','grid','convergence','solver','symmetry','print','optLevel']){
          if(!Object.hasOwn(choices[k],v))continue;
          if(k==='optLevel')taskPart('opt');
          put(k,v);return;
        }
        bad(s);
      }
      for(let i=0;i<lines.length;i++){
        const line=lines[i];
        if(line.startsWith('!')){line.slice(1).trim().split(/\s+/).filter(Boolean).forEach(word);continue}
        let m=line.match(/^%maxcore\s+(\d+)$/i);
        if(m){put('maxcore',+m[1]);continue}
        m=line.match(/^%(pal|scf|geom|mdci|cpcm|tddft|cis)\b/i);
        if(m){
          const owner=m[1].toLowerCase(),args=line.slice(m[0].length).trim().split(/\s+/).filter(Boolean);
          while(i+1<lines.length&&!/^end$/i.test(args.at(-1))&&!/^[!*%$]/.test(lines[i+1])&&args.length<100)args.push(...lines[++i].split(/\s+/));
          check(/^end$/i.test(args.pop()||'')&&args.length>0&&args.length%2===0&&args.length<=100,'Check %'+owner+' … end');
          if(['tddft','cis'].includes(owner)){
            const td={};
            while(args.length){
              const k=args.shift().toLowerCase(),v=args.shift().toLowerCase();
              check(['nroots','iroot','tda','triplets','followiroot'].includes(k)&&!Object.hasOwn(td,k),'Unsupported or duplicate TD setting · '+k);
              if(['nroots','iroot'].includes(k))td[k]=number(v);
              else{check(['true','false'].includes(v),'Expected true or false · '+k);td[k]=v==='true'}
            }
            put('tdBlock',td);continue;
          }
          while(args.length){
            const label=args.shift().toLowerCase(),v=args.shift().toLowerCase();
            if(owner==='pal'&&label==='nprocs')put('cores',number(v));
            else if(owner==='cpcm'&&label==='smd'&&v==='true')put('solvation','smd');
            else if(owner==='cpcm'&&label==='smdsolvent'&&/^"[a-z]+"$/.test(v))put('solvent',v.slice(1,-1));
            else{
              const k=Object.keys(blocks[owner]||{}).find(k=>blocks[owner][k].toLowerCase()===label);
              if(k)put(k,k==='guess'?v:number(v));else bad('%'+owner+' '+label);
            }
          }
          continue;
        }
        m=line.match(/^\*\s*xyz\s+([+-]?\d+)\s+(\+?\d+)$/i);
        if(m){
          check(charge==null,'Use a single XYZ block.','XYZ ブロックは 1 つだけ指定してください。');
          charge=+m[1];multiplicity=+m[2];
          for(i++;i<lines.length&&lines[i]!=='*';i++){
            const parts=lines[i].split(/\s+/);
            if(parts.length===7&&/^NewGTO$/i.test(parts[4])&&/^"[^"]+"$/.test(parts[5])&&/^end$/i.test(parts[6])){
              (vals.basisMap??={})[atoms.length+1]=parts[5].slice(1,-1).toLowerCase();
              parts.length=4;
            }
            check(parts.length===4&&/^[a-z]{1,2}$/i.test(parts[0]),'Expected element X Y Z (Å).','元素と X Y Z（Å）が必要です。');
            const el=parts[0][0].toUpperCase()+parts[0].slice(1).toLowerCase();
            atoms.push({el,x:number(parts[1]),y:number(parts[2]),z:number(parts[3])});
          }
          check(i<lines.length,'XYZ · missing *','XYZ の末尾に * が必要です。');
        }else bad(line.split(/\s+/)[0]);
      }
      check(charge!=null,'Inline * xyz charge multiplicity required.','* xyz 電荷 多重度 と直交座標が必要です。');
      if(methods.length===2){
        const i=methods.findIndex(m=>isHF(m)&&m!=='hf');
        if(i>=0)put('ref',methods.splice(i,1)[0]);
      }
      check(methods.length===1,'Specify exactly one method.','手法を 1 つ指定してください。');
      check(!(tasks.has('sp')&&tasks.size>1),'Conflicting tasks.','計算の種類が競合しています。');
      const task=tasks.has('opt')?(tasks.has('freq')?'optfreq':'opt'):tasks.has('freq')?'freq':'sp';
      if(methods[0]==='surff')put('basis','none');
      if(vals.tdBlock){
        const td=vals.tdBlock;delete vals.tdBlock;
        check(task!=='sp'||td.iroot===undefined&&td.followiroot===undefined,'Use an explicit TD target for gradients or frequencies.');
        put('property',task==='opt'?'td-opt':task.endsWith('freq')?'td-freq':'uv-vis');
        put('nRoots',td.nroots??3);
        // ORCA's omitted TDA switch defaults to true. Never import that as full TDDFT.
        if(td.tda!==false)put('tda',true);
        if(td.triplets)put('triplets',true);
        if(task!=='sp'){put('iRoot',td.iroot??1);if(!td.followiroot)put('noFollowIRoot',true)}
      }
      const {basis,cores=1,maxcore=1024,...orcaLab}=vals;
      if(base){
        // The line replaces only simple keywords. Never silently discard a block.
        const prior=base.orcaLab;
        for(const k of ['guess','basisMap','tda','triplets','noFollowIRoot',...Object.keys(numeric)])if(Object.hasOwn(prior,k))orcaLab[k]=prior[k];
        if(prior.solvation==='smd'){
          check(!orcaLab.solvation,'Remove SMD in the form first.','先にフォームで SMD を解除してください。');
          orcaLab.solvation='smd';orcaLab.solvent=prior.solvent;
        }
        if(prior.property&&!['nmr','hirshfeld','chelpg'].includes(prior.property)){
          check(prior.property==='nmr-j'?orcaLab.property==='nmr':!orcaLab.property,
            'Change the property block in the form first.','先にフォームで物性の指定を変更してください。');
          orcaLab.property=prior.property;
        }
      }
      const spec=validate({...base||{engine:'orca',cores,memoryMB:cores*maxcore,atoms,charge,multiplicity,name},
        method:methods[0],basis,task,orcaLab});
      if(!issues.length)return {safe:true,spec,generated:write(spec),issues,implicitMemory:!Object.hasOwn(vals,'maxcore')};
    }catch(error){issues.push(error.message)}
    return {safe:false,spec:null,generated:null,issues};
  }
  const parse=(text,filename)=>parseDocument(text,filename);
  // The source-preserving native route cannot be edited in the legacy form.
  // It has a separate execution contract and must never fabricate a form spec.
  const parseNative=text=>globalThis.OrcaNative?.parse(text) ??
    {safe:false,issues:[tr('The ORCA Native parser is unavailable.','ORCA Native を読み込めません。')],source:null,files:[]};
  // An independent, data-only generator for the ORCA 7 Compound workflow.
  // No arbitrary compound statements, filenames or expressions enter here.
  // The local queue never executes this output.
  function autoDeltaSCF(spec,roots=3){
    const s=validate(spec);
    int(roots,1,30,'AutoDeltaSCF roots');
    check(s.method==='rhf'&&s.task==='sp'&&s.multiplicity===1&&Object.keys(s.orcaLab).length===0&&
      s.atoms.every(a=>elements.indexOf(a.el)<=18),'Select the AutoDeltaSCF preset with a closed-shell H–Ar molecule.');
    const step=(spin,mode)=>{
      const basis=choices.basis[s.basis];
      const route=mode==='reference'?'RHF UseSym KeepInts':'ROHF UseSym'+(mode==='target'?' DeltaSCF FRSOSCF':'');
      const lines=['New_Step','! '+route+' '+basis,'%maxcore '+s.memoryMB/s.cores];
      if(s.cores>1)lines.push('%pal nprocs '+s.cores+' end');
      if(mode!=='reference'){
        lines.push('%scf','  HFTyp ROHF','  ROHF_Case User_CSF','  ROHF_NOrb[1] 1,1','  ROHF_NEl[1] 1,1',
          '  ROHF_Ref {1 '+(spin===1?'-1':'1')+'} end','  AlphaConf &{aetherOcc}','  DoMOM 0','end');
      }
      lines.push('* xyz '+s.charge+' '+spin,...s.atoms.map(a=>[a.el,a.x,a.y,a.z].join(' ')),'*','Step_End');
      return lines.join('\n');
    };
    const pair=spin=>['ReadMOs(aetherRef);','If (aetherGround) Then',step(spin,'ground'),'Else',
      step(spin,'target'),'EndIf','Alias aetherSpin'+spin+';'].join('\n');
    return ['# Aether | ORCA 7 Compound | closed-shell RHF / ROHF transitions','%Compound',step(1,'reference'),
      'Alias aetherRef;','variable aetherOcc;','variable aetherGround = false;',
      'AutoDeltaSCF transitions(AutoDeltaSCFROHF = true);',
      'transitions.SetInitialConfigurations(StepID = aetherRef, AutoDeltaSCFNRoots = '+roots+');',
      'variable nTarget = transitions.GetNumberOfExcitations();','transitions.SetStartOfExcitedStateCalculations(StepID = aetherRef);',
      'If (nTarget > 0) Then','For target from 1 to nTarget Do',
      'aetherOcc = transitions.GetOccupationString(ExcitationID = target);',
      'aetherGround = transitions.IsROHFGroundState(ExcitationID = target);',pair(1),pair(3),
      'EndFor','transitions.PrintSpectrum(PrintROHFTriplets = true, PrintGMH = true);','EndIf','End',''].join('\n');
  }
  function fromRoute(line,baseSpec){
    check(typeof line==='string'&&line.length<=4094&&!/[\x00-\x08\x0a-\x1f\x7f#%$\u2028\u2029]/.test(line),
      'Use one keyword line, without comments or blocks.','コメントやブロックを含まないキーワード行を指定してください。');
    plain(baseSpec,allowed);
    const base=validate({engine:'orca',method:'hf',basis:'def2-svp',orcaLab:{},...baseSpec});
    const words=line.trim().replace(/^!\s*/,'');
    check(words&&!words.includes('!'),'Expected a single keyword line.','キーワードを 1 行で指定してください。');
    const parsed=parseDocument('! '+words+'\n* xyz 0 1\n*','route.inp',base);
    if(!parsed.safe)throw Error(parsed.issues.join(' / '));
    return parsed.spec;
  }
  globalThis.OrcaLab=Object.freeze({choices:Object.freeze(choices),numeric:Object.freeze(numeric),flags:Object.freeze(flags),
    parse,parseNative,validate,write,route,fromRoute,ecpElectrons,requires7,autoDeltaSCF});
})();
