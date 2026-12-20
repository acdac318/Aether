// Export-only specialist inputs. Every keyword is fixed here. Optional endpoints
// are Cartesian data, and never become unparsed input text.
;(()=>{
  'use strict';
  const engines={gaussian:'Gaussian 16',orca:'ORCA 6.1',dftb:'DFTB+'};
  const catalog={
    gaussian:{g4:'G4','cbs-qb3':'CBS-QB3',w1bd:'W1BD',pm6:'PM6 · opt',pm7:'PM7 · opt',
      isotope:'Isotope · harmonic modes',anharmonic:'Anharmonic modes',rotor:'Hindered rotor thermochemistry',vcd:'VCD',roa:'ROA',
      nmr:'NMR · GIAO',spinspin:'NMR · spin–spin',nbo:'NBO',nboread:'NBORead · Wiberg indices',mk:'Merz–Kollman ESP',
      hirshfeld:'Hirshfeld + CM5',ts:'TS · CalcFC',qst2:'QST2 · reactant + product',qst3:'QST3 · add TS guess',
      irc:'IRC · CalcFC',tdopt:'TD-DFT · Sₙ optimization'},
    orca:{ci:'S₀ / S₁ · CI-OPT',spinflip:'Spin-flip TDA',steom:'STEOM-CCSD',ras:'RASSCF',caspt2:'FIC-CASPT2',
      mrci:'MRCI · CAS reference',dmrg:'DMRG-CI · Linux BLOCK',soc:'CASSCF · spin–orbit',
      f12:'F12-RI-MP2',led:'DLPNO-CCSD(T) · LED',eda:'EDA-NOCV · two fragments',epr:'EPR · g + hyperfine',
      mossbauer:'⁵⁷Fe · EFG and density',dkh2:'DKH2',zora:'ZORA'},
    dftb:{scc:'SCC-DFTB · GenFormat'}
  };
  const check=(x,msg)=>{if(!x)throw Error(msg)};
  const int=(x,lo,hi,k)=>{
    check(Number.isInteger(x)&&x>=lo&&x<=hi,k+' · '+lo+'–'+hi);
    return x;
  };
  const lang=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const xyz=p=>[p.x,p.y,p.z].map(x=>x.toFixed(10)).join(' ');
  const activeKeys=['ras','caspt2','mrci','dmrg','soc'];
  const rooted=['steom','spinflip','tdopt','mrci','soc'];
  const fragments=['led','eda'];
  const allowed={
    qst2:['product'],qst3:['product','guess'],roa:['laserNM'],irc:['steps'],tdopt:['root'],
    ras:['ras1','ras3','holes','particles'],soc:['secondSpin','secondRoots'],dmrg:['maxM'],
    epr:['nucleus'],eda:['chargeA','spinA','spinB']
  };
  function methodOf(id){
    const engine=Object.keys(catalog).find(k=>Object.hasOwn(catalog[k],id));
    check(engine&&typeof id==='string','Select a specialist method.');
    return engine;
  }
  function fields(id){
    const e=methodOf(id);
    return [...(e!=='dftb'?['cores','memoryMB']:[]),...(e==='gaussian'?['masses']:[]),
      ...(rooted.includes(id)?['roots']:[]),...(activeKeys.includes(id)?['electrons','orbitals']:[]),
      ...(fragments.includes(id)?['fragmentA']:[]),...(allowed[id]||[])];
  }
  function geometry(m){
    const mol=External.request({format:'aether.project.v1',name:'Aether',atoms:m.atoms,charge:m.charge,multiplicity:m.multiplicity??1});
    check(mol.electrons>0,'Positive electron count required.');
    return mol;
  }
  function endpoint(s,ref){
    check(typeof s==='string'&&s.length<=262144,'Paste the additional Cartesian geometry.');
    const m=geometry({...ref,atoms:Molecule.parseXYZ(s).atoms});
    check(m.atoms.length===ref.atoms.length&&m.atoms.every((a,i)=>a.el===ref.atoms[i].el),'Match the atom count, order and symbols in all structures.');
    return m.atoms;
  }
  function gaussian(id,m,o){
    const {atoms,charge,multiplicity}=m;
    const masses=o.masses||[];
    check(Array.isArray(masses)&&(!masses.length||masses.length===atoms.length&&masses.every(x=>Number.isFinite(x)&&(x===0||x>=.5&&x<=350))),
      'Use one mass in u per atom, 0 for natural abundance.');
    if(id==='isotope')check(masses.some(x=>x>0),'Specify at least one isotope mass.');
    const uniqueStates=sets=>{
      for(let i=0;i<sets.length;i++)for(let j=0;j<i;j++)
        check(sets[i].some((p,k)=>Math.hypot(p.x-sets[j][k].x,p.y-sets[j][k].y,p.z-sets[j][k].z)>1e-6),
          'The QST geometries must be distinct.');
    };
    const block=(label,coords)=>'Aether '+label+'\n\n'+charge+' '+multiplicity+'\n'+coords.map((a,i)=>
      a.el+(masses[i]?'(Iso='+masses[i].toFixed(9)+')':'')+' '+xyz(a)).join('\n')+'\n\n';
    const composite={g4:'G4','cbs-qb3':'CBS-QB3',w1bd:'W1BD',pm6:'PM6 Opt',pm7:'PM7 Opt'};
    const routes={isotope:'Freq',anharmonic:'Freq=Anharmonic',rotor:'Freq=HinderedRotor',vcd:'Freq=VCD',
      roa:'Freq=ROA CPHF=RdFreq',nmr:'NMR=GIAO',spinspin:'NMR=(GIAO,SpinSpin)',nbo:'Pop=NBO',
      nboread:'Pop=NBORead',mk:'Pop=MK',hirshfeld:'Pop=Hirshfeld',ts:'Opt=(TS,CalcFC) Freq',
      qst2:'Opt=(QST2,CalcFC) Freq',qst3:'Opt=(QST3,CalcFC) Freq'};
    const qst=['qst2','qst3'].includes(id);
    if(!['pm6','pm7'].includes(id))check(atoms.every(a=>Molecule.elements.indexOf(a.el)<=18),
      'This Gaussian preset uses H–Ar. Review a suitable basis and method for heavier atoms in the native editor.');
    if(['nmr','spinspin','roa','tdopt','cbs-qb3','w1bd'].includes(id))
      check(multiplicity===1,'This preset requires a closed-shell singlet.');
    if(['isotope','anharmonic','rotor','vcd','roa','ts','qst2','qst3','irc','tdopt'].includes(id))
      check(atoms.length>=2,'At least two atoms required.');
    let body=block(qst?'reactant':id,atoms);
    if(qst){
      const end=endpoint(o.product,m);
      body+=block('product',end);
      const sets=[atoms,end];
      if(id==='qst3'){
        const ts=endpoint(o.guess,m);
        sets.push(ts);body+=block('transition structure guess',ts);
      }
      uniqueStates(sets);
    }
    if(id==='roa')body+=int(o.laserNM??532,200,2500,'nm')+'nm\n\n';
    if(id==='nboread')body+=' $NBO BNDIDX $END\n\n';
    if(id==='irc')routes.irc='IRC=(CalcFC,MaxPoints='+int(o.steps??24,3,500,'MaxPoints')+')';
    if(id==='tdopt'){
      const n=int(o.roots??5,1,50,'NStates');
      routes.tdopt='TD=(Singlets,NStates='+n+',Root='+int(o.root??1,1,n,'Root')+') Opt';
    }
    const route=composite[id]||'B3LYP/6-31G(d,p) Int=UltraFine '+routes[id];
    return '%NProcShared='+o.cores+'\n%Mem='+o.memoryMB+'MB\n#p '+route+'\n\n'+body;
  }
  function combinations(n,r){
    if(r>n||r<0)return 0;
    let v=1;
    for(let j=1;j<=Math.min(r,n-r);j++)v=v*(n-j+1)/j;
    return Math.round(v);
  }
  function active(id,m,o){
    const nel=int(o.electrons??(id==='ras'?4:2),1,Math.min(100,m.electrons),'Active electrons');
    const norb=int(o.orbitals??(id==='ras'?4:2),1,id==='dmrg'?80:24,'Active orbitals');
    const mult=m.multiplicity,roots=int(o.roots??1,1,50,'Roots');
    function allowed(mult,k){
      const a=(nel+mult-1)/2,b=nel-a;
      check(Number.isInteger(a)&&b>=0&&a<=norb&&nel<2*norb&&
        (id==='dmrg'||combinations(norb,a)*combinations(norb,b)-combinations(norb,a+1)*combinations(norb,b-1)>=k),
        'The active space cannot support these electrons, multiplicity and roots.');
    }
    allowed(mult,roots);
    if(id==='mrci')return '%mrci\n  NewBlock '+mult+' *\n    NRoots '+roots+'\n    Refs CAS('+nel+','+norb+') end\n  end\nend';
    const block=['%casscf','  nel '+nel,'  norb '+norb];
    if(id==='soc'){
      const second=int(o.secondSpin??(mult+2),1,50,'Second multiplicity'),k=int(o.secondRoots??1,1,50,'Second roots');
      check(Math.abs(second-mult)===2,'Select two multiplicities differing by 2.');
      allowed(second,k);
      block.push('  mult '+mult+','+second,'  nroots '+roots+','+k,'  rel','    DoSOC true','  end');
    }else block.push('  mult '+mult,'  nroots 1');
    if(id==='ras'){
      const r1=int(o.ras1??1,0,norb,'RAS1'),r3=int(o.ras3??1,0,norb,'RAS3'),r2=norb-r1-r3;
      const h=int(o.holes??1,0,2*r1,'Maximum holes'),p=int(o.particles??1,0,2*r3,'Maximum particles');
      check(r2>0&&r1+r3>0&&nel>=2*r1-h&&nel<=2*(r1+r2)+p,'Review RAS partition and electron limits.');
      block.push('  refs','    RAS('+nel+':'+r1+' '+h+'/'+r2+'/'+r3+' '+p+')','  end');
    }
    if(id==='caspt2')block.push('  PTMethod FIC_CASPT2');
    if(id==='dmrg')block.push('  MaxIter 1','  CIStep DMRGCI','  DMRG','    MaxM '+int(o.maxM??1000,100,100000,'MaxM'),'  end');
    return [...block,'end'].join('\n');
  }
  function orca(id,m,o){
    const {atoms,charge,multiplicity}=m;
    const routes={ci:'B3LYP def2-SVP CI-OPT',spinflip:'def2-TZVPD',steom:'STEOM-CCSD def2-TZVP',
      f12:'F12-RI-MP2 cc-pVDZ-F12 cc-pVDZ-F12-CABS cc-pVTZ-F12-MP2Fit',
      led:'DLPNO-CCSD(T) cc-pVDZ cc-pVDZ/C cc-pVTZ/JK RIJK TightPNO LED',
      eda:'BP86 def2-TZVP EDA',epr:'PBE0 def2-TZVP',mossbauer:'PBE0 def2-TZVP',
      dkh2:'PBE0 DKH2 DKH-def2-TZVP SARC/J',zora:'PBE0 ZORA ZORA-def2-TZVP SARC/J'};
    const blocks=[];
    const tag=atoms.map(()=>'');
    const roots=int(o.roots??5,1,50,'Roots');
    if(['led','steom','f12','ci'].includes(id))check(multiplicity===1,'This preset requires a singlet.');
    if(id==='ci'){
      check(atoms.length>=3,'At least three atoms for this intersection search.');
      blocks.push('%tddft\n  IRoot 1\nend');
    }
    if(id==='spinflip'){
      check(multiplicity===3,'Choose a triplet high-spin reference for this spin-flip preset.');
      blocks.push('%method\n  Method DFT\n  Functional hyb_gga_xc_bhandhlyp\nend','%tddft\n  SF true\n  NRoots '+roots+'\nend');
    }
    if(id==='steom')blocks.push('%mdci\n  NRoots '+roots+'\nend');
    if(activeKeys.includes(id))blocks.push(active(id,m,o));
    if(id==='mossbauer'){
      check(atoms.some(a=>a.el==='Fe'),'This preset targets iron.');
      blocks.push('%eprnmr\n  Nuclei = all Fe { fgrad, rho, ist=57 }\nend');
    }
    if(id==='epr'){
      check(multiplicity>1,'An open-shell reference is required for EPR.');
      check(atoms.some(a=>a.el===o.nucleus),'Select a nucleus in this geometry.');
      blocks.push('%eprnmr\n  GTensor true\n  Nuclei = all '+o.nucleus+' { aiso, adip }\nend');
    }
    if(fragments.includes(id)){
      const ids=o.fragmentA;
      check(Array.isArray(ids)&&ids.length&&ids.length<atoms.length&&new Set(ids).size===ids.length&&
        ids.every(i=>Number.isInteger(i)&&i>0&&i<=atoms.length),'List distinct atom numbers in fragment A, starting at 1. Leave at least one atom in B.');
      const group=atoms.map((a,i)=>ids.includes(i+1)?1:2);
      group.forEach((v,i)=>tag[i]='('+v+')');
      if(id==='eda'){
        const qa=int(o.chargeA??0,-99,99,'A charge'),qb=charge-qa;
        const ma=int(o.spinA??1,1,99,'A multiplicity'),mb=int(o.spinB??1,1,99,'B multiplicity');
        geometry({atoms:atoms.filter((_,i)=>group[i]===1),charge:qa,multiplicity:ma});
        geometry({atoms:atoms.filter((_,i)=>group[i]===2),charge:qb,multiplicity:mb});
        const parallel=ma+mb-1===multiplicity;
        check(parallel||Math.abs(ma-mb)+1===multiplicity,'Fragment spins and total multiplicity do not match parallel or antiparallel coupling.');
        const body=['%eda','  Frag1 "BP86 def2-TZVP"','  Frag2 "BP86 def2-TZVP"','  Frag1_C '+qa,'  Frag2_C '+qb,
          '  Frag1_M '+ma,'  Frag2_M '+mb];
        if(!parallel)body.push('  Frag'+(ma<=mb?1:2)+'_SF true');
        blocks.push([...body,'end'].join('\n'));
      }
    }
    const maxZ=Math.max(...atoms.map(a=>Molecule.elements.indexOf(a.el)));
    if(id==='zora'||id==='dkh2'){
      const heavy=[...new Set(atoms.map(a=>a.el).filter(el=>Molecule.elements.indexOf(el)>36))];
      check(!heavy.some(e=>e==='Fr'||e==='Ra'),'The preset SARC tables exclude Fr and Ra.');
      if(heavy.length)blocks.push(['%basis',...heavy.map(el=>'  NewGTO '+el+' "SARC-'+(id==='dkh2'?'DKH':'ZORA')+'-TZVP" end'),'end'].join('\n'));
    }else check(maxZ<=(['led','f12'].includes(id)?18:36),'Preset basis coverage is restricted. Use the native editor for other elements.');
    const lines=['! '+(routes[id]||'def2-SVP')+' TightSCF','%maxcore '+Math.floor(.75*o.memoryMB/o.cores)];
    if(o.cores>1)lines.push('%pal nprocs '+o.cores+' end');
    return [...lines,...blocks,'* xyz '+charge+' '+multiplicity,...atoms.map((a,i)=>a.el+tag[i]+' '+xyz(a)),'*',''].join('\n');
  }
  function dftb(m){
    check(m.multiplicity===1,'This SCC-DFTB preset requires a closed shell.');
    const types=[...new Set(m.atoms.map(a=>a.el))];
    check(types.every(el=>['H','C','N','O'].includes(el)),'This SCC-DFTB preset supports H, C, N and O.');
    return ['Geometry = GenFormat {','  '+m.atoms.length+' C','  '+types.join(' '),
      ...m.atoms.map((a,i)=>'  '+(i+1)+' '+(types.indexOf(a.el)+1)+' '+xyz(a)),'}',
      'Hamiltonian = DFTB {','  SCC = Yes','  Charge = '+m.charge,'  MaxAngularMomentum {',
      ...types.map(el=>'    '+el+' = "'+(el==='H'?'s':'p')+'"'),'  }',
      '  SlaterKosterFiles = Type2FileNames {','    Prefix = "./sk/"','    Separator = "-"','    Suffix = ".skf"','  }','}',''].join('\n');
  }
  function build(id,molecule,options={}){
    const engine=methodOf(id),m=geometry(molecule),valid=fields(id);
    check(options&&typeof options==='object'&&!Array.isArray(options)&&Object.keys(options).every(k=>valid.includes(k)),'Unexpected specialist setting.');
    const o={cores:1,memoryMB:2048,...options};
    if(engine!=='dftb'){
      int(o.cores,1,256,'CPU');
      int(o.memoryMB,o.cores*256,16777216,'Total memory MB');
    }
    if(engine==='gaussian'&&!o.masses&&molecule.atoms.some(a=>a.mass))o.masses=molecule.atoms.map(a=>a.mass||0);
    const text=engine==='gaussian'?gaussian(id,m,o):engine==='orca'?orca(id,m,o):dftb(m);
    const filename=engine==='dftb'?'dftb_in.hsd':'aether-'+id+(engine==='gaussian'?'.gjf':'.inp');
    const types=[...new Set(m.atoms.map(a=>a.el))];
    return {engine,filename,text,parameters:engine==='dftb'?types.flatMap(x=>types.map(y=>x+'-'+y+'.skf')):[]};
  }
  globalThis.Specialist=Object.freeze({engines,catalog,build,fields,methodOf});
  if(typeof document==='undefined')return;
  installRecipes();
  function installRecipes(){
    const node=k=>document.getElementById('recipe'+k);
    const button=(k,s,main=false)=>'<button type="button" class="btn'+(main?' primary':'')+'" id="recipe'+k+'">'+s+'</button>';
    const label={
      cores:['CPU threads','CPU スレッド数'],memoryMB:['Total memory · MB','合計メモリ · MB'],
      laserNM:['Incident wavelength · nm','入射光波長 · nm'],steps:['IRC · MaxPoints','IRC · 最大点数'],
      masses:['Isotope masses · u, 0 = default','同位体質量 · u、0 は標準値'],product:['Product · XYZ','生成物 · XYZ'],
      guess:['Transition structure guess · XYZ','遷移状態の初期構造 · XYZ'],root:['Target root','対象状態'],roots:['Roots','状態数'],
      orbitals:['Active orbitals','活性軌道数'],electrons:['Active electrons','活性電子数'],holes:['RAS1 · max holes','RAS1 · 最大ホール数'],
      particles:['RAS3 · max particles','RAS3 · 最大粒子数'],ras1:['RAS1 orbitals','RAS1 軌道数'],ras3:['RAS3 orbitals','RAS3 軌道数'],
      secondSpin:['Second multiplicity','第 2 多重度'],secondRoots:['Second root count','第 2 多重度の状態数'],
      maxM:['DMRG · MaxM','DMRG · MaxM'],nucleus:['Nuclei by element','対象元素'],
      fragmentA:['Fragment A · atom numbers','断片 A · 原子番号'],chargeA:['A · charge','A · 電荷'],spinA:['A · multiplicity','A · 多重度'],spinB:['B · multiplicity','B · 多重度']
    };
    function note(id){
      if(['qst2','qst3'].includes(id))return lang('The current geometry is the reactant. Paste matching XYZ structures in exactly the same atom order. Verify one imaginary mode and both IRC endpoints.',
        '現在の構造を反応物とします。同じ原子順で XYZ を貼り付けます。虚振動が 1 つであることと IRC 両端を確認してください。');
      if(id==='dmrg')return lang('DMRG-CI with a single CAS iteration. The ORCA BLOCK interface requires Linux. Check active orbitals, ordering and convergence with MaxM.',
        'CAS 反復 1 回の DMRG-CI です。ORCA の BLOCK は Linux 専用です。活性軌道、順序、MaxM 依存性を検証してください。');
      if(activeKeys.includes(id))return lang('Review the starting orbitals, spin, root space and orbital ordering before calculating. RAS2 contains the remaining active orbitals.',
        '計算前に初期軌道、スピン、状態数、軌道順を確認してください。RAS2 は残りの活性軌道です。');
      if(fragments.includes(id))return lang('List atom numbers starting at 1, separated by commas. The remainder forms fragment B. EDA uses charge conservation and checks spin coupling.',
        '断片 A の原子番号を 1 からのカンマ区切りで指定します。残りは B です。EDA は電荷保存とスピン結合を確認します。');
      if(id==='scc')return lang('Provide a consistent set of Slater–Koster files in ./sk/. Required pairs are listed below. No parameters are downloaded.',
        '整合した Slater–Koster ファイルを ./sk/ に用意します。必要なペアを下に示します。パラメータの取得は行いません。');
      if(id==='mossbauer')return lang('The calculation requests ⁵⁷Fe field gradients and densities. Isomer shifts require an appropriate calibration.',
        '⁵⁷Fe の電場勾配と核位置電子密度を要求します。異性体シフトを得るには適切な検量が必要です。');
      if(['dkh2','zora'].includes(id))return lang('Relativistic def2 through Kr, explicit SARC orbital basis on Rb–Rn and Ac–Lr. Check the all-electron basis listing.',
        'Kr までは相対論用 def2、Rb～Rn、Ac～Lr は SARC を指定します。全電子基底を出力で確認してください。');
      if(id==='ci')return lang('This is an approximate S₀/S₁ search with single-reference TDDFT. Validate the crossing using a multireference treatment.',
        '単一参照の時間依存 DFT による S₀/S₁ 交差探索です。多参照法でも交差を検証してください。');
      if(['vcd','roa','isotope','anharmonic','rotor'].includes(id))return lang('Use a stationary geometry at this method and basis. Specify one mass per atom in input order, with zero for default masses.',
        '同じ手法・基底で最適化した構造を使います。原子ごとに入力順で質量を指定し、標準質量には 0 を使います。');
      return lang('Inspect element coverage, charge, multiplicity, basis and engine-specific defaults. Consult docs/specialist.md for limitations.',
        '元素対応、電荷、多重度、基底、エンジンの既定値を確認してください。制限事項は docs/specialist.md に記載しています。');
    }
    actions.recipes=()=>{
      const {atoms}=state.m;
      show(lang('Specialist methods','専門計算'),'',[
        named(),'<p>'+lang('Export input text for a separately installed engine. This panel does not launch a calculation. Review each deck against your installed version.',
          '別途導入したエンジン用に計算入力を出力します。この画面から実行はしません。使用するバージョンに合わせて内容を確認してください。')+'</p>',
        '<div class="split">'+select(lang('Engine','エンジン'),'recipeEngine',engines)+select(lang('Method','手法'),'recipeMethod',{})+
          field(lang('Charge','電荷'),'recipeCharge',state.m.charge,'number','step="1"')+
          field(lang('Multiplicity','多重度'),'recipeSpin',state.m.multiplicity||1,'number','step="1"')+'</div>',
        '<details><summary>'+lang('Atom numbers','原子番号')+'</summary><pre style="max-height:160px;overflow:auto">'+
          atoms.map((a,i)=>esc((i+1)+' · '+a.el+' '+xyz(a))).join('\n')+'</pre></details>',
        '<div id="recipeFields"></div><p class="small" id="recipeNote"></p>',
        '<div id="recipeError" class="note error" role="alert" hidden></div>',
        '<textarea rows="11" class="mono" id="recipePreview" readonly spellcheck="false" translate="no" wrap="off" aria-label="Generated input"></textarea>',
        '<div id="recipeParameters" class="small"></div>',
        bar(button('Edit',lang('Open in native editor','入力エディタで開く'))+button('Copy',lang('Copy','コピー'))+
          button('Save',lang('Save input','入力を保存'),true))
      ].join(''),true);
      const val=k=>node(k).value;
      const source=()=>({...state.m,charge:node('Charge').valueAsNumber,multiplicity:node('Spin').valueAsNumber});
      const collect=()=>{
        const o={};
        for(const key of fields(val('Method'))){
          const el=node(key);
          if(['fragmentA','masses'].includes(key)){
            const text=el.value.trim();
            const values=text?text.split(/[,\s]+/).map(x=>/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)$/.test(x)?Number(x):NaN):[];
            o[key]=values;
          }else o[key]=el.type==='number'?el.valueAsNumber:el.value;
        }
        return build(val('Method'),source(),o);
      };
      const refresh=()=>{
        const id=val('Method');
        node('Note').textContent=note(id);
        node('Error').hidden=true;
        node('Preview').value='';
        node('Parameters').textContent='';
        node('Edit').hidden=val('Engine')==='dftb';
        try{
          const r=collect();
          node('Preview').value=r.text;
          if(r.parameters.length)node('Parameters').textContent='./sk/ · '+r.parameters.join(', ');
          node('Save').textContent=r.filename+' ↓';
        }catch(e){node('Error').hidden=false;node('Error').textContent=e.message}
        for(const k of ['Edit','Copy','Save'])node(k).disabled=!node('Error').hidden;
      };
      const render=()=>{
        const id=val('Method'),defaults={cores:1,memoryMB:2048,laserNM:532,steps:24,roots:activeKeys.includes(id)?1:5,root:1,
          electrons:id==='ras'?4:2,orbitals:id==='ras'?4:2,ras1:1,ras3:1,holes:1,particles:1,secondSpin:source().multiplicity+2,
          secondRoots:1,maxM:1000,chargeA:0,spinA:1,spinB:1};
        const more=[];
        node('Fields').innerHTML='<div class="split">'+fields(id).map(k=>{
          const title=lang(...label[k]);
          if(['product','guess'].includes(k)){
            more.push('<label>'+title+'<textarea id="recipe'+k+'" class="mono" rows="5" placeholder="XYZ" spellcheck="false"></textarea></label>');
            return '';
          }
          if(k==='masses'||k==='fragmentA'){
            const v=k==='masses'&&atoms.some(a=>a.mass)?atoms.map(a=>a.mass||0).join(', '):'';
            more.push(field(title,'recipe'+k,v,'text','placeholder="'+(k==='masses'?'2.01410178, 0':'1, 2, 3')+'"'));
            return '';
          }
          if(k==='nucleus')return select(title,'recipe'+k,Object.fromEntries(atoms.map(a=>[a.el,a.el])));
          return field(title,'recipe'+k,defaults[k],'number','step="1"');
        }).join('')+'</div>'+more.join('');
        refresh();
      };
      const fill=()=>{
        const menu=node('Method');
        menu.replaceChildren(...Object.entries(catalog[val('Engine')]).map(([k,title])=>new Option(title,k)));
        render();
      };
      node('Engine').onchange=fill;
      node('Method').onchange=render;
      for(const k of ['Spin','Charge','Fields'])node(k).oninput=refresh;
      node('Copy').onclick=()=>copyText(collect().text);
      node('Save').onclick=()=>{
        const r=collect();
        download(r.filename,new Blob([new TextEncoder().encode(r.text)],{type:'text/plain;charset=utf-8'}));
      };
      node('Edit').onclick=()=>{
        const r=collect();
        if(r.engine!=='dftb')openInputDeck(r.text,r.filename);
      };
      fill();
    };
  }
})();
