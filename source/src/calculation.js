// Shared canonical request. The rendering process and paired API use this exact translator.
;(()=>{
  'use strict';
  if(!globalThis.AetherSCFRules&&typeof require==='function')require('./scf-rules.js');
  const check=(ok,why)=>{if(!ok)throw Error(why)};
  const tr=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const fold=x=>String(x).normalize('NFKC').trim().toLowerCase().replace(/[‐‑‒–—−]/g,'-').replace(/ω/g,'w').replace(/∗/g,'*');
  const aliases={pbe1pbe:'pbe0',pbepbe:'pbe',gd3bj:'d3bj',gd3:'d3zero','d3(bj)':'d3bj',
    'm06-l':'m06l','m06-hf':'m06hf','mn15-l':'mn15l','b3lypg':'b3lyp/g','wb97x-d4':'wb97x-d4',
    optimize:'opt',optimization:'opt',frequency:'freq',frequencies:'freq','opt+freq':'optfreq','singlepoint':'sp','lda-x':'lda'};
  function key(x){
    const k=fold(x).replace(/\s+/g,'').replace(/^(6-?31(?:1)?(?:\+{1,2})?g)\(d(,p)?\)$/,(_,s,p)=>s+(p?'**':'*'))
      .replace(/^(3|6)(21g|31)/,'$1-$2').replace(/^sto3g$/,'sto-3g')
      .replace(/^(ma-?)?def2-?(?=[stq])/,(s,ma)=>(ma?'ma-':'')+'def2-').replace(/^(aug-?)?cc-?pv/,(s,aug)=>(aug?'aug-':'')+'cc-pv')
      .replace(/^(dlpno|scs|sos|ri)(mp2|ccsd)/,'$1-$2').replace(/^camb3lyp$/,'cam-b3lyp').replace(/^m062x$/,'m06-2x');
    return Object.hasOwn(aliases,k)?aliases[k]:k;
  }
  const orcaBasis=b=>b==='6-31g*'?'6-31g(d)':b==='6-31g**'?'6-31g(d,p)':b;
  const orcaFields=['solver','fit','jfit','cfit','pno','grid','core'];
  const active=o=>Object.keys(o||{}).length>0;
  const names=()=>({...PySCFOptions.bases,...OrcaLab.choices.basis});
  const methods=()=>({...PySCFOptions.methods,...OrcaLab.choices.method,rohf:'ROHF','dlpno-ccsd(t0)':'DLPNO-CCSD(T0)',lda:'LDA-X'});
  const versions={rhf:'RHF',uhf:'UHF',rohf:'ROHF',mp2:'MP2','scs-mp2':'SCS-MP2',lda:'LDA-X'};
  const defaults={method:'rhf',basis:'sto-3g',task:'sp',engine:'auto',resources:'local',dispersion:'none',solvent:'none',scf:'default',cores:1,memoryMB:1024,minutes:30};
  function normalize(input){
    const p={...input};
    if(p.basis && typeof p.basis==='object'&&!Array.isArray(p.basis)){
      check(!p.basisMap,'Specify basis overrides only once');
      const {default:uniform,...map}=p.basis;p.basis=uniform;p.basisMap=map;
    }
    if(p.basisMap!==undefined){
      check(p.basisMap&&typeof p.basisMap==='object'&&!Array.isArray(p.basisMap),'Expected basis assignments');
      const map=Object.create(null);
      for(const [raw,v] of Object.entries(p.basisMap)){
        const k=fold(raw).replace(/^atom:(?=[1-9][0-9]*$)/,'').replace(/^[a-z]/,s=>s.toUpperCase());
        check(/^([A-Z][a-z]?|[1-9][0-9]*)$/.test(k)&&!Object.hasOwn(map,k)&&typeof v==='string','Invalid basis override · '+raw);
        map[k]=key(v);
      }
      p.basisMap={...map};
    }
    for(const k of ['basis','method','engine','resources','dispersion','scf','solvent','task','ecp'])if(p[k]!=null){
      check(typeof p[k]==='string','Expected text · '+k);p[k]=key(p[k]);
    }
    return p;
  }
  function parse(line,base={}){
    check(typeof line==='string'&&line.length<2048&&!/[\r\n]/.test(line),'Expected a keyword line');
    const text=fold(line);
    const words=text.replace(/^(?:!|#(?:[pnt](?=\s))?)\s*/,'')
      .replace(/\s*([,=/-])\s*/g,'$1').replace(/\s*\(\s*/g,'(').replace(/\s*\)/g,')')
      .replace(/\b(b3lyp)\/g(?=$|\s|\/)/g,'$1g').replace(/\/(?!(?:jk?|c|2026)(?=\s|$))/g,' ')
      .replace(/\b(empiricaldispersion|empdisp)=(gd3bj|gd3)\b/g,'$2')
      .replace(/\b(dlpno|scs|sos|ri)\s+(ccsd|mp2)/g,'$1-$2').replace(/\bcam\s+b3lyp\b/g,'cam-b3lyp')
      .replace(/\b(def2|sto|aug|cc)\s+(?=sv|tz|qz|3g|cc|pv)/g,'$1-')
      .replace(/\bw\s+b97x/g,'wb97x').replace(/\b(6-31(?:1)?\+{0,2}g)\s+(\*{1,2})/g,'$1$2')
      .replace(/\bsingle\s+point\b/g,'sp').replace(/\bopt\s*\+\s*freq\b/g,'optfreq').split(/\s+/).map(key);
    const changes={},set=(k,v)=>{check(!Object.hasOwn(changes,k),'Duplicate '+k);changes[k]=v};
    const tasks=[],orca={};
    const put=(k,v)=>{check(!Object.hasOwn(orca,k),'Duplicate ORCA option · '+k);orca[k]=v};
    for(const w of words){
      const field=orcaFields.find(k=>Object.hasOwn(OrcaLab.choices[k],w));
      if(field){put(field,w);continue}
      if(w==='cosx26'){put('cosx26',true);continue}
      if(w==='l-opt'){put('largeOpt',true);tasks.push('opt');continue}
      if(w==='numfreq'){put('numFreq',true);tasks.push('freq');continue}
      if(/^xc\(.+\)$/.test(w)){set('method','custom-xc');set('pyscf',{...base.pyscf,functional:w.slice(3,-1).toUpperCase()})}
      else if(Object.hasOwn(methods(),w))set('method',w);
      else if(Object.hasOwn(names(),w)||Object.hasOwn(base.customBases||{},w))set('basis',w);
      else if(PySCFOptions.tasks.includes(w))tasks.push(w);
      else if(Object.hasOwn(OrcaLab.choices.dispersion,w))set('dispersion',w);
      else if(Object.hasOwn(OrcaLab.choices.convergence,w))set('scf',w);
      else if(/^cpcm\([a-z]+\)$/.test(w))set('solvent',w.slice(5,-1));
      else if(/^ddcosmo\([\d.]+\)$/.test(w)){set('solvent','ddcosmo');set('epsilon',Number(w.slice(8,-1)))}
      else throw Error('Unsupported keyword · '+w);
    }
    if(changes.method==='surff'&&!changes.basis)changes.basis='none';
    check(changes.method&&changes.basis,'Specify method and basis');
    check(tasks.length<=1||tasks.length===2&&tasks.includes('opt')&&tasks.includes('freq'),'Conflicting tasks');
    const result={...defaults,...base,solvent:'none',scf:'default',dispersion:'none',task:tasks.length===2?'optfreq':tasks[0]||'sp',...changes};
    delete result.dialect;
    if(active(orca))result.orca=orca;else delete result.orca;
    if(changes.method==='b3lyp'&&/^[#!]/.test(text))result.dialect=text.startsWith('#')?'gaussian':'orca';
    if(changes.method!=='custom-xc'&&base.method==='custom-xc'&&base.pyscf?.functional){
      const {functional,...rest}=base.pyscf;
      result.pyscf=rest;
    }
    return result;
  }
  function route(p){
    const special=p.orca||{},extras=orcaFields.map(k=>OrcaLab.choices[k][special[k]]);
    if(special.cosx26)extras.push('COSX26');
    return [p.method==='b3lyp'&&p.dialect? (p.dialect==='gaussian'?'#p':'!'):'',p.method==='custom-xc'&&p.pyscf?.functional?'XC('+p.pyscf.functional+')':methods()[key(p.method)]&&key(p.method)!=='ghf'?key(p.method).toUpperCase():p.method,names()[key(p.basis)]||p.basis,
      ...extras,OrcaLab.choices.dispersion[p.dispersion],OrcaLab.choices.convergence[p.scf],
      p.solvent==='ddcosmo'?'ddCOSMO('+p.epsilon+')':p.solvent&&p.solvent!=='none'?'CPCM('+p.solvent+')':'',
      special.largeOpt?'L-Opt':special.numFreq?(p.task==='optfreq'?'Opt NumFreq':'NumFreq'):p.task==='optfreq'?'Opt Freq':String(p.task||'sp').toUpperCase()].filter(Boolean).join(' ').replace(/^SURFF None\b/,'SURFF');
  }
  function build(molecule,input,available=[],budget={},orcaVersion=null){
    check(input&&typeof input==='object'&&!Array.isArray(input),'Expected calculation settings');
    input=normalize(input);
    const allowed=new Set([...Object.keys(defaults),'charge','multiplicity','basisMap','customBases','epsilon','ecp','pyscf','psi4','dialect','orca']);
    check(Object.keys(input).every(k=>allowed.has(k)),'Unsupported settings · '+Object.keys(input).filter(k=>!allowed.has(k)).join(', '));
    const p={...defaults,...input},method=key(p.method),basis=key(p.basis),{task,cores,memoryMB}=p;
    const {name,atoms,charge,multiplicity,electrons}=External.request({...molecule,format:'aether.project.v1',charge:p.charge??molecule.charge??0,multiplicity:p.multiplicity??molecule.multiplicity??1});
    const base={name,atoms,charge,multiplicity,cores,memoryMB,task,method,basis};
    check(electrons>0,'At least one electron is required.');
    check(p.dialect===undefined||method==='b3lyp'&&['orca','gaussian'].includes(p.dialect),'Check B3LYP dialect.');
    if(p.orca!==undefined)check(p.orca&&typeof p.orca==='object'&&!Array.isArray(p.orca)&&Object.keys(p.orca).every(k=>[...orcaFields,'cosx26','largeOpt','numFreq'].includes(k)),'Unsupported advanced ORCA settings.');
    for(const k of ['pyscf','psi4','customBases'])if(p[k]!==undefined)check(p[k]&&typeof p[k]==='object'&&!Array.isArray(p[k]),'Expected options · '+k);
    check(Object.hasOwn(methods(),method),'Unknown method · '+method);
    check(Object.hasOwn(names(),basis)||Object.hasOwn(p.customBases||{},basis),'Unknown basis · '+basis);
    check(['local','slurm'].includes(p.resources)&&['auto','native','pyscf','orca','psi4','gaussian'].includes(p.engine),'Unsupported compute location or engine');
    check(Number.isInteger(cores)&&cores>0&&cores<=1024&&Number.isInteger(memoryMB)&&memoryMB>=cores*256&&memoryMB<=16777216,'Check CPU and memory limits');
    check(PySCFOptions.tasks.includes(task),'Unknown task');
    check(p.dispersion==='none'||Object.hasOwn(OrcaLab.choices.dispersion,p.dispersion),'Unknown dispersion model');
    check(p.scf==='default'||Object.hasOwn(OrcaLab.choices.convergence,p.scf),'Unknown SCF preset');
    check(['none','ddcosmo'].includes(p.solvent)||Object.hasOwn(OrcaLab.choices.solvent,p.solvent),'Unknown solvent');
    const mixed=active(p.basisMap);
    const onlyPy=[basis,...Object.values(p.basisMap||{})].some(b=>Object.hasOwn(p.customBases||{},b))||p.solvent==='ddcosmo'||active(p.pyscf)||p.ecp&&p.ecp!=='none';
    const onlyOrca=active(p.orca)||p.dispersion!=='none'||p.scf!=='default'||!['none','ddcosmo'].includes(p.solvent);
    const derivatives=atoms.length>=2&&['opt','freq','optfreq'].includes(task)&&method!=='lda'&&
      (!method.endsWith('mp2')||p.engine==='native');
    const native=Object.hasOwn(versions,method)&&(task==='sp'||derivatives&&method!=='rohf')&&['3-21g','6-31g','sto-3g'].includes(basis)&&!onlyPy&&!onlyOrca&&
      (method==='uhf'||method==='rohf'&&task==='sp'||multiplicity===1)&&!PySCFOptions.profile(atoms).heavy;
    function resolve(engine){
    check(p.resources!=='slurm'||engine==='pyscf','Slurm uses the PySCF template.');
    check(!mixed||engine==='pyscf'||engine==='orca','Mixed bases require PySCF or ORCA.');
    check(!onlyPy||engine==='pyscf','Use PySCF for custom bases, ECP, ddCOSMO or PySCF options.');
    check(!onlyOrca||engine==='orca','This preset requires ORCA. Choose ORCA or Automatic.');
    check(!active(p.psi4)||engine==='psi4','Psi4 settings require Psi4');
    check(p.dialect!=='orca'||engine==='orca','ORCA B3LYP uses VWN5. Remove ! for generic B3LYP.');
    check(p.dialect!=='gaussian'||engine!=='psi4','Gaussian B3LYP convention requires a verified implementation.');
    const spec={...base,engine};
    let deck=null;
    if(p.resources==='slurm'){
      check(!onlyPy&&!onlyOrca&&!mixed&&multiplicity===1&&memoryMB%1024===0,'Slurm requires a singlet, uniform basis, whole GiB and no extra settings.');
      check(['rhf','pbe0'].includes(method),'Slurm supports RHF and PBE0.');
      deck=Cluster.script(spec,{method:method.toUpperCase(),task,basis,cpus:cores,minutes:p.minutes,memory:memoryMB/1024});
    }else if(engine==='native'){
      check(native&&cores===1,'Browser engine cannot run these conditions. Select another engine.');
      const size=atoms.reduce((n,a)=>{const z=PySCFOptions.elements.indexOf(a.el);return n+(basis==='sto-3g'?[1,5,9]:[2,9,13])[z<=2?0:z<=10?1:2]},0);
      const limit=globalThis.AetherSCFRules?.basisLimit(method,task)??(method==='lda'?24:64);
      check(atoms.length<=64&&size<=limit,'Browser AO limit exceeded.');
      check(electrons+multiplicity-1<=size*2&&(!method.endsWith('mp2')||electrons<size*2),'Insufficient orbitals.');
    }else if(engine==='pyscf'){
      check(!['customBases','basisMap','solvent','epsilon','ecp'].some(k=>Object.hasOwn(p.pyscf||{},k)),'Specify basis, ECP and solvent in the top-level fields');
      const map=p.basisMap||{},required=new Set([basis,...Object.values(map)]);
      const customBases=Object.fromEntries(Object.entries(p.customBases||{}).filter(([k])=>required.has(k)));
      const o={...p.pyscf,customBases,basisMap:map,solvent:p.solvent,ecp:p.ecp||'none'};
      if(p.solvent==='ddcosmo')o.epsilon=p.epsilon;
      spec.pyscf=PySCFOptions.validate({...base,pyscf:o});
    }else if(engine==='orca'){
      const orcaLab={...p.orca};
      if(['tda','tddft'].includes(task)){
        spec.task='sp';
        Object.assign(orcaLab,{property:'uv-vis',nRoots:5,tda:task==='tda'});
      }
      spec.basis=orcaBasis(basis);
      if(p.dialect==='gaussian')spec.method='b3lyp/g';
      if(mixed)orcaLab.basisMap=Object.fromEntries(Object.entries(p.basisMap).map(([k,v])=>[k,orcaBasis(v)]));
      if(method.startsWith('rijk-')&&!orcaLab.jfit)orcaLab.jfit='def2/jk';
      if(!orcaLab.cfit&&(method.startsWith('dlpno-')||method==='ri-mp2'||method.startsWith('rijk-'))){
        check(!mixed&&Object.hasOwn(OrcaLab.choices.cfit,basis+'/c'),'Use ORCA Advanced to choose a matching /C basis.');
        orcaLab.cfit=basis+'/c';
      }
      if(p.solvent!=='none')Object.assign(orcaLab,{solvation:'cpcm',solvent:p.solvent});
      if(p.dispersion!=='none')orcaLab.dispersion=p.dispersion;
      if(p.scf!=='default')orcaLab.convergence=p.scf;
      Object.assign(spec,OrcaLab.validate({...spec,orcaLab}));
      deck=OrcaLab.write(spec);
    }else if(engine==='psi4'){
      check(['rhf','pbe0','b3lyp','dlpno-ccsd','dlpno-ccsd(t0)','dlpno-ccsd(t)'].includes(method)&&['cc-pvdz','cc-pvtz','def2-svp','def2-tzvp'].includes(basis)&&multiplicity===1&&task==='sp'&&!PySCFOptions.profile(atoms).heavy,'Unsupported Psi4 pairing');
      const o=p.psi4||{},local=method.startsWith('dlpno-');
      check(Object.keys(o).every(k=>['pno','cosx','freezeCore'].includes(k))&&['loose','normal','tight'].includes(o.pno??'normal')&&
        typeof (o.cosx??false)==='boolean'&&typeof (o.freezeCore??true)==='boolean','Unsupported Psi4 settings.');
      check(local?electrons>=4:!o.freezeCore&&(!o.pno||o.pno==='normal'),'Check occupied pairs and PNO settings.');
      spec.psi4={cosx:o.cosx??false,pno:o.pno??'normal',freezeCore:o.freezeCore??local};
    }else{
      check(['rhf','uhf','mp2','b3lyp','pbe0'].includes(method)&&['sto-3g','6-31g','cc-pvdz'].includes(basis)&&['sp','freq','opt','optfreq'].includes(task),'Use the Gaussian input editor for this setting');
      check((multiplicity===1||method!=='rhf')&&(task==='sp'||atoms.length>1)&&!PySCFOptions.profile(atoms).heavy,'Check Gaussian elements and spin.');
      deck=Diagnostics.input(spec);
    }
    return {spec,deck};
    }
    const choices=new Map();
    // Prefer an available engine with analytic derivatives for these tasks.
    const order=derivatives?['pyscf','orca','psi4','gaussian','native']:['native','pyscf','orca','psi4','gaussian'];
    const candidates=order.map(engine=>{
      const connected=engine==='native'||available.includes(engine);
      try{
        const x=resolve(engine);
        choices.set(engine,x);
        const needs7=engine==='orca'&&OrcaLab.requires7(x.spec);
        const status=p.resources==='slurm'?'export':!connected?'disconnected':needs7&&!/^7\./.test(orcaVersion||'')?'version':engine!=='native'&&(cores>budget.maxCores||memoryMB>budget.maxMemoryMB)?'budget':'ready';
        const note=(needs7?'ORCA 7.x · '+(orcaVersion||'?')+' · ':'')+describe(x.spec,p.resources);
        return {engine,connected,status,note};
      }catch(err){return {engine,connected,status:'unsupported',note:err.message}}
    });
    const score={ready:0,export:0,budget:1,disconnected:2,version:2,unsupported:3};
    candidates.sort((a,b)=>score[a.status]-score[b.status]);
    const chosen=p.engine==='auto'?candidates[0]:candidates.find(c=>c.engine===p.engine);
    const fail=message=>{throw Object.assign(Error(message),{candidates})};
    if(p.engine==='auto'&&chosen.status==='disconnected'&&chosen.engine==='gaussian'&&method==='mp2'&&task.endsWith('freq'))
      fail(tr('For MP2 frequencies select Gaussian explicitly to prepare its deck.','MP2振動解析はGaussianを明示的に選んで入力を作成してください。'));
    if(chosen.status==='unsupported'){
      const why=p.engine==='auto'?candidates.find(c=>c.engine===(onlyOrca?'orca':'pyscf')):chosen;
      fail(why.note);
    }
    if(p.engine==='auto'&&method==='dlpno-ccsd(t)'&&!active(p.psi4)&&!active(p.orca))
      fail(tr('Choose the triples convention explicitly. ORCA (T) = T0, Psi4 (T) = iterative.','三重励起の近似を指定してください。ORCA (T) は T0、Psi4 (T) は反復法です。'));
    const {spec,deck}=choices.get(chosen.engine);
    const ready=['ready','export'].includes(chosen.status);
    const operation=chosen.status==='budget'?'budget':p.resources==='slurm'?'export':ready?'run':'connect';
    const warnings=[];
    if(spec.engine==='native'&&derivatives)warnings.push(tr('Numerical derivatives require many single points.','数値微分のため、多数の一点計算を行います。'));
    if(spec.engine==='orca'&&OrcaLab.requires7(spec))warnings.push(tr('Requires ORCA 7.x. No downgrade.','ORCA 7.xが必要です。旧版の手法には置換しません。'));
    if(method==='surff')warnings.push(tr('Fixed-topology force field. Do not use for bond breaking.','結合を固定する力場です。結合切断には使えません。'));
    if(spec.engine==='orca'&&spec.orcaLab.property==='uv-vis')warnings.push(tr('ORCA vertical spectrum · five roots.','ORCAの垂直励起スペクトル · 5状態。'));
    if(['sto-3g','3-21g','6-31g'].includes(basis))warnings.push(tr('Small basis. Check convergence with polarization functions.','小さな基底です。分極関数を加えて収束を確認してください。'));
    if(charge<0&&!/aug|\+|d$|^ma-/.test(basis))warnings.push(tr('Anion. Test diffuse functions.','陰イオンです。拡散関数を検討してください。'));
    if(mixed)warnings.push(tr('Mixed basis. Check balance across atoms.','混合基底です。原子間のバランスを確認してください。'));
    if(method.startsWith('dlpno-'))warnings.push(tr('PNO thresholds and pair screening differ across engines.','エンジンによりPNO閾値と電子対の選別が異なります。'));
    if(method==='b3lyp')warnings.push(tr('Check the VWN variant and DFT grid.','VWNの種類と積分格子を確認してください。'));
    if(p.resources==='slurm'&&task.endsWith('freq')&&method==='pbe0')warnings.push(tr('Analytic RKS Hessian omits XC grid response.','RKSの解析ヘッセ行列ではXC格子の応答を省きます。'));
    return {spec,deck,ready,route:route(p),resources:p.resources,operation,candidates,warnings};
  }
  function describe(s,resources){
    const local=s.method.startsWith('dlpno-'),b3=s.method.startsWith('b3lyp');
    if(resources==='slurm')return tr('Script only · Linux, PySCF, SciPy','スクリプト出力のみ · Linux、PySCF、SciPy');
    if(s.engine==='native')return s.method==='lda'?'LDA-X · 24 AO':'1 CPU · '+(globalThis.AetherSCFRules?.basisLimit(s.method,s.task)??64)+' AO';
    if(s.engine==='psi4')return [s.psi4.cosx?'COSX':'DF',local?s.psi4.pno+' PNO':'',local&&s.psi4.freezeCore?'Frozen core':'',s.method.endsWith('(t)')?'Iterative (T)':s.method.endsWith('(t0)')?'T0':''].filter(Boolean).join(' · ');
    if(s.engine==='orca')return [b3?(s.method==='b3lyp/g'?'B3LYP/G · VWN3':'B3LYP · VWN5'):'',s.orcaLab.basisMap?'NewGTO':'',s.orcaLab.cfit||'',s.method==='dlpno-ccsd(t)'?'T0':s.method.endsWith('(t1)')?'Iterative T1':'',s.orcaLab.dispersion?.toUpperCase()].filter(Boolean).join(' · ')||'ORCA defaults';
    if(s.engine==='pyscf')return [s.pyscf.ri?'RI':s.pyscf.sgx?'SGX':'PySCF',b3?'LibXC B3LYP · grid '+s.pyscf.grid:'',s.pyscf.frozen?'Frozen '+s.pyscf.frozen:''].filter(Boolean).join(' · ');
    return b3?'B3LYP · VWN3':'Gaussian defaults';
  }
  function suggest(goal,p={}){
    const presets={screen:[p.multiplicity>1?'uhf':'rhf','sto-3g','sp'],geometry:['pbe0','def2-svp','opt'],frequencies:['pbe0','def2-svp','freq'],
      minimum:['pbe0','def2-svp','optfreq'],energy:['pbe0','def2-tzvp','sp'],excitation:['cam-b3lyp','aug-cc-pvdz','tda']};
    check(Object.hasOwn(presets,goal),'Unknown goal');
    const [method,basis,task]=presets[goal];
    return {...p,method,basis,task};
  }
  globalThis.Calculation=Object.freeze({normalize,build,parse,route,defaults,methods,names,key,suggest});
})();
