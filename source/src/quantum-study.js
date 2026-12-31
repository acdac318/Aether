;(()=>{
'use strict';
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const ready=()=>!!globalThis.studyAPI?.ready();
const labels={'NEO-HF':'NEO-HF','NEO-DFT':'NEO-DFT','NEO-TDDFT':'NEO-TDDFT','NEO-MP2':'NEO-MP2','NEO-CCSD':'NEO-CCSD','NEO-CCSD(T)':'NEO-CCSD(T)','NEO-CASCI':'NEO-CASCI','NEO-CASSCF':'NEO-CASSCF','NEO-FCI':'NEO-FCI',TDA:'TDA · '+t('Absorption / emission','吸収・発光'),DeltaSCF:'ΔSCF · MOM / GMH'};
const epc=kind=>kind==='NEO-DFT'||kind==='NEO-TDDFT';
const hasRoots=k=>['NEO-TDDFT','NEO-CASCI','NEO-FCI','TDA','DeltaSCF'].includes(k);
const limit=k=>epc(k)?4:k==='NEO-CASSCF'?1:['NEO-FCI','NEO-CASCI'].includes(k)?2:8;
const fmt=(n,k=6)=>Number.isFinite(n)?n.toFixed(k):'—';
const csv=rows=>rows.map(row=>row.map(x=>Number.isFinite(x)?x:'').join(',')).join('\r\n');
const jobFor=(m,kind,options={})=>{
  if(!Object.hasOwn(labels,kind))throw Error('Unknown quantum method');
  return {...{basis:'6-31g',method:epc(kind)?'pbe0':'rhf',cores:1,memoryMB:768,maxSeconds:600},...options,
    name:m.name||'Molecule',charge:m.charge??0,multiplicity:m.multiplicity??1,kind,
    atoms:m.atoms.map(({el,x,y,z})=>({el,x,y,z}))};
};
const run=(m,kind,options)=>studyAPI.call('quantumStudy',{job:jobFor(m,kind,options)});
function nuclearCube(result,index=0){
  const nucleus=result.nuclei[index],{densityBasis:b,densityAO:d}=nucleus;
  if(!b)throw Error('Run the calculation again to export a three-dimensional density.');
  const n=49,half=Math.max(.6,4*nucleus.rmsA)/b.bohrA,step=2*half/(n-1);
  const origin=nucleus.centroidA.map(x=>x/b.bohrA-half);
  const znum='X H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const row=xs=>xs.map(x=>x.toFixed(9)).join(' ');
  const lines=['Aether '+(result.densityMethod||result.method)+' | '+nucleus.isotope+nucleus.atom,
    'Nuclear probability density in bohr^-3',result.atoms.length+' '+row(origin)];
  for(let i=0;i<3;i++)lines.push(n+' '+row([0,1,2].map(k=>k===i?step:0)));
  for(const a of result.atoms){
    const z=znum.indexOf(a.el);
    if(z<1)throw Error('Unknown cube element');
    lines.push(z+' '+row([z,a.x/b.bohrA,a.y/b.bohrA,a.z/b.bohrA]));
  }
  const phi=new Float64Array(d.length),start=origin.map((v,i)=>v-b.originBohr[i]);
  for(let i=0;i<n;i++)for(let j=0;j<n;j++){
    const x=start[0]+i*step,y=start[1]+j*step;
    let line=[];
    for(let k=0;k<n;k++){
      const z=start[2]+k*step,r2=x*x+y*y+z*z;
      for(let l=0;l<phi.length;l++){
        const c=b.coefficients[l];
        phi[l]=(c[0]+c[1]*x+c[2]*y+c[3]*z+c[4]*x*x+c[5]*y*y+c[6]*z*z+c[7]*x*y+c[8]*x*z+c[9]*y*z)*Math.exp(-b.exponents[l]*r2);
      }
      let rho=0;
      for(let l=0;l<phi.length;l++){
        const dl=d[l];let s=0;
        for(let a=0;a<phi.length;a++)s+=dl[a]*phi[a];
        rho+=s*phi[l];
      }
      line.push(rho.toExponential(7));
      if(line.length===6||k===n-1){lines.push(line.join(' '));line=[]}
    }
  }
  return lines.join('\n')+'\n';
}
globalThis.QuantumStudy=Object.freeze({ready,jobFor,run,nuclearCube,reports:(page={})=>studyAPI.call('quantumReports',page)});
function screen(initial='NEO-HF',saved){
  const scanLabel=t('NEO-HF · H/D distance scan','NEO-HF · H/D 距離スキャン');
  const mol=JSON.parse(JSON.stringify(state.m)), hydrogens=mol.atoms.flatMap((a,i)=>a.el==='H'?[i+1]:[]);
  const get=id=>document.getElementById('qs'+id);
  const sel=(id,title,items)=>select(title,'qs'+id,items);
  const input=(id,title,value,min=0,max=99)=>field(title,'qs'+id,value,'number','step="1" min="'+min+'" max="'+max+'"');
  const btn=(id,label,cls='')=>'<button class="btn '+cls+'" type="button" id="qs'+id+'">'+label+'</button>';
  const nuclei=hydrogens.map(i=>'<label><input type="checkbox" data-qh="'+i+'" '+(view.selected.includes(i-1)||!view.selected.some(k=>hydrogens.includes(k+1))&&i===hydrogens[0]?'checked':'')+'> H'+i+
    '<select aria-label="Isotope '+i+'" id="qsIso'+i+'"><option>H</option><option>D</option></select></label>').join('');
  show(t('Quantum nuclei & excited states','量子核と励起状態'),'',`<section class="qSpec" translate="no">
    <div><h3>${esc(mol.name)} · ${mol.atoms.length} ${t('atoms','原子')}</h3>
    <fieldset id="qsControls">${sel('Kind',t('Calculation','計算'),labels)}
    <div class="qsPair">${sel('Method',t('Reference','参照状態'),{rhf:'RHF',pbe0:'PBE0',b3lyp:'B3LYP'})}
    ${sel('Basis',t('Electronic basis','電子基底'),Object.fromEntries(['sto-3g','3-21g','6-31g','6-31g*','6-31g**','cc-pvdz','def2-svp','def2-tzvp'].map(n=>[n,n])))}</div>
    <div id="qsNuc"><h3>${t('Quantum nuclei','量子化する核')}</h3><div class="qsAtoms">${nuclei||t('Choose a molecule with hydrogen.','水素のある分子を開いてください。')}</div>
    <div id="qsFunctional">${sel('Epc',t('Electron–proton correlation','電子・陽子相関'),{'epc17-2':'epc17-2','epc17-1':'epc17-1','mass-epc17-2':t('Mass-scaled epc17-2 · experimental','質量依存 epc17-2 · 試験版'),none:t('None · H/D Coulomb coupling','なし · H/D クーロン結合')})}</div>
    <div id="qsActive" class="qsPair">${field(t('Active electrons','活性電子数'),'qsElectrons',2,'number','min="2" step="2"')}${field(t('Active orbitals','活性軌道数'),'qsOrbitals',2,'number','min="2" step="1"')}</div>
    <p id="qsNucInfo"></p>
    <div id="qsGeo">${sel('Deriv',t('Nuclear motion','核の運動'),{energy:t('Single point','一点計算'),gradient:t('NEO gradient','NEO 勾配'),opt:t('NEO optimization','NEO 構造最適化')})}</div>
    <details><summary>${t('Nuclear basis & solver','核基底と解法')}</summary>
    <div id="qsDftRow">${sel('DftSolver',t('Ground-state solver','基底状態の解法'),{auto:t('Automatic · verified SCF','自動 · SCF 検算付き'),standard:t('Standard · nested SCF','標準 · 入れ子型 SCF'),semi:t('Electronic DIIS + nuclear minimization','電子 DIIS ＋ 核軌道の最小化')})}
    <p id="qsDftHelp"></p></div>
    <label>${t('Nuclear basis · PB4-D or exponent JSON','核基底 · PB4-D または指数の JSON')}<input type="text" id="qsNB" value="PB4-D" placeholder='{"s":[32,8],"p":[16]}'></label>
    <label id="qsScan"><input type="checkbox" id="qsOptimizeBasis"> ${t('Optimize exponent scale at fixed geometry','構造を固定して指数の倍率を最適化')}</label>
    <div id="qsResponse">${sel('Solver',t('Response','応答'),{auto:t('Auto','自動'),iterative:t('Iterative','反復法'),direct:t('Direct','直接法'),mo:t('Reuse molecular orbitals · experimental','分子軌道を再利用 · 試験版')})}</div>
    <div id="qsCap"><label><input id="qsTrunc" type="checkbox"> ${t('Limit virtual orbitals · approximation','仮想軌道を制限 · 近似')}</label>
    <div class="qsPair">${input('EV',t('Electronic','電子'),4,1,128)}${input('NV',t('Nuclear','核'),4,1,128)}</div></div></details></div>
    <div class="qsPair" id="qsMOM">${input('Occ','HOMO −',0)}${input('Vir','LUMO +',0)}</div>
    <div id="qsRootsRow">${input('Roots',t('Excited states','励起状態数'),1,1,12)}</div>
    <div id="qsTrackRow"><label><input type="checkbox" id="qsTrack"> ${t('Relax a state by transition-density overlap','遷移密度の重なりで状態を追跡して緩和')}</label>
    <div class="qsPair" id="qsPath">${input('Root',t('Initial root','初期状態'),1,1,12)}${input('Steps',t('Step limit','最大ステップ数'),20,1,60)}</div></div>
    <label><input type="checkbox" id="qsOpt"> ${t('Optimize the clamped ground state first','固定核の基底状態を先に最適化')}</label>
    <details><summary>${t('Local resources','ローカル資源')}</summary>
    <div class="qsPair">${input('Cores','CPU',1,1,64)}${input('Memory','MB',768,256,65536)}</div>
    ${input('Time',t('Seconds','制限時間（秒）'),600,1,Number.MAX_SAFE_INTEGER)}</details></fieldset>
    <div class="qsBar">${btn('Run',t('Run locally','ローカル計算'),'primary')}${btn('Pair',t('Compare H/D','H/D を比較'))}${btn('Save',t('Save input','入力を保存'))}${btn('DistanceScan',esc(globalThis.localLabel?.(scanLabel)??scanLabel))}</div>
    <p id="qsStatus" role="status"></p>
    </div><div class="qsResult" id="qsResult"></div>
  </section>`,true);
  get('Kind').value=initial;get('Basis').value='6-31g';
  const browser=!ready()&&!!globalThis.BrowserNEO;
  if(browser&&initial==='NEO-HF')get('NB').value=JSON.stringify(BrowserNEO.basis);
  const canPredict=k=>epc(k)&&get('NB').value.trim()==='PB4-D'&&!get('Opt').checked&&
    (k==='NEO-TDDFT'||get('Deriv').value==='energy'&&!get('OptimizeBasis').checked);
  function syncDft(){
    const k=get('Kind').value;
    get('DftRow').hidden=!epc(k);
    get('DftSolver').disabled=!canPredict(k);
    const noEpc=get('Epc').value==='none',semi=get('DftSolver').querySelector('option[value="semi"]');
    if(semi)semi.disabled=noEpc;
    if(noEpc&&get('DftSolver').value==='semi')get('DftSolver').value='auto';
    get('DftHelp').textContent=!canPredict(k)?t('Prediction requires PB4-D and a fixed geometry.','予測には PB4-D と固定構造での一点計算が必要です。'):
      get('DftSolver').value!=='standard'?t('The full SCF checks the prediction and restarts if needed.','通常の SCF で検算し、必要なら標準の解法でやり直します。'):'';
    get('DftHelp').hidden=!get('DftHelp').textContent;
  }
  for(const id of ['Epc','NB','Opt','Deriv','OptimizeBasis','DftSolver'])get(id).addEventListener(id==='NB'?'input':'change',syncDft);
  function sync(){
    const k=get('Kind').value,tda=k==='TDA',neo=k.startsWith('NEO'),ks=epc(k);
    get('Pair').hidden=!(browser&&k==='NEO-HF');
    get('DistanceScan').hidden=!ready()||k!=='NEO-HF';
    get('Method').disabled=!tda&&!ks;
    get('Method').querySelector('option[value="rhf"]').disabled=ks;
    if(ks&&get('Method').value==='rhf')get('Method').value='pbe0';
    if(!tda&&!ks)get('Method').value='rhf';
    get('Nuc').hidden=!neo;get('MOM').hidden=k!=='DeltaSCF';get('RootsRow').hidden=!hasRoots(k);
    get('Geo').hidden=k==='NEO-TDDFT';get('Response').hidden=k!=='NEO-TDDFT';
    syncDft();
    get('Scan').hidden=!['NEO-DFT','NEO-HF'].includes(k);get('Cap').hidden=!k.startsWith('NEO-CC');
    get('Functional').hidden=!ks;get('Active').hidden=!['NEO-CASSCF','NEO-CASCI'].includes(k);
    get('TrackRow').hidden=!tda;get('Path').hidden=!get('Track').checked;
    get('NucInfo').textContent=ks?t('Up to four H/D sites. For D choose None or the experimental mass scaling. Multiple H sites use a sum of individual EPC terms.','H/D を最大4個選択します。D には「なし」か質量依存の試験版を選びます。複数の H では各核の EPC 項を足し合わせます。'):
      k==='NEO-CASCI'?t('One or two quantum H/D sites. Fixed NEO-HF orbitals around the occupied frontier.','H/D を1〜2個選択します。NEO-HF で求めた占有軌道と空軌道を境界付近から選び、固定して計算します。'):
      k==='NEO-CASSCF'?t('One H/D site. Active orbitals start near the HOMO. The solver checks the projected space against available memory.','H/D を1個選択します。活性軌道は HOMO 付近から選び、必要なメモリを事前確認します。'):
      k.startsWith('NEO-CC')?t('Up to eight sites within 56 combined orbitals and 12 particles. Try STO-3G first.','最大8核。合計56軌道・12粒子まで。最初は STO-3G を推奨します。'):
      k==='NEO-HF'||k==='NEO-MP2'?t('Choose up to eight H/D nuclei. Leave one nucleus clamped.','H または D を最大8個選択します。少なくとも1個の核は固定してください。'):
      t('Choose one or two H/D nuclei and leave one nucleus clamped. Memory is checked before CI allocation.','H または D を1〜2個選び、少なくとも1個の核を固定します。CI の計算前に必要なメモリを確認します。');
    if(browser&&k==='NEO-HF'){
      get('NucInfo').textContent=t('One mobile H or D. Other atoms are clamped. Review the s,p exponents in Nuclear basis before comparing isotopes.',
        'H か D の核を1個選び、ほかの核を固定します。同位体の比較前に「核基底と解法」で s、p の指数を確認できます。');
      get('Run').disabled=false;
      get('Status').textContent=t('Browser · closed-shell NEO-HF single point, s and p nuclear functions only. Full PB4-D requires Desktop.',
        'ブラウザで閉殻 NEO-HF の一点計算を行います。核基底は s、p のみ。d を含む PB4-D には Desktop が必要です。');
      return;
    }
    get('Run').disabled=!ready();
    get('Status').textContent=ready()?'':t('Use a paired Desktop session to calculate. You can save the job here.','計算には接続済みの Desktop が必要です。入力はここから保存できます。');
  }
  function spec(){
    const kind=get('Kind').value,number=id=>{
      const n=get(id),value=n.tagName==='SELECT'&&n.value!==''?Number(n.value):n.valueAsNumber;
      if(!n.checkValidity()||!Number.isInteger(value))throw Error(t('Check numeric limits.','数値と範囲を確認してください。'));
      return value;
    };
    const options={method:get('Method').value,basis:get('Basis').value,optimize:get('Opt').checked,
      cores:number('Cores'),memoryMB:number('Memory'),maxSeconds:number('Time')};
    if(kind.startsWith('NEO')){
      options.nuclei=Array.from(get('Nuc').querySelectorAll('[data-qh]:checked'),b=>({atom:Number(b.dataset.qh),isotope:get('Iso'+b.dataset.qh).value}));
      if(epc(kind))options.epc=get('Epc').value;
      if(canPredict(kind))options.neoDftSolver=get('DftSolver').value;
      const nb=get('NB').value.trim();
      if(nb!=='PB4-D')options.nuclearBasis=JSON.parse(nb);
      if(kind==='NEO-TDDFT')options.responseSolver=get('Solver').value;
      else if(get('Deriv').value==='gradient')options.gradient=true;
      else if(get('Deriv').value==='opt')options.neoOptimize=true;
      if(['NEO-HF','NEO-DFT'].includes(kind)&&get('OptimizeBasis').checked){
        if(options.gradient||options.neoOptimize)throw Error(t('Optimize exponents in a separate single point.','指数の最適化は一点計算で実行してください。'));
        options.optimizeNuclearBasis=true;
      }
      if(kind.startsWith('NEO-CC')&&get('Trunc').checked)options.ccVirtuals={electronic:number('EV'),nuclear:number('NV')};
      if(!options.nuclei.length||options.nuclei.length>limit(kind)||
         options.nuclei.length>=mol.atoms.length||(epc(kind)&&!['none','mass-epc17-2'].includes(options.epc)&&options.nuclei.some(x=>x.isotope!=='H')))throw Error(get('NucInfo').textContent);
      if(kind==='NEO-CASSCF'||kind==='NEO-CASCI'){
        options.activeElectrons=number('Electrons');options.activeOrbitals=number('Orbitals');
        if(options.activeElectrons>=2*options.activeOrbitals)throw Error(t('Include a virtual active orbital.','活性空間に空軌道を含めてください。'));
      }
    }
    if(hasRoots(kind))options.roots=number('Roots');
    if(kind==='TDA'&&get('Track').checked)Object.assign(options,{track:true,root:number('Root'),steps:number('Steps')});
    if(kind==='DeltaSCF')Object.assign(options,{occupied:number('Occ'),virtual:number('Vir')});
    return jobFor(mol,kind,options);
  }
  function result(r,isotope='H'){
    const box=get('Result');
    if(!r){
      box.innerHTML='<h3>'+t('Local quantum study','ローカル量子計算')+'</h3><p>'+t('Select hydrogen in the 3D view or in the atom list. For browser NEO-HF, choose Compare H/D to compare nuclear distributions at the same geometry.','3D 表示か左の原子リストで水素を選びます。ブラウザ版の NEO-HF では「H/D を比較」で、同じ構造のまま核の広がりを比べられます。')+'</p><p>'+t('For light absorption choose TDA or ΔSCF. For emission enable state relaxation and inspect convergence and root continuity.','光吸収は TDA または ΔSCF を選びます。発光は状態緩和を有効にして収束と状態の連続性を確認します。')+'</p>';
      return;
    }
    if(r.H?.nuclei&&r.D?.nuclei&&Number.isFinite(r.deltaHa)){
      const pair=r;
      result(pair[isotope]);
      box.insertAdjacentHTML('afterbegin','<div class="qsBar">'+btn('ShowH','H')+btn('ShowD','D')+
        '<strong>E(D) − E(H) = '+fmt(pair.deltaHa,10)+' Ha</strong></div>');
      for(const key of ['H','D']){
        const tab=get('Show'+key);
        tab.disabled=key===isotope;
        tab.onclick=()=>result(pair,key);
      }
      get('JSON').onclick=()=>download('aether-NEO-HF-HD.json',JSON.stringify(pair,null,2),'application/json');
      return;
    }
    const trace=r.trajectory||r.trace||r.reference?.trace||[], levels=r.states||[];
    const table=(headers,rows)=>'<div class="qsScroll"><table><thead><tr>'+headers.map(h=>'<th>'+esc(h)+'</th>').join('')+'</tr></thead><tbody>'+rows.map(row=>'<tr>'+row.map(n=>'<td>'+esc(String(n))+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';
    const warn=x=>'<p>'+esc(x)+'</p>';
    const lines=levels.flatMap((x,i)=>[[x.root??i+1,x],...(x.singlet?[[String(i+1)+' S',x.singlet]]:[])]);
    const dat=lines.map(([i,x])=>[i,fmt(x.excitationEV,4),x.excitationEV>0?fmt(1239.841984/x.excitationEV,1):'—',fmt(x.oscillatorStrength,6),fmt(r.kind==='DeltaSCF'?x.couplingEV:r.kind==='TDA'?x.centroidDistanceA:r.kind==='NEO-TDDFT'?x.protonMetric:x.energyHa,4)]);
    box.innerHTML='<h3>'+esc(r.name)+' · '+esc(r.method)+' / '+esc(r.basis)+'</h3><p>'+fmt(r.energyHa,10)+' Ha · '+esc(r.engine)+'</p>'+
      (r.nuclei?'<p>'+t('Clamped','固定核')+' '+esc(r.referenceMethod||'RHF')+' '+fmt(r.clampedEnergyHa,9)+' Ha</p>'+
        (r.gradientType?warn((r.neoOptimized?t('NEO optimized','NEO 最適化済み')+' · ':'')+r.gradientType+' · max |∇E| '+Number(r.maxGradientHaBohr).toExponential(3)+' Ha/bohr')+
          table(['#','x','y','z'],r.gradientHaBohr.map((a,i)=>[i+1,...a.map(v=>fmt(v,7))])):'')+
        (r.basisScan?warn(t('Exponent scan · see JSON for optimized basis','指数探索 · 最適基底を JSON に収録')):'')+
        (r.epFunctional?'<p>'+esc(r.epFunctional)+' · '+fmt(r.components.epcHa,8)+' Ha</p>':'')+
        (r.neoDftSolver==='semi-verified'?warn(t('Nuclear minimization verified by full SCF','核軌道の最小化 · SCF 検算済み')):
          r.neoDftSolver==='joint-verified'?warn(t('Coupled prediction verified by full SCF','電子・核連成予測 · SCF 検算済み')):
          r.neoDftSolver==='standard-fallback'?warn(t('Ground state recomputed with standard SCF','標準の SCF で基底状態を再計算しました')):'')+
        (r.responseKernel?warn(t('Response','応答')+' · '+r.responseKernel):'')+
        (r.responseFallback?warn(t('Using standard response','標準の応答計算に切り替えました')+' · '+r.responseFallback):'')+
        (r.activeNaturalOccupations?'<p>CAS('+r.activeElectrons+', '+r.activeOrbitals+') · '+t('Occupations','占有数')+' '+r.activeNaturalOccupations.map(x=>fmt(x,4)).join(' / ')+'</p>':'')+
        (r.mp2?'<p>MP2 · e–e '+fmt(r.mp2.terms.electronElectronHa,8)+' · e–N '+fmt(r.mp2.terms.electronNuclearHa,8)+' · N–N '+fmt(r.mp2.terms.nuclearNuclearHa,8)+' Ha</p>':'')+
        (r.kind==='NEO-CCSD(T)'?'<p>(T) · '+fmt(r.triplesHa,10)+' Ha</p>':'')+
        (r.densityMethod?'<p>'+t('Density','密度')+' · '+esc(r.densityMethod)+'</p>':'')+
        (r.determinantProducts?'<p>'+esc(r.solver)+' · '+r.determinantProducts+' '+t('products','直積基底')+' · '+t('residual','残差')+' '+r.residualHa.toExponential(2)+' Ha</p>':'')+
        table(['Atom','RMS / Å','T / Ha','∫ρ'],r.nuclei.map(p=>[p.isotope+p.atom,fmt(p.rmsA),fmt(p.kineticHa),fmt(p.normalization)]))+
        '<canvas id="qsDensity" width="920" height="252" aria-label="Quantum nuclear density in inverse cubic bohr"></canvas><div class="qsBar"><select id="qsN" aria-label="Nucleus">'+r.nuclei.map((p,i)=>opt(i,p.isotope+p.atom)).join('')+'</select><select id="qsAxis" aria-label="Axis">'+['X','Y','Z'].map((x,i)=>opt(i,x)).join('')+'</select><span>ρ / a₀⁻³</span></div>'+
        (r.reference?'<p>NEO-HF '+fmt(r.reference.energyHa,10)+' Ha · ΔE '+fmt(r.correlationHa,8)+' Ha</p>':''):'')+
      (levels.length?'<canvas id="qsSpectrum" width="920" height="254"></canvas>'+table(['Root','eV','nm','f',r.kind==='DeltaSCF'?'GMH / eV':r.kind==='TDA'?'CT / Å':r.kind==='NEO-TDDFT'?t('Proton metric','陽子成分'):'E / Ha'],dat):'')+
      (lines.length>levels.length?warn(t('S denotes a spin-projected singlet. Sticks show unprojected states.','S はスピン射影後の一重項です。棒グラフは射影前の状態です。')):'')+
      (Number.isFinite(r.verticalEmissionEV)?'<p>'+t('Vertical emission','垂直発光')+' '+fmt(r.verticalEmissionEV,4)+' eV · '+fmt(1239.841984/r.verticalEmissionEV,1)+' nm</p>':'')+
      (trace.length?'<details><summary>'+t('Convergence','収束履歴')+' · '+trace.length+'</summary>'+table(['#','Ha',r.trajectory?'Root':'ΔP',r.trajectory?'Overlap':''],trace.map((x,i)=>[i+1,fmt(x.energyHa,9),x.root??x.nuclearResidual.toExponential(2),fmt(x.overlap,4)]))+'</details>':'')+
      [...new Set([...(r.warnings||[]),...levels.flatMap(x=>[...(x.warnings||[]),...(x.singlet?.warnings||[])])])].map(warn).join('')+
      '<div class="qsBar">'+btn('JSON','JSON ↓')+(levels.length?btn('CSV','CSV ↓'):'')+(r.nuclei?.[0]?.densityBasis?btn('View',t('View density in 3D','核密度を3D表示'))+btn('Cube',t('Nuclear density · CUBE','核密度 · CUBE')):'')+'</div>';
    if(get('View'))get('View').onclick=()=>{
      const current=state.m.atoms;
      if(current.length!==r.atoms.length||r.atoms.some((a,i)=>a.el!==current[i].el||['x','y','z'].some(k=>Math.abs(a[k]-current[i][k])>1e-5))){
        get('Status').textContent=t('Geometry changed. Export and open the nuclear CUBE in a new tab.','構造が異なります。核密度CUBEを保存して新しいタブで開いてください。');return;
      }
      try{
        const cube=Fields.read(nuclearCube(r,Number(get('N').value)));
        let max=0;for(const v of cube.field)max=Math.max(max,v);
        if(!(max>0))throw Error('Empty density');
        const site=r.nuclei[Number(get('N').value)];
        cube.quantumSite=Number(site.atom)-1;cube.isotope=site.isotope==='D'?'D':'H';
        studio.cube=cube;studio.cubeIso=max*.12;
        panel.close();displayField('cube',studio.cubeIso);
      }catch(e){get('Status').textContent=e.message}
    };
    if(get('Cube'))get('Cube').onclick=()=>{
      const i=Number(get('N').value),p=r.nuclei[i];
      download('aether-'+(r.densityMethod||r.method)+'-'+p.isotope+p.atom+'.cube',nuclearCube(r,i),'text/plain');
    };
    get('JSON').onclick=()=>download('aether-'+r.kind+'.json',JSON.stringify(r,null,2),'application/json');
    if(r.nuclei){
      const cut=()=>{
        const c=get('Density'),ctx=c.getContext('2d');
        const {densityBohr3,halfWidthA}=r.nuclei[+get('N').value].profile;
        const values=densityBohr3[+get('Axis').value],hi=Math.max(...values);
        ctx.setTransform(2,0,0,2,0,0);ctx.clearRect(0,0,460,126);
        ctx.fillStyle=getComputedStyle(box).color;ctx.font='13px system-ui';
        ctx.fillText(fmt(hi,2),3,14);ctx.fillText('−'+halfWidthA+' Å',57,119);ctx.fillText('+ '+halfWidthA+' Å',395,119);
        ctx.fillText('0',248,119);ctx.fillRect(57,98,390,1);
        ctx.beginPath();values.forEach((v,i)=>ctx.lineTo(57+390*i/(values.length-1),98-v/hi*85));
        ctx.lineWidth=2;ctx.strokeStyle=getComputedStyle(document.documentElement).getPropertyValue('--blue').trim();ctx.stroke();
        ctx.lineTo(447,98);ctx.lineTo(57,98);ctx.closePath();ctx.fillStyle=ctx.strokeStyle;ctx.globalAlpha=.11;ctx.fill();ctx.globalAlpha=1;
      };
      get('N').onchange=get('Axis').onchange=cut;cut();
    }
    if(levels.length){
      get('CSV').onclick=()=>download(r.kind+'-spectrum.csv','root,projected_singlet,eV,nm,oscillator_strength,GMH_eV,centroid_A,proton_metric,residual_Ha\r\n'+csv(lines.map(([i,x])=>[parseInt(i),Number(String(i).endsWith(' S')),x.excitationEV,x.excitationEV>0?1239.841984/x.excitationEV:null,x.oscillatorStrength,x.couplingEV,x.centroidDistanceA,x.protonMetric,x.residualHa])),'text/csv');
      const c=get('Spectrum'),ctx=c.getContext('2d'),end=Math.max(1,...levels.map(x=>x.excitationEV||0))*1.05,high=Math.max(1e-10,...levels.map(x=>x.oscillatorStrength||0));
      ctx.scale(2,2);ctx.fillStyle=getComputedStyle(box).color;ctx.font='13px system-ui';
      ctx.fillText('f',4,14);ctx.fillText('0',20,119);ctx.fillText(fmt(end,2)+' eV',380,119);ctx.fillRect(21,98,419,1);
      ctx.fillStyle=getComputedStyle(document.documentElement).getPropertyValue('--blue').trim();
      for(const x of levels)if(x.excitationEV>0&&x.oscillatorStrength>0)ctx.fillRect(21+x.excitationEV/end*419,98,3,-88*x.oscillatorStrength/high);
    }
  }
  get('Kind').onchange=()=>{
    if(browser&&get('Kind').value==='NEO-HF'&&get('NB').value==='PB4-D')get('NB').value=JSON.stringify(BrowserNEO.basis);
    sync();
  };get('Track').onchange=sync;
  get('Save').onclick=()=>{try{download('quantum-input.json',JSON.stringify(spec(),null,2),'application/json')}catch(e){get('Status').textContent=e.message}};
  get('Run').onclick=()=>launch(false);
  get('Pair').onclick=()=>launch(true);
  get('DistanceScan').onclick=()=>actions.isotopeStudy({mode:'neoScan',basis:get('Basis').value,
    sites:Array.from(get('Nuc').querySelectorAll('[data-qh]:checked'),b=>Number(b.dataset.qh))});
  function launch(pair){
    try{
      const job=spec(),restore=TaskDesk.options('qs'),mol=structuredClone(state.m),method=state.method;
      const checked=[...panel.querySelectorAll('[data-qh]')].map(x=>x.checked);
      const reopen=r=>{
        if((state.m.charge||0)!==(mol.charge||0)||(state.m.multiplicity||1)!==(mol.multiplicity||1)||JSON.stringify(state.m.atoms)!==JSON.stringify(mol.atoms))openMolecule(mol,{method,run:false,record:false});
        screen(job.kind,{restore,checked,r,job});
      };
      const label=[job.basis,...(job.nuclei||[]).map(p=>p.isotope+p.atom)].join(' · ');
      if(browser&&job.kind==='NEO-HF'){
        if(!job.nuclearBasis||job.nuclearBasis.d||job.cores!==1||job.optimize||job.gradient||job.neoOptimize||job.optimizeNuclearBasis||
          job.nuclei.length!==1||!['sto-3g','3-21g','6-31g'].includes(job.basis)||job.multiplicity!==1)
          throw Error(t('Use one H or D, one CPU, a closed-shell single point, STO-3G / 3-21G / 6-31G and explicit s,p nuclear exponents. Other settings require Desktop.',
            '閉殻の一点計算で H または D を1個、CPU 1個、電子基底 STO-3G / 3-21G / 6-31G、核基底 s、p の指数を指定します。ほかの条件には Desktop が必要です。'));
        TaskDesk.launch({title:job.kind,level:pair?job.basis+' · H/D '+job.nuclei[0].atom:label,
          input:{[pair?'neoHD':'neoHF']:job,language:globalThis.interfaceLanguage},present:reopen,configure:()=>reopen()});
      }else TaskDesk.submit({title:job.kind,level:label,compute:()=>studyAPI.call('quantumStudy',{job}),present:reopen,configure:()=>reopen()});
    }catch(e){get('Status').textContent=e.message}
  };
  if(saved){
    saved.restore();
    [...panel.querySelectorAll('[data-qh]')].forEach((x,i)=>x.checked=saved.checked[i]);
  }
  sync();result(saved?.r);
  if(saved?.r){
    const box=get('Result');
    box.studyResult=saved.r;box.studyInput=saved.job;
    get('Controls').addEventListener('input',()=>{
      delete box.studyResult;delete box.studyInput;result();
    },{once:true});
  }
}
actions.neoStudy=()=>screen('NEO-HF');
actions.lightStudy=()=>screen('TDA');
})();
