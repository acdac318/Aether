// An orbital inspector that remains available while rotating the molecule.
;(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const prefs=store.surfaces||{};
  view.surface={skin:prefs.skin||'glass',quality:prefs.quality||'normal',palette:prefs.palette||'classic',opacity:prefs.opacity??.78,range:prefs.range||.05};
  const get=()=>(studio.field==='cube'&&studio.cube?.style)||view.surface, activeMO=()=>view.mode==='orbital'&&!studio.field;
  const setPrefs=()=>{
    const {skin,quality,palette,opacity,range}=get();
    if(get()===view.surface){store.surfaces={skin,quality,palette,opacity,range};save()}
    scene.update();sync();
  };
  let drawn=null,drawnCube=null,drawnStyle=null,lang='',selection=-1;
  function levelName(i,h,l){
    return i===h?'HOMO':i===l?'LUMO':i<h?'HOMO−'+(h-i):l>=0&&i>l?'LUMO+'+(i-l):'MO '+(i+1);
  }
  function diagram(){
    const c=$('#moPlot'),r=state.result;
    if(!c||!r?.orbitals?.length)return;
    const orbs=r.orbitals,{h,l}=frontier(r),ctx=c.getContext('2d'),n=orbs.length;
    const anchor=selection<0?h:selection;
    let lo=Math.max(0,anchor-5),hi=Math.min(n-1,anchor+5);
    const low=orbs[lo].energy*Ha,high=orbs[hi].energy*Ha;
    const y=i=>14+118*(high-orbs[i].energy*Ha)/(high-low||1);
    ctx.setTransform(2,0,0,2,0,0);ctx.clearRect(0,0,290,150);
    ctx.font='11px Segoe UI, sans-serif';ctx.textBaseline='middle';
    const darkUI=document.documentElement.dataset.theme==='dark';
    ctx.fillStyle=darkUI?'#b2c1ce':'#566576';ctx.fillText(num(high,2),4,12);ctx.fillText('eV',4,73);ctx.fillText(num(low,2),4,132);
    const targets=[];
    for(let i=lo;i<=hi;i++){
      const o=orbs[i],color=i===anchor?getComputedStyle(document.documentElement).getPropertyValue(darkUI?'--linkcolor':'--blue').trim():o.occupation?(darkUI?'#d3dce7':'#40566f'):(darkUI?'#8697ab':'#9baabb');
      const x=o.spin==='beta'?145:60,len=o.spin?68:150,cy=y(i);
      ctx.fillStyle=color;ctx.fillRect(x,cy-1,len,i===anchor?3:1.55);
      if(o.occupation&&(i===anchor||[i-1,i+1].every(k=>k<lo||k>hi||Math.abs(cy-y(k))>13))){
        ctx.font='bold 14px Segoe UI';ctx.textAlign='center';ctx.fillText(o.occupation===2?'↑↓':o.spin==='beta'?'↓':'↑',x+len/2,cy-5);
      }
      ctx.textAlign='left';ctx.font='11px Segoe UI';
      if(i===anchor||i===h&&Math.abs(cy-y(anchor))>13||i===l&&Math.abs(cy-y(anchor))>13&&Math.abs(cy-y(h))>13)
        ctx.fillText(levelName(i,h,l),221,cy);
      targets.push({i,cy,x,len});
    }
    c.onmousemove=e=>{
      const point=e.offsetY*150/c.clientHeight,x=e.offsetX*290/c.clientWidth;
      const gap=p=>Math.abs(p.cy-point)+(x<p.x||x>p.x+p.len?10:0);
      const {i}=targets.reduce((a,b)=>gap(a)<=gap(b)?a:b);
      c.title=levelName(i,h,l)+' · '+num(orbs[i].energy*Ha,4)+' eV · '+t('Occupation','占有数')+' '+orbs[i].occupation;
    };
    c.onclick=e=>{
      const x=e.offsetX*290/c.clientWidth,y=e.offsetY*150/c.clientHeight,dist=a=>Math.abs(a.cy-y)+(x<a.x||x>a.x+a.len?10:0);
      selectMO(targets.sort((a,b)=>dist(a)-dist(b))[0].i);
    };
  }
  // Keep the draft with this result object. A different SCF solution can have
  // a different ordering even at the same geometry.
  const casDrafts=new WeakMap();
  function casReference(r){
    const ref=r.calculation,method=ref?.method||state.method,o=ref?.pyscf;
    const basis=ref?.basis||r.basisSet;
    const unsupported=t('Use a converged, closed-shell RHF reference. Alpha and beta orbitals cannot be mixed.',
      '収束した閉殻 RHF を使ってください。α・β 軌道を同じ番号として扱うことはできません。');
    if(r.converged!==true||(state.m.multiplicity||1)!==1||
       r.orbitals.some(m=>m.spin||![0,2].includes(m.occupation)||!Number.isFinite(m.energy))||
       !['rhf','mp2','scs-mp2','sos-mp2'].includes(method)||r.functional||r.embeddingEnergy!=null||
       (ref&&(ref.engine!=='pyscf'||ref.multiplicity!==1||ref.charge!==state.m.charge||o?.ecp!=='none'||
       o.solvent!=='none'||o.x2c||o.sgx||o.ri||o.autoRI||Object.keys(o.ecpMap||{}).length)))throw Error(unsupported);
    if(!Object.hasOwn(PySCFOptions.bases,basis)||!ref&&basis!==(state.m.basisSet||'sto-3g'))
      throw Error(t('Check the reference basis. Run RHF in the basis used for the CAS job.','計算に使う基底関数で RHF を実行してください。'));
    const occupied=r.orbitals.reduce((n,m)=>n+m.occupation,0);
    if(occupied!==Molecule.electrons(state.m)||r.orbitals.some((m,i)=>m.occupation!==(i<occupied/2?2:0)))throw Error(unsupported);
    return {basis,basisMap:o?.basisMap||{},customBases:o?.customBases||{}};
  }
  function bindCAS(r){
    const toggle=$('#moCASToggle'),box=$('#moCASForm'),list=$('#orbList'),hint=$('#moCASNote');
    const d=casDrafts.get(r)||{selected:new Set(),enabled:false,method:'casci'};
    casDrafts.set(r,d);
    const run=$('#moCASOpen'),type=$('#moCASMethod'),orbs=r.orbitals;
    type.value=d.method;
    const ids=()=>Array.from(d.selected).sort((a,b)=>a-b);
    const count=()=>ids().reduce((n,i)=>n+orbs[i-1].occupation,0);
    function paint(){
      const n=count(),a=d.selected.size;
      toggle.setAttribute('aria-expanded',String(d.enabled));
      list.setAttribute('aria-multiselectable',String(d.enabled));box.hidden=!d.enabled;
      for(const row of list.children)row.setAttribute('aria-selected',String(d.enabled&&d.selected.has(+row.dataset.id+1)));
      if(!d.enabled)return;
      $('#moCASCount').textContent='CAS('+n+', '+a+')';
      run.disabled=true;
      const warning=t('PySCF recomputes RHF. Verify the MO order before interpreting results.',
        'PySCF で RHF を再計算します。結果を使う前に軌道の順番を確認してください。');
      try{
        const {basis}=casReference(r);
        const degenerate=ids().some(id=>[id-1,id+1].some(j=>orbs[j-1]&&!d.selected.has(j)&&
          Math.abs(orbs[id-1].energy-orbs[j-1].energy)*Ha<.01));
        const msg=!n||n===2*a?t('Select at least one filled and one empty row.','電子が入った行と空の行を1つずつ以上選びます。'):
          degenerate?t('A level within 0.01 eV is unselected. Review the group.','0.01 eV 未満の近い準位が未選択です。グループを確認してください。'):warning;
        hint.textContent=PySCFOptions.bases[basis]+' · '+msg;
        hint.classList.toggle('moWarn',degenerate);
        run.disabled=!n||n===2*a;
      }catch(e){hint.textContent=e.message;hint.classList.add('moWarn')}
    }
    toggle.onclick=()=>{d.enabled=!d.enabled;paint();mark()};
    type.onchange=()=>{d.method=type.value};
    $('#moCASReset').onclick=()=>{d.selected.clear();paint()};
    run.onclick=async()=>{
      try{
        if(state.result!==r||state.busy)throw Error(t('Reopen the current orbital list.','現在の軌道一覧を開き直してください。'));
        const {basis,basisMap,customBases}=casReference(r),m=state.m,indices=ids();
        if(!count()||count()===2*indices.length)return;
        await openPySCFJob({name:m.name,atoms:m.atoms,charge:m.charge,multiplicity:m.multiplicity||1,
          method:d.method,basis,task:'sp',pyscf:{basisMap,customBases,activeIndices:indices,activeElectrons:count(),activeOrbitals:indices.length}},
          {keepMolecule:true});
        $('#jobsPyOptions').open=true;
        const field=$('#jobsPyactiveIndices');
        field.focus({preventScroll:true});field.scrollIntoView({block:'center'});
        $('#jobsPyCAS').textContent=t('Initial MO indices only. PySCF recomputes RHF. Check ordering, near-degenerate groups and the electronic state.',
          '初期 MO 番号を渡します。PySCF で RHF を再計算するので、軌道順・近接準位と電子状態を確認してください。');
      }catch(e){notify(e.message)}
    };
    list.onCAS=i=>{
      if(!d.enabled)return;
      if(d.selected.has(i+1))d.selected.delete(i+1);else d.selected.add(i+1);
      paint();
    };
    paint();
  }
  function casControls(){
    return '<div class="moCAS"><button id="moCASToggle" type="button" aria-controls="moCASForm" aria-expanded="false">'+
      t('Select active space','活性空間を選択')+'<span aria-hidden="true">CAS</span></button>'+
      '<div id="moCASForm" hidden><div class="moCASLine"><strong id="moCASCount" aria-live="polite"></strong>'+
      '<button id="moCASReset" type="button">'+t('Clear','クリア')+'</button></div>'+
      '<p id="moCASNote" aria-live="polite"></p><div class="moCASLine"><select id="moCASMethod" aria-label="'+t('CAS method','CAS 手法')+'">'+
      '<option value="casci">CASCI</option><option value="casscf">CASSCF</option><option value="nevpt2">SC-NEVPT2</option></select>'+
      '<button type="button" id="moCASOpen">'+t('Review job','計算設定へ')+'</button></div></div></div>';
  }
  function panel(){
    const r=state.result,orbs=r?.orbitals||[],{h,l,gap}=orbs.length?frontier(r):{h:-1,l:-1};
    const s=get(),ready=!!r?.basis;
    drawnCube=studio.cube;drawnStyle=s;drawn=r;lang=globalThis.interfaceLanguage;selection=activeMO()?state.mo:h;
    const table=orbs.map((o,i)=>'<button role="option" aria-selected="false" class="orbRow" data-action="pickMO" data-id="'+i+'"><span>'+(i+1)+'</span><span>'+levelName(i,h,l)+(o.spin?o.spin==='alpha'?' α':' β':'')+'</span><span>'+num(o.energy*Ha,3)+'</span><span>'+o.occupation+'</span></button>').reverse().join('');
    const menu=(id,items)=>'<select aria-label="'+esc(id)+'" id="'+id+'">'+Object.entries(items).map(([k,v])=>opt(k,v)).join('')+'</select>';
    toolBody.innerHTML='<div class="orbTitle"><b>'+t('Molecular orbitals','分子軌道')+'</b>'+(orbs.length?btn('orbitalDiagram',t('Diagram','準位図'),'','link'):'')+'</div>'+
      (studio.cube?(ReferenceFields.current()?ReferenceFields.info(ReferenceFields.current()):
        btn('surfaceView',t('Imported grid','読み込んだ格子'),'','chip','data-id="cube"')):'')+
      (table?'<div class="ladder"><canvas width="580" height="300" id="moPlot" aria-label="Orbital levels in eV"></canvas></div>'+
      '<div class="orbTitle gapStat"><span>'+t('HOMO–LUMO gap','HOMO–LUMO ギャップ')+'</span><b>'+num(gap,3)+' eV</b></div>'+
      casControls()+'<div class="orbRow colNames"><span>#</span><span>MO</span><span>'+t('Energy','エネルギー')+' / eV</span><span>'+t('Occ.','占有')+'</span></div>'+
      '<div id="orbList" role="listbox" aria-label="Orbitals" dir="ltr">'+table+'</div>':
        studio.cube?'':'<div class="noMO"><p>'+esc(state.busy?t('Calculating orbitals…','計算中…'):state.failed||t('No orbital data. Load a wavefunction or calculate the current structure.','軌道データはありません。波動関数を開くか、現在の構造で計算してください。'))+'</p>'+bar(btn('import','Molden / FCHK')+btn('configure',t('Setup','計算条件')))+'</div>')+
      (!ready&&table?'<p>'+t('Orbital energies only. Load Molden or FCHK for surfaces.','軌道エネルギーのみ。等値面には Molden または FCHK を開いてください。')+'</p>':'')+
      '<div class="surfaceSetup"><div class="orbTitle"><b>'+t('Surface','等値面')+'</b><small id="fieldMeshInfo"></small></div>'+
      '<div class="orbOpts">'+menu('skinMode',{glass:t('Transparent','半透明'),solid:t('Solid','不透明'),mesh:t('Wire mesh','メッシュ')})+
      menu('skinPalette',{classic:t('Red / green','赤・緑'),blue:t('+ Blue / − red','＋青・−赤'),red:t('+ Red / − blue','＋赤・−青'),diverging:t('ESP · red / white / blue','ESP · 赤白青')})+
      menu('gridQuality',{draft:t('Draft grid','粗い格子'),normal:t('Standard grid','標準格子'),fine:t('Fine grid','高密度格子')})+
      '<label class="opacity"><span id="alphaValue"></span><input aria-label="Opacity" type="range" min="10" max="95" step="1" id="skinAlpha"></label></div>'+
      '<div class="orbOpts" id="espSettings"><label>ESP ± (a.u.)<input type="number" step=".005" min=".001" max="10" id="espRange"></label>'+menu('espMap',{spectrum:t('Spectrum','スペクトル'),diverging:t('Red / white / blue','赤白青')})+'</div>'+
      '<div class="bgModes"><span>'+t('Background','背景')+'</span>'+
      '<button data-action="canvasColor" data-id="theme" aria-label="'+t('Follow theme','テーマに合わせる')+'" title="'+t('Follow theme','テーマに合わせる')+'" style="background:linear-gradient(135deg,#dfedfc 50%,#151a21 50%)"></button>'+
      ['#d6edff','#8180cc','#000000','#ffffff'].map(c=>'<button data-action="canvasColor" aria-label="'+c+'" style="background:'+c+'" data-id="'+c+'"></button>').join('')+
      '<input type="color" id="stageTint" aria-label="Custom background"></div></div>';
    // All molecules use the same orbital list and surface settings.
    $('#skinMode').value=s.skin;$('#skinPalette').value=s.palette;$('#gridQuality').value=s.quality;$('#skinAlpha').value=Math.round(s.opacity*100);
    $('#espRange').value=s.range;$('#espMap').value=s.palette==='diverging'?'diverging':'spectrum';
    $('#gridQuality').disabled=studio.field==='cube';
    if(table)bindCAS(r);
    $('#skinMode').onchange=e=>{s.skin=e.target.value;setPrefs()};
    $('#skinPalette').onchange=e=>{s.palette=e.target.value;$('#espMap').value=s.palette==='diverging'?'diverging':'spectrum';setPrefs()};
    $('#espMap').onchange=e=>{s.palette=e.target.value==='diverging'?'diverging':'classic';$('#skinPalette').value=s.palette;setPrefs()};
    $('#espRange').onchange=e=>{const v=e.target.valueAsNumber;if(v>=.001&&v<=10){s.range=v;setPrefs()}else e.target.value=s.range};
    $('#gridQuality').onchange=e=>{
      s.quality=e.target.value;setPrefs();
      if(activeMO())sampleGrid();
      else if(studio.field&&studio.field!=='cube')displayField(studio.field,$('#fieldIso').valueAsNumber);
    };
    $('#skinAlpha').oninput=e=>{s.opacity=Number(e.target.value)/100;$('#alphaValue').textContent=e.target.value+'%';scene.update()};
    $('#skinAlpha').onchange=setPrefs;
    $('#stageTint').oninput=e=>color(e.target.value);
    toolBody.dataset.load=state.busy?'busy':'idle';
    sync(true);
  }
  function color(c){
    if(c==='theme'){store.background='theme';save();sync();return}
    store.background=c===CLASSIC?'classic':c===SKY?'on':c==='#ffffff'?'off':'custom';store.color=c;save();sync();
  }
  function selectMO(i){
    const r=state.result;if(!r?.orbitals[i])return;
    $('#orbList')?.onCAS?.(i);
    if(!r.basis){selection=i;mark();return}
    if(!activeMO())setMode('orbital');
    if(state.mo!==i){$('#mo').value=i;$('#mo').dispatchEvent(new Event('change',{bubbles:true}))}
    sync();
  }
  function mark(){
    const row=$('#orbList [data-id="'+selection+'"]'),box=$('#orbList');
    if(!row||!box)return;
    if(box.getAttribute('aria-multiselectable')==='true'){
      const prev=box.querySelector('[aria-current=true]');
      if(prev!==row){prev?.removeAttribute('aria-current');row.setAttribute('aria-current','true')}
      diagram();return;
    }
    box.querySelector('[aria-current=true]')?.removeAttribute('aria-current');
    const prev=$('#orbList [aria-selected=true]');
    if(prev!==row){
      prev?.setAttribute('aria-selected','false');row.setAttribute('aria-selected','true');
      box.scrollTop=row.offsetTop-(box.clientHeight-row.offsetHeight)/2;
    }
    diagram();
  }
  function sync(force=false){
    const s=get(),esp=studio.field==='esp',spec=studio.tab==='orbitalPanel';
    for(const node of $$('#workbar button')){
      const id=node.dataset.action;
      node.classList.toggle('on',id==='wbMeasure'?state.measure:id==='wbLabels'?view.labels:id==='wbSurface'&&studio.field===node.dataset.id);
      if(id==='wbSurface')node.disabled=!state.result?.basis;
    }
    const scale=$('#colorScale');scale.hidden=!esp;
    if(esp){
      scale.innerHTML='<span>−'+s.range+'</span><i></i><span>+'+s.range+' a.u.</span>';
      scale.classList.toggle('diverging',s.palette==='diverging');$('#legend').innerHTML='';
    }else if(view.mode==='orbital'&&(studio.field!=='cube'||ReferenceFields.current())){
      const density=studio.field==='density';
      $('#legend').innerHTML=density?'<span><i class="ball" style="background:#bc0c87"></i>ρ</span>':
        '<span><i class="ball" style="background:'+(s.palette==='classic'?'#008b03':s.palette==='red'?'#de0b08':'#0c26e3')+'"></i>+</span><span><i class="ball" style="background:'+(s.palette==='red'?'#0c26e3':'#a30001')+'"></i>−</span>';
    }
    if(!spec)return;
    if(!force&&(drawnCube!==studio.cube||drawnStyle!==s||drawn!==state.result||lang!==globalThis.interfaceLanguage||!$('#skinMode')||toolBody.dataset.load!==(state.busy?'busy':'idle')))return panel();
    if(activeMO())selection=state.mo;
    $('#espSettings').hidden=!esp;
    $('#skinAlpha').disabled=s.skin!=='glass';$('#alphaValue').textContent=s.skin==='glass'?Math.round(s.opacity*100)+'%':'100%';
    $('#stageTint').value=currentColor();
    for(const b of $$('.bgModes [data-action="canvasColor"]'))b.setAttribute('aria-pressed',String(b.dataset.id===(store.background==='theme'?'theme':currentColor())));
    $('#fieldMeshInfo').textContent=view.mesh&&studio.grid?studio.grid.counts.join(' × '):'';
    mark();
  }
  globalThis.refreshOrbitalPlot=diagram;
  Object.assign(actions,{
    orbitalPanel:()=>switchTool('orbitalPanel'),
    pickMO:el=>selectMO(Number(el.dataset.id)),canvasColor:el=>color(el.dataset.id),
    wbLabels:()=>actions.labels(),wbMeasure:()=>actions.measure(),
    wbSurface:el=>{const kind=el.dataset.id;if(studio.field===kind)setMode('structure');else displayField(kind,.01)}
  });
  function translate(){
    globalThis.WorkspaceSections?.labels();
    const labels={nextStudy:['Next…','次へ…'],import:['Open','開く'],bundle:['Save','保存'],wbMeasure:['Measure','距離'],wbLabels:['Labels','ラベル'],style:['Model','モデル'],density:['Density','電子密度'],esp:['ESP','静電ポテンシャル'],motion:['Movie','動画'],jobs:['Jobs','ジョブ'],media:['Export…','書き出し…'],orbitalPanel:['Orbitals','軌道']};
    for(const n of $$('#workbar button,[data-action=orbitalPanel]')){
      const pair=labels[n.dataset.id||n.dataset.action];
      if(pair)n.lastChild.nodeValue=t(...pair);
    }
    sync();
  }
  globalThis.Workbench={panel,sync,translate};
})();

// Primary work areas reuse the original editor, jobs and results actions.
;(()=>{
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const names={
    edit:['Structure','構造'],calc:['Calculate','計算'],analysis:['Results','結果'],
    research:['Workflows','ワークフロー'],tools:['Extensions','拡張機能']
  };
  const name=id=>names[id]?t(...names[id]):'';
  function labels(){
    for(const button of $$('header [data-screen]'))button.textContent=name(button.dataset.id);
  }
  let selected='minimum';
  const goals=()=>[
    ['minimum',t('Stable structure','安定構造'),t('Optimize, then check frequencies','構造最適化と振動解析'),
      t('Set charge, multiplicity, method and basis. A minimum should have no imaginary frequencies. Compare conformers before choosing the most stable one.',
        '電荷、多重度、手法、基底を指定し、虚振動がないことを確認します。複数の配座も比較してください。'),
      ['dynamics',t('Optimization + frequencies','最適化と振動数')],['conformers',t('Compare conformers','配座を比較')]],
    ['reaction',t('Reaction path','反応経路'),t('Connect reactant and product','反応物と生成物をつなぐ'),
      t('Match atom order, charge and spin at both ends. Use NEB for a path guess. Refine the saddle and check both IRC branches.',
        '反応物と生成物の原子順、電荷、スピンを揃え、NEB で経路を推定します。鞍点を精密化し両方向の IRC を確認します。'),
      ['pathNEB',t('Set up NEB','NEB を設定')],['reactionCheck',t('Verify TS and IRC','TS と IRC を検証')]],
    ['bond',t('Bond energy','結合エネルギー'),t('Define the bond and fragments','結合と解離後の断片を指定'),
      t('Choose two atoms and a distance range. Compare optimized fragments and the molecule at the same level. Check fragment spins and zero-point energy for D₀.',
        '2 原子と距離範囲を選び、分子と各断片を同一条件で最適化して比較します。D₀ には断片のスピンと零点補正も必要です。'),
      ['pathScan',t('Relaxed scan','緩和スキャン')],['energyLevels',t('Compare energies','エネルギーを比較')]],
    ['light',t('Absorption and emission','吸収・発光'),t('Plan electronic transitions','電子遷移を調べる'),
      t('Choose the spin and state count for CIS absorption. For emission, relax the excited state first, then evaluate the vertical gap there. TD-DFT input needs an external engine.',
        'CIS 吸収ではスピンと状態数を選びます。発光は励起状態を最適化し、その構造で垂直遷移を求めます。TD-DFT 入力は外部計算用です。'),
      ['photo',t('CIS absorption','CIS 吸収')],['excitedInput',t('Excited-state input','励起状態の入力')]],
    ['magnetic',t('Magnetic properties','磁気特性'),t('Choose spin and nuclei','スピンと核種を指定'),
      t('For EPR, set the open-shell multiplicity and target nucleus. For closed-shell NMR, check the basis and shielding reference. Both buttons prepare external input files.',
        'EPR では開殻多重度と対象核、閉殻 NMR では基底と遮蔽の基準を確認します。どちらも外部計算用の入力を作ります。'),
      ['eprInput','ORCA · EPR'],['nmrInput','Gaussian · NMR']],
    ['states',t('Electronic states','電子状態'),t('Resolve orbital occupations','軌道と占有数を調べる'),
      t('Set charge, spin and basis. Compare orbital energies and occupations. For near-degenerate states, inspect the active space and consider a multireference model.',
        '電荷、スピン、基底を指定し、軌道エネルギーと占有数を比較します。縮退に近い場合は活性空間と多参照法を検討します。'),
      ['configure',t('Electronic setup','電子状態を設定')],['orbitalPanel',t('View orbitals','軌道表示')],['jobs',t('External methods','外部手法')]],
    ['experiment',t('Compare with experiment','実験結果との比較'),t('Compare measured and predicted spectra','実測と予測のスペクトルを比較'),
      t('Match units, solvent and temperature. Load a reference spectrum, check the bandwidth and record any frequency scaling.',
        '単位、溶媒、温度を揃えて参照スペクトルを読み込みます。線幅を確認し、使用した振動数の補正係数を記録してください。'),
      ['experiments',t('Experimental spectra','実験スペクトル')],['specLab',t('Spectra and thermochemistry','スペクトル・熱化学')],['auditResult',t('Review result','結果を検証')]],
    ['custom',t('Develop a method','独自手法の開発'),t('Test against a reference','基準計算と比較'),
      t('Choose a reference method, basis and a small test set. Compare energies and SCF residuals. Review local Python source before running it.',
        '参照手法、基底、小規模な検証セットを選び、エネルギーと SCF 残差を比較します。Python は実行前に内容を確認してください。'),
      ['methodLab',t('Method Lab','手法開発ラボ')],['newMethod',t('Define a formula','数式で定義')],['packages',t('Packages','パッケージ')]]
  ];
  const chip=([action,text])=>btn('goalRoute',esc(text),'','goalRoute','data-route="'+action+'"');
  const route=goal=>'<h3>'+esc(goal[2])+'</h3><p>'+esc(goal[3])+'</p><div>'+goal.slice(4).map(chip).join('')+'</div>';
  function chooser(){
    const items=goals();
    return '<section class="objective"><strong>'+t('What do you want to study?','研究目的を選択')+'</strong>'+
      '<div class="goalLayout"><div class="goalList">'+items.map(([id,label])=>
        '<button type="button" data-goal="'+id+'" aria-controls="goalDetails" aria-pressed="'+(selected===id)+'">'+esc(label)+'</button>').join('')+
      '</div><div id="goalDetails" aria-live="polite">'+route(items.find(g=>g[0]===selected))+'</div></div>'+
      '<div class="goalExpert">'+chip(['calculation',t('Calculation','計算条件')])+chip(['basisLab',t('Basis library','基底ライブラリ')])+chip(['inputDeck',t('Gaussian / ORCA input editor','Gaussian / ORCA 入力エディター')])+'</div></section>';
  }
  actions.goalRoute=el=>{
    const key=el.dataset.route;
    const preset=({eprInput:['orca','epr'],nmrInput:['gaussian','nmr'],excitedInput:['gaussian','tdopt']})[key];
    if(preset){
      actions.recipes();
      for(const [index,id] of ['recipeEngine','recipeMethod'].entries()){
        const choice=document.getElementById(id);
        choice.value=preset[index];
        choice.dispatchEvent(new Event('change',{bubbles:true}));
      }
      return;
    }
    if(key==='inputDeck'||goals().some(g=>g.slice(4).some(r=>r[0]===key)))return actions[key](el);
  };
  function html(id,entries,render){
    if(!name(id))return '';
    const main={
      edit:[['molecules',t('Molecules','分子タブ')],['formula',t('Draw a structure','構造を描く')],['buildMode',t('Edit in 3D','3D 編集')],['sheet',t('Coordinates','座標表')]],
      calc:[],
      analysis:[['reportView',t('Calculation report','計算結果')],['orbitalPanel',t('Orbitals','軌道')],['auditResult',t('Verify','検証')]],
      research:[['methodComparison',globalThis.comparisonLabel?.()||'Compare classical and quantum methods'],['quantumObservation','Quantum Observation'],['study',t('Study','研究の概要')],['accuracy',t('Accuracy','精度設定')],['nextStudy',t('Next calculation','次の計算')]],
      tools:[['engineManager',t('Engines','計算エンジン')],['packages',t('Packages','パッケージ')],['methodLab',t('Method Lab','手法開発ラボ')],['agents','Codex / Claude']]
    }[id];
    const head='<div class="workspaceHead"><b>'+name(id)+'</b><span data-user-text>'+esc(state.m.name)+'</span></div>';
    const shortcuts=main.length?'<div class="workspaceLinks">'+main.map(([action,label])=>btn(action,esc(label))).join('')+'</div>':chooser();
    if(id==='calc'){
      const groups=[
        [t('Electronic structure','電子状態'),['calculation','configure','basisLab','tuning','run','methods','gfn2Xtb','dmrgStudy']],
        [t('Quantum algorithms','量子アルゴリズム'),['asSqd','sqd','quantum','kernelModel']],
        [t('Spectra and reaction paths','スペクトル・反応経路'),['ir','photo','lightStudy','pes','scan','pathways','targetGrid']],
        [t('Nuclei and crystals','量子核・結晶'),['neoStudy','isotopeStudy','atomPimd','bandGap','crystalStudy']],
        [t('Dynamics and environments','動力学・周辺環境'),['dynamics','md','bomd','qmmm']],
        [t('Jobs and external engines','ジョブ・外部エンジン'),['jobs','batch','orcaLab','native','qe','diagnostics','cluster']]
      ];
      const byKey=new Map(entries.map(row=>[row[0],row]));
      groups.push([t('Other methods','その他の手法'),entries.map(row=>row[0]).filter(key=>!groups.some(([,ids])=>ids.includes(key)))]);
      return head+groups.map(([label,keys])=>{
        const items=keys.filter(k=>byKey.has(k)).map(k=>byKey.get(k)).map(render).join('');
        return items?'<section class="calcGroup"><h3>'+label+'</h3><div class="workspaceCommands">'+items+'</div></section>':'';
      }).join('')+shortcuts;
    }
    return head+shortcuts+'<div class="workspaceCommands">'+entries.filter(([key])=>!main.some(([a])=>a===key)).map(render).join('')+'</div>';
  }
  const mobile=()=>'<div class="mobileScreens">'+Object.keys(names).map(id=>'<button type="button" data-section="'+id+'">'+name(id)+'</button>').join('')+'</div>';
  function bind(el){
    for(const b of menu.querySelectorAll('[data-section]'))b.onclick=event=>{
      event.stopPropagation();menuFor(el,b.dataset.section);
    };
    for(const b of menu.querySelectorAll('[data-goal]'))b.onclick=event=>{
      event.stopPropagation();
      selected=b.dataset.goal;
      for(const opt of menu.querySelectorAll('[data-goal]'))opt.setAttribute('aria-pressed',String(opt===b));
      const content=$('#goalDetails');
      content.innerHTML=route(goals().find(g=>g[0]===selected));
      if(content.getBoundingClientRect().bottom>menu.getBoundingClientRect().bottom)content.scrollIntoView({block:'nearest'});
    };
  }
  globalThis.WorkspaceSections={name,labels,html,mobile,bind};
  labels();
})();
