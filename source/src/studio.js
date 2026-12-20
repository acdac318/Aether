'use strict';
const inspector=$('#inspector');
const menu=$('#menu');
const menuNames={file:'ファイル',edit:'Structure',view:'表示',calc:'Calculate',analysis:'Results',research:'Workflows',tools:'Extensions',help:'ヘルプ'};

const themeLabel=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
let appearance=AetherTheme.mode;
function applyAppearance(value){
  AetherTheme.preview(value);
  if(state.m){
    const preview=panel.open&&$('#panel #dots');
    background(preview?backgroundColor(preview.value,$('#panel #backColor')?.value):currentColor());
    globalThis.Workbench?.sync();
  }
  globalThis.refreshOrbitalPlot?.();
}
function chooseAppearance(value){
  if(!['light','dark','system'].includes(value))return;
  AetherTheme.set(value);
  globalThis.AetherVersions?.appearance(value).catch(e=>notify(e.message));
}
function restoreAppearance(value){
  if(!AetherTheme.explicit)AetherTheme.set(value);
}
window.addEventListener('aether-appearance',()=>{
  appearance=AetherTheme.mode;
  applyAppearance(appearance);
});
applyAppearance(appearance);
const menuEntries=()=>{
  const base={
  file:[['inputDeck','Gaussian / ORCA · Job editor…'],['library','分子を選ぶ'],['editNew','新規作成'],['import','ファイルを開く…','Ctrl O'],['migrate','ORCA → Aether…'],['files','入力と出力…'],['project','プロジェクト…'],['conditions','設定を共有…'],['bundle','保存 · .aether','Ctrl S'],['saveAs',globalThis.interfaceLanguage==='ja'?'別名保存…':'Save As…'],['versions',globalThis.interfaceLanguage==='ja'?'バージョンと復元…':'Versions & recovery…'],['json','JSON を保存'],['export','書き出す…'],['motion','Movie studio…'],['media','画像・動画…']],
  edit:[['molecules','Molecules…'],['precision','Symmetry, stereo & isotopes…'],['formula',globalThis.interfaceLanguage==='ja'?'構造式エディター…':'Structure editor…'],['sheet','Coordinate sheet…'],['buildMode','3D で編集'],['undoEdit','元に戻す','Ctrl Z'],['redoEdit','やり直す','Ctrl Y'],['edit','構造を編集…'],...(store.draft?[['resume','下書きに戻る']]:[]),['measure',state.measure?'測定を終了':'原子間距離を測る','M'],['native','計算入力を作成…']],
  view:[['switchTheme',document.documentElement.dataset.theme==='dark'?themeLabel('Light mode','ライトモード'):themeLabel('Dark mode','ダークモード')],['layerStack','Layers…'],['camera','構図を決めて撮影…'],['compare','並べて比較…'],['style','表示モデル…'],['labels','原子ラベル','L'],['spin',view.spin?'自動回転を停止':'自動回転','Space'],['reset','視点を戻す','R'],['in','拡大','＋'],['out','縮小','−'],['focus','分子だけを表示','F']],
  calc:[['ir','FT-IR…'],...(globalThis.molecularCommands?.()||[]),['calculation','Calculation…'],['dmrgStudy','DMRG…'],['atomPimd',globalThis.interfaceLanguage==='ja'?'多原子 PIMD…':'Multi-atom PIMD…'],['targetGrid',globalThis.interfaceLanguage==='ja'?'精度指定 · 必要な計算点…':'Adaptive grid…'],['neoStudy',globalThis.interfaceLanguage==='ja'?'NEO · 量子核…':'NEO · Quantum nuclei…'],['bandGap',globalThis.interfaceLanguage==='ja'?'結晶バンドギャップ…':'Crystal band gap…'],['gfn2Xtb','GFN2-xTB…'],['crystalStudy',globalThis.interfaceLanguage==='ja'?'結晶の物性・周期 NEO…':'Crystal properties · NEO…'],['isotopeStudy',globalThis.interfaceLanguage==='ja'?'同位体効果 · PCET…':'Isotope effects · PCET…'],['lightStudy',globalThis.interfaceLanguage==='ja'?'励起状態 · 発光…':'Excited states · Emission…'],['basisLab','Basis library…'],['configure','Quick setup…'],['tuning','SCF & symmetry…'],['run',state.busy?'計算を中止':'計算を実行','Ctrl ↵'],['pathways','TS · NEB · IRC…'],['dynamics','構造最適化・振動数…'],['md','MD・分子動力学…'],['bomd','BOMD…'],['qmmm','QM/MM…'],['photo','光化学・UV-Vis…'],['pes','PES · Energy surface…'],['scan','距離スキャン・拘束…'],['batch','一括計算…'],['jobs','ジョブ管理・外部実行…'],['methods','計算手法…'],['orcaLab','ORCA · Advanced…'],['native','ORCA・Gaussian…'],['qe','Quantum ESPRESSO…'],['diagnostics','ログ診断…'],['cluster','スーパーコンピューター…'],['quantum','VQE · OpenQASM…'],['sqd','SQD · VQE · QPE…']],
  analysis:[['ir','FT-IR…'],['experiments',globalThis.interfaceLanguage==='ja'?'実験スペクトル…':'Experimental spectra…'],['orbitalDiagram','Orbital diagram · Excel…'],['energyLevels','Reaction levels · Excel…'],['auditResult','Check results…'],['volumes','Cube math & cavity…'],['specLab','Spectra & thermochemistry…'],['orbitalPanel','Orbitals & surfaces'],['pes','PES · Energy surface…'],['reportView','計算結果…'],['compare','並べて比較…'],['fieldView','密度・電位・断面…'],['history','履歴…'],...(state.m.source?[['source','読み込んだログ…']]:[]),['orbital','分子軌道'],['charges','Mulliken 電荷'],['media','画像・動画…'],['csv','データを CSV に保存']],
  research:[['methodComparison',globalThis.comparisonLabel?.()||'Compare classical and quantum methods'],['quantumObservation','Quantum Observation…'],['observableStudy',globalThis.interfaceLanguage==='ja'?'研究目的 · ΔΔP…':'Research goal · ΔΔP…'],['study','Research log…'],['nextStudy','Next calculation…'],['pathways','Reaction paths…'],['reactionCheck','Verify reaction…'],['conformers','Conformers…'],['layers','Layers & link atoms…'],['figure','Publication figure…'],['recipes','Specialist methods…'],['response','Response properties…'],['vibronic','Vibronic spectra…'],['adaptive','Adaptive q scan…'],['parallel','MPI / GPU…'],['dispatch','Compute sites…'],['metals','Metals & relativity…'],['orcaLab','ORCA · Advanced…'],['localCC','DLPNO · Psi4…'],['migrate','ORCA → Aether…'],['chatPlan','Run from chat…'],['formula',globalThis.interfaceLanguage==='ja'?'構造式エディター…':'Structure editor…'],['sheet','Coordinate sheet…'],['materials','Materials & interfaces…'],['proteins','Protein viewer…'],['cite','Citation…']],
  tools:[['engineManager','Calculation engines…'],['packages','Aether Packages…'],['methodLab','Method lab…'],['chatPlan','ChatGPT · Web…'],['extensions','GitHub から追加…'],['batch','一括計算・ワークフロー…'],['methods','手法を管理…'],['newMethod','式から手法を作成…'],['ai','AI に質問…'],['agents','Codex・Claude…'],['cluster','HPC・Slurm…'],['quantum','量子回路…']],
  help:[
    ['purposeTools',themeLabel('Tools by goal','目的別の操作')+(globalThis.AetherPalette?.role?' · '+globalThis.AetherPalette.role:'…')],
    ['learnWater',themeLabel('Tutorial · Water vibrations','チュートリアル · 水の振動')],
    ['learnNitrogen',themeLabel('Tutorial · Nitrogen (AS-SQD)','チュートリアル · 窒素の量子計算')],
    ['learnAll',themeLabel('All tutorials…','チュートリアル一覧…')],
    ['cite','Citation…'],['guide','使い方・ショートカット']
  ]
  };
  return globalThis.AetherLab?.menus(base)||base;
};
let owner=null;
function hideMenu(){
  menu.hidden=true;menu.innerHTML='';owner?.classList.remove('open');owner?.setAttribute('aria-expanded','false');owner=null;
}
function menuFor(el,id){
  if(owner===el&&!menu.hidden&&el.dataset.id===id){hideMenu();return}
  if(owner)hideMenu();
  const entries=menuEntries(),screen=globalThis.WorkspaceSections;
  const render=([act,t,h])=>btn(act,esc(t)+(h?`<small>${esc(h)}</small>`:''),'','item');
  const fallback=()=> (id==='all'?Object.keys(entries):[id]).map(k=>(id==='all'?`<div class="group">${screen?.name(k)||menuNames[k]}</div>`:'')+
    entries[k].map(render).join('')).join('');
  menu.classList.toggle('workspaceMenu',!!screen?.name(id));
  menu.innerHTML=screen?.html(id,entries[id],render)||((id==='all'?btn('settings',globalThis.interfaceLanguage==='ja'?'設定':'Setting','','item')+(screen?.mobile()||''):'')+fallback());
  screen?.bind(el);
  owner=el;el.setAttribute('aria-expanded','true');el.classList.add('open');menu.hidden=false;
  const r=el.getBoundingClientRect(),width=menu.offsetWidth;
  menu.style.left=Math.max(9,Math.min(innerWidth-width-9,menu.classList.contains('workspaceMenu')?(innerWidth-width)/2:r.left-7))+'px';
  menu.scrollTop=0;
}
document.addEventListener('pointerdown',e=>{if(!e.target.closest('#menu,[data-action=menu]'))hideMenu()});
document.addEventListener('click',e=>{if(menu.contains(e.target))hideMenu()});
document.addEventListener('keydown',e=>{
  if(menu.hidden)return;
  const items=$$('#menu button'),i=items.indexOf(document.activeElement);
  if(e.key==='Escape'){e.preventDefault();e.stopImmediatePropagation();owner?.focus();hideMenu()}
  if(e.key==='ArrowDown'||e.key==='ArrowUp'){e.preventDefault();items[(i+(e.key==='ArrowDown'?1:-1)+items.length)%items.length]?.focus()}
  if(e.key==='Tab')hideMenu();
},true);
window.addEventListener('resize',hideMenu);
$$('header [data-action=menu]').forEach(b=>b.addEventListener('pointerenter',e=>{if(owner&&owner!==b&&e.pointerType==='mouse')menuFor(b,b.dataset.id)}));
function applyAccent(c='#175cfa'){
  if(!/^#[\da-f]{6}$/i.test(c))c='#175cfa';
  const [r,g,b]=c.slice(1).match(/../g).map(s=>parseInt(s,16)/255).map(v=>v<=.04045?v/12.92:((v+.055)/1.055)**2.4);
  const light=r*.2126+g*.7152+b*.0722;
  document.documentElement.style.setProperty('--blue',c);
  document.documentElement.style.setProperty('--accent-text',light>.18?'#111':'#fff');
  document.documentElement.style.setProperty('--linkcolor',light>.27?'#202020':c);
}
function renderBottom(){
  $('#configMol').textContent=state.m.name+'   '+Molecule.formula(state.m.atoms);
  const {result:r,failed,busy}=state,s=state.m.source;
  const v=r?.energy??s?.energy;
  const working=busy||!!failed;
  $('#status').textContent=busy?'この端末で計算中':failed?'計算できませんでした':r?r.format?'外部計算 · 全エネルギー':r.energies.length?'全エネルギー · 収束':'ポテンシャルの総和':s?.energy!=null?'元ファイルの値':'次の操作';
  const summary=$('#energy');
  if(v!=null&&!working)EnergyView.render(summary,v);
  else summary.textContent=busy?'計算を準備中…':failed||'計算条件を確認';
  summary.title=summary.textContent;
  $('#next').textContent=busy?'中止':failed?'条件を見直す':r?'結果を見る':'計算を実行';
  $('#dipoleStat').innerHTML=r?.dipoleDebye!=null?'<span>双極子モーメント</span><b>'+num(r.dipoleDebye,3)+' D</b>':'';
  if(r?.format==='wave'&&v==null){$('#energy').textContent='軌道データ';$('#status').textContent=r.method}
  $('#spin').disabled=!!view.locked;$('#percent').disabled=!!view.locked;
  $('#spin').innerHTML=view.spin?'回転を停止':'<span class="playmark"></span>自動回転';
  $('#spin').classList.toggle('playing',view.spin);
  $('#spin').setAttribute('aria-pressed',String(view.spin));
}
function openInspector(what){
  if(panel.open)panel.close();
  $('#inspectorTitle').textContent=what==='settings'?'計算条件':state.m.name;
  inspector.dataset.show=what;
  if(!inspector.open)inspector.showModal();
  inspector.scrollTop=0;
}
inspector.addEventListener('click',e=>{
  if(e.target!==inspector)return;
  const b=inspector.getBoundingClientRect();
  if(e.clientX<b.left||e.clientX>b.right||e.clientY<b.top||e.clientY>b.bottom)inspector.close();
});
const samples=()=>[...Molecule.library,...(store.added||[])];
function sampleInfo(){
  const m=state.m,items=[Molecule.formula(m.atoms),level(),'電荷 '+m.charge];
  return esc(items.join('　'));
}
Object.assign(actions,{
  menu(el){menuFor(el,el.dataset.id)},
  dismiss(){inspector.close()},
  configure(){
    openInspector('settings');
    globalThis.RunInsights?.setup();
    const previous=$('#conditionError');previous?.remove();
    if(state.failed)$('#spinInfo').insertAdjacentHTML('afterend',`<p id="conditionError" class="note error">${esc(state.failed)}</p>`);
  },
  next(el,event){if(state.failed)actions.configure();else if(state.result)actions.reportView();else actions.run(el,event)},
  reportView(){
    if(!state.result){if(state.m.source)return actions.source();return actions.configure()}
    results();
    $('#results').insertAdjacentHTML('beforeend',bar(btn('export','書き出す','','link')+btn('configure','計算条件を変更','','link')));
    openInspector('results');
  },
  orbital(){setMode('orbital')},charges(){setMode('charge')},
  switchTheme(){chooseAppearance(document.documentElement.dataset.theme==='dark'?'light':'dark')},
  settings(){
    show('環境設定','Settings',btn('profiles',themeLabel('Research environments','研究環境'))+btn('packageHub',themeLabel('Extension settings','拡張機能の設定'))+btn('labBackdrop',themeLabel('Video & GIF','動画・GIF 背景'))+btn('languages','Language · '+interfaceLanguage.toUpperCase())+
      select(themeLabel('Appearance','外観'),'appearance',{light:themeLabel('Light','ライト'),dark:themeLabel('Dark','ダーク'),system:themeLabel('Follow system','システムに合わせる')})+
      `<label>アクセントカラー<div class="row"><input type="color" style="max-width:115px" id="accent" value="${store.accent||'#175cfa'}"><span id="colorCode" class="mono">${esc(store.accent||'#175cfa')}</span>${btn('defaultColor','青に戻す','','link')}</div></label>`+
      select('分子の質感','finish',{satin:'サテン · 控えめな光沢',matte:'マット',gloss:'光沢'})+
      '<label>背景'+bgFields()+'</label>'+
      select('エネルギーの単位','unit',{Ha:'Hartree (Ha)',eV:themeLabel('Electronvolt (eV)','電子ボルト (eV)'),'kcal/mol':'kcal/mol','kJ/mol':'kJ/mol'})+
      select('サンプル・XYZ を開くとき','auto',{on:'自動で計算',off:'構造だけ表示'})+
      primary('applySettings','設定を保存')+'<p>Aether '+globalThis.AetherCitation.version+'　設定と履歴はこのブラウザに保存します。</p>');
    $('#appearance').value=appearance;$('#appearance').onchange=e=>applyAppearance(e.target.value);
    setupBg(false);$('#unit').value=store.units;EnergyView.picker($('#unit'));$('#auto').value=store.auto?'on':'off';$('#finish').value=view.finish||'satin';
    $('#accent').oninput=e=>{$('#colorCode').textContent=e.target.value;applyAccent(e.target.value)};
    $('#finish').onchange=e=>{view.finish=e.target.value;scene.update()};
  },
  defaultColor(){$('#accent').value='#175cfa';$('#accent').dispatchEvent(new Event('input'))},
  applySettings(){
    chooseAppearance($('#appearance').value);
    store.accent=$('#accent').value;store.finish=$('#finish').value;store.background=$('#panel #dots').value;store.color=$('#panel #backColor').value;
    const prior=store.units;
    store.units=$('#unit').value;store.auto=$('#auto').value==='on';
    save();refresh();results();close();drawTools();scene.update();EnergyView.sync(prior);
  },
  resume(){
    if(!store.draft)return;
    const d=store.draft;actions.edit(null,true);
    $('#editName').value=d.name;$('#editCharge').value=d.charge;$('#xyz').value=d.xyz;
    notify('座標の下書きを復元しました。');
  },
  clearDraft(){delete store.draft;save();renderDraft();close()}
});
function renderDraft(){
  $('#resumeBtn')?.remove();
  if(store.draft)$('#formula').insertAdjacentHTML('afterend',`<button id="resumeBtn" class="link" data-action="resume">${esc(store.draft.name||'分子')} の編集を再開</button>`);
}
panel.addEventListener('input',e=>{
  if(!['editName','xyz','editCharge'].includes(e.target.id))return;
  store.draft={name:$('#editName').value,charge:$('#editCharge').value,xyz:$('#xyz').value};save();renderDraft();
});
panel.addEventListener('close',()=>{
  applyAppearance(appearance);applyAccent(store.accent);background();
  if(view.finish!==store.finish){view.finish=store.finish||'satin';scene.update()}
});
let resumeView;
function stashView(){
  if(!state.m)return;
  store.view={pose:view.locked?getPose():null,name:state.m.name,m:view.m,dx:view.dx,dy:view.dy,zoom:view.zoom,style:view.style,labels:view.labels,mode:studio.field?'structure':view.mode,mo:state.mo,iso:state.iso};
  save();
}
function restoreView(){
  const v=resumeView;resumeView=null;
  if(!v||v.name!==state.m.name)return;
  Object.assign(view,{m:v.m,dx:v.dx,dy:v.dy,zoom:v.zoom,style:v.style,labels:v.labels,appear:1});
  if(v.pose){try{setPose(v.pose)}catch{unlockFrame()}}
  if(v.mode!=='structure'&&state.result){
    state.iso=v.iso;setMode(v.mode);
    if($('#mo')&&v.mo!==state.mo&&state.result.orbitals[v.mo]){$('#mo').value=v.mo;sampleGrid()}
  }
  scene.update();
}
window.addEventListener('pagehide',stashView);
document.addEventListener('visibilitychange',()=>{if(document.hidden)stashView()});
function startWorkspace(){
  const restore=store.m,computed=store.lastRun??store.auto,interrupted=store.wasRunning,remote=store.cluster;
  view.finish=store.finish||'satin';
  resumeView=store.view;
  const published=ReferenceFields.linked();
  if(published){ReferenceFields.open(published);renderDraft();return}
  openMolecule(restore||Molecule.library[linkSession?2:0],{method:store.method||'rhf',result:remote,record:!restore,run:restore?!!computed&&!interrupted:store.auto});
  if(!state.busy&&resumeView)restoreView();
  if(store.tool==='camera')switchTool('camera');
  if(interrupted){$('#energy').textContent='前回の計算を再開';$('#next').textContent='再計算する'}
  renderDraft();
}
