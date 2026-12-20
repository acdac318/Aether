'use strict';
const $=s=>document.querySelector(s), $$=s=>Array.from(document.querySelectorAll(s));
const esc=s=>String(s).replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
function ico(name){return ({Minus:'−',Plus:'＋',Trash2:'削除',X:'閉じる',ChevronDown:''})[name]||''}
$$('i[data-icon]').forEach(el=>el.outerHTML=ico(el.dataset.icon));
const linkSession=location.hash.startsWith('#field=')||!!document.querySelector('meta[name="aether-field"]')||location.hash.startsWith('#run=')||location.hash.startsWith('#tutorial=');
const key='aether:0.1',Ha=27.211386245981;
let store={title:'マイプロジェクト',methods:[],history:[],units:'Ha',dots:true,background:'theme',auto:true,accent:'#175cfa'};
try{const cached=JSON.parse(localStorage.getItem(key));if(!linkSession&&cached?.version===1)store=cached;if(linkSession){store.auto=false;store.title='Temporary study'}}catch{}
const state={m:null,method:'rhf',result:null,busy:false,measure:false,job:null,grid:null,iso:.05,mo:0,failed:'',started:0};
const scene=Renderer.create($('#scene'),$('#axes'),(...a)=>onPick(...a),z=>{$('#percent').textContent=z+'%';cameraSync()});
const view=scene.state;
const workerURL=URL.createObjectURL(new Blob([$('#compute').textContent],{type:'text/javascript'}));
const methodNames={rhf:'Hartree–Fock (RHF)',mp2:'Møller–Plesset (MP2)',lda:'DFT · LDA-X（交換のみ・24 基底まで）',uhf:'非制限 Hartree–Fock (UHF)',rohf:'ROHF','scs-mp2':'SCS-MP2'};
const custom=()=>store.methods.find(m=>m.id===state.method);
const level=()=>custom()?.name||((state.method==='lda'?'LDA-X':state.method.toUpperCase())+' / '+(state.m.basisSet||'sto-3g').toUpperCase()+(state.m.frozenCore&&state.method.endsWith('mp2')?' · FC':''));
const opt=(id,label)=>`<option value="${esc(id)}">${esc(label)}</option>`;
const btn=(act,name,icon='',cls='btn',attrs='')=>`<button class="${cls}" data-action="${act}" ${attrs}>${icon?ico(icon):''}${name}</button>`;
const num=(x,places=6)=>Number.isFinite(x)?(Math.abs(x)>=1e7?x.toExponential(4):x.toFixed(places)).replace(/^-/,'−'):'—';
const panel=$('#panel');
let toastTime;
function notify(message){
  if(panel.open){const area=$('#notice');if(area){area.textContent=message;area.scrollIntoView({block:'nearest'});return}}
  const t=$('#toast');t.textContent=message;t.classList.add('show');clearTimeout(toastTime);
  toastTime=setTimeout(()=>t.classList.remove('show'),3300);
}
function download(file,data,type='text/plain;charset=utf-8'){
  const a=document.createElement('a'),url=URL.createObjectURL(data instanceof Blob?data:new Blob([data],{type}));
  globalThis.AetherRecords?.rememberFile(file);
  a.href=url;a.download=file.replace(/[\\/:*?"<>|\x00-\x1f]/g,'_');document.body.append(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),5000);
}
function png(){actions.media()}
function save(){
  applyAccent(store.accent);store.version=1;store.m=state.m;store.method=state.method;
  store.cluster=state.result?.format?state.result:undefined;
  $('#projectName').textContent=store.title==='マイプロジェクト'&&globalThis.localLabel?localLabel(store.title):store.title;
  background();
  store.lastRun=!!state.result;store.wasRunning=state.busy;
  if(linkSession){$('#saved').textContent='';return}
  try{localStorage.setItem(key,JSON.stringify(store));$('#saved').textContent='保存済み'}
  catch{$('#saved').textContent='未保存・書き出してください'}
}
function refreshMethods(){
  $('#method').innerHTML=Object.entries(methodNames).map(([k,v])=>opt(k,v)).join('')+store.methods.map(m=>opt(m.id,m.name)).join('')+opt('new','＋ 独自手法を追加…');
  if(!custom()&&!Object.hasOwn(methodNames,state.method))state.method='rhf';
  globalThis.PackageUI?.appendMethods?.($('#method'));
  $('#method').value=state.method;
  const pairs=custom()?.type==='pairs';
  $('#basis').innerHTML=pairs?opt('none','なし'):opt('sto-3g','STO-3G')+opt('3-21g','3-21G')+opt('6-31g','6-31G');
  $('#basis').disabled=pairs;
  if(!pairs)$('#basis').value=state.m.basisSet||'sto-3g';
  $('#multi').value=state.m.multiplicity||1;
  $('#frozenLabel').hidden=!state.method.endsWith('mp2');
  $('#frozen').value=state.m.frozenCore?'freeze':'all';
}
function refresh(){
  const {m}=state;
  $('#name').textContent=m.name;
  $('#name').title=m.name;
  $('#formula').innerHTML=`<strong>${Molecule.formula(m.atoms)}</strong><div class="rule"></div>${m.atoms.length} 原子<span class="bonds">${view.bonds.length} 結合</span>`;
  $('#sourceBar').hidden=!m.source;
  $('#sourceBar').innerHTML=m.source?`<div class="row"><span class="truncate">${esc(m.source.filename)}</span>${btn('source','原文','','link')}</div>${m.source.energy!=null?'記載値　'+num(m.source.energy,8)+' Ha':''}`:'';
  $('#charge').value=m.charge;
  $('#footerMol').textContent=state.result?.format?state.result.method:level();
  $('#spinInfo').innerHTML=custom()?.type==='pairs'?'全原子対のポテンシャル和':`${ico('CircleDot')}${Molecule.electrons(m)} 電子<div class="rule"></div>スピン多重度 ${m.multiplicity||1}${(m.multiplicity||1)===1?'（一重項）':''}`;
  $('#status').textContent=state.busy?'ローカル計算中':state.failed?'計算に失敗':state.result?.format?'外部結果':state.result?'計算完了':'待機中';
  $('#status').classList.toggle('busy',state.busy);
  renderBottom();
  globalThis.Workbench?.sync();
  globalThis.MoleculeTabs?.sync();
  $('#run').innerHTML=state.busy?ico('Square')+'計算を中止':ico('Play')+'計算を実行<kbd>Ctrl ↵</kbd>';
  $('#run').classList.toggle('busy',state.busy);
  const legend=studio.field==='cube'&&Number.isInteger(studio.cube?.quantumSite)?[['ρ · '+(studio.cube.isotope==='D'?'D':'H')+' #'+(studio.cube.quantumSite+1),view.surface?.palette==='classic'?'#008b03':'#0c26e3']]:studio.field==='esp'?[['−0.05','#ed3a44'],['0','#eef1f5'],['+0.05 a.u.','#1859ed']]:studio.field==='density'?[['電子密度','#377bff']]:view.mode==='orbital'?[['正','#377bff'],['負','#f34a61']]:view.mode==='charge'?[['正','#377bff'],['負','#f34a61']]:Molecule.counts(m.atoms).slice(0,6).map(([el])=>[el,Molecule.color(el)]);
  const legendHTML=legend.map(([el,color])=>`<span><i class="ball" style="background:${color}"></i>${el}</span>`).join('');
  const active={pointer:!state.measure,measure:state.measure,labels:view.labels,spin:view.spin,focus:document.body.classList.contains('focus')};
  for(const el of $$('.tabs button')){
    const a=el.dataset.action;
    if(a==='mode'||a in active){
      const on=a==='mode'?(!studio.field||studio.field==='cube')&&el.dataset.key===view.mode:active[a];
      el.classList.toggle('active',on);el.setAttribute('aria-pressed',String(on));
    }
  }
  viewSwitch.sync(legendHTML);
}
function stopGrid(result,error){
  if(state.grid)globalThis.TaskDesk?.finish(state.grid,result,error);
  state.grid?.terminate();state.grid=null;view.mesh=null;
}
function clearJob(){
  $('#riFloating')?.remove();
  state.job=null;state.busy=false;state.failed='';state.progress=null;state.started=0;
}
function cancel(){
  if(state.job){
    globalThis.RunInsights?.end(state.job);
    state.job.onmessage=state.job.onerror=null;
    state.job.terminate();
  }
  clearJob();
}
function invalidate(){
  globalThis.LayerStack?.clear();view.basisColors=null;
  // The worker already owns a snapshot. An edit starts a new draft, not a cancellation.
  if(globalThis.TaskDesk?.has(state.job))clearJob();else cancel();
  stopGrid();state.result=null;view.charges=[];setMode('structure');
  refreshMethods();refresh();results();save();
  if($('#inspector').open&&$('#inspector').dataset.show==='settings')globalThis.RunInsights?.setup();
}
function openMolecule(m,{method='rhf',result=null,run=store.auto,record=true}={}){
  beforeLoad();
  // Keep computations attached to their original tabs or their task snapshots.
  if(state.job&&(globalThis.MoleculeTabs?.tracks(state.job)||globalThis.TaskDesk?.has(state.job)))clearJob();else cancel();
  stopGrid();state.measure=false;$('#stage').classList.remove('measuring');
  state.m=structuredClone(m);state.method=method;state.result=result;
  scene.load(Builder.prepare(m),!resumeView);drawTools();$('#inspector').close();view.charges=result?.charges||[];selectAtom();
  refreshMethods();setMode('structure');results();save();
  if(result&&record&&Number.isFinite(result.energy)&&result.format!=='wave')remember();
  if(!result&&run&&!m.atoms.some(a=>Molecule.elements.indexOf(a.el)>18))calculate(record);
}
function remember({result:r,m,method,definition=custom(),label=level()}=state){
  const item={m,method,custom:definition,time:Date.now(),energy:r.energy,environment:r.environment,converged:r.converged,label:r.format?r.method:label,remote:r.format?r:undefined};
  const prev=store.history[0];
  if(prev&&prev.label===item.label&&JSON.stringify(prev.m)===JSON.stringify(m)&&prev.energy===item.energy)store.history.shift();
  store.history.unshift(structuredClone(item));store.history.length=Math.min(store.history.length,24);
  save();
}
let idleWorker,releaseWorker;
function displayProgress(progress){
  if(!progress)return;
  const label='SCF '+progress.iteration+' 回目';
  $('#energy').textContent=label;
  const detail=$('#progressText');
  if(detail)detail.textContent=label+' • '+num(progress.energy)+' Ha';
}
function calculate(record=true,bypass=false,retryOf){
  if(!state.busy&&state.m.atoms.some(a=>Molecule.elements.indexOf(a.el)>18))return actions.metals();
  if(state.busy){cancel();refresh();results();save();return}
  const restart=bypass?undefined:state.result?.restart;
  invalidate();
  const started=performance.now(),tabs=globalThis.MoleculeTabs;
  let w;
  const current=()=>state.job===w||!!tabs?.tracks(w)||!!globalThis.TaskDesk?.has(w);
  function fail(message){
    globalThis.RunInsights?.end(w,null,message);
    if(w&&w!==state.job){
      w.onmessage=w.onerror=null;w.terminate();
      tabs?.updateJob(w,{failed:message,job:null,progress:null});
      return;
    }
    cancel();state.failed=message;refresh();results();save();notify(message);
  }
  try{
    // Capture geometry, labels and settings before IndexedDB or the worker can yield.
    const run=structuredClone({m:state.m,method:state.method,definition:custom()||null,label:level(),environment:globalThis.AetherLab?.snapshot()});
    const {m,method,definition,label}=run;
    clearTimeout(releaseWorker);
    w=state.job=idleWorker||new Worker(workerURL);idleWorker=null;
    globalThis.RunInsights?.begin(w,run,started,retryOf);
    state.started=started;state.busy=true;refresh();results();save();
    w.onerror=()=>fail('計算用 Worker を開始できません。新しいブラウザで開き直してください。');
    w.onmessage=({data})=>{
      if(!current())return;
      if(data.error)return fail(data.error);
      if(data.progress){
        globalThis.RunInsights?.update(w,data.progress);
        if(state.job===w)displayProgress(state.progress=data.progress);
        else tabs?.updateJob(w,{progress:data.progress});
        return;
      }
      const result={...data.result,elapsed:performance.now()-started,method:label,environment:run.environment};
      globalThis.RunInsights?.end(w,result);
      // Concurrent finishes share one warm spare, never a growing idle pool.
      clearTimeout(releaseWorker);idleWorker?.terminate();
      idleWorker=w;w.onmessage=null;w.onerror=null;
      releaseWorker=setTimeout(()=>{if(idleWorker===w){w.terminate();idleWorker=null}},45000);
      if(state.job!==w){
        tabs?.updateJob(w,{job:null,progress:null,result,failed:''});
        if(record)remember({...run,result});
        return;
      }
      clearJob();state.result=result;
      view.charges=result.charges;scene.update();if(record)remember({...run,result});else save();refresh();results();if(resumeView)restoreView();
      $('#results').animate?.([{opacity:.5,transform:'translateY(4px)'},{opacity:1,transform:'none'}],{duration:matchMedia('(prefers-reduced-motion: reduce)').matches?0:300});
    };
    BrowserReuse.dispatch(w,{atoms:m.atoms,charge:m.charge,multiplicity:m.multiplicity||1,basisSet:m.basisSet||'sto-3g',frozenCore:!!m.frozenCore,method,custom:definition||undefined,tuning:m.tuning,restart},{current,bypass});
  }catch(e){fail(e.message)}
}
function frontier(r){
  const h=r.orbitals.findLastIndex(o=>o.occupation>0),l=h+1<r.orbitals.length?h+1:-1;
  return {h,l,gap:h>=0&&l>=0?(r.orbitals[l].energy-r.orbitals[h].energy)*Ha:null};
}
function chart(es){
  if(es.length<2)return '';
  const values=es.slice(1).map((v,i)=>Math.log10(Math.max(1e-15,Math.abs(v-es[i]))));
  let high=Math.max(0,Math.ceil(Math.max(...values))),low=Math.min(-4,Math.floor(Math.min(...values)));
  if((high-low)%2)low--;
  const y=v=>10+78*(high-v)/(high-low),x=i=>values.length===1?165:36+255*i/(values.length-1);
  const points=values.map((v,i)=>[x(i),y(v)]),path='M'+points.map(p=>p.join(',')).join(' L');
  const ticks=[...new Set(Array.from({length:Math.min(5,values.length)},(_,i)=>Math.round(i*(values.length-1)/Math.max(1,Math.min(4,values.length-1)))))];
  return `<div class="chart"><div class="chartHeading">SCF 収束履歴 <small> |ΔE| · Ha</small><div class="spacer"></div><small>${es.length} 回</small></div>
    <svg class="plot" viewBox="0 0 300 112" role="img" aria-label="SCF 各反復のエネルギー差、対数目盛">
    <defs><linearGradient id="blueArea" x1="0" y1="0" x2="0" y2="1"><stop offset="0%" stop-color="#477aff" stop-opacity=".21"/><stop offset="100%" stop-color="#477aff" stop-opacity=".015"/></linearGradient></defs>
    ${[high,(high+low)/2,low].map(v=>`<path d="M36 ${y(v)}H292" stroke="#dfe5ef" fill="none" stroke-dasharray="3 3"/><text fill="#71819c" x="0" y="${y(v)+4}">${v===0?'1':'1e'+v}</text>`).join('')}
    <path d="${path} L${x(values.length-1)},88 L${x(0)},88 Z" fill="url(#blueArea)" class="plotfill"/>
    <path d="${path}" fill="none" stroke="#3467ff" stroke-width="2.45" pathLength="1" stroke-linecap="round" stroke-linejoin="round" class="plotline"/>
    ${points.map(([px,py],i)=>`<circle cx="${px}" cy="${py}" r="${i===points.length-1?4:points.length>32?1.7:3.25}" stroke="white" stroke-width="1.3" fill="#3366ff"><title>SCF #${i+2} ｜ ${num(es[i+1],10)} Ha ｜ |ΔE| = ${Math.abs(es[i+1]-es[i]).toExponential(3)} Ha</title></circle>`).join('')}
    ${ticks.map(i=>`<text x="${x(i)}" y="107" text-anchor="middle" fill="#7383a0">${i+2}</text>`).join('')}</svg></div>`;
}
function metric(title,value,unit=''){return `<div class="metric">${title}<b>${value}<span class="metricUnit">${unit}</span></b></div>`}
function orbitalStatus(s,energy){
  const ja=globalThis.interfaceLanguage==='ja';
  const msg={no_negative_mode_found:ja?'負の曲率なし':'No negative mode found',near_zero:ja?'縮退の可能性':'Near-zero mode',unstable:ja?'不安定な解':'Unstable',inconclusive:ja?'判定保留':'Inconclusive',no_rotations:ja?'回転自由度なし':'No orbital rotations'};
  return (ja?'実軌道の安定性':'Real orbital stability')+' · '+(msg[s.status]||'—')+(s.accepted?' · ΔE '+num(s.first.energy-energy,6)+' Ha '+(ja?'低下':'lower'):'');
}
function spinCheck(ro){
  const ja=globalThis.interfaceLanguage==='ja';
  return '<div class="resultNote">'+(ja?'UHF にスピン汚染あり。比較用の ROHF':'Spin contamination in UHF. Separate ROHF reference')+'</div>'+
    (ro.converged?metric('ROHF',num(ro.energy,9),'Ha')+metric('ROHF ⟨S²⟩',num(ro.spinSquared,5))+(ro.stateSearch?'<div class="resultNote">'+esc(orbitalStatus(ro.stateSearch,ro.energy))+'</div>':''):'<div class="resultNote">'+(ja?'ROHF 未収束':'ROHF did not converge')+'</div>');
}
function results(){
  const box=$('#results'),r=state.result;
  let content=`<div class="sectionTitle">${ico('ChartNoAxesCombined')}<h2>計算結果</h2><div class="spacer"></div>${r?`<span class="badge">${ico('CircleCheck')} ${r.energies.length?'収束':'完了'}</span>`:''}</div>`;
  if(!r){
    const message=state.busy?'分子積分を計算しています…':state.failed||'条件を確認して「計算を実行」を押してください。結果はこの端末で計算します。';
    box.innerHTML=content+`<div class="note ${state.failed?'error':''}" style="margin-top:20px"><span id="progressText">${esc(message)}</span>${state.busy?'<div class="progress" style="margin-top:12px"></div>':''}</div>`;return;
  }
  const {gap}=frontier(r);
  box.innerHTML=content+
    (r.format?`<div class="resultNote">外部から読み込み · ${esc(r.method)}</div>`:'')+
    `<div class="valueLabel">${r.format?'外部計算のエネルギー':r.energies.length?'全エネルギー':'ポテンシャルの総和'}</div><div class="value" id="resultEnergy"></div>`+
    (r.format==='aether.external.v1'?chart(r.energies).replaceAll('SCF','計算'):chart(r.energies))+
    (r.correlationEnergy!=null?metric('MP2 相関エネルギー',num(r.correlationEnergy),'Ha'):'')+
    (r.correction!=null&&r.energies.length?metric('独自補正',num(r.correction),'Ha'):'')+
    (gap!=null&&state.method!=='rohf'?metric('HOMO–LUMO ギャップ',num(gap,3),'eV'):'')+
    (r.dipoleDebye!=null?metric('双極子モーメント',num(r.dipoleDebye,3),'D'):'')+
    (r.nAlpha!==r.nBeta&&r.spinSquared!=null?metric('スピン ⟨S²⟩',num(r.spinSquared,5)):'')+
    (r.stateSearch?'<div class="resultNote">'+esc(orbitalStatus(r.stateSearch,r.energy))+'</div>':'')+
    (r.spinPureReference?spinCheck(r.spinPureReference):'')+
    (r.functional==='LDA_X'?metric('LDA 交換エネルギー',num(r.exchangeEnergy),'Ha')+'<p class="resultNote">交換のみの閉殻 DFT 計算です。相関汎関数は含みません。</p>':'')+
    (r.reused?'<div class="resultNote">'+BrowserReuse.label()+'</div>':'')+
    (r.reuse?.hit?'<div class="resultNote">'+(globalThis.interfaceLanguage==='ja'?'再利用':'Reused')+' · '+esc(r.reuse.source)+' · '+esc(r.reuse.digest.slice(0,12))+'</div>':'')+
    (!r.reused&&r.elapsed!=null?metric('計算時間',(r.elapsed/1000).toFixed(3),'秒'):'')+
    (r.correlationEnergy!=null||r.correction!=null&&r.energies.length?'<div class="resultNote">軌道・電荷・双極子は RHF 参照値です。</div>':'')+
    (r.format==='aether.external.v1'&&r.electronicSettings?btn('pyResults','PySCF · Results'):'')+
    btn('details','結果の詳細'+ico('ChevronRight'),'','btn','id="details"');
  EnergyView.render($('#resultEnergy'),r.energy);
}
function setMode(mode,initialMO){
  const r=state.result;
  if(mode==='orbital'&&studio.cube&&!r?.basis)return showStudySurface('cube',studio.cubeIso);
  if(mode!=='structure'&&!r)return notify(state.busy?'計算が終わってから切り替えられます。':'先に RHF または MP2 を実行してください。');
  if(mode==='orbital'&&!r.basis)return notify('この結果に軌道係数がありません。ローカルで RHF または MP2 を計算してください。');
  if(mode==='charge'&&!r.charges.length)return notify('電荷の表示には電子状態計算が必要です。');
  stopGrid();studio.field=null;studio.grid=null;view.vector=null;view.mode=mode;
  if(view.surface)view.surface.density=false;const overlay=$('#overlay');overlay.innerHTML='';
  if(mode==='charge')overlay.innerHTML='<div class="popover">'+(r.format==='aether.external.v1'?'原子電荷':'Mulliken 電荷')+'（e）</div>';
  if(mode==='orbital'){
    const {h,l}=frontier(r);state.mo=Number.isInteger(initialMO)&&r.orbitals[initialMO]?initialMO:Math.max(0,h);
    overlay.innerHTML=`<div class="popover"><div class="select"><select aria-label="分子軌道" id="mo">${r.orbitals.map((o,i)=>opt(i,(o.spin?o.spin==='alpha'?'α ':'β ':'')+(i===h?'HOMO':i===l?'LUMO':'MO '+(i+1))+'  ·  '+num(o.energy*Ha,2)+' eV')).join('')}</select>${ico('ChevronDown')}</div>
    <div class="row"><span id="meshStatus">等値</span><select aria-label="等値" style="width:auto;height:28px;padding:0 7px" id="iso">${[.035,.05,.075,.1,.15,.2].map(n=>opt(n,'± '+n)).join('')}</select></div></div>`;
    $('#mo').value=state.mo;$('#iso').value=state.iso;
    $('#mo').onchange=$('#iso').onchange=sampleGrid;sampleGrid();
  }
  scene.update();refresh();
}
// Session-only MO cache. Reuse the scalar field at a new isovalue and the
// actual mesh (including its WeakMap topology) on repeated selections.
const orbitalSamples=new Map();
function rememberOrbital(key,entry,iso,mesh){
  entry.surfaces.set(iso,mesh);
  orbitalSamples.delete(key);
  orbitalSamples.set(key,entry);
  entry.bytes=key.length*2+entry.grid.field.byteLength;
  for(const m of entry.surfaces.values())entry.bytes+=m.points.byteLength*4+(m.potential?.byteLength||0);
  let bytes=0;
  for(const item of orbitalSamples.values())bytes+=item.bytes;
  while(orbitalSamples.size&&(bytes>32*1024*1024||orbitalSamples.size>8)){
    const first=orbitalSamples.keys().next().value;
    bytes-=orbitalSamples.get(first).bytes;
    orbitalSamples.delete(first);
  }
}
function sampleGrid(){
  stopGrid();state.mo=+$('#mo').value;state.iso=+$('#iso').value;
  studio.grid=null;
  globalThis.Workbench?.sync();
  const {basis,orbitals}=state.result,iso=state.iso;
  const input={kind:"orbital",quality:view.surface?.quality,atoms:state.m.atoms,basis,center:view.center,coefficients:orbitals[state.mo].coefficients};
  const key=JSON.stringify(input),entry=orbitalSamples.get(key),cached=entry?.surfaces.get(iso);
  const present=(item,mesh)=>{
    rememberOrbital(key,item,iso,mesh);
    $('#meshStatus').textContent='等値 (a.u.)';view.mesh=mesh;studio.grid=item.grid;
    scene.revealOrbital();globalThis.Workbench?.sync();
  };
  if(cached?.points.byteLength&&entry.grid.field.byteLength){present(entry,cached);return}
  $('#meshStatus').textContent='描画中…';scene.update(true);
  const w=state.grid=new Worker(workerURL);
  globalThis.TaskDesk?.field(w,'MO '+(state.mo+1),iso,1,'orbital');
  w.onmessage=({data})=>{
    if(state.grid!==w)return;
    stopGrid(data.error?null:{},data.error);
    if(data.error){$('#meshStatus').textContent='等値を変更';notify(data.error);return}
    present(entry?.grid.field.byteLength?entry:{grid:data.grid,surfaces:new Map()},data.mesh);
  };
  w.onerror=()=>{if(state.grid!==w)return;stopGrid(null,'軌道の描画に失敗しました。');notify('軌道の描画に失敗しました。')};
  w.postMessage({grid:entry?.grid.field.byteLength?{kind:'orbital',cube:entry.grid,center:view.center,iso}:{...input,iso}});
}
function selectAtom(i){
  view.selected=i==null?[]:state.measure&&view.selected.length===1&&view.selected[0]!==i?[view.selected[0],i]:[i];
  const selected=view.selected.map(n=>view.atoms[n].el+(n+1)).join(' – ');
  let text='';
  if(state.measure)text=selected?(view.selected.length===1?selected+' ・ 次の原子を選択':selected+'　'+Molecule.distance(...view.selected.map(n=>view.atoms[n])).toFixed(3)+' Å'):'2 つの原子を選択して距離を測定';
  else if(selected){
    const a=view.atoms[i];text=selected+'　'+[a.x,a.y,a.z].map(x=>num(x,3)).join(' , ')+' Å '+btn('edit','編集','','link');
  }
  if(state.measure&&view.atoms.length<=12)text+='<span class="distancePicks">'+view.atoms.map((a,n)=>btn('distancePick',esc(a.el)+(n+1),'','chip','data-atom="'+n+'" aria-pressed="'+view.selected.includes(n)+'"')).join('')+'</span>';
  $('#selection').innerHTML=text?`<div class="surface">${text}${btn('unselect','','X','iconOnly','aria-label="選択を解除"')}</div>`:'';
  scene.update();
  if(state.measure&&i!=null)$('#selection').dispatchEvent(new Event('atomselected'));
}
function changeCharge(x){
  if(state.m.source)delete state.m.source;
  state.m.charge=Math.max(-99,Math.min(99,Math.round(Number(x)||0)));
  invalidate();
}
function measure(on){studio.element=null;studio.multi=false;state.measure=on;$('#stage').classList.toggle('measuring',on);selectAtom();refresh()}
function focusMode(){
  const on=document.body.classList.toggle('focus');

  refresh();scene.update();
}
const actions={
  run:(_,event)=>{$("#inspector").close();calculate(true,!!event?.shiftKey)},minus:()=>changeCharge(state.m.charge-1),plus:()=>changeCharge(state.m.charge+1),
  distancePick:el=>{if(state.measure)selectAtom(+el.dataset.atom)},
  mode:el=>setMode(el.dataset.key),reset:()=>scene.reset(true),resetZoom:()=>scene.zoom(1/view.zoom),
  in:()=>scene.zoom(1.2),out:()=>scene.zoom(1/1.2),pointer:()=>measure(false),measure:()=>measure(!state.measure),unselect:()=>{measure(false);drawTools()},
  labels:()=>{view.labels=!view.labels;refresh();scene.update()},
  spin:()=>{scene.spin(!view.spin);refresh()},png,focus:focusMode
};
document.addEventListener('click',async e=>{
  const el=e.target.closest('button[data-action]');
  if(!el)return;
  try{await actions[el.dataset.action](el,e)}catch(error){notify(error.message)}
});
$('#charge').onchange=e=>changeCharge(e.target.value);
$('#method').onchange=e=>{
  if(e.target.value.startsWith('package:')){
    const key=e.target.value.slice(8);
    e.target.value=state.method;
    PackageUI.openMethod(key).catch(error=>notify(error.message));
    return;
  }
  if(e.target.value==='new'){e.target.value=state.method;actions.methods();return}
  state.method=e.target.value;invalidate();
};
$('#basis').onchange=e=>{state.m.basisSet=e.target.value;invalidate()};
$('#multi').onchange=e=>{const v=e.target.valueAsNumber;state.m.multiplicity=Number.isInteger(v)&&v>0&&v<=64?v:1;if(state.m.multiplicity>1&&!custom()&&state.method!=='rohf')state.method='uhf';invalidate()};
$('#frozen').onchange=e=>{state.m.frozenCore=e.target.value==='freeze';invalidate()};
document.addEventListener('keydown',e=>{
  if(inspector.open&&e.key==='Escape')return;
  if(panel.open||e.repeat||['INPUT','SELECT','TEXTAREA'].includes(e.target.tagName))return;
  if(e.ctrlKey||e.metaKey){
    if(e.key==='Enter'){e.preventDefault();actions.run(null,e)}
    else if(e.key==='s'){e.preventDefault();actions.bundle()}
    else if(e.key==='o'){e.preventDefault();actions.import()}
  }else if(e.key==='Escape'){
    if(document.body.classList.contains('focus'))focusMode();else measure(false);
  }else{
    const act={r:'reset',f:'focus',m:'measure',l:'labels',' ':'spin'}[e.key.toLowerCase()];
    if(act&&!(e.key===' '&&e.target.tagName==='BUTTON')){e.preventDefault();actions[act]()}
  }
});
// File controls take precedence over the workspace's open-molecule shortcut.
{
  let highlighted=null;
  function highlight(target){
    highlighted?.classList.remove('aetherDropTarget');
    highlighted=target;target?.classList.add('aetherDropTarget');
    document.body.classList.toggle('dropping',!target&&!document.querySelector('dialog[open]'));
  }
  function clear(){highlight(null);document.body.classList.remove('dropping')}
  const matches=(field,file)=>!field.accept||field.accept.split(',').some(token=>{
    const t=token.trim().toLowerCase();
    return t.startsWith('.')?file.name.toLowerCase().endsWith(t):t.endsWith('/*')?file.type.startsWith(t.slice(0,-1)):file.type===t;
  });
  function destination(el,files){
    const zone=el.closest('input[type=file],label,[data-file-drop],[data-file-for]');
    if(zone?.dataset.fileFor)return document.getElementById(zone.dataset.fileFor);
    const field=zone?.matches('input[type=file]')?zone:zone?.control||zone?.querySelector('input[type=file]');
    if(field?.type==='file')return field;
    const dlg=el.closest('dialog[open]');
    if(!dlg)return null;
    const candidates=Array.from(dlg.querySelectorAll('input[type=file]')).filter(x=>!x.matches(':disabled')&&files.every(f=>matches(x,f)));
    const visible=candidates.filter(x=>x.getClientRects().length);
    const possible=visible.length?visible:candidates;
    return possible.length===1?possible[0]:null;
  }
  window.addEventListener('dragover',e=>{
    if(e.defaultPrevented||!e.dataTransfer.types.includes('Files'))return;
    e.preventDefault();highlight(e.target.closest('[data-file-for],[data-file-drop]')||destination(e.target,[]));
  });
  window.addEventListener('dragleave',e=>{if(!e.relatedTarget)clear()});
  window.addEventListener('drop',e=>{
    clear();if(e.defaultPrevented)return;
    const files=Array.from(e.dataTransfer.files);if(!files.length)return;
    e.preventDefault();
    const field=destination(e.target,files);
    if(field&&!field.matches(':disabled')&&(field.multiple||files.length===1)&&files.every(f=>matches(field,f))){
      field.files=e.dataTransfer.files;
      field.dispatchEvent(new Event('input',{bubbles:true}));
      field.dispatchEvent(new Event('change',{bubbles:true}));
    }else if(field||document.querySelector('dialog[open]')){
      notify(globalThis.interfaceLanguage==='ja'?'対応するファイルを選択欄にドロップしてください。':'Drop a supported file on its file selector.');
    }else readFile(files[0]);
  });
}
$('#file').onchange=e=>{const f=e.target.files[0];if(f)readFile(f);e.target.value=''};
