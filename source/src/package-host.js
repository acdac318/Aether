// Package 2.0 host. Only named, data-only operations can be invoked by a manifest.
;(()=>{
'use strict';
const R=AetherRegistry,P=AetherProfile,baseKey='aether.lab.2',safeStart=new URLSearchParams(location.search).get('safe')==='1';
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:globalThis.localLabel(en);
function explain(message){
  const names={'Circuit id conflict':'回路の ID が重複しています','Unsupported local method or basis':'内蔵エンジンが対応していない手法または基底です','Package ID changed':'パッケージ ID が変わりました','Enter a GitHub URL':'GitHub の URL を入力してください','File exceeds 64 MiB':'ファイルが 64 MiB を超えています','Package checksum mismatch':'パッケージのハッシュが一致しません','Invalid SCF control rule.':'SCF の制御規則が正しくありません。','Safe mode':'セーフモード','Disabled':'無効','Dependency cycle':'依存関係が循環しています','Inactive dependency':'必要な拡張機能が無効です','Requires':'必要な項目','Conflict':'競合','Pinned':'固定','Quarantined':'隔離中'};
  if(Object.hasOwn(names,message))return t(message,names[message]);
  const m=/^(Dependency cycle|Inactive dependency|Requires|Conflict|Pinned|Quarantined):? (.+)$/.exec(message);
  if(m)return t(m[1],names[m[1]])+' · '+m[2];
  return globalThis.localLabel(message);
}
const inputError=message=>t('Check the input file','入力ファイルを確認してください')+' · '+explain(message);
const fail=message=>{throw Error(explain(message))};
const requireIdle=()=>{if(state.busy)fail(t('Wait for this calculation to finish.','計算の終了を待ってください。'))};
const json=x=>JSON.stringify(x,null,2), stamp=r=>r.id+'@'+r.version;
const info=(msg)=>'<p class="labHelp">'+esc(msg)+'</p>';
const button=(act,label,attrs='',active=false)=>btn(act,esc(label),'',active?'btn primary':'btn',attrs);
const idattr=id=>'data-id="'+esc(id)+'"';
const row=html=>'<div class="labRow">'+html+'</div>';
const tag=(name,kind='')=>'<span class="labTag '+kind+'">'+esc(name)+'</span>';
const fileOut=(name,data)=>download(name,json(data),'application/json');
const format=P.pkg,apiVersion='^2.0.0';
const base={format,apiVersion,id:'aether.standard',name:'Aether',version:'2.0.0',permissions:[],contributes:{
  commands:[{id:'lab.manager',title:'Package 2.0',action:'packageHub'},{id:'lab.environments',title:'Research environments',action:'profiles'},
    {id:'lab.records',title:'Research records',action:'projectLinks'},{id:'lab.convert',title:'Energy converter',action:'convertEnergy'}],
  menus:[{location:'tools',title:'Package 2.0',command:'lab.manager'},{location:'tools',title:'Research environments',command:'lab.environments'},
    {location:'research',title:'Research records',command:'lab.records'},{location:'analysis',title:'Energy converter',command:'lab.convert'}],
  scfSolvers:[{id:'aether.default',title:'Standard · DIIS',options:{}},{id:'aether.damped',title:'Damped SCF',options:{damping:.35,dampingSteps:8,levelShift:.2,diisStart:4,maxIterations:200}}],
  templates:[{id:'aether.rhf',title:'RHF · STO-3G',method:'rhf',basis:'sto-3g'},{id:'aether.mp2',title:'MP2 · 6-31G',method:'mp2',basis:'6-31g'}]
}};
const samples=[
  {format,apiVersion,id:'lab.isotopes',version:'1.0.0',name:'H → D',permissions:['molecule.read','molecule.write'],
   contributes:{commands:[{id:'lab.deuterate',title:'H → D',action:'replaceHydrogen'}],
    menus:[{location:'atom.context',title:'H → D',command:'lab.deuterate'},{location:'structure',title:'H → D',command:'lab.deuterate'}],
    shortcuts:[{key:'Ctrl+Alt+D',command:'lab.deuterate'}]}},
  {format,apiVersion,id:'lab.relax',version:'1.0.0',name:'SCF · DIIS',permissions:['compute.local'],
   contributes:{settings:[{id:'relax.mix',title:'Damping',type:'number',default:.3,min:0,max:.95}],
    scfSolvers:[{id:'relax.diis',title:'DIIS · 8',options:{diis:true,diisHistory:8,dampingSteps:6,damping:{setting:'relax.mix'},iterationRules:[{when:'oscillating',threshold:1.05,clear:true,damping:.25,diis:false}]}}]}},
  {format,apiVersion,id:'lab.ink',version:'1.0.0',name:'Ink · Screen',permissions:['ui.theme'],
    contributes:{themes:[{id:'lab.ink.paper',title:'Ink',accent:'#195464',background:'#f1f5f4',palette:'classic',opacity:.87}]}},
  {format,apiVersion,id:'lab.notes',version:'1.0.0',name:'Field notes',permissions:[],
    contributes:{commands:[{id:'lab.guide',title:'Field notes',action:'panel',params:{id:'lab.notes.guide'}}],
      menus:[{location:'workflows',title:'Field notes',command:'lab.guide'}],toolbars:[{title:'Notes',command:'lab.guide'}],
      panels:[{id:'lab.notes.guide',title:'Field notes',text:'Record the structure, units, method and basis. Check convergence before comparing energies.'}]}}
];
const reg=R.create({safeMode:safeStart});
reg.install(base,{builtin:true});
let saved={},broken=[],recent=new Set(),loaded=false;
const storage=linkSession?sessionStorage:localStorage;
function saveLab(){
  if(!loaded)fail(t('Loading extensions…','拡張機能の確認中です。'));
  const data={...saved,items:reg.exportState(),safeMode:safeStart?!!saved.safeMode:reg.safeMode,pins:reg.pins};
  storage.setItem(baseKey,JSON.stringify(data));
  saved=data;
  renderExtras();
}
function values(r){return R.settings(r.manifest,saved.values[stamp(r)]||{})}
function need(r,...permissions){
  if(!r?.active)fail(t('This package is disabled.','無効なパッケージです。'));
  if(r.builtin)return true;
  if(permissions.every(p=>reg.can(r.id,p)))return true;
  details(r.id);
  notify(t('Review the permissions below, then try again.','下の権限を確認してからもう一度操作してください。'));
  return false;
}
const actionsById=new Set();
const commandId=c=>'lab.'+c.packageId+'@'+c.id;
const pointOwner=e=>reg.get(e.packageId,e.packageVersion);
const label=c=>c.packageId===base.id?({'lab.environments':t('Research environments','研究環境'),'lab.records':t('Research records','研究記録と図の関連'),'lab.convert':t('Energy converter','エネルギー単位換算')})[c.id]||c.title:c.title||c.id;
const findCmd=item=>reg.entries('commands').find(c=>c.id===item.command&&c.packageId===item.packageId);
function menus(entries){
  const seen=new Set(),mapping={structure:'edit',calculate:'calc','calculate.scf':'calc',results:'analysis',workflows:'research',extensions:'tools',settings:'tools'};
  const add=(c,loc,title)=>{
    const section=Object.hasOwn(mapping,loc)?mapping[loc]:loc;
    if(!c||!Object.hasOwn(entries,section))return;
    const shortcut=reg.entries('shortcuts').find(e=>e.packageId===c.packageId&&e.command===c.id);
    const name=title&&c.packageId!==base.id?title:label(c);
    const where=section==='calc'&&loc==='calculate.scf'?'SCF · ':'';
    entries[section].push([commandId(c),where+name+(recent.has(c.packageId)?'  NEW':''),shortcut?.key]);
    seen.add(commandId(c));
  };
  for(const e of reg.entries('menus'))add(findCmd(e),e.location,e.title);
  for(const c of reg.entries('commands'))if(!seen.has(commandId(c)))add(c,'tools');
  for(const e of reg.entries('scfSolvers'))if(e.packageId!==base.id)
    entries.calc.push(['labSCF.'+e.id,'SCF · '+(e.title||e.id)]);
  return entries;
}
async function invoke(c,atom){
  const r=pointOwner(c);
  if(!r?.active||!r.selected)return;
  recent.delete(r.id);
  if(r.builtin)return actions[c.action]();
  switch(c.action){
    case 'replaceHydrogen':
      requireIdle();
      if(!need(r,'molecule.read','molecule.write'))return;
      const ids=Number.isInteger(atom)&&!view.selected?.includes(atom)?[atom]:undefined;
      notify('H → D · '+AetherIsotopeLab.deuterateSelected(ids));return;
    case 'settings':return details(r.id);
    case 'panel':{
      const e=r.manifest.contributes.panels?.find(x=>x.id===c.params?.id);
      if(e)return textPanel(r,e);
      break;
    }
    case 'template':case 'scf':case 'theme':case 'circuit':{
      const point={template:'templates',scf:'scfSolvers',theme:'themes',circuit:'circuits'}[c.action];
      const e=reg.entries(point).find(x=>x.packageId===r.id&&x.id===c.params?.id);
      if(e)return use(point,e);
      break;
    }
    case 'isotopes':if(need(r,'molecule.read'))return actions.isotopeStudy();return;
    case 'results':if(need(r,'results.read'))return actions.reportView();return;
    case 'energy':if(need(r,'results.read'))return actions.convertEnergy();return;
  }
  details(r.id);
  notify(t('Declaration only. No external code was executed.','宣言の確認のみです。外部コードは実行していません。'));
}
function textPanel(r,e){
  show(e.title||e.id,'',tag(stamp(r))+'<p translate="no" class="labText">'+esc(e.text)+'</p>'+button('labDetails',t('Settings','設定'),idattr(r.id)));
}
const live=new Map();
function renderExtras(){
  for(const key of actionsById)delete actions[key];
  actionsById.clear();
  const add=(name,fn)=>{if(!Object.hasOwn(actions,name)){actions[name]=fn;actionsById.add(name)}};
  for(const c of reg.entries('commands'))add(commandId(c),()=>invoke(c));
  for(const e of reg.entries('scfSolvers'))add('labSCF.'+e.id,()=>use('scfSolvers',e));
  for(const [k,e] of live){
    if(!reg.can(e.owner,'compute.local')||
        !reg.entries('circuits').some(c=>c.packageId===e.owner&&c.packageVersion===e.version&&c.circuit.id===e.id)){
      if(NitrogenCircuit.list().some(c=>JSON.stringify(c)===e.text))NitrogenCircuit.unregister(e.id);
      live.delete(k);
    }
  }
  for(const el of $$('[data-lab-extra]'))el.remove();
  for(const [point,anchor] of [['toolbars','#workbar .grow'],['statusBars','footer .spacer']]){
    const el=$(anchor);if(!el)continue;
    for(const item of reg.entries(point)){
      const c=findCmd(item);if(!c)continue;
      el.insertAdjacentHTML('beforebegin','<div data-lab-extra>'+button(commandId(c),item.title||c.title)+'</div>');
    }
  }
}
const contexts=()=>[...reg.entries('menus'),...reg.entries('contextMenus')].filter(e=>['atom.context','space.context','atom','space'].includes(e.location));
function context(ev,index){
  if(ev.target!==$('#scene')||panel.open)return;
  const kind=Number.isInteger(index)?'atom':'space';
  const items=contexts().filter(x=>x.location.split('.')[0]===kind);
  if(!items.length)return;
  const m=document.createElement('div');
  m.className='labContext';m.setAttribute('role','menu');
  for(const e of items){
    const c=findCmd(e);if(!c)continue;
    const b=document.createElement('button');b.textContent=(e.title||c.title)+' · '+c.packageId;
    b.onclick=()=>{dismiss();invoke(c,index).catch(e=>notify(e.message))};
    m.append(b);
  }
  const dismiss=()=>{m.remove();document.removeEventListener('pointerdown',outside,true);document.removeEventListener('keydown',outside,true)};
  function outside(e){if(e.key==='Escape'||e.type==='pointerdown'&&!m.contains(e.target))dismiss()}
  document.body.append(m);
  m.style.left=Math.max(0,Math.min(ev.clientX,innerWidth-m.offsetWidth))+'px';
  m.style.top=Math.max(0,Math.min(ev.clientY,innerHeight-m.offsetHeight))+'px';
  document.addEventListener('pointerdown',outside,true);document.addEventListener('keydown',outside,true);m.firstElementChild?.focus();
}
window.addEventListener('keydown',event=>{
  if(event.repeat||panel.open||document.querySelector('dialog[open]')||!(event.ctrlKey||event.metaKey)||!event.altKey||
    event.target.closest?.('input,textarea,select,[contenteditable]'))return;
  const key='ctrl+alt+'+(event.shiftKey?'shift+':'')+event.key.toLowerCase();
  const s=reg.entries('shortcuts').find(x=>x.key.replace(/\s/g,'').toLowerCase()===key);
  if(s){event.preventDefault();event.stopImmediatePropagation();invoke(findCmd(s)).catch(e=>notify(e.message))}
},true);
function scfValue(e){
  const r=pointOwner(e),prefs=values(r);
  if(!e.options)fail(t('External solver entry. A compatible compute host is required.','外部ソルバーの実行には対応するホストが必要です。'));
  const overrides=Object.fromEntries(Object.entries(e.options).map(([k,v])=>[k,k==='iterationRules'?JSON.stringify(v):v&&typeof v==='object'?prefs[v.setting]:v]));
  return SCFTuning.checked(overrides);
}
function use(point,e){
  const r=pointOwner(e);
  recent.delete(r.id);
  if(!r?.active||!r.selected)fail(t('This package is disabled.','無効なパッケージです。'));
  if(point==='panels')return textPanel(r,e);
  if(point==='themes'){
    if(!need(r,'ui.theme'))return;
    store.accent=e.accent;
    if(e.background){store.background='custom';store.color=e.background}
    if(e.opacity!=null)view.surface.opacity=e.opacity;
    if(['classic','film','diverging','spectrum'].includes(e.palette))view.surface.palette=e.palette;
    store.surfaces={...view.surface};save();scene.update();close();return;
  }
  if(point==='circuits'){
    if(!need(r,'compute.local'))return;
    const def=NitrogenCircuit.validate(e.circuit);
    if(NitrogenCircuit.list().some(x=>x.id===def.id&&json(x)!==json(def)))fail('Circuit id conflict');
    if(!NitrogenCircuit.list().some(x=>x.id===def.id)){
      NitrogenCircuit.register(e.circuit);live.set(stamp(r)+'@'+def.id,{owner:r.id,version:r.version,id:def.id,text:JSON.stringify(def)});
    }
    notify(t('Circuit registered','回路を登録しました')+' · '+def.id);return;
  }
  if(point==='languages'){
    if(!need(r,'ui.theme'))return;
    return applyLabLanguage(e.locale||e.id,e.labels);
  }
  requireIdle();
  if(!need(r,'compute.local'))return;
  if(point==='scfSolvers'){
    scfValue(e);actions.tuning();
    const choice=$('#labSolver');choice.value=e.id;choice.dispatchEvent(new Event('change'));return;
  }
  if(point==='templates'){
    if(!P.validMethod(e.method)||!P.validBasis(e.basis))fail('Unsupported local method or basis');
    const tuning=SCFTuning.checked(e.tuning||{});
    show(e.title||e.id,'',tag(stamp(r))+'<p>'+esc(e.method+' / '+e.basis)+'</p><pre>'+esc(json(tuning))+'</pre>'+button('labApplyTemplate',t('Apply settings','設定を適用'),'',true));
    actions.labApplyTemplate=()=>{
      requireIdle();if(!need(reg.get(r.id,r.version),'compute.local'))return;
      state.method=e.method;state.m.basisSet=e.basis;state.m.tuning=tuning;recordSCF(e,tuning);invalidate();close();
    };return;
  }
}
function recordSCF(e,o){
  const r=e&&pointOwner(e);
  if(!r||!r.active){delete state.m.packageSCF;return}
  state.m.packageSCF={id:r.id,version:r.version,sha256:r.hash,choice:e.id,settings:structuredClone(o)};
}
function bindSCF(set,get){
  const list=reg.entries('scfSolvers');
  const node=$('#labSolver');
  if(!node)return;
  node.innerHTML=opt('',t('Manual settings','手動設定'))+list.map(e=>opt(e.id,(e.title||e.id)+' · '+e.packageId)).join('');
  node.value=state.m.packageSCF?.choice||'';
  node.onchange=()=>{
    const e=list.find(x=>x.id===node.value);if(!e)return;
    try{
      if(!need(pointOwner(e),'compute.local'))return;
      set(scfValue(e));node.dataset.applied=e.id;
    }catch(error){node.value='';notify(error.message)}
  };
  return ()=>{
    const e=list.find(x=>x.id===node.value);
    if(!e)return recordSCF(null);
    const r=pointOwner(e);
    if(!r?.active||!r.selected||!r.builtin&&!reg.can(r.id,'compute.local'))return recordSCF(null);
    const o=get();
    recordSCF(json(scfValue(e))===json(o)?e:null,o);
  };
}

const supportedPermissions=['molecule.read','molecule.write','results.read','compute.local','ui.theme'];
function layout(title,body){
  show(title,'','<div class="labRoot">'+row([['packageHub','Package 2.0'],['profiles',t('Environments','研究環境')],['projectLinks',t('Records','研究記録')],['pluginCreator','Creator']].map(([a,n])=>button(a,n)).join(''))+body+'</div>',true);
}
const status=r=>r.quarantined?tag(t('Quarantined','隔離中'),'warn'):!r.enabled?tag(t('Disabled','無効')):r.active?tag(t('Active','有効'),'ok'):tag(t('Check requirements','要確認'),'warn');
const help=t=>'<div class="labWarn">'+esc(t)+'</div>';
const listChanges=m=>Object.entries(m.contributes).map(([k,es])=>es.length?'<div class="labContribution"><b>'+esc(k)+'</b><span>'+es.map(e=>esc([e.location,e.title||e.id||e.command,e.key,e.entry||e.handler].filter(Boolean).join(' · '))).join('<br>')+'</span></div>':'').join('');
const inspectJson=x=>'<details><summary>'+t('Review JSON','JSON を確認')+'</summary><pre translate="no">'+esc(json(x))+'</pre></details>';
function hub(){
  let list=reg.list().filter(x=>x.selected);
  layout(t('Extensions','拡張機能'),'<h3>'+t('Installed','インストール済み')+' · '+list.length+'</h3>'+
    (reg.safeMode?help(t('Safe mode · Only standard features are active.','セーフモード · 標準機能のみ有効です。')):'')+
    broken.map(m=>help(m)).join('')+
    list.map(r=>'<div class="labCard">'+row('<strong translate="no">'+esc(r.name)+'</strong>'+tag(r.version)+status(r)+(r.builtin?tag('Aether'):tag('Community'))+(reg.pins[r.id]?tag(t('Pinned','固定')):'')+
      button('labDetails',t('Details','詳細'),idattr(r.id))+(r.builtin?'':button('labToggle',r.enabled?t('Disable','無効化'):t('Enable','有効化'),idattr(r.id))))+
      (r.issues.length?help(r.issues.map(explain).join(' · ')):'')+'</div>').join('')+
    row(button('labFiles',t('Open file','ファイルを開く'))+button('labFolder',t('Scan folder','フォルダーを確認'))+
      button('packages',t('Legacy packages','従来のパッケージ'))+button('labSafe',reg.safeMode?t('Exit safe mode','通常起動に戻す'):t('Safe mode','セーフモード')))+
    '<div class="labURL"><input type="url" id="labGithub" aria-label="GitHub" placeholder="https://github.com/owner/repo">'+button('labFetch',t('Review GitHub package','GitHub から確認'))+'</div>'+
    (Object.keys(saved.sources).length?button('labUpdates',t('Check GitHub for updates','GitHub で更新を確認')):'')+
    info(t('Drop a .aetherpkg, .aetherprofile or .aetherbundle here. Reviewing a manifest never runs external code.','ここへ .aetherpkg、.aetherprofile、.aetherbundle をドロップできます。確認中に外部コードは実行されません。'))+
    '<h3>'+t('Local examples','ローカルのサンプル')+'</h3><div class="labGrid">'+samples.map((m,i)=>'<article class="labCard"><strong>'+esc(m.name)+'</strong>'+info(Object.keys(m.contributes).join(' · '))+row(button('labSample',t('Review','内容を確認'),idattr(i))+button('labEditSample',t('Edit','編集'),idattr(i)))+'</article>').join('')+'</div>');
}
function controls(r){
  const data=values(r);
  return (r.manifest.contributes.settings||[]).map((d,i)=>{
    const v=data[d.id],name='labSetting'+i;
    const inner=d.type==='boolean'?'<input type="checkbox" id="'+name+'" '+(v?'checked':'')+'>':
      ['choice','select'].includes(d.type)?'<select id="'+name+'">'+d.options.map(x=>'<option '+(x===v?'selected':'')+'>'+esc(x)+'</option>').join('')+'</select>':
      '<input id="'+name+'" type="'+(d.type==='color'?'color':d.type==='string'?'text':'number')+'" step="'+(d.type==='integer'?1:'any')+'" value="'+esc(v)+'">';
    return '<label>'+esc(d.title||d.id)+inner+'</label>';
  }).join('');
}
// Comparison inputs stay fixed if the editor moves to another molecule.
function checkRun(input,context){
  return new Promise((resolve,reject)=>{
    const start=performance.now(),w=new Worker(workerURL);
    context.cancel=()=>finish(null,new DOMException('Cancelled','AbortError'));
    function finish(result,err){
      context.cancel=null;w.terminate();
      if(err)reject(err);else resolve({...result,ms:performance.now()-start});
    }
    w.onerror=()=>finish(null,Error('Worker failed'));
    w.onmessage=({data})=>{
      if(data.progress)return context.report('SCF · '+context.label,undefined,undefined,data.progress);
      if(data.error||!data.result?.converged||!Number.isFinite(data.result.energy))return finish(null,Error(data.error||'SCF'));
      finish(data.result);
    };
    try{w.postMessage(input)}catch(error){finish(null,error)}
  });
}
async function reproduce(data,el){
  requireIdle();
  const {method,basis:basisSet,frozenCore,tuning}=data.profile.calculation;
  const {atoms,charge,multiplicity}=data.molecule;
  const context={label:'1 / 1'};
  await TaskDesk.submit({title:t('Reproduce energy','エネルギーの再現'),level:method+' / '+basisSet,
    compute:report=>checkRun({atoms,charge,multiplicity,method,basisSet,frozenCore,tuning},Object.assign(context,{report})),
    stop:()=>context.cancel?.(),present:result=>{
    previewProfile(data);
    const box=$('#labCheck');
    const delta=Math.abs(result.energy-data.referenceHa),ok=delta<=tuning.energyTolerance;
    box.dataset.status=ok?'match':'mismatch';
    box.innerHTML=tag(ok?t('Within tolerance','許容差内'):t('Outside tolerance','許容差外'),ok?'ok':'warn')+
      info(result.energy+' Ha · |ΔE| '+delta.toExponential(4)+' / '+tuning.energyTolerance+' Ha · '+result.iterations+' it · '+result.ms.toFixed(1)+' ms')+
      button('labEvidence','JSON');
    const evidence={format:'aether.reproduction.v1',utc:new Date().toISOString(),input:data,
      engine:'Aether / browser',energyHa:result.energy,deltaHa:delta,toleranceHa:tuning.energyTolerance,
      withinTolerance:ok,spinSquared:result.spinSquared,iterations:result.iterations,ms:result.ms,
      densityResidual:result.diagnostics.densityResidual,energyResidual:result.diagnostics.energyResidual};
    actions.labEvidence=()=>fileOut('reproduction.json',evidence);
  }});
}
// Two independent workers, the same frozen input and precision controls. Neither
// preview participates in the history, automatic restart or the result cache.
async function compareSCF(e,trigger){
  requireIdle();
  const r=pointOwner(e);
  if(!need(r,'compute.local'))return;
  if(!P.validMethod(state.method)||custom())fail(t('Choose a built-in local method before saving a portable profile.','内蔵の計算手法を選んでください。'));
  const {atoms,charge,multiplicity=1,basisSet='sto-3g',frozenCore}=state.m;
  const input=structuredClone({atoms,charge,multiplicity,basisSet,frozenCore:!!frozenCore,method:state.method});
  const trial=scfValue(e);
  const {maxIterations,energyTolerance,densityTolerance,screening,symmetry}=trial;
  const standard=SCFTuning.checked({maxIterations,energyTolerance,densityTolerance,screening,symmetry});
  const context={label:'1 / 2'};
  // Solve both more tightly than the acceptance window. Two individually
  // converged densities can differ by more than one iteration's residual.
  const checkE=Math.max(SCFTuning.ranges.energyTolerance[0],energyTolerance/10);
  const checkP=Math.max(SCFTuning.ranges.densityTolerance[0],densityTolerance/10);
  const run=tuning=>checkRun({...input,tuning:{...tuning,energyTolerance:checkE,densityTolerance:checkP}},context);
  const summary=x=>x.energy.toPrecision(14)+' Ha · '+x.iterations+' it · '+x.ms.toFixed(1)+' ms';
  await TaskDesk.submit({title:t('SCF comparison','SCF の比較'),level:e.id,stop:()=>context.cancel?.(),compute:async report=>{
    context.report=report;
    const reference=await run(standard);
    context.label='2 / 2';
    const candidate=await run(trial);
    const delta=Math.abs(reference.energy-candidate.energy);
    const a=reference.restart,b=candidate.restart;
    let max=a.key===b.key&&a.matrices.length===b.matrices.length?0:Infinity;
    for(let k=0;k<a.matrices.length;k++){
      const m=a.matrices[k],n=b.matrices[k];
      if(m.length!==n?.length){max=Infinity;break}
      for(let i=0;i<m.length;i++)max=Math.max(max,Math.abs(m[i]-n[i]));
    }
    const spin=Math.abs(reference.spinSquared-candidate.spinSquared);
    const ok=delta<=energyTolerance&&max<=densityTolerance&&spin<=densityTolerance;
    const diff='|ΔE| '+delta.toExponential(3)+' / '+energyTolerance+' Ha · max |ΔP| '+max.toExponential(3)+' / '+densityTolerance+' · |Δ⟨S²⟩| '+spin.toExponential(3);
    if(!ok&&reg.get(r.id)?.hash===r.hash){
      reg.quarantine(r.id,diff);
      saveLab();
    }
    return {ok,diff,reference,candidate,converged:ok};
  },present:({ok,diff,reference,candidate})=>{
    details(r.id);
    const target=$('#labComparison');
    if(!target)throw Error(diff);
    target.dataset.status=ok?'match':'mismatch';
    target.innerHTML=row(tag(ok?t('Within tolerance','許容差内'):t('Quarantined','隔離中'),ok?'ok':'warn'))+
      info(input.method.toUpperCase()+' / '+basisSet+' · N = '+atoms.length+' · SCF εE = '+checkE.toExponential(3)+' Ha · εP = '+checkP.toExponential(3))+
      info('Standard · '+summary(reference))+info(e.id+' · '+summary(candidate))+info(diff);
  }});
}
function details(id){
  const r=reg.get(id);if(!r)return hub();
  const m=r.manifest,all=reg.list().filter(x=>x.id===id);
  const tabs=['scfSolvers','themes','templates','languages','circuits','panels'];
  const links=tabs.flatMap(k=>reg.entries(k).filter(e=>e.packageId===id).map(e=>[k,e]));
  const hasPrefs=!!m.contributes.settings?.length;
  const grants=m.permissions.map((p,i)=>'<label class="labCheck"><input type="checkbox" id="labGrant'+i+'" '+(r.grants.includes(p)?'checked ':'')+(!supportedPermissions.includes(p)||!r.active?'disabled':'')+'>'+esc(p)+(!supportedPermissions.includes(p)?' · '+t('Not available in this host','この環境では許可できません'):'')+'</label>').join('');
  layout(m.name,row(tag(stamp(r))+status(r))+(r.issues.length?help(r.issues.map(explain).join(' · ')):'')+(r.quarantined?help(r.quarantined)+button('labRetry',t('Recheck','再確認'),idattr(id)):'')+
    (m.description?info(m.description):'')+info([m.license,m.doi,m.citation,m.requirements?.join(' · '),m.platforms?.join(' · '),r.hash?'SHA-256 '+r.hash:''].filter(Boolean).join(' · '))+
    (r.builtin?'':row('<select id="labVersion" aria-label="Version">'+all.map(x=>opt(x.version,x.version)).join('')+'</select>'+button('labSelect',t('Use this version','この版を使う'),idattr(id))+button('labPin',reg.pins[id]?t('Unpin','固定を解除'):t('Pin version','版を固定'),idattr(id))+button('labSaveFile',t('Export','書き出す'),idattr(id))+button('labRemove',t('Remove this version','この版を削除'),idattr(id))))+
    (grants?'<h3>'+t('Permissions for this session','このセッションだけ許可')+'</h3>'+grants+info(t('No code, payment or network permissions are inherited.','外部実行・課金・通信の許可は引き継がれません。')):'')+
    (hasPrefs?'<div class="labGrid">'+controls(r)+'</div>':'')+
    (hasPrefs||grants?button('labGrant',t('Save settings & permissions','設定と権限を保存'),idattr(id),true):'')+
    (links.length?row(links.map(([k,e],i)=>button('labUse',e.title||e.id,idattr(i))+
      (k==='scfSolvers'&&e.options&&!r.builtin?button('labCompare',t('Compare with standard','標準と比較')+' · '+e.id,idattr(i)):'')).join('')):'')+
    (m.contributes.scfSolvers&&!r.builtin?info(t('Two local runs. A mismatch isolates this version. Project results stay unchanged.','内蔵の計算を2回実行します。許容差を超えた版は隔離し、プロジェクトの結果はそのまま残します。')):'')+
    '<div id="labComparison" role="status"></div>'+
    '<h3>'+t('Contributions','追加機能')+'</h3>'+listChanges(m)+inspectJson(m));
  if($('#labVersion'))$('#labVersion').value=r.version;
  actions.labUse=el=>use(...links[Number(el.dataset.id)]);
  actions.labCompare=el=>compareSCF(links[Number(el.dataset.id)][1],el).catch(error=>notify(error.message));
}
function persistChanges(fn,again=hub){
  const before=reg.exportState(),pins=reg.pins,safe=reg.safeMode,prev=structuredClone(saved);
  try{fn();saveLab()}catch(error){saved=prev;reg.setPins(pins);reg.setSafeMode(safe);reg.restore(before);renderExtras();throw error}
  again();
}
Object.assign(actions,{
  packageHub:hub,
  labDetails:el=>details(el.dataset.id),
  labToggle:el=>persistChanges(()=>reg.enable(el.dataset.id,!reg.get(el.dataset.id).enabled)),
  labSaveFile:el=>{const r=reg.get(el.dataset.id);fileOut(stamp(r)+'.aetherpkg',P.safeManifest(r.manifest))},
  labSelect:el=>persistChanges(()=>reg.select(el.dataset.id,$('#labVersion').value),()=>details(el.dataset.id)),
  labRetry:el=>persistChanges(()=>reg.retry(el.dataset.id),()=>details(el.dataset.id)),
  labRemove:el=>{
    const r=reg.get(el.dataset.id);
    if(!confirm(t('Remove ','削除しますか？ ')+stamp(r)))return;
    persistChanges(()=>{
      if(reg.pins[r.id])fail(t('Unpin this package first.','版の固定を解除してください。'));
      reg.remove(r.id,r.version);delete saved.values[stamp(r)];delete saved.sources[stamp(r)];
    });
  },
  labPin:el=>persistChanges(()=>{
    const pins=reg.pins,id=el.dataset.id;
    if(pins[id])delete pins[id];else pins[id]=reg.get(id).version;
    reg.setPins(pins);
  },()=>details(el.dataset.id)),
  labGrant:el=>{
    const r=reg.get(el.dataset.id);
    const data=Object.fromEntries((r.manifest.contributes.settings||[]).map((d,i)=>{
      const n=$('#labSetting'+i);
      return [d.id,d.type==='boolean'?n.checked:n.type==='number'?n.valueAsNumber:n.value];
    }));
    const checked=R.settings(r.manifest,data);
    persistChanges(()=>{
      reg.grant(r.id,r.manifest.permissions.filter((p,i)=>supportedPermissions.includes(p)&&$('#labGrant'+i).checked));
      saved.values[stamp(r)]=checked;
    },()=>details(r.id));
    notify(t('Settings saved','設定を保存しました'));
  },
  labSafe:()=>{
    if(safeStart)fail(t('Remove ?safe=1 and reload to exit safe mode.','?safe=1 を外して再読込してください。'));
    persistChanges(()=>reg.setSafeMode(!reg.safeMode));
  },
  labSample:el=>open(samples[el.dataset.id]),
  labEditSample:el=>creator(samples[el.dataset.id]),
  labFiles:()=>pickFiles(false),labFolder:()=>pickFiles(true),
  labFetch:async()=>{
    const url=$('#labGithub').value.trim();
    if(!/^https:\/\//i.test(url))fail('Enter a GitHub URL');
    const raw=await Extensions.read(url);
    if(JSON.parse(raw.text)?.format!==format)return PackageUI.open(raw);
    return open(JSON.parse(raw.text),url);
  },
  labUpdates:async()=>{
    const urls=reg.list().filter(x=>x.selected&&!x.builtin).map(r=>saved.sources[stamp(r)]).filter(Boolean);
    const pending=[],errs=[];
    for(const url of new Set(urls)){
      try{
        const m=R.validate(JSON.parse((await Extensions.read(url)).text));
        if(saved.sources[stamp(reg.get(m.id)||{})]!==url)fail('Package ID changed');
        if(reg.get(m.id,m.version)?.hash!==await R.hash(m))pending.push([m,url]);
      }catch(error){errs.push(url+' · '+error.message)}
    }
    if(!pending.length&&!errs.length)return notify(t('No changes found.','変更はありません。'));
    await review(pending,errs);
  }
});
function pickFiles(folder){
  const el=document.createElement('input');el.type='file';el.multiple=true;
  if(folder)el.webkitdirectory=true;else el.accept='.aetherpkg,.aetherprofile,.aetherbundle,.json';
  el.onchange=()=>readFiles([...el.files],folder).catch(e=>notify(e.message));el.click();
}
async function readFiles(files,folder){
  const inputs=folder?files.filter(f=>/^(?:aether\.json|.+\.aetherpkg)$/i.test(f.name)):files;
  if(!inputs.length)fail(t('No package manifests found.','パッケージがありません。'));
  const pairs=[],errors=[];
  for(const f of inputs){
    try{
      if(f.size>64*1024*1024)fail('File exceeds 64 MiB');
      const data=JSON.parse(await f.text());
      if(inputs.length===1&&data?.format!==format){
        if(data?.format==='aether.package.v1')return PackageUI.open(await Extensions.read(new Uint8Array(await f.arrayBuffer()),{filename:f.name}));
        return await open(data);
      }
      pairs.push([R.validate(data),'local']);
    }catch(e){errors.push(f.name+' · '+inputError(e.message))}
  }
  return review(pairs,errors);
}
window.addEventListener('drop',event=>{
  if(event.target.closest?.('#choiceImport'))return;
  const files=[...event.dataTransfer.files];
  if(!files.some(f=>/\.(aetherpkg|aetherprofile|aetherbundle)$/i.test(f.name)))return;
  event.preventDefault();event.stopImmediatePropagation();document.body.classList.remove('dropping');
  readFiles(files,false).catch(e=>notify(e.message));
},true);
function mirror(){
  const trial=R.create({safeMode:reg.safeMode,pins:reg.pins});
  trial.install(base,{builtin:true});trial.restore(reg.exportState());return trial;
}
async function review(pairs,errors=[]){
  const items=[],trial=mirror();
  for(const [obj,source] of pairs){
    try{
      const m=R.validate(obj),hash=await R.hash(m);
      trial.install(m,{hash});items.push({m,source,hash});
    }catch(e){errors.push((obj?.id||'?')+' · '+e.message)}
  }
  layout(t('Review packages','追加する内容の確認'),errors.map(x=>help(x)).join('')+
    items.map(({m,source,hash})=>{
      const proposed=trial.get(m.id,m.version);
      return '<article class="labCard">'+row('<strong>'+esc(m.name)+'</strong>'+tag(stamp(m))+status(proposed))+
        info([source,m.license||t('License not specified','ライセンス不明'),m.platforms?.join(' · '),m.requirements?.join(' · ')].filter(Boolean).join(' · '))+
        (proposed.issues.length?help(proposed.issues.map(explain).join(' · ')):'')+listChanges(m)+
        info(t('Requested permissions','要求する権限')+' · '+(m.permissions.join(', ')||'—'))+
        info('SHA-256 '+hash)+inspectJson(m)+'</article>';
    }).join('')+
    info(t('Only declarations are registered. Check the publisher and hash. Permissions are reviewed separately.','宣言のみ登録します。配布元とハッシュを確認してください。各権限は登録後に個別に選びます。'))+
    (items.length?button('labInstall',t('Install reviewed packages','確認した内容を登録'),'',true):''));
  actions.labInstall=()=>persistChanges(()=>{
    for(const {m,hash,source} of items){
      reg.install(m,{hash});
      if(source!=='local')saved.sources[stamp(m)]=source;
      recent.add(m.id);
    }
  },()=>items.length===1?details(items[0].m.id):hub());
}
function creator(m=samples[0]){
  layout('Plugin Creator','<h3>aether.json</h3>'+info(t('Edit the manifest to preview its menus and settings. Nothing runs in the preview.','宣言を編集すると、メニューや設定のプレビューが変わります。コードは実行しません。'))+
    '<div class="labCreator"><textarea id="labCode" spellcheck="false" aria-label="aether.json" translate="no">'+esc(json(m))+'</textarea><div id="labPreview"></div></div>'+
    row(button('labBuild',t('Save .aetherpkg','パッケージを書き出す'))+button('labTest',t('Review and install','確認して登録'),'',true))+
    '<details><summary>API · '+R.points.length+'</summary>'+info(R.points.join(', '))+info(t('Supported actions','実行できる操作')+' · replaceHydrogen, scf, template, theme, circuit, panel, settings, isotopes, results, energy')+
    info(t('Other contributions remain metadata until a compatible host is available.','そのほかの宣言は対応ホストがある場合のみ実行可能です。'))+'</details>');
  const input=$('#labCode'),preview=$('#labPreview');
  input.oninput=()=>{
    try{
      const def=R.validate(JSON.parse(input.value));
      preview.innerHTML=tag(stamp(def),'ok')+listChanges(def)+'<fieldset disabled>'+controls({manifest:def,id:def.id,version:def.version})+'</fieldset>';
    }catch(error){preview.textContent=inputError(error.message)}
  };input.oninput();
  actions.labBuild=()=>{const m=P.safeManifest(JSON.parse(input.value));fileOut(m.id+'.aetherpkg',m)};
  actions.labTest=()=>open(JSON.parse(input.value));
}
actions.pluginCreator=()=>creator();

function capture(name){
  if(!P.validMethod(state.method))fail(t('Choose a built-in local method before saving a portable profile.','環境に保存するローカル手法を選んでください。'));
  return P.parse({format:P.profile,name,packages:P.lock(reg,saved.values),
    calculation:{method:state.method,basis:state.m.basisSet||'sto-3g',frozenCore:!!state.m.frozenCore,tuning:state.m.tuning||{},plan:store.calculation},
    view:{accent:store.accent||'#175cfa',appearance,style:view.style||'ball',finish:view.finish||'satin',
      labels:!!view.labels,background:store.background||'theme',color:store.color||'#ffffff',units:store.units,
      width:globalThis.AetherDockPrefs?.width(),collapsed:document.body.classList.contains('closedDock'),
      palette:view.surface?.palette,opacity:view.surface?.opacity}});
}
function profiles(){
  const projectProfile=globalThis.AetherVersions?.environment();
  const title=saved.current||t('My Research','自分の研究');
  layout(t('Research environments','研究環境'),'<h3>'+esc(title)+'</h3>'+info([level(),state.m.basisSet,appearance,reg.list().filter(x=>x.active&&!x.builtin).length+' '+t('active packages','件の拡張機能')].filter(Boolean).join(' · '))+
    (projectProfile?row(tag('.aether')+'<b>'+esc(projectProfile.name)+'</b>'+button('labProjectProfile',t('Review','確認'))):'')+
    '<div class="labURL"><input id="labName" translate="no" maxlength="80" aria-label="Profile" value="'+esc(title)+'">'+button('labCapture',t('Save current setup','現在の環境を保存'),'',true)+'</div>'+
    row(button('labFiles',t('Import','読み込む'))+button('labExport',t('Export .aetherprofile','環境を書き出す'))+button('labBundle',t('Export .aetherbundle','再現用データを書き出す')))+
    info(t('Profiles lock versions, hashes, non-text settings, local calculation settings and display. A bundle adds manifests and optionally the current molecular geometry. Neither exports permissions or private notes.','環境には版・ハッシュ・文字列以外の設定・ローカル計算条件・表示を保存します。再現用データには宣言と、選択した場合のみ分子構造を加えます。権限や非公開メモは共有しません。'))+
    '<h3>'+t('Saved on this device','この端末に保存済み')+'</h3>'+
    (saved.profiles.map((p,i)=>'<div class="labCard">'+row('<strong translate="no">'+esc(p.name)+'</strong>'+tag(p.calculation.method.toUpperCase()+' / '+p.calculation.basis)+tag(p.packages.length+' pkg')+button('labLoad',t('Review','確認'),idattr(i))+button('labForget',t('Remove','削除'),idattr(i)))+'</div>').join('')||info(t('Save a named setup above to switch between studies.','上の欄に環境名を入力して保存すると、研究ごとに切り替えられます。')))+
    row(button('settings',t('Display settings','表示設定'))+button('labBackdrop',t('Video & GIF','動画・GIF 背景'))+button('tuning',t('SCF settings','SCF 設定'))+button('conditions',t('Calculation','計算条件'))));
}
function tryPlan(p,manifests=[]){
  const trial=mirror(),requested=new Set(p.packages.map(r=>r.id));
  trial.setPins({});
  for(const [i,m] of manifests.entries()){
    trial.install(m,{hash:p.packages[i].sha256});
  }
  const rows=P.inspect(p,trial);
  if(rows.some(r=>r.status!=='matched'))return {rows};
  for(const r of trial.list().filter(x=>x.selected&&!x.builtin&&!requested.has(x.id)))trial.enable(r.id,false);
  const pins={};
  for(const r of rows){trial.select(r.id,r.version);trial.enable(r.id,r.enabled);pins[r.id]=r.version}
  trial.setPins(pins);
  const issues=rows.filter(r=>r.enabled&&!trial.get(r.id,r.version)?.active)
    .map(r=>r.id+' · '+trial.get(r.id,r.version).issues.map(explain).join(', '));
  return {rows,issues,pins,items:trial.exportState()};
}
function previewProfile(data){
  const p=data.profile,initial=P.inspect(p,reg),plan=tryPlan(p,data.manifests);
  const count=s=>initial.filter(r=>r.status===s).length;
  const other=reg.list().filter(x=>!x.builtin&&x.enabled&&x.selected&&!initial.some(r=>r.id===x.id));
  const can=!!plan.items&&!plan.issues.length;
  const names={matched:t('Installed','導入済み'),missing:t('Missing','未導入'),hash:t('Hash mismatch','ハッシュ不一致'),version:t('Version mismatch','版が異なる'),quarantined:t('Quarantined','隔離中')};
  layout(p.name,row(tag(p.packages.length+' pkg')+tag(names.matched+' '+count('matched'),'ok')+
    tag(names.missing+' '+count('missing'))+tag(names.version+' '+count('version')))+
    initial.map(r=>row('<b>'+esc(stamp(r))+'</b>'+tag(names[r.status],r.status==='matched'?'ok':'warn')+tag(r.enabled?t('On','有効'):t('Off','無効')))).join('')+
    (data.manifests?info(t('Verified embedded manifest hashes. No permissions will be inherited.','同梱宣言のハッシュを確認しました。権限は引き継ぎません。')):'')+
    (other.length?help(t('Will be disabled','無効になる拡張機能')+' · '+other.map(stamp).join(', ')):'')+
    (plan.issues||[]).map(x=>help(x)).join('')+
    info(p.calculation.method.toUpperCase()+' / '+p.calculation.basis+' · '+p.view.appearance+' · '+p.view.units)+
    (data.molecule?help(t('Replace current structure','現在の構造を置き換えます')+' · '+data.molecule.name+' · '+data.molecule.atoms.length+
    (data.referenceHa!=null?' · '+t('Reference only','参照値')+' '+data.referenceHa+' Ha':'')):'')+
    (data.molecule&&Number.isFinite(data.referenceHa)&&can?
      button('labReproduce',t('Recalculate & check energy','再計算してエネルギーを確認'))+'<div id="labCheck" role="status"></div>':'')+
    inspectJson(data)+
    (can?button('labActivate',t('Apply this environment','この環境を適用'),'',true):help(t('Install matching versions, resolve conflicts or exit safe mode, then review again.','必要な版を導入し、競合やセーフモードを解消してから再確認してください。'))));
  if(!can)return;
  actions.labReproduce=el=>reproduce(data,el).catch(error=>notify(error.message));
  actions.labActivate=()=>{
    requireIdle();
    const result=tryPlan(p,data.manifests);
    if(!result.items||result.issues.length)fail('Environment changed. Check again.');
    if(data.molecule&&linkSession)fail('Open in the main workspace.');
    persistChanges(()=>{
      reg.setPins({});reg.restore(result.items);reg.setPins(result.pins);
      for(const r of p.packages)saved.values[stamp(r)]=P.portableSettings(reg.get(r.id,r.version).manifest,r.settings);
      saved.current=p.name;
      saved.profiles=[p,...saved.profiles.filter(x=>x.name!==p.name)];
    },()=>{});
    const c=p.calculation,v=p.view;
    if(data.molecule)openMolecule(data.molecule,{run:false,method:c.method});
    const changed=state.method!==c.method||(state.m.basisSet||'sto-3g')!==c.basis||!!state.m.frozenCore!==c.frozenCore||
      json(SCFTuning.checked(state.m.tuning||{}))!==json(c.tuning);
    if(changed){
      state.method=c.method;state.m.basisSet=c.basis;state.m.frozenCore=c.frozenCore;
      state.m.tuning=c.tuning;delete state.m.packageSCF;invalidate();
    }
    store.calculation=Object.keys(c.plan).length?structuredClone(c.plan):undefined;
    for(const k of ['accent','units','background','color','finish'])store[k]=v[k];
    Object.assign(view,{style:v.style,labels:v.labels,finish:v.finish});
    Object.assign(view.surface,{opacity:v.opacity,palette:v.palette});store.surfaces={...view.surface};
    chooseAppearance(v.appearance);globalThis.AetherDockPrefs?.apply(v.width,v.collapsed);
    close();scene.update();drawTools();refresh();results();save();
    notify(t('Environment applied. Check permissions before use.','環境を適用しました。利用時に権限を確認してください。'));
  };
}
const profileFromInput=()=>capture($('#labName').value.trim());
Object.assign(actions,{
  profiles,
  labCapture:()=>{
    const p=profileFromInput();
    if(saved.profiles.some(x=>x.name===p.name)&&!confirm(t('Update this environment?','この環境を更新しますか？')))return;
    persistChanges(()=>{saved.profiles=[p,...saved.profiles.filter(x=>x.name!==p.name)];saved.current=p.name},profiles);
  },
  labProjectProfile:()=>previewProfile({profile:AetherVersions.environment()}),
  labLoad:el=>previewProfile({profile:saved.profiles[el.dataset.id]}),
  labForget:el=>{
    if(!confirm(t('Remove this saved environment?','保存した環境を削除しますか？')))return;
    persistChanges(()=>{const [p]=saved.profiles.splice(Number(el.dataset.id),1);if(saved.current===p.name)saved.current=''},profiles);
  },
  labExport:()=>{const p=profileFromInput();fileOut(p.name+'.aetherprofile',p)},
  labBundle:()=>{
    const p=profileFromInput();
    const manifests=p.packages.map(r=>P.safeManifest(reg.get(r.id,r.version).manifest));
    const raw={format:P.bundle,profile:p,manifests,steps:['Verify manifest SHA-256 values and inspect local settings.','Apply the environment. Review charge, spin and basis.','Run the local single point and compare the energy in Hartree.']};
    const valid=!state.m.cell&&!custom()&&!state.m.source?.energy&&!state.result?.format;
    layout(t('Reproduction bundle','再現用データ'),info(t('Review all shared manifest contents before saving. External code and credentials are excluded.','保存前に共有する宣言の内容を確認してください。外部プログラムや認証情報は含めません。'))+
      inspectJson(raw)+(valid?'<label class="labCheck"><input id="labInclude" type="checkbox">'+esc(t('Include current geometry and reference energy','現在の分子構造と参照エネルギーを含める')+' · '+state.m.name)+'</label>':help(t('Geometry export is available for local molecular calculations only.','構造の同梱はローカルの分子計算に対応しています。')))+button('labSaveBundle',t('Save bundle','書き出す'),'',true));
    actions.labSaveBundle=()=>{
      const result={...raw};
      if($('#labInclude')?.checked){
        result.molecule=P.specimen({...state.m,charge:state.m.charge||0,multiplicity:state.m.multiplicity||1});
        if(state.result?.converged===true&&Number.isFinite(state.result.energy))result.referenceHa=state.result.energy;
      }
      fileOut(p.name+'.aetherbundle',result);
    };
  }
});
function accepts(o){return [format,P.profile,P.bundle].includes(o?.format)}
async function open(o,source='local'){
  await ready;
  if(o?.format===format)return review([[o,source]]);
  if(o?.format===P.profile)return previewProfile({profile:P.parse(o)});
  if(o?.format===P.bundle)return previewProfile(await P.unpack(o));
  fail('Unknown Aether format');
}
const ready=(async()=>{
  let cache={};
  try{
    cache=JSON.parse(storage.getItem(baseKey)||'{}');
    if(!cache||typeof cache!=='object')throw Error('Invalid settings');
    reg.setSafeMode(safeStart||!!cache.safeMode);
    if(cache.pins)reg.setPins(cache.pins);
    const valid=[],blocked=new Set();
    for(const item of cache.items||[]){
      try{
        if(!item.hash||await R.hash(item.manifest)!==item.hash)fail('Modified manifest');
        valid.push(item);
      }catch(e){
        const id=item?.manifest?.id;
        if(item?.selected&&id)blocked.add(id);
        broken.push(String(id||'?')+' · '+e.message);
      }
    }
    for(const row of valid)if(blocked.has(row.manifest.id))row.enabled=false;
    reg.restore(valid);
  }catch(e){broken.push(e.message);cache={};reg.setSafeMode(true)}
  saved={safeMode:!!cache.safeMode,values:{},current:String(cache.current||''),profiles:[],sources:{}};
  for(const r of reg.list().filter(x=>!x.builtin)){
    try{
      saved.values[stamp(r)]=R.settings(r.manifest,cache.values?.[stamp(r)]||{});
      const src=cache.sources?.[stamp(r)];
      if(typeof src==='string'&&/^https:\/\/(github\.com|raw\.githubusercontent\.com)\//.test(src))saved.sources[stamp(r)]=src;
    }catch(e){broken.push(e.message)}
  }
  if(Array.isArray(cache.profiles))for(const p of cache.profiles)try{saved.profiles.push(P.parse(p))}catch(e){broken.push(e.message)}
  loaded=true;renderExtras();
})();
globalThis.AetherLab=Object.freeze({ready,accepts,open,menus,bindSCF,context,hasContext:()=>contexts().length>0,
  list:()=>reg.list(),capture,inspect:p=>P.inspect(P.parse(p),reg),
  snapshot:()=>({profile:saved.current||'',packages:reg.list().filter(x=>x.active).map(r=>({id:r.id,version:r.version,sha256:r.hash}))})});
})();
