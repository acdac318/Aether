'use strict';
const studio={tab:matchMedia('(min-width:986px)').matches&&store.tool!=='buildMode'?'orbitalPanel':'buildMode',element:null,undo:[],redo:[],multi:false};
const stage=$('#stage'),canvas=$('#scene'),toolBody=$('#toolBody');
const row=body=>'<div class="row">'+body+'</div>';
const toolGroup=(title,body,help='')=>'<div><h3>'+title+'</h3>'+body+(help?'<p>'+help+'</p>':'')+'</div>';
const tile=(a,text,id='',on=false)=>btn(a,text,'','btn'+(on?' active':''),'data-id="'+esc(id)+'"');
function switchTool(tab){
  if(tab!=='buildMode'){studio.element=null;studio.multi=false}
  if(tab!=='camera')$('#crop').hidden=true;
  if(tab==='buildMode'&&view.locked)actions.unlock();
  document.body.classList.remove('closedDock');document.body.classList.add('toolOpen');
  store.tool=tab;studio.tab=tab;if(tab!=='camera')$('#crop').hidden=true;drawTools();scene.update();
}
function drawTools(){
  for(const b of $$('#dock nav button'))b.classList.toggle('active',studio.tab===b.dataset.action);
  stage.classList.toggle('measuring',!!studio.element||state.measure);
  toolBody.classList.toggle('spectra',studio.tab==='orbitalPanel');
  toolBody.classList.toggle('tasks',studio.tab==='taskPanel');
  if(studio.tab==='taskPanel')return globalThis.TaskDesk?.panel();
  if(studio.tab==='orbitalPanel')return globalThis.Workbench?.panel();
  if(studio.tab==='camera')return cameraPanel();
  if(studio.tab==='molecules')return globalThis.MoleculeTabs?.panel();
  const {element,multi,undo,redo}=studio;
  const sel=view.selected,each=(a,t,d)=>btn(a,t,'','btn',d?'disabled':'');
  const active=sel.map(i=>state.m.atoms[i]?.el+(i+1)).join(' · ');
  const terms={OH:'OH',NH2:'NH₂',CH3:'CH₃',COOH:'COOH',Ph:'C₆H₅',Py:'C₅H₄N'};
  const more=Molecule.elements.slice(1).filter(e=>!['C','H','O','N','S','Cl'].includes(e));
  const groups=Object.entries(terms).map(([k,name])=>tile('part',name,k)).join('');
  const atomList=['C','H','O','N','S','Cl'].map(el=>tile('pickElement','<span class="ball" style="background:'+Molecule.color(el)+'"></span>'+el,el,element===el)).join('');
  let info='';
  if(sel.length>=2&&sel.length<=4){
    try{info=Builder.measure(state.m,sel).toFixed(3)}catch{}
  }
  const chosen=sel.length?toolGroup(active,row(tile('clearAtoms','選択解除'))+
    (sel.length===2?'<p>結合次数</p>'+row([1,2,3,0].map(k=>tile('setBond',k||'切断',k,view.bonds.some(([a,b,c=1])=>sel.includes(a)&&sel.includes(b)&&c===k))).join('')):'')+
    (info?'<p>'+['','','距離（Å）','角度（°）','二面角（°）'][sel.length]+'</p>'+row('<input id="internal" aria-label="内部座標" type="text" autocomplete="off" title="+60 · =OLD-15" value="'+info+'">'+tile('adjust','反映')):'')+
    '<p></p>'+row(tile('savePart','部品に保存')+tile('eraseAtoms','削除'))):'';
  toolBody.innerHTML='<div class="quickCreate">'+tile('formula','Formula')+tile('sheet','Sheet')+tile('precision','Symmetry · Isotopes')+'</div>'+toolGroup('原子を配置','<div class="tileGrid">'+atomList+'</div><div style="margin-top:7px">'+
    row('<select id="elementList" aria-label="その他の元素">'+opt('','その他')+more.map(e=>opt(e,e)).join('')+'</select>'+tile('selectMany','複数選択','',multi))+'</div>',
    element?esc(element)+' を配置中。空白で追加、原子を押すと置換。Esc で終了。':'元素を選んで空白に配置。「複数選択」で結合や角度を編集できます。')+
    chosen+toolGroup('官能基と環','<div class="tileGrid">'+groups+'</div>'+
      (store.parts?.length?'<p></p><select id="userPart" aria-label="保存した部品">'+opt('','保存した部品')+store.parts.map((q,i)=>opt(i,q.name)).join('')+'</select>':''),'原子を選んで追加。水素を選ぶと置き換えます。')+
    toolGroup('構造','<div class="toolStack">'+row(tile('saturate','水素を補う')+tile('tidy','形を整える'))+row(each('undoEdit','元に戻す',!undo.length)+each('redoEdit','やり直す',!redo.length))+row(tile('newBuild','新しく作る')+tile('edit','XYZ 編集'))+'</div>')+
    toolGroup('解析','<div class="toolStack">'+tile('dynamics','構造最適化・振動数')+row(tile('fieldView','電子密度')+tile('jobs','ジョブ管理'))+'</div>');
  if(more.includes(element))$('#elementList').value=element;
  $('#elementList').onchange=e=>actions.pickElement({dataset:{id:e.target.value}});
  if($('#userPart'))$('#userPart').onchange=e=>{if(e.target.value!=='')insertPart(store.parts[+e.target.value])};
}
function beforeLoad(){
  globalThis.captureConditions?.();view.atomColors=null;view.atomRadii=null;view.basisColors=null;globalThis.LayerStack?.clear();
  globalThis.MoleculeTabs?.beforeLoad();
  studio.undo=[];studio.redo=[];studio.multi=false;studio.element=null;
  if(view.locked)unlockFrame();
  studio.wave=null;studio.cube=null;delete store.view;
}
function snapshot(){return {m:structuredClone(state.m),method:state.method,selected:[...view.selected]}}
function installEdit(s){
  const old=[...view.m],dx=view.dx,dy=view.dy,zoom=view.zoom;
  state.m=s.m;state.method=s.method;scene.load(s.m,false);scene.freeze();
  Object.assign(view,{m:old,dx,dy,zoom,selected:s.selected});
  studio.wave=null;studio.cube=null;
  state.measure=false;$('#selection').innerHTML='';
  invalidate();drawTools();scene.update();
}
function mutate(fn){
  if(view.locked)throw Error('構図の固定を解除してから編集してください。');
  const old=snapshot(),m=Builder.prepare(state.m);delete m.sheet;delete m.source;delete m.xyz;delete m.formalCharges;delete m.aromatic;delete m.properties;
  const selected=fn(m)||[];
  if(!m.atoms.length)throw Error('最後の原子は置換できます。');
  Molecule.parseXYZ(Molecule.toXYZ(m));m.links=Builder.validate(m.atoms,m.links);
  if(m.atoms.length!==old.m.atoms.length||Molecule.formula(m.atoms)!==Molecule.formula(old.m.atoms)){
    m.name=Molecule.formula(m.atoms);
    m.multiplicity=1+Math.abs(Molecule.electrons(m)%2);
  }
  studio.undo.push(old);if(studio.undo.length>80)studio.undo.shift();studio.redo=[];
  installEdit({m,selected,method:m.multiplicity>1&&state.method==='rhf'?'uhf':m.multiplicity===1&&old.m.multiplicity>1&&state.method==='uhf'?'rhf':state.method});
}
function undoTo(src,dest){if(!src.length)return;dest.push(snapshot());installEdit(src.pop())}
function insertPart(part){
  studio.element=null;
  mutate(m=>{const at=view.selected.at(-1);const x=Math.max(...m.atoms.map(a=>a.x))+2.8;
    const i=Builder.append(m,part,at,[x,0,0]);return [i]});
}
function onPick(i,pos,e){
  if(studio.tab==='molecules'&&globalThis.MoleculeTabs?.pick(i,pos,e))return;
  try{
    const edit=studio.tab==='buildMode'&&$('#dock').offsetWidth>0&&!state.measure;
    if(edit&&studio.element){
      const el=studio.element;
      mutate(m=>{
        if(i!=null){m.atoms[i].el=el;return [i]}
        const [x,y,z]=pos,n=m.atoms.length;
        m.atoms.push({el,x,y,z});
        if(view.selected.length===1)Builder.bond(m,view.selected[0],n,1);
        return [n];
      });return;
    }
    if(edit&&i!=null&&(studio.multi||e.ctrlKey||e.metaKey||e.shiftKey)){
      view.selected=view.selected.includes(i)?view.selected.filter(j=>j!==i):[...view.selected,i];
      $('#selection').innerHTML='';scene.update();
    }else selectAtom(i);
    if(edit)drawTools();
  }catch(err){notify(err.message)}
}
Object.assign(actions,{
  minimize(){document.body.classList.add('closedDock');document.body.classList.remove('toolOpen');studio.element=null;studio.multi=false;stage.classList.remove('measuring');if(!view.locked)$('#crop').hidden=true;scene.update()},
  buildMode(){switchTool('buildMode')},
  taskPanel(){switchTool('taskPanel')},
  pickElement(el){studio.element=studio.element===el.dataset.id?null:el.dataset.id;studio.multi=false;if(state.measure){state.measure=false;selectAtom()}if(view.mode!=='structure')setMode('structure');drawTools()},
  newBuild(){const el=studio.element||'C';mutate(m=>{m.atoms=[{el,x:0,y:0,z:0}];m.links=[];m.charge=0;m.name=el;m.multiplicity=1+Molecule.electrons(m)%2;return [0]});scene.reset()},
  selectMany(){studio.multi=!studio.multi;studio.element=null;state.measure=false;drawTools()},
  clearAtoms(){selectAtom();studio.element=null;studio.multi=false;drawTools()},
  part(el){insertPart(Builder.fragment(el.dataset.id))},
  setBond(el){mutate(m=>{Builder.bond(m,...view.selected,+el.dataset.id);return view.selected})},
  adjust(){mutate(m=>{Builder.adjust(m,view.selected,CellMath.value($('#internal').value,Builder.measure(m,view.selected)));return view.selected})},
  eraseAtoms(){mutate(m=>{Builder.remove(m,view.selected)})},
  saturate(){mutate(m=>{Builder.hydrogen(m,view.selected)})},
  tidy(){mutate(m=>{Builder.tidy(m)});notify('結合長と角度を幾何学的に調整しました。')},
  undoEdit(){undoTo(studio.undo,studio.redo)},redoEdit(){undoTo(studio.redo,studio.undo)},
  savePart(){const part=Builder.clip(state.m,view.selected);studio.pending=part;
    show('部品を保存','',field('名前','partName',Molecule.formula(part.atoms))+'<p>原子番号の最も小さい原子を接続点にします。</p>'+primary('keepPart','保存'))},
  keepPart(){const name=cleanTitle($('#partName').value);if(!name)throw Error('部品名を指定してください。');(store.parts??=[]).push({...studio.pending,name});save();drawTools();close()}
});
document.addEventListener('keydown',e=>{
  if(panel.open||inspector.open||e.target.matches('input,select,textarea')||studio.tab!=='buildMode')return;
  if(e.key==='Escape')actions.clearAtoms();
  if(e.ctrlKey||e.metaKey){const k=e.key.toLowerCase();if(k==='z'||k==='y'){e.preventDefault();(k==='y'||e.shiftKey?actions.redoEdit:actions.undoEdit)()}}
});
// Keep the preferred size independent of temporary viewport limits.
(()=>{
  const panel=$('#dock'),handle=$('#dockSizer'),edge=$('#dockRestore'),fold=$('#dockFold');
  const pref='aether.dock.v1',body=document.body;
  const vertical=matchMedia('(min-width:736px)');
  const hint=document.createElement('span');
  hint.id='dockFoldHint';hint.setAttribute('role','status');
  hint.setAttribute('translate','no');panel.append(hint);
  handle.setAttribute('aria-keyshortcuts','Space Enter Home End ArrowLeft ArrowRight ArrowUp ArrowDown');
  const ja=()=>globalThis.interfaceLanguage==='ja';
  let prefs={},drag=null;
  try{prefs=JSON.parse(localStorage.getItem(pref)||'{}')||{}}catch{}
  if(typeof prefs!=='object'||Array.isArray(prefs))prefs={};
  const dimension=()=>vertical.matches?'width':'height';
  function save(){
    try{localStorage.setItem(pref,JSON.stringify(prefs))}catch{}
  }
  function size(next){
    const box=panel.parentElement.getBoundingClientRect(),side=vertical.matches;
    const min=side?292:Math.min(156,Math.round(box.height*.44));
    const max=Math.max(min,side?Math.min(box.width-420,Math.floor(box.width*.54)):Math.floor(box.height*.7));
    const clamp=n=>Math.min(max,Math.max(min,Math.round(n)));
    const dim=dimension();
    if(Number.isFinite(next)){
      if(drag)drag.next=clamp(next);else prefs[dim]=clamp(next);
    }
    const preferred=drag?.next??prefs[dim];
    panel.style.width='';panel.style.height='';
    if(Number.isFinite(preferred))panel.style[dim]=clamp(preferred)+'px';
    handle.setAttribute('aria-orientation',side?'vertical':'horizontal');
    handle.setAttribute('aria-valuemin',min);
    handle.setAttribute('aria-valuemax',max);
    const value=clamp(panel.getBoundingClientRect()[dim]||preferred||min);
    handle.setAttribute('aria-valuenow',value);
    handle.setAttribute('aria-valuetext',drag?.fold?hint.textContent:value+' px');
    handle.setAttribute('aria-description',ja()?'矢印キーでサイズ変更、スペースで折りたたみ、Enterで初期サイズに戻す':'Arrows resize. Space folds. Enter restores the default size.');
  }
  const pos=e=>vertical.matches?e.clientX:e.clientY;
  function foldPanel(){
    actions.minimize();
    reflect();
    edge.focus({preventScroll:true});
  }
  handle.onpointerdown=e=>{
    if(e.button!==0||drag||!e.isPrimary)return;
    e.preventDefault();handle.setPointerCapture(e.pointerId);
    drag={id:e.pointerId,from:pos(e),start:panel.getBoundingClientRect()[dimension()],fold:false};
    body.classList.add('dockDragging');
  };
  function preview(e){
    if(e.pointerId!==drag?.id)return;
    const raw=drag.start+drag.from-pos(e);
    const min=Number(handle.getAttribute('aria-valuemin'));
    // Continue tracking unclamped pointer travel beyond the minimum. The
    // panel stays usable and the pre-drag preference remains untouched.
    const threshold=Math.min(vertical.matches?36:28,Math.round(min*.25));
    const fold=raw<=min-threshold+(drag.fold?Math.min(8,threshold/2):0);
    if(fold!==drag.fold){
      drag.fold=fold;
      panel.classList.toggle('foldOnRelease',fold);
      hint.textContent=fold?(ja()?'離すと折りたたむ':'Release to fold'):'';
    }
    if(drag.next!==undefined||Math.abs(pos(e)-drag.from)>2)size(raw);
  }
  handle.onpointermove=preview;
  function end(e,abort){
    if(!drag||e&&e.pointerId!==drag.id)return;
    if(!abort)preview(e);
    const {id,fold,next}=drag;drag=null;
    if(handle.hasPointerCapture(id))handle.releasePointerCapture(id);
    body.classList.remove('dockDragging');
    panel.classList.remove('foldOnRelease');hint.textContent='';
    if(!abort&&fold)return foldPanel();
    size(abort?undefined:next);if(!abort&&next!==undefined)save();
  }
  handle.onpointerup=e=>end(e,false);
  handle.onlostpointercapture=handle.onpointercancel=e=>end(e,true);
  window.addEventListener('blur',()=>end(null,true));
  handle.ondblclick=()=>{delete prefs[dimension()];size();save()};
  handle.onkeydown=e=>{
    const d=vertical.matches?{ArrowLeft:1,ArrowRight:-1}:{ArrowUp:1,ArrowDown:-1};
    if(drag)return;
    if(e.key===' '){e.preventDefault();e.stopPropagation();if(!e.repeat)foldPanel();return}
    if(e.key==='Enter')handle.ondblclick();
    else if(e.key==='Home'||e.key==='End')size(Number(handle.getAttribute(e.key==='Home'?'aria-valuemin':'aria-valuemax')));
    else if(d[e.key])size(panel.getBoundingClientRect()[dimension()]+d[e.key]*(e.shiftKey?48:12));
    else return;
    save();e.preventDefault();e.stopPropagation();
  };
  document.addEventListener('keydown',e=>{if(drag&&e.key==='Escape'){end(null,true);e.preventDefault();e.stopImmediatePropagation()}},true);
  function reflect(){
    const folded=body.classList.contains('closedDock');
    if(drag&&folded)end(null,true);
    edge.setAttribute('aria-expanded',String(!folded));
    if(prefs.folded!==folded){prefs.folded=folded;save()}
    size();
  }
  globalThis.AetherDockPrefs=Object.freeze({
    width:()=>prefs.width??(vertical.matches?panel.getBoundingClientRect().width:undefined),
    apply(width,folded){
      if(Number.isFinite(width))prefs.width=width;
      body.classList.toggle('closedDock',folded);
      reflect();save();
    }
  });
  if(prefs.folded===true)body.classList.add('closedDock');
  new MutationObserver(reflect).observe(body,{attributes:true,attributeFilter:['class']});
  window.addEventListener('resize',()=>{if(drag)end(null,true);size()});
  actions.restoreDock=()=>{
    body.classList.remove('closedDock');body.classList.add('toolOpen');
    size();drawTools();scene.update();fold.focus({preventScroll:true});
  };
  // Browsers can suppress the first compatibility click after a captured
  // touch drag. Consume only a single-finger tap released on the restore tab.
  edge.addEventListener('touchend',e=>{
    const p=e.changedTouches[0];
    if(!p||e.touches.length||!e.cancelable||!edge.contains(document.elementFromPoint(p.clientX,p.clientY)))return;
    e.preventDefault();actions.restoreDock();
  },{passive:false});
  fold.addEventListener('click',()=>requestAnimationFrame(()=>{
    if(body.classList.contains('closedDock'))edge.focus({preventScroll:true});
  }));
  reflect();
})();
