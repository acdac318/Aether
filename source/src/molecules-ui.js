// Multiple structures share the calculation forms. Results and edit stacks are per tab.
;(()=>{
'use strict';
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const check=(ok,message)=>{if(!ok)throw Error(message)};
const clone=x=>structuredClone(x), axes=['x','y','z'], all=()=>state.m.atoms.map((_,i)=>i);
const format='aether.molecule-tabs.v1';
let tabs=[],current=0,loading=false,pending=false,clip=null,mode='pick',gesture=null;
let ownColors=null,ownRadii=null;
let overlayFrame=0;
const active=()=>studio.tab==='molecules';
const selected=()=>view.selected.filter(i=>Number.isInteger(i)&&!!state.m.atoms[i]);
const nameOf=i=>state.m.atoms[i].el+(i+1);
const note=i=>state.m.sites?.[i]||{};
const allowedMeta=raw=>{
  const info={};
  if(!raw||typeof raw!=='object')return info;
  if(typeof raw.name==='string')info.name=raw.name.slice(0,64);
  if(typeof raw.level==='string')info.level=raw.level.slice(0,64);
  if(['high','middle','low'].includes(raw.region))info.region=raw.region;
  if(raw.fixed===true)info.fixed=true;
  if(typeof raw.color==='string'&&/^#[0-9a-f]{6}$/i.test(raw.color))info.color=raw.color;
  if(Number.isFinite(raw.radius)&&raw.radius>=.25&&raw.radius<=3)info.radius=raw.radius;
  return info;
};
function visual(){
  const m=state.m;
  if(m.sites?.some(x=>x?.color))view.atomColors=ownColors=m.atoms.map((_,i)=>note(i).color||null);
  else if(ownColors&&view.atomColors===ownColors)view.atomColors=ownColors=null;
  if(m.sites?.some(x=>x?.radius))view.atomRadii=ownRadii=m.atoms.map((_,i)=>note(i).radius||1);
  else if(ownRadii&&view.atomRadii===ownRadii)view.atomRadii=ownRadii=null;
}
function compact(m){
  const {name,atoms,charge,multiplicity,basisSet,links,sites,frozenCore,tuning,cell}=m;
  return {name,atoms:atoms.map(({el,x,y,z,mass})=>({el,x,y,z,mass})),charge:charge||0,multiplicity:multiplicity||1,
    basisSet,links,sites:sites?.map(allowedMeta),frozenCore,tuning,cell};
}
function checked(m){
  check(m&&typeof m.name==='string'&&Array.isArray(m.atoms)&&m.atoms.length<=4096&&
    Number.isInteger(m.charge)&&Math.abs(m.charge)<=512&&Number.isInteger(m.multiplicity)&&m.multiplicity>=1&&m.multiplicity<=64,
    'Invalid tab molecule');
  const name=cleanTitle(m.name)||'Molecule';
  const {atoms}=Molecule.parseXYZ(Molecule.toXYZ({name,atoms:m.atoms}));
  atoms.forEach((a,i)=>{const v=m.atoms[i].mass;if(Number.isFinite(v)&&v>=1&&v<=320)a.mass=v});
  const result={name,atoms,charge:m.charge,multiplicity:m.multiplicity,
    basisSet:['sto-3g','3-21g','6-31g'].includes(m.basisSet)?m.basisSet:'sto-3g',frozenCore:m.frozenCore===true};
  if(m.links)result.links=Builder.validate(atoms,m.links);
  if(m.sites)result.sites=atoms.map((_,i)=>allowedMeta(m.sites[i]));
  if(m.tuning)result.tuning=SCFTuning.checked(m.tuning);
  if(Array.isArray(m.cell)&&m.cell.length===3&&m.cell.every(r=>Array.isArray(r)&&r.length===3&&r.every(Number.isFinite)))result.cell=m.cell;
  return result;
}
function cameraState(){
  if(resumeView?.name===state.m.name)return resumeView;
  return {m:[...view.m],dx:view.dx,dy:view.dy,zoom:view.zoom,style:view.style,labels:view.labels,
    pose:view.locked?getPose():null,mode:studio.field?'structure':view.mode,mo:state.mo,iso:state.iso,spin:view.spin};
}
function checkedCamera(v){
  if(!v||!Array.isArray(v.m)||v.m.length!==9||!v.m.every(x=>Number.isFinite(x)&&Math.abs(x)<=1.0001)||
    ![v.zoom,v.dx,v.dy].every(Number.isFinite)||v.zoom<.27||v.zoom>4.01||Math.max(Math.abs(v.dx),Math.abs(v.dy))>1e5)return;
  const pose=v.pose&&typeof v.pose.size==='string'?{m:v.m,zoom:v.zoom,size:v.pose.size,frame:{
    x:v.pose.frame?.x,y:v.pose.frame?.y,scale:v.pose.frame?.scale}}:null;
  return {m:v.m.slice(),dx:v.dx,dy:v.dy,zoom:v.zoom,style:['ball','space','wire'].includes(v.style)?v.style:'ball',
    labels:v.labels===true,pose,mode:'structure'};
}
const exportsInFlight=new WeakMap();
const stamp=q=>JSON.stringify([q.method,compact(q.m)]);
function keep(){
  if(!state.m||loading)return;
  const content={m:state.m,method:state.method};
  const value=stamp(content),doc=tabs[current]?.doc||{baseline:value};
  tabs[current]={...content,doc,dirty:doc.baseline!==value,selected:selected(),result:state.result,
    camera:cameraState(),job:state.job,failed:state.failed,started:state.started,progress:state.progress,
    undo:studio.undo,redo:studio.redo,wave:studio.wave,cube:studio.cube,cubeIso:studio.cubeIso,showCube:studio.field==='cube'};
}
// A Worker belongs to exactly one open tab. Tab indexes can change when
// another tab is closed, so messages are always matched by worker identity.
const tracks=job=>!!job&&tabs.some(tab=>tab.job===job);
function showResult(result){
  const i=tabs.findIndex(tab=>tab.result===result);
  if(i<0)return false;
  switchTo(i);
  return true;
}
function updateJob(job,patch){
  const tab=tabs.find(q=>q.job===job);
  if(!job||!tab||tab===tabs[current])return false;
  Object.assign(tab,patch);
  if(!tab.job)renderTabs();
  return true;
}
function status(){
  return tabs.map((tab,index)=>({index,active:index===current,name:tab.m.name,method:tab.method,
    dirty:tab.dirty,running:!!tab.job,failed:tab.failed||'',energy:tab.result?.energy??null,
    iteration:(index===current?state.progress:tab.progress)?.iteration??null}));
}
function serialize(cap=1536,local=true){
  // Bound browser-storage overhead independently from the full in-memory undo stack.
  const record=q=>({m:compact(q.m),method:q.method,selected:[...q.selected]});
  const output=tabs.map(q=>({...record(q),unsaved:local&&q.dirty||undefined,camera:checkedCamera(q.camera)}));
  for(let k=0;k<tabs.length;k++){
    const i=(k+current)%tabs.length,undo=tabs[i].undo||[];
    const history=[];
    for(let h=undo.length-1;h>=Math.max(0,undo.length-80);h--){
      if(cap<undo[h].m.atoms.length)break;
      history.unshift(record(undo[h]));cap-=undo[h].m.atoms.length;
    }
    if(history.length)output[i].undo=history;
  }
  return {format,current,tabs:output};
}
function snapshot(){
  keep();
  const pack=clone(serialize(8192,false));
  // Save may finish after a rename, move or close. A position is not an identity.
  exportsInFlight.set(pack,tabs.map(q=>q.doc));
  return pack;
}
function saved(pack){
  const docs=exportsInFlight.get(pack);
  if(!docs)return;
  exportsInFlight.delete(pack);
  docs.forEach((doc,i)=>{doc.baseline=stamp(pack.tabs[i])});
  for(const q of tabs)q.dirty=q.doc.baseline!==stamp(q);
  sync();save();
}
function markNew(){
  tabs[current].doc.baseline=null;
  sync();save();
}
function restore(data){
  if(!state.m)return;
  const running=tabs.filter(q=>q.job&&q.job!==state.job);
  check((data?.tabs?.length||1)+running.length<=32,'Finish the running tabs before opening this workspace.');
  if(!data){tabs=[];current=0;keep()}
  else {
    check(data.format===format&&Array.isArray(data.tabs)&&data.tabs.length>0&&data.tabs.length<=32&&
      Number.isInteger(data.current)&&data.current>=0&&data.current<data.tabs.length,'Invalid molecule tabs');
    function parseRecord(q){
      const m=checked(q.m),ids=Array.isArray(q.selected)?q.selected:[];
      check(ids.length<=m.atoms.length&&ids.every(i=>Number.isInteger(i)&&i>=0&&i<m.atoms.length),'Invalid tab selection');
      return {m,method:Object.hasOwn(methodNames,q.method)||store.methods.some(x=>x.id===q.method)?q.method:'rhf',
        selected:[...new Set(ids)]};
    }
    let cap=8192;
    const incoming=data.tabs.map(q=>{
      const undo=q.undo||[];
      check(Array.isArray(undo)&&undo.length<=80,'Invalid tab edit history');
      for(const point of undo){cap-=point.m?.atoms?.length;check(cap>=0,'Edit history is too large')}
      const parsed=parseRecord(q);
      return {...parsed,doc:{baseline:q.unsaved?null:stamp(parsed)},camera:checkedCamera(q.camera),undo:undo.map(parseRecord),redo:[]};
    });
    // The project's active record remains authoritative for geometry, current result and richer metadata.
    const rec=incoming[data.current];
    check(rec.m.atoms.length===state.m.atoms.length&&rec.m.atoms.every((a,i)=>a.el===state.m.atoms[i].el&&
      axes.every(k=>Math.abs(a[k]-state.m.atoms[i][k])<1e-7)),'Active molecule does not match tab data');
    current=data.current;tabs=incoming;view.selected=rec.selected;
    studio.undo=rec.undo;studio.redo=[];
    if(rec.m.sites)state.m.sites=rec.m.sites;
    if(rec.doc.baseline!==null)rec.doc.baseline=stamp({m:state.m,method:state.method});
    keep();
  }
  tabs.push(...running);
  pending=false;visual();store.moleculeTabs=serialize();renderTabs();scene.update();
  if(active())renderPanel();
}
function beforeLoad(){
  stopOverlay();
  if(!state.m||loading||!tabs.length)return;
  check(tabs.length<32,t('Close a tab before opening another molecule.','新しい分子を開くにはタブを1つ閉じてください。'));
  keep();resumeView=null;pending=true;
}
function sync(){
  if(loading||!state.m)return;
  if(tabs[current]?.m!==state.m)stopOverlay();
  if(state.m.sites&&state.m.sites.length!==state.m.atoms.length){
    const prev=tabs[current]?.m;
    state.m.sites=state.m.atoms.map(a=>{
      const i=prev?.atoms.findIndex(b=>a.el===b.el&&axes.every(k=>a[k]===b[k]));
      return allowedMeta(prev?.sites?.[i]);
    });
  }
  if(!tabs.length&&store.moleculeTabs){
    try{restore(store.moleculeTabs);return}catch{tabs=[];current=0;delete store.moleculeTabs}
  }
  const changed=pending;
  if(pending){
    pending=false;
    if(current<tabs.length&&tabs[current]?.m!==state.m&&tabs.length<32)current=tabs.length;
  }
  keep();visual();store.moleculeTabs=serialize();renderTabs();
  if(changed&&active())renderPanel();
}
// Pointer capture stays on the strip. A worker can finish and repaint a
// button while it is being dragged without taking ownership of the gesture.
let drag=null;
function focusTab(i){
  const el=document.querySelector('#moleculeTabs [data-mtab="'+i+'"]');
  if(!el||el.closest('[hidden]'))return;
  el.focus({preventScroll:true});
  el.parentNode.scrollIntoView({block:'nearest',inline:'nearest',behavior:'instant'});
}
function cancelDrag(){
  if(!drag)return;
  const {group,id,frame}=drag;
  drag=null;cancelAnimationFrame(frame);
  if(group.hasPointerCapture(id))group.releasePointerCapture(id);
  for(const node of group.querySelectorAll('.molChip')){
    node.classList.remove('dragging','dropBefore','dropAfter');
    node.style.removeProperty('transform');
  }
}
function addMenu(anchor){
  const menu=$('#tabMenu')||document.createElement('div');
  if(menu.matches(':popover-open')){menu.hidePopover();return}
  menu.id='tabMenu';menu.popover='auto';menu.setAttribute('role','menu');
  menu.setAttribute('aria-label',anchor.getAttribute('aria-label'));
  const commands=[
    ['new',t('New','新規作成'),()=>actions.editNew()],
    ['file',t('Open file…','ファイルを開く…'),()=>actions.import()],
    ['folder',t('Open existing folder…','既存のフォルダを開く…'),()=>pickFolder().catch(err=>notify(err.message))]
  ];
  menu.replaceChildren();
  for(const [id,title,run] of commands){
    const button=document.createElement('button');
    button.setAttribute('role','menuitem');button.dataset.tabAction=id;button.textContent=title;
    button.onclick=()=>{menu.hidePopover();guarded(run)};
    menu.append(button);
  }
  menu.onkeydown=e=>{
    const i=Array.from(menu.children).indexOf(document.activeElement);
    const next={ArrowDown:i+1,ArrowUp:i-1,Home:0,End:commands.length-1}[e.key];
    if(next===undefined)return;
    e.preventDefault();e.stopPropagation();
    menu.children[(next+commands.length)%commands.length].focus();
  };
  menu.ontoggle=e=>anchor.setAttribute('aria-expanded',e.newState==='open');
  document.body.append(menu);menu.showPopover();
  const r=anchor.getBoundingClientRect();
  menu.style.left=Math.max(6,Math.min(r.left,innerWidth-menu.offsetWidth-6))+'px';
  menu.style.top=Math.max(6,Math.min(r.bottom+3,innerHeight-menu.offsetHeight-6))+'px';
  menu.firstChild.focus();
}
async function pickFolder(){
  const valid=$('#file').accept.toLowerCase().split(',').map(s=>s.trim()).filter(s=>s.startsWith('.'));
  const items=[];
  function add(name,get){
    if(!name.startsWith('.')&&valid.some(ext=>name.toLowerCase().endsWith(ext)))items.push({name,get});
  }
  function list(folder){
    items.sort((a,b)=>a.name.localeCompare(b.name,undefined,{numeric:true}));
    show(folder||t('Open file','ファイルを開く'),'FolderOpen',
      '<p>'+(!items.length?t('No supported files at this level.','この階層には対応ファイルがありません。'):t('Select a file to open.','開くファイルを選んでください。'))+'</p>'+
      '<input type="search" id="tabFilter" placeholder="'+t('Filter files','ファイルを絞り込む')+'"><div id="tabFiles"></div>');
    const update=()=>{
      const term=$('#tabFilter').value.toLowerCase(),results=$('#tabFiles');
      results.replaceChildren();
      for(const row of items){
        if(!row.name.toLowerCase().includes(term))continue;
        if(results.childElementCount===200){
          const more=document.createElement('p');more.textContent=t('Filter for more files.','絞り込むと他のファイルを表示できます。');
          results.append(more);break;
        }
        const button=document.createElement('button');
        button.textContent=row.name;
        button.onclick=async()=>{
          try{
            const f=await row.get();
            if(!panel.open||!button.isConnected)return;
            close();await readFile(f);
          }catch(error){notify(error.message)}
        };
        results.append(button);
      }
    };
    $('#tabFilter').oninput=update;update();
  }
  function fallback(){
    const input=document.createElement('input');input.type='file';
    if(!('webkitdirectory' in input))return actions.import();
    input.webkitdirectory=true;input.multiple=true;
    input.onchange=()=>{
      for(const file of input.files){
        if(file.webkitRelativePath.split('/').length===2)add(file.name,()=>file);
      }
      list(input.files[0]?.webkitRelativePath.split('/')[0]);
    };
    input.click();
  }
  if(!window.showDirectoryPicker)return fallback();
  try{
    const folder=await window.showDirectoryPicker({mode:'read'});
    for await(const entry of folder.values())if(entry.kind==='file')add(entry.name,()=>entry.getFile());
    list(folder.name);
  }catch(err){
    if(err.name==='AbortError')return;
    if(!['SecurityError','NotAllowedError','NotSupportedError'].includes(err.name))throw err;
    show(t('Open local files','ローカルファイルを開く'),'FolderOpen','<button id="tabBrowse">'+t('Choose a folder with the browser…','ブラウザでフォルダを選択…')+'</button>');
    $('#tabBrowse').onclick=()=>{close();fallback()};
  }
}
function installStrip(group){
  const rtl=()=>getComputedStyle(group).direction==='rtl';
  const select=i=>guarded(()=>{switchTo(i);focusTab(i)});
  const remove=i=>guarded(()=>{closeTab(i);focusTab(current)});
  // Some touch browsers suppress a compatibility click after drag capture.
  group.addEventListener('touchend',e=>{
    const close=e.target.closest('[data-close-tab]'),p=e.changedTouches[0];
    if(!close||!p||e.touches.length||!e.cancelable||document.elementFromPoint(p.clientX,p.clientY)!==close)return;
    e.preventDefault();remove(+close.dataset.closeTab);
  },{passive:false});
  group.addEventListener('click',e=>{
    const button=e.target.closest('[data-mtab]'),close=e.target.closest('[data-close-tab]');
    if(close)remove(+close.dataset.closeTab);
    else if(button)select(+button.dataset.mtab);
    else if(e.target.closest('#tabAdd'))addMenu(e.target.closest('#tabAdd'));
  });
  group.addEventListener('auxclick',e=>{
    if(e.button!==1)return;
    const chip=e.target.closest('.molChip');
    if(chip){e.preventDefault();remove(+chip.dataset.index)}
  });
  group.addEventListener('keydown',e=>{
    if(e.key==='Escape'&&drag){e.preventDefault();e.stopPropagation();cancelDrag();return}
    const button=e.target.closest('[data-mtab]');
    if(!button||drag||e.ctrlKey||e.altKey||e.metaKey)return;
    const i=+button.dataset.mtab;
    if(e.key==='Delete'){
      e.preventDefault();if(!e.repeat)remove(i);return
    }
    const arrow=e.key==='ArrowRight'?1:e.key==='ArrowLeft'?-1:0;
    if(!arrow&&e.key!=='Home'&&e.key!=='End')return;
    e.preventDefault();e.stopPropagation();
    const target=arrow?i+arrow*(rtl()?-1:1):e.key==='Home'?0:tabs.length-1;
    if(e.shiftKey){
      if(tabs[target])guarded(()=>{reorder(i,target);focusTab(target)});
    }else select((target+tabs.length)%tabs.length);
  });
  function paintDrag(){
    const d=drag;
    if(!d||!d.moving)return;
    const chips=[...group.querySelectorAll('.molChip')];
    if(chips.length!==d.count||!chips[d.from])return cancelDrag();
    const bounds=group.getBoundingClientRect();
    const direction=rtl()?-1:1;
    // Use layout coordinates so the translated source never changes its own
    // drop index, even on an overflowing, right-to-left strip.
    const edge=d.x<bounds.left+28?-1:d.x>bounds.right-28?1:0;
    if(edge)group.scrollLeft+=edge*10;
    let to=0;
    for(const [i,chip] of chips.entries()){
      chip.classList.remove('dropBefore','dropAfter');
      if(i===d.from)continue;
      const r=chip.getBoundingClientRect();
      const offset=direction*(d.x-(r.left+r.right)/2);
      // The label's center is offset by the adjacent close affordance.
      if(offset>(i>d.from?-.23:.23)*r.width)to++;
    }
    d.to=to;
    const source=chips[d.from];
    source.classList.add('dragging');
    source.style.transform='translateX('+(d.x-d.start+group.scrollLeft-d.scroll)+'px)';
    if(to!==d.from)chips[to].classList.add(to<d.from?'dropBefore':'dropAfter');
    d.frame=requestAnimationFrame(paintDrag);
  }
  group.addEventListener('pointerdown',e=>{
    if(e.button===1){e.preventDefault();return}
    const el=e.target.closest('button[data-mtab]');
    if(!el||e.button!==0||!e.isPrimary||tabs.length<2)return;
    cancelDrag();
    drag={group,id:e.pointerId,from:+el.dataset.mtab,count:tabs.length,
      start:e.clientX,x:e.clientX,scroll:group.scrollLeft,moving:false};
  });
  window.addEventListener('pointermove',e=>{
    if(!drag||drag.id!==e.pointerId)return;
    drag.x=e.clientX;
    if(!drag.moving&&Math.abs(drag.start-e.clientX)>5){
      drag.moving=true;group.setPointerCapture(e.pointerId);paintDrag();
    }
  });
  window.addEventListener('pointerup',e=>{
    if(!drag||drag.id!==e.pointerId)return;
    const d=drag;
    if(d.moving){
      cancelAnimationFrame(d.frame);d.x=e.clientX;paintDrag();
      if(!drag)return;
    }
    cancelDrag();
    if(d.moving)guarded(()=>{reorder(d.from,d.to);focusTab(d.to)});
  });
  // Touch first captures on the label, then transfers to its parent strip.
  group.addEventListener('lostpointercapture',e=>{if(e.target===group&&drag?.id===e.pointerId)cancelDrag()});
  window.addEventListener('pointercancel',e=>{if(drag?.id===e.pointerId)cancelDrag()});
  window.addEventListener('blur',cancelDrag);
}
function renderTabs(){
  const work=$('#workbar');
  if(!work)return;
  let group=$('#moleculeTabs');
  if(!group){
    group=document.createElement('div');group.id='moleculeTabs';
    group.setAttribute('role','tablist');
    const style=document.createElement('style');
    style.textContent=`
#moleculeTabs{display:flex;flex:none;gap:4px;background:#f2f4f7;padding:4px 10px;min-width:0;overflow:auto;scrollbar-width:thin;justify-content:flex-start;user-select:none;overscroll-behavior-x:contain}
#moleculeTabs[hidden],.focus #moleculeTabs{display:none}
#moleculeTabs .molChip{position:relative;display:flex;align-items:center;flex:none;max-width:190px;border-radius:7px;isolation:isolate}
#moleculeTabs .molChip.current,#moleculeTabs .molChip:hover{background:#fff}
#moleculeTabs button{font-size:13px;height:30px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis;padding:0 10px;border-radius:7px;color:#434d5c}
#moleculeTabs [data-mtab]{display:block;min-width:48px;max-width:160px;padding-inline:12px 7px;touch-action:pan-y pinch-zoom}
#moleculeTabs button:hover,#moleculeTabs button.on{color:var(--linkcolor);background:transparent}
#moleculeTabs .molClose{display:grid;place-items:center;cursor:pointer;width:22px;height:22px;flex:none;border-radius:5px;margin-inline-end:4px;font:18px/1 system-ui;color:#626c7a;touch-action:manipulation}
#moleculeTabs .molClose:hover{background:#e8ebf0;color:#181e29}
#moleculeTabs .molClose[aria-disabled=true]{opacity:.35;cursor:not-allowed;background:transparent}
#moleculeTabs .molChip.dragging{background:#dde7ff;opacity:.87;pointer-events:none;z-index:2;cursor:grabbing}
#moleculeTabs .molChip:is(.dropBefore,.dropAfter)::after{content:'';position:absolute;top:3px;bottom:3px;width:3px;background:var(--blue);border-radius:3px}
#moleculeTabs .dropBefore::after{inset-inline-start:-3px}
#moleculeTabs .dropAfter::after{inset-inline-end:-3px}
#moleculeTabs #tabAdd{flex:none;position:sticky;inset-inline-end:0;z-index:1;background:#f2f4f7;font:20px/1 system-ui;width:32px;padding:0}
#moleculeTabs #tabAdd:hover{background:#e5e9f1}
#tabMenu{position:fixed;inset:auto;margin:0;padding:5px;border:0;border-radius:10px;background:white;color:#1e2836;box-shadow:0 6px 22px #19222f24;max-width:calc(100vw - 12px);max-height:calc(100dvh - 12px)}
#tabMenu button,#tabFiles button{display:block;width:100%;text-align:start;font-size:14px;color:inherit;padding:10px 14px;overflow-wrap:anywhere;white-space:normal;height:auto;border-radius:6px}
#tabMenu button:is(:hover,:focus-visible),#tabFiles button:is(:hover,:focus-visible){background:#838da326}
:root[data-theme=dark] :is(#tabMenu,#moleculeTabs #tabAdd){background:#242d3b;color:#e3e7ed}
#moleculeTabs button:focus-visible{outline-offset:-3px}
:root[data-theme=dark] #moleculeTabs .molChip:is(.current,:hover,.dragging){background:#313946}
:root[data-theme=dark] #moleculeTabs .molClose{color:#bdc6d3}
:root[data-theme=dark] #moleculeTabs .molClose:hover{background:#44505d}
@media(pointer:coarse){#moleculeTabs .molClose{height:34px;width:31px}#moleculeTabs button{height:38px}}
#toolBody .molDocs{grid-column:1/-1;min-width:0;grid-template-columns:minmax(0,1fr)}
#toolBody .molDocs summary{font-size:13px;cursor:pointer;padding:5px 0}
#toolBody .molDocs output:empty{display:none}
#toolBody .molDocs p{overflow-wrap:anywhere}
`;
    document.head.appendChild(style);work.after(group);installStrip(group);
  }
  group.hidden=false;
  group.setAttribute('aria-label',t('Molecules','分子タブ'));
  const how=t('Drag or Shift + arrow to move. Delete closes a tab.','ドラッグか Shift ＋ 矢印で並べ替え、Delete で閉じます。');
  const html=tabs.map((q,i)=>{
    const phase=q.job?'running':q.failed?'failed':q.result?'done':'idle';
    const label=q.m.name+(q.dirty?t(' · Unsaved',' · 未保存'):'')+(q.job?' · '+t('Calculating','計算中'):q.failed?' · '+q.failed:q.result?' · '+t('Complete','完了'):'');
    const close=q.job?t('Stop the calculation before closing','計算の停止後に閉じられます'):t('Close ','閉じる · ')+q.m.name;
    return '<div class="molChip'+(i===current?' current':'')+'" role="presentation" data-index="'+i+'">'+
      '<button role="tab" data-mtab="'+i+'" data-phase="'+phase+'" aria-selected="'+(i===current)+'" class="'+(i===current?'on':'')+
      '" aria-label="'+esc(label)+'" tabindex="'+(i===current?0:-1)+'" aria-controls="stage" aria-description="'+esc(how)+'" title="'+esc(label+' · '+how)+'">'+tabLabel(q)+'</button>'+
      (tabs.length<2?'':'<span class="molClose" role="button" aria-disabled="'+!!q.job+'" data-close-tab="'+i+'" title="'+esc(close)+'" aria-label="'+esc(close)+'">×</span>')+'</div>';
  }).join('')+'<button id="tabAdd" aria-haspopup="menu" aria-expanded="false" aria-label="'+t('Add molecule','分子を追加')+'" title="'+t('New or open','新規作成・開く')+'">+</button>';
  if(group.dataset.signature!==html){
    const changed=group.querySelector('[aria-selected=true]')?.dataset.mtab!==String(current);
    const focused=group.contains(document.activeElement);
    group.innerHTML=html;group.dataset.signature=html;
    const el=group.children[current];
    if(!drag&&changed&&el)el.scrollIntoView({block:'nearest',inline:'nearest',behavior:'instant'});
    if(!drag&&focused&&!group.hidden)focusTab(current);
    const list=$('#siteTabs');
    if(list&&list.options.length===tabs.length)tabs.forEach((q,i)=>{list.options[i].textContent=(i+1)+' · '+tabText(q)});
  }
}
const tabText=q=>(q.job?'● ':q.failed?'! ':q.result?'✓ ':'')+(q.dirty?'*':'')+q.m.name;
const tabLabel=q=>esc(tabText(q));
function ready(){
  check(!state.busy,t('Let the current calculation finish or stop it first.','実行中の計算を終了してください。'));
}
function switchTo(index){
  if(index===current)return;
  check(!!tabs[index],'Tab unavailable');
  keep();resumeView=null;const q=tabs[index],previous=current;
  loading=true;current=index;
  try{
    openMolecule(q.m,{method:q.method,result:q.result||null,run:false,record:false});
    studio.undo=q.undo||[];studio.redo=q.redo||[];
    studio.wave=q.wave||null;studio.cube=q.cube||null;studio.cubeIso=q.cubeIso;
    if(q.cube&&q.showCube)showStudySurface('cube',q.cubeIso);
    view.selected=q.selected.filter(i=>!!state.m.atoms[i]);
    Object.assign(state,{job:q.job||null,busy:!!q.job,started:q.started||0,progress:q.progress||null,failed:q.failed||''});
    scene.freeze();
    if(q.camera){
      resumeView={...q.camera,name:state.m.name};restoreView();
      if(q.camera.spin&&!view.locked)scene.spin(true);
    }
  }catch(error){current=previous;throw error}
  finally{loading=false}
  refresh();results();displayProgress(state.progress);scene.update();drawTools();stashView();
}
function branch(){
  check(tabs.length<32,'Close a tab before branching.');
  keep();
  const m=clone(state.m);
  m.name=m.name.slice(0,52)+' · '+(tabs.length+1);
  tabs.push({m,doc:{baseline:null},dirty:true,method:state.method,selected:selected(),camera:cameraState(),undo:[],redo:[]});
  switchTo(tabs.length-1);
}
function reorder(from,to){
  check(Number.isInteger(from)&&Number.isInteger(to)&&tabs[from]&&tabs[to],'Tab unavailable');
  if(from===to)return;
  cancelDrag();keep();
  const front=tabs[current],reference=tabs[$('#siteReference')?.value];
  tabs.splice(to,0,tabs.splice(from,1)[0]);
  current=tabs.indexOf(front);
  sync();save();
  // Retain unfinished edits, selected reference, camera and the active job.
  if($('#siteTabs'))$('#siteTabs').value=current;
  const list=$('#siteReference');
  if(list){
    list.innerHTML=tabs.map((tab,i)=>i===current?'':opt(i,(i+1)+' · '+tab.m.name)).join('');
    if(reference)list.value=tabs.indexOf(reference);
  }
}
function confirmClose(doc,name){
  show(t('Unsaved changes','未保存の変更'),'Save',
    '<p>'+esc(name)+t(' has unsaved changes. Save the workspace before closing this tab?',' に未保存の変更があります。閉じる前にワークスペースを保存しますか？')+'</p>'+
    '<div class="bar"><button id="tabCancel">'+t('Cancel','キャンセル')+'</button><button id="tabDiscard">'+t('Discard changes','変更を破棄')+'</button><button id="tabSave" class="primary">'+t('Save and close','保存して閉じる')+'</button></div>');
  const finish=discard=>guarded(()=>{
    const index=tabs.findIndex(q=>q.doc===doc);
    if(index<0)return close();
    close();closeTab(index,discard?doc:null);
  });
  $('#tabCancel').onclick=close;
  $('#tabDiscard').onclick=()=>finish(true);
  $('#tabSave').onclick=async e=>{
    const button=e.currentTarget;
    button.disabled=true;
    try{await actions.bundle();if(panel.open&&button.isConnected)finish(false)}
    catch(err){button.disabled=false;notify(err.message)}
  };
  $('#tabCancel').focus();
}
function closeTab(index=current,approval=null){
  check(Number.isInteger(index)&&tabs[index],'Tab unavailable');
  check(tabs.length>1,t('Keep one molecule open.','最後の分子は開いたままにしてください。'));
  check(!tabs[index].job&&!(index===current&&state.busy),t('Stop this calculation before closing its tab.','このタブの計算を止めてから閉じてください。'));
  cancelDrag();keep();
  const target=tabs[index];
  if(target.dirty&&target.doc!==approval)return confirmClose(target.doc,target.m.name);
  const foreground=index===current;
  const draft=!foreground&&$('#siteTitle')?.value;
  const reference=tabs[$('#siteReference')?.value];
  if(foreground)switchTo(index===tabs.length-1?index-1:index+1);
  const removed=tabs.splice(index,1)[0];
  if(current>index)current--;
  sync();save();
  if(active()){
    if(!foreground&&reference===removed)stopOverlay();
    renderPanel();
    if(!foreground&&draft!==undefined&&$('#siteTitle'))$('#siteTitle').value=draft;
    if(!foreground&&reference&&tabs.includes(reference)&&$('#siteReference'))$('#siteReference').value=tabs.indexOf(reference);
  }
}
function setSelected(ids){
  view.selected=[...new Set(ids)].filter(i=>Number.isInteger(i)&&!!state.m.atoms[i]);
  $('#selection').innerHTML='';
  keep();store.moleculeTabs=serialize();scene.update();if(active())renderPanel();
}
function pick(i){
  if(!active()||state.measure||!$('#dock').offsetWidth)return false;
  const ids=selected();
  setSelected(i==null?[]:ids.includes(i)?ids.filter(k=>k!==i):[...ids,i]);
  return true;
}
function selectConnected(){
  const set=new Set(selected()),links=Builder.prepare(state.m).links;
  for(const i of set)for(const [a,b] of links){
    if(i===a)set.add(b);
    if(i===b)set.add(a);
  }
  setSelected([...set]);
}
function copy(){
  const ids=selected();check(ids.length,'Select atoms to copy.');
  const from=Builder.prepare(state.m),origin=from.atoms[ids[0]],map=new Map(ids.map((n,i)=>[n,i]));
  const part={atoms:ids.map(i=>{
    const a=clone(from.atoms[i]);for(const k of axes)a[k]-=origin[k];return a;
  }),links:from.links.filter(([i,j])=>map.has(i)&&map.has(j)).map(([i,j,k])=>[map.get(i),map.get(j),k])};
  part.sites=ids.map(i=>clone(note(i)));
  clip=part;renderPanel();
}
function edit(fn){
  ready();
  const oldName=state.m.name;
  mutate(m=>{
    const ids=fn(m);
    if(m.sites)m.sites=m.atoms.map((_,i)=>allowedMeta(m.sites[i]));
    return ids;
  });
  if(state.m.name!==oldName){
    state.m.name=oldName;refresh();save();
  }
}
function paste(join=false){
  check(clip,'Copy a selection first.');
  const [atom]=selected();
  check(!join||selected().length===1,'Select one atom to attach the fragment.');
  check(!join||!note(atom).fixed,'Unpin the attachment site before editing.');
  edit(m=>{
    const old=m.atoms.map((a,i)=>[a,note(i)]);
    let n;
    if(join)n=Builder.append(m,clip,atom);
    else{
      n=m.atoms.length;
      const x=Math.max(...m.atoms.map(a=>a.x))+2.8-Math.min(...clip.atoms.map(a=>a.x));
      m.atoms.push(...clip.atoms.map(a=>({...a,x:a.x+x})));
      m.links.push(...clip.links.map(([a,b,k])=>[a+n,b+n,k]));
    }
    m.sites=m.atoms.map((a,i)=>i>=n?clone(clip.sites[i-n]):old.find(([b])=>a===b)?.[1]||{});
    return clip.atoms.map((_,i)=>i+n);
  });
  scene.reset(false);
}
function editMeta(ids,fields){
  ready();
  studio.undo.push({m:clone(state.m),method:state.method,selected:selected()});
  if(studio.undo.length>80)studio.undo.shift();
  studio.redo=[];
  state.m={...state.m,sites:all().map(i=>ids.includes(i)?allowedMeta({...note(i),...fields}):note(i))};
  sync();scene.update();renderPanel();save();
}
function restorePoint(index){
  ready();check(!view.locked,'Unlock the camera first.');
  const point=studio.undo[index];check(point,'Edit unavailable');
  studio.redo.push({m:clone(state.m),method:state.method,selected:selected()});
  studio.redo.push(...studio.undo.splice(index+1).reverse());studio.undo.pop();
  installEdit(point);
}
function optimize(){
  const movable=selected().filter(i=>!note(i).fixed);
  check(movable.length,'Select at least one unpinned atom.');
  const fixed=all().filter(i=>!movable.includes(i));
  if(!fixed.length)return actions.optimize();
  actions.scan();
  view.selected=fixed;
  $('#scanMode').value='fixed';$('#scanMode').dispatchEvent(new Event('change'));
  scene.update();
  panel.addEventListener('close',()=>{if(active())renderPanel()},{once:true});
}
function basis(){
  const ids=selected();check(ids.length,'Choose one or more atoms.');
  const value=$('#siteBasis').value;
  actions.jobsPlanOffline();
  const engine=$('#jobsEngine');if(engine){engine.value='pyscf';engine.dispatchEvent(new Event('change'))}
  const input=$('#jobsPybasisMap');
  check(input,'Open PySCF basis overrides in Jobs.');
  const map=JSON.parse(input.value||'{}');
  const signature=state.m.atoms.map(a=>a.el).join('.');
  const assignments=(store.atomicBasis??={})[signature]??={};
  for(const i of ids){
    if(value){map[i+1]=value;assignments[i+1]=value}
    else{delete map[i+1];delete assignments[i+1]}
  }
  input.value=JSON.stringify(map);input.dispatchEvent(new Event('input',{bubbles:true}));
  for(let p=input.parentElement;p&&p!==panel;p=p.parentElement)if(p.tagName==='DETAILS')p.open=true;
  input.focus();input.scrollIntoView({block:'center'});globalThis.captureConditions?.();save();
}
function guarded(fn){try{fn()}catch(err){notify(err.message)}}
function layers(){
  const region=name=>all().filter(i=>note(i).region===name).map(i=>i+1).join(', ');
  actions.layers();
  $('#layerHigh').value=region('high');
  $('#layerMiddle').value=region('middle');
  $('#layerBonds').value=JSON.stringify(Builder.prepare(state.m).links.map(([a,b])=>[a+1,b+1]));
  $('#layerHigh').dispatchEvent(new Event('input',{bubbles:true}));
}
function swatch(modeValue,label){
  return '<button class="btn'+(mode===modeValue?' active':'')+'" data-mop="mode" data-mode="'+modeValue+'">'+label+'</button>';
}
function button(op,text,disabled=false){
  return '<button class="btn" data-mop="'+op+'" '+(disabled?'disabled':'')+'>'+text+'</button>';
}
function renderPanel(){
  if(!active()||!state.m)return;
  const ids=selected(),n=ids.length,first=note(ids[0]);
  if(mode==='adjust'&&(n<2||n>4))mode='pick';
  const buttons=(...parts)=>'<div class="row">'+parts.join('')+'</div>';
  const options=tabs.map((tab,i)=>opt(i,(i+1)+' · '+tabText(tab))).join('');
  const others=tabs.map((tab,i)=>i===current?'':opt(i,(i+1)+' · '+tab.m.name)).join('');
  const title=t('Molecules','分子タブ');
  const names=ids.map(i=>note(i).name||nameOf(i)).join(', ');
  let change='';
  if(n>=2&&n<=4){
    try{
      const value=Builder.measure(Builder.prepare(state.m),ids);
      const label=['','',t('Distance · Å','距離 · Å'),t('Angle · °','角度 · °'),t('Dihedral · °','二面角 · °')][n];
      change='<label>'+label+'<input type="range" id="siteSlide" min="'+(n===2?.15:n===3?.1:-180)+'" max="'+(n===2?Math.max(5,value*1.5):180)+'" step="'+(n===2?.005:.1)+'" value="'+value+'"></label>'+
        buttons('<input aria-label="'+label+'" id="siteInternal" value="'+value.toFixed(5)+'">',button('internal',t('Apply','反映')))+
        swatch('adjust',t('Drag on model · '+label,'モデル上をドラッグ · '+label));
    }catch{}
  }
  const direct=n===1?buttons(...axes.map(k=>'<label>'+k.toUpperCase()+'<input id="site'+k+'" value="'+state.m.atoms[ids[0]][k]+'"></label>'))+button('xyz',t('Apply coordinates · Å','座標を反映 · Å')):'';
  const history=studio.undo.map((s,i)=>opt(i,(i+1)+' · '+s.m.name+' · '+Molecule.formula(s.m.atoms))).reverse().join('');
  const oldScroll=toolBody.scrollTop;
  const expanded=[...toolBody.querySelectorAll('.molDocs details[open]')].map(x=>x.id);
  toolBody.innerHTML='<div class="molDocs toolStack">'+
    toolGroup(title,'<select aria-label="'+title+'" id="siteTabs">'+options+'</select>')+
    buttons(button('branch',t('Branch','分岐')),button('import',t('Open…','開く…')),button('close',t('Close','閉じる'),tabs.length<2))+
    buttons('<input id="siteTitle" maxlength="64" aria-label="'+t('Tab title','タブ名')+'" value="'+esc(state.m.name)+'">',button('rename',t('Rename','名前を変更')))+
    (others?buttons('<select id="siteReference" aria-label="Reference molecule">'+others+'</select>',button('overlay',t('Overlay','重ね合わせ')))+'<output id="siteRMS"></output>':'')+
    toolGroup(t('Selection','選択')+' · '+n,buttons(swatch('pick',t('Pick','指定')),swatch('box',t('Box','矩形')),swatch('lasso',t('Lasso','投げ縄')),swatch('move',t('Move','移動'))),
      n?esc(names):t('Click atoms on the model or drag a selection.','原子をクリック、または範囲を選択します。'))+
    buttons(button('all',t('All','すべて')),button('connected',t('Connected','連結部分'),!n),button('clear',t('Clear','解除')),button('copy',t('Copy','コピー'),!n))+
    (mode==='move'?'<p>'+t('Drag to move. Shift-drag to rotate about the selection center.','ドラッグで移動。Shift＋ドラッグで選択部の中心を軸に回転。')+'</p>':'')+
    '<details id="siteDiagram"><summary>'+t('Linked 2D structure','連動する2D構造')+'</summary><div id="siteGraph"></div></details>'+
    (clip?buttons(button('paste',t('Paste','貼り付け')+' · '+clip.atoms.length),button('join',t('Attach','結合して追加'),n!==1)):'')+
    (n===2?buttons('<select aria-label="Bond" id="siteOrder">'+opt(0,t('None','なし'))+opt(1,t('Single','単結合'))+opt(2,t('Double','二重結合'))+opt(3,t('Triple','三重結合'))+'</select>',button('bond',t('Set bond','結合を設定'))):'')+
    (n?direct+change+buttons('<select id="siteElement" aria-label="Element">'+Molecule.elements.slice(1).map(el=>opt(el,el)).join('')+'</select>',button('replace',t('Replace','一括置換')))+
      buttons(button('pin',ids.every(i=>note(i).fixed)?t('Unpin','固定解除'):t('Pin','固定')),button('optimize',t('Optimize selection…','選択を最適化…')))+
      '<details id="siteProps"><summary>'+t('Name, color & size','名前・色・大きさ')+'</summary><div class="toolStack">'+
      field(t('Label','名前'),'siteName',first.name||'','text','maxlength="64"')+
      field(t('Theory label · annotation','理論レベルのメモ'),'siteLevel',first.level||'','text','maxlength="64"')+
      buttons(field(t('Color','色'),'siteColor',first.color||Molecule.color(state.m.atoms[ids[0]].el),'color'),
        field(t('Radius ×','半径 ×'),'siteRadius',first.radius||1,'number','min=".25" max="3" step=".05"'))+
      buttons(button('set',t('Apply','反映')),button('reset',t('Reset','リセット')))+'</div></details>'+
      '<details id="siteCalc"><summary>'+t('Basis & theory regions','基底関数と計算領域')+'</summary><div class="toolStack">'+
      buttons('<select id="siteBasis" aria-label="Basis">'+opt('',t('Inherit','全体設定'))+Object.entries(globalThis.PySCFOptions?.bases||{}).map(([k,v])=>opt(k,v)).join('')+'</select>',button('basis',t('Set in Jobs…','ジョブへ…')))+
      buttons('<select id="siteRegion" aria-label="Layer">'+opt('low','Low')+opt('middle','Middle')+opt('high','High')+'</select>',button('region',t('Assign','割り当て')))+
      button('layers',t('Configure theory levels…','各領域の理論レベルを設定…'))+'</div></details>':'')+
    (all().some(i=>note(i).fixed)?buttons(button('pinned',t('Pinned atoms','固定原子')+' · '+all().filter(i=>note(i).fixed).map(nameOf).join(', '))):'')+
    (history?toolGroup(t('Edit history','編集履歴'),buttons('<select aria-label="Edit history" id="siteHistory">'+history+'</select>',button('back',t('Restore','復元')))):'')+
    buttons(button('undo',t('Undo','元に戻す'),!studio.undo.length),button('redo',t('Redo','やり直す'),!studio.redo.length))+
    buttons(button('formula',t('2D editor','2D 編集')),button('sheet',t('Sheet','座標表')))+
    '</div>';
  $('#siteTabs').value=current;$('#siteTabs').onchange=e=>guarded(()=>switchTo(+e.target.value));
  if(n){
    $('#siteElement').value=state.m.atoms[ids[0]].el;
    $('#siteRegion').value=first.region||'low';
    const old=store.atomicBasis?.[state.m.atoms.map(a=>a.el).join('.')]?.[ids[0]+1];
    if(old&&Object.hasOwn(globalThis.PySCFOptions?.bases||{},old))$('#siteBasis').value=old;
  }
  if(n===2)$('#siteOrder').value=Builder.prepare(state.m).links.find(([a,b])=>ids.includes(a)&&ids.includes(b))?.[2]||0;
  $('#siteDiagram').ontoggle=e=>{if(e.target.isConnected&&e.target.open)drawDiagram()};
  for(const id of expanded){const d=document.getElementById(id);if(d)d.open=true}
  toolBody.scrollTop=oldScroll;
  const box=toolBody.querySelector('.molDocs');
  box.onclick=e=>{const b=e.target.closest('[data-mop]');if(b)guarded(()=>operate(b.dataset.mop,b))};
  const slider=$('#siteSlide');
  if(slider){
    slider.oninput=()=>guarded(()=>{
      $('#siteInternal').value=slider.value;
      const m=Builder.prepare(state.m);Builder.adjust(m,ids,+slider.value);
      ensurePins(m);view.atoms=m.atoms;scene.update();
    });
    slider.onchange=()=>{previewOff();guarded(()=>operate('internal'))};
    slider.onpointercancel=previewOff;
  }
}
function previewOff(){view.atoms=state.m.atoms;scene.update()}
function ensurePins(m){
  check(all().every(i=>!note(i).fixed||Molecule.distance(state.m.atoms[i],m.atoms[i])<1e-8),'Unpin the affected atoms first.');
}
function operate(op,b){
  const ids=selected(),movable=ids.filter(i=>!note(i).fixed);
  switch(op){
    case 'mode':mode=b.dataset.mode;return renderPanel();
    case 'branch':return branch();
    case 'close':return closeTab();
    case 'import':return actions.import();
    case 'rename':{
      const title=cleanTitle($('#siteTitle').value);check(title,'Enter a title.');
      state.m={...state.m,name:title};refresh();renderPanel();save();return;
    }
    case 'all':return setSelected(all());
    case 'connected':return selectConnected();
    case 'clear':return setSelected([]);
    case 'copy':return copy();
    case 'paste':return paste();
    case 'join':return paste(true);
    case 'bond':return edit(m=>{Builder.bond(m,...ids,+$('#siteOrder').value);return ids});
    case 'pin':return editMeta(ids,{fixed:!ids.every(i=>note(i).fixed)});
    case 'pinned':return setSelected(all().filter(i=>note(i).fixed));
    case 'replace':{
      const el=$('#siteElement').value;
      check(movable.length===ids.length,'Unpin the selected atoms first.');
      return edit(m=>{for(const i of ids){m.atoms[i].el=el;delete m.atoms[i].mass}return ids});
    }
    case 'xyz':{
      const i=ids[0];check(!note(i).fixed,'Unpin the selected atom first.');
      return edit(m=>{for(const k of axes)m.atoms[i][k]=CellMath.value($('#site'+k).value,m.atoms[i][k]);return ids});
    }
    case 'internal':return edit(m=>{Builder.adjust(m,ids,CellMath.value($('#siteInternal').value,Builder.measure(m,ids)));ensurePins(m);return ids});
    case 'set':{
      const radius=$('#siteRadius').valueAsNumber;check(radius>=.25&&radius<=3,'Choose a radius from 0.25 to 3.');
      return editMeta(ids,{name:$('#siteName').value.trim(),color:$('#siteColor').value,radius,level:$('#siteLevel').value.trim()});
    }
    case 'reset':return editMeta(ids,{name:'',color:null,radius:null,level:''});
    case 'basis':return basis();
    case 'region':return editMeta(ids,{region:$('#siteRegion').value});
    case 'layers':return layers();
    case 'optimize':return optimize();
    case 'back':return restorePoint(+$('#siteHistory').value);
    case 'undo':return actions.undoEdit();
    case 'redo':return actions.redoEdit();
    case 'overlay':return overlay(+$('#siteReference').value);
    case 'formula':actions.formula();$('#formulaCurrent')?.click();return;
    case 'sheet':return actions.sheet();
  }
}
function drawDiagram(){
  const root=$('#siteGraph');
  try{
    // Keep hydrogens and the original order. Diagram selection always maps to the same 3D indices.
    const prepared=Builder.prepare(state.m);
    check(prepared.atoms.length<=48,'Diagram limit');
    const graph=Formula.layout({atoms:prepared.atoms.map((a,i)=>({el:a.el,charge:prepared.formalCharges?.[i]||0})),links:prepared.links});
    for(const atom of graph.atoms){atom.x*=68;atom.y*=68}
    const bounds=Drawing.bbox(graph);
    const highlights=selected().map(i=>{
      const a=graph.atoms[i];
      return '<circle opacity=".2" fill="var(--blue)" r="19" data-linked="'+i+'" cx="'+a.x+'" cy="'+a.y+'"/>';
    }).join('');
    root.innerHTML='<svg role="group" aria-label="2D" style="width:100%;height:178px;border-radius:6px;background:white;cursor:pointer" viewBox="'+bounds.join(' ')+'">'+
      Drawing.art(graph,{explicit:true,interactive:true,hydrogen:false})+'<g pointer-events="none">'+highlights+'</g></svg>';
    for(const el of root.querySelectorAll('[data-node],[data-link]')){
      const i=+el.dataset.node,isAtom=Number.isInteger(i);
      el.setAttribute('role','button');el.setAttribute('tabindex','0');
      el.setAttribute('aria-label',isAtom?nameOf(i):graph.links[+el.dataset.link].slice(0,2).map(nameOf).join('–'));
      if(isAtom)el.setAttribute('aria-pressed',String(selected().includes(i)));
      const choose=()=>isAtom?pick(i):setSelected(graph.links[+el.dataset.link].slice(0,2));
      el.onclick=choose;
      el.onkeydown=e=>{if(['Enter',' '].includes(e.key)){e.preventDefault();e.stopPropagation();choose()}};
    }
  }catch{
    root.textContent=t('No 2D layout for this connectivity. Use the model or coordinate sheet.','この結合構成には2Dレイアウトを作成できません。3D表示または座標表を使用してください。');
  }
}
function project(a){
  const [x,y,z]=axes.map((k,i)=>a[k]-view.center[i]),{cx,cy,scale}=view.viewport,m=view.m;
  return [cx+scale*(x*m[0]+y*m[1]+z*m[2]),cy-scale*(x*m[3]+y*m[4]+z*m[5])];
}
// Horn's proper rotation. Diagonalize the four-dimensional symmetric matrix with Jacobi sweeps.
function superpose(fixed,moving){
  check(fixed.length===moving.length&&fixed.every((a,i)=>a.el===moving[i].el),
    t('Match the element order and atom count.','原子数と元素の順序を揃えてください。'));
  const center=a=>axes.map(k=>a.reduce((s,p)=>s+p[k],0)/a.length);
  const ca=center(fixed),cb=center(moving);
  const [[xx,xy,xz],[yx,yy,yz],[zx,zy,zz]]=axes.map((a,i)=>axes.map((b,j)=>
    moving.reduce((s,p,k)=>s+(p[a]-cb[i])*(fixed[k][b]-ca[j]),0)));
  const matrix=[[xx+yy+zz,yz-zy,zx-xz,xy-yx],[yz-zy,xx-yy-zz,xy+yx,zx+xz],
    [zx-xz,xy+yx,yy-zz-xx,yz+zy],[xy-yx,zx+xz,yz+zy,zz-xx-yy]];
  const V=matrix.map((r,i)=>r.map((_,j)=>+(i===j)));
  for(let sweep=0;sweep<24;sweep++){
    for(let i=0;i<3;i++)for(let j=i+1;j<4;j++){
      if(Math.abs(matrix[i][j])<1e-13)continue;
      const angle=.5*Math.atan2(2*matrix[i][j],matrix[j][j]-matrix[i][i]);
      const c=Math.cos(angle),s=Math.sin(angle);
      const mix=(x,y)=>[c*x-s*y,s*x+c*y];
      for(const r of [...matrix,...V])[r[i],r[j]]=mix(r[i],r[j]);
      for(let k=0;k<4;k++)[matrix[i][k],matrix[j][k]]=mix(matrix[i][k],matrix[j][k]);
    }
  }
  const column=matrix.reduce((best,r,i)=>r[i]>matrix[best][best]?i:best,0);
  const [w,x,y,z]=V.map(r=>r[column]);
  const R=[[1-2*(y*y+z*z),2*(x*y-z*w),2*(z*x+y*w)],
    [2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],
    [2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)]];
  const atoms=moving.map(a=>Object.fromEntries(axes.map((k,i)=>[k,ca[i]+R[i].reduce((s,r,j)=>s+r*(a[axes[j]]-cb[j]),0)])));
  const rmsd=Math.sqrt(atoms.reduce((s,a,i)=>s+Molecule.distance(a,fixed[i])**2,0)/atoms.length);
  return {atoms,rmsd};
}
function stopOverlay(){
  cancelAnimationFrame(overlayFrame);overlayFrame=0;
  $('#siteOverlay')?.remove();
  if($('#siteRMS'))$('#siteRMS').textContent='';
}
function overlay(index){
  if(overlayFrame)return stopOverlay();
  const ref=Builder.prepare(tabs[index].m),{atoms,rmsd}=superpose(state.m.atoms,ref.atoms);
  const mask=document.createElement('canvas');
  mask.id='siteOverlay';mask.style.cssText='position:absolute;inset:0;width:100%;height:100%;pointer-events:none';
  stage.appendChild(mask);
  let prior='';
  function redraw(){
    if(!active()||!$('#dock').offsetWidth||!$('#siteRMS'))return stopOverlay();
    $('#siteRMS').textContent=ref.name+' · RMSD '+rmsd.toFixed(5)+' Å';
    const key=JSON.stringify([view.m,view.viewport,view.center]);
    if(prior!==key){
      prior=key;
      const dpr=Math.min(devicePixelRatio,2);
      mask.width=canvas.clientWidth*dpr;mask.height=canvas.clientHeight*dpr;
      const ctx=mask.getContext('2d'),points=atoms.map(project);
      ctx.scale(dpr,dpr);ctx.fillStyle=ctx.strokeStyle=store.accent||'#175cfa';ctx.lineWidth=4;
      ctx.globalAlpha=.64;
      for(const [i,j] of ref.links){ctx.beginPath();ctx.moveTo(...points[i]);ctx.lineTo(...points[j]);ctx.stroke()}
      for(const p of points){ctx.beginPath();ctx.arc(...p,Math.max(3,view.viewport.scale*.10),0,2*Math.PI);ctx.fill()}
    }
    overlayFrame=requestAnimationFrame(redraw);
  }
  redraw();
}
function contains(points,[x,y]){
  let inside=false;
  for(let i=0,j=points.length-1;i<points.length;j=i++){
    const [a,b]=points[i],[c,d]=points[j];
    if((b>y)!==(d>y)&&x<(c-a)*(y-b)/(d-b)+a)inside=!inside;
  }
  return inside;
}
function point(e){
  const r=canvas.getBoundingClientRect();return [e.clientX-r.left,e.clientY-r.top];
}
function begin(e){
  if(gesture||!active()||mode==='pick'||e.button!==0||view.locked||state.busy||!$('#dock').offsetWidth)return;
  if(mode==='move'&&!selected().length)return;
  if(mode==='move'&&selected().every(i=>note(i).fixed)){
    notify(t('Unpin an atom to move it.','移動する原子の固定を解除してください。'));return;
  }
  if(mode==='adjust'&&!$('#siteSlide'))return;
  e.preventDefault();e.stopImmediatePropagation();scene.freeze();canvas.setPointerCapture(e.pointerId);
  const mask=document.createElement('canvas');
  mask.width=canvas.clientWidth;mask.height=canvas.clientHeight;
  mask.style.cssText='position:absolute;inset:0;pointer-events:none;width:100%;height:100%';
  stage.appendChild(mask);gesture={mask,id:e.pointerId,start:point(e),points:[point(e)],mode,
    initial:mode==='adjust'?Builder.measure(Builder.prepare(state.m),selected()):null,ids:selected(),rotate:e.shiftKey};
}
function transform(atoms,g){
  const ids=g.ids.filter(i=>!note(i).fixed);
  if(!g.rotate){
    for(const i of ids)axes.forEach((k,j)=>atoms[i][k]+=g.delta[j]);
    return;
  }
  const center=axes.map(k=>ids.reduce((s,i)=>s+atoms[i][k],0)/ids.length);
  const N=view.m.slice(6,9),c=Math.cos(g.angle),s=Math.sin(g.angle);
  for(const i of ids){
    const p=axes.map((k,j)=>atoms[i][k]-center[j]);
    const dot=p.reduce((sum,v,j)=>sum+v*N[j],0);
    axes.forEach((k,j)=>{
      const a=(j+1)%3,b=(j+2)%3;
      atoms[i][k]=center[j]+c*p[j]+s*(N[a]*p[b]-N[b]*p[a])+(1-c)*dot*N[j];
    });
  }
}
function progress(e){
  if(!gesture||gesture.id!==e.pointerId)return;
  e.preventDefault();e.stopImmediatePropagation();
  const g=gesture,p=point(e),[x,y]=g.start;
  if(g.mode==='adjust'){
    const n=g.ids.length,delta=(p[0]-x+.5*(y-p[1]))*(n===2?.008:.5);
    const next=g.initial+delta;
    g.value=n===2?Math.min(100,Math.max(.15,next)):n===3?Math.min(180,Math.max(.1,next)):
      ((next+180)%360+360)%360-180;
    try{
      const m=Builder.prepare(state.m);
      Builder.adjust(m,g.ids,g.value);ensurePins(m);
      $('#siteInternal').value=g.value.toFixed(5);
      $('#siteSlide').value=g.value;
      view.atoms=m.atoms;g.error=null;scene.update();
    }catch(error){g.error=error}
    return;
  }
  if(g.mode==='move'){
    const dx=p[0]-x,dy=p[1]-y;
    g.delta=axes.map((_,i)=>(dx*view.m[i]-dy*view.m[i+3])/view.viewport.scale);
    g.angle=(dx-dy*.5)*Math.PI/180;
    const atoms=clone(state.m.atoms);
    transform(atoms,g);
    view.atoms=atoms;scene.update();return;
  }
  if(g.mode==='box')g.points=[g.start,[p[0],y],p,[x,p[1]]];
  else g.points.push(p);
  const ctx=g.mask.getContext('2d');
  ctx.clearRect(0,0,g.mask.width,g.mask.height);ctx.beginPath();ctx.moveTo(...g.start);
  for(const v of g.points)ctx.lineTo(...v);
  ctx.closePath();ctx.fillStyle=store.accent||'#175cfa';ctx.globalAlpha=.2;ctx.fill();
}
function finish(e){
  if(!gesture||e.pointerId!==gesture.id)return;
  if(e.type==='pointerup')progress(e);
  const g=gesture;gesture=null;g.mask.remove();
  e.stopImmediatePropagation();
  if(['move','adjust'].includes(g.mode))previewOff();
  if(e.type!=='pointerup'){if(active())renderPanel();return}
  guarded(()=>{
    if(g.mode==='adjust'){
      try{
        if(g.error)throw g.error;
        if(Math.abs(g.value-g.initial)>1e-6)edit(m=>{Builder.adjust(m,g.ids,g.value);ensurePins(m);return g.ids});
      }finally{renderPanel()}
    }else if(g.mode==='move'){
      const ids=selected();
      if(!g.delta||Math.hypot(...g.delta)<1e-5)return;
      edit(m=>{transform(m.atoms,g);return ids});
    }else{
      const found=all().filter(i=>contains(g.points,project(state.m.atoms[i])));
      setSelected(e.shiftKey?[...selected(),...found]:found);
    }
  });
}
function open(){
  if(state.measure)measure(false);
  switchTool('molecules');
  sync();renderPanel();
}
canvas.addEventListener('pointerdown',begin,true);canvas.addEventListener('pointermove',progress,true);
for(const event of ['pointerup','pointercancel','lostpointercapture'])canvas.addEventListener(event,finish,true);
document.addEventListener('keydown',e=>{
  if(!active()||panel.open||inspector.open||e.repeat||!(e.ctrlKey||e.metaKey)||e.altKey||
    e.target.closest?.('input,textarea,select,[contenteditable]')||window.getSelection()?.toString())return;
  const command={c:copy,v:paste,a:()=>setSelected(all()),z:e.shiftKey?actions.redoEdit:actions.undoEdit,y:actions.redoEdit}[e.key.toLowerCase()];
  if(command){e.preventDefault();guarded(()=>command())}
});
globalThis.MoleculeTabs=Object.freeze({open,showResult,beforeLoad,sync,snapshot,restore,panel:renderPanel,pick,branch,switchTo,reorder,closeTab,saved,markNew,copy,paste,select:setSelected,superpose,tracks,updateJob,status});
actions.molecules=open;
})();
