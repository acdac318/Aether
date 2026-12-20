// Rolling recovery is separate from the portable export. Never include session credentials or the version list.
;(()=>{
'use strict';
const MiB=1024**2, options=[0,5,12,24,50], maxFiles=16, inlineLimit=8*MiB;
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const check=(ok,m='Invalid workspace data.')=>{if(!ok)throw Error(m)};
const validName=s=>typeof s==='string'&&s.trim()&&s.length<=128&&!/[\x00-\x1f\x7f]/.test(s);
const hex=b=>Array.from(new Uint8Array(b),x=>x.toString(16).padStart(2,'0')).join('');
const hash=async b=>hex(await crypto.subtle.digest('SHA-256',await b.arrayBuffer()));
const size=n=>n<1024?n+' B':n<MiB?(n/1024).toFixed(1)+' KiB':(n/MiB).toFixed(2)+' MiB';
const engine=()=>globalThis.studyAPI?.ready()&&location.origin==='http://127.0.0.1:4317';
let projectProfile=null,files=[],notes='',keep=12,timer,dirty=false,locked=false,lastError='',initialized=false;
const title=()=>store.title==='マイプロジェクト'?state.m.name:store.title;
const digestPattern=/^[0-9a-f]{64}$/;
async function fingerprint(file){
  if(file.size<=32*MiB)return hash(file);
  // Streaming-friendly identity for large external artifacts. Label explicitly as a tree hash.
  const hashes=[];
  for(let start=0;start<file.size;start+=8*MiB){
    hashes.push(await crypto.subtle.digest('SHA-256',await file.slice(start,start+8*MiB).arrayBuffer()));
  }
  return hash(new Blob(hashes));
}
async function base64(blob){
  const bytes=new Uint8Array(await blob.arrayBuffer()),chunks=[];
  for(let i=0;i<bytes.length;i+=24576)chunks.push(btoa(String.fromCharCode(...bytes.subarray(i,i+24576))));
  return chunks.join('');
}
function binary(text){
  check(typeof text==='string'&&text.length<23*MiB&&text.length%4===0);
  const chunks=[];
  for(let i=0;i<text.length;i+=32768){
    const block=atob(text.slice(i,i+32768)),arr=new Uint8Array(block.length);
    for(let j=0;j<block.length;j++)arr[j]=block.charCodeAt(j);
    chunks.push(arr);
  }
  return new Blob(chunks,{type:'application/octet-stream'});
}
function attachmentName(s){
  return validName(s)&&!/[/\\:*?"<>|\u202A-\u202E\u2066-\u2069]/u.test(s)&&
    /^[^.].*\.(?:chk|gbw|fchk|fch|h5|hdf5|npz|npy|wfn|wfx|molden|molden\.input|cube|cub|inp|gjf|com|out|log|xyz|trj|traj|sdf|csv|dat|json|md|txt|png|jpe?g|pdf)$/i.test(s);
}
function localResult(result,p){
  if(!result||result.format||p.method==='custom')return;
  const {elapsed,method,reused,environment,...raw}=result;
  const r=JSON.parse(JSON.stringify(raw,(_,v)=>ArrayBuffer.isView(v)?Array.from(v):v));
  try{if(BrowserReuse.valid(r,{...p,basisSet:p.basisSet||'sto-3g',multiplicity:p.multiplicity||1}))return r}catch{}
}
function snapshot({privateData=false,name=title(),environment=false,recovery=false}={}){
  const data=bundleSnapshot();
  data.workspace={format:'aether.workspace.v1',title:cleanTitle(name)||'Aether',
    mode:['structure','charge','orbital'].includes(view.mode)?view.mode:'structure',mo:state.mo,iso:state.iso};
  const result=localResult(state.result,data.project);
  if(result)data.localResult=result;
  if(environment)data.workspace.environment=AetherLab.capture(cleanTitle(name)||'Aether');
  if(privateData){
    if(recovery&&!environment&&projectProfile)data.workspace.environment=projectProfile;
    if(notes)data.workspace.notes=notes;
    if(store.researchLinks?.length)data.workspace.researchLinks=AetherRecords.valid(store.researchLinks);
    if(files.length)data.workspace.files=files.map(f=>({...f}));
  }
  return data;
}
async function validate(data){
  const w=data.workspace||{format:'aether.workspace.v1',title:data.project.name||'Imported'};
  check(w.format==='aether.workspace.v1'&&validName(w.title)&&
    (w.notes===undefined||typeof w.notes==='string'&&w.notes.length<=32768)&&
    (w.files===undefined||Array.isArray(w.files)&&w.files.length<=maxFiles));
  let total=0;
  const entries=[];
  for(const f of w.files||[]){
    check(f&&attachmentName(f.name)&&Number.isSafeInteger(f.size)&&f.size>0&&f.size<=1024**4&&
      typeof f.digest==='string'&&digestPattern.test(f.digest)&&['external','inline'].includes(f.mode)&&
      f.hash===(f.size>32*MiB?'sha256-tree-8m':'sha256')&&
      !entries.some(x=>x.name.toLowerCase()===f.name.toLowerCase()),'Invalid attachment.');
    const entry={name:f.name,size:f.size,digest:f.digest,hash:f.hash,mode:f.mode};
    if(f.mode==='inline'){
      total+=f.size;
      check(total<=inlineLimit&&typeof f.data==='string'&&f.data.length===4*Math.ceil(f.size/3),'Invalid attachment size.');
      const blob=binary(f.data);
      check(blob.size===f.size&&await hash(blob)===f.digest,'Attachment checksum mismatch.');
      entry.data=f.data;
    }else check(f.data===undefined);
    entries.push(entry);
  }
  const result=localResult(data.localResult,data.project);
  if(data.localResult)check(result&&!data.result&&!data.project.wave,'Invalid stored single-point result.');
  return {environment:w.environment===undefined?null:AetherProfile.parse(w.environment),title:cleanTitle(w.title),notes:w.notes||'',researchLinks:w.researchLinks?AetherRecords.valid(w.researchLinks):[],files:entries,result,mode:w.mode,mo:w.mo,iso:w.iso};
}
function accept(w){
  if(!w)return;
  // Loading a project never changes the active plug-ins or grants.
  projectProfile=w.environment||null;
  files=w.files;notes=w.notes;store.researchLinks=w.researchLinks||[];store.title=w.title;
  if(w.mode==='charge'&&state.result?.charges?.length)setMode('charge');
  if(w.mode==='orbital'&&state.result?.basis){
    if([.035,.05,.075,.1,.15,.2].includes(w.iso))state.iso=w.iso;
    setMode('orbital');
    if(Number.isInteger(w.mo)&&w.mo!==state.mo&&w.mo>=0&&w.mo<state.result.orbitals.length){
      $('#mo').value=String(w.mo);sampleGrid();
    }
  }
}
function local(m){
  return new Promise((resolve,reject)=>{
    const request=indexedDB.open('aether.workspace-versions.v1',1);
    const fail=()=>reject(Error(t('Version storage unavailable or full. Download a copy.','履歴を保存できません。ファイルをダウンロードしてください。')));
    request.onupgradeneeded=()=>{
      request.result.createObjectStore('items',{keyPath:'id'});
      request.result.createObjectStore('meta');
    };
    request.onerror=request.onblocked=fail;
    request.onsuccess=()=>{
      const db=request.result;
      const tx=db.transaction(['items','meta'],['list','open'].includes(m.op)?'readonly':'readwrite');
      const table=tx.objectStore('items'), settings=tx.objectStore('meta');
      let result;
      tx.onerror=tx.onabort=fail;
      tx.oncomplete=()=>resolve(result);
      db.close();
      if(m.op==='open'){
        const request=table.get(m.id);
        request.onsuccess=()=>{result=request.result};
        return;
      }
      const pref=settings.get('keep'),rows=table.getAll();
      rows.onsuccess=()=>{
        const limit=m.op==='keep'?m.keep:pref.result??12;
        if(m.op==='keep')settings.put(limit,'keep');
        let items=rows.result.sort((a,b)=>b.time-a.time);
        if(m.op==='drop'){
          table.delete(m.id);items=items.filter(x=>x.id!==m.id);
        }
        if(m.op==='save'&&(m.pinned||limit&&items[0]?.digest!==m.digest)){
          const item={id:hex(crypto.getRandomValues(new Uint8Array(16))),time:Date.now(),size:m.blob.size,
            title:m.title,pinned:m.pinned,digest:m.digest,blob:m.blob};
          table.add(item);items.unshift(item);
          let count=0,bytes=0;
          items=items.filter(x=>{
            if(x.pinned||++count<=limit&&(bytes+=x.size)<=64*MiB)return true;
            table.delete(x.id);return false;
          });
          if(items.length>256||items.reduce((n,x)=>n+x.size,0)>256*MiB){tx.abort();return}
        }
        result={keep:limit,items:items.map(({blob,...x})=>x)};
      };
    };
  });
}
async function api(message){
  check(!linkSession,t('Temporary links have no local history.','一時リンクでは履歴を保存しません。'));
  if(!engine())return local(message);
  const token=sessionStorage.getItem('aether:job-session');
  check(/^[0-9a-f]{64}$/.test(token||''),'Reopen the private desktop session.');
  const {blob,...body}=message;
  if(blob)body.data=await base64(blob);
  const res=await fetch('/api/versions',{method:'POST',redirect:'error',credentials:'omit',
    headers:{'Content-Type':'application/json','X-Aether-Session':token},body:JSON.stringify(body)});
  const response=await res.json();
  check(res.ok&&!response.error,response.error||'Private version storage unavailable.');
  if(message.op==='open')return {blob:binary(response.data),digest:response.digest};
  return response;
}
async function readVersion(entry){
  const data=await api({op:'open',id:entry.id});
  check(data?.digest===entry.digest&&await hash(data.blob)===entry.digest,'Recovery checksum mismatch.');
  return data.blob;
}
async function record(name,pinned=false){
  const data=snapshot({privateData:true,recovery:true});
  // Do not request any live research log in the background.
  if(store.offlineStudy)data.study=store.offlineStudy;
  const {blob}=await Pack.encode(data),digest=await hash(blob);
  const res=await api({op:'save',title:cleanTitle(name)||data.workspace.title,pinned,digest,blob});
  lastError='';keep=res.keep;
  return blob;
}
function report(e){
  lastError=e.message;
  if($('#vWarning'))$('#vWarning').textContent=lastError;
  $('#saved').title=lastError;
}
function schedule(){
  if(!initialized||!keep||linkSession||!state.m)return;
  dirty=true;clearTimeout(timer);
  timer=setTimeout(flush,2400);
}
async function flush(){
  if(!dirty||!keep||!state.m)return;
  if(state.busy||locked){schedule();return}
  dirty=false;locked=true;
  try{await record(title());if($('#versionList'))await historyList()}catch(e){report(e)}finally{locked=false}
}
async function beforeImport(){
  if(linkSession||!keep||!state.m||locked)return;
  try{await record(t('Before import','読み込み前')+' · '+title())}
  catch(e){report(e)}
}
async function init(){
  if(linkSession||initialized)return;
  initialized=true;
  try{
    const current=await api({op:'list'});
    keep=current.keep;
    if(current.theme)restoreAppearance(current.theme);
    const previous=current.items[0];
    if(previous&&$('#formula')){
      const review=actionButton(t('Review last workspace','前回の作業を確認'),()=>actions.versions(),'chip','versionResume');
      review.title=previous.title+' · '+new Date(previous.time).toLocaleString();
      $('#formula').after(review);
    }
  }catch(e){report(e)}
  new MutationObserver(schedule).observe($('#saved'),{childList:true});
  for(const event of ['pointerup','wheel'])$('#scene').addEventListener(event,schedule,{passive:true});
  document.addEventListener('visibilitychange',()=>{if(document.hidden)flush()});
  window.addEventListener('pagehide',flush);
}
if(document.readyState==='complete')init();else window.addEventListener('load',init,{once:true});
globalThis.AetherVersions=Object.freeze({snapshot,validate,accept,environment:()=>structuredClone(projectProfile),beforeImport,appearance:async theme=>{if(engine()&&!linkSession)await api({op:'appearance',theme})},hasPrivate:()=>!!notes||!!files.length||!!store.researchLinks?.length});

function guarded(action){
  return async event=>{
    const button=event.currentTarget;
    button.disabled=true;
    try{await action(event)}catch(e){notify(e.message)}
    finally{button.disabled=false}
  };
}
function actionButton(label,fn,kind='btn',id=''){
  const button=document.createElement('button');
  button.textContent=label;button.className=kind;if(id)button.id=id;
  button.onclick=guarded(fn);return button;
}
function confirmAction(button,fn){
  const old=button.textContent;
  button.textContent=t('Confirm','確定する');
  button.classList.add('primary');
  const cancel=()=>{button.textContent=old;button.classList.remove('primary');button.onclick=first};
  const first=button.onclick, timer=setTimeout(cancel,9000);
  button.onclick=guarded(async()=>{clearTimeout(timer);cancel();await fn()});
}
function attachments(){
  const region=$('#versionFiles');
  if(!region)return;
  region.replaceChildren();
  files.forEach(f=>{
    const row=document.createElement('div');row.className='row between';
    const item=document.createElement('div');
    item.style.cssText='flex:1;min-width:0;overflow-wrap:anywhere;padding:8px 0';
    const label=f.mode==='inline'?t('Embedded','内蔵'):t('External','外部');
    item.innerHTML='<b>'+esc(f.name)+'</b><br><small>'+label+' · '+size(f.size)+' · '+f.hash+' '+f.digest.slice(0,14)+'…</small>';
    item.title=f.digest;row.append(item);
    if(f.mode==='inline'){
      row.append(actionButton(t('Extract','取り出す'),()=>{
        // Never execute or open an attachment, especially .com and input files.
        download(f.name+'.aether-data',binary(f.data));
      },'btn'));
    }else{
      const picker=document.createElement('input');picker.type='file';picker.hidden=true;
      picker.onchange=guarded(async()=>{
        const file=picker.files[0];
        if(!file)return;
        check(file.size===f.size&&await fingerprint(file)===f.digest,t('Different file.','内容が異なります。'));
        notify(t('File identity verified.','ファイルの一致を確認しました。'));
      });
      row.append(picker,actionButton(t('Verify file','ファイル照合'),()=>picker.click()));
    }
    row.append(actionButton(t('Remove','外す'),e=>confirmAction(e.currentTarget,()=>{
      files=files.filter(v=>v!==f);attachments();schedule();
    }),'link'));
    region.append(row);
  });
  $('#versionExtras').disabled=!AetherVersions.hasPrivate();
  if($('#versionExtras').disabled)$('#versionExtras').checked=false;
}
async function addFile(){
  const picker=$('#versionAttach'),file=picker.files[0];
  if(!file)return;
  const mode=$('#versionStorage').value;
  check(files.length<maxFiles&&file.size>0&&file.size<=1024**4&&attachmentName(file.name),
    t('Choose a supported checkpoint, data, image, input or text file. Limit 16 files.','再開データ・画像・入力・記録などの対応ファイルを選択してください。上限16個です。'));
  check(!files.some(x=>x.name.toLowerCase()===file.name.toLowerCase()),t('Remove the previous attachment first.','同名の添付を先に外してください。'));
  if(mode==='inline')check(files.reduce((n,x)=>n+(x.mode==='inline'?x.size:0),0)+file.size<=inlineLimit,
    t('Embedded files total 8 MiB at most. Use an external reference.','内蔵できる合計は8 MiBまでです。外部参照を選択してください。'));
  notify(t('Checking file…','ファイルを照合中…'));
  const entry={name:file.name,size:file.size,digest:await fingerprint(file),hash:file.size>32*MiB?'sha256-tree-8m':'sha256',mode};
  if(mode==='inline')entry.data=await base64(file);
  if($('#versionAttach')!==picker)return;
  picker.value='';files=[...files,entry];attachments();schedule();
  notify(t('Attached privately. Tick the box below to include it in a shared copy.','非公開で添付しました。共有する場合は下のチェックを入れてください。'));
}
async function restore(entry){
  check(!locked&&!state.busy,t('Wait for the current operation to finish.','実行中の処理の完了を待ってください。'));
  check(!store.batch?.some(x=>x.phase!=='done'),t('Complete or clear pending batch jobs first.','待機中の一括計算を完了するか整理してください。'));
  locked=true;clearTimeout(timer);
  try{
    const blob=await readVersion(entry);
    const backup=await record(t('Before restore','復元前')+' · '+title(),true);
    try{
      await readBundle(blob,{recover:true});
      store.title=cleanTitle(title().slice(0,46)+t(' · Recovered',' · 復元版'));
      save();
    }catch(error){
      await readBundle(backup,{recover:true});
      throw error;
    }
    notify(t('Opened a recovered copy. Your previous work is pinned in Versions.','復元版を開きました。元の作業は履歴に固定しました。'));
  }finally{locked=false;schedule()}
}
async function historyList(){
  const list=$('#versionList');
  if(!list)return;
  const res=await api({op:'list'});
  if(list!==$('#versionList'))return;
  keep=res.keep;$('#versionKeep').value=String(keep);
  list.replaceChildren();
  $('#versionCount').textContent=res.items.length+' · '+size(res.items.reduce((n,x)=>n+x.size,0));
  if(!res.items.length)list.textContent=t('No recovery points yet. Save a version now or edit your structure.','まだ履歴がありません。いまの状態を保存するか、構造を編集してください。');
  res.items.forEach(entry=>{
    const row=document.createElement('div');
    row.style.cssText='padding:12px 0;border-bottom:1px solid #8091ad38;overflow-wrap:anywhere';
    row.innerHTML='<b>'+esc(entry.title)+'</b> <small>· '+(entry.pinned?t('Pinned','固定'):t('Auto','自動'))+
      '</small><p style="margin:4px 0 8px">'+esc(new Date(entry.time).toLocaleString())+' · '+size(entry.size)+'</p>';
    const buttons=document.createElement('div');buttons.className='row';
    const open=actionButton(t('Restore copy','復元版を開く'),e=>confirmAction(e.currentTarget,()=>restore(entry)));
    open.dataset.versionRestore=entry.id;
    const backup=actionButton(t('Private file','非公開版を保存'),async()=>download(entry.title+'.aether',await readVersion(entry)),'link');
    backup.dataset.versionDownload=entry.id;
    const del=actionButton(t('Delete','削除'),e=>confirmAction(e.currentTarget,async()=>{
      await api({op:'drop',id:entry.id});await historyList();
    }),'link');
    del.dataset.versionDelete=entry.id;
    buttons.append(open,backup,del);row.append(buttons);list.append(row);
  });
}
async function screen(saveAs=false){
  $('#versionResume')?.remove();
  const canStudy=!!store.offlineStudy||globalThis.studyAPI?.ready(),blocked=linkSession?' disabled':'';
  const sharing=t('Share a copy','コピーを共有'),recovery=t('Versions & recovery','バージョンと復元');
  const checked=(id,label,off=false)=>'<label style="display:flex;flex-direction:row;align-items:center;gap:8px;margin:10px 0"><input id="'+id+'" type="checkbox" style="width:auto;margin:0"'+(off?' disabled':'')+'>'+label+'</label>';
  const defaultName=cleanTitle(title()+(saveAs?t(' · Copy',' · コピー'):''));
  const share='<section><h3>'+sharing+'</h3>'+
    field(t('Project name','プロジェクト名'),'versionTitle',defaultName,'text','maxlength="64"')+
    '<label>'+t('Private research notes','非公開の研究メモ')+'<textarea id="versionNotes" rows="3" maxlength="32768" style="min-height:64px;height:84px">'+esc(notes)+'</textarea></label>'+
    '<details id="versionDetails"><summary>'+t('Checkpoints & supporting files','再開データと添付ファイル')+'</summary>'+
    select(t('File storage','保存先'),'versionStorage',{inline:t('Embed · 8 MiB total','内蔵 · 合計8 MiB'),external:t('Reference · verify later by digest','外部参照 · 後でハッシュ照合')})+
    '<input id="versionAttach" type="file"><div id="versionFiles"></div><p>'+
    t('CHK, GBW, HDF5, Molden, XYZ, JSON, CSV, logs, images and notes. External files stay on disk. Extracted files have an extra .aether-data suffix and never run automatically.',
      'CHK・GBW・HDF5・Molden・XYZ・JSON・CSV・ログ・画像・メモなど。外部ファイルは端末に残します。取り出したファイルの末尾に .aether-data が付き、自動実行はしません。')+'</p></details>'+
    checked('versionEnvironment',globalThis.interfaceLanguage==='ja'?'研究環境と拡張機能の版を含める':globalThis.localLabel('Include research environment and package versions'),!globalThis.AetherProfile?.validMethod(state.method))+
    checked('versionExtras',t('Include my notes and attached files','メモと添付ファイルを含める'))+
    checked('versionStudy',t('Include the entire research log and job records','研究記録・ジョブ履歴全体を含める'),!canStudy)+
    '<p>'+t('The file includes tabs, original input, calculations and available results. Review sensitive text. Files are not encrypted.',
      'タブ、入力原文、計算条件、対応する結果を保存します。機密情報をご確認ください。暗号化は行いません。')+'</p>'+
    '<div class="row"><button class="btn primary" id="versionExport">'+t('Save As · .aether','別名保存 · .aether')+'</button>'+
    '<button class="btn" id="versionBranch"'+blocked+'>'+t('Create branch','派生を作成')+'</button></div></section>';
  const history='<section><h3>'+recovery+' <small id="versionCount"></small></h3>'+
    '<p>'+t('Stored on this device','この端末に保存')+' · '+(engine()?t('Desktop private folder','Desktop 専用フォルダー'):'IndexedDB')+'</p>'+
    '<div class="row between"><select id="versionKeep"'+blocked+'>'+options.map(v=>opt(v,v?t('Keep last ','自動保存 ')+v+t(' autosaves',' 件'):t('Autosave off','自動保存オフ'))).join('')+'</select>'+
    '<button class="btn primary" id="versionPin"'+blocked+'>'+t('Pin current','現在の版を固定')+'</button></div>'+
    '<p>'+t('Edits save after a short pause. Pins never rotate. Restore saves the current state first. Private files include notes and attachments.',
      '編集後に自動保存します。固定版は自動削除されません。復元前に現在の状態を退避します。非公開版にはメモ・添付も含まれます。')+'</p>'+
    '<div id="vWarning" role="status"></div><div id="versionList" style="max-height:42vh;overflow:auto"></div></section>';
  show(saveAs?t('Save As','別名保存'):recovery,'',named()+
    '<div id="versionManager" style="display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,290px),1fr));gap:24px">'+
    (saveAs?share+history:history+share)+'</div>',true);
  $('#versionKeep').value=String(keep);
  $('#versionKeep').onchange=guarded(async()=>{
    const n=+$('#versionKeep').value;
    keep=(await api({op:'keep',keep:n})).keep;
    if(!keep){dirty=false;clearTimeout(timer)}
    else schedule();
    await historyList();
  });
  const name=()=>{
    const value=cleanTitle($('#versionTitle').value.replace(/\.aether$/i,''));
    check(value,t('Enter a project name.','名前を入力してください。'));
    return value;
  };
  $('#versionAttach').onchange=guarded(addFile);
  $('#versionNotes').oninput=e=>{notes=e.target.value;attachments();schedule()};
  $('#versionPin').onclick=guarded(async()=>{await record(name(),true);await historyList()});
  $('#versionExport').onclick=guarded(async()=>{
    const filename=name(),data=snapshot({name:filename,environment:$('#versionEnvironment').checked,privateData:$('#versionExtras').checked});
    if($('#versionStudy').checked)data.study=globalThis.studyAPI?.ready()?await studyAPI.call('export'):store.offlineStudy;
    const {blob}=await Pack.encode(data);
    download(filename+'.aether',blob);
    globalThis.MoleculeTabs?.saved(data.tabs);
    notify(t('Saved a copy','コピーを保存')+' · '+size(blob.size));
  });
  $('#versionBranch').onclick=guarded(async()=>{
    const next=name();
    check(next!==title(),t('Choose a distinct name for the branch.','派生版には別の名前を指定してください。'));
    await record(t('Before branch','分岐前')+' · '+title(),true);
    store.title=next;save();
    await record(next,true);await historyList();
    notify(t('Working in the new branch.','新しい派生版で作業中です。'));
  });
  attachments();
  $('#vWarning').textContent=lastError;
  try{await historyList()}catch(e){report(e)}
}
actions.versions=()=>screen(false);
actions.saveAs=()=>screen(true);
})();
