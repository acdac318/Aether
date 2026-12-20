// The original value stays in the solver's field. Add / saved profiles
// are intercepted before the normal input handlers or autosave see them.
;(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const add='__aether_add__',prefix='__aether_profile__',schema='aether.choice.v1';
  const values=new WeakMap(),suppress=new WeakSet();
  const key=node=>'aether.choices.v1.'+node.id;
  function profiles(node){
    try{
      const list=JSON.parse(localStorage.getItem(key(node))||'[]');
      return Array.isArray(list)?list.filter(v=>v?.format===schema&&v.field===node.id&&typeof v.name==='string'):[];
    }catch{return []}
  }
  function buttons(node){
    return profiles(node).map((p,i)=>'<button type="button" role="option" data-preset="'+i+'">'+esc(p.name)+'</button>').join('');
  }
  function eligible(node){
    if(!node.id||node.multiple||node.closest('[data-no-extensions],#choiceImport'))return false;
    if(/^(?:plan(?:Target|Element|Hit)|asSelected|sqdBatch|bgPlot|bgProjection|asFixed|asMoving|jobsPrevious|jobsHistory|jobsHost|jobsProject|jobsQueue)$/i.test(node.id))return false;
    return node.id==='frozen'||/(?:method|ansatz|basis|algorithm|solver|scf|ecp|task|engine|dispersion|solvent|functional|potential|pseudo|correlation|integrator|theory|optimizer|optimiser|backend|multiplicity|convergence|model|calculation|smearing|^recipe|^plan|^jobsPy|^sqd|^asDevice|^bg|^qs|^qe|^pim[dD]|^orca|^pes|^neo|^tuning|^scan|^md|^dmrg|^calc|^photo|^xtb)/i.test(node.id)||
      !!node.closest('.calcUI,#molecularSQD')||/^(?:SCF|ECP|Algorithm|Basis|Task|アルゴリズム|基底関数|計算の種類)/i.test(node.labels?.[0]?.firstChild?.textContent?.trim()||'');
  }
  function extend(node,force=false){
    if(!eligible(node))return;
    if(force)node.querySelector('optgroup[data-imports]')?.remove();
    if(node.querySelector('optgroup[data-imports]'))return;
    const group=document.createElement('optgroup');
    group.dataset.imports='';group.label=t('Extensions','拡張機能');
    profiles(node).forEach((p,i)=>group.append(new Option(p.name,prefix+i)));
    group.append(new Option(t('＋ Add…','＋ 追加…'),add));
    const previous=node.value;node.append(group);
    node.value=previous;values.set(node,previous);
  }
  function observe(root){
    if(root.nodeType!==1)return;
    if(root.matches('select'))extend(root);
    root.querySelectorAll('select').forEach(node=>extend(node));
  }
  observe(panel);observe(inspector);
  const observer=new MutationObserver(records=>{
    for(const r of records){
      if(r.target.matches('select'))extend(r.target);
      r.addedNodes.forEach(observe);
    }
  });
  for(const root of [panel,inspector])observer.observe(root,{childList:true,subtree:true});
  for(const event of ['focusin','pointerdown','keydown'])document.addEventListener(event,e=>{
    const el=e.target;
    if(values.has(el))values.set(el,el.value);
  },true);
  function signal(el){
    for(const type of ['input','change'])el.dispatchEvent(new Event(type,{bubbles:true}));
  }
  function apply(node,preset,text='',filename=''){
    if(!node.isConnected)throw Error(t('Reopen the calculation settings.','計算条件を開き直してください。'));
    const named=preset?.format===schema;
    if(named&&(preset.field!==node.id||!preset.name?.trim?.()||preset.name.length>90||typeof preset.value!=='string'||preset.value.startsWith('__aether_')))
      throw Error(t('Check the name and target field.','名前と対象欄を確認してください。')+' · '+node.id);
    if(node.applyChoice)return node.applyChoice(preset,text,filename);
    if(node.importCircuit&&!named)return node.importCircuit(text);
    if(!named)throw Error(t('Choose a setting profile or an Aether Package.','設定ファイルまたは Aether Package を選んでください。'));
    const extra=Object.entries(preset.settings||{});
    const scope=node.closest('fieldset,dialog')||panel;
    const assignments=[[node,preset.value],...extra.map(([id,value])=>{
      const el=document.getElementById(id);
      if(!el||!scope.contains(el)||!el.matches('input[type=number],input[type=checkbox]')||el.disabled)
        throw Error('Unsupported setting · '+id);
      return [el,value];
    })];
    for(const [el,v] of assignments){
      if(el.tagName==='SELECT'){
        if(!Array.from(el.options).some(o=>!o.disabled&&o.value===v&&!o.closest('[data-imports]')))throw Error(t('Unsupported option','未対応の選択肢')+' · '+v);
      }else if(el.type==='checkbox'){
        if(typeof v!=='boolean')throw Error(el.id);
      }else{
        const probe=el.cloneNode();probe.value=v;
        if(!Number.isFinite(v)||!probe.checkValidity())throw Error('Invalid value · '+el.id);
      }
    }
    for(const [el,v] of assignments)if(el.type==='checkbox')el.checked=v;else el.value=v;
    for(const [el] of assignments)signal(el);
  }
  function recall(node,i){
    try{apply(node,profiles(node)[i]);notify(t('Applied','反映しました')+' · '+profiles(node)[i].name)}
    catch(err){notify(err.message)}
  }
  for(const type of ['input','change'])document.addEventListener(type,e=>{
    const el=e.target;
    if(!values.has(el))return;
    const value=el.value;
    if(value!==add&&!value.startsWith(prefix)){
      if(e.type==='change'&&suppress.delete(el))e.stopImmediatePropagation();
      else values.set(el,value);
      return;
    }
    e.stopImmediatePropagation();
    el.value=values.get(el);
    if(e.type==='input'){suppress.add(el);queueMicrotask(()=>suppress.delete(el))}
    if(value===add)open(el);else queueMicrotask(()=>recall(el,Number(value.slice(prefix.length))));
  },true);
  function open(node){
    const dialog=document.createElement('dialog'),controller=new AbortController();
    dialog.id='choiceImport';dialog.setAttribute('aria-labelledby','choiceTitle');
    const kind=node.labels?.[0]?.firstChild?.textContent?.trim()||node.id;
    const bases=/^plan(Basis|Override)$/.test(node.id);
    const types='.json,.aetherpkg,.aetherbundle,.aetherprofile,.py'+(bases?',.gbs,.basis,.txt':'')+(node.importCircuit?',.qasm,.txt':'');
    const settings=node.id==='planScf'?{engine:'pyscf',pyscf:{maxCycle:180,convTol:1e-10}}:{};
    const template=JSON.stringify({format:schema,field:node.id,name:t('My setting','自分の設定'),value:node.id==='planScf'?'default':node.value,settings},null,2);
    dialog.innerHTML=`<div class="choiceHeading"><h2 id="choiceTitle">${t('Add','追加')} · ${esc(kind)}</h2><button type="button" class="link" id="choiceClose" aria-label="${t('Close','閉じる')}">×</button></div>
      <label>${t('GitHub repository or file URL','GitHub リポジトリ・ファイルの URL')}
      <div class="choiceUrl"><input type="url" id="choiceURL" placeholder="https://github.com/…" autocomplete="off" spellcheck="false"><button type="button" id="choiceFetch" class="btn primary">${t('Import','読み込む')}</button></div></label>
      <label data-file-drop id="choiceDrop"><b>${t('Drop a file here or choose one','ここにドロップ、またはファイルを選択')}</b><small>${esc(types.split(',').join(' · '))}</small>
      <input id="choiceFile" type="file" accept="${types}" multiple></label>
      <p>${t('Import a profile for supported settings. New code goes through package review.','設定ファイルで対応済みの値を組み合わせられます。新しい計算法はパッケージの内容を確認してから導入します。')}</p>
      <details><summary>${t('Profile example','設定ファイルの例')}</summary><pre>${esc(template)}</pre><button type="button" class="btn" id="choiceSample">JSON ↓</button></details>
      <output id="choiceIssue" role="alert"></output>`;
    document.body.append(dialog);
    const get=id=>dialog.querySelector('#choice'+id);
    dialog.onclose=()=>{controller.abort();dialog.remove()};
    get('Close').onclick=()=>dialog.close();
    const review=source=>{dialog.close();return PackageUI.importChoice(source)};
    async function importData(files){
      const fetchBtn=get('Fetch'),field=get('File'),issue=get('Issue');
      fetchBtn.disabled=field.disabled=true;issue.textContent='';
      try{
        let text,filename,source;
        if(files){
          if(files.length!==1||/\.(aetherpkg|aetherbundle|aetherprofile)$/i.test(files[0].name))return await review(files);
          const f=files[0];filename=f.name;if(f.size>4194304)throw Error('4 MiB');
          text=await f.text();source=files;
        }else{
          const url=new URL(get('URL').value.trim());
          if(url.protocol!=='https:'||url.port||url.username||url.password)throw Error('HTTPS');
          if(url.hostname==='github.com'){
            const parts=url.pathname.split('/').filter(Boolean);
            if(parts.length===2||parts[2]==='tree')return await review(url.href);
            if(!['blob','raw'].includes(parts[2]))throw Error('GitHub · repository or file');
            parts.splice(2,1);url.hostname='raw.githubusercontent.com';url.pathname='/'+parts.join('/');
          }
          if(!['raw.githubusercontent.com','www.basissetexchange.org'].includes(url.hostname))throw Error(t('Use GitHub or Basis Set Exchange, or drop a local file.','GitHub・Basis Set Exchange の URL またはファイルを指定してください。'));
          const response=await fetch(url,{signal:controller.signal,credentials:'omit',redirect:'error',referrerPolicy:'no-referrer'});
          if(!response.ok)throw Error('HTTP '+response.status);
          if(+response.headers.get('content-length')>4194304)throw Error('4 MiB');
          const file=await response.blob();if(file.size>4194304)throw Error('4 MiB');
          text=await file.text();filename=url.pathname.split('/').filter(Boolean).pop()||'basis';
          source=url.href;
        }
        if(!dialog.open)return;
        text=text.trim();const data=text.startsWith('{')?JSON.parse(text):null;
        if(globalThis.AetherLab?.accepts(data)||/^aether\.(package|extension)\./.test(data?.format))return await review(source);
        if(data?.format===schema){
          if(typeof data.name!=='string'||data.name.length>90||!data.name.trim())throw Error('Invalid profile name');
          const items=profiles(node).filter(row=>row.name!==data.name);
          if(JSON.stringify([...items,data]).length>1048576)throw Error('1 MiB');
          apply(node,data);
          localStorage.setItem(key(node),JSON.stringify([...items,data]));
          if(node.tagName==='SELECT')extend(node,true);
        }else apply(node,data,text,filename);
        dialog.close();notify(t('Imported','読み込みました')+' · '+filename);
      }catch(error){issue.textContent=error.message}
      finally{fetchBtn.disabled=field.disabled=false;field.value=''}
    }
    get('Sample').onclick=()=>download(node.id+'.json',template,'application/json');
    get('File').onchange=()=>{if(get('File').files.length)importData([...get('File').files])};
    get('Fetch').onclick=()=>importData();
    get('URL').onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();get('Fetch').click()}};
    dialog.showModal();
  }
  globalThis.ChoiceImport=Object.freeze({open,buttons,recall});
})();
