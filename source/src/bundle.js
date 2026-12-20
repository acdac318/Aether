'use strict';
// Lossless portable settings. No credentials, executable paths, queue state or remote submission intent.
(()=>{
  const format='aether.bundle.v1',limit=16*1024*1024;
  const validFormNames=['native','cluster','dynamics','optimize','frequencies','md','bomd','qmmm','photo','jobs','qe','scan','pes','pathways','reactionCheck','vibronic','figure','adaptive','quantum','sqd','chatPlan','batch'];
  const forbidden=/pass|token|secret|auth|path|url|server|ssh|apiKey|autoRetry|jobsReuse|jobsText|jobsSlurm|^qePreview$/i;
  const excluded=(key,id)=>forbidden.test(key==='pathways'&&/^path[A-Z]/.test(id)?id.slice(4):id);
  const check=(ok,m)=>{if(!ok)throw Error(m)};
  const convert=(v,a)=>Array.isArray(a)||ArrayBuffer.isView(a)?Array.from(a):a;
  async function encode(input){
    const raw=new Blob([JSON.stringify(input,convert)]);
    check(raw.size<=limit,'The uncompressed project exceeds 16 MiB.');
    const compressed=await new Response(raw.stream().pipeThrough(new CompressionStream('gzip'))).blob();
    return {raw:raw.size,blob:compressed};
  }
  async function decode(blob){
    check(blob.size>0&&blob.size<=limit,'File size is outside the 16 MiB limit.');
    const stream=blob.stream().pipeThrough(new DecompressionStream('gzip')).getReader();
    let bytes=0;
    const chunks=[];
    try{
      for(;;){
        const {value,done}=await stream.read();if(done)break;
        bytes+=value.byteLength;
        if(bytes>limit){await stream.cancel();throw Error('Expanded data exceeds the limit.')}
        chunks.push(value);
      }
      return JSON.parse(await new Blob(chunks).text());
    }catch{throw Error('This Aether file is damaged or expands beyond 16 MiB.')}
  }
  function forms(data){
    const out=Object.create(null);
    for(const [name,fields] of Object.entries(data||{})){
      check(validFormNames.includes(name)&&fields&&typeof fields==='object','Unknown calculation form.');
      const entries=Object.entries(fields);
      check(entries.length<=260,'Too many conditions.');
      out[name]=Object.create(null);
      for(const [id,v] of entries){
        check(/^[A-Za-z][\w-]{0,80}$/.test(id)&&!excluded(name,id)&&['string','boolean'].includes(typeof v)&&String(v).length<=1048576,'Invalid field in calculation settings.');
        out[name][id]=v;
      }
    }
    return out;
  }
  globalThis.Pack=Object.freeze({encode,decode,forms,format});
  if(typeof document==='undefined')return;
  let currentForm=null,restoring=false;
  const validInputs=()=>$$('#panel .panelBody :is(input,select,textarea)[id]').filter(x=>!excluded(currentForm?.key,x.id)&&!x.readOnly&&!['password','file','submit','button','hidden'].includes(x.type)&&!x.closest('#localJobs'));
  function capture(){
    if(!currentForm||restoring||!panel.open||currentForm.title!==$('#panelTitle'))return;
    const values=Object.fromEntries(validInputs().map(x=>[x.id,x.type==='checkbox'?x.checked:x.value]));
    const key=currentForm.key;
    (store.conditions??={})[key]=values;store.lastForm=key;
  }
  function restore(key){
    if(!validFormNames.includes(key))return;
    currentForm={key,title:$('#panelTitle')};
    const fields=store.conditions?.[key]||{};
    restoring=true;
    try{
      for(const node of validInputs()){
        const v=fields[node.id];
        if(v==null)continue;
        if(node.type==='checkbox')node.checked=v===true;
        else if(node.tagName==='SELECT'){
          if(!Array.from(node.options).some(o=>o.value===v))continue;
          node.value=v;
        }else node.value=v;
        node.dispatchEvent(new Event('input',{bubbles:true}));
        node.dispatchEvent(new Event('change',{bubbles:true}));
      }
    }finally{restoring=false}
    capture();
    if(!$('#panel .shareSetup')){
      const b=document.createElement('button');b.className='chip shareSetup';b.dataset.action='bundle';b.textContent='条件を保存';
      $('#panel .sectionHeading .close').before(b);
    }
  }
  globalThis.captureConditions=capture;globalThis.restoreConditions=restore;
  panel.addEventListener('input',()=>{if(!restoring){capture();if(currentForm)save()}});
  panel.addEventListener('change',()=>{if(!restoring){capture();if(currentForm)save()}});
  panel.addEventListener('click',e=>{if(e.target.closest('button')&&!restoring&&currentForm){capture();save()}},true);
  panel.addEventListener('close',()=>{if(!panel.open)currentForm=null});
  function packData(){
    capture();
    const p=project();delete p.result;
    // Input text may include directives outside the generated form.
    if(!p.source?.format?.endsWith('-input'))delete p.source;
    else if(!p.source.text&&sourceText())p.source={...p.source,text:sourceText()};
    if(p.source)p.source={format:p.source.format,filename:p.source.filename,text:p.source.text};
    if(!p.charge)p.charge=0;
    const {conditions,lastForm}=store;
    const sel=view.selected.slice();
    const plan=store.batch?.length?store.batch.map(item=>{
      const {name,atoms,charge,multiplicity,basisSet,tuning,links,frozenCore}=item.m;
      return {m:{name,atoms,charge,multiplicity,basisSet,tuning,links,frozenCore},method:item.custom?'custom':item.method,custom:item.custom};
    }):undefined;
    return {format,project:p,calculation:store.calculation,atomicBasis:store.atomicBasis,basisLibrary:store.basisLibrary,
      tabs:globalThis.MoleculeTabs?.snapshot(),layers:globalThis.LayerStack?.pack(),camera:{...getPose(),locked:!!view.locked,dx:view.dx,dy:view.dy},
      result:state.result?.format==='aether.external.v1'?state.result:undefined,
      conditions:forms(conditions),lastForm:validFormNames.includes(lastForm)?lastForm:undefined,
      selection:sel.length?sel:undefined,plan,
      cell:state.m.cell||undefined,upf:state.m.upf||undefined,
      appearance:{style:view.style,labels:view.labels,finish:view.finish,background:store.background,color:store.color}};
  }
  globalThis.bundleSnapshot=packData;
  actions.bundle=async()=>{
    const snapshot=globalThis.AetherVersions?.snapshot()||packData();
    const {blob,raw}=await encode(snapshot);
    download(state.m.name+'.aether',blob);
    globalThis.MoleculeTabs?.saved(snapshot.tabs);
    notify('Saved '+blob.size.toLocaleString()+' B · '+Math.max(0,Math.round(100*(1-blob.size/raw)))+'% smaller than JSON.'+
      (globalThis.AetherVersions?.hasPrivate()?' '+(globalThis.interfaceLanguage==='ja'?'メモ・添付の共有には「別名保存」を使います。':'Use Save As to include notes or attachments.'):''));
  };
  actions.conditions=()=>{
    capture();
    const names={native:'ORCA / Gaussian',cluster:'Slurm',dynamics:'最適化・振動',optimize:'最適化',frequencies:'振動',md:'MD',bomd:'BOMD',qmmm:'QM/MM',photo:'CIS · UV-Vis',jobs:'ジョブ管理',qe:'Quantum ESPRESSO',pes:'PES',scan:'距離スキャン',pathways:'Reaction path',quantum:'VQE',sqd:'SQD · VQE · QPE',chatPlan:'ChatGPT · Web',batch:'一括計算'};
    const keys=Object.keys(store.conditions||{}).filter(k=>validFormNames.includes(k));
    const previous=store.lastForm;
    if(keys.includes(previous))keys.unshift(...keys.splice(keys.indexOf(previous),1));
    const j=store.conditions?.jobs;
    const jobSummary=j?.jobsEngine==='pyscf'?'PySCF · '+[j.jobsTask,j.jobsMethod,j.jobsBasis].map(v=>String(v||'').toUpperCase()).join(' / ')+(Number(j.jobsPyfrozen)>0?' · frozen '+j.jobsPyfrozen:''):'';
    const local=jobSummary&&previous==='jobs'?jobSummary:level();
    show('計算条件の共有','',bar(named()+btn('import','ファイルを開く'))+
      '<div class="note">'+esc(local)+'　'+state.m.charge+' e　M = '+(state.m.multiplicity||1)+'</div>'+
      '<div class="list">'+keys.map(k=>choice('conditionForm','',names[k],k==='jobs'&&jobSummary?esc(jobSummary):Object.keys(store.conditions[k]).length+' fields','data-id="'+k+'"')).join('')+'</div>'+
      '<p>構造・手法・設定・入力原文・固定した構図・一括計算の条件を圧縮します。共有前に入力欄とファイルの内容を確認してください。</p>'+
      bar(primary('bundle','保存 · .aether')+btn('versions',globalThis.interfaceLanguage==='ja'?'バージョンと復元':'Versions & recovery')));
  };
  actions.conditionForm=el=>{const key=el.dataset.id;if(validFormNames.includes(key))actions[key](el)};
  globalThis.readBundle=async (file,{recover=false}={})=>{
    const data=await decode(file);check(data.format===format,'Unsupported Aether bundle.');
    const conditions=forms(data.conditions),p=data.project;
    check(p?.format==='aether.project.v1'&&!p.result,'Invalid Aether project.');
    const queue=[];
    if(data.plan){
      check(Array.isArray(data.plan)&&data.plan.length<=64,'Invalid batch.');
      for(const item of data.plan){
        const m=item.m;
        check(m&&Array.isArray(m.atoms)&&Number.isInteger(m.charge)&&Number.isInteger(m.multiplicity)&&
          ['sto-3g','6-31g','3-21g'].includes(m.basisSet),'Invalid batch settings.');
        const name=cleanTitle(m.name),{atoms}=Molecule.parseXYZ(Molecule.toXYZ({name,atoms:m.atoms}));
        const method=item.method,custom=method==='custom'?Methods.validate(item.custom):undefined;
        check(custom||Object.hasOwn(methodNames,method),'Unknown batch method.');
        queue.push({m:{name,atoms,charge:m.charge,multiplicity:m.multiplicity,basisSet:m.basisSet,tuning:m.tuning?SCFTuning.checked(m.tuning):undefined,links:m.links?Builder.validate(atoms,m.links):undefined,frozenCore:m.frozenCore===true},custom,method,phase:'queued',label:custom?.name||method.toUpperCase()+' / '+m.basisSet.toUpperCase()});
      }
    }
    check( !(data.plan&&store.batch?.some(x=>x.phase!=='done')),'Finish or clear pending batch jobs before importing a new queue.');
    if(data.selection)check(Array.isArray(data.selection)&&data.selection.length<=p.atoms.length&&data.selection.every(i=>Number.isInteger(i)&&i>=0&&i<p.atoms.length),'Invalid atom selection.');
    if(data.cell)check(Array.isArray(data.cell)&&data.cell.length===3&&data.cell.every(r=>Array.isArray(r)&&r.length===3&&r.every(Number.isFinite)),'Invalid lattice.');
    const library=globalThis.PlanUI?.validateLibrary(data.basisLibrary||{});
    const external=data.result?External.readResult(data.result):null;
    if(external)check(external.charge===p.charge&&external.multiplicity===p.multiplicity&&external.atoms.length===p.atoms.length&&external.atoms.every((a,i)=>a.el===p.atoms[i].el&&Molecule.distance(a,p.atoms[i])<=1e-6),'Saved result geometry mismatch.');
    if(data.study){
      const {sha256,...payload}=data.study;
      const raw=new TextEncoder().encode(JSON.stringify(payload));
      const digest=Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',raw)),v=>v.toString(16).padStart(2,'0')).join('');
      check(data.study.format==='aether.study.v1'&&digest===sha256,'Invalid research log checksum');
    }
    const workspace=await globalThis.AetherVersions?.validate(data);
    if(!recover)await globalThis.AetherVersions?.beforeImport();
    currentForm=null;
    checkedProject(p,true);
    if(external){state.result=external;view.charges=external.charges||[];results();refresh()}
    if(workspace?.result){
      state.result={...workspace.result,method:level()};view.charges=state.result.charges;results();refresh();
    }
    store.basisLibrary=library||{};store.calculation=data.calculation;store.atomicBasis=data.atomicBasis;store.offlineStudy=data.study;
    globalThis.MoleculeTabs?.restore(data.tabs);
    globalThis.LayerStack?.restore(data.layers);
    if(data.camera){
      setPose(data.camera);
      if(!data.camera.locked){
        unlockFrame();
        if([data.camera.dx,data.camera.dy].every(v=>Number.isFinite(v)&&Math.abs(v)<1e5))Object.assign(view,{dx:data.camera.dx,dy:data.camera.dy,zoom:data.camera.zoom});
      }
    }
    store.conditions=conditions;store.lastForm=validFormNames.includes(data.lastForm)?data.lastForm:undefined;
    if(data.plan)store.batch=queue;
    if(data.cell)state.m.cell=data.cell;
    const a=data.appearance||{};
    if(['ball','space','wire'].includes(a.style))view.style=a.style;
    view.labels=!!a.labels;
    if(['satin','matte','gloss'].includes(a.finish))view.finish=store.finish=a.finish;
    if(['theme','on','off','classic','custom'].includes(a.background))store.background=a.background;
    if(/^#[0-9a-f]{6}$/i.test(a.color))store.color=a.color;
    if(data.selection)view.selected=data.selection;
    globalThis.AetherVersions?.accept(workspace);
    scene.update();drawTools();stashView();save();actions.conditions();
  };
})();
