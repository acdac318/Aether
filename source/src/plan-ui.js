// Compute location is orthogonal to basis selection. Nothing runs on text entry.
;(()=>{
  'use strict';
  const t=(en,ja)=>globalThis.RunInsights?.text(en,ja)??(globalThis.interfaceLanguage==='ja'?ja:en);
  const by=id=>document.getElementById('plan'+id);
  const control=(id,text,cls='btn')=>'<button id="plan'+id+'" type="button" class="'+cls+'">'+text+'</button>';
  const group=x=>'<div class="actionRow">'+x+'</div>';
  const numField=(title,id,value,min=0,max=1e6)=>field(title,'plan'+id,value,'number','min="'+min+'" max="'+max+'" step="any"');
  const stat=(label,v,tip='')=>'<div class="planStat"'+(tip?' tabindex="0" title="'+esc(tip)+'"':'')+'><span>'+esc(label)+'</span><b>'+esc(v)+'</b></div>';
  const norm=s=>Calculation.key(s);
  const mobileColors=['#1679cf','#089575','#cb6147','#9366c7','#be8813','#0090a6','#d04981'];
  const mdata=()=>({name:state.m.name||'Molecule',charge:state.m.charge||0,multiplicity:state.m.multiplicity||1,atoms:state.m.atoms.map(({el,x,y,z})=>({el,x,y,z}))});
  const sameMol=(a,b)=>a.atoms.length===b.atoms.length&&a.atoms.every((x,i)=>x.el===b.atoms[i].el&&['x','y','z'].every(k=>Math.abs(x[k]-b.atoms[i][k])<1e-7));
  const paired=()=>globalThis.studyAPI?.ready();
  const engines={native:'Aether',auto:'Automatic',pyscf:'PySCF',psi4:'Psi4',orca:'ORCA',gaussian:'Gaussian'};
  const approved=async()=>paired()?await studyAPI.call('inspect'):{engines:[],machine:{}};
  function library(p){return {...store.basisLibrary,...p.customBases}}
  function shortlist(p){return {...Calculation.names(),...Object.fromEntries(Object.keys(library(p)).map(k=>[k,k]))}}
  function distance(a,b){
    const d=Array.from({length:b.length+1},(_,i)=>i);
    for(let i=0;i<a.length;i++){let prev=d[0]++;for(let j=1;j<=b.length;j++){const old=d[j];d[j]=Math.min(d[j]+1,d[j-1]+1,prev+(a[i]!==b[j-1]?1:0));prev=old}}
    return d[b.length];
  }
  const cleanTitleOf=m=>({rhf:'RHF',uhf:'UHF',mp2:'MP2','scs-mp2':'SCS-MP2',...Calculation.methods()})[m]||m;
  function hints(key){
    const v=[];
    if(['rhf','uhf','rohf','lda','mp2','scs-mp2'].includes(key))v.push('Aether');
    if(Object.hasOwn(PySCFOptions.methods,key))v.push('PySCF');
    if(Object.hasOwn(OrcaLab.choices.method,key))v.push('ORCA');
    if(['rhf','b3lyp','pbe0','dlpno-ccsd','dlpno-ccsd(t)','dlpno-ccsd(t0)'].includes(key))v.push('Psi4');
    if(['rhf','uhf','mp2','pbe0','b3lyp'].includes(key))v.push('Gaussian');
    return v.join(' · ');
  }
  function combobox(id,title,fav=false){
    return '<div><label for="plan'+id+'">'+esc(title)+'</label><div class="basisFlow"><input id="plan'+id+'" maxlength="70" role="combobox" aria-autocomplete="list" aria-controls="plan'+id+'List" aria-expanded="false" autocomplete="off" spellcheck="false">'+control(id+'Show','▾','chip')+(fav?control('Star','☆','chip'):'')+'<div class="basisList" role="listbox" id="plan'+id+'List" hidden></div></div></div>';
  }
  function attach(id,source,update){
    const input=by(id),menu=by(id+'List'),method=id==='Method';
    let active=-1;
    const hide=()=>{menu.hidden=true;input.setAttribute('aria-expanded','false');active=-1};
    const open=(typed=false)=>{
      const q=typed?norm(input.value):'',all=source(),keys=Object.keys(all),seen=new Set();
      const section=(name,items)=>{const rows=items.filter(k=>!seen.has(k)&&Object.hasOwn(all,k)&&seen.add(k));
        return !rows.length?'':'<small>'+esc(name)+'</small>'+rows.map(k=>'<button type="button" data-pick-key="'+esc(k)+'" role="option">'+esc(method?k.toUpperCase():all[k])+'<small>'+esc(method?hints(k):({ 'def2-svp':t('Light','軽量'),'def2-tzvp':t('Standard','標準'),'def2-qzvp':t('High precision','高精度')})[k]||'')+'</small></button>').join('')};
      const matched=keys.filter(k=>norm(k)===k&&(norm(k).includes(q)||norm(all[k]).includes(q))).sort((a,b)=>Number(!a.startsWith(q))-Number(!b.startsWith(q)));
      let html='';
      if(!q&&!method)html=section(t('Favorites','お気に入り'),store.basisFavorites||[])+section(t('Recent','最近使用'),store.basisRecent||[])+section(t('Recommended','おすすめ'),['def2-svp','def2-tzvp','def2-qzvp']);
      html+=matched.length?section(t('Matches','候補'),matched):section(t('Similar names','似た名前'),keys.sort((a,b)=>distance(a,q)-distance(b,q)).slice(0,5));
      if(id==='Basis')html+='<button type="button" data-more="basis">'+t('Search BSE or add a basis…','BSEで検索・基底を追加…')+'</button>';
      if(method)html+='<button type="button" data-more="method">'+t('Create a method…','手法を作成…')+'</button>';
      const add='<button type="button" data-more="add" role="option">＋ '+t('Add…','追加…')+'</button>'+ChoiceImport.buttons(input);
      html=typed?html+add:add+html;
      menu.innerHTML=html;menu.hidden=false;input.setAttribute('aria-expanded','true');active=-1;
    };
    by(id+'Show').setAttribute('aria-label',t('Show choices','候補を表示')+' · '+id);
    by(id+'Show').onmousedown=e=>e.preventDefault();
    by(id+'Show').onclick=()=>{if(!menu.hidden)hide();else{input.focus();open()}};
    input.onfocus=()=>{input.select();open()};
    input.oninput=()=>{open(true);update()};
    input.onblur=()=>setTimeout(()=>{if(!menu.contains(document.activeElement))hide()},100);
    menu.onmousedown=e=>e.preventDefault();
    menu.onclick=e=>{
      const b=e.target.closest('button');if(!b)return;hide();
      if(b.dataset.more==='add')return ChoiceImport.open(input);
      if(b.dataset.preset)return ChoiceImport.recall(input,b.dataset.preset);
      if(b.dataset.more==='basis'){by('Full').click();by('Library').open=true;by('Query').value=input.value;by('Query').focus();return}
      if(b.dataset.more==='method')return actions.methodLab();
      input.value=method?b.dataset.pickKey.toUpperCase():source()[b.dataset.pickKey];update();
    };
    input.onkeydown=e=>{
      const rows=[...menu.querySelectorAll('button')];
      if(e.key==='Escape'&&!menu.hidden){e.preventDefault();e.stopPropagation();hide();return}
      if(e.key==='Enter'){e.preventDefault();if(active>=0)rows[active]?.click();else{hide();update()}return}
      if(!['ArrowDown','ArrowUp'].includes(e.key))return;
      e.preventDefault();if(menu.hidden){open();return}
      active=Math.min(rows.length-1,Math.max(0,active+(e.key==='ArrowDown'?1:-1)));
      rows.forEach((b,i)=>b.classList.toggle('picked',i===active));rows[active]?.scrollIntoView({block:'nearest'});
    };
  }
  function validateLibrary(lib){
    if(!lib||Array.isArray(lib)||Object.keys(lib).length>64||JSON.stringify(lib).length>1048576)throw Error('Basis library exceeds 1 MiB');
    for(const [name,table] of Object.entries(lib)){
      if(!/^custom-[a-z0-9][a-z0-9-]{0,39}$/.test(name)||!table||Array.isArray(table))throw Error('Invalid basis ID');
      BasisData.validate(table);
    }
    return structuredClone(lib);
  }
  const tasks=()=>({sp:t('Single point','一点計算'),opt:t('Optimize geometry','構造最適化'),freq:t('Frequencies','振動解析'),optfreq:t('Optimize + frequencies','最適化と振動解析'),tda:'TDA',tddft:'TDDFT / TDHF'});
  const elements=()=>[...new Set(state.m.atoms.map(a=>a.el))];
  function controls(p){
    const c=(k,title,items)=>select(title,'plan'+k,items);
    return '<section class="calcUI" translate="no"><div>'+
      '<div>'+field(t('Keywords · Enter to apply','キーワード · Enterで反映'),'planRoute','','text','maxlength="2048" spellcheck="false" autocomplete="off"')+'</div>'+
      '<div class="planActions"><div class="planLevels">'+control('Simple',t('Simple','簡易'),'chip')+control('Full',t('Advanced','詳細'),'chip')+'</div>'+
      control('Suggest',t('Suggest by goal','研究目的から提案'),'chip')+'</div>'+
      '<div id="planGuide" class="plane" hidden>'+c('Goal',t('Research goal','研究目的'),{screen:t('Quick orbital preview','軌道の概観'),geometry:t('Optimize a structure','構造最適化'),frequencies:t('Frequencies','振動解析'),minimum:t('Check for a local minimum','極小構造の確認'),energy:t('Refine a single point','一点エネルギーの精密化'),excitation:t('Explore excited states','励起状態の探索')})+
      '<div class="callout" id="planSuggested"></div>'+control('UseSuggestion',t('Apply to fields','入力欄に反映'))+'</div>'+
      '<div class="planGrid">'+c('Task',t('Task','計算の種類'),tasks())+combobox('Method',t('Method','手法'))+combobox('Basis',t('Basis','基底関数'),true)+c('Engine',t('Engine','エンジン'),engines)+
      c('Dispersion',t('Dispersion','分散補正'),{none:'—',...OrcaLab.choices.dispersion})+c('Solvent',t('Solvent','溶媒'),{none:t('Vacuum','真空'),ddcosmo:'ddCOSMO',...OrcaLab.choices.solvent})+
      numField(t('Charge','電荷'),'Charge',0,-512,512)+numField(t('Multiplicity','多重度'),'Multiplicity',1,1,1024)+'</div>'+
      '<div id="planFormula" hidden>'+field(t('Custom XC · PySCF / LibXC','汎関数式 · PySCF / LibXC'),'planXC','','text','maxlength="92" spellcheck="false" placeholder="0.25*HF+0.75*GGA_X_PBE,GGA_C_PBE"')+'<small>'+t('Names and positive coefficients only. The installed LibXC resolves names at runtime.','名前と正の係数を指定します。実行時にLibXCが各名称を確認します。')+'</small></div>'+
      '<div id="planDielectric" hidden>'+numField('ddCOSMO · ε','Epsilon',78.3553,1,200)+'</div>'+
      '<div><div class="planCandidates" id="planCandidates" aria-label="'+t('Engine candidates','エンジン候補')+'"></div><div class="callout" id="planWarnings"></div></div>'+
      '<details id="planMixed" class="plane"><summary>'+t('Assign basis by element or atom','元素別・原子別の基底設定')+'</summary><div class="planGrid">'+
      c('Target',t('Apply to','対象'),{selected:t('Selected atoms','選択中の原子')+' · '+view.selected.length,...Object.fromEntries(elements().map(el=>[el,el])),...Object.fromEntries(state.m.atoms.map((a,i)=>['atom:'+(i+1),a.el+' · '+(i+1)]))})+
      combobox('Override',t('Basis','基底関数'))+'</div>'+group(control('Assign',t('Apply','適用'))+control('Clear',t('Remove','解除'))+control('Map',t('Color map','色分け')))+
      '<div class="assignmentList" id="planAssignments"></div></details>'+
      '<details id="planLibrary" class="plane"><summary>'+t('Basis library · compare, import & edit','基底ライブラリ · 比較、読込、編集')+'</summary>'+
      '<div class="row">'+field('Basis Set Exchange','planQuery',p.basis)+control('Find',t('Search','検索'))+control('Fetch',t('Fetch','取得'))+'</div>'+
      '<div id="planMatches" class="callout"></div><div class="callout">'+t('Only the basis name and element numbers are sent.','外部へ送るのは基底名と元素番号のみです。')+'</div>'+
      '<input type="file" id="planFile" accept=".gbs,.json,.txt,.basis" hidden>'+group(control('Import',t('Open file','ファイル読込'))+control('Clone',t('Edit current','現在の基底を編集'))+control('Compare',t('Compare','比較'))) +
      '<div id="planCompareRows"></div><div class="planGrid">'+field(t('New ID','登録名'),'planId','custom-1')+c('Element',t('Element','元素'),Object.fromEntries(elements().map(v=>[v,v])))+'</div>'+
      '<textarea spellcheck="false" id="planShells" aria-label="Gaussian shells" placeholder=\'{"H":[[0,[1.2,1.0]]]}\' rows="6"></textarea>'+
      '<div class="callout">'+t('Spherical shells [ℓ, [exponent, coefficient, …], …] · S = 0, P = 1, D = 2.','球面調和関数 [ℓ, [指数, 縮約係数, …], …] · S = 0、P = 1、D = 2。')+'</div>'+
      group(control('Diffuse',t('+ Diffuse','拡散関数を追加'))+control('Polarize',t('+ Polarization','分極関数を追加'))+control('Register',t('Register','登録'),'btn primary'))+
      '<div class="planGrid">'+numField(t('Shell (1-based)','殻の番号'),'ShellIndex',1,1,128)+numField(t('Contraction','縮約の列'),'Column',1,1,12)+'</div>'+control('Render',t('Show in 3D · m = 0','3Dで表示 · m = 0'))+
      '<div id="planShellMessage" class="callout"></div></details>'+
      '<details id="planAdvanced" class="plane"><summary>'+t('Advanced & JSON','詳細設定とJSON')+'</summary><div class="planGrid">'+
      c('Scf','SCF',{default:'Default',...OrcaLab.choices.convergence})+c('Ecp','ECP',{none:'—',def2:'def2',crenbl:'CRENBL',custom:'Custom'})+'</div>'+
      '<div class="callout">'+t('PySCF grid, solver, ECP tables and orbital settings are in the JSON and engine form.','PySCFの格子・収束法・ECP数値表・軌道設定はJSONとエンジン詳細で指定できます。')+'</div>'+
      '<textarea id="planJson" aria-label="Calculation JSON" rows="7" spellcheck="false"></textarea>'+
      group(control('Read',t('Apply JSON','JSONを反映'))+control('Download',t('Save JSON','JSONを保存'))+control('Upload',t('Load JSON','JSONを開く')))+
      '<input hidden id="planInput" type="file" accept=".json">'+
      (paired()?group(control('Push',t('Share with AI','AIと共有'))+control('Pull',t('Read shared plan','共有設定を取得'))):'')+
      '</details></div><div class="planSide"><b>'+esc(state.m.name)+'</b>'+
      c('Resources',t('Compute','計算場所'),{local:t('This PC','このPC'),slurm:'Slurm'})+
      '<div class="planGrid">'+numField('CPU','Cores',1,1,1024)+numField('MiB','MemoryMB',1024,256,16777216)+'</div>'+
      '<div id="planWall" hidden>'+numField(t('Minutes','時間（分）'),'Minutes',30,1,1440)+'</div>'+
      '<div id="planStats"></div><div id="planChecks"></div><div class="callout" id="planStatus" role="status"></div>'+
      control('Run',t('Run','実行'),'btn primary')+group(control('Details',t('Engine options','エンジン詳細'))+control('Save',t('Save preset','設定を保存')))+
      (globalThis.RunInsights?.archive()||'')+'<details><summary id="planResolvedTitle">'+t('Resolved input','解釈した入力')+'</summary><pre class="planPreview" id="planResolved"></pre></details>'+
      '<details><summary>'+t('Other tasks','その他の計算')+'</summary>'+group([['pes','PES'],['pathways','TS / IRC'],['md','MD'],['qmmm','QM/MM'],['photo','UV–Vis'],['methodLab','Method Lab'],['inputDeck','Input'],['accuracy',t('Accuracy','精度検証')],['engineManager',t('Engines','エンジン')]].map(([k,v])=>btn(k,v)).join(''))+'</details>'+
      '</div></section>';
  }
  function basisEditor(get,refresh,info){
    const message=s=>{by('ShellMessage').textContent=s};
    const showTable=(v,name)=>{BasisData.validate(v);by('Shells').value=JSON.stringify(v,null,2);if(name)by('Id').value='custom-'+norm(name).replace(/[^a-z0-9-]/g,'-').slice(0,36);message(Object.keys(v).join(', '))};
    const table=()=>{const v=JSON.parse(by('Shells').value);BasisData.validate(v);return v};
    const bind=(k,f)=>by(k).onclick=async()=>{const b=by(k);try{b.disabled=true;await f()}catch(e){message(e.message)}finally{b.disabled=false}};
    const request=(op,params)=>paired()?studyAPI.call(op,params):op==='basisFetch'?BasisData.fetch(params.name,params.elements):BasisData.search(params.query);
    bind('Find',async()=>{
      const q=by('Query').value.trim();if(!q)throw Error('Type a basis name');
      by('Matches').textContent=t('Searching…','検索中…');
      try{
        const hits=await request('basisSearch',{query:q});
        by('Matches').innerHTML=hits.length?select('Basis Set Exchange','planHit',Object.fromEntries(hits.map(x=>[x,x]))):t('No match','該当なし');
        if(hits.length){by('Query').value=hits[0];by('Hit').onchange=()=>{by('Query').value=by('Hit').value}}
      }catch(e){by('Matches').textContent=e.message}
    });
    bind('Fetch',async()=>{
      const name=by('Query').value.trim(),els=elements();
      try{const map=await request('basisFetch',{name,elements:els});showTable(map,name);by('Matches').textContent='✓ '+name}
      catch(e){by('Matches').innerHTML=esc(e.message)+' · <a rel="noopener noreferrer" target="_blank" href="'+esc(BasisData.url(name,els))+'">'+t('Open BSE JSON, then import file','BSEのJSONを開き、保存して読み込む')+'</a>'}
    });
    bind('Import',()=>by('File').click());
    by('File').onchange=async e=>{try{
      const f=e.target.files[0];if(!f)return;if(f.size>4194304)throw Error('4 MiB');
      showTable(BasisData.parse(await f.text()),f.name.replace(/\.[^.]+$/,''));
    }catch(err){message(err.message)}finally{e.target.value=''}};
    bind('Clone',()=>{
      const p=get(),v=library(p)[p.basis]||BasisCatalog[p.basis];
      if(!v)throw Error(t('Use Fetch to load the actual coefficients.','「取得」から数値データを読み込んでください。'));
      const data={};for(const el of elements()){if(!v[el])throw Error('No local shells · '+el);data[el]=v[el]}
      showTable(data,p.basis);
    });
    for(const mode of ['Diffuse','Polarize'])bind(mode,()=>{
      const v=table(),el=by('Element').value,s=v[el];
      if(!s)throw Error('Missing '+el);
      const l=mode==='Diffuse'?0:Math.max(...s.map(row=>row[0]))+1;
      const rows=s.filter(row=>row[0]===(mode==='Diffuse'?0:l-1));
      if(!rows.length||l>6)throw Error('Unsupported shell');
      const exp=Math.min(...rows.flatMap(row=>row.slice(1).map(v=>v[0])))/(mode==='Diffuse'?3:1);
      s.push([l,[+exp.toPrecision(10),1]]);showTable(v);message(t('Trial exponent only. Review before registering.','試作値です。指数を確認してから登録してください。'));
    });
    bind('Render',()=>LayerStack.shell(table(),by('Element').value,+by('ShellIndex').value-1,+by('Column').value));
    bind('Register',()=>{
      const id=norm(by('Id').value),v=table(),p=get();
      if(Object.hasOwn(library(p),id))throw Error(t('Choose a new ID. Existing definitions stay fixed.','既存の定義を保持するため新しい登録名を指定してください。'));
      store.basisLibrary=validateLibrary({...library(p),[id]:v});save();
      by('Basis').value=id;refresh();message('✓ '+id);
    });
    bind('Compare',()=>{
      const p=get(),names=[...new Set([p.basis,norm(by('Query').value),'def2-svp','def2-tzvp','def2-qzvp'])].filter(x=>Object.hasOwn(shortlist(p),x));
      by('CompareRows').innerHTML=names.map(b=>{
        const spec={...mdata(),engine:'pyscf',task:p.task,method:p.method,basis:b,pyscf:{customBases:library(p)}};
        const d=Diagnostics.resources(spec,info.machine);
        return stat(shortlist(p)[b],d.nbf+' AO · ≈ '+d.estimatedMemoryMB+' MB');
      }).join('')+'<small>'+t('Estimates for uniform bases, without overrides.','一律の基底を適用した見積もりです。')+'</small>';
    });
  }
  async function open(basisOnly=false,initial=null){
    const m=mdata(),info=await approved(),available=info.engines;
    const stored=store.calculation||{},sig=JSON.stringify([m.name,m.atoms.map(a=>a.el),state.m.links||null]);
    let p={...Calculation.defaults,engine:'native',...(store.calculation?stored:{method:state.method,basis:state.m.basisSet||'sto-3g'}),charge:m.charge,multiplicity:m.multiplicity,basisMap:{...(store.atomicBasis?.[sig]||{})},epsilon:stored.epsilon||78.3553,ecp:stored.ecp||'none',...initial};
    p=Calculation.normalize(structuredClone(p));
    const chargeSpin=store.atomicBasis?.['state'+sig];
    if(chargeSpin&&!initial)Object.assign(p,{charge:chargeSpin.charge,multiplicity:chargeSpin.multiplicity});
    let revision=0,job=null,dirtyRoute=false,dirtyJSON=false;
    const shared=paired()?await studyAPI.call('getPlan'):null;
    revision=shared?.revision||0;
    show(t('Calculation','計算条件'),'',controls(p),true);
    const section=by('Route').closest('.calcUI');
    const level=full=>{
      if(!full&&dirtyJSON)return notify(t('Apply JSON first.','先にJSONを反映してください。'));
      section.classList.toggle('planBasic',!full);
      by('Simple').setAttribute('aria-pressed',String(!full));by('Full').setAttribute('aria-pressed',String(full));
    };
    by('Simple').onclick=()=>level(false);by('Full').onclick=()=>level(true);
    level(basisOnly||Object.keys(p.basisMap||{}).length||p.scf!=='default'||p.ecp!=='none'||!!p.pyscf||!!p.psi4);
    const tips={
      MemoryMB:t('Total RAM for this job. 1 MiB = 1,048,576 bytes. Slurm uses whole GiB (1024 MiB).','ジョブ全体のメモリ。1 MiB は 1,048,576 バイト、Slurmでは1024 MiB単位です。'),
      Cores:t('Requested CPU cores. Aether runs one worker.','使用するCPUコア数。内蔵エンジンは1コアです。'),
      ResolvedTitle:t('The validated input sent to the selected engine or exported as a script.','選択したエンジンに渡す入力、または書き出すスクリプトです。'),
      Engine:t('Automatic checks all five engines and prioritizes connected compatible engines.','自動では5種類を照合し、対応する接続済みエンジンを優先します。'),
      Basis:t('Orbital functions used to describe the electrons. Larger sets usually need more time and RAM.','電子を記述する基底関数。大きくすると通常は時間とメモリが増えます。'),
      Multiplicity:t('2S + 1. A singlet is 1, a doublet is 2.','2S + 1。一重項は1、二重項は2です。'),
      Scf:t('Self-consistent field convergence preset.','自己無撞着場計算の収束条件です。'),
      Dispersion:t('Adds the selected dispersion correction. Matching settings are required.','選択した分散補正を加えます。対応する手法が必要です。'),
      Route:t('Examples: B3LYP/6-31G(d) Opt, DLPNO-CCSD cc-pVDZ SP. Enter never launches a job.','例 B3LYP/6-31G(d) Opt、DLPNO-CCSD cc-pVDZ SP。Enterで実行は始まりません。')};
    for(const [id,tip] of Object.entries(tips)){const node=by(id);node.title=tip;const label=node.closest('label');if(label)label.title=tip}
    const fields=['Method','Basis','Task','Engine','Dispersion','Solvent','Scf','Ecp','Resources','Charge','Multiplicity','Cores','MemoryMB','Epsilon','Minutes'];
    const key=id=>id[0].toLowerCase()+id.slice(1);
    // Preserve explicit choices (including saved settings). If a new
    // advanced method exceeds the built-in engine, keep routing available.
    let implicitEngine=!stored.engine&&!initial?.engine;
    const write=()=>{
      for(const k of fields){
        const v=p[key(k)];by(k).value=k==='Basis'?shortlist(p)[v]||v:k==='Method'?v.toUpperCase():v;
      }
      by('XC').value=p.pyscf?.functional||'';
      by('Override').value=shortlist(p)[p.basis]||p.basis;
    };
    function read(){
      for(const id of fields){const input=by(id);p[key(id)]=input.type==='number'?input.valueAsNumber:norm(input.value)}
      if(p.method!=='b3lyp')delete p.dialect;
      if(by('XC').value||p.method==='custom-xc')p.pyscf={...p.pyscf,functional:by('XC').value.trim().toUpperCase()};
      else if(p.pyscf?.functional!==undefined){delete p.pyscf.functional;if(!Object.keys(p.pyscf).length)delete p.pyscf}
      const needed=[p.basis,...Object.values(p.basisMap||{})];
      p.customBases=Object.fromEntries(Object.entries(library(p)).filter(([k])=>needed.includes(k)));
      return p;
    }
    const renderCandidates=(list=[],chosen='')=>{
      const labels={ready:t('Ready','利用可能'),disconnected:t('Not connected','未接続'),unsupported:t('Unsupported','未対応'),budget:t('Over budget','割当超過'),version:t('Requires 7.x','7.x 必須'),export:t('Export script','書き出し')};
      by('Candidates').innerHTML=list.map(({engine,status,note})=>{
        const good=status==='ready'||status==='export';
        return '<button type="button" data-candidate="'+engine+'" title="'+esc(note)+'" aria-pressed="'+(engine===chosen)+'" aria-disabled="'+(status==='unsupported')+'" data-status="'+status+'"><b>'+esc(engines[engine])+'</b><span>'+(good?'●':'○')+' '+labels[status]+'</span><small>'+esc(note)+'</small></button>';
      }).join('');
    };
    const error=(s,candidates=[])=>{by('Status').className='callout invalid';by('Status').textContent=s;by('Run').disabled=by('Details').disabled=true;job=null;
      by('Stats').innerHTML='';by('Resolved').textContent='';by('Warnings').textContent='';renderCandidates(candidates);
      if(dirtyRoute||dirtyJSON)by('Checks').replaceChildren();
      else globalThis.RunInsights?.preflight(by('Checks'),m,p,null,null,info)};
    const mapKeys=()=>[...new Set([p.basis,...Object.values(p.basisMap||{})])];
    const color=k=>mobileColors[mapKeys().indexOf(k)%mobileColors.length];
    const showAssignments=()=>{
      const rows=Object.entries(p.basisMap||{});
      by('Assignments').innerHTML=[[t('Default','既定'),p.basis],...rows].map(([k,v])=>'<div class="planStat"><span><i class="basisChip" style="background:'+color(v)+'"></i>'+esc(k)+'</span><b>'+esc(shortlist(p)[v]||v)+'</b></div>').join('');
    };
    function refresh(){
      read();showAssignments();
      if(!by('Guide').hidden)explain();
      by('Star').textContent=store.basisFavorites?.includes(p.basis)?'★':'☆';
      by('Formula').hidden=p.method!=='custom-xc'&&!p.pyscf?.functional;
      by('Dielectric').hidden=p.solvent!=='ddcosmo';
      by('Wall').hidden=p.resources!=='slurm';
      if(dirtyRoute||dirtyJSON){error(dirtyJSON?t('Apply the edited JSON first.','編集したJSONを先に反映してください。'):t('Press Enter to apply the edited keyword line.','Enterでキーワードを反映してください。'));return}
      by('Route').value=Calculation.route(p);
      by('Json').value=JSON.stringify(p,null,2);by('Stats').innerHTML='';by('Resolved').textContent='';
      try{
        job=Calculation.build(m,p,available,info.budget,info.orcaVersion);
        const {spec:s}=job,est=Diagnostics.resources(s.engine==='orca'?{...s,basis:p.basis,pyscf:{basisMap:p.basisMap}}:s,info.machine);
        globalThis.RunInsights?.preflight(by('Checks'),m,p,job,est,info);
        renderCandidates(job.candidates,s.engine);
        const more=Object.keys(p.basisMap||{}).length;
        by('Warnings').textContent=[more?t('Atom overrides','個別基底')+' × '+more:'',...job.warnings].filter(Boolean).join(' · ');
        by('Stats').innerHTML=stat(t('Engine','エンジン'),engines[s.engine])+stat(t('Orbitals (est.)','推定基底数'),est.nbf+' AO',t('Estimated number of atomic orbital basis functions.','原子軌道基底関数の推定総数です。'))+
          (s.engine==='native'?'':stat(t('RAM (est.)','推定メモリ'),est.estimatedMemoryMB+' MiB')+(info.budget&&p.resources==='local'?stat(t('Available limit','利用上限'),info.budget.maxMemoryMB+' MiB'):'')+
          stat('SCF',p.scf,tips.Scf)+stat(t('Scratch (est.)','一時領域（推定）'),est.scratchMB+' MiB',t('Approximate disk space for temporary calculation files.','計算中に生成される一時ファイルの推定ディスク容量です。')));
        by('Resolved').textContent=job.deck||JSON.stringify(job.spec,null,2);
        const status=by('Status');status.className='callout';
        const warning=est.estimatedMemoryMB>p.memoryMB&&s.engine!=='native'?t('Estimated RAM exceeds your request. Reduce the basis, increase memory or choose Slurm.','推定メモリが割当を超えています。基底を小さくするか、増量またはSlurmを検討してください。'):'';
        status.textContent=[p.method==='custom-xc'?t('Formula syntax valid. LibXC lookup pending.','数式の構文を確認しました。LibXCの照合は実行時に行います。'):'',job.operation==='connect'?t('Engine not connected. Review or export the input.','エンジン未接続です。入力を確認・保存できます。'):t('Input validated','入力確認済み'),warning].filter(Boolean).join(' · ');
        by('Run').disabled=job.operation==='budget';by('Details').disabled=false;
        if(job.operation==='budget')status.textContent=t('Reduce CPU or memory to fit your project allowance.','プロジェクトの割当内にCPUまたはメモリを減らしてください。');
        by('Run').textContent=job.operation==='connect'?t('Connection options','接続方法'):job.operation==='export'?t('Save Slurm script','Slurm入力を保存'):t('Run','実行');
        if(s.engine==='native')by('Details').textContent=s.task==='sp'?t('Quick setup','簡易設定'):t('Optimization & frequency settings','最適化・振動の設定');
        else by('Details').textContent=t('Engine options','エンジン詳細');
      }catch(e){
        if(implicitEngine&&p.engine==='native'&&e.candidates?.some(c=>c.status!=='unsupported')){
          by('Engine').value='auto';return refresh();
        }
        error(e.message,e.candidates);
      }
    }
    const safe=fn=>async()=>{try{await fn()}catch(e){notify(e.message)}};
    const stage=next=>{
      const candidate={...Calculation.defaults,ecp:'none',epsilon:78.3553,basisMap:{},charge:m.charge,multiplicity:m.multiplicity,...Calculation.normalize(next)};
      try{Calculation.build(m,candidate,available,info.budget,info.orcaVersion)}catch(e){
        if(!e.candidates?.some(c=>c.status!=='unsupported'))throw e;
      }
      p=candidate;dirtyRoute=dirtyJSON=false;write();refresh();
    };
    const persist=()=>{
      refresh();if(!job)throw Error(by('Status').textContent);
      const {charge,multiplicity,basisMap,customBases,...general}=p;
      store.calculation=structuredClone(general);
      store.basisLibrary=validateLibrary({...store.basisLibrary,...customBases});
      (store.atomicBasis??={})[sig]=structuredClone(basisMap);
      store.atomicBasis['state'+sig]={charge,multiplicity};
      store.basisRecent=[p.basis,...(store.basisRecent||[]).filter(v=>v!==p.basis)].slice(0,6);
      save();
    };
    const bindChoice=id=>{
      const node=by(id);
      node.applyChoice=(data,text,filename)=>{
        if(dirtyRoute||dirtyJSON)throw Error(t('Apply your edits first.','編集中の内容を先に反映してください。'));
        if((id==='Basis'||id==='Override')&&data?.format!=='aether.choice.v1'&&!data?.basis){
          const table=data&&!data.elements?data:BasisData.parse(text);
          const slug=norm(filename.replace(/\.[^.]+$/,'')).replace(/[^a-z0-9]+/g,'-').replace(/^-+|-+$/g,'').slice(0,32);
          const name='custom-'+(slug||'basis');
          if(Object.hasOwn(library(p),name)&&JSON.stringify(library(p)[name])!==JSON.stringify(table))throw Error(t('Rename this basis file to keep both definitions.','既存の基底と区別できるファイル名に変更してください。'));
          store.basisLibrary=validateLibrary({...library(p),[name]:table});save();
          node.value=name;if(id==='Basis')refresh();
          return;
        }
        const preset=data?.format==='aether.choice.v1';
        const k=id==='Override'?'basis':key(id);
        let changes=preset?{...data.settings,[k]:data.value}:data;
        if(id==='Ecp'&&data?.ecpMap)changes={ecp:'custom',engine:'pyscf',pyscf:{ecpMap:data.ecpMap}};
        if(!changes||!Object.hasOwn(changes,k))throw Error(t('Missing setting','設定がありません')+' · '+k);
        if(id==='Override'){
          const name=norm(changes.basis);
          if(!Object.hasOwn(shortlist(p),name))throw Error('Unknown basis');
          node.value=shortlist(p)[name];return;
        }
        const next={...p,...changes};
        if(changes.pyscf)next.pyscf={...p.pyscf,...changes.pyscf};
        if(changes.ecp&&changes.ecp!=='custom'&&next.pyscf?.ecpMap){next.pyscf={...next.pyscf};delete next.pyscf.ecpMap}
        if(next.ecp==='custom'){
          if(!Object.keys(next.pyscf?.ecpMap||{}).length)throw Error('Missing ecpMap');
          PySCFOptions.atomSettings(m.atoms,next.basis,{...PySCFOptions.defaults,...next.pyscf,ecp:next.ecp,basisMap:next.basisMap,customBases:next.customBases});
        }
        stage(next);
      };
    };
    for(const id of [...fields,'Override'])bindChoice(id);
    for(const id of [...fields,'XC'])by(id).oninput=()=>{
      if(id==='Engine')implicitEngine=false;
      if(id==='Ecp'&&by(id).value!=='custom'&&p.pyscf)delete p.pyscf.ecpMap;
      refresh();
    };
    by('Import').dataset.fileFor='planFile';by('Upload').dataset.fileFor='planInput';
    write();refresh();
    by('Candidates').onclick=e=>{
      const b=e.target.closest('[data-candidate]');if(!b)return;
      if(b.dataset.status==='unsupported')return notify(b.title);
      implicitEngine=false;by('Engine').value=b.dataset.candidate;refresh();
    };
    let proposals=[];
    const proposal=()=>proposals[by('Suggested').querySelector('input:checked')?.value]?.next;
    function explain(){
      const box=by('Suggested'),selected=box.querySelector('input:checked')?.value;
      proposals=RunInsights.suggest(box,m,p,by('Goal').value,info,selected).all;
      by('UseSuggestion').disabled=!proposal()||dirtyRoute||dirtyJSON;
    }
    by('Goal').onchange=explain;
    by('Suggest').onclick=()=>{
      by('Guide').hidden=!by('Guide').hidden;
      if(!by('Guide').hidden){
        by('Goal').value=({opt:'geometry',freq:'frequencies',optfreq:'minimum',tda:'excitation',tddft:'excitation'})[p.task]||'screen';
        by('Suggested').replaceChildren();explain();
      }
    };
    by('UseSuggestion').onclick=safe(()=>{
      if(dirtyJSON||dirtyRoute)throw Error(t('Apply pending edits first.','編集中の入力を先に反映してください。'));
      const next=proposal();stage(next);by('Guide').hidden=true;
    });
    attach('Method',Calculation.methods,refresh);attach('Basis',()=>shortlist(p),refresh);attach('Override',()=>shortlist(p),()=>{});
    by('Star').title=t('Favorite','お気に入り');
    by('Star').onclick=()=>{
      if(!Object.hasOwn(shortlist(p),p.basis))return;
      const favorites=new Set(store.basisFavorites||[]);
      if(favorites.has(p.basis))favorites.delete(p.basis);else favorites.add(p.basis);
      store.basisFavorites=[...favorites];save();refresh();
    };
    by('Route').oninput=()=>{dirtyRoute=true;refresh()};
    by('Route').onkeydown=e=>{if(e.key!=='Enter')return;e.preventDefault();e.stopPropagation();try{
      if(dirtyJSON)throw Error('Apply the JSON edits first');
      stage(Calculation.parse(e.target.value,p));
    }catch(err){error(err.message,err.candidates)}};
    by('Json').oninput=()=>{dirtyJSON=true;error(t('Apply JSON to update fields.','JSONを反映してください。'))};
    by('Read').onclick=safe(()=>stage(JSON.parse(by('Json').value)));
    by('Upload').onclick=()=>by('Input').click();
    by('Input').onchange=safe(async()=>{const file=by('Input').files[0];if(!file||file.size>1048576)throw Error('1 MiB');stage(JSON.parse(await file.text()))});
    by('Download').onclick=safe(()=>{persist();download('calculation.json',JSON.stringify(p,null,2),'application/json')});
    by('Save').onclick=safe(()=>{persist();notify(t('Preset saved for the next structure.','次の分子にも使う設定を保存しました。'))});
    if(paired()){
      by('Push').onclick=safe(async()=>{persist();const res=await studyAPI.call('setPlan',{options:p,molecule:m,expectedRevision:revision,actor:'GUI'});revision=res.revision;notify('✓ v'+revision)});
      by('Pull').onclick=safe(async()=>{const res=await studyAPI.call('getPlan');if(!res.molecule||!sameMol(res.molecule,m))throw Error(t('No shared settings for this structure.','同じ構造の共有設定がありません。'));stage(res.options);revision=res.revision;notify('✓ v'+revision)});
    }
    for(const command of ['Assign','Clear'])by(command).onclick=safe(()=>{
      const target=by('Target').value,items=target==='selected'?view.selected.map(i=>String(i+1)):[target.replace('atom:','')];
      if(!items.length)throw Error(t('Select atoms on the canvas first.','先に3D画面で原子を選択してください。'));
      const basis=norm(by('Override').value);if(command==='Assign'&&!Object.hasOwn(shortlist(p),basis))throw Error('Unknown basis · '+basis);
      for(const k of items){if(command==='Assign')p.basisMap[k]=basis;else delete p.basisMap[k]}
      refresh();
    });
    by('Map').onclick=safe(()=>{
      persist();view.basisColors=view.basisColors?null:state.m.atoms.map((a,i)=>color(p.basisMap[i+1]||p.basisMap[a.el]||p.basis));
      if(view.basisColors){setMode('structure');notify(t('Select Color map again to restore element colors.','「色分け」をもう一度押すと元素色に戻ります。'))}
      scene.update();close();
    });
    basisEditor(read,refresh,info);
    const nativeApply=()=>{const s=job.spec;state.m.basisSet=s.basis;state.m.multiplicity=s.multiplicity;state.m.charge=s.charge;state.m.frozenCore=false;state.method=s.method;invalidate();if(s.task==='sp')close()};
    by('Details').onclick=safe(async()=>{
      persist();const s=job.spec;
      if(p.resources==='slurm')return download('aether.sh',job.deck);
      if(s.engine==='pyscf')return openPySCFJob(s);
      if(s.engine==='orca')return openOrcaLab(s);
      if(s.engine==='native'){nativeApply();if(s.task==='sp')actions.configure();else globalThis.configureVibration(s.task);return}
      if(job.deck)return download('input.gjf',job.deck);
      download('engine-input.json',JSON.stringify(s,null,2),'application/json');
    });
    by('Run').onclick=safe(async()=>{
      persist();const s=job.spec;
      if(job.operation==='budget')throw Error(by('Status').textContent);
      if(job.operation==='export')return download('aether.sh',job.deck);
      if(job.operation==='connect')return actions.engineManager();
      if(s.engine==='native'){
        nativeApply();
        if(s.task==='sp')calculate();
        else globalThis.runVibration({...s,atoms:state.m.atoms,basisSet:s.basis,frozenCore:false});
        return;
      }
      const b=by('Run');b.disabled=true;
      try{
        await studyAPI.call('preflight',{spec:s});
        const rec=await studyAPI.call('submit',{spec:s,reason:'Calculation · '+job.route});
        if(b.isConnected&&panel.open){close();actions.taskPanel()}
        notify('#'+rec.id);
      }
      finally{b.disabled=false}
    });
    if(basisOnly){by('Mixed').open=true;by('Library').open=true;by('Mixed').scrollIntoView({block:'start'})}
  }
  actions.calculation=()=>open();
  actions.basisLab=()=>open(true);
  actions.engineManager=async()=>{
    const info=await approved();
    const cards=Object.entries(engines).slice(1).map(([id,name])=>{
      const ready=id==='native'||info.engines.includes(id);
      const usage={native:'STO-3G · 3-21G · 6-31G',pyscf:'HF · DFT · CCSD · CASSCF',psi4:'DF · DLPNO',orca:'RIJCOSX · DLPNO · ORCA Advanced',gaussian:'Gaussian 16'}[id];
      return '<div class="plane"><b>'+esc(name)+'</b>'+stat(ready?t('Ready','利用可能'):t('Not connected','未接続'),ready?'●':'—')+'<p>'+esc(usage)+'</p>'+
        (ready?'<button class="btn" data-use="'+id+'">'+t('Set up calculation','計算条件へ')+'</button>':btn(id==='orca'?'orcaLab':id==='gaussian'?'inputDeck':'jobs',t('Connection & inputs','接続・入力')))+'</div>';
    }).join('');
    show(t('Calculation engines','計算エンジン'),'', '<div class="calcUI" translate="no">'+cards+
      '<div class="plane"><b>GPU4PySCF</b><p>'+t('Probe and compare CPU/GPU in Accuracy. Installation requires a matching CUDA environment.','精度検証でCPUとGPUを比較します。導入には互換性のあるCUDA環境が必要です。')+'</p>'+btn('accuracy',t('Accuracy','精度検証'))+'</div></div>'+
      '<p>'+t('Desktop detects its bundled engines at launch. ORCA and Gaussian require separately installed, authorized executables. Aether Web runs small jobs here and exports other inputs.','Desktopは同梱エンジンを起動時に検出します。ORCAとGaussianには利用許可のある別途導入済みの実行環境が必要です。Webでは小規模計算と他エンジンの入力作成ができます。')+'</p>'+bar(btn('jobs',t('Job center','ジョブ管理'))+btn('packages',t('Add a package','パッケージ追加'))),true);
    for(const el of $$('#panel [data-use]'))el.onclick=()=>open(false,{engine:el.dataset.use});
  };
  function enhanceJobInputs(){
    for(const id of ['jobsBasis','jobsMethod']){
      const s=$('#'+id);if(!s||$('#'+id+'Find'))continue;
      const x=document.createElement('input'),dl=document.createElement('datalist');
      x.id=id+'Find';dl.id=x.id+'List';x.setAttribute('list',dl.id);x.autocomplete='off';x.spellcheck=false;
      x.placeholder=t('Search or type…','入力または検索…');x.setAttribute('aria-label',s.closest('label').firstChild.textContent+' · Search');
      s.closest('label').append(x,dl);
      const choices=()=>{dl.replaceChildren(...[...s.options].filter(o=>!o.disabled).map(o=>new Option(o.text,o.value)))};
      x.onfocus=choices;
      const commit=()=>{
        const hit=[...s.options].find(o=>!o.disabled&&[o.text,o.value].some(y=>norm(y)===norm(x.value)));
        if(hit){s.value=hit.value;s.dispatchEvent(new Event('change',{bubbles:true}));x.value='';x.setCustomValidity('')}
        else if(x.value){x.setCustomValidity(t('Unknown setting. Open Calculation for custom inputs.','未対応の設定です。独自基底は計算条件で登録できます。'));x.reportValidity()}
      };
      x.onchange=commit;x.oninput=()=>x.setCustomValidity('');
      x.onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();commit()}};
    }
  }
  globalThis.PlanUI={open,enhanceJobInputs,validateLibrary};
})();
