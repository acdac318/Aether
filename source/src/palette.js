'use strict';
// The command catalog follows the menu registry, not the raw actions object.
// Most actions in that object are private handlers that require a specific form.
(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const groups={file:['File','ファイル'],edit:['Structure','構造'],view:['View','表示'],calc:['Calculate','計算'],analysis:['Results','結果'],research:['Workflows','ワークフロー'],tools:['Extensions','拡張機能'],help:['Help','ヘルプ']};
  const aliases={
    purposeTools:'Beginner Student Researcher Developer Agent tools by goal 目的別 初心者 学生 研究者 開発者 エージェント',
    calculation:'calculation settings input method basis keyword 条件 手法 基底関数 キーワード',
    dynamics:'geometry optimize frequency opt freq ir Hessian 最適化 振動数 赤外',
    photo:'CIS UV Vis absorption photochemistry 吸収 紫外 可視 光化学',
    lightStudy:'excited states emission TDA fluorescence 励起状態 発光 蛍光',
    atomPimd:'PIMD quantum atoms periodic path integral 周期系 経路積分',
    dmrgStudy:'DMRG molecular active space Hubbard Heisenberg MPS 密度行列繰り込み群',
    targetGrid:'adaptive grid minimum energy accuracy cost gap 精度 省計算 最小 エネルギー ギャップ',
    observableStudy:'goal proton localization adaptive PES PSII His190 H D qubit error 誤差 目標 研究目的 プロトン 量子回路 反証',
    crystalStudy:'DFPT Allen Heine Cardona AHC X2C electron phonon EPC17 scattering gradients NEO DFT 量子核 電子フォノン 散乱時間 解析勾配 periodic NEO BSE optical absorption exciton dielectric phonon temperature isotope shift carrier mobility conductivity defects topological Chern Berry curvature magnetism spin orbit SOC 結晶 半導体 物性 欠陥 吸収 励起子 誘電 フォノン 伝導率 移動度 磁性 同位体 温度',
    bandGap:'crystal bands electronic structure DOS PDOS effective mass 結晶 バンドギャップ 有効質量',
    neoStudy:'NEO nuclear electron orbital hydrogen isotope 量子核 水素 同位体',
    experiments:'experimental spectra FTIR IR NMR MS spectroscopy 実験スペクトル 核磁気共鳴 質量分析',
    orbitalDiagram:'molecular orbital diagram HOMO LUMO Excel xlsx 軌道準位',
    energyLevels:'reaction diagram Excel xlsx 反応エネルギー',
    inputDeck:'Gaussian ORCA input job editor 入力ファイル',chatPlan:'run link chatgpt web チャット リンク',
    agents:'AI agent MCP Codex Claude AI連携',cluster:'Slurm HPC supercomputer スパコン',
    packages:'GitHub Aether Package パッケージ',methodLab:'custom 自作 独自手法',
    formula:'structure editor sketch formula 2D SMILES 化学式 構造式',sheet:'coordinates XYZ Excel 座標',
    materials:'crystal periodic perovskite slab 結晶 界面 材料 ペロブスカイト',
    proteins:'protein PDB mmCIF タンパク質',pes:'potential energy surface contour ポテンシャル 等高線',
    pathNEB:'nudged elastic band 反応経路',md:'molecular dynamics MD 分子動力学',
    qmmm:'QM/MM QMMM',motion:'movie animation MP4 video 動画',settings:'appearance theme color background 背景 設定',
    bundle:'save project 保存',import:'open file 開く',camera:'capture lock image PNG 固定 写真',run:'run stop 実行 中止'
  };
  const extra=[
    ['languages','help','Language','言語'],
    ['accuracy','research','Accuracy','精度設定'],
    ['pathNEB','calc','NEB · reaction path','NEB · 反応経路'],
    ['pathScan','calc','Relaxed scan','緩和スキャン'],
    ['pathConstraints','calc','Constrained optimization','拘束最適化'],
    ['pathIRC','calc','IRC · intrinsic reaction coordinate','IRC · 固有反応座標'],
    ['pathMECP','calc','MECP · crossing point','MECP · 交差点'],
    ['solvate','calc','Explicit solvent','明示的溶媒'],
    ['interactions','calc','Molecular interactions','分子間相互作用'],
    ['eprInput','calc','ORCA · EPR input','ORCA · EPR 入力','goalRoute',{route:'eprInput'}],
    ['nmrInput','calc','Gaussian · NMR input','Gaussian · NMR 入力','goalRoute',{route:'nmrInput'}],
    ['excitedInput','calc','Gaussian · excited-state input','Gaussian · 励起状態入力','goalRoute',{route:'excitedInput'}],
    ['density','view','Electron density','電子密度','wbSurface',{id:'density'}],
    ['esp','view','ESP · electrostatic potential','ESP · 静電ポテンシャル','wbSurface',{id:'esp'}],
    ['structure','view','Structure view','構造表示','mode',{key:'structure'}],
    ['resetZoom','view','Reset zoom','拡大率を戻す']
  ];
  // These are shortcuts to existing editors. A role never changes the study,
  // submits a job, loads an example or grants an agent access.
  const views={
    Beginner:[
      ['sheet','See where each atom sits.','今の分子をつくる原子と位置を見ます。'],
      ['calculation','Review the calculation before you start.','この分子で何を調べるか選び、条件を確認します。'],
      ['history','Find a result from an earlier calculation.','前に計算した結果を探します。'],
      ['learnAll','Try a guided example in a separate tab.','別の画面で、図を見ながら操作を練習できます。']
    ],
    Student:[
      ['dynamics','Find the shape that settles and see how it vibrates.','落ち着きやすい形と、原子の揺れ方を調べます。'],
      ['pes','Plot energy as you stretch a bond.','結合を伸ばしたときのエネルギーをグラフにします。'],
      ['photo','Check which light a molecule absorbs.','分子がどんな光を吸収するか調べます。'],
      ['experiments','Compare calculated peaks with measurements.','計算と測定のグラフを重ね、山の位置を比べます。']
    ],
    Researcher:[
      ['inputDeck','Inspect the exact Gaussian or ORCA input.','Gaussian・ORCA の入力原文と条件を確認します。'],
      ['basisLab','Choose the basis for specific elements or atoms.','元素や原子ごとに使う基底関数を選びます。'],
      ['tuning','Review convergence and symmetry settings.','電子状態の収束条件と対称性を確認します。'],
      ['diagnostics','Check a failed calculation log before retrying.','失敗した計算のログから、再計算の前に原因を調べます。']
    ],
    Developer:[
      ['newMethod','Write an energy expression for a pair of atoms.','原子の組に使うエネルギーの式を書きます。'],
      ['methodLab','Prepare a Python method and a reference calculation.','Python で新しい手法と比較用の計算を用意します。'],
      ['packages','Review a package, its source and permissions.','拡張機能の内容や出典、必要な権限を確認します。'],
      ['extensions','Inspect the steps for importing a GitHub extension.','GitHub から手法を取り込む手順を確認します。']
    ],
    Agent:[
      ['agents','Set up Codex or Claude with MCP.','Codex や Claude を MCP でつなぐ手順を確認します。'],
      ['conditions','Review which settings to share for this molecule.','この分子の計算条件を確認して、共有の準備をします。'],
      ['chatPlan','Review a calculation plan from a chat before running it.','チャットが作った計算計画を、実行前に確認します。'],
      ['study','Check the research log or how to connect to it.','研究記録や、計算履歴を共有するための接続方法を見ます。']
    ]
  };
  const viewKey='aether.shortcuts.role';
  let role='';
  try{
    const saved=localStorage.getItem(viewKey);
    if(Object.hasOwn(views,saved))role=saved;
  }catch{}
  actions.purposeTools=()=>{
    const names=Object.fromEntries(Object.keys(views).map((id,i)=>[id,t(id,id+' · '+['はじめて','学習','研究','開発','AI 連携'][i])]));
    show(t('Tools by goal','目的別の操作'),'',
      '<section id="purposeTools" translate="no">'+
      '<label>'+t('Which tools do you need?','使いたい操作を選ぶ')+'<select id="purposeRole">'+
      Object.entries(names).map(([id,name])=>'<option value="'+id+'">'+esc(name)+'</option>').join('')+'</select></label>'+
      '<p class="small">'+t('Only the shortcuts change. Your molecule and calculation settings stay the same.','変わるのは操作の一覧だけです。今の分子や計算条件は変わりません。')+'</p>'+
      '<div class="list" id="purposeChoices"></div>'+
      '<div class="row between" style="flex-wrap:wrap;margin-top:12px"><small role="status" id="purposeStatus"></small>'+
      btn('purposeReset',t('Reset shortcuts','表示を戻す'),'','link')+'</div></section>');
    const picker=$('#purposeRole'),choices=$('#purposeChoices'),status=$('#purposeStatus');
    let persistent=true;
    function renderChoices(){
      const current=role||'Beginner';
      picker.value=current;
      const registry=new Map(catalog().map(row=>[row.id,row.label]));
      choices.innerHTML=views[current].map(([id,en,jp])=>choice('purposeOpen','',esc(registry.get(id)),esc(t(en,jp)),'data-target="'+id+'"')).join('');
      status.textContent=!persistent?t('This tab only','この画面でのみ有効'):role?
        t('Saved on this device · Ctrl K for quick access','この端末に保存しました · Ctrl K で呼び出し'):
        t('Choose a view to remember it here.','選んだ表示をこの端末に保存します。');
      $('#purposeTools [data-action=purposeReset]').hidden=!role;
    }
    picker.onchange=()=>{
      if(!Object.hasOwn(views,picker.value))return;
      role=picker.value;
      try{localStorage.setItem(viewKey,role);persistent=true}catch{persistent=false}
      renderChoices();
    };
    renderChoices();
  };
  actions.purposeReset=()=>{
    try{localStorage.removeItem(viewKey)}catch{}
    role='';actions.purposeTools();
  };
  actions.purposeOpen=el=>{
    const id=el.dataset.target;
    if(!views[role||'Beginner'].some(([key])=>key===id)||typeof actions[id]!=='function')return;
    // Some tools accept a plan as their second argument. Never forward the click event.
    const button=document.createElement('button');button.dataset.action=id;
    return actions[id](button);
  };
  const confirm=new Set(['run','editNew','undoEdit','redoEdit','bundle','json','csv','resume']);
  const fold=s=>s.normalize('NFKC').toLowerCase().replace(/[\s./··•…+_—–-]+/gu,'');
  function catalog(){
    const byId=new Map();
    const add=(id,category,raw,shortcut='',action=id,data={},others='')=>{
      if(!Object.hasOwn(actions,action)||typeof actions[action]!=='function')return;
      const group=t(...groups[category]),label=globalThis.localLabel(raw).replace(/…$/,'');
      const keys=fold([id,raw,label,others,translations.en[raw]||'',aliases[id]||'',...groups[category]].join(' '));
      if(byId.has(id)){byId.get(id).keys+=' '+keys;return}
      byId.set(id,{id,group,label,shortcut,action,data,keys,confirm:confirm.has(id)});
    };
    for(const [category,items] of Object.entries(menuEntries()))for(const [id,raw,hint] of items)add(id,category,raw,hint);
    for(const [id,category,en,ja,act,data] of extra)add(id,category,t(en,ja),'',act,data,en+' '+ja);
    const rows=[...byId.values()];
    if(!role)return rows;
    const priority=new Map(views[role].map(([id],i)=>[id,i]));
    return rows.sort((a,b)=>(priority.get(a.id)??rows.length)-(priority.get(b.id)??rows.length));
  }
  function search(rows,query){
    const words=String(query).trim().split(/\s+/u).map(fold).filter(Boolean);
    if(!words.length)return rows;
    const term=words.join('');
    const score=row=>{
      const label=fold(row.label);
      if(term==='neo'&&row.id==='neoStudy')return -1;
      return label===term||fold(row.id)===term?0:label.startsWith(term)?1:label.includes(term)?2:3;
    };
    return rows.filter(r=>words.every(w=>r.keys.includes(w))).sort((a,b)=>score(a)-score(b));
  }
  // Expose plain snapshots only. No executable callback or form value leaves this closure.
  globalThis.AetherPalette=Object.freeze({
    get role(){return role},
    list:(query='')=>search(catalog(),query).map(({id,label,group,shortcut,confirm})=>({id,label,group,shortcut,requiresConfirmation:confirm}))
  });
  const style=document.createElement('style');
  style.textContent=`
  #commandKey{flex:none;font-size:12px;line-height:1.2;font-weight:550;padding:6px 8px;min-height:29px;border-radius:6px;background:var(--gray);white-space:nowrap}
  #commandKey:hover{color:var(--linkcolor)}
  #commandPalette{width:min(580px,calc(100% - 24px));margin:clamp(16px,13dvh,136px) auto auto;border-radius:15px;overflow:hidden;padding:0;max-height:78dvh;color:var(--ink);font:inherit}
  #commandPalette[open]{display:flex;flex-direction:column}
  #commandPalette::backdrop{background:rgba(18,27,42,.24);backdrop-filter:blur(3px)}
  #commandPalette .cmdTop,#commandPalette .cmdBottom,#commandPalette [role=option]{display:flex;gap:10px;align-items:center;padding:12px 16px}
  #commandPalette .cmdTop{padding-block:14px}
  #commandQuery{background:transparent!important;color:inherit;outline:0;border:0;padding:0;min-width:0;flex:1;font:inherit;font-size:18px;box-shadow:none}
  #commandEscape{font:inherit;font-size:12px;background:var(--gray);border-radius:6px;padding:6px 10px}
  #commandResults{overflow:auto;overscroll-behavior:contain;min-height:0;padding:3px 7px 7px;max-height:min(440px,54dvh);scrollbar-width:thin}
  #commandPalette [role=option]{min-height:43px;padding:9px 12px;border-radius:8px;cursor:pointer;overflow-wrap:anywhere;line-height:1.32}
  #commandPalette [role=option]:hover{background:var(--gray)}
  #commandPalette [role=option][aria-selected=true]{background:var(--soft);color:var(--linkcolor)}
  #commandPalette [role=option] span{flex:1;min-width:0}
  #commandPalette [role=option] small,#commandPalette kbd{font:inherit;font-size:12px;color:var(--muted);max-width:30%}
  #commandPalette .cmdBottom{background:var(--field);font-size:12px;color:var(--muted);justify-content:space-between}
  #commandPalette .cmdNone{padding:22px;text-align:center;color:var(--muted)}
  #commandPalette [hidden]{display:none!important}
  #commandConfirm{background:var(--blue);color:var(--accent-text);padding:7px 15px;border-radius:7px}
  @media(max-width:500px){#commandPalette kbd{display:none}#commandPalette [role=option]{font-size:14px}}
  @media(max-width:375px),(min-width:833px) and (max-width:1020px){#commandKey{font-size:11px;padding-inline:5px}}
  @media(prefers-reduced-motion:reduce){#commandPalette[open],#commandPalette::backdrop{animation:none}}
  `;
  document.head.append(style);
  const dlg=document.createElement('dialog');
  dlg.id='commandPalette';dlg.translate=false;
  dlg.innerHTML=`<div class="cmdTop"><input id="commandQuery" role="combobox" aria-autocomplete="list" aria-controls="commandResults" aria-expanded="true" aria-describedby="commandHint" autocomplete="off" spellcheck="false" autofocus><button type="button" id="commandEscape">Esc</button></div>
    <div role="listbox" id="commandResults"></div>
    <div class="cmdBottom"><span id="commandCount" role="status"></span><span id="commandHint"></span><button type="button" id="commandConfirm" hidden></button></div>`;
  document.body.append(dlg);
  const input=$('#commandQuery'),list=$('#commandResults'),hint=$('#commandHint'),check=$('#commandConfirm'),count=$('#commandCount');
  const key=document.createElement('button');
  key.id='commandKey';key.type='button';key.translate=false;
  key.textContent=/Mac|iPad|iPhone/.test(navigator.platform)?'⌘ K':'Ctrl K';
  key.setAttribute('aria-keyshortcuts','Control+K Meta+K');
  key.setAttribute('aria-haspopup','dialog');key.setAttribute('aria-controls',dlg.id);
  $('#themeToggle').before(key);
  function labels(){
    const name=t('Command palette','コマンドパレット');
    key.title=name+' · '+key.textContent;key.setAttribute('aria-label',name);dlg.setAttribute('aria-label',name);
    $('#commandEscape').setAttribute('aria-label',t('Close command palette','コマンドパレットを閉じる'));
    check.textContent=t('Confirm','確定');list.setAttribute('aria-label',t('Commands','コマンド一覧'));
  }
  labels();new MutationObserver(labels).observe(document.documentElement,{attributes:true,attributeFilter:['lang']});
  let rows=[],visible=[],index=0,previous,scope;
  // Inside a form, move focus only. The original dialog and its unsaved input stay intact.
  function controls(form){
    const nodes=form.querySelectorAll('button,input:not([type=hidden]),select,textarea,summary,a[href]');
    return [...nodes].filter(n=>n.getClientRects().length&&!n.matches(':disabled,[aria-disabled=true]')).flatMap(node=>{
      const label=(node.getAttribute('aria-label')||node.title||node.labels?.[0]?.innerText||node.innerText||node.placeholder||node.id||'').trim().replace(/\s+/g,' ').slice(0,105);
      return label?[{node,label,keys:fold(label+' '+node.id),group:t('Focus','移動')}]:[];
    });
  }
  function select(next){
    list.children[index]?.setAttribute('aria-selected','false');index=next;
    check.hidden=true;
    hint.textContent=scope?t('Enter to focus','Enter で移動'):t('↑ ↓   Navigate      Enter   Select','↑ ↓  移動　Enter  選択');
    const row=list.children[index];
    if(!visible.length){input.removeAttribute('aria-activedescendant');return}
    row.setAttribute('aria-selected','true');input.setAttribute('aria-activedescendant',row.id);row.scrollIntoView({block:'nearest'});
  }
  function render(){
    visible=search(rows,input.value);list.replaceChildren();
    visible.forEach((item,i)=>{
      const node=document.createElement('div');
      node.id='cmdChoice'+i;node.setAttribute('role','option');node.setAttribute('aria-selected','false');
      if(item.id)node.dataset.command=item.id;
      for(const [tag,value] of [['span',item.label],['kbd',item.shortcut],['small',item.group]]){
        if(value){const x=document.createElement(tag);x.textContent=value;node.append(x)}
      }
      node.onmousedown=e=>e.preventDefault();
      node.onclick=()=>{select(i);activate()};
      list.append(node);
    });
    if(!visible.length){
      const none=document.createElement('div');none.className='cmdNone';
      none.textContent=t('No matching commands','該当するコマンドはありません');list.append(none);
    }
    count.textContent=visible.length+' / '+rows.length;list.scrollTop=0;select(0);
  }
  function open(){
    if(dlg.open){input.focus();input.select();return}
    if(!state.m)return;
    previous=document.activeElement;hideMenu();
    scope=document.querySelector('dialog[open]');
    rows=scope?controls(scope):catalog();
    input.placeholder=scope?t('Find a control in this dialog','この画面の操作を検索'):t('Search commands','コマンドを検索');
    input.setAttribute('aria-label',input.placeholder);input.value='';
    dlg.showModal();render();input.focus();
  }
  function dismiss(){
    dlg.close();if(previous?.isConnected)previous.focus({preventScroll:true});
    rows=[];visible=[];list.replaceChildren();input.value='';check.hidden=true;
  }
  async function activate(confirmed=false){
    const item=visible[index];if(!item||!dlg.open)return;
    if(item.node){dismiss();if(item.node.isConnected)item.node.focus();return}
    const fresh=catalog().find(x=>x.id===item.id);
    if(!fresh||fresh.label!==item.label||document.querySelector('dialog[open]:not(#commandPalette)')){
      dismiss();notify(t('Workspace changed. Search again.','状態が変わりました。再度検索してください。'));return;
    }
    if(item.confirm&&!confirmed){
      hint.textContent=item.label+'?';check.hidden=false;check.focus();return;
    }
    dismiss();
    const button=document.createElement('button');button.dataset.action=item.action;Object.assign(button.dataset,item.data);
    try{await actions[item.action](button)}catch(e){notify(e.message)}
  }
  key.onclick=open;check.onclick=()=>activate(true);$('#commandEscape').onclick=dismiss;
  input.oninput=render;
  dlg.oncancel=e=>{e.preventDefault();dismiss()};
  dlg.onclick=e=>{if(e.target===dlg){const r=dlg.getBoundingClientRect();if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)dismiss()}};
  window.addEventListener('keydown',e=>{
    if(e.defaultPrevented||e.isComposing||e.keyCode===229)return;
    if((e.metaKey||e.ctrlKey)&&!e.altKey&&!e.shiftKey&&e.key.toLowerCase()==='k'){
      e.stopImmediatePropagation();e.preventDefault();if(!e.repeat)open();return;
    }
    if(!dlg.open)return;
    e.stopImmediatePropagation();
    if(e.key==='Escape'){e.preventDefault();dismiss();return}
    if(e.key==='Enter'){
      if(e.repeat||e.ctrlKey||e.metaKey||e.shiftKey||e.altKey){e.preventDefault();return}
      if(e.target===input){e.preventDefault();activate()}
    }else if(['ArrowDown','ArrowUp'].includes(e.key)&&visible.length){
      e.preventDefault();input.focus();select((index+(e.key==='ArrowDown'?1:-1)+visible.length)%visible.length);
    }
  },true);
})();
