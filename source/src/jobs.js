// Optional same-origin job center. A standalone file or hosted Web build
// has no secret and therefore makes no engine requests.
;(() => {
  'use strict';
  const names={orca:'ORCA',gaussian:'Gaussian 16',pyscf:'PySCF',psi4:'Psi4'};
  const phases={queued:'待機中',running:'計算中',stopping:'停止処理中',stopped:'停止',done:'完了',failed:'失敗'};
  const types={sp:'一点エネルギー',opt:'構造最適化',freq:'振動数',optfreq:'最適化 ＋ 振動数'};
  const methods={rhf:'RHF',uhf:'UHF',pbe0:'PBE0',b3lyp:'B3LYP',mp2:'MP2'};
  const bases={'sto-3g':'STO-3G','6-31g':'6-31G','cc-pvdz':'cc-pVDZ'};
  const allTasks={...types,tda:'TDA',tddft:'TDDFT / TDHF'};
  const sessionKey='aether:job-session', command='node bridge/research.cjs';
  let token='',timer,revision=0,latest='',engine='',machine={},wsl=false;
  const local=location.origin==='http://127.0.0.1:4317';
  const launch=local&&/^#jobs=([0-9a-f]{64})$/.exec(location.hash);
  if(launch){
    token=launch[1];
    history.replaceState(null,'',location.pathname);
    try{sessionStorage.setItem(sessionKey,token)}catch{}
  }else if(local){
    try{token=sessionStorage.getItem(sessionKey)||''}catch{}
  }
  function stopPolling(){clearTimeout(timer);revision++}
  panel.addEventListener('close',stopPolling);

  function setup(message=''){
    stopPolling();
    show('ジョブ管理','',`
      <div class="row between">${named()}<span class="small">未接続</span></div>
      ${message?'<div class="note error">'+esc(message)+'</div>':''}
      <h3>この PC の計算エンジンを使う</h3>
      <p>ORCA、Gaussian 16、PySCF を使った計算を順番に実行し、結果やログをここで確認できます。すでに利用できるエンジンと Node.js が必要です。</p>
      <div class="list"><b>1　Aether Kit のフォルダーで実行</b>
        <div class="note mono">${command}</div>
        ${bar(btn('jobsCopy','コマンドをコピー','','link')+'<span class="small">PySCF · Node.js</span>')}
        <p>${t('Open Aether-Research.cmd from the Windows download or Aether Research.app on macOS. Both include PySCF.','Windows 同梱版の Aether-Research.cmd または Mac 同梱版の Aether Research.app を開きます。どちらも PySCF を含みます。')}</p>
      </div>
      <div class="list"><b>2　ターミナルに表示された専用 URL を開く</b>
        <p>専用 URL は共有しないでください。この分子を使うには、プロジェクトを保存して接続先の画面で読み込みます。</p>
      </div>
      ${bar(btn('native','入力ファイルだけ作る')+primary('jobsPlanOffline','Plan resources…'))}`,true);
  }
  async function api(action,extra={}){
    if(!local||!token)throw Error('起動時の専用 URL を開いてください。');
    let response;
    try{
      response=await fetch('/api/jobs',{method:'POST',headers:{'Content-Type':'application/json','X-Aether-Session':token,...(action==='study'?{'X-Aether-Import':'study'}:action==='reuse-import'?{'X-Aether-Import':'reuse'}:{})},
        credentials:'omit',redirect:'error',body:JSON.stringify({action,...extra})});
    }catch{throw Error('ジョブ管理に接続できません。ターミナルの起動状態を確認してください。')}
    if(response.status===403||response.status===404){
      token='';
      try{sessionStorage.removeItem(sessionKey)}catch{}
      throw Error('ターミナルに表示された最新の専用 URL を開いてください。');
    }
    const obj=await response.json();
    if(!response.ok)throw Error(obj.error||'リクエストに失敗しました。');
    if(Array.isArray(obj.jobs)&&['list','enqueue','retry','recover','stop'].includes(action))globalThis.TaskDesk?.jobs(obj.jobs);
    return obj;
  }
  globalThis.studyAPI=Object.freeze({ready:()=>local&&!!token,call:(op,params={})=>api('study',{...params,op}),
    reviewPackage:(url,digest)=>api('package-review',{url,digest,language:globalThis.interfaceLanguage==='ja'?'ja':'en'})});
  globalThis.orcaJobAPI={ready:()=>local&&!!token,list:()=>api('list'),enqueue:spec=>api('enqueue',{spec})};
  globalThis.layerJobAPI=Object.freeze({
    ready:()=>local&&!!token,
    list:()=>api('list'),
    submit(spec){
      if(spec?.engine!=='pyscf'||spec.task!=='sp'||spec.autoRetry)throw Error('Expected one PySCF single point.');
      return api('enqueue',{spec,policy:'private'});
    },
    result:id=>api('result',{id})
  });
  const action=(name,title,id,cls='chip')=>btn(name,title,'',cls,'data-id="'+id+'"');
  function list(jobs,scheduler){
    const box=$('#localJobs');
    if(!box)return;
    const serial=JSON.stringify(jobs);
    if(serial===latest&&!jobs.some(j=>j.status==='running'))return;
    latest=serial;
    const running=jobs.filter(j=>j.status==='running'||j.status==='stopping').length;
    const waiting=jobs.filter(j=>j.status==='queued').length;
    $('#localJobCount').textContent=running+' '+t('running','件実行中')+' · '+waiting+' '+t('waiting','件待機')+(scheduler?'　'+scheduler.usedCores+'/'+scheduler.maxCores+' CPU · '+scheduler.usedMemoryMB+'/'+scheduler.maxMemoryMB+' MiB':'');
    if(!jobs.length){
      box.innerHTML='<div class="note">まだジョブはありません。CPU・メモリ枠内で実行します。</div>';
      return;
    }
    const previous=new Map([...box.querySelectorAll('[data-job]')].map(node=>[node.dataset.job,node]));
    if(!previous.size)box.replaceChildren();
    for(const j of jobs){
      const key=String(j.id),old=previous.get(key);
      if(old&&old.dataset.row===JSON.stringify(j)&&j.status!=='running')continue;
      const item=document.createElement('section');
      item.dataset.row=JSON.stringify(j);item.dataset.job=key;item.dataset.status=j.status;
      item.dataset.restarted=j.restartedAs||'';
      item.className='list';
      item.style.cssText='padding:14px 0;border-top:1px solid #e9e9e9;overflow-wrap:anywhere';
      const active=['queued','running','stopping'].includes(j.status);
      const elapsed=j.ended&&j.started?'　'+((j.ended-j.started)/1000).toFixed(1)+' 秒':'';
      const energy=Number.isFinite(j.energy)?'<b style="font-variant-numeric:tabular-nums">'+num(j.energy,9)+' Ha</b>':'';
      const buttons=[
        j.status==='done'?action('jobsOpen','結果を開く',j.id,'btn primary')+action('jobsSave','JSON 保存',j.id):'',
        j.status==='done'&&j.engine==='pyscf'?action('jobsDetails',t('Details','詳細解析'),j.id):'',
        j.reuse?.source==='local'?action('jobsShare',t('Share result','結果を共有'),j.id):'',
        j.checkpoint&&!j.gbw?action('jobsCheckpoint',t('Restart','再開')+' · '+esc(j.checkpoint.kind),j.id):'',
        j.gbw?action('jobsGBW',t('Restart · GBW','GBW から再開'),j.id):'',
        j.status==='done'&&j.engine==='orca'?action('jobsProps',t('Properties','物性解析'),j.id):'',
        j.started&&!j.reuse?.hit?action('jobsLog','ログ',j.id):'',
        !globalThis.RunInsights&&j.diagnosis?.retryable&&!j.restartedAs?action('jobsRecover','収束設定を変えて再試行',j.id,'btn primary'):'',
        active?(j.status==='stopping'?'':action('jobsStop',j.status==='queued'?'取り消す':'停止',j.id,'chip danger')):
          action('jobsRetry','再実行',j.id)
      ].join('');
      item.innerHTML=bar('<b>#'+j.id+'　'+esc(j.name)+'</b><span class="badge '+(j.status==='failed'?'danger':'')+'">'+phases[j.status]+'</span>')+
        '<small class="small">'+[names[j.engine],PySCFOptions.methods[j.method]||OrcaLab.choices.method[j.method]||j.method,PySCFOptions.bases[j.basis]||OrcaLab.choices.basis[j.basis]||j.basis,allTasks[j.task]].map(esc).join(' ・ ')+elapsed+
        (j.retryOf?'　#'+j.retryOf+(j.automatic?' の自動再試行':' の再実行'):'')+'</small>'+
        '<small class="small">'+j.cores+' CPU · '+j.memoryMB+' MB'+(j.recovered?' · '+esc(Diagnostics.recipes[j.engine]):'')+'</small>'+
        (j.reuse?provenance(j.reuse):j.cacheError?'<small>'+t('Storage unavailable. Calculated locally.','保存先を利用できないため、この端末で計算しました。')+'</small>':'')+
        (j.waitingFor?'<small>'+esc(j.waitingFor)+'</small>':'')+
        (j.status==='running'?'<div class="progress" aria-label="実行中"></div>':'')+
        (j.diagnosis?'<div class="note error"><b>'+esc(j.diagnosis.title)+'</b><br>'+esc(j.diagnosis.advice)+'</div>':
          j.error?'<div class="note error">'+esc(j.error)+'</div>':'')+
        (globalThis.RunInsights?.jobCard(j)||'')+
        (j.restartedAs?'<small class="small">収束設定を変更して #'+j.restartedAs+' に追加しました。</small>':'')+
        bar(energy+'<div class="row">'+buttons+'</div>');
      if(old)old.replaceWith(item);
      else box.prepend(item);
    }
  }
  function poll(){
    clearTimeout(timer);
    const current=revision;
    timer=setTimeout(async()=>{
      if(current!==revision||!panel.open||!$('#localJobs'))return;
      try{
        const data=await api('list');
        if(current!==revision||!panel.open||!$('#localJobs'))return;
        list(data.jobs,data.scheduler);poll();
      }catch(e){if(current===revision&&$('#localJobs'))setup(e.message)}
    },1150);
  }
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  function scfPanel(a){
    const labels={initial:t('Start','開始'),contracting:t('Improving','改善'),oscillating:t('Oscillating','振動'),stalled:t('Stalled','停滞'),
      diverging:t('Diverging','発散'),small:t('Small residual','微調整'),unshifted:t('Final check','最終確認')};
    const reason={'near-degeneracy':t('Small gap','軌道間隔が小さい'),'occupation-change':t('Occupations changed','占有軌道が変化'),
      'spin-contamination':t('Check spin','スピンを確認'),'branch-change':t('Check state continuity','電子状態の変化を確認'),
      unstable:t('Unstable solution','不安定な解'),'stability-unknown':t('Stability unresolved','安定性未判定'),
      'competing-solutions':t('Competing solutions','異なる解が存在')};
    const status=a.state==='tested'?t('Stability checks passed','実施した安定性検査に合格'):a.state==='unchecked'?t('Stability unchecked','安定性未検査'):
      a.warnings.map(x=>esc(reason[x]||x)).join(' · ');
    const rows=a.trace.map(s=>'<tr><td>'+s.iteration+'</td><td>'+esc(labels[s.phase])+'</td><td>'+s.gradient.toExponential(1)+'</td><td>'+s.gapHa.toFixed(4)+'</td><td>'+s.history+'</td><td>'+s.shiftHa.toFixed(4)+'</td><td>'+(s.estimatedCycles??'—')+'</td></tr>').join('');
    return '<details class="labFold"'+(a.state==='review'?' open':'')+'><summary>Aether SCF · '+status+'</summary><p>'+
      t('Convergence alone cannot identify your target state. Compare spin and occupations.','計算が収束しても、狙った状態とは限りません。スピンと電子の並びも確認しましょう。')+'</p>'+
      (a.koopman?'<p>Koopman · '+t('Proposals','提案')+' '+esc(String(a.koopman.proposed))+' · '+t('Rejected','棄却')+' '+esc(String(a.koopman.rejected))+' · '+t('Independent rebuild','独立再構築')+' '+(a.koopman.verified===true?'✓':'—')+'</p>':'')+
      a.branches.map(b=>'<div>'+esc(b.seed)+' · '+b.energyHa.toFixed(9)+' Ha · '+(b.converged?t('Converged','収束'):t('Unresolved','未収束'))+
        (b.overlap!=null?' · '+t('Overlap','重なり')+' '+b.overlap.toFixed(5):'')+'</div>').join('')+
      '<div style="overflow:auto"><table><thead><tr>'+['#',t('Trend','傾向'),t('Residual','残差'),'Gap / Ha','DIIS','Shift / Ha',t('Est. left','残り目安')].map(x=>'<th>'+x+'</th>').join('')+
      '</tr></thead><tbody>'+rows+'</tbody></table></div></details>';
  }
  const pyNode=k=>document.getElementById('jobsPy'+k);
  function pyControls(){
    const labels={
      sameSpin:t('SCS same spin','SCS 同スピン係数'),oppositeSpin:t('SCS opposite spin','SCS 異スピン係数'),frozen:t('Frozen occupied orbitals','固定する占有軌道数'),grid:t('DFT grid level','DFT 積分格子レベル'),roots:t('Requested roots','求める状態数'),
      activeOrbitals:t('Active orbitals','活性軌道数'),activeElectrons:t('Active electrons','活性電子数'),diisSpace:t('DIIS vectors','DIIS ベクトル数'),
      maxCycle:t('SCF cycle limit','SCF 反復上限'),convTol:t('SCF tolerance · Ha','SCF 収束条件 · Ha'),
      levelShift:t('Level shift · Ha','レベルシフト · Ha'),damping:t('Damping','減衰係数'),
      optSteps:t('BFGS step limit','BFGS ステップ上限'),epsilon:t('Relative permittivity','比誘電率')
    };
    const number=k=>{
      const [min,max,integer]=PySCFOptions.limits[k];
      return field(labels[k],'jobsPy'+k,PySCFOptions.defaults[k],'number','min="'+min+'" max="'+max+'" step="'+(integer?1:'any')+'"');
    };
    const check=(key,title)=>'<label style="flex-direction:row;align-items:center"><input type="checkbox" id="jobsPy'+key+'">'+title+'</label>';
    const json=(k,title,example)=>'<label>'+title+'<input id="jobsPy'+k+'" autocomplete="off" spellcheck="false" placeholder="'+esc(example)+'"></label>';
    return '<details id="jobsPyOptions"><summary>'+t('PySCF · Orbitals, active space, ECP, SCF & solvent','PySCF · 軌道・活性空間・ECP・SCF・溶媒')+'</summary>'+
      '<div class="split">'+['activeElectrons','activeOrbitals','roots','frozen','sameSpin','oppositeSpin','grid','optSteps'].map(number).join('')+
      json('activeIndices',t('Initial MO indices · 1-based','初期 MO 番号 · 1 から'),'[2,3]')+
      json('stateWeights',t('SA-CASSCF · singlet weights, sum 1','SA-CASSCF · 一重項の重み、合計1'),'[0.6,0.3,0.1]')+'</div>'+
      '<p id="jobsPyWeightHint">'+t('Leave empty for one state. With weights, the energy and gradient describe the weighted average.','空欄は単一状態。重みを入れると、エネルギーと勾配は指定した状態の加重平均になります。')+'</p>'+
      '<output id="jobsPyEstimate" aria-live="polite"></output>'+
      '<p id="jobsPyCAS">'+t('Empty indices select consecutive orbitals after the doubly occupied core. Verify the natural occupations and the selected spin.',
        'MO 番号を空欄にすると、二重占有の内殻に続く軌道を使います。自然占有数とスピンを確認してください。')+'</p>'+
      '<p id="jobsPyEE"></p>'+
      '<p id="jobsPyGHF">'+t('GHF uses spinors. Multiplicity sets the nominal initial electron counts. The final spin is unconstrained. SOC requires CRENBL spin-orbit channels.',
        'GHF はスピノルを使います。多重度は初期の電子数を指定し、最終スピンは拘束しません。SOC には CRENBL のスピン軌道項が必要です。')+'</p>'+
      '<div class="split">'+select(t('SCF device','SCF 実行先'),'jobsPydevice',{cpu:'CPU',auto:t('GPU if available','GPU を優先'),gpu:t('Require GPU4PySCF','GPU4PySCF 必須')})+
      select(t('Electron repulsion','電子反発積分'),'jobsPyintegrals',{conventional:t('Conventional integrals','従来の4中心積分'),fitted:t('Fitted core · faster HF & DFT','フィット積分 · HF・DFT を高速化')})+
      select('Aether SCF','jobsPyaetherSCF',{off:t('Off','使用しない'),auto:t('Adaptive mixing','反復ごとに調整'),koopman:t('Guarded Koopman · experimental','Koopman 予測と検証 · 試験版'),verify:t('Check the final state','解の安定性も検査'),search:t('Compare two starting densities','初期密度を2通り比較')})+
      check('adaptiveSCF',t('Adaptive SCF · DIIS → EDIIS → Newton','SCF 自動切替 · DIIS → EDIIS → Newton'))+
      check('autoRI',t('Auto RI · AO count & memory','自動 RI · AO 数とメモリ'))+
      check('analyticGradient',t('Analytic gradient · single point','解析勾配 · 一点計算'))+
      check('ri',t('Density fitting (RI)','密度フィッティング（RI）'))+check('newton',t('Newton SCF','Newton 法で SCF'))+
      check('sgx','DF-J / SGX-K')+check('x2c','SFX2C-1e')+check('soc',t('CRENBL spin–orbit coupling','CRENBL スピン軌道相互作用'))+
      select('ECP','jobsPyecp',{none:t('None','なし'),def2:'def2-ECP',crenbl:'CRENBL ECP',custom:t('Custom ECP','独自 ECP')})+
      field('CUSTOM-XC · LibXC','jobsPyfunctional','','text','maxlength="92" placeholder="0.25*HF+0.75*GGA_X_PBE,GGA_C_PBE"')+
      select(t('SCF stability','SCF 安定性解析'),'jobsPystability',{none:t('Off','なし'),internal:t('Internal','内部'),both:t('Internal + external · HF','内部＋外部 · HF')})+
      check('autoNewton',t('Switch to Newton at cycle limit','反復上限で Newton 法に切替'))+
      select(t('Initial guess','初期密度'),'jobsPyguess',{auto:t('Automatic','自動'),minao:'MINAO',atom:'Atomic HF',hcore:'Core Hamiltonian',huckel:'Hückel',sap:'SAP'})+
      ['diisSpace','maxCycle','convTol','levelShift','damping'].map(number).join('')+
      field(t('Maximum gradient · Ha/bohr','最大勾配の収束条件 · Ha/bohr'),'jobsPyoptGradientTol',PySCFOptions.defaults.optGradientTol,'number','min="1e-7" max="3e-5" step="any"')+
      check('numericalHessian',t('Numerical Hessian · up to 6N gradients','数値 Hessian · 勾配評価は最大 6N 回'))+
      field(t('Orbital gradient tolerance · 0 = default','軌道勾配の収束条件 · 0 は標準値'),'jobsPyhessianSCFGradTol',PySCFOptions.defaults.hessianSCFGradTol,'number','min="0" max="1e-6" step="any"')+
      check('hessianPredict',t('Predict displaced densities','変位点の密度を予測'))+
      json('masses',t('Isotope masses · u, 0 = default','同位体質量 · u、0 は標準値'),'[2.0141,0]')+
      json('massSets',t('Additional mass sets · u','追加の同位体質量セット · u'),'[[2.0141,0]]')+
      select(t('Solvent model','溶媒モデル'),'jobsPysolvent',{none:t('Vacuum','真空中'),ddcosmo:'ddCOSMO'})+number('epsilon')+'</div>'+
      '<details><summary>'+t('Mixed bases and custom ECP','混合基底と独自 ECP')+'</summary>'+
      '<p>'+t('Assign an element or a 1-based atom number. Number overrides element. Use a listed basis key. All input is JSON.','元素記号または 1 から始まる原子番号順で基底を指定します。番号を優先します。入力は JSON 形式です。')+'</p>'+
      '<div class="split">'+select(t('Atom','原子'),'jobsPyAtom',Object.fromEntries(state.m.atoms.map((a,i)=>[i+1,(i+1)+' · '+a.el])))+
      select(t('Override','個別指定'),'jobsPyBasisChoice',{default:t('Inherit','全体設定を使う'),...PySCFOptions.bases})+'</div>'+
      '<button type="button" id="jobsPyApplyBasis" class="btn">'+t('Set atom basis','原子の基底を設定')+'</button>'+
      '<label>'+t('Custom orbital shells · JSON','独自の基底関数 · JSON')+'<textarea id="jobsPycustomBases" rows="2" placeholder="{}"></textarea></label>'+
      json('basisMap',t('Basis overrides','基底の個別設定'),'{"Fe":"def2-tzvp","2":"def2-svpd"}')+
      '<label>'+t('Numeric ECP channels · see docs/pyscf-advanced.md','ECP 数値配列 · docs/pyscf-advanced.md を参照')+
      '<textarea id="jobsPyecpMap" rows="2" placeholder="{}" spellcheck="false"></textarea></label></details>'+
      '<details id="jobsPySeeds"><summary>'+t('Broken symmetry and orbital swaps','対称性を破る初期密度・軌道の入れ替え')+'</summary>'+
      '<p>'+t('Set one spin bias per atom from −1 to 1 or promote one electron per spin using [occupied,virtual] and initial maximum overlap. Orbitals start at 1 within each spin channel.',
        '原子ごとに −1～1 の初期スピン偏りを指定するか、[占有,空] の番号で初期最大重なり法による電子昇位を指定します。番号はスピンごとに 1 からです。')+'</p>'+
      json('spinSeed',t('Atomic bias','原子のスピン偏り'),'[1,-1]')+'<div class="split">'+json('swapAlpha','IMOM · α','[1,2]')+json('swapBeta','IMOM · β','[1,2]')+'</div></details>'+
      '<p>'+t('Orbitals, populations and dipole refer to the SCF state. Basis availability depends on the element.',
        '軌道、原子電荷、双極子は SCF 参照値です。利用できる基底は元素により異なります。')+'</p></details>'+
      '<div class="note error" id="jobsPyError" role="status" hidden></div>';
  }
  function pyValues(){
    const o={};
    for(const k of Object.keys(PySCFOptions.defaults)){
      const node=pyNode(k);
      if(k==='guess'&&node.value==='auto')continue;
      if(typeof PySCFOptions.defaults[k]==='object'){
        try{o[k]=node.value.trim()?JSON.parse(node.value):PySCFOptions.defaults[k]}
        catch{throw Error(k+' · '+t('Check the JSON input.','JSON 入力を確認してください。'))}
        if(k==='masses'&&!node.value.trim()&&['freq','optfreq'].includes($('#jobsTask').value)&&state.m.atoms.some(a=>a.mass))
          o[k]=state.m.atoms.map(a=>a.mass||0);
        continue;
      }
      o[k]=node.type==='checkbox'?node.checked:node.type==='number'?node.valueAsNumber:node.value;
    }
    return o;
  }
  function pyRefresh(){
    const py=engine==='pyscf',method=$('#jobsMethod').value,task=$('#jobsTask').value;
    const corr=PySCFOptions.correlated.includes(method),cas=PySCFOptions.casscf.includes(method),freq=['freq','optfreq'].includes(task);
    const dft=method==='b2plyp'||!corr&&!['rhf','uhf','rohf','ghf'].includes(method);
    pyNode('Options').hidden=!py;
    if($('#reuseTools'))$('#reuseTools').hidden=!py;
    if($('#jobsAutoRetry')){
      const disabled=py&&(pyNode('aetherSCF').value!=='off'||pyNode('device').value!=='cpu'||pyNode('sgx').checked||method==='ghf'||!!pyNode('swapAlpha').value||!!pyNode('swapBeta').value);
      $('#jobsAutoRetry').disabled=disabled;
      if(disabled)$('#jobsAutoRetry').checked=false;
    }
    const error=pyNode('Error');
    error.hidden=true;
    if(py){
      pyNode('CAS').hidden=!cas;
      pyNode('WeightHint').hidden=method!=='casscf';
      pyNode('Estimate').textContent='';
      pyNode('GHF').hidden=method!=='ghf';
      pyNode('EE').hidden=method!=='eom-ee';
      if(method==='eom-ee')pyNode('EE').textContent=($('#jobsSpin').valueAsNumber>1?
        t('EOM-EE-UCCSD · UHF, spin conserving (ΔMₛ = 0). Check spin contamination.','EOM-EE-UCCSD · UHF、スピン射影を保存（ΔMₛ = 0）。スピン汚染を確認してください。'):
        t('EOM-EE-CCSD · RHF singlet roots.','EOM-EE-CCSD · RHF 一重項励起。'))+
        t(' Excitation energies only. No oscillator strengths.',' 励起エネルギーのみ。振動子強度は含みません。');
      const isotope=state.m.atoms.some(a=>a.mass);
      pyNode('masses').placeholder=isotope?JSON.stringify(state.m.atoms.map(a=>a.mass||0)):'[2.0141,0]';
      const on={frozen:PySCFOptions.freezable.includes(method),roots:['tda','tddft'].includes(task)||PySCFOptions.eom.includes(method),
        sameSpin:method==='scs-mp2',oppositeSpin:method==='scs-mp2',optSteps:['opt','optfreq'].includes(task),grid:dft,activeElectrons:cas,activeOrbitals:cas,activeIndices:cas,stateWeights:method==='casscf',
        soc:method==='ghf',masses:freq,massSets:freq,numericalHessian:freq,optGradientTol:['opt','optfreq'].includes(task),
        hessianSCFGradTol:freq&&pyNode('numericalHessian').checked,
        hessianPredict:freq&&pyNode('numericalHessian').checked&&pyNode('hessianSCFGradTol').valueAsNumber>0,
        epsilon:pyNode('solvent').value==='ddcosmo'};
      for(const [k,active] of Object.entries(on)){
        pyNode(k).disabled=!active;
        if(!active&&k==='frozen')pyNode(k).value=0;
        if(!active&&['activeIndices','masses','massSets','stateWeights'].includes(k))pyNode(k).value='';
        if(!active&&['optGradientTol','hessianSCFGradTol'].includes(k))pyNode(k).value=PySCFOptions.defaults[k];
        if(!active&&['soc','numericalHessian','hessianPredict'].includes(k))pyNode(k).checked=false;
        pyNode(k).closest('label').style.display=active?'':'none';
      }
      try{
        const spin=$('#jobsSpin').valueAsNumber-1,memory=$('#jobsMemory').valueAsNumber;
        const options=PySCFOptions.validate({method,task,basis:$('#jobsBasis').value,atoms:state.m.atoms,
          charge:$('#jobsCharge').valueAsNumber,multiplicity:spin+1,pyscf:pyValues(),memoryMB:memory});
        if(cas){
          const c=PySCFOptions.casResources(options.activeOrbitals,options.activeElectrons,spin,memory,options.stateWeights.length||1,method);
          pyNode('Estimate').textContent=c.determinants.toLocaleString()+t(' determinants',' 行列式')+' · '+c.roots+
            t(' state(s) · active arrays ≈ ',' 状態 · 活性空間の配列 約 ')+c.estimatedMB+' MB';
        }
      }catch(e){error.hidden=false;error.textContent=e.message}
    }
    const addJob=document.querySelector('[data-action="jobsAdd"]');if(addJob)addJob.disabled=!error.hidden;
  }
  function changeEngine(){
    engine=$('#jobsEngine').value;
    const py=engine==='pyscf';
    for(const [id,native] of [['jobsMethod',methods],['jobsTask',types],['jobsBasis',bases]]){
      const menu=$('#'+id);
      for(const item of menu.options)item.disabled=item.hidden=!py&&!Object.hasOwn(native,item.value);
      if(menu.selectedOptions[0]?.disabled)menu.selectedIndex=0;
    }
    $('#jobsHint').textContent=py?t('Local PySCF · HF, DFT, MP2 and coupled cluster. DFT selects RKS or UKS from the spin multiplicity. For RHF, full response uses TDHF.',
        'この端末の PySCF で HF・DFT・MP2・結合クラスターを実行できます。DFT は多重度から RKS または UKS を選びます。RHF での全応答は TDHF です。'):
      '表示中の座標と下の設定で新しい入力を作成します。読み込んだファイル内の追加指示は実行しません。';
    pyRefresh();resources(false);
  }
  async function openPySCFJob(input={}, {keepMolecule=false}={}){
    const spec={engine:'pyscf',name:'PySCF',method:'rhf',basis:'sto-3g',task:'sp',charge:0,multiplicity:1,...input};
    const values=PySCFOptions.validate(spec);
    const {atoms,charge,multiplicity,name}=External.request({...spec,format:'aether.project.v1'});
    const activeResult=state.result,activeMolecule=state.m;
    stopPolling();
    const data=token?await api('list'):null;
    if(keepMolecule&&(activeMolecule!==state.m||state.result!==activeResult||
       JSON.stringify(atoms)!==JSON.stringify(External.request({...state.m,format:'aether.project.v1'}).atoms)||
       charge!==state.m.charge||multiplicity!==(state.m.multiplicity||1)))
      throw Error(t('The molecule or result changed. Select again.','構造または結果が変わりました。選び直してください。'));
    if(!keepMolecule)openMolecule({atoms,charge,multiplicity,name},{run:false});
    engine='pyscf';
    if(data?.engines.includes('pyscf'))connected(data);
    else actions.jobsPlanOffline();
    $('#jobsEngine').value='pyscf';changeEngine();
    for(const key of Object.keys(values.customBases))for(const el of [$('#jobsBasis'),pyNode('BasisChoice')])if(!Array.from(el.options).some(o=>o.value===key))el.add(new Option(key,key));
    for(const [key,id] of Object.entries({method:'Method',basis:'Basis',task:'Task',charge:'Charge',multiplicity:'Spin'}))
      $('#jobs'+id).value=spec[key];
    pyNode('guess').value='auto';
    for(const [key,value] of Object.entries(values)){
      if(typeof value==='boolean')pyNode(key).checked=value;
      else pyNode(key).value=typeof value==='object'?(Object.keys(value).length?JSON.stringify(value):''):value;
    }
    resources(true);
    for(const [key,id] of Object.entries({cores:'Cores',memoryMB:'Memory',scratchMB:'Scratch'}))
      if(Number.isInteger(spec[key]))$('#jobs'+id).value=spec[key];
    $('#jobsEngine').dispatchEvent(new Event('change'));
    pyNode('Options').open=true;
    globalThis.captureConditions?.();
  }
  globalThis.openPySCFJob=openPySCFJob;
  function resources(apply){
    let pyscf;
    if(engine==='pyscf')try{pyscf=pyValues()}catch(e){pyRefresh();return}
    const plan=Diagnostics.resources({atoms:state.m.atoms,engine,method:$('#jobsMethod').value,
      basis:$('#jobsBasis').value,task:$('#jobsTask').value,pyscf},machine);
    if(apply){
      $('#jobsCores').value=plan.cores;
      $('#jobsMemory').value=plan.memoryMB;
      $('#jobsScratch').value=plan.scratchMB;
    }
    const cores=$('#jobsCores').valueAsNumber,memory=$('#jobsMemory').valueAsNumber;
    const suggestion=plan.cores+' CPU · '+plan.memoryMB+' MB RAM · '+plan.scratchMB+' MB scratch';
    $('#jobsEstimate').textContent='推奨　'+suggestion;
    $('#jobsHardware').textContent=machine.offline?'Planning estimate. Confirm CPU, RAM and storage on the target computer.':'この PC　'+machine.cores+' CPU · '+machine.memoryMB+' MB RAM'+
      (machine.scratchMB!=null?' · '+machine.scratchMB+' MB 空き':'');
    const actual=engine==='gaussian'?'%Mem='+memory+'MB · %NProcShared='+cores:
      engine==='orca'?'%maxcore '+Math.floor(memory/cores)+' · nprocs '+cores:
      'max_memory='+memory+' · OMP_NUM_THREADS='+cores;
    $('#jobsActual').textContent=Number.isInteger(cores)&&cores>0&&Number.isInteger(memory)?actual:'';
    const note=[];
    if(plan.estimatedMemoryMB>plan.memoryMB)note.push('推定メモリ '+plan.estimatedMemoryMB+' MB が搭載量に対して大きすぎます。');
    if(engine==='orca'&&cores>1)note.push('ORCA の並列実行には対応する MPI が必要です。');
    if(engine==='pyscf'&&wsl)note.push('WSL 内の空き容量とメモリ上限は別途確認してください。');
    $('#jobsCapacity').textContent=note.join(' ');
    if(globalThis.RunInsights&&$('#jobsChecks')){
      try{
        const spec=actions.jobsSpec();
        RunInsights.preflight($('#jobsChecks'),state.m,{...spec,basisMap:pyscf?.basisMap,customBases:pyscf?.customBases},
          {spec,operation:machine.offline?'connect':'run'},plan,{machine});
      }catch(e){$('#jobsChecks').textContent=e.message}
    }
    if(!machine.offline)$('#jobsRecipe').textContent=Diagnostics.recipes[engine];
  }
  function connected(data,first=false){
    const {slurm,offline}=data;
    const engines=data.engines.filter(e=>e!=='psi4');
    machine=data.machine;wsl=data.wsl;
    const options=Object.fromEntries(engines.map(k=>[k,names[k]]));
    show('ジョブ管理','',`
      ${first?'<div class="row" id="jobsTutorials" style="flex-wrap:wrap"><b>'+t('Tutorials','チュートリアル')+'</b>'+
        btn('learnWater',t('Water vibrations','水の振動'),'','chip')+btn('learnNitrogen',t('Nitrogen · AS-SQD','窒素の量子計算'),'','chip')+
        btn('learnAll',t('All tutorials…','一覧…'),'','link')+'</div>':''}
      ${engines.length?`
        ${bar(named()+'<span class="small">'+(offline?'Planning only':'この PC に接続中')+'</span>')}
        ${bar((engines.includes('pyscf')?btn('metals',t('Metals & relativity','金属・相対論'),'','chip'):'')+(engines.includes('orca')?btn('orcaLab','ORCA · Advanced…','','chip'):'')+(data.engines.includes('psi4')?btn('localCC','Psi4 · DLPNO…','','chip'):''))}
        ${engines.includes('pyscf')?bar(btn('migrate','ORCA → Aether…')+btn('import',t('Open file…','ファイルを開く…'),'','link')):''}
        <p id="jobsHint"></p>
        <div class="split">
          ${select('エンジン','jobsEngine',options)}${select('計算の種類','jobsTask',allTasks)}
          ${select('手法','jobsMethod',PySCFOptions.methods)}${select('基底関数','jobsBasis',PySCFOptions.bases)}
          ${field('電荷','jobsCharge',state.m.charge,'number','min="-99" max="99" step="1"')}
          ${field('スピン多重度','jobsSpin',state.m.multiplicity||1,'number','min="1" max="1024" step="1"')}
        </div>
        ${pyControls()}
        <details class="list" id="jobsPlan">
          <summary class="small" style="cursor:pointer" id="jobsEstimate"></summary>
          <small class="small" id="jobsHardware"></small>
          <div class="split">
            ${field('コア数','jobsCores',1,'number','min="1" step="1"')}
            ${field('合計メモリ（MB）','jobsMemory',1024,'number','min="256" step="1"')}
            ${field('作業領域の最低空き容量（MB）','jobsScratch',0,'number','min="0" step="1"')}
            ${btn('jobsSuggest','推奨値を使う')}
          </div>
          <small class="small">推奨値は基底関数と手法に基づく概算です。実行時に最低空き容量を確認します。使用量の上限ではありません。</small>
        </details>
        <div class="small mono" id="jobsActual"></div><div class="small" id="jobsCapacity"></div>
        <div id="jobsChecks"></div>
        ${offline?bar(btn('jobs','Connect…')+primary('bundle','Save setup')):`<label class="row" style="display:flex;align-items:center;flex-direction:row"><input type="checkbox" id="jobsAutoRetry">SCF 未収束時に設定を変えて一度だけ自動再試行</label>
        <small class="small" id="jobsRecipe"></small>
        ${data.reuse?reuseTools(data.library):''}
        ${bar('<button type="button" data-action="study" class="btn">Research log</button>'+primary('jobsAdd','キューに追加'))}
        ${bar('<h3>このセッションのジョブ</h3><span class="small" id="localJobCount" role="status"></span>')}
        <div id="localJobs"></div>`}`:''}
      ${slurm?`<div class="note"><b>Slurm ・ ${esc(slurm.alias)} ・ #${esc(slurm.id)}</b>
        <p>ボタンを押すと SSH で接続します。指定済みのジョブだけを対象にします。</p>
        <div class="row">${btn('jobsSlurmStatus','状態を確認')+btn('jobsSlurmFetch','結果を取得して開く')}</div>
        <div id="jobsSlurmState" role="status"></div></div>`:''}
      <p>${offline?'Save the setup and open the file in the connected window to run the job.':'ダイアログを閉じてもターミナルが起動中なら計算は続きます。結果とログは、起動時に表示された一時フォルダーに保存されます。'}</p>`,true);
    if(engines.length){
      if(engines.includes(engine))$('#jobsEngine').value=engine;
      $('#jobsEngine').onchange=changeEngine;
      $('#jobsMethod').value=state.m.multiplicity>1?'uhf':state.method==='mp2'?'mp2':'rhf';
      if(!offline){$('#jobsCores').max=machine.cores;$('#jobsMemory').max=Math.floor(machine.memoryMB*.75)}
      for(const id of ['jobsTask','jobsMethod','jobsBasis','jobsCores','jobsMemory','jobsCharge','jobsSpin','jobsScratch','jobsPyOptions'])
        $('#'+id).addEventListener('input',()=>resources(false));
      NativeOptions.mount('jobs');
      for(const node of [$('#jobsMethod'),$('#jobsTask'),$('#jobsBasis'),$('#jobsCharge'),$('#jobsSpin'),pyNode('Options')]){
        node.addEventListener('input',pyRefresh);
        node.addEventListener('change',pyRefresh);
      }
      pyNode('roots').addEventListener('input',()=>resources(false));
      pyNode('basisMap').addEventListener('input',()=>resources(false));
      pyNode('ApplyBasis').onclick=()=>{
        try{
          const m=pyValues().basisMap,key=pyNode('Atom').value,b=pyNode('BasisChoice').value;
          if(b==='default')delete m[key];else m[key]=b;
          pyNode('basisMap').value=JSON.stringify(m);
          pyNode('basisMap').dispatchEvent(new Event('input',{bubbles:true}));
        }catch(e){notify(e.message)}
      };
      if(PySCFOptions.profile(state.m.atoms).heavy&&engines.includes('pyscf')){
        const prof=PySCFOptions.profile(state.m.atoms);
        $('#jobsEngine').value='pyscf';$('#jobsBasis').value='def2-svp';pyNode('ecp').value=prof.unavailable?'crenbl':prof.ecp;
        if(prof.unavailable)pyNode('basisMap').value=JSON.stringify(Object.fromEntries(state.m.atoms
          .filter(a=>PySCFOptions.profile([a]).unavailable).map(a=>[a.el,'crenbl'])));
      }
      changeEngine();resources(true);
      globalThis.restoreConditions?.('jobs');
      try{
        const map=JSON.parse(pyNode('customBases').value||'{}');
        for(const k of Object.keys(map))if(/^custom-[a-z0-9-]+$/.test(k))for(const el of [$('#jobsBasis'),pyNode('BasisChoice')])if(!Array.from(el.options).some(o=>o.value===k))el.add(new Option(k,k));
        if(Object.hasOwn(map,store.conditions?.jobs?.jobsBasis))$('#jobsBasis').value=store.conditions.jobs.jobsBasis;
      }catch{}
      globalThis.PlanUI?.enhanceJobInputs();
      if(!offline)$('#jobsAutoRetry').checked=false;
      changeEngine();latest='';
      if(offline)$('#jobsPlan').open=true;
      else {list(data.jobs,data.scheduler);poll()}
    }
  }
  async function mutation(button,operation,extra){
    button.disabled=true;stopPolling();
    const current=revision;
    try{
      const data=await api(operation,extra);
      if(current!==revision||!$('#localJobs'))return;
      if(operation==='enqueue'){
        $('#jobsAutoRetry').checked=false;
        if($('#reusePreview'))$('#reusePreview').textContent='';
      }
      if(['enqueue','retry','recover'].includes(operation))return TaskDesk.queued($('#localJobs'));
      $('#notice').textContent='';list(data.jobs,data.scheduler);
      if(operation!=='stop')$('#localJobs').firstElementChild?.scrollIntoView({block:'nearest'});
    }finally{button.disabled=false;if(current===revision&&$('#localJobs'))poll()}
  }
  function currentSpec(){return actions.jobsSpec()}
  const provenance=r=>'<details class="small"><summary>'+esc((r.hit?t('Reused','再利用'):t('Calculated','計算済み'))+' · '+r.source+' · '+r.digest.slice(0,12))+'</summary><div style="overflow-wrap:anywhere">'+esc(new Date(r.created).toLocaleString())+'<br>SHA-256 · '+esc(r.digest)+'<br>Record · '+esc(r.recordHash||'')+'</div></details>';
  function reuseTools(library){
    return '<details id="reuseTools"><summary>'+t('Reuse & share · exact matches','再利用・共有 · 完全一致')+'</summary>'+
      select(t('When queued','実行時'),'jobsReuseMode',{local:t('Reuse my results','自分の計算を再利用'),fresh:t('Recalculate & save','再計算して保存'),private:t('Skip the result library','保存・再利用しない')})+
      '<p class="small">'+t('Only successful PySCF jobs are stored. Shared files contain the full geometry and settings. Check the source before use.','収束した PySCF 計算を保存します。共有ファイルには全座標と条件が含まれます。出所を確認してください。')+'</p>'+
      bar(btn('jobsLookup',library?t('Search library','共有先を検索'):t('Find a match','同じ計算を検索'))+btn('jobsImportRecord',t('Import result…','共有結果を開く…')))+
      '<input id="reuseFile" type="file" accept=".aether-reuse" hidden style="display:none"><div id="reusePreview" role="status"></div></details>';
  }
  async function reviewReuse(spec,imported){
    const box=$('#reusePreview');
    $('#reuseTools').open=true;
    box.textContent=t('Checking…','照合中…');
    box.scrollIntoView({block:'center'});
    const reply=await api('reuse-check',{spec,...(imported?{recordHash:imported.recordHash}:{})});
    if(!box.isConnected)return;
    if(!reply.found){
      box.textContent=t('No exact match for these inputs and this runtime.','入力と実行環境が完全に一致する結果がありません。');
      if(imported){
        const v=imported.versions;
        box.textContent+=' '+t('File','共有元')+' · PySCF '+v.pyscf+' · Python '+v.python+' · NumPy '+v.numpy+' · SciPy '+v.scipy;
      }
      return;
    }
    const p=reply.provenance;
    box.innerHTML='<div class="note"><b>'+esc(reply.method)+'</b><br>'+esc(String(reply.energy))+' Ha · '+spec.atoms.length+' atoms · q '+spec.charge+' · M '+spec.multiplicity+
      provenance({...p,hit:true})+(p.source==='local'?'':'<p>'+t('The checksum verifies file integrity only. Confirm the provider and permission to reuse and cite this result.','チェックサムで確認できるのはファイルの整合性です。提供元・利用許諾・引用条件を確認してください。')+'</p>')+
      '<button class="btn primary" id="approveResult">'+t('Use this record','この結果を使用')+'</button></div>';
    box.scrollIntoView({block:'center'});
    $('#approveResult').onclick=async e=>{
      try{
        if(JSON.stringify(currentSpec())!==JSON.stringify(spec))throw Error(t('Inputs changed. Search again.','条件が変わりました。再照合してください。'));
        await mutation(e.currentTarget,'enqueue',{spec,approval:p.recordHash});
      }catch(error){notify(error.message)}
    };
  }
  function showPySCFResult(input){
    const r=External.readResult(input);
    if(!r.task)throw Error(t('Open a PySCF result first.','PySCF の計算結果を開いてください。'));
    stopPolling();
    const file='aether-'+r.task,frames=r.trajectory||[],modes=r.modes||[],xs=r.excitations||[];
    const tools=(id,title,cls='btn')=>'<button type="button" class="'+cls+'" id="pyResult'+id+'">'+title+'</button>';
    const metricRow=(title,value,unit='',digits=8)=>Number.isFinite(value)?metric(title,num(value,digits),unit):'';
    const options=Object.fromEntries(modes.map((m,i)=>[i,'#'+(i+1)+' · '+num(m.frequency,2)+' cm⁻¹'+
      (m.frequency<0?t(' · imaginary',' · 虚振動'):'')+(m.reducedMass?' · '+num(m.reducedMass,3)+' u':'')]));
    const lines=xs.map(e=>metric('S'+e.state,num(e.energyEV,4)+' eV · '+num(e.wavelengthNM,2)+' nm · f '+num(e.oscillatorStrength,6))).join('');
    const cas=r.activeSpace,stable=x=>x?t('stable','安定'):t('unstable','不安定');
    const promotions=[];
    if(r.calculation?.task==='sp'&&['UHF','UKS'].includes(r.electronicSettings?.reference)&&
      !r.calculation.pyscf.swapAlpha.length&&!r.calculation.pyscf.swapBeta.length&&!r.calculation.pyscf.spinSeed.length){
      for(const spin of ['alpha','beta']){
        const mo=r.orbitals.filter(o=>o.spin===spin),choices=n=>Object.fromEntries(mo.flatMap((o,i)=>o.occupation===n?
          [[i+1,'#'+(i+1)+' · '+num(o.energy,5)+' Ha']]:[]));
        const from=choices(1),to=choices(0);
        if(Object.keys(from).length&&Object.keys(to).length)promotions.push({spin,from,to});
      }
    }
    const spectrum=()=>{
      if(!xs.length)return '';
      const hi=Math.max(...xs.map(x=>x.energyEV))*1.12,peak=Math.max(...xs.map(x=>x.oscillatorStrength),1e-12);
      const sticks=xs.map(e=>{const x=18+472*e.energyEV/hi,y=110-92*e.oscillatorStrength/peak;
        return '<path d="M'+x+' 110V'+y+'" stroke="var(--blue)" stroke-width="4"/>'}).join('');
      return '<h3>'+t('Singlet excitations','一重項励起状態')+'</h3>'+
        '<svg width="100%" viewBox="0 0 510 140" aria-label="Oscillator strength / eV"><path d="M18 10V110H490" fill="none" stroke="#adb4bc"/>'+
        sticks+'<g font-size="12" fill="#627085"><text x="15" y="130">0</text><text x="25" y="17">f</text><text x="428" y="130">'+num(hi,2)+' eV</text></g></svg>'+lines;
    };
    show(t('PySCF analysis','PySCF の解析結果'),'',[
      bar('<b>'+esc(r.name)+'</b>'+btn('jobs',t('Job center','ジョブ管理'),'','link')),
      '<small class="small">'+esc(r.method)+'</small>',
      r.reuse?provenance(r.reuse):'',
      r.execution?.aether?scfPanel(r.execution.aether):'',
      r.execution?'<details class="labFold"><summary>SCF · '+r.execution.device.toUpperCase()+' · '+r.execution.nao+' AO'+(r.execution.riMP2?' · RI-MP2':'')+'</summary>'+
        (r.execution.fallback?'<p>'+esc(r.execution.fallback)+'</p>':'')+r.execution.stages.map(s=>'<div>'+esc(s.name)+' · '+s.cycles+' · '+num(s.energyHa,9)+' Ha · '+num(s.seconds,3)+' s'+(s.converged?' ✓':'')+'</div>').join('')+'</details>':'',
      r.gradientHaBohr?'<details class="labFold"><summary>'+t('Analytic gradient','解析勾配')+' · Ha/Bohr</summary><pre>'+r.gradientHaBohr.map((v,i)=>esc(r.atoms[i].el)+(i+1)+'  '+v.map(x=>num(x,8)).join('  ')).join('\n')+'</pre></details>':'',
      r.electronicSettings?'<div class="small">'+esc([r.electronicSettings.reference,r.electronicSettings.hamiltonian,r.electronicSettings.integrals,r.electrons+' e⁻',r.ecpElectrons?r.ecpElectrons+' core e⁻':''].filter(Boolean).join(' · '))+'</div>':'',
      '<div>'+metricRow(t('Total energy','全エネルギー'),r.energy,'Ha',10)+
      metricRow(t('SCF reference','SCF 参照値'),r.scfEnergy,'Ha',10)+
      (r.correlationEnergy?metricRow(t('Correlation','相関エネルギー'),r.correlationEnergy,'Ha',10):'')+
      metricRow('⟨S²⟩',r.spinSquare,'',5)+metricRow(t('Dipole','双極子'),r.dipoleDebye,'D',5)+'</div>',
      r.propertyOrigins?'<details class="labFold" open><summary>'+t('Property origins','物性の計算レベル')+'</summary>'+Object.entries(r.propertyOrigins).map(([k,v])=>'<div>'+esc(k)+' · '+esc(v)+'</div>').join('')+'</details>':'',
      r.diagnostics?'<div class="note">'+Object.entries(r.diagnostics).map(([k,v])=>esc(k)+' '+num(v,7)).join(' · ')+'</div>':'',
      r.newtonFallback?'<div class="note">'+t('The SCF iteration limit triggered a Newton restart.','SCF 反復上限で Newton 法に切り替えました。')+'</div>':'',
      r.stability?'<div class="note">'+t('Internal stability','内部安定性')+' · '+stable(r.stability.internal)+
        (r.stability.external!==null?' / '+t('External stability','外部安定性')+' · '+stable(r.stability.external):'')+'</div>':'',
      cas?'<h3>CAS('+cas.electrons+', '+cas.orbitals+')</h3>'+metricRow(cas.stateRoots?'SA-CASSCF':r.calculation?.method==='casci'?'CASCI':'CASSCF',cas.energy,'Ha',10)+
        (cas.resources?'<p>'+cas.resources.determinants.toLocaleString()+t(' determinants',' 行列式')+' · ≈ '+cas.resources.estimatedMB+' MB</p>':'')+
        (cas.stateRoots?cas.stateRoots.map(z=>'<details><summary>'+metricRow('#'+z.root+' · '+t('weight ','重み ')+num(z.weight,5),z.energyHa,'Ha',10)+'</summary>'+
          metricRow('⟨S²⟩',z.spinSquare,'',5)+'<p>'+t('Natural occupations','自然軌道占有数')+' · '+z.occupations.map(x=>num(x,5)).join(', ')+'</p></details>').join(''):'')+
        (r.calculation?.method==='nevpt2'?metricRow('SC-NEVPT2 · ΔE',cas.correction,'Ha',10):'')+
        metricRow('CAS ⟨S²⟩',cas.spinSquare,'',5)+'<p>'+t('Initial MO indices','初期 MO 番号')+' · '+cas.indices.join(', ')+'</p>'+
        '<p>'+t('Natural occupations','自然軌道占有数')+' · '+cas.occupations.map(x=>num(x,5)).join(', ')+'</p>':'',
      r.eom?'<h3>'+esc(r.eom.reference==='UCCSD'?'EOM-EE-UCCSD · ΔMₛ = 0':r.eom.branch==='eom-ee'?t('EOM-EE-CCSD · singlet','EOM-EE-CCSD · 一重項'):PySCFOptions.methods[r.eom.branch])+'</h3><p>'+
        ({'eom-ee':'E* − E₀','eom-ip':'E(N−1) − E(N)','eom-ea':'E(N+1) − E(N) = −EA'})[r.eom.branch]+
        (r.eom.branch==='eom-ee'?t(' · No oscillator strengths',' · 振動子強度なし'):'')+
        '</p>'+r.eom.deltaEV.map((v,i)=>metricRow('#'+(i+1)+(r.eom.branch==='eom-ee'&&v>1e-6?' · '+num(1239.841984332/v,2)+' nm':''),v,'eV',6)+
          (r.eom.residualHa?'<small>'+t('Right residual','右固有ベクトル残差')+' '+r.eom.residualHa[i].toExponential(2)+' Ha</small>':'')).join(''):'',
      r.masses?'<small class="small">'+(r.numericalHessian?t('Numerical Hessian','数値 Hessian'):t('Analytical Hessian','解析 Hessian'))+
        ' · '+r.masses.map(m=>num(m,5)).join(', ')+' u</small>':'',
      '<div class="trajScene"><canvas id="pyResultCanvas" aria-label="PySCF geometry"></canvas><span class="pill" id="pyResultCaption"></span></div>',
      frames.length?'<label>'+t('Optimization step','最適化のステップ')+'<input id="pyResultFrame" type="range" min="0" max="'+(frames.length-1)+'" value="'+(frames.length-1)+'"></label>':'',
      modes.length?select(t('Normal mode','振動モード'),'pyResultMode',options)+bar(tools('Play',t('Play mode','振動を再生'))+
        '<label style="flex:1">'+t('Display amplitude · Å','表示振幅 · Å')+'<input id="pyResultAmp" type="range" min="0.01" max="0.4" step="0.01" value="0.13"></label>')+
        '<p>'+t('Motion is scaled for visibility. Negative wavenumbers indicate imaginary modes.','見やすい振幅と周期で表示します。負の波数は虚振動を表します。')+'</p>':'',
      spectrum(),
      promotions.length?'<details id="pyResultIMOM"><summary>'+t('Promote an electron and rerun with IMOM','電子を昇位して IMOM で再計算')+'</summary>'+
        '<p>'+t('Select orbitals within one spin. This opens a new setup using the converged reference as a guide. The reference is recalculated before promotion.',
          '同じスピン内で軌道を選択すると、新しい条件を開きます。昇位前に参照状態を再計算します。')+'</p>'+
        promotions.map(({spin,from,to})=>'<div class="split">'+select(spin+' · 1 → 0','pyResultFrom'+spin,from)+
          select(spin+' · 0 → 1','pyResultTo'+spin,to)+'</div>'+tools('Promote'+spin,'IMOM · '+spin+' →')).join('')+'</details>':'',
      '<details><summary>'+t('SCF orbitals and populations','SCF 軌道と原子電荷')+'</summary><div style="max-height:270px;overflow:auto">'+
      r.charges.map((q,i)=>metricRow(r.atoms[i].el+' '+(i+1),q,'e',5)+
        (r.spinPopulations?metricRow('α − β',r.spinPopulations[i],'',6):'')+
        (r.spinVectors?metric('σ(x,y,z)',r.spinVectors[i].map(x=>num(x,5)).join(', ')):'')).join('')+
      r.orbitals.map((o,i)=>metricRow('MO '+(i+1)+' · '+(o.spin||'')+' '+o.occupation+' e',o.energy,'Ha',6)).join('')+'</div></details>',
      '<div class="row">'+(r.calculation?tools('Study',t('Study ZIP','研究データ ZIP')):'')+tools('CSV','CSV')+tools('XYZ','XYZ')+tools('JSON','JSON')+tools('Open',t('Open final geometry','最終構造を開く'),'btn primary')+'</div>'
    ].join(''),true);
    const node=k=>document.getElementById('pyResult'+k);
    for(const {spin,from} of promotions){
      node('From'+spin).value=Object.keys(from).at(-1);
      node('Promote'+spin).onclick=async()=>{
        const swap=[+node('From'+spin).value,+node('To'+spin).value];
        try{
          await openPySCFJob({...r.calculation,pyscf:{...r.calculation.pyscf,
            [spin==='alpha'?'swapAlpha':'swapBeta']:swap,newton:false,autoNewton:false,sgx:false,stability:'none'}});
          pyNode('Seeds').open=true;
        }catch(e){notify(e.message)}
      };
    }
    globalThis.showMigrationDelta?.(r);
    const painter=Renderer.create(node('Canvas'),null,()=>{},()=>{});
    painter.load({atoms:r.atoms},false);painter.state.finish=view.finish;
    let playing=false,raf=0;
    clearPlayback=()=>{playing=false;cancelAnimationFrame(raf);painter.dispose()};
    function draw(atoms,label){
      painter.state.atoms=atoms;
      if(!playing)painter.state.bonds=Molecule.bonds(atoms);
      painter.draw(playing);
      if(node('Caption').textContent!==label)node('Caption').textContent=label;
    }
    function stop(){
      playing=false;cancelAnimationFrame(raf);
      if(node('Play'))node('Play').textContent=t('Play mode','振動を再生');
    }
    if(frames.length)node('Frame').oninput=()=>{
      stop();
      const f=frames[+node('Frame').value];
      draw(f.atoms,'#'+node('Frame').value+' · '+num(f.energy,9)+' Ha');
    };
    if(modes.length){
      function oscillate(ts){
        const m=modes[+node('Mode').value],d=m.displacements;
        const max=Math.max(...r.atoms.map((_,i)=>Math.hypot(...d.slice(3*i,3*i+3))));
        const s=(playing?Math.sin(ts*.0038):1)*Number(node('Amp').value)/max;
        if(frames.length)node('Frame').value=frames.length-1;
        draw(r.atoms.map((a,i)=>({el:a.el,x:a.x+s*d[i*3],y:a.y+s*d[i*3+1],z:a.z+s*d[i*3+2]})),num(m.frequency,2)+' cm⁻¹');
        if(playing)raf=requestAnimationFrame(oscillate);
      }
      node('Play').onclick=()=>{
        if(playing){stop();draw(r.atoms,num(r.energy,9)+' Ha');return}
        playing=true;painter.state.bonds=Molecule.bonds(r.atoms);node('Play').textContent=t('Pause','停止');oscillate(0);
      };
      node('Mode').onchange=node('Amp').oninput=()=>{if(!playing)oscillate(0)};
    }
    draw(r.atoms,num(r.energy,9)+' Ha');
    node('Open').onclick=()=>{loadRemote(r);close()};
    node('JSON').onclick=()=>download(file+'.json',JSON.stringify(r,null,2),'application/json');
    node('XYZ').onclick=()=>download(file+'.xyz',Molecule.toXYZ({name:r.name,atoms:r.atoms}));
    const csv=()=>[
      'energy_Ha,scf_Ha,correlation_Ha,spin_squared,dipole_D',[r.energy,r.scfEnergy,r.correlationEnergy,r.spinSquare,r.dipoleDebye].join(','),
      '','step,energy_Ha',...frames.map((f,i)=>[i,f.energy].join(',')),
      '','mode,frequency_cm-1,reduced_mass_u',...modes.map((m,i)=>[i+1,m.frequency,m.reducedMass].join(',')),
      '','state,energy_eV,wavelength_nm,oscillator_strength',...xs.map(e=>[e.state,e.energyEV,e.wavelengthNM,e.oscillatorStrength].join(',')),
      '','branch,state,delta_eV,wavelength_nm,delta_Ms,residual_Ha',...(r.eom?.deltaEV||[]).map((e,i)=>[r.eom.branch,i+1,e,
        r.eom.branch==='eom-ee'&&e>1e-6?1239.841984332/e:'',r.eom.deltaMs??'',r.eom.residualHa?.[i]??''].join(',')),
      '','natural_orbital,occupation',...(cas?.occupations||[]).map((x,i)=>[i+1,x].join(',')),
      '','atom,mulliken_charge,alpha_minus_beta,spin_x,spin_y,spin_z',...r.charges.map((q,i)=>[i+1,q,r.spinPopulations?.[i],...(r.spinVectors?.[i]||[])].join(',')),
      '','MO,spin,occupation,energy_Ha',...r.orbitals.map((o,i)=>[i+1,o.spin,o.occupation,o.energy].join(','))
    ].join('\r\n');
    node('CSV').onclick=()=>download(file+'.csv',csv(),'text/csv');
    if(r.calculation)node('Study').onclick=async()=>{
      try{download(file+'-study.zip',await StudyArchive.pack(await PySCFStudy.files(r,csv())))}
      catch(e){notify(e.message)}
    };
  }
  globalThis.showPySCFResult=showPySCFResult;
  async function showLog(id){
    stopPolling();
    const log=await api('tail',{id});
    const raw=/\.(?:out|log)$/.test(log.filename)&&log.filename!=='pyscf.log';
    const text=log.text+(log.stderr?'\n\n── stderr ──\n'+log.stderr:'');
    show('実行ログ　#'+id,'',`
      ${bar(btn('jobs','ジョブ管理に戻る','','link')+action('jobsLog','更新',id))}
      <label>標準出力とエラーの末尾<textarea class="mono" id="jobsText" readonly rows="13">${esc(text||'出力を待っています。')}</textarea></label>
      ${bar(action('jobsDownload','標準出力を保存',id)+action('jobsDiagnose','エラーログ診断',id)+(raw?action('jobsParse','出力を解析',id,'btn primary'):''))}`,true);
    $('#jobsText').scrollTop=$('#jobsText').scrollHeight;
  }
  Object.assign(actions,{
    async jobs(button,options){
      stopPolling();
      const requested=button?.dataset?.action==='conditionForm'&&store.conditions?.jobs?.jobsEngine;
      if(!token)return requested?actions.jobsPlanOffline():setup();
      const current=revision;
      try{
        const data=await api('list');
        if(current!==revision)return;
        if(requested&&!data.engines.includes(requested)){
          actions.jobsPlanOffline();
          notify(t('The saved engine is unavailable in this session. Review the offline plan.','保存されたエンジンが未接続のため、オフラインの計算計画を表示します。'));
          return;
        }
        connected(data,options?.initialLaunch===true)
      }
      catch(e){if(current===revision)setup(e.message)}
    },
    jobsPlanOffline(){connected({engines:['pyscf','orca','gaussian'],machine:{offline:true,cores:Math.max(1,navigator.hardwareConcurrency||4),memoryMB:8192},offline:true})},
    jobsCopy:()=>copyText(command),
    jobsSuggest(){resources(true);globalThis.captureConditions?.()},
    jobsAdd(el){
      const spec=currentSpec();
      return mutation(el,'enqueue',{spec,policy:spec.engine==='pyscf'?$('#jobsReuseMode')?.value:undefined});
    },
    async jobsShare(el){
      const pack=await api('reuse-export',{id:+el.dataset.id});
      download(pack.digest+'.aether-reuse',aetherResourceBytes(pack.data),'application/gzip');
    },
    async jobsLookup(){await reviewReuse(currentSpec())},
    jobsImportRecord(){
      const node=$('#reuseFile');
      node.onchange=async()=>{
        const f=node.files[0];node.value='';
        if(!f)return;
        try{
          if(f.size>1048576)throw Error('Maximum 1 MiB.');
          const raw=new Uint8Array(await f.arrayBuffer());
          let str='';
          for(let i=0;i<raw.length;i+=8192)str+=String.fromCharCode(...raw.subarray(i,i+8192));
          const item=await api('reuse-import',{data:btoa(str)});
          await openPySCFJob(item.spec);
          if(item.spec.autoRetry)$('#jobsAutoRetry').checked=true;
          await reviewReuse(currentSpec(),item);
        }catch(e){notify(e.message)}
      };
      node.click();
    },
    jobsSpec(){
      for(const field of [$('#jobsMethodFind'),$('#jobsBasisFind')])if(field?.value)throw Error('Resolve the search text first · '+field.value);
      const {atoms,name}=state.m;
      const spec={name:cleanTitle(name)||'Molecule',atoms:atoms.map(({el,x,y,z})=>({el,x,y,z})),
        engine:$('#jobsEngine').value,method:$('#jobsMethod').value,basis:$('#jobsBasis').value,task:$('#jobsTask').value,
        charge:$('#jobsCharge').valueAsNumber,multiplicity:$('#jobsSpin').valueAsNumber,
        cores:$('#jobsCores').valueAsNumber,memoryMB:$('#jobsMemory').valueAsNumber,scratchMB:$('#jobsScratch').valueAsNumber,
        autoRetry:$('#jobsAutoRetry')?.checked||false};
      if(spec.engine!=='pyscf')spec.advanced=NativeOptions.validate(spec,NativeOptions.read('jobs'),true);
      else spec.pyscf=PySCFOptions.validate({...spec,pyscf:pyValues()});
      return spec;
    },
    jobsStop:el=>mutation(el,'stop',{id:+el.dataset.id}),
    jobsCheckpoint:el=>mutation(el,'restart-checkpoint',{id:+el.dataset.id}),
    jobsGBW:el=>mutation(el,'restart-gbw',{id:+el.dataset.id}),
    async jobsProps(el){const {text}=await api('log',{id:+el.dataset.id});globalThis.openSpectra(text)},
    jobsRetry:el=>mutation(el,'retry',{id:+el.dataset.id}),
    async jobsRecover(el){
      if($('#localJobs'))return mutation(el,'recover',{id:+el.dataset.id});
      el.disabled=true;
      try{await api('recover',{id:+el.dataset.id});await actions.study()}
      finally{el.disabled=false}
    },
    jobsDiagnose:()=>globalThis.openDiagnostics($('#jobsText').value,''),
    async jobsDetails(el){const {result}=await api('result',{id:+el.dataset.id});showPySCFResult(result)},
    pyResults(){showPySCFResult(state.result)},
    async jobsOpen(el){const {result}=await api('result',{id:+el.dataset.id});loadRemote(result);close();notify('計算結果を開きました。')},
    async jobsSave(el){const {result}=await api('result',{id:+el.dataset.id});download('aether-'+el.dataset.id+'.json',JSON.stringify(result,null,2),'application/json')},
    jobsLog:el=>showLog(+el.dataset.id),
    async jobsDownload(el){const {text,filename}=await api('log',{id:+el.dataset.id});download('aether-'+el.dataset.id+'-'+filename,text)},
    async jobsParse(el){const {text,filename}=await api('log',{id:+el.dataset.id});useText(text,filename)},
    async jobsSlurmStatus(el){
      el.disabled=true;
      try{const reply=await api('slurm-status');if($('#jobsSlurmState'))$('#jobsSlurmState').textContent=reply.state}
      finally{el.disabled=false}
    },
    async jobsSlurmFetch(el){
      el.disabled=true;
      try{const {result}=await api('slurm-fetch');if(el.isConnected&&panel.open){loadRemote(result);close();notify('Slurm の結果を開きました。')}}
      finally{el.disabled=false}
    }
  });
  if(launch&&!document.documentElement.dataset.desktopLaunch)queueMicrotask(()=>actions.jobs(null,{initialLaunch:true}));
})();
