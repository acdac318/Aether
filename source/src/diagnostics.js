// Pure log analysis and resource planning, also required by the local bridge.
// Log text is display-only. No keyword, path or command is derived from it.
;(()=>{
  'use strict';
  const labels={orca:'ORCA',gaussian:'Gaussian',qe:'Quantum ESPRESSO',pyscf:'PySCF',unknown:'未識別'};
  const recipes={
    orca:'! TRAH   /   %scf MaxIter 300 end',
    gaussian:'SCF=(XQC,MaxCycle=256)',
    pyscf:'mf.newton() · max_cycle = max(200, max_cycle)',
    qe:'&ELECTRONS の mixing_beta を 0.2 程度に下げ、electron_maxstep を 200 に増やす例があります。'
  };
  const rules=[
    ['disk',/No space left on device|disk quota exceeded|insufficient disk space|not enough space on (?:the )?disk/i,
      '作業ディスクの空き容量不足','スクラッチ領域の空き容量とユーザー割り当てを確認し、不要なファイルを整理してから実行してください。'],
    ['memory',/out of memory|insufficient memory|not enough memory|cannot allocate memory|allocation (?:failed|error)|failed to allocate|unable to allocate|malloc failed|bad_alloc|galloc:|(?:increase|insufficient|too small).{0,32}%?maxcore|MaxCore.{0,32}(?:too small|insufficient)|oom[-_ ]kill|not enough (?:dynamic )?memory|needs? more memory|Not enough memory to|Out-of-memory/i,
      'メモリ不足の可能性','同時実行を減らし、搭載 RAM とジョブの利用上限を確認します。ORCA はコア数を減らすと 1 プロセスあたりに多く割り当てられます。'],
    ['time',/TIME LIMIT|walltime.+(?:exceeded|limit)|DUE TO TIMEOUT|Maximum CPU time exceeded/i,
      '制限時間に到達','実行時間の上限と終了時刻を確認します。再開用データがあれば、同じ入力とバージョンで継続できるか調べてください。'],
    ['pseudo',/pseudopotential.*(?:not found|missing|incompatible)|(?:cannot open|unable to open|error (?:in )?(?:reading|opening)|not found).*\.UPF\b|\.UPF\b.*(?:not found|does not exist)|Error in routine (?:readpp|read_pp|read_upf)\b/i,
      '擬ポテンシャルを読み込めません','pseudo_dir と ATOMIC_SPECIES の UPF 名、ファイルの権限、元素、交換相関汎関数を照合してください。'],
    ['io',/Error in routine davcio\b|(?:Erroneous|Error) (?:write|read)|permission denied|FileIO operation|I\/O error|cannot open file|failed to open file|no such file or directory/i,
      '作業ファイルの読み書きに失敗','保存先、アクセス権、空き容量を確認します。QE では outdir と prefix、Gaussian ではスクラッチの場所も確認してください。'],
    ['basis',/basis (?:set|functions?).*(?:not available|not found|unknown|undefined|missing|does not exist)|(?:no|missing|unknown|unrecognized) (?:auxiliary )?basis set|atomic number out of range for .*basis|basis set data is not on/i,
      '基底関数の指定に問題があります','各元素に対応する基底関数を選び、補助基底と有効内殻ポテンシャルの指定も確認してください。'],
    ['spin',/combination of multiplicity|multiplicity.*(?:impossible|invalid|not possible|inconsistent|odd number|even number)|(?:number of electrons|electrons).*(?:incompatible|not consistent|inconsistent|odd and|even and|impossible)|spin.*not consistent with electron|charge and multiplicity.*(?:invalid|wrong)/i,
      '電子数と多重度が一致しません','分子電荷、原子の欠落、スピン多重度を確認します。偶数電子なら多重度は奇数、奇数電子なら偶数です。'],
    ['geometry',/atoms? (?:are |too )?too close|atoms? .*too close|small interatomic distances|coincident atoms|atomic positions.*(?:overlap|coincide)|atoms.*same position|FormBX had a problem|linear angle in bend|Error in internal coordinate system/i,
      '構造または内部座標に問題があります','重複原子、Å と bohr の違い、結合角が 180 度に近い参照点、周期セルの境界を確認してください。'],
    ['input',/QPErr|syntax error|unrecognized or duplicated keyword|(?:unrecognized|unknown|illegal|invalid) (?:input|keyword)|error (?:while |in )?reading (?:namelist|card|input)|bad line in namelist|namelist .*not found|Error in routine (?:read_namelists|card_atomic_positions|read_cards)|End of file in ZSymb/i,
      '入力の構文を確認してください','指摘された行の直前も含めて、キーワード、区切り、空行、括弧の対応を確認します。使用中の版で使える項目を選んでください。'],
    ['parallel',/not enough slots|unable to launch.*(?:MPI|orted)|mpirun.*(?:not found|could not|unable to)|error while loading shared libraries|cannot find.*(?:MPI|orca_scf)/i,
      '実行環境または並列起動に問題があります','1 コアでも動くかを確認します。並列実行では利用可能なコア数、MPI の版、実行ファイルと共有ライブラリの場所を確認してください。'],
    ['opt',/optimization (?:has )?(?:stopped|failed|did not converge|has not converged|not converged)|Number of steps exceeded|THE OPTIMIZATION DID NOT CONVERGE|maximum number of (?:geometry|optimization|ionic) steps.*(?:exceeded|reached)|bfgs.*(?:not converged|failed)/i,
      '構造最適化が未収束です','最後の構造と力を確認し、妥当ならその構造から再開します。初期配置や拘束、最適化ステップ数を見直してください。'],
    ['bands',/too few bands|not enough bands|occupation numbers.*(?:wrong|bad)|Error in routine (?:c_bands|diagonalize|electrons_scf)|S matrix not positive definite/i,
      '固有値計算や占有数の問題','QE の場合は電子数に対する nbnd、金属の占有数、擬ポテンシャルとカットオフ、原子の重なりを確認してください。'],
    ['scf',/\bSCF\s+(?:wavefunction\s+)?(?:is |has |has been )?(?:NOT CONVERGED|FAILED TO CONVERGE|DID NOT CONVERGE|CONVERGENCE (?:FAILED|FAILURE)|HAS NOT CONVERGED)\b|SCF failed after \d+|no convergence in SCF|convergence failure\s*--\s*run terminated|convergence NOT achieved after\s+\d+|SCF procedure failed to converge/i,
      'SCF が収束しませんでした','最初に構造、分子電荷、多重度、基底関数を確認します。設定が妥当なら収束アルゴリズムや反復上限を変更します。'],
    ['crash',/segmentation (?:fault|violation)|SIGSEGV|(?:^|\s)SIGKILL\b|bus error|floating point exception/i,
      'プロセスが異常終了しました','メモリやライブラリ、OS の終了記録を調べます。小さい入力で再現するか確認してください。'],
    ['fatal',/Error termination (?:via|request|in)|ORCA finished by error termination|ORCA terminated abnormally|Error in routine\s+\S+|fatal error|MPI_ABORT|Traceback \(most recent call last\)|^\s*STOP [1-9]/i,
      '異常終了の記録があります','この行の少し前にあるエラーと標準エラー出力を確認してください。終了行だけでは原因を特定できません。']
  ];
  const early=/error|fail|not |memory|quota|too |no |cannot|unable|permission|allocate|alloc|unexpected|invalid|unrecognized|unknown|missing|illegal|unavailable|insufficient|combination|multiplicity|electrons|odd|even|\.UPF|devi|stop|exceeded|reached|QPErr|small|atom|formbx|angle|coincide|converge|increase|time|erroneous|GAlloc|segmentation|SIGSEGV|SIGKILL|exception|abort|termination|abnormal|traceback|oom[-_ ]kill|problem|end of file|fileio|denied|cpu|basis|positive definite|violation/i;
  function detect(s,filename){
    if(/\b(?:Program PWSCF|Quantum ESPRESSO|pw\.x)\b|Error in routine|convergence NOT achieved after|^\s*JOB DONE\./im.test(s))return 'qe';
    if(/Entering Gaussian|Gaussian(?:,? Inc\.| \d{2})|(?:termination|termination request) (?:of Gaussian|via Lnk1e)|\bSCF Done:|\bQPErr\b|convergence failure\s*--\s*run terminated/i.test(s))return 'gaussian';
    if(/ORCA\b|O\s+R\s+C\s+A\b|orca_scf|FINAL SINGLE POINT ENERGY|SCF NOT CONVERGED AFTER|%maxcore\b/i.test(s))return 'orca';
    if(/\bPySCF\b|AETHER_RESULT|converged SCF energy/i.test(s))return 'pyscf';
    if(/\b(?:pw|qe|pwscf)[_.-]/i.test(filename))return 'qe';
    if(/\.log$/i.test(filename))return 'gaussian';
    return 'unknown';
  }
  function analyze(text,filename='',force=''){
    if(typeof text!=='string'||text.length>64*1024*1024||text.includes('\0'))throw Error('64 Mi 文字以内のテキストログを選んでください。');
    const sample=text.length<=131072?text:text.slice(0,65536)+'\n'+text.slice(-65536);
    const engine=Object.hasOwn(labels,force)?force:detect(sample,String(filename));
    const hits=new Map();
    let n=0,normal=0,scfOK=0,begin=0;
    const lines=/[^\r\n]*(?:\r\n?|\n|$)/g;
    for(let match;(match=lines.exec(text))&&match[0];){
      n++;
      const s=match[0].slice(0,4096).trim();
      if(!s)continue;
      if(/^(?:Program PWSCF|Entering Gaussian System|\*+\s*O\s+R\s+C\s+A\s*\*+)/i.test(s)){
        hits.clear();normal=0;scfOK=0;begin=n;
      }
      if(/ORCA TERMINATED NORMALLY|Normal termination of Gaussian|^JOB DONE\.|^AETHER_RESULT /i.test(s))normal=n;
      if(/SCF CONVERGED AFTER|^\s*SCF Done:|convergence has been achieved|^converged SCF energy/i.test(s))scfOK=n;
      if(!early.test(s))continue;
      for(const [id,regex,title,detail] of rules){
        if(id==='scf'&&/(?:CP-?SCF|CPSCF|TD-?SCF|CI-?SCF|MC-?SCF)\b/i.test(s))continue;
        if(!regex.test(s))continue;
        let advice=detail;
        if(id==='scf'&&recipes[engine])advice+=' '+recipes[engine];
        hits.set(id,{id,title,detail,advice,evidence:s.slice(0,300),line:n});
        break;
      }
    }
    if(hits.get('scf')?.line<scfOK)hits.delete('scf');
    const issues=rules.map(([id])=>hits.get(id)).filter(Boolean);
    if(issues.length>1&&issues.at(-1).id==='fatal')issues.pop();
    if(issues.length===1&&issues[0].id==='fatal'&&engine==='gaussian'){
      const x=issues[0];
      if(/l50[23]\.exe/i.test(x.evidence))x.advice='SCF 計算中の終了です。直前の収束履歴とメモリを確認してください。未収束を示す行がないため自動再試行しません。';
      if(/l9999\.exe/i.test(x.evidence))x.advice='最適化のステップ上限、力と変位の判定表を確認してください。終了した Link 番号だけでは原因を特定できません。';
    }
    const status=issues.length?'error':normal?'ok':'incomplete';
    const retryable=status==='error'&&issues.length===1&&issues[0].id==='scf'&&['orca','gaussian','pyscf'].includes(engine);
    return {engine,status,issues,retryable,normal:normal>0,lines:n,begin,recipe:retryable?recipes[engine]:''};
  }

  // A planning estimate, not a measured peak. Count typical spherical AO
  // shells and budget dense matrices, extra response/MP2 work and scratch.
  const basisSizes={'sto-3g':[1,5,9],'6-31g':[2,9,13],'cc-pvdz':[5,14,18],'cc-pvtz':[14,30,34],
    '6-31g*':[2,14,18],'6-31g**':[5,14,18],'6-31+g*':[2,18,22],'6-31++g**':[6,18,22],
    '6-311g**':[6,18,26],'6-311++g**':[7,22,30],'aug-cc-pvdz':[9,23,27],'aug-cc-pvtz':[23,46,50],
    'cc-pvqz':[30,55,65],'def2-svpd':[8,23,28],'def2-tzvpd':[9,40,46],'def2-tzvppd':[17,43,50],
    'ano-rcc':[55,108,150],crenbl:[4,22,34],
    'def2-svp':[5,14,18],'def2-tzvp':[6,31,37],'def2-tzvpp':[14,31,37],'def2-qzvp':[30,57,65]};
  function resources(spec={},machine={}){
    const atoms=Array.isArray(spec.atoms)?spec.atoms:[];
    const map=spec.pyscf?.basisMap||{};
    const nbf=atoms.reduce((n,a,i)=>{
      const key=typeof map[i+1]==='string'?map[i+1]:typeof map[a.el]==='string'?map[a.el]:String(spec.basis||'sto-3g').toLowerCase();
      const shells=spec.pyscf?.customBases?.[key]?.[a.el]||globalThis.BasisCatalog?.[key]?.[a.el];
      if(Array.isArray(shells))return n+shells.reduce((sum,[l,row])=>sum+(2*l+1)*(row.length-1),0);
      const sizes=Object.hasOwn(basisSizes,key)?basisSizes[key]:basisSizes['6-31g'];
      return n+(globalThis.PySCFOptions?.profile([a]).heavy?Math.ceil(sizes[2]*2.2):sizes[['H','He'].includes(a.el)?0:['Li','Be','B','C','N','O','F','Ne'].includes(a.el)?1:2]);
    },0)*(spec.method==='ghf'?2:1);
    const method=String(spec.method).toLowerCase(),cc=['ccsd','ccsd(t)','eom-ee','eom-ip','eom-ea','nevpt2'].includes(method);
    const mp2=['mp2','casscf','b2plyp','rpa'].includes(method)||cc;
    const freq=['freq','optfreq'].includes(spec.task);
    const td=['tda','tddft'].includes(spec.task),roots=td?Math.min(160,Number(spec.pyscf?.roots)||3):0;
    const dft=['b3lyp','pbe0','pbe','wb97x','cam-b3lyp','b2plyp'].includes(method)||
      !!(spec.engine==='pyscf'&&!mp2&&!['rhf','uhf','rohf','ghf'].includes(method));
    const round=n=>Math.ceil(n/256)*256;
    const matrices=8*nbf*nbf/1e6;
    const estimatedMemoryMB=round(768+matrices*(100+120*mp2+80*freq+40*dft+8*roots)+(mp2?8*nbf**3/1e6:0)+(cc?nbf**4/1e6:0));
    const scratchMB=round(512+matrices*(120+120*freq+60*dft+12*roots)+(mp2?(cc?4:1)*nbf**4/1e6:0));
    const physical=Number(machine.memoryMB)>0?Math.floor(machine.memoryMB):8192;
    const available=Number(machine.cores)>0?Math.floor(machine.cores):4;
    const memoryMB=Math.min(estimatedMemoryMB,Math.floor(physical*.7/128)*128);
    const cores=Math.max(1,Math.min(available,Math.floor(memoryMB/256),Math.ceil(nbf/60),8));
    return {cores,memoryMB,scratchMB,maxCoreMB:Math.floor(memoryMB/cores),nbf,estimatedMemoryMB};
  }
  function input(spec,recovered=false){
    const {engine,cores,memoryMB,method,basis,task}=spec;
    if(!Number.isInteger(cores)||cores<1||cores>1024||!Number.isInteger(memoryMB)||memoryMB<256*cores||memoryMB>16777216)
      throw Error('コア数と合計メモリを確認してください。1 コアあたり最低 256 MB を指定します。');
    return globalThis.Formats.write(spec,{format:engine,method,basis,task,
      advanced:{...spec.advanced,cores,memoryMB},recovered});
  }
  globalThis.Diagnostics=Object.freeze({analyze,resources,input,recipes:Object.freeze(recipes),labels:Object.freeze(labels)});

  if(typeof document==='undefined'||typeof actions==='undefined')return;
  const statuses={ok:'正常終了の記録あり',error:'異常の可能性',incomplete:'終了記録がありません'};
  function report(text,filename){
    const data=analyze(text,filename);
    const {engine,status,issues}=data;
    const summary='<div class="row between"><b>'+labels[engine]+'</b><span class="badge '+(issues.length?'danger':'')+'">'+statuses[status]+'</span></div>';
    const findings=issues.map(x=>'<div class="list"><b>'+esc(x.title)+'</b><small class="small">'+x.line+' 行目</small>'+
      '<div class="note mono" style="overflow-wrap:anywhere;white-space:pre-wrap">'+esc(x.evidence)+'</div><p>'+esc(x.advice)+'</p></div>').join('');
    const info=status==='ok'?'既知のエラーは見つかりません。精度や電子状態、構造の妥当性は別途確認してください。':
      '実行中または出力が途中で切れた可能性があります。ログの末尾と標準エラー出力を確認してください。';
    $('#diagSummary').innerHTML=summary+(findings||'<p>'+info+'</p>')+
      (issues.some(x=>x.id==='scf')&&globalThis.RunInsights?RunInsights.diagnosis():'')+
      (data.retryable?'<div class="note">ジョブ管理では SCF 未収束時に 1 回だけ自動再試行できます。ログから計算条件や構造は引き継ぎません。</div>':'')+
      (data.begin>1?'<p>最後の実行開始行以降を診断しました。</p>':'');
    return data;
  }
  function openDiagnostics(text='',filename=''){
    show('エラーログ診断','',[
      '<p>Gaussian、ORCA、Quantum ESPRESSO、PySCF のログをこの端末で調べます。ファイルの送信や計算の実行はありません。</p>',
      '<div class="row"><input type="file" accept=".out,.log,.txt,.err,.stdout,.stderr" id="diagFile" hidden>',
      btn('diagChoose','ログを選ぶ','FolderOpen')+'<span class="small" id="diagName"></span></div>',
      '<label>ログを貼り付け<textarea class="mono" rows="5" id="diagText" spellcheck="false" placeholder="標準出力や標準エラー出力"></textarea></label>',
      bar(btn('diagClear','消去','','link')+primary('diagCheck','診断する')),
      '<div class="list" role="status" id="diagSummary"></div>',
      bar('<small class="small">診断はログの文言に基づく推定です。</small>'+btn('jobs','ジョブ管理を開く'))
    ].join(''),true);
    const input=$('#diagText'),chooser=$('#diagFile');
    function load(content,name){
      report(content,name);
      const large=content.length>96000;
      input.value=large?content.slice(-96000):content;
      input.readOnly=large;
      input.dataset.name=name;
      $('#diagName').textContent=name+(large?'　末尾のみ表示・全体を診断':'');
      $('[data-action="diagCheck"]').disabled=large;
    }
    chooser.onchange=async()=>{
      const file=chooser.files?.[0];if(!file)return;
      chooser.value='';
      try{
        if(file.size>64*1024*1024)throw Error('64 MiB 以下のログを選んでください。');
        const content=await file.text();
        if(chooser.isConnected)load(content,file.name);
      }catch(e){notify(e.message)}
    };
    input.oninput=()=>{$('#diagSummary').replaceChildren();$('#diagName').textContent='';input.dataset.name=''};
    if(text)load(text,filename);
    else input.focus();
  }
  globalThis.openDiagnostics=openDiagnostics;
  Object.assign(actions,{
    diagnostics:()=>openDiagnostics(),
    diagChoose:()=>$('#diagFile').click(),
    diagClear:()=>openDiagnostics(),
    diagCheck(){
      const box=$('#diagText');
      if(!box.value.trim())throw Error('出力ログを入力してください。');
      report(box.value,box.dataset.name||'');
    }
  });
})();
