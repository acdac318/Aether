'use strict';
;(()=>{
  const defaults={maxIterations:80,energyTolerance:1e-10,densityTolerance:1e-9,guess:'atomic',diis:true,diisStart:1,diisHistory:8,damping:0,dampingSteps:5,levelShift:0,screening:1e-14,symmetry:'auto',stateSearch:'auto'};
  const ranges={maxIterations:[1,1000,1],energyTolerance:[1e-13,1e-4],densityTolerance:[1e-12,1e-3],diisStart:[1,100,1],diisHistory:[2,20,1],damping:[0,.95],dampingSteps:[0,100,1],levelShift:[0,5],screening:[0,1e-6]};
  const choices={stateSearch:['auto','first'],guess:['atomic','core'],symmetry:['auto','off'],diis:[true,false]};
  const valid=(key,x)=>Object.hasOwn(ranges,key)?Number.isFinite(x)&&x>=ranges[key][0]&&x<=ranges[key][1]&&(!ranges[key][2]||Number.isInteger(x)):Object.hasOwn(choices,key)&&choices[key].includes(x);
  function checked(o){
    if(!o||Array.isArray(o)||typeof o!=='object')throw Error('Use an object for SCF settings.');
    if(Object.hasOwn(o,'iterationRules'))o={...o,iterationRules:JSON.stringify(AetherSCFRules.parse(o.iterationRules))};
    for(const [k,v] of Object.entries(o))if(k!=='iterationRules'&&!valid(k,v))throw Error('Invalid SCF setting · '+k);
    return {...defaults,...o};
  }
  globalThis.SCFTuning=Object.freeze({defaults,checked,ranges,choices});
  if(typeof document==='undefined')return;
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const id=k=>'scf_'+k;
  function set(values){
    const data=checked(values),rules=$('#scf_iterationRules');
    rules.value=data.iterationRules||'';rules.parentElement.hidden=!rules.value;
    for(const k of Object.keys(defaults))$('#'+id(k)).value=String(data[k]);
  }
  function get(){
    const data={};
    for(const [k,v] of Object.entries(defaults)){
      const n=$('#'+id(k));data[k]=typeof v==='number'?n.valueAsNumber:typeof v==='boolean'?n.value==='true':n.value;
    }
    if($('#scf_iterationRules').value)data.iterationRules=$('#scf_iterationRules').value;
    return checked(data);
  }
  let rememberSolver;
  actions.tuning=()=>{
    const names={
      maxIterations:t('Maximum SCF cycles','SCF 反復上限'),energyTolerance:t('Energy tolerance (Ha)','エネルギー収束値（Ha）'),densityTolerance:t('Density tolerance','密度収束値'),
      damping:t('Damping factor','減衰係数'),dampingSteps:t('Damped cycles','減衰の反復数'),diisStart:t('First DIIS cycle','DIIS 開始回'),diisHistory:t('DIIS vectors','DIIS 履歴数'),
      levelShift:t('Level shift (Ha)','レベルシフト（Ha）'),screening:t('Integral screening','積分の打ち切りしきい値')
    };
    const number=k=>{const [min,max,step]=ranges[k];return field(names[k],id(k),defaults[k],'number','step="'+(step||'any')+'" min="'+min+'" max="'+max+'"')};
    const d=state.result?.diagnostics;
    show(t('SCF & symmetry','SCF と対称性'),'',bar(named()+'<span>'+esc(level())+'</span>')+
      (d?'<div class="note">'+t('Last run','直近の計算')+' · '+(d.integralCacheHit?t('Integrals from cache','積分をキャッシュから取得')+' · ':'')+d.computedBlocks+' / '+d.totalBlocks+' '+t('integral blocks evaluated','積分ブロックを計算')+' · '+d.reusedBlocks+' '+t('reused','再利用')+' · '+d.screenedBlocks+' '+t('screened','省略')+'<br>'+num(d.integralMs,1)+' ms ('+t('integrals','積分')+') · '+num(d.scfMs,1)+' ms (SCF)<details><summary>'+d.symmetryOperations.length+' '+t('verified operations','個の対称操作')+'</summary>'+d.symmetryOperations.map(esc).join(' · ')+'</details></div>':'')+
      (globalThis.AetherLab?select(t('SCF algorithm','SCF アルゴリズム'),'labSolver',{}):'')+
      '<label hidden>'+t('Iteration rules','反復の制御規則')+'<textarea readonly id="scf_iterationRules" rows="3" translate="no"></textarea></label>'+
      '<div class="split">'+select(t('Symmetry','対称性'),id('symmetry'),{auto:t('Auto · verified operations','自動・確認できた対称操作'),off:t('Off','無効')})+
      select(t('Initial density','初期密度'),id('guess'),{atomic:t('Atomic','原子密度'),core:t('Core Hamiltonian','内殻ハミルトニアン')})+
      select(t('Open-shell state','開殻の解'),id('stateSearch'),{auto:t('Check stability and follow lower states','安定性を検査し、より低い解を探索'),first:t('First stationary point only','最初の停留点のみ')})+
      number('energyTolerance')+number('densityTolerance')+number('maxIterations')+number('screening')+'</div>'+
      '<details><summary>'+t('Convergence controls','収束制御')+'</summary><div class="split">'+select('DIIS',id('diis'),{true:'On',false:'Off'})+
      ['diisStart','diisHistory','damping','dampingSteps','levelShift'].map(number).join('')+'</div></details>'+
      '<p>'+t('Applies to local single points. Looser thresholds can change results. Recheck final energies with tight tolerances and symmetry off.','端末の一点計算に適用します。しきい値を緩めると結果が変わる場合があります。最終値は厳しい収束条件と対称性オフでも確認してください。')+'</p>'+
      bar(btn('tuneDefault',t('Defaults','標準に戻す'),'','link')+btn('tuneStable',t('Damped SCF','減衰 SCF'))+primary('tuneSave',t('Apply & return','適用して戻る'))),true);
    set(state.m.tuning||{});
    rememberSolver=globalThis.AetherLab?.bindSCF(set,get);
  };
  actions.tuneDefault=()=>set({});
  actions.tuneStable=()=>set({damping:.35,dampingSteps:8,levelShift:.2,diisStart:4,maxIterations:200});
  actions.tuneSave=()=>{const v=get();rememberSolver?.();state.m.tuning=v;invalidate();actions.configure()};
})();
