;(() => {
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const sample='! RHF STO-3G SP\n\n* xyz 0 1\nH  -0.37  0  0\nH   0.37  0  0\n*\n';
  const id=s=>document.getElementById('migration'+s);
  const button=(k,label,cls='')=>'<button type="button" class="btn '+cls+'" id="migration'+k+'">'+label+'</button>';
  const file=(k,label,ext)=>button(k,label)+'<input type="file" id="migration'+k+'File" accept="'+ext+'" hidden style="display:none">';
  // Keep the accepted reference summary in this tab only. Never store raw output or add it to a bundle.
  let retained=null;
  const caveat=optimized=>optimized?
    t('Optimized structures may differ. Verify grid and convergence settings.','最適化後の構造は異なる可能性があります。格子と収束設定を確認してください。'):
    t('Verify grid and convergence settings separately.','格子と収束設定は別途確認してください。');
  function csv(mapping,ref,energy,isResult){
    if(!Number.isFinite(ref.deltaHa))return;
    const {method,basis,task,charge,multiplicity}=mapping.spec;
    const headers='method,basis,task,charge,multiplicity,orca_Ha,pyscf_Ha,pyscf_minus_orca_Ha,pyscf_source,frozen_orbitals\r\n';
    const values=[method,basis,task,charge,multiplicity,ref.energy,energy,ref.deltaHa,isResult?'job':'manual',mapping.spec.pyscf.frozen??0];
    download('orca-pyscf.csv',headers+values.join(',')+'\r\n','text/csv;charset=utf-8');
  }
  globalThis.showMigrationDelta=r=>{
    if(!retained)return;
    const {mapping,ref}=retained,delta=Migration.compareResult(mapping,ref,r);
    if(!Number.isFinite(delta.deltaHa))return;
    const box=document.createElement('div');box.className='note';box.id='migrationComparison';
    box.innerHTML=bar('<b>Δ (PySCF − ORCA) '+delta.deltaHa.toExponential(7)+' Ha</b>'+button('ResultCSV','CSV'))+
      '<div class="small">ORCA '+delta.energy.toFixed(12)+' Ha · '+esc(mapping.source.filename)+'<br>'+caveat(delta.optimized)+'</div>';
    document.getElementById('pyResultCanvas').closest('.trajScene').before(box);
    id('ResultCSV').onclick=()=>csv(mapping,delta,r.energy,true);
  };
  function openMigration(text='',filename='input.inp',pairedLog=null){
    show(t('ORCA → PySCF','ORCA → PySCF 移行'),'',[
      '<p>'+t('Review an ORCA input locally. Opening the job planner replaces the current molecule. Queue jobs separately.','ORCA 入力をローカルで確認します。ジョブ管理に転送すると現在の分子が切り替わります。実行は別途指示してください。')+'</p>',
      bar(file('Load',t('Open .inp','入力を開く'),'.inp,.in,.txt')+button('Sample',t('Try H₂','H₂ の例'))+'<span class="small" translate="no" id="migrationName"></span>'),
      '<label>ORCA · XYZ<textarea class="mono" id="migrationInput" translate="no" rows="6" spellcheck="false" maxlength="1048576" placeholder="! RHF STO-3G SP"></textarea></label>',
      bar('<span id="migrationStatus" class="small" role="status"></span>'+button('Native','ORCA · Advanced…')+button('Check',t('Review settings','設定を照合'))),
      '<div id="migrationReport"></div>',
      '<aside id="migrationReference" hidden><details><summary style="cursor:pointer">'+t('Compare with an ORCA log','ORCA ログと比較')+'</summary>',
      '<p>'+t('Use the original ORCA output with its input echo. Load a PySCF job result (.json), or enter its matching total energy in Ha manually.','入力欄を含む ORCA 出力を選び、PySCF のジョブ結果 JSON を開くか、対応する全エネルギーを Ha で入力してください。')+'</p>',
      bar(file('Log','ORCA .out','.out,.log,.txt')+file('Candidate','PySCF .json','.json')+field('PySCF · Ha','migrationEnergy','','number','step="any"')),
      '<div id="migrationDelta" role="status" class="small"></div>'+button('CSV','CSV')+'</details></aside>',
      '<div id="migrationNext" hidden><p>'+t('Engine defaults, integral approximations and convergence criteria may differ. Verify a known result before larger runs.','既定値、積分近似、収束基準は計算エンジンによって異なります。大きな計算の前に既知の結果で検証してください。')+'</p>',
      '<label id="migrationConsent" class="row" style="align-items:center;flex-direction:row"><input type="checkbox" id="migrationAccept">'+t('I reviewed the differences.','差異を確認しました。')+'</label>',
      bar(button('Save',t('Transfer & save .aether','転送して .aether 保存'))+button('Transfer',t('Open job planner','ジョブ管理に転送'),'primary'))+'</div>'
    ].join(''),true);
    let m=null,ref=null,review=false,candidate=null,original=null;
    // Browsers normalize CRLF inside a textarea. Retain the original bytes of
    // an ASCII deck until the first edit, and never persist a private input.
    const deck=()=>original?.shown===id('Input').value ? original.raw : id('Input').value;
    function nativeReport(){
      if(!globalThis.OrcaNative)return;
      const doc=Migration.inspectNative(deck());
      if(!doc.safe)return;
      const box=document.createElement('div');
      box.className='note';box.id='migrationNativeReport';
      const components=[
        doc.method,doc.reference,doc.task,doc.basis.default,doc.solvation,doc.solvent,doc.guess,
        doc.atoms.length+' '+t('atoms','原子'),doc.electrons+' '+t('electrons','電子'),
        doc.cores+' CPU',doc.memoryMB?doc.memoryMB+' MB':t('Default memory','既定のメモリ')
      ].filter(Boolean);
      const dependencies=doc.files.map(f=>f.name);
      const note=t('PySCF transfer is unavailable. Save the ORCA input without changing its settings. No calculation starts here.',
        'PySCF には転送できません。条件を保持した ORCA 入力を保存できます。ここでは計算を開始しません。');
      const review=JSON.stringify({keywords:doc.keywords,blocks:doc.blocks,
        overrides:doc.basis.byElement,atomOverrides:doc.basis.byAtom},null,2);
      box.innerHTML='<b translate="no">ORCA Native</b><p>'+note+'</p><div class="small" translate="no">'+
        esc(components.join(' · '))+'</div>'+
        (dependencies.length?'<p>'+t('Required separately','別途必要なファイル')+' · '+esc(dependencies.join(', '))+'</p>':'')+
        '<details><summary>'+t('Review native settings','ORCA の条件を確認')+
        '</summary><pre style="max-height:22vh;overflow:auto;white-space:pre-wrap;overflow-wrap:anywhere" translate="no">'+
        esc(review)+'</pre></details>'+button('NativeSave',t('Save ORCA input','ORCA 入力を保存'),'primary');
      id('Report').prepend(box);
      id('NativeSave').onclick=()=>{
        if(doc.source!==deck())return clear();
        download('calc.inp',OrcaNative.write(doc),'text/plain;charset=utf-8');
      };
    }
    function enable(){
      const disabled=!m?.spec||review&&!id('Accept').checked;
      id('Save').disabled=disabled;id('Transfer').disabled=disabled;
    }
    function clear(){
      m=null;ref=null;candidate=null;id('CSV').hidden=true;
      id('Report').replaceChildren();id('Status').textContent='';
      id('Reference').hidden=id('Next').hidden=true;
      id('Delta').textContent='';id('Energy').value='';id('Accept').checked=false;
      enable();
    }
    function inspect(){
      clear();
      try{
        m=Migration.map(deck(),filename);
        const colors={blocked:'#fff0ef',review:'#f7f5ee',mapped:'var(--field)'};
        const labels={blocked:t('Blocked','未対応'),review:t('Review','要確認'),mapped:t('Mapped','反映')};
        const count=k=>m.features.filter(f=>f.status===k).length;
        id('Status').textContent=Object.keys(labels).map(k=>labels[k]+' '+count(k)).join('  ·  ');
        const list=m.features.slice().sort((a,b)=>Object.keys(labels).indexOf(a.status)-Object.keys(labels).indexOf(b.status));
        id('Report').innerHTML='<div style="max-height:34vh;overflow:auto;overflow-wrap:anywhere" tabindex="0">'+list.map(f=>
          '<div style="margin:3px 0;padding:10px 13px;border-radius:9px;background:'+colors[f.status]+'">'+
          '<div class="row between"><b translate="no">'+esc(f.source)+' → '+esc(f.target)+'</b><span class="small">'+labels[f.status]+'</span></div>'+
          (f.note?'<div class="small">'+esc(f.note)+'</div>':'')+'</div>').join('')+'</div>'+
          (m.blocked?'<p>'+t('Edit the input and review again. Transfer is disabled while any item is blocked.','入力を修正して再照合してください。未対応の項目がある間は転送できません。')+'</p>':'');
        if(m.blocked)return nativeReport();
        review=count('review')>0;
        id('Next').hidden=id('Reference').hidden=false;
        id('Consent').style.display=review?'flex':'none';enable();
      }catch(err){id('Status').textContent=err.message;nativeReport()}
    }
    function load(raw,fileName){
      filename=fileName;id('Name').textContent=fileName;id('Input').value=raw;
      original={raw,shown:id('Input').value};
      if(raw)inspect();else clear();
    }
    function delta(manual=false){
      if(manual)candidate=null;
      id('CSV').hidden=true;
      if(!ref){id('Delta').textContent=candidate?t('Choose the ORCA log.','ORCA ログを選んでください。'):'';return}
      const energy=id('Energy').valueAsNumber;
      const comparison=Migration.compareResult(m,ref,candidate||(Number.isFinite(energy)?energy:null));
      const ok=Number.isFinite(comparison.deltaHa);
      id('CSV').hidden=!ok;
      id('CSV').onclick=()=>csv(m,comparison,energy,!!candidate);
      id('Delta').textContent=[
        Number.isFinite(ref.energy)?'ORCA  '+ref.energy.toFixed(12)+' Ha':'',
        ...comparison.warnings,
        ok?'Δ (PySCF − ORCA)  '+comparison.deltaHa.toExponential(7)+' Ha':'',
        ok?caveat(ref.optimized):'',
        ref.compatible?t('Transfer retains the reference for matching PySCF results in this tab.','転送するとこのタブで対応する PySCF 結果に参照値を表示します。'):''
      ].filter(Boolean).join(' · ');
    }
    for(const k of ['Load','Log','Candidate']){
      const node=id(k+'File');
      id(k).onclick=()=>node.click();
      node.onchange=async()=>{
        const f=node.files[0];node.value='';
        if(!f)return;
        const current=m,isLog=k==='Log',result=k==='Candidate';
        id('CSV').hidden=true;
        if(isLog){ref=null;id('Delta').textContent=''}else if(result){candidate=null;id('Energy').value=''}else clear();
        try{
          if(f.size>(isLog?32:result?16:1)*1048576)throw Error(isLog?'ORCA log ≤ 32 MiB':result?'JSON ≤ 16 MiB':'ORCA input ≤ 1 MiB');
          const raw=k==='Load'?new TextDecoder('utf-8',{fatal:true,ignoreBOM:true}).decode(await f.arrayBuffer()):await f.text();
          if(!node.isConnected)return;
          if(k==='Load')load(raw,f.name);
          else if(current===m&&m?.spec){
            if(result){
              const obj=JSON.parse(raw);
              if(obj.converged!==true||!/^PySCF /i.test(obj.method))throw Error(t('Choose a converged PySCF job result.','収束した PySCF ジョブの結果を選んでください。'));
              candidate=External.readResult(obj);id('Energy').value=candidate.energy;
            }else ref=Migration.compare(m,raw);
            delta();
          }
        }catch(e){
          if(node.isConnected)id(k==='Load'?'Status':'Delta').textContent=e.message;
        }
      };
    }
    async function transfer(save){
      if(!m?.spec||id('Transfer').disabled)return;
      const spec=m.spec,next=ref?.compatible?{mapping:m,ref}:null;
      id('Transfer').disabled=id('Save').disabled=true;
      try{
        await globalThis.openPySCFJob(spec);
        retained=next;
        if(save&&document.getElementById('jobsEngine')?.value==='pyscf'){
          globalThis.captureConditions?.();
          await actions.bundle();
        }
      }catch(err){if(id('Status')){id('Status').textContent=err.message;enable()}else notify(err.message)}
    }
    id('Native').onclick=()=>openOrcaLab(id('Input').value,filename);
    id('Check').onclick=inspect;
    id('Sample').onclick=()=>load(sample,'H2.inp');
    id('Input').oninput=()=>{original=null;clear()};
    id('Accept').onchange=enable;
    id('Energy').oninput=()=>delta(true);
    id('Transfer').onclick=()=>transfer(false);
    id('Save').onclick=()=>transfer(true);
    load(text,filename);
    globalThis.MigrationBatch?.mount();
    if(pairedLog!=null&&m?.spec){
      id('Reference').querySelector('details').open=true;
      try{ref=Migration.compare(m,pairedLog);delta()}catch(err){id('Delta').textContent=err.message}
    }
  }
  globalThis.openMigration=openMigration;
  actions.migrate=()=>state.m.source?.format==='orca-input'&&sourceText()?openMigration(sourceText(),state.m.source.filename):openMigration();
})();
