;(() => {
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const node=k=>document.getElementById('ol'+k);
  const b=(k,title,cls='')=>'<button type="button" class="btn '+cls+'" id="ol'+k+'">'+esc(title)+'</button>';
  const geometry='* xyz 0 1\nO 0 0 0\nH -.75716 .58626 0\nH .75716 .58626 0\n*\n';
  const presets={
    dft:'PBE0 def2-SVP RIJCOSX def2/J TightSCF SP',
    pno:'DLPNO-CCSD(T) def2-SVP RIJCOSX def2/J def2-SVP/C NormalPNO TightSCF SP',
    tight:'DLPNO-CCSD(T1) def2-TZVP RIJCOSX def2/J def2-TZVP/C TightPNO TightSCF SP',
    opt:'B3LYP def2-SVP D4 RIJCOSX def2/J TightSCF Opt Freq',
    smart:'PBE0 def2-SVP RIJCOSX COSX26 def2/J TightSCF SmartSCF(AH) SP',
    pno26:'DLPNO-CCSD(T) def2-TZVP def2/J RIJCOSX def2-TZVP/C TightPNO/2026 TightSCF SP',
    rijk:'RIJK-MP2 def2-TZVP def2/JK def2-TZVP/C TightSCF SP',
    surff:'SURFF L-Opt',
    delta:'RHF def2-SVP SP',
    tdfreq:'PBE0 def2-SVP Opt Freq\n%tddft nroots 3 iroot 1 tda true followiroot true end',
    absorption:'PBE0 def2-SVP SP\n%tddft nroots 5 tda false end'
  };
  function xyz(m){
    return ['* xyz '+(m.charge??0)+' '+(m.multiplicity||1),...m.atoms.map(a=>[a.el,a.x,a.y,a.z].join(' ')),'*',''].join('\n');
  }
  const sample=(k,m)=>'! '+presets[k]+'\n%maxcore 1024\n\n'+(m?xyz(m):geometry);
  function openOrcaLab(text='',filename='input.inp'){
    const api=globalThis.orcaJobAPI,connected=api?.ready();
    let version=null;
    const copy=t('Save original','原文を保存'),parse=t('Check input','入力を確認');
    let original=null,base=null,spec=null,busy=false,draft='';
    show(t('ORCA · Native methods','ORCA · ネイティブ計算'),'',[
      '<p>'+t('Prepare native ORCA calculations with your own licensed installation. Check the generated input before submission.','各自のライセンスで導入した ORCA を使います。投入前に生成した入力を確認してください。')+'</p>',
      '<div class="row" style="flex-wrap:wrap">'+b('Load',t('Open .inp / JSON','入力・JSON を開く'))+b('Current',t('Current structure','現在の構造'))+b('Water',t('Water · DLPNO','水 · DLPNO'))+b('Original',copy)+'</div>',
      '<input id="olFile" type="file" accept=".inp,.in,.txt,.json" hidden style="display:none">',
      '<details id="olRaw"><summary style="cursor:pointer" id="olName" translate="no"></summary>',
      '<textarea id="olInput" class="mono" rows="8" maxlength="1048576" translate="no" spellcheck="false"></textarea>',
      bar(b('Parse',parse)+b('Draft',t('Save edited text','編集した原文を保存')))+'</details>',
      '<div class="note" role="status" id="olStatus" style="overflow-wrap:anywhere"></div>',
      '<section id="olSettings" hidden>',
      '<label>'+t('ORCA keywords · Enter to apply','ORCA キーワード · Enter で反映')+'<input class="mono" id="olRoute" maxlength="4094" translate="no" autocomplete="off" spellcheck="false"></label>',
      '<div class="small" role="status" id="olFeedback" style="overflow-wrap:anywhere"></div>',
      bar(b('ApplyRoute',t('Apply line','行を適用'))+b('UndoLine',t('Revert edit','編集を取り消す'))),
      '<details><summary style="cursor:pointer">'+t('Supported keywords','対応キーワード')+'</summary><div class="small" translate="no">'+
        ['method','basis','ref','fit','jfit','cfit','pno','core','dispersion','grid','convergence','solver','symmetry','print','optLevel'].map(k=>Object.values(OrcaLab.choices[k]).join(' · ')).join('<br>')+
        '<br>SP · Opt · Freq · OptFreq · NumFreq · L-Opt · COSX26 · NMR · Hirshfeld · CHELPG · PrintBasis · NoAutoStart · CPCM('+Object.values(OrcaLab.choices.solvent).join(' / ')+')</div></details>',
      '<details id="olApi"><summary style="cursor:pointer">'+t('API · copy or paste JSON','API · JSON のコピーと貼り付け')+'</summary>'+
        '<textarea id="olSpec" class="mono" rows="8" maxlength="1048576" translate="no" spellcheck="false" aria-label="JSON"></textarea>'+
        bar(b('CopySpec',t('Copy JSON','JSON をコピー'))+b('ApplySpec',t('Apply JSON','JSON を適用')))+'</details>',
      '<div class="small" id="olVersion" role="status"></div><fieldset id="olFields" style="min-width:0;border:none;margin:0;padding:0"></fieldset>',
      '<details><summary>ORCA 7 · AutoDeltaSCF / ROHF</summary><p>'+t('Select the AutoDeltaSCF preset, then generate a separate Compound input. H–Ar singlet. Export only, not verified on ORCA 7.','AutoDeltaSCFのプリセットから別のCompound入力を作成できます。H〜Arの一重項向け。書き出し専用でORCA 7の実機では未検証です。')+'</p>'+
        field('Roots','olDeltaRoots',3,'number','min="1" max="30"')+bar(b('Delta',t('Generate Compound','Compoundを作成'))+b('DeltaSave',t('Save Compound input','Compound入力を保存')))+
        '<textarea readonly id="olDeltaPreview" rows="6" aria-label="AutoDeltaSCF"></textarea></details>',
      '<label>'+t('Generated ORCA input · Å','生成した ORCA 入力 · Å')+'<textarea id="olPreview" class="mono" readonly rows="6" translate="no"></textarea></label>',
      bar(b('Save',t('Save .inp','入力を保存'))+b('JSON',t('Save settings · JSON','条件を保存 · JSON'))),
      connected?'<label class="row" style="display:flex;align-items:center"><input type="checkbox" id="olAccept">'+
        t('I reviewed this input and can use this ORCA installation.','入力内容を確認し、この ORCA を使用できることを確認しました。')+'</label>'+
        bar('<span class="small">'+t('Local queue · no automatic retry','ローカル実行・自動再試行なし')+'</span>'+b('Enqueue',t('Queue ORCA job','ORCA ジョブを投入'),'primary')):
        '<p>'+t('To run locally, launch the Kit from its folder and open the private URL shown in your terminal.','ローカル実行には Kit フォルダーで次を実行し、ターミナルに表示された専用 URL を開きます。')+'</p><div class="note mono">node bridge/jobs.cjs --orca</div>',
      '</section>'
    ].join(''),true);
    function gate(){
      const needs=spec&&OrcaLab.requires7(spec),blocked=needs&&!/^7\./.test(version||'');
      node('Version').textContent=[version?'ORCA '+version:'',needs?t('Requires ORCA 7.x','ORCA 7.x 必須'):'',blocked?t('Export only','書き出し専用'):'',
        spec?.method==='surff'?t('Fixed topology. No bond breaking.','結合を固定した力場です。結合切断は扱えません。'):'',
        spec?.orcaLab.cosx26?t('Derivative steps may use standard COSX.','微分計算では標準COSXが使われる場合があります。'):''].filter(Boolean).join(' · ');
      node('Delta').disabled=!!draft||!spec;
      node('DeltaSave').disabled=true;node('DeltaPreview').value='';
      node('Save').disabled=node('JSON').disabled=!spec||!!draft;
      node('Fields').disabled=!!draft;
      node('UndoLine').disabled=!draft;
      node('Route').disabled=node('ApplyRoute').disabled=!spec||draft==='Spec';
      node('Spec').disabled=node('ApplySpec').disabled=draft==='Route';
      if(node('Enqueue')){
        node('Accept').disabled=!!draft||!spec||!!blocked;
        node('Enqueue').disabled=busy||!!draft||!spec||!!blocked||!node('Accept').checked;
      }
    }
    function clear(message){
      spec=null;base=null;draft='';
      node('Fields').replaceChildren();node('Preview').value='';
      node('Settings').hidden=true;node('Raw').open=true;node('Status').textContent=message;
      if(node('Accept'))node('Accept').checked=false;gate();
    }
    function update(){
      spec=null;draft='';node('Preview').value='';node('Route').value='';node('Spec').value='';node('Feedback').textContent='';
      if(node('Accept'))node('Accept').checked=false;
      try{
        const proposed={...base,orcaLab:{}};
        if(base.orcaLab?.basisMap)proposed.orcaLab.basisMap=base.orcaLab.basisMap;
        for(const [k] of Object.entries(OrcaLab.choices)){
          const v=node(k).value;
          if(v)(['task','basis','method'].includes(k)?proposed:proposed.orcaLab)[k]=v;
        }
        for(const k of Object.keys(OrcaLab.numeric))if(node(k).value)proposed.orcaLab[k]=node(k).valueAsNumber;
        for(const k of OrcaLab.flags)if(node(k).checked)proposed.orcaLab[k]=true;
        for(const k of ['charge','multiplicity','cores','scratchMB'])proposed[k]=node(k).valueAsNumber;
        proposed.memoryMB=proposed.cores*node('maxcore').valueAsNumber;
        spec=OrcaLab.validate(proposed);node('Preview').value=OrcaLab.write(spec);
        node('Route').value=OrcaLab.route(spec);
        node('Spec').value=JSON.stringify(spec,null,2);
        node('Feedback').textContent=t('Line replaces simple keywords. Geometry, resource limits and blocks are retained.','行は簡易キーワードを置換します。構造、資源、ブロックは維持します。');
        const n=OrcaLab.ecpElectrons(spec.atoms);
        if(spec.orcaLab.basisMap)node('Feedback').textContent+=' · NewGTO '+JSON.stringify(spec.orcaLab.basisMap);
        node('Status').textContent=[spec.atoms.length+t(' atoms',' 原子'),spec.cores+' CPU',spec.memoryMB+' MB RAM',
          n?'def2-ECP · '+n+' e⁻':t('All-electron basis','全電子基底'),t('Check spin, basis and disk space.','多重度・基底・空き容量を確認してください。')].join(' · ');
      }catch(e){node('Status').textContent=e.message}
      gate();
    }
    function controls(s,implicitMemory){
      base=s;
      const labels={property:t('Property','物性'),nRoots:'TD · NRoots',iRoot:'TD · IRoot',method:t('Method','手法'),basis:t('Orbital basis','軌道基底'),task:t('Task','計算の種類'),ref:t('Reference','参照波動関数'),
        fit:t('RI / exchange','RI・交換近似'),jfit:t('Coulomb auxiliary','クーロン補助基底'),cfit:t('Correlation auxiliary','相関補助基底'),pno:'PNO',
        core:t('Frozen core','凍結内殻'),dispersion:t('Dispersion','分散補正'),grid:t('Grid','積分格子'),convergence:t('SCF convergence','SCF 収束'),
        solver:t('SCF solver','SCF 解法'),guess:t('Initial guess','初期軌道'),optLevel:t('Optimization','最適化'),solvent:t('Solvent','溶媒'),
        solvation:t('Solvent model','溶媒モデル'),print:t('Printing','出力レベル'),symmetry:t('Symmetry','対称性'),
        optSteps:t('Optimization steps','最適化上限'),mdciIter:'MDCI MaxIter',maxIter:'SCF MaxIter'};
      const pick=k=>select(labels[k],'ol'+k,['method','basis','task'].includes(k)?OrcaLab.choices[k]:{'':t('Default','既定値'),...OrcaLab.choices[k]});
      const num=(k,title,v='',limits=OrcaLab.numeric[k])=>field(title||labels[k]||k,'ol'+k,v,'number',
        'min="'+limits[0]+'" max="'+limits[1]+'" step="'+(limits[2]||'any')+'"');
      const fields=keys=>'<div class="split">'+keys.map(k=>Object.hasOwn(OrcaLab.numeric,k)?num(k,null,s.orcaLab[k]):pick(k)).join('')+'</div>';
      const group=(title,body,open=false)=>'<details '+(open?'open':'')+'><summary style="cursor:pointer;font-weight:600">'+title+'</summary>'+body+'</details>';
      const flag=k=>'<label class="row" style="display:flex;align-items:center"><input id="ol'+k+'" type="checkbox" '+(s.orcaLab[k]?'checked':'')+'>'+k+'</label>';
      node('Fields').innerHTML=[
        bar(select(t('Replace settings · keep geometry','構造を維持して条件を変更'),'olPreset',{dft:'PBE0 · RIJCOSX',pno:'DLPNO-CCSD(T)',tight:'DLPNO-CCSD(T1)',opt:'B3LYP-D4 · Opt Freq',
          smart:'7 · SmartSCF(AH) + COSX26',pno26:'7 · TightPNO/2026',rijk:'7 · RIJK-MP2',surff:'7 · SURFF L-Opt',
          absorption:'TDDFT · 5 roots',tdfreq:'7 · TDA Opt Freq · root 1',delta:'7 · AutoDeltaSCF · RHF reference'})+b('PresetApply',t('Apply','適用'))),
        fields(['method','basis','task','ref','fit','jfit','cfit','pno']),
        group(t('NMR, Raman, charges, EPR & excited states','NMR・ラマン・電荷・EPR・励起状態'),fields(['property','nRoots','iRoot'])+['tda','triplets','noFollowIRoot'].map(flag).join('')+'<p>Raman → Freq · TD-Opt → Opt · NMR-J → ¹H–¹H · EPR → g tensor</p>',!!s.orcaLab.property),
        '<div class="split">'+num('charge',t('Charge','電荷'),s.charge,[-512,512,1])+num('multiplicity',t('Multiplicity','多重度'),s.multiplicity,[1,1024,1])+'</div>',
        group(t('SCF, grid and convergence','SCF・格子・収束'),fields(['solver','convergence','guess','grid','maxIter','tolE','tolRMSP','tolMaxP'])),
        group(t('Correlation and DLPNO cutoffs','相関法・DLPNO 閾値'),fields(['core','mdciIter','tCutPairs','tCutPNO','tCutMKN','tCutDO']),s.method.startsWith('dlpno')),
        group(t('Solvent, dispersion and geometry','溶媒・分散補正・最適化'),fields(['solvation','solvent','dispersion','symmetry','optLevel','optSteps','print'])+['numFreq','noAutoStart','printBasis','cosx26','largeOpt'].map(flag).join('')),
        group(t('Resources','計算資源'),'<div class="split">'+num('cores','CPU',s.cores,[1,1024,1])+num('maxcore','%maxcore · MB / CPU',s.memoryMB/s.cores,[256,16777216,1])+
          num('scratchMB',t('Minimum free MB','最低空き容量 MB'),s.scratchMB,[0,1e9,1])+'</div>',true),
        implicitMemory?'<p>'+t('Added %maxcore 1024 MB per core. Adjust before running.','%maxcore を 1 コアあたり 1024 MB で補いました。実行前に調整できます。')+'</p>':''
      ].join('');
      for(const k of Object.keys(OrcaLab.choices))node(k).value=s[k]||s.orcaLab[k]||'';
      node('PresetApply').onclick=()=>{
        const current=spec||s;
        const p=OrcaLab.parse(sample(node('Preset').value,current),current.name+'.inp');
        if(p.safe)controls({...p.spec,cores:current.cores,memoryMB:current.memoryMB,scratchMB:current.scratchMB},false);
        else node('Status').textContent=p.issues.join(' · ');
      };
      node('Raw').open=false;node('Settings').hidden=false;update();
    }
    function readJSON(raw){
      const data=JSON.parse(raw);
      if(data?.format==='aether.orca-lab.v1'&&Object.keys(data).every(k=>['format','spec'].includes(k)))return OrcaLab.validate(data.spec);
      return OrcaLab.validate(data);
    }
    function edit(key,apply=false){
      draft=key;
      if(node('Accept'))node('Accept').checked=false;
      try{
        const next=key==='Route'?OrcaLab.fromRoute(node('Route').value,spec):readJSON(node('Spec').value);
        if(apply)controls(next,false);
        else node('Feedback').textContent=t('Ready to apply · ','反映候補 · ')+OrcaLab.route(next)+' · '+next.atoms.length+t(' atoms',' 原子');
      }catch(error){node('Feedback').textContent=t('Unresolved · ','未解決 · ')+error.message}
      gate();
    }
    for(const key of ['Route','Spec']){
      node(key).oninput=()=>edit(key);
      node('Apply'+key).onclick=()=>edit(key,true);
      node(key).onkeydown=e=>{
        if(e.key==='Enter'&&!e.isComposing&&(key==='Route'||e.ctrlKey||e.metaKey)){
          e.preventDefault();e.stopPropagation();edit(key,true);
        }
      };
    }
    node('CopySpec').onclick=()=>copyText(node('Spec').value);
    node('UndoLine').onclick=update;
    function inspect(){
      const p=OrcaLab.parse(node('Input').value,filename);
      if(p.safe)controls(p.spec,p.implicitMemory);
      else clear(t('Text export only. ','原文の書き出し専用です。')+p.issues.join(' / '));
    }
    function load(raw,fileName,blob=null){
      filename=fileName;original=blob||raw;
      node('Input').value=raw;node('Name').textContent=fileName;node('Original').disabled=false;
      node('Original').onclick=()=>download('original.'+(/\.json$/i.test(fileName)?'json':'inp'),original);
      inspect();
    }
    const current=()=>load(sample('dft',state.m),state.m.name+'.inp');
    node('Current').onclick=current;
    node('Water').onclick=()=>load(sample('pno'),'H2O.inp');
    node('Parse').onclick=inspect;
    node('Draft').onclick=()=>download('draft.inp',node('Input').value);
    node('Input').oninput=()=>clear(t('Check the edited input again.','編集した入力を再確認してください。'));
    node('Fields').oninput=event=>{if(event.target!==node('Preset'))update()};
    node('Fields').onchange=event=>{if(event.target!==node('Preset'))update()};
    node('Load').onclick=()=>node('File').click();
    node('File').onchange=async e=>{
      const file=e.target.files[0];e.target.value='';if(!file)return;
      clear(t('Reading…','読込中…'));
      try{
        if(file.size>1048576)throw Error('1 MiB');
        const raw=new TextDecoder('utf-8',{fatal:true}).decode(await file.arrayBuffer());
        if(!e.target.isConnected)return;
        if(/\.json$/i.test(file.name)){
          const clean=readJSON(raw);
          load(OrcaLab.write(clean),file.name,file);controls(clean,false);
        }else load(raw,file.name,file);
      }catch(err){if(e.target.isConnected)clear(err.message)}
    };
    node('Save').onclick=()=>{if(spec)download('job.inp',OrcaLab.write(spec))};
    node('DeltaRoots').oninput=()=>{node('DeltaSave').disabled=true;node('DeltaPreview').value=''};
    node('Delta').onclick=()=>{
      try{
        node('DeltaPreview').value=OrcaLab.autoDeltaSCF(spec,node('DeltaRoots').valueAsNumber);
        node('DeltaSave').disabled=false;
      }catch(e){node('DeltaSave').disabled=true;node('DeltaPreview').value=e.message}
    };
    node('DeltaSave').onclick=()=>download('auto-delta-scf.inp',OrcaLab.autoDeltaSCF(spec,node('DeltaRoots').valueAsNumber));
    node('JSON').onclick=()=>{if(spec)download('orca-lab.json',JSON.stringify({format:'aether.orca-lab.v1',spec}),'application/json')};
    if(connected){
      const versionNode=node('Version');
      if(globalThis.studyAPI?.ready())studyAPI.call('inspect').then(info=>{
        if(versionNode.isConnected){version=info.orcaVersion;gate()}
      }).catch(()=>{});
      node('Accept').onchange=gate;
      node('Enqueue').onclick=async e=>{
        const button=e.target;
        if(!e.isTrusted||busy||draft||!spec||node('Accept').disabled||!node('Accept').checked)return;
        const job=OrcaLab.validate(spec);busy=true;gate();
        try{
          await api.enqueue(job);
          if(button.isConnected&&panel.open){close();actions.taskPanel()}
        }catch(error){if(button.isConnected)node('Status').textContent=error.message}
        finally{busy=false;if(button.isConnected){node('Accept').checked=false;gate()}}
      };
    }
    if(text&&typeof text==='object'){
      const s=OrcaLab.validate(text);
      load(OrcaLab.write(s),s.name+'.inp');controls(s,false);
    }else if(text)load(text,filename);else current();
  }
  globalThis.openOrcaLab=openOrcaLab;
  globalThis.openOrcaRoute=(line='B3LYP def2-TZVP D3BJ TightSCF Opt Freq',baseSpec)=>{
    const m=state.m;
    openOrcaLab(OrcaLab.fromRoute(line,baseSpec||{atoms:m.atoms.map(({el,x,y,z})=>({el,x,y,z})),
      charge:m.charge??0,multiplicity:m.multiplicity||1,name:m.name}));
  };
  actions.orcaLab=()=>state.m.source?.format==='orca-input'&&sourceText()?openOrcaLab(sourceText(),state.m.source.filename):openOrcaLab();
})();
