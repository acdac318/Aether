// Opt-in sharing with the paired, local Research session only.
;(()=>{
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const call=(op,fields)=>studyAPI.call(op,fields);
  const value=k=>$('#acc'+k).value;
  const drop=(k,label,options)=>select(label,'acc'+k,Object.fromEntries(options.map(v=>[v,v.toUpperCase()])));
  const input=(k,label,v,min,max)=>field(label,'acc'+k,v,'number','step="any" min="'+min+'" max="'+max+'"');
  const button=(id,label,primary=false)=>'<button class="btn'+(primary?' primary':'')+'" id="'+id+'">'+label+'</button>';
  const structure=m=>({name:m.name||'Structure',atoms:m.atoms.map(({el,x,y,z})=>({el,x,y,z})),charge:m.charge||0,multiplicity:m.multiplicity||1});
  actions.accuracy=async(_event,saved)=>{
    const {name,...geometry}=structure(state.m),paired=studyAPI.ready();
    const info=paired?await call('inspect'):null;
    const ready=!!info?.engines.includes('pyscf');
    show(t('Accuracy & timing','計算精度と所要時間'),'',named()+
      '<p>'+t('Refine the total energy at a fixed model. A numerical threshold does not bound the error relative to experiment.','同じ理論と基底で全エネルギーを精密化します。数値の収束幅は、実験値との誤差を保証しません。')+'</p>'+
      '<div class="split">'+drop('Method',t('Method','手法'),['rhf','pbe','pbe0','b3lyp'])+drop('Basis',t('Basis','基底関数'),['sto-3g','6-31g','cc-pvdz','def2-svp'])+
      input('Target',t('Numerical tolerance · Ha','数値収束幅 · Ha'),1e-6,1e-11,.01)+drop('Device',t('Device','計算デバイス'),['cpu','auto','gpu'])+'</div>'+
      '<details class="labFold"><summary>'+t('Limits & reference energy','資源上限と参照値')+'</summary><div class="split">'+
      input('Cores','CPU',Math.min(2,info?.budget.maxCores||2),1,4)+input('Ram','MiB',Math.min(1024,info?.budget.maxMemoryMB||1024),256,4096)+
      input('Time',t('Time limit · s','制限時間 · 秒'),120,1,Number.MAX_SAFE_INTEGER)+input('Trials',t('Max trials','試行回数'),8,2,32)+
      input('Ref',t('Reference · Ha','参照値 · Ha'),'',-1e9,1e9)+field(t('Reference source','参照値の出典'),'accSource')+'</div>'+
      '<label><input type="checkbox" id="accCandidates">'+t('Compare RHF, PBE, PBE0 and B3LYP against this reference','参照値に対して RHF・PBE・PBE0・B3LYP を比較')+'</label></details>'+
      '<p class="small">'+t('Closed-shell H–Ar systems only. GPU requires a configured GPU4PySCF environment.','対象はH〜Arの閉殻一重項です。GPUには設定済みのGPU4PySCF環境が必要です。')+'</p>'+
      bar(button('accSave',t('Download run kit','実行キットを保存'))+(ready?button('accRun',t('Run locally','このPCで計算'),true):btn('jobs',t('Connect PySCF','PySCFに接続'))))+
      '<div id="accReport" class="note" hidden></div>');
    const spec=()=>{
      const s={format:'aether.accuracy.v1',...geometry,method:value('Method'),basis:value('Basis'),toleranceHa:+value('Target'),cores:+value('Cores'),memoryMB:+value('Ram'),maxSeconds:+value('Time'),maxTrials:+value('Trials'),device:value('Device')};
      if(geometry.multiplicity!==1||geometry.atoms.some(a=>PySCFOptions.elements.indexOf(a.el)>18))throw Error(t('Select a closed-shell H–Ar system.','閉殻一重項で元素がH〜Arの構造を選択してください。'));
      if(value('Ref')!==''||$('#accCandidates').checked){
        if(value('Ref')===''||!value('Source').trim())throw Error(t('Enter both reference and source.','参照値と出典を両方入力してください。'));
        s.referenceHa=+value('Ref');s.referenceLabel=value('Source');
        if($('#accCandidates').checked)s.candidateMethods=['rhf','pbe','pbe0','b3lyp'];
      }
      if([...panel.querySelectorAll('input[type=number]')].some(x=>!x.checkValidity()||x.id!=='accRef'&&!x.value))throw Error('Check numeric limits');
      return s;
    };
    $('#accSave').onclick=()=>{try{
      const z=FrameExport.archive();
      z.add('job.json',JSON.stringify(spec(),null,2));
      for(const [k,v] of Object.entries(accuracyFiles))z.add(k,v);
      z.add('README.txt','Run with Python and PySCF in this directory.\npython -I -B -X utf8 accuracy.py job.json > report.json\npython -I -B -X utf8 accuracy.py --probe-gpu\n');
      download('aether-accuracy.zip',z.finish('application/zip'));
    }catch(e){notify(e.message)}};
    const report=$('#accReport');
    const render=r=>{
      if(!report.isConnected)return;
      report.hidden=false;
      report.innerHTML='<b>'+esc(r.status)+'</b>　'+(r.selected?esc(r.selected.method)+' / '+esc(r.selected.basis)+' · '+num(r.energyHa,10)+' Ha':'')+
        '<p>'+r.measurements.length+' '+t('trials','回')+' · '+num(r.elapsedSeconds,2)+' s</p>'+
        r.warnings.map(x=>'<p>'+esc(x)+'</p>').join('')+button('accJSON',t('Save report','検証記録を保存'));
      $('#accJSON').onclick=()=>download('accuracy-report.json',JSON.stringify(r,null,2),'application/json');
    };
    if(saved){saved.restore();if(saved.r)render(saved.r)}
    if(ready)$('#accRun').onclick=async e=>{
      const b=e.currentTarget;
      try{
        const job=spec(),restore=TaskDesk.options('acc'),mol=structuredClone(state.m),method=state.method;
        const reopen=r=>{
          if(JSON.stringify(state.m.atoms)!==JSON.stringify(mol.atoms))openMolecule(mol,{method,run:false,record:false});
          return actions.accuracy(null,{r,restore});
        };
        TaskDesk.submit({title:t('Accuracy trials','精度検証'),level:job.method+' / '+job.basis,
          compute:()=>call('accuracy',{job}),present:reopen,configure:()=>reopen()});
      }
      catch(err){report.hidden=false;report.textContent=err.message}finally{b.disabled=false}
    };
  };
  function capture(){
    if(studio.field==='cube')throw Error('Cube grid sharing requires a separate data file.');
    return {molecule:structure(state.m),selected:[...view.selected],camera:{m:[...view.m],zoom:view.zoom,dx:view.dx,dy:view.dy,locked:!!view.locked,...(view.locked?getPose():{})},
      style:view.style,finish:view.finish||'satin',mode:studio.field||view.mode,labels:!!view.labels,background:currentColor(),mo:state.mo,iso:state.iso,fieldIso:$('#fieldIso')?.valueAsNumber||.01};
  }
  const encode=x=>JSON.stringify(x);
  function apply(v){
    const changed=encode(v.molecule)!==encode(structure(state.m));
    if(changed)throw Error(t('Different molecule. Use Open shared structure first.','分子が異なります。先に共有構造を開いてください。'));
    if(v.mode==='charge'&&!state.result?.charges?.length||['orbital','density','esp','spin'].includes(v.mode)&&!state.result?.basis||v.mode==='orbital'&&!state.result.orbitals[v.mo])throw Error(t('Compute the required electronic data locally.','電子状態を先にローカルで計算してください。'));
    if(view.locked)unlockFrame();
    scene.freeze();const c=v.camera;
    Object.assign(view,{m:c.m.slice(),dx:c.dx,dy:c.dy,zoom:c.zoom,selected:v.selected.slice(),labels:v.labels,style:v.style,finish:v.finish});
    store.finish=v.finish;store.background='custom';store.color=v.background;
    state.iso=v.iso;state.mo=v.mo;
    if(['density','esp','spin'].includes(v.mode))showStudySurface(v.mode,v.fieldIso);
    else{setMode(v.mode);if(v.mode==='orbital'&&state.mo!==v.mo){$('#mo').value=v.mo;sampleGrid()}}
    if(c.locked)setPose(c);
    background();drawTools();refresh();scene.update();stashView();
  }
  let timer=null,busy=false,revision=0,prior='',generation=0;
  function label(){
    const el=$('#stLive');if(el)el.textContent=timer?t('Stop sync','同期停止'):t('Live sync','ライブ同期');
    const text=$('#stViewStatus');if(text)text.textContent=(timer?'● ':'')+'v'+revision;
  }
  function stop(){clearInterval(timer);timer=null;generation++;label()}
  async function tick(){
    if(busy||!timer||state.busy||document.hidden)return;
    busy=true;
    const n=generation;
    try{
      const v=capture(),dirty=encode(v)!==prior;
      const response=dirty?await call('setView',{view:v,actor:'GUI',expectedRevision:revision}):await call('getView');
      if(n!==generation)return;
      if(!dirty&&response.revision!==revision){
        if(encode(capture())!==prior)throw Error(t('Concurrent edits. Sync paused.','変更が競合したため同期を停止しました。'));
        apply(response.value);
      }
      revision=response.revision;prior=dirty?encode(v):encode(capture());label();
    }catch(e){stop();notify(e.message)}finally{busy=false}
  }
  globalThis.StudyView={
    html:()=>'<details class="labFold"><summary>'+t('Shared view','画面の共有')+'　<small id="stViewStatus"></small></summary><p>'+t('Paired clients can read the structure, selection and camera. Live sync pauses on conflicting edits.','接続済みのクライアントと構造・選択・カメラを共有します。競合時は同期を停止します。')+'</p>'+
      bar(button('stSend',t('Share current view','現在の表示を共有'))+button('stPull',t('Apply shared view','共有表示を反映'))+button('stLive',''))+
      button('stMolecule',t('Open shared structure','共有構造を開く'))+'</details>',
    bind:async()=>{
      const shared=await call('getView');
      if(!$('#stLive'))return;
      if(!timer)revision=shared.revision;
      label();
      for(const key of ['Send','Pull','Live','Molecule'])$('#st'+key).onclick=async()=>{
        try{
          if(timer){stop();if(key==='Live')return}
          const r=key==='Send'?await call('setView',{expectedRevision:revision,actor:'GUI',view:capture()}):await call('getView');
          if(key==='Molecule'&&r.value){
            openMolecule(r.value.molecule,{run:false,record:false});close();
          }else if(key==='Pull'||key==='Live'){
            if(!r.value)throw Error(t('Share the current view first.','先に現在の表示を共有してください。'));
            apply(r.value);
          }
          revision=r.revision;prior=encode(capture());
          if(key==='Live')timer=setInterval(tick,650);
          label();
        }catch(e){stop();notify(e.message)}
      };
    }
  };
  window.addEventListener('pagehide',stop);
})();
