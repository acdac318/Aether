'use strict';
// Persist inputs and completed scalar results. A reload never launches queued jobs.
(()=>{
  const active=new Map();
  let running=false;
  const models=()=>[{name:'現在の条件',steps:[{method:state.method,basisSet:state.m.basisSet||'sto-3g',frozenCore:!!state.m.frozenCore,custom:custom()}]},
    {name:'3 手法で比較',steps:['rhf','mp2','scs-mp2'].map(method=>({method,basisSet:state.m.basisSet||'sto-3g'}))},
    {name:'RHF で基底を比較',steps:['sto-3g','3-21g','6-31g'].map(basisSet=>({method:'rhf',basisSet}))},...(store.workflows||[])];
  store.batch??=[];
  for(const item of store.batch)if(item.phase==='running')item.phase='queued';
  const status={queued:'待機',done:'完了',failed:'失敗',running:'計算中'};
  function display(){
    const box=$('#batchItems');if(!box||!panel.open)return;
    const list=store.batch,total=list.length,done=list.filter(x=>x.phase==='done').length;
    $('#batchDiscard').disabled=running||!list.some(x=>x.phase!=='done');
    $('#batchStart').disabled=running||!list.some(x=>x.phase==='queued');
    $('#batchStop').disabled=!running;$('#batchAdd').disabled=running;
    $('#batchStatus').textContent='完了 '+done+' / '+total+'　'+(running?'この端末で実行中':'');
    box.innerHTML=list.map((item,i)=>'<div class="note">'+bar('<b>'+esc(item.m.name)+'</b><span>'+status[item.phase]+'</span>')+bar('<span>'+esc(item.label)+'</span>'+(item.phase==='done'?btn('batchOpen',num(item.energy,8)+' Ha','','link','data-id="'+i+'"'):item.phase==='failed'?tile('batchRetry','再試行',i):''))+(item.error?'<span class="danger">'+esc(item.error)+'</span>':'')+'</div>').join('');
  }
  function pump(){
    if(!running)return;
    const item=store.batch.find(x=>x.phase==='queued');
    if(!item){if(!active.size)running=false;save();display();return}
    if(active.size>=2)return;
    const w=new Worker(workerURL);active.set(w,item);item.phase='running';
    const record=structuredClone({m:item.m,method:item.method,definition:item.custom,label:item.label});
    const task=TaskDesk.electronic(w,record,performance.now());
    task.stop=()=>{if(active.has(w)){TaskDesk.finish(w);finish('中止')}};
    function finish(error,result){
      if(!active.has(w))return;
      TaskDesk.finish(w,result,error);
      w.terminate();active.delete(w);
      item.error=error||'';item.phase=error?'failed':'done';
      if(!error){
        item.energy=result.energy;
        store.history.unshift({m:item.m,method:item.method,custom:item.custom,time:Date.now(),energy:item.energy,label:item.label});
        store.history.length=Math.min(24,store.history.length);
      }
      save();display();pump();
    }
    w.onmessage=({data})=>{
      if(data.progress){
        if(!item.custom)RunInsights.point(task.trace,'scf',data.progress.iteration,data.progress.energy);
        TaskDesk.cycle(w,data.progress);
      }else finish(data.error,data.result);
    };
    w.onerror=()=>finish('計算用の Worker を開始できません。');
    w.postMessage({atoms:item.m.atoms,charge:item.m.charge,multiplicity:item.m.multiplicity||1,basisSet:item.m.basisSet,method:item.method,custom:item.custom,tuning:item.m.tuning,frozenCore:item.m.frozenCore});
    save();display();pump();
  }
  actions.batch=()=>{
    const options={now:'表示中の構造',library:'標準サンプル全件',history:'直近の計算履歴'};
    if(studio.records?.length)options.records='直近に開いた構造ファイルの全件';
    if(store.added?.length)options.added='追加した構造の全件';
    show('一括計算','', '<div class="split">'+select('対象','batchScope',options)+select('条件','batchPlan',Object.fromEntries(models().map((p,i)=>[i,p.name])))+'</div>'+
      bar('<b id="batchStatus"></b><button class="btn" id="batchAdd" data-action="batchAdd">待機列に追加</button>')+
      bar('<button class="btn" id="batchStop" data-action="batchStop">一時停止</button><button class="btn primary" id="batchStart" data-action="batchStart">開始・再開</button>')+
      '<div id="batchItems" class="list"></div>'+bar(btn('batchJSON','結果を JSON に保存')+btn('batchClear','完了分を整理','','link')+'<button id="batchDiscard" class="link" data-action="batchDiscard">Clear pending…</button>')+
      '<p>最大 64 件。2 件ずつ端末で計算します。一時停止や再読み込み後は未完了の項目だけを最初から実行します。</p>',true);
    restoreConditions('batch');display();
  };
  actions.batchAdd=()=>{
    const scope=$('#batchScope').value,steps=models()[+$('#batchPlan').value].steps;
    const values={now:[state.m],library:Molecule.library,history:store.history.map(t=>t.m),records:studio.records,added:store.added}[scope];
    if(!values?.length||values.length*steps.length+store.batch.length>64)throw Error('合計で 1〜64 件にしてください。');
    for(const data of values)for(const step of steps){
      const {method,basisSet,custom}=step;
      const m={name:data.name,atoms:data.atoms,links:data.links,charge:data.charge,multiplicity:data.multiplicity||1,tuning:data.tuning,basisSet,frozenCore:!!step.frozenCore};
      store.batch.push({m:structuredClone(m),method,custom,phase:'queued',label:custom?.name||method.toUpperCase()+' / '+basisSet.toUpperCase()+(step.frozenCore?' · FC':'')});
    }
    save();display();
  };
  actions.batchStart=()=>{running=true;pump();close();actions.taskPanel()};
  actions.batchStop=()=>{running=false;for(const [w,item] of active){TaskDesk.finish(w);w.terminate();item.phase='queued'}active.clear();save();display()};
  actions.batchDiscard=()=>{if(!running&&confirm(globalThis.interfaceLanguage==='ja'?'未完了の一括計算を待機列から削除しますか？':'Remove all pending and failed jobs from this batch?')){store.batch=store.batch.filter(x=>x.phase==='done');save();display()}};
  actions.batchClear=()=>{store.batch=store.batch.filter(x=>x.phase!=='done');save();display()};
  actions.batchRetry=el=>{const item=store.batch[+el.dataset.id];item.phase='queued';item.error='';actions.batchStart()};
  actions.batchOpen=el=>{const item=store.batch[+el.dataset.id];close();openMolecule(item.m,{method:item.custom?addMethod(item.custom):item.method,run:true,record:false})};
  actions.batchJSON=()=>download('Aether-batch.json',JSON.stringify({format:'aether.batch.v1',jobs:store.batch},null,2),'application/json');
})();
