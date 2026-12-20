// Read and write the exact Job Center project paired with the current session.
;(()=>{
'use strict';
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const button=(id,label,primary=false)=>'<button id="st'+id+'" class="btn'+(primary?' primary':'')+'" type="button">'+label+'</button>';
const sel=(id,label,items)=>select(label,'st'+id,Array.isArray(items)?Object.fromEntries(items.map(x=>[x,x])):items);
const el=id=>document.getElementById('st'+id),val=id=>el(id).value;
const call=(op,args)=>globalThis.studyAPI.call(op,args);
const specFor=m=>({name:m.name||'Structure',atoms:m.atoms.map(({el,x,y,z})=>({el,x,y,z})),charge:m.charge||0,multiplicity:m.multiplicity||1,cores:1,memoryMB:1024});
const nodeView=(n,i)=>'<div class="flowstep"><strong>'+esc(n.key)+'</strong><span>'+esc([n.spec.engine,n.spec.method,n.spec.basis,n.spec.task].join(' / '))+'</span><small>'+esc((n.after||[]).join(' + ')+'  '+(n.when||'success'))+'</small>'+(i==null?'<b>'+esc(n.status)+(n.job?' · #'+n.job:'')+(n.reason?' · '+esc(n.reason):'')+'</b>':'<button class="btn" data-drop="'+i+'">×</button>')+'</div>';
function graph(nodes,edit=false){
  return nodes.map((n,i)=>(i?'<div class="flowedge">↓</div>':'')+nodeView(n,edit?i:null)).join('');
}
actions.offlineStudy=()=>download('study.json',JSON.stringify(store.offlineStudy,null,2),'application/json');
actions.study=async()=>{
  if(!studyAPI.ready()){
    show(t('Research log','研究記録'),'',named()+(store.offlineStudy?'<div class="note">'+esc(store.offlineStudy.records.length)+' '+t('archived jobs','件の保存済みジョブ')+' · '+btn('offlineStudy',t('Export record','研究記録を保存'))+'</div>':'')+'<p>'+t('Open the private Research window to share a local calculation queue with Python, CLI or MCP.','Research の専用画面から開くと、Python・CLI・MCP とローカルの計算キューを共有できます。')+'</p>'+bar(btn('jobs',t('Connect engines','エンジン接続'))+btn('adaptive',t('Adaptive scan','自動配分'))));return;
  }
  const info=await call('inspect'),m=structuredClone(state.m),nodes=[];
  show(t('Research log','研究記録'),'',bar('<b>'+esc(info.engines.join(' · '))+'</b>'+button('Export',t('Save study','研究を保存'))+btn('jobs',t('Job center','ジョブ管理')))+
    '<div class="small" id="stBudget"></div><div class="researchSplit"><div>'+
    field(t('Search jobs & notes','ジョブ・ノート検索'),'stQuery')+'<div id="stJobs"></div>'+
    '<div id="stCompareBox" hidden>'+button('Compare',t('Compare energies','エネルギーを比較'))+'</div><div id="stResult" class="note" hidden></div>'+
    '<div id="stFlows"></div><div id="stNotes"></div></div><div>'+
    '<details class="labFold" open><summary>'+t('Workflow','ワークフロー')+' · '+esc(m.name)+'</summary><div id="stNodes"></div>'+
    '<div class="split">'+sel('Engine','Engine',info.engines)+sel('Method','Method',[])+sel('Basis','Basis',['sto-3g','6-31g','cc-pvdz','def2-svp','cc-pvtz'])+sel('Task','Task',['sp','opt','freq','optfreq','tda','tddft'])+'</div>'+
    '<div class="split">'+sel('After','After',{none:'Start'})+sel('When','If',['success','minimum','imaginary','failed','always'])+'</div>'+
    bar(button('Add',t('Add step','手順を追加'))+button('Run',t('Run locally','ローカル実行'),true))+'<div class="small" id="stPlan"></div></details>'+
    '<details class="labFold"><summary>'+t('Research note','研究ノート')+'</summary>'+sel('Kind','Type',['goal','hypothesis','note','reference','review'])+field('Title','stTitle')+
    '<textarea id="stText" rows="4" maxlength="12000"></textarea>'+bar(button('Note',t('Save note','保存')))+'</details>'+
    StudyView.html()+'<details class="labFold"><summary>'+t('AI connection','AI 接続')+'</summary><p>'+t('Set AETHER_SESSION privately in the local client environment using the startup URL. Do not paste it into chat.','起動時の専用URLをローカルの環境変数 AETHER_SESSION に設定します。チャットには貼り付けないでください。')+'</p><code>node bridge/aether.cjs mcp --project</code></details></div></div>',true);
  const jobs=el('Jobs'),selected=new Set();
  let last='',previous=null;
  const result=x=>{el('Result').hidden=false;el('Result').innerHTML='<pre class="stAudit">'+esc(typeof x==='string'?x:JSON.stringify(x,null,2))+'</pre>'};
  const bind=(id,fn)=>{el(id).onclick=async()=>{const b=el(id);b.disabled=true;try{await fn();await sync()}catch(e){if(jobs.isConnected)result(e.message)}finally{b.disabled=false}}};
  function update(shot){
    previous=shot;
    const key=shot.revision+':'+val('Query');
    el('Budget').textContent=shot.budget.maxCores+' CPU · '+shot.budget.maxMemoryMB+' MiB · '+(shot.usedSeconds/3600).toFixed(3)+' / '+shot.budget.maxHours+' h · '+t('Local only','ローカルのみ');
    const s=shot.scheduler;if(s)el('Budget').textContent+=' · '+s.active+'/'+s.maxConcurrent+' '+t('running','実行中')+' · '+s.usedCores+' CPU · '+s.usedMemoryMB+' MiB';
    if(last===key){
      for(const j of shot.jobs){
        if(j.status!=='running')continue;
        const live=jobs.querySelector('[data-insight="'+j.id+'"]');
        if(live&&globalThis.RunInsights)live.outerHTML=RunInsights.jobCard(j,true);
      }
      return;
    }
    last=key;
    const matches=x=>!val('Query')||JSON.stringify(x).toLowerCase().includes(val('Query').toLowerCase());
    const rows=shot.jobs.filter(matches).reverse();
    jobs.innerHTML=rows.slice(0,100).map(j=>'<div class="stJob"><div><b>#'+j.id+'　'+esc(j.name)+'</b>　'+esc(j.status)+'</div><span>'+esc([j.engine,j.method,j.basis,j.task].join('  /  '))+'</span>'+
      (j.error?'<span>'+esc(j.error)+'</span>':'')+
      (globalThis.RunInsights?.jobCard(j,true)||'')+
      (j.retryOf?'<small>'+t('Retry of','再試行元')+' #'+j.retryOf+'</small>':'')+
      bar((j.status==='done'?'<label class="stCheck"><input type="checkbox" data-pick="'+j.id+'" '+(selected.has(j.id)?'checked':'')+'>'+Number(j.energy).toFixed(9)+' Ha</label>'+btn('jobsOpen',t('Open','開く'),'','btn','data-id="'+j.id+'"'):'')+
        '<button class="btn" data-audit="'+j.id+'">'+t('Check','検証')+'</button>'+
        (['stopped','failed','interrupted'].includes(j.status)?'<button class="btn" data-resume="'+j.id+'">'+t('Recompute','再計算')+'</button>':''))+'</div>').join('')||
      '<p>'+t('No matching jobs. Start a workflow or connect an AI client.','一致するジョブはありません。ワークフローまたはAIクライアントから実行できます。')+'</p>';
    el('Notes').innerHTML=shot.notes.filter(matches).slice(-50).reverse().map(n=>'<div class="stJob"><b>'+esc(n.kind)+' · '+esc(n.title)+'</b><p>'+esc(n.text)+'</p></div>').join('');
    el('Flows').innerHTML=shot.workflows.slice(-20).reverse().map(w=>'<details class="labFold"><summary>'+esc(w.name)+' · '+esc(w.status)+'</summary>'+graph(w.nodes.slice(0,100))+
      (['review','paused'].includes(w.status)?'<button class="btn" data-retry="'+w.id+'">'+t('Resume incomplete steps','未完了の手順を再開')+'</button>':'')+'</details>').join('');
  }
  async function sync(){if(jobs.isConnected&&panel.open){const r=await call('snapshot');if(jobs.isConnected&&panel.open)update(r)}}
  const timer=setInterval(()=>{if(!jobs.isConnected||!panel.open)return clearInterval(timer);sync().catch(e=>{clearInterval(timer);result(e.message)})},1200);
  el('Query').oninput=()=>{if(previous)update(previous)};
  jobs.onchange=e=>{
    const id=+e.target.dataset.pick;if(!id)return;
    if(e.target.checked)selected.add(id);else selected.delete(id);el('CompareBox').hidden=selected.size<2;
  };
  jobs.onclick=async e=>{try{
    if(e.target.dataset.audit)result(await call('validate',{id:+e.target.dataset.audit}));
    if(e.target.dataset.resume)result(await call('resume',{id:+e.target.dataset.resume}));
  }catch(err){result(err.message)}};
  el('Flows').onclick=async e=>{if(e.target.dataset.retry)try{await call('retryFailed',{id:+e.target.dataset.retry});await sync()}catch(err){result(err.message)}};
  bind('Compare',async()=>{
    const d=await call('compare',{ids:[...selected]});
    const box=el('Result');box.hidden=false;
    box.innerHTML=d.pairs.map(p=>'<strong>#'+p.ids.join(' ↔ #')+'　'+esc(p.status)+'</strong><p>ΔE '+p.deltaHa.toExponential(5)+' Ha</p>'+
      (p.mismatch.length?'<p>'+t('Conditions differ','条件の相違')+' · '+esc(p.mismatch.join(', '))+'</p>':'')+
      (p.missing.length?'<p>'+t('Evidence needed','追加確認が必要')+' · '+esc(p.missing.join(', '))+'</p>':'')).join('')+
      '<details class="labFold"><summary>'+t('Full comparison','全条件と差分')+'</summary><pre class="stAudit">'+esc(JSON.stringify(d,null,2))+'</pre></details>';
  });
  bind('Note',async()=>{await call('note',{title:val('Title'),text:val('Text'),kind:val('Kind')});el('Text').value=el('Title').value=''});
  bind('Export',async()=>{
    const d=await call('export'),z=FrameExport.archive();
    z.add('study.json',JSON.stringify(d,null,2));
    z.add('study.sha256',d.sha256+'  compact study payload (without sha256)\\n');
    z.add('details.txt',d.records.map(j=>'#'+j.id+' '+j.details+' / '+j.validation.execution).join('\n'));
    z.add('inputs.json',JSON.stringify(d.records.map(j=>j.spec),null,2));
    z.add('replay.py','from aether_research import Project\nimport json\nfrom pathlib import Path\nimport sys\nspecs=json.loads(Path(__file__).with_name("inputs.json").read_text(encoding="utf8"))\nif sys.argv[1:] != ["--run"]:\n    print(len(specs),"specs. Review inputs.json, then --run to resubmit locally.")\nelse:\n    project=Project()\n    for s in specs:\n        print(project.submit(s).wait())\n');
    download('aether-research.zip',z.finish('application/zip'));
  });
  function engine(){
    el('Method').innerHTML=info.methods[val('Engine')].filter(k=>k!=='orcaLab').map(k=>opt(k,k)).join('');
    el('Method').value=m.multiplicity>1?'uhf':'rhf';
    if(val('Engine')==='psi4')el('Basis').value='cc-pvdz';
  }
  el('Engine').onchange=engine;engine();
  function refresh(){
    el('Nodes').innerHTML=graph(nodes,true);
    el('After').innerHTML=opt('none','Start')+nodes.map(n=>opt(n.key,n.key)).join('');el('After').value=nodes.at(-1)?.key||'none';
    el('When').value='success';el('Run').hidden=!nodes.length;
  }
  el('Nodes').onclick=e=>{if(e.target.dataset.drop!==undefined){nodes.splice(+e.target.dataset.drop);refresh()}};
  bind('Add',async()=>{
    const spec={...specFor(m),engine:val('Engine'),method:val('Method'),task:val('Task'),basis:val('Basis')};
    if(spec.engine==='pyscf'&&['rhf','uhf'].includes(spec.method)&&spec.task==='optfreq')spec.pyscf={stability:'both'};
    const {estimate}=await call('preflight',{spec}),after=val('After'),when=val('When');
    if(after==='none'&&when!=='success')throw Error('Select a parent for this condition.');
    nodes.push({key:'step'+(nodes.length+1),spec,when,after:after==='none'?[]:[after],useGeometry:after!=='none'&&!['failed','always'].includes(when)});
    el('Plan').textContent=estimate.medianSeconds===null?t('Timing unknown','所要時間は未測定'):'≈ '+estimate.medianSeconds.toFixed(2)+' s';
    refresh();
  });
  bind('Run',async()=>{const button=el('Run');await call('workflow',{name:m.name||'Aether',nodes});nodes.length=0;TaskDesk.queued(button)});
  refresh();await sync();await StudyView.bind();
};
})();

