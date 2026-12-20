// No remote requests, account fields or submission buttons.
;(()=>{
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const d=k=>document.getElementById('route'+k);
  const button=(k,label,primary=false)=>'<button type="button" id="route'+k+'" class="btn '+(primary?'primary':'')+'">'+label+'</button>';
  const input=(k,label,v,min=0,max=1e6,step=1)=>field(label,'route'+k,v,'number','min="'+min+'" max="'+max+'" step="'+step+'"');
  const sel=(k,label,items)=>select(label,'route'+k,items);
  const row=(...cells)=>'<div class="split">'+cells.join('')+'</div>';
  const details=(label,body,open=false)=>'<details style="margin:.5rem 0" '+(open?'open':'')+'><summary style="cursor:pointer">'+label+'</summary>'+body+'</details>';
  const value=k=>d(k).value,n=k=>d(k).valueAsNumber;
  const data=(file,x)=>download(file,JSON.stringify(x,null,2),'application/json');
  const showBox=(k,yes)=>d(k).style.display=yes?'':'none';
  function newSite(i=0){
    return {name:'site-'+(i+1),scheduler:['slurm','pbs','lsf'][i%3],nodes:1,coresPerNode:8,memoryGiB:16,diskGiB:20,
      freeCores:8,gpusPerNode:0,freeGPUs:0,cpuUsage:0,gpuUsage:0,gpuMemoryGiB:0,waitMinutes:0,queue:'',
      cpuPrice:null,gpuPrice:null,billingMinutes:1,fixedCost:0};
  }
  function display(){
    const m=structuredClone(state.m);
    let sites=[newSite()],index=0,current;
    const captions={
      nodes:t('Nodes available','利用ノード数'),coresPerNode:t('CPUs / node','CPU / ノード'),freeCores:t('Idle CPUs · all nodes','空き CPU · 全ノード'),
      memoryGiB:t('Free GiB / node','空き GiB / ノード'),diskGiB:t('Scratch · GiB','作業領域 · GiB'),
      cpuUsage:t('CPU load · %','CPU 使用率 · %'),waitMinutes:t('Wait · min','待ち時間 · 分'),
      cpuPrice:t('Price / CPU·h','CPU 時間単価'),gpuPrice:t('Price / GPU·h','GPU 時間単価'),
      gpusPerNode:t('GPUs / node','GPU / ノード'),freeGPUs:t('Idle GPUs · total','空き GPU · 合計'),
      gpuUsage:t('GPU load · %','GPU 使用率 · %'),gpuMemoryGiB:t('Free GiB / GPU','空き GiB / GPU'),
      billingMinutes:t('Billing step · min','課金単位 · 分'),fixedCost:t('Fixed cost','固定費'),
      referenceSeconds:t('RHF · 100 AO · 1 CPU · s','RHF · 100 AO · 1 CPU · 秒')};
    const keyset=Object.keys(captions);
    const siteInput=k=>input(k,captions[k],'',0,1e8,'any');
    const budgets={cores:'CPU',gpus:'GPU',nodes:t('Nodes','ノード'),memoryGiB:t('Total RAM · GiB','総メモリ · GiB'),
      diskGiB:t('Scratch · GiB','作業領域 · GiB'),minutes:t('Time · min','上限時間 · 分'),cost:t('Cost','費用上限'),shots:t('Total shots','総ショット数')};
    show(t('Compute routing','計算環境の選択'),'',[
      bar(named()+button('Read',t('Open result','結果を開く'))),
      '<input hidden style="display:none" id="routeResult" type="file" accept=".json"><div id="routeReadout"></div>',
      '<div id="routeForm">',
      row(sel('Engine',t('Engine','エンジン'),{nwchem:'NWChem · MPI',pyscf:'PySCF · CPU',gpu4pyscf:'GPU4PySCF',qpu:'H₂ · VQE'}),
        sel('Priority',t('Optimize for','優先'),{time:t('Time to finish','完了時間'),cost:t('Cost','費用')})),
      '<div id="routeClassical">',
      row(sel('Method',t('Method','手法'),{rhf:'RHF',pbe0:'PBE0',b3lyp:'B3LYP'}),sel('Basis',t('Basis','基底'),{'sto-3g':'STO-3G','6-31g':'6-31G','cc-pvdz':'cc-pVDZ'}),input('Nodes',t('Nodes / job','ノード / ジョブ'),1,1,512)),
      '<p class="small">'+t('Replace the sample capacity with your allocation. Unknown pricing blocks export. Enter 0 only after confirming there is no fee.','初期値は例です。実際の割り当てに変更してください。料金が不明な間は保存できません。無料を確認した場合のみ単価を 0 にします。')+'</p>',
      '<div class="row" style="flex-wrap:wrap">'+sel('Site',t('Site','実行先'),{})+button('New',t('Add site','実行先を追加'))+
        button('Remove',t('Remove','削除'))+button('Import',t('Load sites','実行先を開く'))+button('SaveSites',t('Save sites','実行先を保存'))+'</div>',
      '<input id="routeUpload" type="file" multiple style="display:none" accept=".json">',
      row(field(t('Site ID','実行先 ID'),'routeName'),sel('Scheduler','Scheduler',{slurm:'Slurm',pbs:'PBS Pro',lsf:'LSF'}),field(t('Queue','キュー'),'routeQueue')),
      row(...['nodes','coresPerNode','freeCores'].map(siteInput)),
      row(...['memoryGiB','diskGiB','waitMinutes'].map(siteInput)),
      row(...['cpuPrice','gpuPrice','cpuUsage'].map(siteInput)),
      details(t('GPU availability, timing & billing','GPU・課金単位・時間の校正'),
        row(...['gpusPerNode','freeGPUs'].map(siteInput))+row(...['gpuUsage','gpuMemoryGiB'].map(siteInput))+
        row(...['billingMinutes','fixedCost','referenceSeconds'].map(siteInput))),
      details(t('Diagnose a site · Linux','実行先の診断 · Linux'),'<p class="small">'+
        t('Download the helper and run on a representative allocated node. Check site capacity, queue wait and authorized rates after importing the JSON.','診断用ファイルを保存し、割り当て済み計算ノードで実行します。JSON を読み込んだ後に容量・待ち時間・単価を確認してください。')+
        '</p><pre class="mono" id="routeProbeText" style="white-space:pre-wrap;overflow-wrap:anywhere"></pre>'+button('Probe','dispatch.py')),
      '</div>',
      '<div id="routeQuantum">'+row(sel('Adapter',t('Adapter','接続方式'),{stdlib:t('Local · Python','ローカル · Python'),qiskit:'Qiskit · StatevectorSampler',
        pennylane:'PennyLane · default.qubit',cirq:'Cirq · Simulator',ibm:'IBM Quantum · Open Plan'}),input('Seed','Seed',42,0,2147483647))+
        row(input('Shots',t('Shots / circuit','ショット / 回路'),1024,2,8192),input('Steps',t('Gradient steps','勾配反復'),4,0,30))+
        '<p class="small">'+t('Neutral H₂ only. Set zero steps to measure the preoptimized angle. IBM export requires separate authorization and an exact Open Plan match. No automatic submission.','中性 H₂ 専用。反復数 0 では事前最適化した角度を測定します。IBM 実機の利用には別途利用許可と Open Plan の一致が必要です。自動投入はありません。')+'</p></div>',
      details(t('Limits per job','ジョブ単位の上限'),'<div class="split" style="flex-wrap:wrap">'+Object.entries(budgets).map(([k,label])=>
        input('Limit'+k,label,Dispatch.defaults[k],0,1e8,k==='cost'?'any':1)).join('')+'</div>',true),'</div>',
      '<div class="note" id="routeReport" aria-live="polite"></div>',
      '<div id="routeCompare" class="small"></div>',
      '<p class="small">'+t('Estimates use a model, not a quote. Use a common currency and check site policies. Generated packages contain coordinates. Nothing is uploaded.','計算時間と使用量は推定値です。全施設の単価を同じ通貨で指定し、利用条件を確認してください。座標を含む ZIP を作成します。自動送信はありません。')+'</p>',
      bar(button('Plan',t('Report · JSON','判定 · JSON'))+button('Export',t('Download package · ZIP','計算ファイル · ZIP'),true))
    ].join(''),true);
    function list(){
      d('Site').replaceChildren(...sites.map((s,i)=>new Option(s.name,String(i))));
      d('Site').value=String(index);
      d('Remove').disabled=sites.length<2;
      d('New').disabled=sites.length>=64;
    }
    function load(){
      const s=sites[index];
      list();
      d('Name').value=s.name;
      d('Scheduler').value=s.scheduler;
      d('Queue').value=s.queue||'';
      for(const k of keyset)d(k).value=s[k]??'';
      refresh();
    }
    function save(){
      const s=sites[index];
      Object.assign(s,{name:value('Name'),scheduler:value('Scheduler'),queue:value('Queue')});
      for(const k of keyset){
        if(!value(k)&&['cpuPrice','gpuPrice','referenceSeconds'].includes(k))delete s[k];
        else s[k]=n(k);
      }
      d('Site').options[index].textContent=s.name;
    }
    function refresh(e){
      if(e?.target===d('Site')||e?.target===d('Upload'))return;
      const engine=value('Engine'),quantum=engine==='qpu';
      showBox('Classical',!quantum);showBox('Quantum',quantum);
      d('Priority').disabled=quantum;
      d('Nodes').disabled=engine!=='nwchem';
      if(!quantum)save();
      const limits=Object.fromEntries(Object.keys(budgets).map(k=>[k,n('Limit'+k)]));
      const o=quantum?{engine,limits,adapter:value('Adapter'),shots:n('Shots'),steps:n('Steps'),seed:n('Seed')}:
        {engine,limits,sites,priority:value('Priority'),nodes:engine==='nwchem'?n('Nodes'):1,method:value('Method'),basis:value('Basis')};
      d('ProbeText').textContent='python3 -I -B dispatch.py probe --scheduler '+value('Scheduler')+' --name my-site > site.json';
      current=null;d('Export').disabled=true;d('Plan').disabled=true;d('Compare').textContent='';
      try{
        const p=Dispatch.plan(m,o);
        current={p,o};d('Plan').disabled=false;
        const report=d('Report');
        report.classList.toggle('validationError',!p.accepted);
        report.textContent=p.accepted?(quantum?p.estimates.distance.toFixed(4)+' Å · '+p.estimates.totalShots+t(' shots · ',' ショット · ')+p.estimates.adapter:
          p.selected.site.name+' · '+p.ao+' AO · '+p.selected.cores+' CPU · '+p.selected.gpus+' GPU · '+p.selected.memoryGiB+' GiB RAM · '+p.selected.diskGiB+' GiB '+t('scratch','作業領域')):
          p.reasons.join(' · ');
        for(const r of p.sites){
          const line=document.createElement('p');
          line.textContent=(r.accepted?'✓ ':'× ')+r.site.name+' · '+r.site.scheduler+' · '+r.cores+' CPU · '+
            r.site.waitMinutes+t(' min queue + ',' 分待ち + ')+Math.ceil(r.seconds)+t(' s compute · ',' 秒計算 · ')+
            r.minutes+t(' min reserved · cost ',' 分予約 · 費用 ')+(r.reservedCost===null?'?':Number(r.reservedCost.toPrecision(5)))+
            ' · '+[...r.reasons,...r.warnings].join(' · ');
          d('Compare').append(line);
        }
        d('Export').disabled=!p.accepted;
      }catch(err){d('Report').textContent=err.message;d('Report').classList.add('validationError')}
    }
    d('Site').onchange=()=>{index=+value('Site');load()};
    d('Form').addEventListener('input',refresh);
    d('New').onclick=()=>{let i=sites.length;while(sites.some(s=>s.name==='site-'+(i+1)))i++;index=sites.push(newSite(i))-1;load()};
    d('Remove').onclick=()=>{if(sites.length>1){sites.splice(index,1);index=0;load()}};
    d('Plan').onclick=()=>{if(current)data('dispatch-plan.json',current.p)};
    d('SaveSites').onclick=()=>{try{data('sites.json',sites.map(Dispatch.site))}catch(e){notify(e.message)}};
    d('Probe').onclick=()=>{if(typeof dispatchFiles!=='undefined')download('dispatch.py',dispatchFiles['dispatch.py'],'text/x-python')};
    d('Read').onclick=()=>d('Result').click();
    d('Result').onchange=async e=>{
      const f=e.target.files[0],box=d('Readout');e.target.value='';
      if(!f)return;
      try{
        if(f.size>8*1024*1024)throw Error('Maximum 8 MiB');
        const r=Dispatch.result(await f.text());
        box.textContent=r.energy.toFixed(10)+' Ha · '+(r.adapter?
          r.adapter+' · σ = '+r.standardError.toPrecision(4)+' Ha · '+r.shots+' shots · Δ = '+(r.energy-r.exactEnergy).toPrecision(4)+' Ha':
          r.site+' · '+r.engine+' · '+r.method+' / '+r.basis+' · '+r.ranks+' ranks · '+r.seconds+' s · '+r.peakGiBPerRank.toFixed(3)+' GiB / rank');
      }catch(err){box.textContent=err.message}
    };
    d('Import').onclick=()=>d('Upload').click();
    d('Upload').onchange=async e=>{
      const files=Array.from(e.target.files);e.target.value='';
      if(!files.length)return;
      try{
        if(files.length>64||files.some(f=>f.size>131072))throw Error('Maximum 64 JSON files · 128 KiB each');
        const all=(await Promise.all(files.map(async f=>JSON.parse(await f.text())))).flat().map(Dispatch.site);
        if(!all.length||all.length>64||new Set(all.map(s=>s.name)).size!==all.length)throw Error('1–64 unique site names');
        if(!e.target.isConnected)return;
        sites=all;index=0;load();
      }catch(err){notify(err.message)}
    };
    d('Export').onclick=async()=>{
      refresh();if(!current?.p.accepted)return;
      try{
        const {o,p}=current,files=Dispatch.bundle(m,o);
        const blob=await StudyArchive.pack(files);
        download('aether-'+(p.selected?.site.name||p.estimates.adapter)+'.zip',blob,'application/zip');
      }catch(err){notify(err.message)}
    };
    load();
  }
  actions.dispatch=display;
})();
