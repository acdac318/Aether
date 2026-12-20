// Slurm export and local result collection. No script execution or credentials.
;(()=>{
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const get=k=>document.getElementById('par'+k);
  const button=(key,text,primary=false)=>'<button id="par'+key+'" class="btn '+(primary?'primary':'')+'" type="button">'+text+'</button>';
  const num=(key,label,value,min,max,step=1)=>field(label,'par'+key,value,'number','min="'+min+'" max="'+max+'" step="'+step+'"');
  const split=(body,id='')=>'<div class="split" '+(id?'id="par'+id+'"':'')+'>'+body+'</div>';
  const options=v=>Object.fromEntries(v.map(k=>[k,k]));
  const colors=['#1565a8','#ca4b38','#048061','#8e5093','#bc680a'];

  function plot(result){
    const {rows,plan:p}=result;
    const labels=result.minima.map(({basis,energy,distance},i)=>'<div class="small"><b style="color:'+colors[i]+'">'+basis+'</b> · '+energy.toFixed(10)+' Ha'+
      (distance===null?'':' · '+distance.toFixed(5)+' Å')+'</div>').join('');
    if(!p.scan)return labels;
    const peak=Math.max(...rows.map(r=>r.deltaKJmol),1e-8);
    const curve=p.bases.map((b,i)=>{
      const pts=rows.filter(r=>r.basis===b).map(r=>[60+484*r.step/(p.scan.points-1),158-130*r.deltaKJmol/peak]);
      return '<polyline fill="none" stroke-width="2" stroke="'+colors[i]+'" points="'+pts.map(x=>x.join(',')).join(' ')+'"/>'+
        pts.map(([x,y],j)=>'<circle cx="'+x+'" cy="'+y+'" r="2.5" fill="'+colors[i]+'"><title>'+b+' · '+
          rows[j*p.bases.length+i].distance.toFixed(5)+' Å · '+rows[j*p.bases.length+i].deltaKJmol.toFixed(4)+' kJ/mol</title></circle>').join('');
    }).join('');
    return '<svg viewBox="0 0 580 195" style="width:100%;max-height:250px" role="img" aria-label="Relative energy by basis">'+
      '<g font-size="12" fill="currentColor"><path d="M60 20V158H553" fill="none" stroke="currentColor"/>'+
      '<text x="60" y="14">ΔE · kJ/mol · '+t('minimum per basis','基底別の最小値を基準')+'</text>'+
      '<text x="53" y="31" text-anchor="end">'+Number(peak.toPrecision(3))+'</text><text x="53" y="161" text-anchor="end">0</text>'+
      '<text x="60" y="180">'+Number(p.scan.start.toFixed(5))+' Å</text><text x="544" y="180" text-anchor="end">'+Number(p.scan.end.toFixed(5))+' Å</text></g>'+
      curve+'</svg>'+labels;
  }

  actions.parallel=()=>{
    const m=structuredClone(state.m),api=Parallel;
    const atoms=Object.fromEntries(m.atoms.map((a,i)=>[i,(i+1)+' · '+a.el]));
    const bases=api.choices.map((b,i)=>'<label class="row"><input style="width:auto" type="checkbox" name="parBasis" value="'+b+'" '+(i<2?'checked':'')+'>'+b+'</label>').join('');
    show(t('Parallel sweeps · Slurm','並列スイープ · Slurm'),'',[
      bar(named()+button('Open',t('Collect results · JSON','結果を集計 · JSON'))),
      '<input type="file" multiple accept=".json" id="parFiles" style="display:none"><div id="parCollected" role="status"></div>',
      '<div id="parInputs">',
      split(select(t('Sweep','スイープ'),'parSweep',{distance:t('Distance × basis','距離 × 基底'),basis:t('Basis only','基底のみ')})+
        select(t('Method · density fitting','手法 · 密度フィッティング'),'parMethod',options(api.methods))),
      '<div id="parScan">'+split(select(t('Anchor atom','基準原子'),'parA',atoms)+select(t('Moving atom','移動原子'),'parB',atoms))+
      split(num('Start',t('From · Å','開始 · Å'),.6,.15,30,'any')+num('End',t('To · Å','終了 · Å'),1.4,.15,30,'any')+num('Points',t('Points','点数'),9,2,81))+
      '<p class="small">'+t('Only the second atom moves along the initial axis. No relaxation.','初期軸に沿って 2 番目の原子だけを移動します。構造緩和は行いません。')+'</p></div>',
      '<div class="row" style="flex-wrap:wrap">'+bases+'</div>',
      split(select(t('Distribution','分配方式'),'parMode',{mpi:'MPI · mpi4py',hybrid:'Slurm array × MPI',array:'Slurm array'})+
        select(t('Accelerator','演算デバイス'),'parEngine',{cpu:'CPU · PySCF',gpu:'CUDA · GPU4PySCF'})),
      split(num('Nodes',t('Nodes / job','ノード数 / ジョブ'),2,1,32)+num('Ranks',t('Ranks / node','ランク数 / ノード'),1,1,32)+
        select('Slurm MPI','parMPI',options(['pmix','pmix_v3','pmix_v4','pmi2'])),'Distribution'),
      split(num('Arrays',t('Array size','配列数'),2,2,256)+num('Concurrent',t('Concurrent jobs','同時実行数'),2,1,32),'Array'),
      split(num('CPU',t('Threads / rank','スレッド数 / ランク'),2,1,64)+num('RAM',t('GiB / rank','メモリ GiB / ランク'),4,1,128)),
      split(num('Minutes',t('Minutes / job','時間（分） / ジョブ'),30,1,1440)+field(t('Partition · optional','パーティション · 任意'),'parPartition','','text','maxlength="48" placeholder="default"')),
      '</div><div class="note" id="parStatus" aria-live="polite"></div>',
      '<p class="small">'+t('MPI distributes independent points. GPU mode requires one visible CUDA device per rank. Check site allocations, software and fees before running. Aether only exports a file.','独立した点を MPI に分配します。GPU 使用時は各ランクで 1 台だけ見える CUDA 環境が必要です。実行前に割り当て・環境・料金を確認してください。ここではファイル出力のみ行います。')+'</p>',
      '<details><summary style="cursor:pointer">'+t('Preview script','スクリプトを確認')+'</summary><textarea id="parScript" class="mono" translate="no" rows="10" readonly wrap="off" spellcheck="false"></textarea></details>',
      bar('<span>Slurm · PySCF · H–Ar</span>'+button('Save',t('Download .sh','保存 .sh'),true))
    ].join(''),true);
    const v=k=>get(k).value,n=k=>get(k).valueAsNumber;
    function seed(){
      const a=m.atoms[+v('A')],b=m.atoms[+v('B')];
      if(a&&b&&a!==b){
        const r=Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);
        get('Start').value=(r*.9).toFixed(5);
        get('End').value=(r*1.3).toFixed(5);
      }
    }
    if(m.atoms.length<2)get('Sweep').value='basis';
    else get('B').value='1';
    seed();
    function refresh(event){
      if(event?.target===get('A')||event?.target===get('B'))seed();
      const mode=v('Mode'),sweep=v('Sweep');
      get('Scan').style.display=sweep==='distance'?'':'none';
      get('Distribution').style.display=mode==='array'?'none':'';
      get('Array').style.display=mode==='mpi'?'none':'';
      const opts={mode,sweep,method:v('Method'),gpu:v('Engine')==='gpu',
        bases:Array.from(get('Inputs').querySelectorAll('input[name=parBasis]:checked'),x=>x.value),
        threads:n('CPU'),memoryGB:n('RAM'),minutes:n('Minutes'),partition:v('Partition'),
        ...(mode!=='array'?{nodes:n('Nodes'),ranksPerNode:n('Ranks'),mpi:v('MPI')}:{ }),
        ...(mode!=='mpi'?{arrays:n('Arrays'),concurrent:n('Concurrent')}:{ }),
        ...(sweep==='distance'?{pair:[+v('A'),+v('B')],start:n('Start'),end:n('End'),points:n('Points')}:{ })};
      const status=get('Status');
      get('Save').disabled=true;
      get('Script').value='';
      try{
        const p=api.plan(m,opts);
        const text=api.script(m,opts);
        const ranks=p.ranks*p.concurrent;
        status.textContent=p.tasks+t(' points · ',' 点 · ')+p.arrays+t(' jobs · peak ',' ジョブ · 同時最大 ')+
          p.nodes*p.concurrent+t(' nodes · ',' ノード · ')+ranks*p.threads+' CPU · '+ranks*p.memoryGB+' GiB'+(p.gpu?' · '+ranks+' GPU':'');
        status.classList.remove('validationError');
        get('Script').value=text;
        get('Save').disabled=false;
        return text;
      }catch(e){
        status.textContent=e.message;
        status.classList.add('validationError');
      }
    }
    get('Inputs').addEventListener('input',refresh);
    get('Save').onclick=()=>{const s=refresh();if(s)download('aether-grid.sh',s,'text/x-shellscript;charset=utf-8')};
    get('Open').onclick=()=>get('Files').click();
    get('Files').onchange=async e=>{
      const box=get('Collected'),files=Array.from(e.target.files);
      e.target.value='';
      if(!files.length)return;
      box.textContent=t('Checking results…','結果を確認中…');
      get('Open').disabled=true;
      try{
        if(files.length>256||files.some(f=>f.size>1024*1024)||files.reduce((s,f)=>s+f.size,0)>8*1024*1024)
          throw Error(t('Select up to 256 JSON files, 1 MiB each, 8 MiB total.','JSON は最大 256 件、各 1 MiB、合計 8 MiB までです。'));
        const result=api.collect(await Promise.all(files.map(f=>f.text())));
        if(!box.isConnected)return;
        const p=result.plan;
        box.innerHTML=bar('<b>#'+result.group+' · '+p.method+' · '+result.rows.length+t(' points',' 点')+' · PySCF '+result.versions.pyscf+'</b>'+button('Csv','CSV'))+plot(result);
        get('Csv').onclick=()=>download('aether-grid-'+result.group+'.csv',api.csv(result),'text/csv;charset=utf-8');
      }catch(err){box.textContent=err.message}
      finally{if(box.isConnected)get('Open').disabled=false}
    };
    refresh();
  };
})();
