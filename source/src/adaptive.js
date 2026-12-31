// Fixed-cohort preview and offline bundle for the same adaptive policy as bridge/adaptive.py.
;(()=>{
'use strict';
const preset={cpus:64,widths:[16,32],slots:4,memoryMiB:65536,workerMiB:16384,policy:'fixed',times:{16:[1186,936,1006,1276],32:[640,926]}};
const check=(ok,msg)=>{if(!ok)throw Error(msg)};
function preview(p,n){
  const capacity=w=>Math.min(n,p.slots,Math.floor(p.cpus/w),Math.floor(p.memoryMiB/p.workerMiB));
  const scores=p.widths.map(w=>{const rows=p.times[w]||[];return rows.length?3600*rows.length*capacity(w)/rows.reduce((a,b)=>a+b,0):null});
  const j=scores.includes(null)||scores[0]>1.02*scores.at(-1)?0:scores.length-1;
  return {remaining:n,width:p.widths[j],slots:capacity(p.widths[j]),scores,rate:scores[j]};
}
function plan(m,o={}){
  const p={format:'aether.adaptive.v1',engine:o.engine||'pyscf',method:o.method||'HF',basis:o.basis||'sto-3g',
    atoms:m.atoms.map(a=>[a.el,a.x,a.y,a.z]),charge:m.charge??0,multiplicity:m.multiplicity??1,
    coordinate:o.coordinate||[0,1],targets:o.targets||[],frozen:o.frozen||[],charges:o.charges||[],mirror:o.mirror===true,
    optimizer:o.optimizer??'steepest',reuseWorker:o.reuseWorker??true,
    gradient:o.gradient??.001,trust:o.trust??.04,maxSteps:o.maxSteps??80,minOverlap:o.minOverlap??.9,
    ...Object.fromEntries(Object.keys(preset).map(k=>[k,o[k]??structuredClone(preset[k])]))};
  const int=(x,a,b)=>Number.isSafeInteger(x)&&x>=a&&x<=b;
  check(['pyscf','orca'].includes(p.engine)&&['HF','BP86','PBE0','PBE','B3LYP'].includes(p.method)&&['sto-3g','6-31g','def2-SVP','def2-TZVP','cc-pVDZ'].includes(p.basis),'Method or basis');
  check(p.atoms.length>=2&&p.atoms.length<=5000&&p.atoms.every(([s,...r])=>/^[A-Z][a-z]?$/.test(s)&&r.every(x=>Number.isFinite(x)&&Math.abs(x)<1e5))&&int(p.charge,-99,99)&&int(p.multiplicity,1,100),'Geometry, spin or charge');
  const indices=a=>new Set(a).size===a.length&&a.every(x=>int(x,0,m.atoms.length-1));
  check([2,3].includes(p.coordinate.length)&&indices(p.coordinate)&&indices(p.frozen)&&p.coordinate.some(i=>!p.frozen.includes(i)),'Use distinct atoms and at least one mobile coordinate atom.');
  check(o.followSurface===undefined||typeof o.followSurface==='boolean','Check surface continuation setting.');
  if(o.followSurface){
    check(p.engine==='pyscf'&&p.method==='HF'&&p.multiplicity===1&&p.coordinate.length===2&&!p.mirror&&!p.charges.length,
      'Surface continuation needs singlet HF in PySCF, one distance and no external charges.');
    p.followSurface=true;
  }
  check(!p.mirror||p.coordinate.length===3&&p.multiplicity===1&&!p.charges.length,'Mirror pairs require a singlet r(A,B) − r(C,B) without external charges.');
  check(p.charges.length<=100000&&p.charges.every(a=>a.length===4&&a.every(Number.isFinite)),'Use charge, x, y, z per line.');
  check(int(p.targets.length,1,4096)&&new Set(p.targets).size===p.targets.length&&p.targets.every(x=>Number.isFinite(x)&&Math.abs(x)<=500&&(p.coordinate.length===3||x>=.1)),'Target coordinates · Å');
  check(int(p.cpus,1,65536)&&int(p.slots,1,1024)&&int(p.workerMiB,512,p.memoryMiB)&&int(p.memoryMiB,512,2**31)&&[1,2].includes(p.widths.length)&&p.widths.every((w,i)=>int(w,1,p.cpus)&&(!i||w>p.widths[0])),'Check CPU widths, slots and memory.');
  check(p.engine!=='orca'||p.widths.at(-1)<=256&&p.workerMiB*.75>=64*p.widths.at(-1),'Check ORCA rank count and memory.');
  check(['fixed','learn'].includes(p.policy)&&p.widths.every(w=>{const rows=p.times[w]||[];return (rows.length||p.policy==='learn')&&rows.length<=1024&&rows.every(x=>Number.isFinite(x)&&x>0)}),'Enter positive seconds for each CPU width.');
  check(['auto','steepest','lbfgs'].includes(p.optimizer)&&typeof p.reuseWorker==='boolean','Check optimizer and worker settings.');
  // In a v1 input an absent optimizer lets the worker choose from the actual geometry.
  if(p.optimizer==='auto')delete p.optimizer;
  check(int(p.maxSteps,1,10000)&&p.gradient>0&&p.gradient<=1&&p.minOverlap>0&&p.minOverlap<=1&&p.trust>=.00001&&p.trust<=.25,'Check relaxation settings.');
  return p;
}
function script(p){
  return '#!/bin/bash\n#SBATCH --nodes=1\n#SBATCH --ntasks=1\n#SBATCH --cpus-per-task='+p.cpus+'\n#SBATCH --mem='+p.memoryMiB+'M\nset -eu\n'+
    'srun --cpu-bind=threads python3 -B adaptive.py plan.json --run results'+(p.engine==='orca'?' --orca "${ORCA_EXE:?Set an absolute orca path}"':'')+'\n';
}
function collect(d){
  check(d.format==='aether.adaptive.v1'&&Array.isArray(d.points)&&Array.isArray(d.events)&&d.points.length<=4096,'Select state.json');
  const rows=d.points.filter(l=>l.status==='converged').sort((a,b)=>a.q-b.q).map(l=>[l.q,l.energy,0,l.gradient,l.steps,l.steps>1?l.overlap:null]);
  check(rows.every(row=>row.every((x,i)=>Number.isFinite(x)||i===5&&x==null)),'Invalid point data');
  const stats={};
  for(const e of d.events){
    check(Number.isInteger(e.width)&&e.width>0&&e.width<=65536&&Number.isFinite(e.seconds)&&e.seconds>0&&typeof e.accepted==='boolean','Invalid event');
    const a=stats[e.width]??={accepted:0,seconds:0,count:0};a.seconds+=e.seconds;a.accepted+=+e.accepted;a.count++;
  }
  return {rows,stats,total:d.points.length,equivalent:d.points.filter(x=>x.status==='equivalent').length};
}
globalThis.Adaptive=Object.freeze({preview,plan,script,collect,preset});
if(typeof document==='undefined')return;
const t=(a,b)=>globalThis.interfaceLanguage==='ja'?b:a;
actions.adaptive=()=>{
  const m=structuredClone(state.m);
  if(m.atoms.length<2)return notify('Select two or more atoms.');
  const el=k=>document.getElementById('aq'+k),v=k=>el(k).value,n=k=>el(k).valueAsNumber;
  const num=(k,label,x)=>field(label,'aq'+k,x,'number','step="any"'),sel=(k,label,a)=>select(label,'aq'+k,Array.isArray(a)?Object.fromEntries(a.map(s=>[s,s])):a);
  const pair=(...a)=>'<div class="'+(a.length===3?'lab3':'split')+'">'+a.join('')+'</div>',fold=(h,s)=>'<details class="labFold"><summary>'+h+'</summary>'+s+'</details>';
  const atoms=Object.fromEntries(m.atoms.map((a,i)=>[i,i+1+' · '+a.el]));
  show(t('Adaptive q scan','自動配分・拘束緩和'),'',bar(named()+'<button id="aqOpen" class="btn">Open state.json</button>')+
    '<input type="file" id="aqInput" accept=".json" hidden><div id="aqReport"></div><div id="aqForm">'+
    '<div id="labReview"><div class="labCol">'+
    pair(sel('Engine','Engine',{pyscf:'PySCF',orca:'ORCA + PySCF'}),sel('Method','Method',['HF','BP86','PBE','PBE0','B3LYP']),sel('Basis','Basis',['sto-3g','6-31g','def2-SVP','def2-TZVP','cc-pVDZ']))+
    sel('Type','q / Å',{pair:'r(A,B)',transfer:'r(A,B) − r(C,B)'})+pair(sel('A','A',atoms),sel('B','B',atoms),sel('C','C',atoms))+
    pair(num('Start','From / Å',0),num('End','To / Å',0),num('N',t('Points','点数'),6))+
    fold(t('Relaxation & state checks','緩和と状態の判定'),pair(num('Grad','Max |∇⊥E| · Ha/Å',.001),num('Steps','Steps',80))+
      sel('Optimizer',t('Optimizer','最適化法'),{auto:t('Auto','自動'),steepest:t('Steepest descent','最急降下法'),lbfgs:t('Projected L-BFGS','射影 L-BFGS')})+
      pair(num('Trust','Trust / Å',.04),num('Overlap','Min. overlap',.9))+field('Frozen atom numbers','aqFrozen')+'<label class="row"><input type="checkbox" id="aqMirror">'+t('Equivalent electronic states at ±q · require exact A ↔ C reflection','±q の電子状態が等価で A ↔ C の鏡映対称性がある場合のみ省略')+'</label>'+
      '<label class="row"><input type="checkbox" id="aqFollow">'+t('Continue from adjacent minima · PySCF singlet HF distance scan','隣接点から緩和を続ける · PySCF 一重項 HF の距離走査')+'</label>'+
      '<label>Point charges · e, x, y, z / Å<textarea rows="2" id="aqCharges"></textarea></label>')+
    '</div><div class="labCol">'+sel('Policy',t('Allocation','配分'),{learn:t('Learn on real steps','実計算から学習'),fixed:t('Reference · 64 CPU','参考記録 · 64 CPU')})+
    pair(num('CPU','CPUs',4),num('Slots','Slots',4))+pair(num('Small','CPU / point · A',1),num('Large','CPU / point · B',2))+
    '<div id="aqTiming">'+pair(num('First','A / s',1101),num('Last','B / s',783))+'</div>'+
    pair(num('Mem','Total / MiB',4096),num('Worker','Point / MiB',1024))+
    '<div id="aqPreview" aria-live="polite"></div></div></div></div>'+
    fold(t('Suggest the next point','次の計算点を提案'),'<label>Converged q (Å), E (Ha)<textarea id="aqKnown" rows="3"></textarea></label>'+
      pair(sel('Mode','Gaussian process',{explore:'Reduce uncertainty',min:'Find low energies',max:'Find high energies'}),num('Tol','σ target · kJ/mol',.1))+
      bar('<button id="aqSuggest" class="btn">'+t('Rank current grid','候補点を比較')+'</button><button id="aqUse" hidden class="btn">'+t('Use point','次の点に設定')+'</button>')+'<p id="aqChoice"></p>')+
    '<p>'+t('Windows, Linux or WSL · ORCA MPI needs Linux. Download only. No job is submitted.','Windows・Linux・WSL 対応。ORCA の MPI 実行は Linux が必要です。保存のみで自動投入はしません。')+'</p>'+
    bar('<span id="aqMsg"></span><button id="aqZip" class="btn primary">'+t('Download scan · ZIP','計算一式を保存 · ZIP')+'</button>'),true);
  el('B').value='1';el('C').value=m.atoms.length>2?'2':'0';
  const list=s=>s.trim()?s.trim().split(/[\s,]+/).map(Number):[];
  function seed(){
    const dist=(a,b)=>{const x=m.atoms[+v(a)],y=m.atoms[+v(b)];return Math.hypot(x.x-y.x,x.y-y.y,x.z-y.z)};
    const q=dist('A','B')-(v('Type')==='pair'?0:dist('C','B'));
    el('Start').value=(q-.10).toFixed(5);el('End').value=(q+.10).toFixed(5);
  }
  function refresh(e){
    if(['aqA','aqB','aqC','aqType'].includes(e?.target.id))seed();
    if(e?.target===el('Policy')){
      const fixed=v('Policy')==='fixed';
      for(const [id,x] of Object.entries(fixed?{CPU:64,Slots:4,Small:16,Large:32,Mem:65536,Worker:16384}:{CPU:4,Slots:4,Small:1,Large:2,Mem:4096,Worker:1024}))el(id).value=x;
    }
    el('Timing').hidden=v('Policy')!=='fixed';el('C').disabled=v('Type')==='pair';
    el('Zip').disabled=true;
    try{
      const count=n('N'),a=n('Small'),b=n('Large'),fixed=v('Policy')==='fixed';
      check(Number.isSafeInteger(count)&&count>0&&count<=4096,'1–4096 points');
      const p=plan(m,{engine:v('Engine'),method:v('Method'),basis:v('Basis'),coordinate:['A','B',...(v('Type')==='pair'?[]:['C'])].map(k=>+v(k)),
        targets:Array.from({length:count},(_,i)=>n('Start')+(n('End')-n('Start'))*i/Math.max(1,count-1)),gradient:n('Grad'),maxSteps:n('Steps'),optimizer:v('Optimizer'),trust:n('Trust'),minOverlap:n('Overlap'),
        mirror:el('Mirror').checked,followSurface:el('Follow').checked,frozen:list(v('Frozen')).map(i=>i-1),charges:v('Charges').trim()?v('Charges').trim().split(/\r?\n/).map(list):[],
        policy:v('Policy'),cpus:n('CPU'),slots:n('Slots'),widths:a===b?[a]:[a,b],memoryMiB:n('Mem'),workerMiB:n('Worker'),
        times:fixed?{[a]:[n('First')],...(a!==b?{[b]:[n('Last')]}:{})}:{}});
      el('Preview').innerHTML=fixed?'<table class="labTable"><tr><th>q</th><th>CPU × slots</th><th>Est. / h</th></tr>'+[4,3,2,1].map(k=>{const z=preview(p,k);return '<tr><td>'+k+'</td><td>'+z.width+' × '+z.slots+'</td><td>'+z.rate.toFixed(2)+'</td></tr>'}).join('')+'</table>':'<p>'+t('Two observations per width, then the latest 24. Only accepted steps count.','各配分で2件ずつ測定後、直近24件から採用数と所要時間で配分します。')+'</p>';
      el('Msg').textContent=count+' q · '+p.engine+' / '+p.method;
      el('Zip').disabled=false;return p;
    }catch(err){el('Preview').textContent='';el('Msg').textContent=err.message}
  }
  seed();refresh();el('Form').oninput=refresh;
  el('Zip').onclick=()=>{
    const p=refresh();if(!p)return;
    const z=FrameExport.archive();
    for(const [name,s] of Object.entries({...adaptiveFiles,'plan.json':JSON.stringify(p,null,2),'scan.sh':script(p)}))z.add(name,s);
    download('aether-adaptive.zip',z.finish('application/zip'));
  };
  let nextQ=null;
  function resetChoice(){nextQ=null;el('Use').hidden=true;el('Choice').textContent=''}
  el('Form').addEventListener('input',resetChoice);
  for(const k of ['Known','Mode','Tol'])el(k).oninput=resetChoice;
  el('Suggest').onclick=()=>{
    resetChoice();const p=refresh();if(!p)return;
    try{
      const observations=v('Known').trim().split(/\r?\n/).map(list);
      const g=Acquisition.propose({observations,candidates:p.targets,tolerance:n('Tol'),mode:v('Mode')});
      nextQ=g.next?.q;el('Use').hidden=g.stop;
      el('Choice').textContent=(g.stop?t('No remaining point above tolerance.','しきい値を超える候補点はありません。'):'q = '+nextQ.toFixed(6)+' Å · σ ≈ '+g.next.sigmaKJmol.toPrecision(4)+' kJ/mol')+' · '+t('Model estimate. Confirm by calculation.','モデル推定です。実計算で確認してください。');
    }catch(e){el('Choice').textContent=e.message}
  };
  el('Use').onclick=()=>{if(Number.isFinite(nextQ)){el('Start').value=el('End').value=nextQ;el('N').value=1;resetChoice();refresh()}};
  el('Open').onclick=()=>el('Input').click();
  el('Input').onchange=async()=>{
    const f=el('Input').files[0];if(!f)return;
    try{
      check(f.size<=32*1024**2,'32 MiB limit');
      const {total,rows,stats,equivalent}=collect(JSON.parse(await f.text()));
      resetChoice();el('Known').value=rows.map(r=>r[0]+', '+r[1]).join('\n');
      el('Report').innerHTML=bar('<b>'+rows.length+' / '+total+' converged · '+equivalent+' reflected</b>'+(rows.length?'<button id="aqXls" class="btn">Excel · q / ΔE</button>':''))+
        Object.entries(stats).map(([w,s])=>'<p>'+w+' CPU · '+s.accepted+' / '+s.count+' accepted · '+(w*s.seconds/3600).toFixed(4)+' CPU h</p>').join('');
      if(rows.length)el('Xls').onclick=()=>download('q-scan.xlsx',EnergyBook.profile({name:'Converged q scan',headers:['q / Å','E / Ha','ΔE / kJ mol⁻¹','Max ∇ / Ha Å⁻¹','Steps','Overlap'],rows,xCol:0,yCol:2,rawCol:1}));
    }catch(e){el('Report').textContent=e.message}
  };
};
})();

