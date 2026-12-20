// Ordinary kernel regression controls and optional guidance for the same controls.
;(()=>{
'use strict';
globalThis.kernelHeading=lang=>packageResources.kernelLocales[lang]||packageResources.kernelLocales.en;
const style=document.createElement('style');
style.textContent=`
.qLesson{display:grid;min-width:0;gap:10px;font-size:14px;line-height:1.45}
.qLesson [hidden]{display:none!important}
#kernelRegression .qToolbar label select{background:var(--field,#eee);color:inherit}
#kernelRegression .qToolbar label{flex:1 1 125px}
#kernelRegression .qPlot{background:white;border:1px solid #aaa5}
#kernelRegression .qMeta{font-size:13px;line-height:1.5;overflow-wrap:anywhere}
#kernelRegression .qActions{display:flex;gap:8px;flex-wrap:wrap;align-items:center}
#kernelRegression .qActions #kernelRun{background:var(--ink,#222);color:var(--field,#fff);padding:4px 18px;font-weight:600}
#kernelRegression .qActions #kernelCSV{border:1px solid #8886;background:var(--field,#fff)}
#kernelRegression .qActions button{cursor:pointer}
#kernelRegression .qActions button:disabled{opacity:.55;cursor:progress}
.qLesson .qToolbar,.qLesson .qStats{display:flex;align-items:center;gap:6px;flex-wrap:wrap}
.qLesson .qToolbar>*,.qLesson button{height:34px;border:0;border-radius:8px;padding:4px 10px;background:var(--bg,#fff);color:inherit;font:inherit;width:auto;min-width:0}
.qLesson .qToolbar>select{appearance:auto;background-color:var(--field,#eee);border-radius:8px;cursor:pointer}
.qLesson .qToolbar label{display:grid;grid-template-rows:auto 1fr;gap:2px;max-width:100%;height:auto;padding:0;background:transparent;font-size:12px}
.qLesson .qToolbar label select{appearance:auto;cursor:pointer;max-width:100%;height:34px;background:#eff3fa;color:#17233c;font-size:14px;padding:4px 8px;min-width:0;width:auto;border-radius:8px}
.qLesson .qToolbar label[hidden]{display:none}
.qLesson .qPlot{color:#17233c!important;background:#fff!important}
.qLesson .qFooter button{color:#17233c;background:#eef3fa}
.qLesson .qPlot{border-radius:12px;background:var(--bg,#fff);padding:10px 12px 5px}
.qLesson .qPlot svg{display:block;width:100%;height:auto;max-height:236px;margin:auto;touch-action:pan-y}
.qLesson .qPlot input{width:100%;display:block;height:20px;margin:6px 0;accent-color:var(--blue)}
.qLesson output{display:block;font-variant-numeric:tabular-nums;line-height:1.4;min-height:1.45em}
.qLesson b{font-weight:600}.qLesson .qStats{justify-content:space-between;font-size:14px;gap:4px;line-height:1.4;font-variant-numeric:tabular-nums}
.qLesson .qStats>span{display:inline-flex;align-items:center;gap:5px}
.qLesson .qStats i{width:9px;height:9px;border-radius:9px;display:inline-block}
.qLesson .qFooter{font-size:13px;overflow-wrap:anywhere;line-height:1.55}.qLesson summary{cursor:pointer}
.qLesson a{color:inherit;text-decoration:underline;text-underline-offset:2px}
.qLesson .qFooter p{margin:8px 0}
.qLesson .qFooter button,.qLesson .qFooter a{margin-inline-end:10px}
@media(max-width:590px),(max-height:740px){
 .qLesson{gap:7px}.qLesson .qStats,.qLesson .qToolbar,.qLesson output{font-size:12px}.qLesson .qPlot{padding:7px}.qLesson .qToolbar>*{padding:3px 6px}
 .qLesson .qPlot svg{max-height:180px}.qLesson .qPlot input{margin:1px 0}
}
`;
document.head.append(style);
const magenta='#d13b89',aqua='#149583',violet='#8968d5';
function marker(name,color){return `<span><i style="background:${color}"></i>${name}</span>`}
function graph(x,curves,cursor,axis,extras,small){
  const values=curves.flatMap(c=>c.dots?c.dots.map(i=>c.y[i]):c.y).filter(Number.isFinite),W=small?365:600,H=small?216:229;
  const left=small?50:58,right=W-19,top=30,bottom=H-32;
  const minimum=Math.min(...values),maximum=Math.max(...values),height=Math.max(1e-10,maximum-minimum);
  const X=j=>left+(right-left)*(x[j]-x[0])/(x.at(-1)-x[0]);
  const Y=v=>bottom-(v-minimum)/height*(bottom-top);
  const point=(i,y)=>X(i)+','+Y(y);
  let body=`<text x="4" y="16">${axis}</text>`+extras;
  for(let i=0;i<4;i++){
    const v=minimum+height*i/3;
    body+=`<path stroke="currentColor" opacity=".12" d="M${left} ${Y(v)}H${right}"/><text x="${left-7}" y="${Y(v)+4}" text-anchor="end">${+v.toPrecision(3)}</text>`;
  }
  for(const k of [0,Math.floor(x.length/2),x.length-1]){
    body+=`<text text-anchor="middle" x="${X(k)}" y="${H-10}">${+x[k].toFixed(2)}</text>`;
  }
  for(const {y,color,stop=y.length,dots,dash=false} of curves){
    if(dots){
      for(const i of dots)body+=`<circle cx="${X(i)}" cy="${Y(y[i])}" r="4" fill="${color}"/>`;
    }else if(stop>0)body+=`<polyline fill="none" stroke="${color}" stroke-width="2.6" stroke-linejoin="round" ${dash?'stroke-dasharray="6 5"':''} points="${y.slice(0,stop).map((v,i)=>point(i,v)).join(' ')}"/>`;
  }
  body+=`<path d="M${X(cursor)} ${top}V${bottom}" stroke="currentColor" stroke-opacity=".42" stroke-dasharray="3 3"/>`;
  return `<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-label="${axis}" viewBox="0 0 ${W} ${H}" fill="currentColor" font-size="${small?13:14}">${body}</svg>`;
}
function makeLesson(options){
  const {card,ja,key,panel}=options;
  const t=(a,b)=>ja?b:a;
  const el=document.createElement('section');
  el.id='kernelRegression';el.className='qLesson';
  el.innerHTML=`<div class="qToolbar"></div><div class="qPlot">
  <output dir="ltr"></output><div data-tut-chart dir="ltr"></div>
  <input type="range" dir="ltr" min="0" step="1" aria-label="${t('Distance','距離')}">
  </div><div class="qStats"></div><details class="qFooter"><summary>${t('Method, data and code','計算方法・データ・コード')}</summary><p></p><button>CSV</button>
  </details>`;
  el.querySelector('.qFooter').append(globalThis.lessonSources(key));
  card.append(el);
  const get=sel=>el.querySelector(sel),tools=get('.qToolbar'),plot=get('.qPlot'),stats=get('.qStats'),
    out=get('output'),graphBox=get('[data-tut-chart]'),slider=get('input');
  let phase=3,idx=0,result,timer=0,rows=[],selected,pending=false;
  function selector(label,items){
    const select=document.createElement('select');select.setAttribute('aria-label',label);
    for(const [k,v] of items)select.add(new Option(v,k));
    const wrap=document.createElement('label');
    wrap.textContent=label;wrap.append(select);tools.append(wrap);
    select.onchange=()=>{
      stop();phase=3;
      clearResult();
    };
    return select;
  }
  const system=selector(t('System','調べるもの'),[['LiH','LiH'],['BeH2','BeH₂']]);
  const setting=selector(t('Split','学習点の選び方'),[['inner',t('Random','ランダム')],['outer',t('Center only','中央だけ')]]);
  const trial=selector(t('Trial','試行'),Array.from({length:10},(_,i)=>[i,t('Trial ','試行 ')+(i+1)]));
  const target=selector(t('Energy','エネルギー'),[['qml',t('Electrons · QML','電子 · QML')],['total',t('Total','全体')]]);
  const strategy=selector(t('Training labels','学習用データ'),[['15',t('15 points','15点')],['8',t('8 adaptive','自動 8点')],['5',t('5 adaptive','自動 5点')]]);
  const csv=get('.qFooter button');
  {
    [system,setting,trial,target,strategy,slider,csv].forEach((item,i)=>item.id='kernel'+['System','Split','Trial','Energy','Labels','Distance','CSV'][i]);
    const meta=document.createElement('div'),actions=document.createElement('div');
    meta.className='qMeta';
    meta.textContent=t('30 geometries · saved VQE circuits · STO-3G · CAS(2,2). Compute state overlaps, fit energy curves and test on 15 held-out geometries.',
      '30 通りの原子間距離 · 保存済みの VQE 回路 · STO-3G · CAS(2,2)。状態の重なりからエネルギー曲線を予測し、学習に使わなかった 15 点で確かめます。');
    actions.className='qActions';
    actions.innerHTML='<button type="button" class="primary" id="kernelRun">'+t('Run calculation','計算を実行')+'</button><span role="status"></span>';
    actions.append(csv);
    tools.before(meta);
    plot.before(actions);
    get('#kernelRun').onclick=calculate;
    el.conclusion=conclusion;
    clearResult();
  }
  function clearResult(){
    result=selected=null;
    plot.hidden=stats.hidden=csv.hidden=get('details').hidden=true;
    graphBox.replaceChildren();stats.replaceChildren();
    rows=[];out.textContent=get('.qActions span').textContent=get('details p').textContent='';
    el.dataset.state='input';
  }
  function compute(saved){
    {
      result=saved;
      plot.hidden=stats.hidden=csv.hidden=get('details').hidden=false;
      el.dataset.state='ready';
      system.value=result.molecule;setting.value=result.split;trial.value=result.trial;
      target.value=result.target;strategy.value=result.training.length;
      slider.max=result.x.length-1;
      const r=result;
      rows=[['system','split','seed','target','r_A','set','reference_cm-1',r.adaptive?'corrected_cm-1':'VQE_kernel_cm-1',r.adaptive?'baseline_cm-1':'RBF_cm-1','error_cm-1','gamma','origin_Ha'],...r.x.map((x,i)=>[r.molecule,r.split,r.seed,r.target,x,r.training.includes(i)?'train':r.test.includes(i)?'test':'unused',r.y[i],r.quantum.means[i],r.classical.means[i],r.quantum.errors[i],r.adaptive?.25:r.quantum.width,r.origin])];
      get('details p').textContent=r.adaptive?t('Aether extension. Uses 15 saved VQE training circuits. Corrects the learned-state energy with selected reference energies. All 15 test labels stay separate.','Aetherの追加実験。15点分のVQE学習結果を使い、選んだ参照点で予測エネルギーを補正します。検証15点は選定に使いません。')+' · seed '+r.seed:t('Aether calculation based on QML. Training uses 15 of 30 geometries. Saved VQE and learned circuit angles, live fidelity and regression. Widths use training-only cross-validation. Errors are test RMSE. QML omits core and nuclear offsets. Total includes them.','QMLを参考にしたAetherの計算例。30点中15点で学習。VQEと学習済みの回路角を保存し、状態の類似度と予測を端末で計算します。幅は学習点だけで交差検証。誤差は残り15点の二乗平均平方根です。QMLは活性空間の電子エネルギー、全エネルギーは核反発なども含みます。')+' STO-3G · CAS(2,2) · UCCSD · seed '+r.seed+' · γ '+r.quantum.width+' · RBF ℓ '+r.classical.width;
    }
  }
  // Only the run button starts a task. Reopening a saved fit never recalculates it.
  async function calculate(){
    if(pending)return;
    pending=true;
    clearResult();
    el.dataset.state='running';
    const status=get('.qActions span');
    const controls=[slider,...el.querySelectorAll('select,button')].filter(b=>!b.disabled);
    controls.forEach(b=>b.disabled=true);
    el.setAttribute('aria-busy','true');
    status.textContent=t('Computing overlaps and fitting both models…','量子状態の重なりと2つのモデルを計算中…');
    const parameter=Number(trial.value)+1;
    const kernel={molecule:system.value,split:setting.value,target:target.value,budget:Number(strategy.value)};
    const controller=new AbortController();
    const title=t('VQE · Kernel prediction','VQE · 量子カーネル予測');
    const level=[setting,target,strategy,trial].map(s=>s.selectedOptions[0].textContent).join(' · ');
    let failure;
    try{
      const scan=await TaskDesk.submit({
        title,name:kernel.molecule,level,background:true,stop:()=>controller.abort(),
        stages:[t('Inputs','入力'),t('Fit','学習'),t('Validate','検証')],
        compute:report=>globalThis.tutorialScan({key,parameter,kernel,signal:controller.signal,
          progress:(done,total)=>report(t('Prediction','予測')+' · '+done+' / '+total,done,total)}),
        summary:scan=>'RMSE · '+scan.runs[scan.split].quantum.rmse.toPrecision(4)+' cm⁻¹',
        present:scan=>{
          show(title,'','',true);
          makeLesson({card:panel.querySelector('.panelBody'),ja,key,panel,scan}).explore();
        }
      });
      if(scan)selected=scan.runs[scan.split];
    }catch(error){
      if(error.name!=='AbortError')failure=error.message;
    }finally{
      pending=false;
      controls.forEach(b=>b.disabled=false);
      el.removeAttribute('aria-busy');
      if(selected){
        status.textContent='';
        compute(selected);draw(+slider.max);
      }else{
        el.dataset.state='failed';
        status.textContent=failure||t('Stopped. Press Run to try again.','中断しました。「計算を実行」で再試行できます。');
      }
      el.dispatchEvent(new Event('kerneldone'));
    }
  }
  const small=()=>el.clientWidth<480;
  function draw(i){
    if(!result)return;
    idx=Math.round(Math.max(0,Math.min(+slider.max,i)));slider.value=idx;
    const r=result;
    {
      const R=r.x[idx],scaled=y=>y.map(v=>v===null?null:v/1000);
      const curves=[{y:scaled(r.y),dots:r.training,color:magenta}];
      if(phase>=1)curves.unshift({y:scaled(r.quantum.means),color:aqua,stop:phase===1?idx+1:30});
      if(phase>=2)curves.push({y:scaled(r.y),color:'currentColor',dots:r.test});
      if(phase===3)curves.unshift({y:scaled(r.classical.means),color:violet,dash:true});
      const half=12+R*7,be=r.molecule==='BeH2',dx=small()?301:526;
      const atom=(x,c)=>`<circle cx="${x}" cy="14" r="7" fill="${c}"/>`;
      const extra=`<path d="M${be?dx-half:dx} 14H${dx+half}" stroke="currentColor" opacity=".48" stroke-width="4"/>${atom(dx,violet)+atom(dx+half,aqua)+(be?atom(dx-half,aqua):'')}`;
      graphBox.innerHTML=graph(r.x,curves,idx,t('Energy','エネルギー')+' / 10³ cm⁻¹   ·   '+t('Distance','距離')+' / Å',extra,small());
      out.textContent=R.toFixed(2)+' Å  ·  '+(phase<2?t('Similarity to 1.53 Å','1.53 Åとの類似度')+' '+r.F[idx][10].toFixed(5):
        (r.y[idx]===null?t('Unused','未使用'):r.test.includes(idx)?t('Test','検証'):t('Training','学習'))+(r.y[idx]===null?'':' · '+t('Error ','誤差 ')+Math.round(r.quantum.errors[idx]).toLocaleString()+' cm⁻¹'));
      stats.innerHTML=phase===3?'<b>RMSE / cm⁻¹</b>'+marker((r.adaptive?t('Corrected ','補正 '):'VQE ')+Math.round(r.quantum.rmse).toLocaleString(),aqua)+marker((r.adaptive?t('Raw ','元 '):'RBF ')+Math.round(r.classical.rmse).toLocaleString(),violet):
        marker(t('15 known','学習 15点'),magenta)+(phase>=1?marker(t('Prediction','予測'),aqua):'')+(phase>=2?marker(t('15 hidden','検証 15点'),'currentColor'):'');
    }
  }
  const stop=()=>{clearInterval(timer);timer=0};
  function explore(){
    stop();tools.hidden=false;tools.style.display='';
    phase=3;draw(idx);
  }
  function conclusion(){
    const r=result,name=element=>element.selectedOptions[0].textContent;
    const setup=[name(system),name(setting),name(trial)];
    let rows,scope,units;
    {
      units='cm⁻¹';setup.push(name(target));
      rows=[
        [r.adaptive?t('Corrected','補正後'):t('VQE kernel','VQEカーネル'),r.quantum.rmse,'teal'],
        [r.adaptive?t('Original','補正前'):'RBF',r.classical.rmse,'violet']
      ];
      scope=r.adaptive?
        t('Used '+r.training.length+' reference energies to correct the model trained on 15 VQE circuits.', 'VQEの15点で学んだモデルに、'+r.training.length+'点の参照値で補正を加えました。'):
        t('The comparison uses 15 training points and 15 separate test points.','学習に使った15点とは別の15点で確かめました。');
    }
    const shown=n=>Math.round(n);
    const lowest=Math.min(...rows.map(row=>shown(row[1])));
    const best=rows.filter(row=>shown(row[1])===lowest);
    const value=best.length>1?t('Tied','同点'):best[0][0];
    const message=best.length>1?
      t('More than one method has the lowest displayed error.','表示した桁では、最小の誤差が同じです。'):
        t('Smallest prediction error on the 15 test points.','検証用の15点で、予測の誤差が最も小さくなりました。');
    const bars=rows.map(([label,n,c,size])=>[label+(size?' ('+size+')':''),n,shown(n).toLocaleString()+' '+units,c]);
    setup.push('RMSE');
    return {value,message,bars,detail:setup.join(' · ')+'\n'+scope};
  }
  slider.oninput=()=>{stop();draw(+slider.value)};
  graphBox.onclick=e=>{
    if(!result||pending)return;
    const rect=get('svg').getBoundingClientRect();stop();draw(((e.clientX-rect.x)/rect.width-.115)*slider.max/.85);
  };
  csv.onclick=()=>download('VQE-PES.csv',rows.map(r=>r.join(',')).join('\n')+'\n','text/csv');
  if(options.scan){
    compute(options.scan.runs[options.scan.split]);
    draw(+slider.max);
  }
  return {conclusion,csv:()=>rows,explore};
}
globalThis.tutorialKernel=makeLesson;
// The coach observes the same panel and worker that Calculate opens directly.
globalThis.kernelCoach=function({cue,requireAction,tr,live,conclude,skipSave}){
  const el=document.getElementById('kernelRegression');
  if(!el||!live())return;
  const find=s=>el.querySelector(s);
  const here=()=>live()&&el.isConnected;
  const hint=(selector,words,n,next)=>{
    if(here())cue(find(selector),words,n,6,next,null,null,null,null,tr('Read the result','結果を見る'));
  };
  function run(){
    if(!here())return;
    requireAction(find('#kernelRun'),tr('Run the calculation. Aether uses saved electron states from a quantum calculation called VQE to predict missing energies.',
      '「計算を実行」を押します。VQE という量子計算で求めた電子の状態を使い、隠した点のエネルギーを予測します。'),2,6,ready);
  }
  function ready(){
    if(!here())return;
    if(el.dataset.state==='running')return el.addEventListener('kerneldone',ready,{once:true});
    if(el.dataset.state!=='ready')return run();
    hint('.qPlot',tr('Right means farther apart. Higher means more energy. Pink dots are examples for learning. Black dots are the answers held back for testing.',
      '右へ行くほど原子が離れ、上ほどエネルギーが高くなります。ピンクの点は学習のお手本、黒い点は答え合わせのために隠した点です。'),3,move);
  }
  function move(){
    if(!here())return;
    requireAction(find('#kernelDistance'),tr('Drag the slider to a black dot. The gap between that dot and the green curve shows how far the prediction missed.',
      'つまみを動かして黒い点を見てみましょう。点と緑の線の高さの差が、予測のずれです。'),4,6,compare,{event:'input'});
  }
  function compare(){
    const adaptive=find('#kernelLabels').value!=='15';
    hint('.qStats',adaptive?tr('Green corrects the purple prediction using the selected examples. RMSE measures the error across 15 test points. Smaller is better.',
      '紫の予測を、選んだお手本で直した結果が緑です。RMSE は検証用の15点でのずれを表し、小さいほど正確です。'):
      tr('Green uses similarities between electron states. Purple uses only distance. The lower RMSE wins on the 15 test points.',
        '緑は電子の状態の似かた、紫は原子の距離だけで予測しました。検証用の15点でのずれを示す RMSE が小さい方が正確です。'),5,save);
  }
  function save(){
    if(!here())return;
    requireAction(find('#kernelCSV'),tr('CSV saves the two predictions and reference energies for each distance.',
      'CSV で、距離ごとの2つの予測と答えを保存できます。'),6,6,()=>{
      if(here()&&el.dataset.state==='ready')conclude(el.conclusion(),save);
    },{skipSave:skipSave||tr('Skip saving','保存せずに進む')});
  }
  el.addEventListener('change',e=>{
    if(e.target.matches('select')&&here()&&!find('select.tutorialTarget')&&!find('#kernelRun.tutorialTarget'))run();
  });
  if(el.dataset.state!=='input')return ready();
  requireAction(find('#kernelSplit'),tr('Try Center only. Learn from 15 distances in the middle, then test the prediction at both ends.',
    '「中央だけ」を選びます。真ん中の15点をお手本にして、両端の点を当てられるか試します。'),1,6,run,{event:'change'});
};
})();
