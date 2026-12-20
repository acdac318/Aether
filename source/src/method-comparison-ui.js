// Compare the workspace molecule without changing its orbitals or replacing its result.
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const get=id=>document.getElementById('mc'+id);
const fmt=(x,n=4)=>Number.isFinite(x)?x.toFixed(n).replace(/^-0(\.0+)?$/,'0$1'):'—';
const txt=x=>esc(String(x??'—'));
const title=globalThis.comparisonLabel=()=>({
  ja:'古典計算と量子計算を比較',ko:'고전 및 양자 계산 비교',de:'Methoden vergleichen',fr:'Comparer les méthodes',
  es:'Comparar métodos',zh:'比较经典与量子计算','zh-TW':'比較傳統與量子計算',ar:'مقارنة طرق الحساب',hi:'गणना विधियों की तुलना'
})[globalThis.interfaceLanguage]||'Compare classical and quantum methods';
const btn=(id,label,p='')=>'<button type="button" class="btn '+p+'" id="mc'+id+'">'+txt(label)+'</button>';
const input=(id,label,value,min=1,step='1')=>'<label>'+txt(label)+'<input type="number" id="mc'+id+'" min="'+min+'" step="'+step+'" value="'+txt(value)+'" required></label>';
const table=(cols,rows)=>'<div class="mcScroll"><table><thead><tr>'+cols.map(c=>'<th>'+txt(c)+'</th>').join('')+'</tr></thead><tbody>'+
  rows.map(row=>'<tr>'+row.map((x,i)=>'<td data-label="'+txt(cols[i])+'">'+x+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';
const json=(name,r)=>download(name+'.json',JSON.stringify(r,null,2),'application/json');
const local=()=>!!globalThis.studyAPI?.ready();
function csv(rows){
  const cols=Array.from(new Set(rows.flatMap(r=>Object.keys(r).filter(k=>typeof r[k]!=='object'))));
  const field=x=>typeof x==='number'?String(x):'"'+String(x??'').replace(/^\s*[=+@-]/,"'$&").replaceAll('"','""')+'"';
  download('comparison.csv',[cols,...rows.map(r=>cols.map(c=>r[c]))].map(row=>row.map(field).join(',')).join('\r\n'),'text/csv');
}
function shell(index,body,back){
  show(title(),'','<section id="mcRoot"><nav>'+[t('Molecule','分子'),t('Comparison','計算結果'),t('Benchmarks','実測比較')].map((s,i)=>
    '<button type="button" id="mcNav'+i+'" aria-pressed="'+(i===index)+'" '+(i===1&&index!==1?'disabled':'')+'>'+s+'</button>').join('')+
    '</nav><div id="mcPane">'+body+'</div><div role="alert" id="mcError"></div></section>',true);
  get('Nav0').onclick=back;
  get('Nav2').onclick=()=>bench(benchmarkExample,back);
}
function reportError(e){get('Error').textContent=e.message}
function fromWorkspace(){
  const m=state.m;
  return {kind:'methodComparison',atoms:m.atoms.map(({el,x,y,z})=>({el,x,y,z})),charge:m.charge||0,multiplicity:m.multiplicity||1,
    basis:'sto-3g',activeElectrons:2,activeOrbitals:2,methods:['RHF','MP2','CASCI','VQE','SQD'],shots:4096,seed:27,
    cores:1,memoryMB:1024,maxSeconds:300,toleranceMilliHa:1};
}
function loadFile(fn){
  get('Load').onchange=async e=>{
    try{const file=e.target.files[0];if(!file)return;if(file.size>8*1024*1024)throw Error('Use Python for large comparisons.');
      const r=JSON.parse(await file.text());
      if(!['aether.method-comparison.v1','aether.comparison-benchmark.v1'].includes(r.format)||!r.rows?.length||!Array.isArray(r.rows))
        throw Error(t('Choose a comparison result JSON.','比較結果の JSON を選んでください。'));
      fn(r);
    }catch(err){reportError(err)}
  };
}
function configure(q,engine='browser',rate='',currency='JPY'){
  const methods=['RHF','MP2','CCSD','CASCI','VQE','SQD'];
  const formula=new Map();for(const a of q.atoms)formula.set(a.el,(formula.get(a.el)||0)+1);
  const name=[...formula].map(([el,n])=>el+(n>1?String(n).replace(/[0-9]/g,x=>'₀₁₂₃₄₅₆₇₈₉'[+x]):'')).join('').slice(0,40);
  shell(0,'<div class="mcHeading"><h3>'+txt(name)+'</h3><span>'+q.atoms.length+t(' atoms',' 原子')+' · '+t('charge ','電荷 ')+txt(q.charge)+' · '+t('multiplicity ','多重度 ')+txt(q.multiplicity)+'</span></div>'+
    '<p>'+t('Use one set of orbitals. Compare VQE and SQD against exact singlet CI in the same active space.','同じ軌道を使い、VQEとSQDのエネルギーが選んだ範囲の厳密解（CASCI）にどこまで近いかを調べます。')+'</p>'+
    '<form id="mcForm"><div class="mcGrid"><label>'+t('Engine','計算環境')+'<select id="mcEngine"><option value="browser">Aether · '+t('local','端末内')+'</option><option value="research">Research · PySCF + Aer</option></select></label>'+
    '<label>'+t('Basis','基底関数')+'<select id="mcBasis">'+['sto-3g','3-21g','6-31g','cc-pvdz','cc-pvtz','def2-svp','def2-tzvp'].map(s=>'<option value="'+s+'">'+s.toUpperCase()+'</option>').join('')+'</select></label>'+
    input('Tol',t('Tolerance','許容差')+' / mHa',q.toleranceMilliHa,0.000001,'any')+'</div>'+
    '<div class="mcMethods">'+methods.map(m=>'<label><input type="checkbox" id="mc'+m+'" '+(['RHF','CASCI'].includes(m)?'checked disabled':q.methods.includes(m)?'checked':'')+'>'+m+'</label>').join('')+'</div>'+
    '<div class="mcGrid"><label>'+t('Active space','活性空間')+'<select id="mcSelect"><option value="single">'+t('One space','指定した範囲')+'</option><option value="sweep">'+t('Expand and check','広げて比較')+'</option><option value="auto">'+t('Orbital energy window','軌道エネルギーで自動選定')+'</option></select></label>'+
    input('E',t('Active electrons','活性電子数'),q.activeElectrons||2,2,2)+input('M',t('Active orbitals','活性軌道数'),q.activeOrbitals||2,2)+
    input('Width',t('Window','幅')+' / eV',q.activeWindowEV??0,0,'any')+input('Steps',t('Expansion steps','拡張回数'),q.activeExpansionSteps||3)+
    '<label class="mcWide">'+t('Larger spaces · electrons/orbitals','追加の範囲 · 電子数/軌道数')+'<input id="mcExtra" placeholder="2/4, 4/6" value="'+txt((q.activeSweep||[]).map(x=>x.activeElectrons+'/'+x.activeOrbitals).join(', '))+'"></label></div>'+
    '<p id="mcNote"></p><details><summary>'+t('Sampling, resources and cost estimate','測定回数・計算資源・費用見積もり')+'</summary><div class="mcGrid">'+
    input('Shots',t('SQD shots','SQD 測定回数'),q.shots)+input('Seed',t('Seed','乱数シード'),q.seed,0)+input('Cores',t('Threads','スレッド'),q.cores)+
    input('Mem','MB',q.memoryMB,256)+input('Limit',t('Time limit / s','制限時間 / 秒'),q.maxSeconds)+
    '<label>'+t('Machine rate / hour','マシン時間単価')+'<input id="mcRate" type="number" min="0" step="any" placeholder="—" value="'+txt(rate)+'"></label>'+
    '<label>'+t('Currency','通貨')+'<select id="mcCurrency"><option>JPY</option><option>USD</option><option>EUR</option></select></label></div></details>'+
    '<div class="mcTools"><label class="btn">'+t('Open results','結果を開く')+'<input type="file" id="mcLoad" accept=".json" hidden></label>'+
    btn('Input',t('Save input','入力を保存'))+btn('Run',t('Run comparison','比較を実行'),'primary')+'</div></form>',()=>configure(fromWorkspace()));
  get('Basis').value=q.basis;
  get('Engine').value=engine;
  get('Select').value=q.activeWindowEV!=null?'auto':q.activeSweep?.length?'sweep':'single';
  get('Currency').value=currency;
  function refresh(){
    const research=get('Engine').value==='research';
    get('CCSD').disabled=!research;
    if(!research)get('CCSD').checked=false;
    for(const [i,opt] of Array.from(get('Basis').options).entries())opt.disabled=!research&&i>=3;
    if(get('Basis').selectedOptions[0]?.disabled)get('Basis').value='sto-3g';
    get('Select').options[2].disabled=!research;
    if(!research&&get('Select').value==='auto')get('Select').value='single';
    const mode=get('Select').value;
    for(const [id,visible] of Object.entries({E:mode!=='auto',M:mode!=='auto',Extra:mode==='sweep',Width:mode==='auto',Steps:mode==='auto',Cores:research,Mem:research,Limit:research})){
      get(id).parentNode.hidden=!visible;get(id).disabled=!visible;
    }
    get('Run').disabled=research&&!local();
    get('Note').textContent=research?(local()?t('Local CPU and Qiskit Aer. No hardware job.','ローカルCPUとQiskit Aerで実行します。実機への送信はありません。'):
      t('Save the input for the Python Study API or open Research Desktop.','入力を保存してPythonのStudyで実行するか、デスクトップ研究版で開いてください。')):
      t('Singlet, up to 6 active orbitals. Ideal pair rotations and simulated sampling. Choose Research for CCSD or automatic selection.','一重項・最大6活性軌道。電子対の回転と測定を端末でシミュレートします。CCSDと自動選定はResearchで使えます。');
  }
  get('Select').onchange=refresh;get('Engine').onchange=refresh;refresh();
  const num=k=>get(k).valueAsNumber;
  function read(){
    if(!get('Form').reportValidity())return;
    if(q.multiplicity!==1)throw Error(t('Choose a closed-shell singlet.','閉殻一重項の分子を選んでください。'));
    const spec={kind:'methodComparison',atoms:q.atoms,charge:q.charge,multiplicity:q.multiplicity,basis:get('Basis').value,
      methods:methods.filter(m=>get(m).checked),shots:num('Shots'),seed:num('Seed'),toleranceMilliHa:num('Tol')};
    if(get('Select').value==='auto')Object.assign(spec,{activeWindowEV:num('Width'),activeExpansionSteps:num('Steps')});
    else{
      spec.activeElectrons=num('E');spec.activeOrbitals=num('M');
      if(get('Select').value==='sweep')spec.activeSweep=get('Extra').value.split(/[,、]/).map(s=>{
        if(!/^\s*\d+\s*\/\s*\d+\s*$/.test(s))throw Error(t('Use pairs such as 2/4, 4/6.','2/4, 4/6 のように入力してください。'));
        const [activeElectrons,activeOrbitals]=s.split('/').map(Number);return {activeElectrons,activeOrbitals};
      });
    }
    if(get('Engine').value==='research')Object.assign(spec,{cores:num('Cores'),memoryMB:num('Mem'),maxSeconds:num('Limit')});
    return spec;
  }
  get('Form').onsubmit=e=>{e.preventDefault();get('Run').click()};
  get('Input').onclick=()=>{try{const spec=read();if(spec)json('method-comparison-input',spec)}catch(e){reportError(e)}};
  const restore=()=>configure(q,engine,rate,currency);
  loadFile(r=>r.kind==='comparisonBenchmark'?bench(r,restore):results(r,restore));
  get('Run').onclick=()=>{
    try{
      const spec=read();if(!spec)return;
      const eng=get('Engine').value,amount=get('Rate').value,cur=get('Currency').value;
      const back=()=>configure({...q,...spec,activeSweep:spec.activeSweep,activeWindowEV:spec.activeWindowEV},eng,amount,cur);
      const task={title:title(),name,level:spec.basis.toUpperCase(),configure:back,present:r=>results(r,back,amount,cur)};
      if(eng==='research'){
        const {cores,memoryMB,maxSeconds}=spec,job={kind:'crystalStudy',request:spec,cores,memoryMB,maxSeconds};
        TaskDesk.submit({...task,compute:()=>studyAPI.call('quantumStudy',{job})});
      }else TaskDesk.launch({...task,input:{methodComparison:spec},stages:['RHF · MP2','CASCI · VQE · SQD',t('Check spaces','範囲を検証')]});
    }catch(e){reportError(e)}
  };
}
function actionsFor(r){
  get('Save').onclick=()=>json('aether-'+r.kind,r);
  get('Csv').onclick=()=>csv(r.rows);
}
const tools=()=>'<div class="mcTools">'+btn('Csv','CSV')+btn('Save',t('Save results','結果を保存')+' · JSON','primary')+'</div>';
function results(r,back,rate='',currency=''){
  const full=r.reference?.fullCI, sweep=r.activeSweep,active=r.activeSpace;
  const hasRate=rate!==''&&Number.isFinite(+rate);
  const rows=r.rows.map(x=>[txt(x.method),fmt(x.energyHa,9),txt(x.referenceMethod),fmt(x.deltaMilliHa),
    ...(full?[fmt(x.deltaFullCIMilliHa)]:[]),fmt(x.standaloneSeconds),...(hasRate?[fmt(x.standaloneSeconds*rate/3600,6)]:[]),
    x.status!=='ok'?txt(x.status):x.method==='RHF'||x.method==='CASCI'?t('Reference','基準'):x.scope==='full'?t('Computed','計算済み'):
    x.withinActiveTolerance===true?t('In tolerance','許容内'):x.withinActiveTolerance===false?t('Outside','許容外'):'—']);
  const cols=[t('Method','手法'),'E / Ha',t('Reference','基準'),'Δ / mHa',...(full?['Δ FCI / mHa']:[]),t('Time / s','計算時間 / 秒'),...(hasRate?['≈ '+currency]:[]),t('Status','判定')];
  let body='<div class="mcHeading"><h3>'+txt(r.settings?.basis?.toUpperCase())+' · CAS('+
    txt(active?.activeElectrons??active?.electrons)+', '+txt(active?.activeOrbitals??active?.orbitals)+')</h3><span>'+fmt(r.seconds,3)+' s</span></div>'+
    '<p>'+t('Full orbital space','全軌道')+' · '+t('The MP2 and CCSD shifts from RHF are correlation energies.','MP2・CCSDのRHFとの差は相関エネルギーです。')+'</p>'+
    table(cols,rows.filter((_,i)=>r.rows[i].scope==='full'))+
    '<p>'+t('Same active Hamiltonian','同じ活性空間のハミルトニアン')+' · '+t('Tolerance','許容差')+' '+fmt(r.settings?.toleranceMilliHa,3)+' mHa</p>'+
    table(cols,rows.filter((_,i)=>r.rows[i].scope==='active'))+
    '<p>'+t('Times include shared preparation. The tolerance tests the solver in this space only. Hardware advantage and experimental accuracy are unverified.','計算時間には共通の準備を含みます。許容差はこの範囲の解に対する判定です。実機の優位性と実測への精度は未検証です。')+'</p>';
  if(sweep?.points?.length>1)body+='<h4>'+t('What changes with more orbitals?','軌道を増やすとどう変わる？')+'</h4>'+
    table(['CAS','E / Ha',t('Change / mHa','前の範囲との差 / mHa')],sweep.points.map(p=>[txt(p.activeElectrons)+' / '+txt(p.activeOrbitals),fmt(p.energyHa,9),fmt(p.deltaMilliHa)]))+
    '<p>'+(!sweep.nested||sweep.withinTolerance==null?t('No comparable final step.','最後の変化を判定できません。'):sweep.withinTolerance?
      t('Last change within tolerance. Check earlier steps and basis dependence.','最後の変化は許容内です。直前の変化と基底関数依存性も確認してください。'):t('Last change outside tolerance.','最後の変化は許容外です。'))+'</p>';
  if(r.selection?.mode==='energy-window')body+='<details><summary>'+t('Selection and exclusions','選定と除外理由')+'</summary><pre>'+txt(JSON.stringify(r.selection,null,2))+'</pre></details>';
  body+='<details><summary>'+t('Preparation and Hamiltonian IDs','準備時間とハミルトニアンID')+'</summary>'+
    table(['','Shared / s','Solver / s','ID'],r.rows.map(x=>[txt(x.method),fmt(x.sharedSeconds),fmt(x.seconds),txt(x.hamiltonianId?.slice(0,14))]))+'</details>'+
    (r.warnings||[]).map(x=>'<p>'+txt(globalThis.interfaceLanguage==='ja'?x.replace('splits degenerate orbitals. Include the whole group to remove orientation dependence.','は同じエネルギーの軌道を一部だけ含むため、向きに依存します。組全体を選んでください。'):x)+'</p>').join('')+tools();
  shell(1,body,back);actionsFor(r);
  get('Nav2').onclick=()=>bench(benchmarkExample,back,()=>results(r,back,rate,currency));
}
function bench(r,back,restore){
  const example=r===benchmarkExample;
  shell(2,'<div class="mcHeading"><h3>'+txt(example?'N₂ · CO · HF':t('Imported benchmark','読込結果'))+'</h3>'+
    '<select id="mcProp"></select></div><p>'+(example?t('Saved measurements against NIST constants. All-electron cc-pVDZ, one thread, three runs per molecule and method.','NISTの実測由来の定数と比較した記録です。全電子cc-pVDZ、1スレッド、分子・手法ごとに3回実行。'):t('Results from the selected file.','選択したファイルの結果です。'))+'</p>'+
    '<div id="mcChart"></div><div id="mcData"></div><p id="mcClaim"></p><div class="mcTools"><label class="btn">'+t('Load comparison','実測比較を開く')+
    '<input type="file" id="mcLoad" accept=".json" hidden></label>'+tools()+'</div>',back);
  if(restore){get('Nav1').disabled=false;get('Nav1').onclick=restore}
  const keys=Array.from(new Set(r.summary.map(x=>JSON.stringify([x.property,x.unit,x.referenceType]))));
  keys.forEach((s,i)=>{
    const [p,u,k]=JSON.parse(s);
    const label=p==='omega_e'?t('Harmonic constant','調和振動定数'):p==='re'?t('Bond length','平衡結合長'):p;
    get('Prop').add(new Option(label+' / '+u+(example?'':' · '+k),i));
  });
  const render=()=>{
    const match=x=>JSON.stringify([x.property,x.unit,x.referenceType])===keys[get('Prop').selectedIndex];
    const summary=r.summary.filter(match),rows=r.rows.filter(match);
    const max=summary.reduce((a,x)=>Math.max(a,x.mae||0),1e-12);
    get('Chart').innerHTML='<h4>'+t('Mean absolute error · smaller is closer','平均絶対誤差 · 小さいほど基準に近い')+'</h4>'+
      summary.map(x=>'<div class="mcBar"><span>'+txt(x.label)+'</span><i><b style="width:'+fmt(100*x.mae/max,2)+'%"></b></i><strong>'+fmt(x.mae,5)+' '+txt(x.unit)+'</strong></div>').join('');
    get('Data').innerHTML=table([t('Molecule','分子'),t('Method','手法'),t('Reference','基準値'),t('Result','計算値'),t('Error','差'),t('Time / s','計算時間 / 秒'),t('Cost','費用')],
      rows.map(x=>[txt(x.molecule),txt(x.methodId),fmt(x.reference,5),fmt(x.value,5),x.status==='included'?fmt(x.error,5):txt(x.status),fmt(x.wallSeconds,3),x.cost==null?'—':fmt(x.cost)+' '+txt(x.currency)]))+
      '<p>'+rows.filter(x=>x.reason).map(x=>txt(x.methodId)+' · '+txt(x.reason)).join('<br>')+'</p>';
    get('Claim').textContent=(example?t('Time covers both properties. Costs are unknown.','計算時間は両物性の合計です。費用は不明です。')+' ':'')+
      t('Quantum advantage','量子優位性')+' · '+(r.quantumAdvantage?.status==='candidate'?t('Candidate only','候補'):t('Unproven','未実証'));
  };
  get('Prop').onchange=render;render();actionsFor(r);
  loadFile(x=>x.kind==='methodComparison'?results(x,back):bench(x,back,restore));
}
actions.methodComparison=()=>configure(fromWorkspace());
