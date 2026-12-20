// The same immutable input can be replayed by the research adapter.
;(()=>{
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const get=k=>document.getElementById('qo'+k);
const btn=(k,v,main='')=>'<button type="button" class="btn '+main+'" id="qo'+k+'">'+esc(v)+'</button>';
const tabs=()=>['Sample','Light','Reaction','Observation','Instrument','Quantum','Validation','Research'].map((a,i)=>t(a,['試料','光','反応','観測','装置','量子計算','検証','研究記録'][i]));
const file=(name,data)=>download(name+'.json',JSON.stringify(data,null,2),'application/json');
const digest=async value=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(JSON.stringify(value)))),x=>x.toString(16).padStart(2,'0')).join('');
const fmt=x=>x==null?'—':Number(x.toPrecision(6)).toString();
const f=(id,title,value,type='number')=>'<label>'+esc(title)+'<input type="'+type+'" '+(type==='number'?'step="any" ':'')+'id="qo'+id+'" value="'+esc(String(value))+'"></label>';
const jsonBox=(id,label,x)=>'<label class="qoWide">'+esc(label)+'<textarea id="qo'+id+'" spellcheck="false" dir="ltr">'+esc(JSON.stringify(x,null,2))+'</textarea></label>';
const opt=(id,label,x,items)=>'<label>'+esc(label)+'<select id="qo'+id+'">'+items.map(([a,b])=>'<option value="'+esc(a)+'" '+(a===x?'selected':'')+'>'+esc(b)+'</option>').join('')+'</select></label>';
const band=(note,action='')=>'<div class="qoBand"><span>'+esc(note)+'</span>'+action+'</div>';
// Unique neutral formulas obtained by cutting a single graph bridge.
// A graph cut makes no assertion about thresholds, spin or branching.
function cleavages(atoms){
  const graph=atoms.map(()=>[]),seen=new Set(),out=[];
  for(const [a,b]of Molecule.bonds(atoms)){graph[a].push(b);graph[b].push(a)}
  if(!atoms.length)return out;
  const counts={},sub=atoms.map(a=>({[a.el]:1}));
  for(const atom of atoms)counts[atom.el]=(counts[atom.el]||0)+1;
  const labels=Object.keys(counts).sort();
  const formula=(parts,complement)=>labels.map(k=>{
    const v=complement?counts[k]-(parts[k]||0):parts[k]||0;
    return v?k+(v===1?'':v):'';
  }).join('').replace(/^HO$/,'OH');
  const tin=[1],low=[1],parent=[-1],queue=[0],at=atoms.map(()=>0);
  let index=1;
  while(queue.length){
    const i=queue.at(-1),p=parent[i];
    if(at[i]<graph[i].length){
      const j=graph[i][at[i]++];
      if(j===p)continue;
      if(tin[j])low[i]=Math.min(low[i],tin[j]);
      else{parent[j]=i;low[j]=tin[j]=++index;queue.push(j)}
    }else{
      queue.pop();if(p<0)continue;
      if(low[i]>tin[p]){
        const v=[formula(sub[i],false),formula(sub[i],true)].sort();
        if(!seen.has(v.join('+'))){seen.add(v.join('+'));out.push(v)}
      }
      low[p]=Math.min(low[p],low[i]);
      for(const [k,v]of Object.entries(sub[i]))sub[p][k]=(sub[p][k]||0)+v;
    }
  }
  return index===atoms.length?out:[];
}
function makeSpec(m){
  const job=structuredClone(observationExample);
  const atoms=m.atoms.map(({x,y,z,el})=>({x,y,z,el}));
  const tally={};
  for(const a of atoms)tally[a.el]=(tally[a.el]||0)+1;
  const formula=Object.keys(tally).sort().map(el=>el+(tally[el]===1?'':tally[el])).join('');
  job.sample={...job.sample,formula,atoms,charge:m.charge||0,multiplicity:m.multiplicity||1};
  delete job.model.crossSectionCm2;
  if(formula!=='H2O2'||m.charge){
    const fragments=cleavages(atoms)[0]||[];
    const parent=job.sample.charge?{formula,charge:job.sample.charge}:formula;
    const relax={name:'Parent',thresholdEV:0,rates:[.005,.005],relaxation:true,products:[parent]};
    if(fragments.length&&!m.charge){
      job.observe=fragments[0];
      job.model.channels=[{name:fragments.join(' + '),products:fragments,thresholdEV:2.5,rates:[.02,.01]},relax];
    }else{job.observe=formula;job.model.channels=[relax]}
  }
  return job;
}
function plot(rows,key,xLabel,yLabel){
  const series=[AetherPlot.pairs(rows.map(r=>[r[key],r.yield]),{type:'line',label:yLabel})];
  if(key==='timeFs'&&rows.some(r=>Math.abs(r.response-r.yield)>1e-12))series.push(AetherPlot.pairs(rows.map(r=>[r[key],r.response]),{type:'line',label:'Instrument response'}));
  return AetherPlot.svg({xLabel,yLabel,series});
}
function researchUI(parent,request,result,original){
  const local=!!globalThis.studyAPI?.ready();
  const head='Quantum Observation · Research';
  const base={kind:'quantumObservation'};
  function example(engine){
    if(engine==='count-products')return {...base,engine,shots:4096,seed:27,request:parent};
    if(engine==='reduced')return {...parent,reference:true};
    if(engine==='open')return {...base,engine,refineTime:true,model:{
      hamiltonian:[[0,0],[0,.9]],initial:{state:0},duration:20,dt:.04,stride:50,
      dipoles:{x:[[0,6],[6,0]]},jumps:[{name:'return',from:1,to:0,rate:.035}]},
      light:{pulses:[{amplitude:.3,energy:.9,center:4,fwhm:2}]}};
    if(engine==='qft')return {...base,engine,model:{axes:[{min:-3,max:3,points:32,mass:1}],states:1,
      potential:Array.from({length:32},(_,j)=>{const x=-3+j*6/32;return .75*x*x+.06*x**3+.035*x**4}),
      initial:{center:[-.35],sigma:[.29],momentum:[-2.7]},dt:.2,duration:1}};
    if(engine==='wave')return {...base,engine,model:{axes:[{min:-5,max:5,points:128,mass:1}],states:2,
      potential:[[0,.06],[.06,.1]],initial:{state:0,center:[0],sigma:[.3]},duration:40,dt:.05,stride:10,
      products:[{name:'left',axis:0,side:'left',start:-2.5,strength:1},{name:'right',axis:0,side:'right',start:2.5,strength:1}]}};
    if(engine==='pes'){
      const at=parent.sample.atoms;
      if(!at||at.length<2)throw Error(t('Select a structure with at least two atoms.','先に原子が2個以上ある構造を選びます。'));
      const [x,y]=at,d=Math.hypot(x.x-y.x,x.y-y.y,x.z-y.z);
      return {...base,engine,request:{method:'CASCI',basis:'sto-3g',atoms:at,charge:parent.sample.charge||0,roots:2,maxTrackingPoints:4,activeOrbitals:2,activeElectrons:2,
        axes:[{kind:'distance',atoms:[1,2],values:[d*.98,d,d*1.02]}]}};
    }
    if(engine==='local-quantum'){
      const h=parent.model.states.map((a,j)=>parent.model.states.map((b,k)=>k===j?a.energyEV:0));
      for(const [a,b,v]of parent.model.couplings||[]){h[a][b]+=v;h[b][a]+=v}
      return {...base,engine,request:{mode:'local',experiment:'evolution',hamiltonianEV:h,timesFs:[0,.5,1,1.5,2],shots:4096,seed:27}};
    }
  }
  request??=example('reduced');
  show(head,'','<div id="qoAdvanced">'+band(local?
    t('Runs on this computer. Aer simulates circuits. No hardware job is submitted.','このPCで計算します。Aerは量子回路をシミュレートします。実機への送信はありません。'):
    t('Download an input for the Python Study API or open a connected Research workspace to run here.','PythonのStudy用の入力を保存できます。ここで実行するにはResearchに接続してください。'))+
    opt('Engine',t('Prepare input','入力を作る'),request.engine||'reduced',[
     ['reduced',t('Check reaction model with an independent solver','反応モデルを別解法で検算')],
     ['count-products',t('Aer · sample calculated probabilities','Aer · 計算済み確率から生成物を測定')],
     ['local-quantum',t('Aer · closed Hamiltonian from state 0','Aer · 状態0から閉じた系を時間発展')],
     ['pes',t('Active geometry · CASCI scan','現在の構造でCASCI走査')],
     ['qft',t('Quantum Fourier transform · teaching wavepacket','量子フーリエ変換・波束の練習用')],
     ['wave',t('Nuclear wavepacket · teaching model','核波束・練習用')],
     ['open',t('Pulsed field · teaching model','パルス光・練習用')]])+
     '<div id="qoAdvancedNote" role="status"></div>'+jsonBox('Spec',t('Research input · JSON','研究用入力 · JSON'),request)+
     '<div class="qoActions">'+btn('Back',t('Back','戻る'))+btn('Download',t('Save input','入力を保存'))+(local?btn('Submit',t('Run locally','ローカル実行'),'primary'):'')+'</div><div id="qoOutcome"></div></div>',true);
  const note=text=>get('AdvancedNote').textContent=text;
  function refresh(){
    const engine=get('Engine').value;
    note(({pes:t('Check atom indices, singlet sector and active orbitals. This scan does not infer nonadiabatic couplings.','初期設定は原子1と2の距離走査です。番号、一重項と活性空間を確認してください。非断熱結合は別途必要です。'),
      qft:t('A single coordinate on 32 sites. Compare the simulated circuit with CPU Fourier propagation.','1座標を32点に区切ります。量子回路のシミュレーションとCPUによる時間発展を比較します。'),
      wave:t('This example uses independent model coordinates. Replace the potential and check grid convergence.','分子構造とは独立の例です。ポテンシャルを入れ替え、格子収束を調べます。'),
      open:t('This pulse acts on a separate two-state example.','独立した2状態の例にパルスを当てます。'),
      'count-products':t('CPU predicts branching. Aer counts products according to those probabilities.','反応確率をCPUで計算し、Aerでその確率に従って生成物を数えます。'),
      'local-quantum':t('No losses, no detector and no thermal mixture. This measures electronic evolution only.','散逸や装置を含まない電子状態だけの時間発展です。')
    })[engine]||t('Compare the time integration with a matrix exponential.','時間積分を行列指数関数による計算と比べます。'));
  }
  refresh();
  get('Back').onclick=()=>panelUI(parent,original,5);
  get('Engine').onchange=()=>{
    try{const spec=example(get('Engine').value);get('Spec').value=JSON.stringify(spec,null,2);get('Outcome').replaceChildren();refresh()}
    catch(e){get('Spec').value='';get('Outcome').replaceChildren();note(e.message)}
  };
  get('Spec').oninput=()=>get('Outcome').replaceChildren();
  function read(){
    const input=JSON.parse(get('Spec').value);
    if(input.kind!=='quantumObservation'||!['reduced','pes','open','wave','local-quantum','qft','count-products','instrument','ensemble'].includes(input.engine??'reduced'))throw Error('Check kind / engine');
    if(input.engine==='local-quantum'&&(input.request?.mode??'local')!=='local')throw Error('Local only');
    return input;
  }
  get('Download').onclick=()=>{try{file('observation-study',read())}catch(e){note(e.message)}};
  if(local)get('Submit').onclick=()=>{
    try{
      const spec=read(),job={kind:'crystalStudy',request:spec,cores:1,memoryMB:spec.memoryMB??1024,maxSeconds:spec.maxSeconds??720};
      if(new TextEncoder().encode(JSON.stringify(job)).length>=8000000)throw Error('Use Python for large inputs.');
      TaskDesk.submit({title:head,name:parent.sample.formula,level:spec.engine||'reduced',compute:()=>studyAPI.call('quantumStudy',{job}),
        configure:()=>researchUI(parent,spec,null,original),present:out=>researchUI(parent,spec,out,original)});
    }catch(e){note(e.message)}
  };
  if(result){
    const summary=result.observationEngine==='qft'?{maxProbabilityError:result.maxProbabilityError,maxAmplitudeError:result.maxAmplitudeError,qubits:result.qubits,twoQ:result.twoQ,depth:result.depth,timings:result.timings}:result.reference||result.rows?.map(({nm,timeFs,yield:y,exactYield,standardError,twoQ,depth,probabilities})=>({nm,timeFs,yield:y,exactYield,standardError,twoQ,depth,probabilities}))||
      result.products||result.trackedEnergiesEV||result.populations;
    get('Outcome').innerHTML=band(t('Calculation complete','計算終了'))+btn('Full',t('Save full results','全結果を保存'))+
      (result.converged===false?band(t('Convergence failed','未収束')):'')+
      (result.trackingReliable===false?band(t('Check state tracking before interpreting energies.','電子状態の追跡を確認してください。')):'')+
      (result.warnings||[]).map(x=>band(x)).join('')+'<pre>'+esc(JSON.stringify(summary||result,null,2).slice(0,6000))+'</pre>';
    get('Full').onclick=()=>file('observation-study-result',{input:request,result});
  }
}
function panelUI(input,data,page=0,mode='input'){
  const job=structuredClone(input),s=job.sample,l=job.light;
  let section=page,result=data,setup=mode;
  show('Quantum Observation','','<section id="qoRoot"><nav id="qoSteps">'+tabs().map((name,k)=>btn('Tab'+k,String(k+1).padStart(2,'0')+' '+name)).join('')+
    '</nav><div id="qoMessage" role="status"></div><div id="qoPage"></div><div class="qoActions">'+btn('Input',t('Input JSON','入力 JSON'))+
    btn('Preview',t('Preview','入力を確認'))+btn('Run',t('Run','実行'),'primary')+'</div></section>',true);
  const note=text=>get('Message').textContent=text;
  function collect(){
    const read=k=>get(k).value.trim(),num=k=>get(k).valueAsNumber;
    if(get('Temp')){
      s.temperature=num('Temp');s.phase=read('Phase');if(read('Press'))s.pressurePa=num('Press');else delete s.pressurePa;s.moleFraction=num('Fraction');
      if(read('Conc'))s.concentrationM=num('Conc');else delete s.concentrationM;
    }
    if(get('Waves')){
      l.wavelengthsNm=read('Waves').split(/[、,\s]+/).map(Number);
      l.bandwidthEV=num('Width');if(read('Flux'))l.photonFlux=num('Flux');else delete l.photonFlux;
      if(read('Seconds'))l.durationS=num('Seconds');else delete l.durationS;
      if(read('Pol'))l.polarization=JSON.parse(read('Pol'));else delete l.polarization;
    }
    if(get('Model')){
      const m=JSON.parse(read('Model'));
      if(!m||typeof m!=='object'||!m.states||!m.channels)throw Error('Check states and channels.');
      job.model=m;setup=read('Setup');
    }
    if(get('Species'))job.observe=read('Species');
    if(get('Instrument'))job.instrument=JSON.parse(read('Instrument'));
    if(get('Tol'))job.tolerance=num('Tol');
  }
  const go=k=>{try{collect();section=k;render()}catch(e){note(e.message)}};
  function render(){
    const names=tabs();
    for(let k=0;k<8;k++)get('Tab'+k).setAttribute('aria-pressed',String(k===section));
    const box=get('Page');
    note(job.model.illustrative?t('Teaching model · Replace example thresholds and rates before using for research.','練習用モデルです。研究には出典のある反応しきい値と速度が必要です。'):job.model.source);
    const field=(title,text,body)=>'<h3>'+esc(title)+'</h3><p>'+esc(text)+'</p><div class="qoGrid">'+body+'</div>';
    const r=result?.rows[0];
    if(section===0){
      box.innerHTML=field(s.formula||t('Sample','試料'),t('Use the active structure or bring your own reaction model. Molarity overrides pressure.','現在の分子または自分のモデルで試せます。モル濃度を入れると圧力より優先されます。'),
        opt('Phase',t('Phase','相'),s.phase,[['gas',t('Gas','気体')],['liquid',t('Liquid','液体')],['solid',t('Solid','固体')]])+
        f('Temp',t('Temperature · K','温度 · K'),s.temperature)+f('Press',t('Pressure · Pa','圧力 · Pa'),s.pressurePa??'')+
        f('Fraction',t('Mole fraction','モル分率'),s.moleFraction??1)+f('Conc',t('Total mol/L · optional','全濃度 mol/L · 任意'),s.concentrationM??''))+
        '<div class="qoActions">'+btn('Current',t('Current molecule','現在の分子'))+btn('Teach',t('H₂O₂ example','H₂O₂の例'))+
        btn('Import',t('Open JSON','JSONを開く'))+'<input type="file" id="qoLoad" accept=".json" hidden></div>';
      get('Current').onclick=()=>panelUI(makeSpec(state.m));
      get('Teach').onclick=()=>panelUI(observationExample);
      get('Import').onclick=()=>get('Load').click();
      const load=async file=>{
        try{
          const x=JSON.parse(await file.text()),spec=x.input||x;
          AetherObservation.validate(spec);
          panelUI(spec);
        }catch(e){note(e.message)}
      };
      get('Load').onchange=()=>get('Load').files[0]&&load(get('Load').files[0]);
      box.ondragover=e=>e.preventDefault();
      box.ondrop=e=>{e.preventDefault();if(e.dataTransfer.files[0])load(e.dataTransfer.files[0])};
    }else if(section===1){
      box.innerHTML=field(t('Illuminate the sample','光を当てる'),t('List wavelengths in nm. For an oriented sample, enter a unit polarization vector.','波長を列挙します。配向が決まっている場合は偏光の単位ベクトルを指定できます。'),
        f('Waves',t('Wavelengths · nm','波長 · nm'),l.wavelengthsNm.join(', '),'text')+f('Width',t('Gaussian σ · eV','光の幅 σ · eV'),l.bandwidthEV??0)+
        f('Flux',t('Photons / cm² / s','光子数 / cm² / s'),l.photonFlux??'')+f('Seconds',t('Exposure · s','照射時間 · s'),l.durationS??'')+
        f('Pol',t('Polarization · e.g. [1,0,0]','偏光 · 例 [1,0,0]'),l.polarization?JSON.stringify(l.polarization):'','text'));
    }else if(section===2){
      box.innerHTML=field(t('Competing pathways','競合する反応経路'),t('Each channel needs products, threshold in eV and one escape rate per state in fs⁻¹. CIS replaces energies, strengths and dipoles only.','生成物、しきい値（eV）、各状態からの流出速度（fs⁻¹）を指定します。CISでは励起エネルギー、強度、双極子だけを再計算します。'),
        opt('Setup',t('Excitation model','励起モデル'),setup,[['input',t('Input states','入力した状態')],...(s.atoms?[['cis','Aether CIS / STO-3G']]:[])])+
        jsonBox('Model',t('Editable reaction model','反応モデルを編集'),job.model));
      if(s.atoms&&!s.charge){
        const paths=cleavages(s.atoms);
        if(paths.length){
          box.insertAdjacentHTML('beforeend',band(t('Possible fragments from one bond cut. Supply the threshold and rates for each new channel.','結合を1本切った場合の組成候補です。追加後にしきい値と各速度を入力します。'))+
            opt('Fragment',t('Candidate','候補'),0,paths.map((v,k)=>[String(k),v.join(' + ')]))+btn('AddPath',t('Add channel','経路を追加')));
          get('AddPath').onclick=()=>{try{
            const m=JSON.parse(get('Model').value),v=paths[+get('Fragment').value];
            if(m.channels.some(c=>c.products.map(p=>p.formula||p).sort().join('+')===v.join('+')))throw Error(t('Already in the model.','すでにある組成です。'));
            m.channels.push({name:v.join(' + '),products:v,thresholdEV:null,rates:m.states.map(()=>null)});
            const area=get('Model');area.value=JSON.stringify(m,null,2);area.dispatchEvent(new Event('input'));
            const pos=area.value.indexOf('"thresholdEV": null');area.focus();area.setSelectionRange(pos+15,pos+19);
            note(t('Replace null with values from your model.','nullをモデルの数値に置き換えてください。'));
          }catch(e){note(e.message)}};
        }
      }
    }else if(section===3){
      box.innerHTML=field(t('Count the products','生成物を数える'),t('The yield counts molecules of this product per absorbed photon. Two OH fragments count twice.','吸収された光子1個あたりの生成数です。OHが2個なら2と数えます。'),f('Species',t('Product formula','生成物の式'),job.observe,'text'));
      if(r){
        const redraw=k=>{
          const row=result.rows[k],name=row.unit;
          const spectrum=get('Curve').value==='wavelength';
          const svg=spectrum?plot([...result.rows].sort((a,b)=>a.nm-b.nm),'nm','Wavelength (nm)',name):plot(row.trace,'timeFs','Time (fs)',name);
          get('View').innerHTML='<div class="qoStats">'+[[t('Yield','収率'),fmt(row.yield)],[t('Still excited','励起状態に残存'),fmt(row.survival)],[t('Mean dissociation · fs','平均解離時間 · fs'),fmt(row.meanDissociationFs)]].map(([a,b])=>'<div>'+esc(a)+'<strong>'+esc(b)+'</strong></div>').join('')+'</div>'+svg+
            '<table><thead><tr><th>'+t('Channel','経路')+'</th><th>'+t('Probability','確率')+'</th><th>'+t('Dissociation share','解離分岐比')+'</th></tr></thead><tbody>'+
            result.channels.map((n,h)=>'<tr><td>'+esc(n)+'</td><td>'+(row.open[h]?fmt(row.channelProbabilities[h]):t('Closed','閉鎖'))+'</td><td>'+fmt(row.dissociationBranches[h])+'</td></tr>').join('')+'</tbody></table>'+
            btn('SVG','SVG')+btn('PNG','PNG');
          get('SVG').onclick=()=>download('observation.svg',svg,'image/svg+xml');
          get('PNG').onclick=()=>AetherPlot.downloadPNG(svg,'observation.png').catch(e=>note(e.message));
        };
        box.insertAdjacentHTML('beforeend',opt('Row',t('Wavelength','波長'),0,result.rows.map((v,k)=>[String(k),v.nm+' nm']))+opt('Curve',t('Horizontal axis','横軸'),'time',[['time',t('Elapsed time','経過時間')],...(result.rows.length>1?[['wavelength',t('Wavelength','波長')]]:[])])+'<div id="qoView"></div>');
        get('Curve').onchange=get('Row').onchange=()=>redraw(+get('Row').value);redraw(0);
      }
    }else if(section===4){
      box.innerHTML=field(t('From yield to signal','収率から検出信号へ'),t('Counts require a cross-section table. Detector response uses a Gaussian time width in fs.','検出数には吸収断面積の表が必要です。時間応答はガウス分布の幅をfsで指定します。'),jsonBox('Instrument',t('Detector settings','検出器の設定'),job.instrument));
      if(r)box.insertAdjacentHTML('beforeend',band(t('Expected counts','予想検出数')+' · '+result.rows.map(x=>x.nm+' nm   '+fmt(x.expectedCounts)).join(' / ')));
    }else if(section===5){
      box.innerHTML=field(t('Local CPU','ローカルCPU'),t('The browser evolves a reduced excited-state model. Export the Hamiltonian to compare closed-system evolution in the Python quantum adapter. No hardware job is sent.','ブラウザでは少数の励起状態を時間発展させます。閉じた系の時間発展はPythonの量子計算機能で比較できます。実機には送信しません。'),f('Tol',t('Time-step tolerance','刻み幅の許容差'),job.tolerance??.0001))+btn('Hamiltonian',t('Export Hamiltonian','ハミルトニアンを書き出す'));
      box.insertAdjacentHTML('beforeend',btn('Advanced',t('Research calculations','詳細な研究計算'),'primary'));
      get('Advanced').onclick=()=>{try{collect();AetherObservation.validate(job);researchUI(job,null,null,result)}catch(e){note(e.message)}};
      get('Hamiltonian').onclick=()=>{try{collect();AetherObservation.validate(job);
        const h=job.model.states.map((a,j)=>job.model.states.map((b,k)=>k===j?a.energyEV:0));
        for(const [a,b,v]of job.model.couplings||[]){h[a][b]+=v;h[b][a]+=v}
        file('closed-evolution',{experiment:'evolution',mode:'local',hamiltonianEV:h,timesFs:[0,job.model.endFs/2,job.model.endFs],shots:4096,seed:27});
      }catch(e){note(e.message)}};
    }else if(section===6){
      box.innerHTML=field(t('Test a prediction','予測を検証する'),t('Time-step convergence tests the solver. To compare with measurements, keep the conditions fixed. A local check is not an independent blind test.','時間刻みの収束は数値解の検査です。同条件の実測と比較します。ここでの比較は独立した盲検にはなりません。'),'');
      if(r){
        const err=Math.max(...result.rows.map(x=>Math.max(x.maxDtChange,x.yieldDtChange)));
        box.insertAdjacentHTML('beforeend',band(t('Maximum time-step change','時間刻みを半分にしたときの最大差')+'  '+fmt(err)+'   ·   '+t('Balance error','収支誤差')+'  '+fmt(Math.max(...result.rows.map(x=>x.maxBalanceError))))+
          '<label>'+t('Observations in wavelength order · '+r.unit,'波長順に実測値を入力 · '+r.unit)+'<input id="qoMeasured" placeholder="'+result.rows.map(x=>x.nm+' nm').join(', ')+'"></label>'+
          f('Margin',t('Absolute tolerance','許容差'),.2)+btn('Compare',t('Compare','比較'))+'<output id="qoMetrics"></output>');
        get('Compare').onclick=()=>{
          const values=get('Measured').value.trim().split(/[、,\s]+/).map(x=>x?Number(x):NaN),margin=get('Margin').valueAsNumber;
          if(values.length!==result.rows.length||!values.every(v=>Number.isFinite(v)&&v>=0)||!(margin>0)){note(t('Enter one value per wavelength.','各波長の実測値と許容差を入力してください。'));return}
          const d=result.rows.map((v,k)=>v.yield-values[k]);
          get('Metrics').textContent='MAE '+fmt(d.reduce((a,x)=>a+Math.abs(x),0)/d.length)+' · RMSE '+fmt(Math.sqrt(d.reduce((a,x)=>a+x*x,0)/d.length))+
            ' · '+d.filter(x=>Math.abs(x)<margin).length+'/'+d.length+'  '+t('within tolerance. Equivalence unconfirmed.','件が許容差内。実験との同等性は未確認。');
        };
      }
    }else{
      box.innerHTML=field(t('Reproduce the calculation','再現用データ'),t('Save the input and outputs before opening experimental data. A checksum identifies this record.','実測データを開く前に、計算条件と予測を保存できます。照合用の番号を付けます。'),'');
      if(r){
        box.insertAdjacentHTML('beforeend','<div class="qoActions">'+btn('Save',t('Save record','記録を保存'),'primary')+btn('CSV','CSV')+'</div><output id="qoDigest"></output>'+
          result.warnings.map(x=>band(x)).join(''));
        get('Save').onclick=async()=>{
          const out=get('Digest'),record={input:structuredClone(input),result,createdUtc:new Date().toISOString()};
          const sha256=await digest(record);out.textContent='SHA-256 '+sha256;
          file('quantum-observation',{...record,sha256});
        };
        get('CSV').onclick=()=>download('yields.csv','wavelength_nm,yield_per_absorbed_photon,survival,dissociation,expected_counts,yield_dt_change\n'+result.rows.map(x=>[x.nm,x.yield,x.survival,x.dissociated,x.expectedCounts,x.yieldDtChange].join(',')).join('\n'),'text/csv');
      }
    }
    for(const input of box.querySelectorAll('input,textarea,select')){
      if(['qoRow','qoCurve','qoMeasured','qoMargin','qoLoad'].includes(input.id))continue;
      input.addEventListener('input',()=>{
        if(result){
          result=null;get('View')?.remove();get('Row')?.closest('label')?.remove();get('Curve')?.closest('label')?.remove();
          box.querySelectorAll('.qoBand').forEach(x=>x.remove());note(t('Settings changed. Run again.','条件を変えました。もう一度実行してください。'));
        }
      });
    }
  }
  for(let k=0;k<8;k++)get('Tab'+k).onclick=()=>go(k);
  get('Preview').onclick=()=>{try{collect();AetherObservation.validate(job);
    note(s.formula+' · '+l.wavelengthsNm.length+' × '+job.model.states.length+' '+t('states','状態')+' · '+job.model.channels.map(c=>c.name).join(' / ')+' · '+job.observe+'/photon');
  }catch(e){note(e.message)}};
  get('Input').onclick=()=>{try{collect();AetherObservation.validate(job);file('observation-input',job)}catch(e){note(e.message)}};
  get('Run').onclick=()=>{try{
    collect();AetherObservation.validate(job);
    TaskDesk.launch({title:'Quantum Observation',level:setup==='cis'?'CIS + kinetics':'Coupled states',input:{observation:{job,setup}},
      stages:[t('Absorb','吸収'),t('Propagate','時間発展'),t('Measure','測定')],
      configure:()=>panelUI(job,null,section,setup),present:record=>panelUI(record.input,record.output,3)});
  }catch(e){note(e.message)}};
  render();
}
actions.quantumObservation=()=>panelUI(makeSpec(state.m));
})();
