// Two separate observables: H/D on the selected structure, or a parameterized PCET model.
;(()=>{
'use strict';
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const round=(v,n=5)=>Number.isFinite(v)?v.toPrecision(n):'—';
const btn=(name,title,style='')=>'<button class="btn '+style+'" type="button" id="iso'+name+'">'+title+'</button>';
const defaults={couplingEV:.001,lambdaEV:.5,deltaGEV:-.1,donorCm:3000,acceptorCm:2800,displacementA:.4,temperature:298.15,levels:24};
function plot(series,xName,yName){
  const ir=!!series[0].sticks;
  return AetherPlot.svg({xLabel:ir?'Wavenumber (cm⁻¹)':xName,yLabel:ir?'IR intensity (km mol⁻¹)':yName,reverseX:ir,
    series:series.map(s=>AetherPlot.pairs(s.data,{type:s.sticks?'sticks':'line',label:s.label}))});
}
function table(keys,rows){
  return '<div class="qsScroll"><table><thead><tr>'+keys.map(k=>'<th>'+esc(k)+'</th>').join('')+'</tr></thead><tbody>'+rows.map(row=>'<tr>'+row.map(s=>'<td>'+esc(String(s))+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';
}
const scans={
 temperature:['T / K',180,460,t('Temperature & isotope effect','温度と同位体効果')],
 displacementA:['Δx / Å',.1,.65,t('Proton displacement','プロトン移動距離')],
 deltaGEV:['ΔG° / eV',-1.6,.4,t('Driving force','反応の駆動力')],
 lambdaEV:['λ / eV',.1,1.4,t('Solvent reorganization','溶媒の再配向')],
 couplingEV:['V / eV',.0001,.01,t('Electronic coupling','電子カップリング')],
 donorCm:['ν / cm⁻¹',1600,3700,t('Donor vibration','供与側の振動')],
 acceptorCm:['ν / cm⁻¹',1600,3700,t('Acceptor vibration','受容側の振動')],
 levels:['n',4,48,t('Level convergence','準位数の収束')]
};
function scanPanel(job,result){
 const {parameter}=job,{rows:data}=result;
 const columns=[scans[parameter][0],'log₁₀ kH','log₁₀ kD','kH / kD',t('Stable','収束')];
 const svg=plot(['H','D'].map((label,i)=>({label,data:data.map(a=>[a[0],a[i+1]])})),columns[0],'log₁₀ k (s⁻¹)');
 const body='<h3>'+scans[parameter][3]+'</h3>'+svg+
   '<p>'+t('Only the horizontal variable changes. Compare the rate ratio in the table. These parameters describe two harmonic wells.','横軸の条件だけを変えて比較します。表の速度比を見ると、H と D でどちらが速いか分かります。調和ポテンシャルのモデルです。')+'</p>'+
   (data.every(a=>a[4])?'':'<p role="alert">'+t('Check level convergence.','準位数による変化が残っています。')+'</p>')+
   table(columns,data.map(a=>a.map(v=>typeof v==='boolean'?(v?'✓':'—'):round(v))));
 return {body,svg,result:{columns,...result},csv:[columns,...data].map(a=>a.join(',')).join('\r\n')};
}
function modelPanel(result){
  const states=['H','D'],{scan}=result;
  const svg=plot(states.map(label=>({label,data:scan.map(r=>[r.d,r[label]])})),'Δx / Å','log₁₀ k (s⁻¹)');
  const body='<h3>kH / kD &nbsp; '+round(result.kie,7)+'</h3>'+
    '<p>H &nbsp; '+round(result.H.ratePerSecond)+' s⁻¹ &nbsp; · &nbsp; D &nbsp; '+round(result.D.ratePerSecond)+' s⁻¹</p>'+
    svg+'<p>'+t('Fixed-distance, nonadiabatic model. Parameters are illustrative and independent of the current molecule.','固定距離・非断熱モデルです。入力値は説明用の例で、選択した分子から推定した値ではありません。')+'</p>'+
    (!result.converged||scan.some(r=>!r.converged)?'<p role="alert">'+t('Some rates change with the number of levels. Increase the cutoff.','一部の速度が準位数に依存します。準位数を増やしてください。')+'</p>':'')+
    '<h3>'+t('Contributions to the ratio','速度比の内訳')+'</h3>'+
    table([t('Factor','因子'),'×'],[[t('Zero-point term','零点項'),round(result.kieFactors.zeroPoint)],[t('Ground overlap','基底振動の重なり'),round(result.kieFactors.overlap)],[t('Populations','熱分布'),round(result.kieFactors.population)],[t('Higher channels','励起準位'),round(result.kieFactors.excitedChannels)]])+
    '<details><summary>'+t('Dominant vibrational channels','主な振動遷移')+'</summary>'+table(['','v → v′','|S|²','%'],states.flatMap(label=>result[label].channels.slice(0,5).map(c=>[label,c.fromLevel+' → '+c.toLevel,round(c.overlapSquared),round(c.fraction*100,4)])))+'</details>';
  return {body,svg,result:{...result,scan},csv:'distance_A,log10_kH,log10_kD,levels_stable\r\n'+scan.map(r=>[r.d,r.H,r.D,r.converged].join(',')).join('\r\n')};
}
function moleculePanel(result){
  const h=result.harmonic,neo=result.neo;
  const svg=plot(['H','D'].map(label=>({label,sticks:true,data:h[label].modes.map(m=>[m.frequency,m.intensity])})),'cm⁻¹','IR · km mol⁻¹');
  const rows=h.pairs.map(p=>[p.hIndex,p.dIndex,h.H.modes[p.hIndex-1].frequency,h.D.modes[p.dIndex-1].frequency,p.deltaCm,p.overlap]);
  const body='<h3>'+t('Harmonic isotope effect','振動の同位体効果')+'</h3>'+svg+
    '<p>ΔZPE (D − H) &nbsp; '+round(h.deltaZpeHa,8)+' Ha</p>'+
    table(['H','D','νH','νD','Δ cm⁻¹','|S|'],rows.map(row=>row.map((v,i)=>i<2?v:round(v))))+
    (neo?'<h3>'+t('Quantum nuclei','量子核')+'</h3><p>ΔE (NEO-HF, D − H) &nbsp; '+round(neo.deltaEnergyHa,8)+' Ha</p><p>'+t('Separate models. Do not add these energy differences.','異なるモデルです。2つのエネルギー差は足し合わせません。')+'</p>':'')+
    (result.warnings||[]).map(w=>'<p>'+esc(w)+'</p>').join('');
  return {body,svg,result,csv:'H_mode,D_mode,H_cm-1,D_cm-1,D_minus_H_cm-1,overlap\r\n'+rows.map(r=>r.join(',')).join('\r\n')};
}
// Share the 3D isotope picker and task history with the existing H/D study.
// Atom numbers in the form, IPC request and result files are one-based.
function scanGeometry(atoms,moving,fixed){
  const mobile=atoms[moving-1];
  const length=a=>Math.hypot(a.x-mobile.x,a.y-mobile.y,a.z-mobile.z);
  if(!fixed&&mobile){
    let best=Infinity;
    atoms.forEach((a,i)=>{
      if(i!==moving-1&&length(a)<best){best=length(a);fixed=i+1}
    });
  }
  const distance=mobile&&atoms[fixed-1]?length(atoms[fixed-1]):1;
  return {fixed,moving,start:Math.max(.451,.9*distance).toFixed(4),stop:(1.1*distance).toFixed(4)};
}
function scanControls(mol,moving){
  const names=Object.fromEntries(mol.atoms.map(({el},i)=>[i+1,el+' '+(i+1)]));
  const workers=globalThis.navigator?.hardwareConcurrency===1?1:2;
  const {start,stop}=scanGeometry(mol.atoms,moving);
  const number=(label,key,val,min)=>field(label,'isoScan'+key,val,'number','min="'+min+'" step="1"');
  return `<div id="isoScan" hidden>
    <p>NEO-HF · RHF · PB4-D</p>
    <div class="qsPair">
      ${select(t('Fixed atom','固定する原子'),'isoScanFixed',names)}
      ${select(t('Moving atom','動かす原子'),'isoScanMoving',names)}
      ${field(t('Start','始点')+' / Å','isoScanStart',start,'number','min="0.45" step="any"')}
      ${field(t('End','終点')+' / Å','isoScanStop',stop,'number','min="0.45" step="any"')}
      ${number(t('Points','点数'),'Points',5,2)}
      ${number(t('Workers','並列数'),'Workers',workers,1)}
    </div>
    <details id="isoScanOptions">
      <summary>${t('Speed and convergence','高速化と収束判定')}</summary>
      ${select(t('Share fixed integrals','固定原子の積分を共有'),'isoScanShare',{
        auto:t('Automatic','自動'),on:t('On','オン'),off:t('Off','オフ')
      })}
      <div id="isoScanProcess" hidden>${select(t('Worker launch','プロセスの起動'),'isoScanMethod',{auto:t('Automatic','自動'),spawn:'spawn',fork:'fork'})}</div>
      ${select(t('Convergence check','収束判定'),'isoScanAccept',{
        state:t('Energy and density','エネルギーと密度'),energy:t('Energy only','エネルギーのみ')
      })}
      <p id="isoScanWarning" role="alert" hidden>${t('This relaxes the density check. Use only for total energies.','密度の収束条件を緩めます。全エネルギーの比較にのみ使用してください。')}</p>
      <div class="qsPair">
        ${number(t('Total CPU cores','総CPUコア数'),'Cores',workers,1)}
        ${number(t('Total memory','総メモリ')+' / MiB','Memory',1024*workers,256)}
        ${number(t('Time limit','制限時間')+' / s','Time',600,1)}
        ${number(t('SCF cycles','SCF反復上限'),'Cycles',100,2)}
      </div>
      <p id="isoScanBudget"></p>
    </details>
  </div>`;
}
function scanJob(get,input,backend){
  const n=id=>get('Scan'+id).valueAsNumber;
  const fixed=+get('ScanFixed').value,moving=+get('ScanMoving').value,start=n('Start'),stop=n('Stop'),points=n('Points');
  const workers=n('Workers'),cores=n('Cores'),memoryMB=n('Memory'),maxSeconds=n('Time'),maxCycle=n('Cycles');
  const {atoms,sites,multiplicity,basis}=input;
  if(atoms.length<2||atoms.length>24||sites.length>8||sites.length>=atoms.length||multiplicity!==1)
    throw Error(t('Use 2–24 atoms, a singlet and up to eight H sites. Leave one atom clamped.','2〜24原子の一重項で、水素を8個まで選びます。少なくとも1個の原子を固定してください。'));
  if(!basis||fixed===moving||!atoms[fixed-1]||!atoms[moving-1]||
     !Number.isFinite(start+stop)||Math.min(start,stop)<=.45||start===stop||!Number.isSafeInteger(points)||points<2)
    throw Error(t('Choose two different atoms and distances above 0.45 Å, a basis and at least two points.','異なる2原子、0.45 Å を超える異なる2つの距離、基底関数、2点以上の点数を指定してください。'));
  const startMethod=get('ScanMethod').value==='auto'?null:get('ScanMethod').value;
  if(startMethod==='fork'&&(!backend?.neoScan?.fork||cores!==workers))
    throw Error(t('Fork requires a supported Linux session and one core per worker.','fork には対応する Linux 環境と、各プロセスに1コアが必要です。'));
  const budget=backend?.budget;
  if(![workers,cores,memoryMB,maxSeconds,maxCycle].every(Number.isSafeInteger)||
     workers<1||workers>points||workers>cores||cores>64*workers||memoryMB<256*workers||memoryMB>65536*workers||
     maxSeconds<1||maxCycle<2||maxCycle>200||cores>budget?.maxCores||memoryMB>budget?.maxMemoryMB||
     maxSeconds>budget?.maxHours*3600-(backend?.usedSeconds??0))
    throw Error(t('Check the resource limits. Each worker needs a point, a CPU core and at least 256 MiB.','計算資源と制限時間を確認してください。各プロセスに1点、1コア、256 MiB 以上が必要です。'));
  return {...input,kind:'NEO-SCAN',distance:{fixed,moving,start,stop,points},workers,cores,memoryMB,maxSeconds,maxCycle,
    shareFixed:({auto:null,on:true,off:false})[get('ScanShare').value],startMethod,acceptance:get('ScanAccept').value};
}
function scanResult(job,result){
  const data=result.points,info=result.execution||result;
  if(!Array.isArray(data)||data.length!==job.distance.points||data.some((p,i)=>p.index!==i||!Number.isFinite(p.distanceAngstrom)||
      !['H','D'].every(s=>p.neo?.[s]?.converged&&Number.isFinite(p.neo[s].energyHa))||!Number.isFinite(p.neo.deltaEnergyHa)))
    throw Error(t('Incomplete or unconverged scan.','スキャンに欠損または未収束の点があります。'));
  const svg=plot([{label:'D − H',data:data.map(p=>[p.distanceAngstrom,p.neo.deltaEnergyHa])}],'Distance (Å)','E(D) − E(H) (Ha)');
  const csv=[['distance_A','H_Ha','D_Ha','D_minus_H_Ha','H_residual','D_residual','H_retries','D_retries','reused_integrals','seconds'],
    ...data.map(p=>[p.distanceAngstrom,p.neo.H.energyHa,p.neo.D.energyHa,p.neo.deltaEnergyHa,
      p.neo.H.jointResidual,p.neo.D.jointResidual,p.neo.H.verificationRetries,p.neo.D.verificationRetries,p.integrals?.reused,p.elapsedSeconds])];
  const note=info.acceptance==='energy'?t('Energy only','エネルギーのみ'):t('Energy and density','エネルギーと密度');
  const share=info.sharedFixed?t('On','オン'):t('Off','オフ');
  const recovered=result.recovery;
  const recovery=recovered?[recovered.reason,recovered.method,...(recovered.exitCodes||[])].filter(v=>v!=null).map(String).join(' · '):'';
  const warnings=[...new Set([...(result.warnings||[]),...data.flatMap(p=>p.warnings||[])])];
  const body='<h3>NEO-HF · ΔE (D − H)</h3>'+svg+
    '<p>'+data.length+' × H/D · '+round(result.elapsedSeconds,4)+' s · '+esc(note)+'</p>'+
    '<p>'+esc(t('Workers','並列数'))+' × '+info.workers+' · '+esc(info.startMethod)+' · '+esc(t('Share fixed integrals','固定原子の積分を共有'))+' · '+esc(share)+'</p>'+
    (recovery?'<p role="alert">'+esc(t('Worker recovery','プロセスの復旧'))+' · '+esc(recovery)+'</p>':'')+
    warnings.map(w=>'<p role="alert">'+esc(w)+'</p>').join('')+
    table(['Å','E(H) / Ha','E(D) / Ha','D − H / Ha'],data.map(({distanceAngstrom:d,neo:m})=>
      [round(d,7),round(m.H.energyHa,13),round(m.D.energyHa,13),round(m.deltaEnergyHa,10)]))+
    '<details><summary>'+t('Convergence check','収束判定')+'</summary>'+
    table(['Å',t('Solver','解法'),'H · ‖r‖','D · ‖r‖','H · |ΔE| / Ha','D · |ΔE| / Ha','s'],data.map(p=>
      [round(p.distanceAngstrom,7),p.solver,round(p.neo.H.jointResidual),round(p.neo.D.jointResidual),
        round(p.neo.H.verificationDeltaHa),round(p.neo.D.verificationDeltaHa),round(p.elapsedSeconds)]))+
    '<p>'+t('Physical convergence is unverified.','物性の収束は未検証です。')+'</p></details>';
  return {body,svg,result,csv:csv.map(r=>r.join(',')).join('\r\n')};
}
function studySelector(){
  const groups=[
    [t('H/D substitution','H/D置換'),{
      molecule:t('3D substitution · frequencies & ZPE','3D置換 · 振動数と零点エネルギー'),
      neoScan:t('NEO-HF · H/D distance scan','NEO-HF · H/D 距離スキャン'),
      atlas:t('H/D gallery & heat map','全配置の一覧とヒートマップ'),
      patterns:t('Calculate H/D arrangements','H/D 全配置を計算'),
      density:t('Nuclear density · H vs D','H/Dの核密度比較'),
      neo:t('Periodic NEO','周期 NEO')
    }],
    [t('Reaction mechanisms','反応機構'),{
      paths:t('Path animation & MEP','経路アニメーションとMEP'),
      routes:t('Concerted and sequential paths','協奏・逐次経路の探索'),
      instanton:t('Tunnelling · instanton','トンネル経路 · インスタントン'),
      sampling:t('Select next energy points','次のエネルギー計算点'),
      pimd:t('Anharmonic · PIMD','非調和 · 経路積分MD'),
      goal:t('Proton localization · q, R','プロトン局在 · q, R'),
      mp2der:t('MP2 gradients & Hessian','MP2 勾配とヘッセ行列')
    }],
    [t('Rates and temperature','速度・温度依存性'),{
      pcet:t('PCET · rate model and KIE','PCET · 速度モデルとKIE'),
      ...Object.fromEntries(Object.entries(scans).map(([k,a])=>[k,a[3]]))
    }],
    [t('Experiment and theory','実験との比較'),{
      dissipation:t('Dissipation & STM','散逸と STM 信号'),
      experiments:t('Measured rates · CSV & hypotheses','実測値の読込・仮説の比較')
    }]
  ];
  return '<label>'+t('Study','計算')+'<div class="select"><select id="isoMode">'+groups.map(([title,items])=>
    '<optgroup label="'+esc(globalThis.localLabel?.(title)??title)+'">'+Object.entries(items).map(([key,label])=>opt(key,label)).join('')+'</optgroup>'
  ).join('')+'</select></div></label>';
}
actions.isotopeStudy=(origin,saved)=>{
  const mol=structuredClone(state.m),ids=mol.atoms.flatMap((a,i)=>a.el==='H'?[i+1]:[]);
  const selected=origin?.sites??ids.filter(i=>view.selected.includes(i-1)||AetherIsotopeLab.isD(mol.atoms[i-1]));
  const moving=selected[0]??ids[0]??1;
  const get=name=>document.getElementById('iso'+name);
  const labels=[t('Electronic coupling / eV','電子カップリング / eV'),'λ / eV','ΔG° / eV',t('Donor / cm⁻¹','供与側 / cm⁻¹'),t('Acceptor / cm⁻¹','受容側 / cm⁻¹'),'Δx / Å','T / K',t('Levels','準位数')];
  const param=Object.keys(defaults).map((k,i)=>field(labels[i],'iso'+k,defaults[k],'number','step="any"')).join('');
  show(t('Isotope effects and proton transfer','同位体効果・プロトン移動'),'',`<section class="qSpec">
    <div><fieldset id="isoControls">
    ${studySelector()}<div id="isoLabControls" hidden></div>
    <div id="isoRange" hidden><div class="qsPair">${field(t('Start','始点'),'isoFrom',180,'number','step="any"')}${field(t('End','終点'),'isoTo',460,'number','step="any"')}${field(t('Points','点数'),'isoCount',25,'number','min="2" max="151"')}</div></div>
    <div id="isoPCET"><div class="qsPair">${param}</div><p>${t('ΔG° excludes proton zero-point energy. Δx is the separation between harmonic minima.','ΔG°は陽子の零点エネルギーを除いた値です。Δxは調和ポテンシャルの極小間距離です。')}</p></div>
    <div id="isoHD"><h3 translate="no">${esc(mol.name)} · H → D</h3><div class="qsAtoms">${ids.map(i=>'<label><input type="checkbox" data-iso-h="'+i+'" '+(selected.includes(i)?'checked':'')+'>H'+i+'</label>').join('')}</div>
    ${field(t('RHF · Basis','RHF · 基底関数'),'isoBasis','sto-3g','text','list="isoBases"')}<datalist id="isoBases">${['sto-3g','3-21g','6-31g','6-31g*','6-31g**','cc-pvdz','cc-pvtz','aug-cc-pvdz','def2-svp','def2-tzvp'].map(s=>'<option>'+s+'</option>').join('')}</datalist>
    <div id="isoSingle"><label><input id="isoOpt" type="checkbox" checked>${t('Optimize geometry first','最初に構造最適化')}</label><label><input id="isoNEO" type="checkbox" checked>NEO-HF · H / D</label>
    <p>CPU × 1 · 1,024 MB · 600 s</p></div>${scanControls(mol,moving)}</div></fieldset>
    <div class="qsBar" id="isoJobBar">${btn('Run',t('Run locally','ローカル計算'),'primary')}${btn('Save',t('Save input','入力を保存'))}</div>
    <p role="status" id="isoStatus"></p></div>
    <div class="isoOutput"><details id="isoPreview" hidden open><summary>${t('3D preview','3Dプレビュー')}</summary>${AetherIsotopeLab.pickerHTML()}</details>
    <div class="qsResult" id="isoResult"></div></div></section>`,true);
  const isScan=()=>get('Mode').value==='neoScan';
  const isPCET=()=>get('Mode').value!=='molecule'&&!isScan();
  get('ScanMoving').value=String(moving);
  get('ScanFixed').value=String(scanGeometry(mol.atoms,moving).fixed??1);
  let backend,requested=false,scanPrepared=false;
  const scanAvailable=()=>!!backend?.neoScan?.available&&!!backend.engines?.includes('pyscf');
  function checkScan(){
    if(!isScan()||!pane.isConnected)return;
    get('ScanWarning').hidden=get('ScanAccept').value!=='energy';
    get('ScanProcess').hidden=!backend?.neoScan?.fork;
    get('ScanShare').disabled=get('ScanWorkers').valueAsNumber===1;
    get('Run').disabled=!scanAvailable();
    if(!ids.length){
      get('Run').disabled=true;
      get('Status').textContent=t('Open a molecule with hydrogen.','水素を含む分子を開いてください。');
      return;
    }
    try{
      spec();
      get('Status').textContent=scanAvailable()?'':t('Connect to Desktop with PySCF or save the input for Python.','PySCFを使えるDesktopに接続するか、Python用に入力を保存します。');
    }catch(e){
      get('Status').textContent=e.message;
      get('Run').disabled=true;
      if(get('ScanWorkers').valueAsNumber>get('ScanCores').valueAsNumber||
         get('ScanWorkers').valueAsNumber*256>get('ScanMemory').valueAsNumber)get('ScanOptions').open=true;
    }
  }
  function prepareScan(){
    if(!scanPrepared){
      scanPrepared=true;
      if(!saved){
        if(ids.length&&!get('HD').querySelector(':checked[data-iso-h]'))get('HD').querySelector('[data-iso-h]').checked=true;
        if(origin?.basis)get('Basis').value=origin.basis;
      }
    }
    if(requested||!QuantumStudy.ready())return;
    requested=true;
    studyAPI.call('inspect').then(info=>{
      if(!pane.isConnected)return;
      backend=info;
      const b=info.budget;
      if(b){
        const seconds=Math.max(0,Math.floor(b.maxHours*3600-(info.usedSeconds??0)));
        get('ScanBudget').textContent=b.maxCores+' CPU · '+b.maxMemoryMB+' MiB · '+seconds+' s';
        if(!saved){
          const limit=(id,max)=>{const field=get('Scan'+id);if(field.valueAsNumber>max)field.value=max};
          limit('Cores',b.maxCores);limit('Memory',b.maxMemoryMB);limit('Time',seconds);
          limit('Workers',Math.min(b.maxCores,Math.floor(b.maxMemoryMB/256)));
        }
      }
      const keepError=saved?.error&&get('Status').textContent===saved.error;
      checkScan();
      if(keepError)get('Status').textContent=saved.error;
    }).catch(e=>{if(pane.isConnected&&isScan())get('Status').textContent=e.message});
  }
  const parameters=()=>Object.fromEntries(Object.keys(defaults).map(k=>[k,get(k).valueAsNumber]));
  const lab=AetherIsotopeLab.create({mol,hd:ids,parameters,update,origin:origin?.result?origin:null});
  let previous;
  const spec=()=>{
    if(isPCET()){
      const pcet=parameters();
      const parameter=get('Mode').value;
      if(parameter==='pcet'){AetherPCET.validate(pcet);return {kind:'PCET',pcet}}
      const x=get('From').valueAsNumber,y=get('To').valueAsNumber,n=get('Count').valueAsNumber;
      if(!Number.isInteger(n)||n<2||n>151||!Number.isFinite(x+y)||x===y)throw Error(t('Choose two limits and 2–151 points.','異なる両端と 2〜151 の点数を指定してください。'));
      const values=Array.from({length:n},(_,i)=>x+(y-x)*i/(n-1));
      if(parameter==='levels'&&values.some(v=>!Number.isInteger(v)))throw Error(t('Use whole level numbers.','準位数を整数にしてください。'));
      pcet[parameter]=values[0];
      for(const v of values)AetherPCET.validate({...pcet,[parameter]:v});
      return {kind:'nuclearPath',mode:'pcetScan',parameter,pcet,values};
    }
    const sites=Array.from(get('HD').querySelectorAll(':checked[data-iso-h]'),el=>+el.dataset.isoH);
    if(!sites.length)throw Error(t('Select at least one hydrogen.','水素を選択してください。'));
    const input={sites,atoms:mol.atoms.map(({el,x,y,z})=>({el,x,y,z})),name:mol.name,charge:mol.charge??0,
      multiplicity:mol.multiplicity??1,method:'rhf',basis:get('Basis').value};
    if(isScan())return scanJob(get,input,backend);
    return {...input,kind:'ISOTOPE',cores:1,memoryMB:1024,maxSeconds:600,optimize:get('Opt').checked,neo:get('NEO').checked};
  };
  const asJSON=(name,value)=>download(name+'.json',JSON.stringify(value,null,2),'application/json');
  function display(job,output){
    const title=job.kind.toLowerCase();
    get('Result').innerHTML=output.body.replace('<svg ','<svg style="width:100%;height:auto" ')+ '<div class="qsBar">'+btn('JSON','JSON')+btn('SVG','SVG')+btn('PNG','PNG')+btn('CSV','CSV')+'</div>';
    get('JSON').onclick=()=>asJSON(title+'-result',{input:job,result:output.result});
    get('SVG').onclick=()=>download(title+'.svg',output.svg,'image/svg+xml');
    get('PNG').onclick=()=>AetherPlot.downloadPNG(output.svg,title+'.png').catch(e=>notify(e.message));
    get('CSV').onclick=()=>download(title+'.csv',output.csv,'text/csv');
  }
  const pane=get('Result');
  function update(){
    if(!pane.isConnected)return;
    const pcet=isPCET(),ready=QuantumStudy.ready();
    const mode=get('Mode').value;
    const jump={instanton:'instanton',sampling:'instanton-sampling',routes:'transfer-routes',patterns:'isotope-sweep',dissipation:'tunnel-dynamics',mp2der:'mp2-derivatives',pimd:'nuclear-path',goal:'observable-study',neo:'periodic-neo'}[mode];
    if(jump){if(pane.isConnected){panel.close();actions.crystalStudy(jump)}return}
    const range=scans[mode];
    get('Range').hidden=!range;
    if(range&&previous!==mode){
      get('From').value=range[1];get('To').value=range[2];get('Count').value=mode==='levels'?23:25;
    }
    for(const k of Object.keys(defaults))get(k).disabled=k===mode;
    previous=mode;
    get('HD').hidden=pcet;get('PCET').hidden=!pcet;
    get('Scan').hidden=!isScan();get('Single').hidden=isScan();
    if(isScan())prepareScan();
    get('Preview').hidden=pcet||!ids.length;
    if(!pcet)get('Preview').open=true;
    get('Run').hidden=false;get('Run').disabled=!pcet&&(!ready||!ids.length);
    delete pane.pcetResult;pane.textContent='';get('Status').textContent='';
    get('JobBar').hidden=lab.showLab(mode);
    if(get('JobBar').hidden){get('PCET').hidden=true;return}
    if(isScan()){
      pane.textContent=t('Move one atom along the bond axis. Compare H and D at each distance.','結合軸に沿って1原子だけを動かし、各距離でHとDの全エネルギーを比較します。');
      checkScan();
    }else if(pcet){
      pane.textContent=t('Run to compare H and D transfer rates. This model uses the parameters here, independent of the molecule in the workspace.',
        '計算すると水素と重水素の移動速度を比べられます。作業中の分子とは独立に、この画面で指定した数値を使うモデルです。');
      try{spec()}catch(e){get('Status').textContent=e.message;get('Run').disabled=true}
    }
    else pane.textContent=!ids.length?t('Open a molecule with hydrogen.','水素を含む分子を開いてください。'):ready?t('Compare IR spectra, zero-point energies and quantum nuclei at one geometry.','同じ構造でIR、零点エネルギー、量子核を比較します。'):t('Connect to Desktop with PySCF or save the input for Python.','PySCFを使えるDesktopに接続するか、Python用に入力を保存します。');
  }
  get('Controls').oninput=e=>{
    if(e.target===get('Mode')||e.target.closest('#isoLabControls'))return;
    if(e.target===get('ScanMoving')||e.target===get('ScanFixed')){
      let moving=+get('ScanMoving').value;
      const fixed=+get('ScanFixed').value;
      if(moving===fixed&&e.target===get('ScanFixed')){
        moving=scanGeometry(mol.atoms,fixed).fixed??1;
        get('ScanMoving').value=String(moving);
      }
      const v=scanGeometry(mol.atoms,moving,moving===fixed?undefined:fixed);
      get('ScanFixed').value=String(v.fixed??1);
      get('ScanStart').value=v.start;get('ScanStop').value=v.stop;
    }
    update();
  };
  get('Mode').onchange=update;
  get('Save').onclick=()=>{try{const j=spec();asJSON(j.kind.toLowerCase(),j)}catch(e){get('Status').textContent=e.message}};
  get('Run').onclick=()=>{
    try{
      const job=spec(),restore=TaskDesk.options('iso');
      if(job.pcet){
        const controller=new AbortController(),{signal}=controller;
        const reopen=(r,error)=>actions.isotopeStudy(null,{job,r,restore,error});
        return TaskDesk.submit({
          title:job.mode?'PCET · '+scans[job.parameter][3]:'PCET · kH / kD',name:t('H/D model','H/D モデル'),
          level:job.mode?job.values.length+' × '+job.parameter:job.pcet.displacementA+' Å · '+job.pcet.temperature+' K',
          stop:()=>controller.abort(),
          compute:report=>new Promise((resolve,reject)=>{
            const w=new Worker(workerURL);
            const end=(fn,value)=>{signal.removeEventListener('abort',abort);w.terminate();fn(value)};
            const abort=()=>end(reject,signal.reason);
            signal.addEventListener('abort',abort,{once:true});
            w.onmessage=({data})=>{
              if(data.progress){
                const {done,total}=data.progress;
                return report('H / D · '+done+' / '+total,done,total);
              }
              if(data.error)return end(reject,Error(data.error));
              end(resolve,data.result);
            };
            w.onerror=e=>end(reject,Error(e.message||'PCET worker failed'));
            w.postMessage({pcet:job});
          }),
          present:reopen,configure:error=>reopen(null,error)
        });
      }
      const input=structuredClone(mol),method=state.method;
      const checked=[...get('HD').querySelectorAll('input[type=checkbox]')].map(x=>x.checked);
      const reopen=(r,error)=>{
        if((state.m.charge||0)!==(input.charge||0)||(state.m.multiplicity||1)!==(input.multiplicity||1)||JSON.stringify(state.m.atoms)!==JSON.stringify(input.atoms))openMolecule(input,{method,run:false,record:false});
        actions.isotopeStudy(null,{job,r,restore,checked,error});
      };
      if(isScan()){
        if(!scanAvailable())throw Error(t('Connect to Desktop with PySCF or save the input for Python.','PySCFを使えるDesktopに接続するか、Python用に入力を保存します。'));
        job.scanId=crypto.randomUUID();
        return TaskDesk.submit({title:t('NEO-HF · H/D distance scan','NEO-HF · H/D 距離スキャン'),
          level:job.basis+' · '+job.distance.points+' × H/D',
          compute:()=>studyAPI.call('quantumStudy',{job}),
          stop:()=>studyAPI.call('cancelNeoScan',{scanId:job.scanId}).catch(e=>notify(e.message)),
          present:reopen,configure:error=>reopen(null,error)});
      }
      TaskDesk.submit({title:t('Isotope effects','同位体効果')+' · H/D',level:job.basis,compute:()=>studyAPI.call('quantumStudy',{job}),present:reopen,configure:()=>reopen()});
    }catch(e){get('Status').textContent=e.message}
  };
  get('Mode').value=origin?.result||origin?.mode==='neoScan'?origin.mode:selected.length?'molecule':'pcet';
  if(saved){
    saved.restore();previous=get('Mode').value;
    if(saved.checked)[...get('HD').querySelectorAll('input[type=checkbox]')].forEach((x,i)=>x.checked=saved.checked[i]);
  }
  update();
  if(saved?.error)get('Status').textContent=saved.error;
  if(saved?.r&&saved.job.pcet){
    const {job,r}=saved;
    display(job,job.mode?scanPanel(job,r):modelPanel(r));
    pane.pcetResult={job,result:r};
    pane.dispatchEvent(new CustomEvent('pcetready',{bubbles:true,detail:pane.pcetResult}));
  }else if(saved?.r&&isScan()){
    get('Preview').open=false;
    display(saved.job,scanResult(saved.job,saved.r));
  }else if(saved?.r){get('Preview').open=false;display(saved.job,moleculePanel(saved.r));lab.remember(saved.job,saved.r)}
};
})();
