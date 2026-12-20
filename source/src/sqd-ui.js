'use strict';
;(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const button=(id,label,cls='btn')=>`<button id="sqd${id}" class="${cls}">${label}</button>`;
  const input=(id,en,ja,v,min,max,step=1)=>field(t(en,ja),'sqd'+id,v,'number',`min="${min}" max="${max}" step="${step}"`);
  const read=id=>$('#sqd'+id).valueAsNumber;
  let recent=null;
  const moleculeKey=m=>JSON.stringify([m.atoms,m.charge,m.multiplicity]);
  const runner=String.raw`"""Aether OpenQASM measurements. Keep IBM credentials in your own runtime account.
Install qiskit and qiskit-ibm-runtime for a QPU, or qiskit-aer for a local check.
python measure.py job.json --aer
python measure.py job.json --backend ibm_DEVICE
"""
import argparse
import json
from pathlib import Path
from qiskit import qasm2, transpile

p = argparse.ArgumentParser(description=__doc__)
p.add_argument("job", type=Path)
kind = p.add_mutually_exclusive_group(required=True)
kind.add_argument("--backend", help="Name of the IBM device")
kind.add_argument("--aer", action="store_true", help="Local simulation only")
args = p.parse_args()
data = json.loads(args.job.read_text(encoding="utf8"))
if data["format"] != "aether.measurements.v1":
    p.error("Expected a measurement job exported by Aether.")
rows, shots = data["circuits"], data["shots"]
output = args.job.with_suffix(".counts.json")
if output.exists():
    p.error(f"Refusing to overwrite {output}")
circuits = [qasm2.loads(row["qasm"]) for row in rows]
if args.aer:
    from qiskit_aer import AerSimulator
    backend = AerSimulator(max_parallel_threads=2)
else:
    from qiskit_ibm_runtime import QiskitRuntimeService, SamplerV2
    backend = QiskitRuntimeService().backend(args.backend)
compiled = transpile(circuits, backend=backend, optimization_level=1, num_processes=1)
data["backend"] = backend.name
if args.aer:
    result = backend.run(compiled, shots=shots, seed_simulator=55).result()
    counts = [result.get_counts(i) for i in range(len(rows))]
else:
    print(f"{backend.name}: {len(rows)} circuits x {shots} shots. Charges may apply.")
    if input("Type SUBMIT to authorize hardware execution: ") != "SUBMIT":
        raise SystemExit("Cancelled")
    job = SamplerV2(mode=backend).run(compiled, shots=shots)
    data["job_id"] = job.job_id()
    print(data["job_id"], flush=True)
    counts = [pub.data.c.get_counts() for pub in job.result()]
if len(counts) != len(rows):
    raise ValueError("Incomplete measurements")
for row, count, circuit in zip(rows, counts, compiled):
    row["counts"] = count
    row["compiledTwoQubitGates"] = sum(len(ins.qubits) == 2 and ins.operation.name != "barrier" for ins in circuit.data)
with output.open("x", encoding="utf8") as stream:
    json.dump(data, stream, indent=2)
print(output)
`;
  const deviceUI=id=>select(t('Measurement device','測定先'),id+'Device',{
    local:t('Local simulator','ローカルシミュレーター'),hardware:t('Quantum hardware · OpenQASM','実機 · OpenQASM')
  })+`<div id="${id}Handoff" hidden>
    <p>${t('Export the circuits, measure them externally, then drop the .counts.json here. No automatic submission. VQE uses a local search and external final X/Z measurements.','回路を書き出し、外部で測定後に .counts.json を下へドロップします。自動送信はありません。VQE は角度を端末で探索し、最後の X・Z を外部測定します。')}</p>
    <label data-file-drop>${t('Measurement results (optional)','測定結果（任意）')}<input id="${id}CountsFile" type="file" accept=".json"></label>
    <button class="link" type="button" id="${id}ClearCounts">${t('Clear file','選択を解除')}</button>
  </div>`;
  function device(id,go,localLabel){
    const el=key=>document.getElementById(id+key),file=el('CountsFile');
    function update(){
      const external=el('Device').value==='hardware';
      el('Handoff').hidden=!external;
      go.textContent=!external?localLabel:file.files.length?t('Analyze measurements','測定結果を解析'):t('Build measurement circuits','測定回路を作成');
    }
    el('Device').addEventListener('change',update);
    el('ClearCounts').onclick=()=>{file.value='';update()};
    file.onchange=update;update();
    return {update,read:async()=>{
      if(el('Device').value!=='hardware')return;
      if(!file.files.length)return 'prepare';
      const result=JSON.parse(await file.files[0].text());
      if(result?.format!=='aether.measurements.v1')throw Error(t('Select the .counts.json file.','測定済みの .counts.json を選択してください。'));
      return result;
    }};
  }
  const countLabel=()=>t('Two-qubit gates · before transpilation','2量子ビットゲート数 · 実機変換前');
  function countsLabel(total,job,index=0){
    const compiled=job?.circuits?.[index]?.compiledTwoQubitGates;
    return countLabel()+' · '+total+(Number.isSafeInteger(compiled)&&compiled>=0?t(' · after transpilation ',' · 変換後 ')+compiled:'');
  }
  function handoff(container,job){
    const nums=job.circuits.map(x=>x.twoQubitGates),lo=Math.min(...nums),hi=Math.max(...nums);
    container.innerHTML=`<section class="note">
      <b>${countLabel()} · ${lo===hi?lo:lo+' – '+hi}</b>
      <p>${job.circuits.length} × ${job.shots} shots · OpenQASM 2</p>
      <div class="row"><button id="saveQpuJob" class="btn primary">job.json ↓</button><button id="saveQpuRunner" class="btn">measure.py ↓</button></div>
      <p>${t('With Qiskit and IBM Runtime configured, replace DEVICE with your backend. Hardware may incur costs. Drop the returned file into Measurement results above.','Qiskit・IBM Runtime の設定後、DEVICE を実機名に置き換えます。実機の利用は有料の場合があります。完了後、上の測定結果欄にファイルを戻してください。')}</p>
      <code>python measure.py job.json --backend DEVICE</code>
      <p>${t('Local check with Qiskit Aer','Qiskit Aer でローカル確認')}</p>
      <code>python measure.py job.json --aer</code>
    </section>`;
    container.querySelector('#saveQpuJob').onclick=()=>download('job.json',JSON.stringify(job,null,2),'application/json');
    container.querySelector('#saveQpuRunner').onclick=()=>download('measure.py',runner,'text/plain');
    container.scrollIntoView({block:'nearest'});
  }
  function configure(previous=null,job=null){
    const before=previous?.controls;
    const m=state.m,same=recent?.key===moleculeKey(m);
    const hydrogen=m.charge===0&&m.atoms.length===2&&m.atoms.every(a=>a.el==='H');
    const distance=hydrogen?+Molecule.distance(...m.atoms).toFixed(6):.74;
    show(t('Quantum algorithms','量子アルゴリズム'),'',bar(named()+(same?button('Previous',t('Last result','前回の結果'),'link'):''))+
      select(t('Algorithm','アルゴリズム'),'sqdTask',{
        sqd:t('SQD · Sample-based quantum diagonalization','SQD · サンプルに基づく量子対角化'),
        qpe:t('QPE · Phase estimation, H₂','QPE · 位相推定、H₂'),
        vqe:t('VQE · Finite shots, H₂','VQE · 有限ショット、H₂')})+
      '<div class="split">'+input('Shots','Shots per circuit','回路ごとのショット数',4096,1,100000)+
      input('Seed','Random seed','乱数種',123,0,2147483647)+'</div>'+
      '<div id="sqdMolecule"><div class="split">'+select(t('Basis set','基底関数'),'sqdBasis',{'sto-3g':'STO-3G','3-21g':'3-21G','6-31g':'6-31G'})+
      input('Repeats','Independent batches','独立したバッチ数',4,1,16)+
      input('Occupied','Occupied orbitals','占有軌道数',0,0,5)+input('Virtual','Virtual orbitals','空軌道数',0,0,5)+
      input('Limit','Determinant limit','行列式数の上限',100,1,400)+input('Scale','Amplitude scale','振幅の倍率',2.5,.1,10,.1)+'</div>'+
      '<p>'+t('Set both orbital counts to 0 for automatic selection near the HOMO and LUMO. Each batch includes the RHF reference and the most frequent sampled determinants.',
        '軌道数を両方とも 0 にすると HOMO と LUMO の近くから自動選択します。各バッチには RHF 参照と出現回数が多い行列式を含めます。')+'</p></div>'+
      '<div id="sqdHydrogen" hidden><div class="split">'+input('Distance','H–H distance (Å)','H–H 間距離（Å）',distance,.3,5,.01)+
      input('Steps','Parameter updates','パラメーター更新回数',20,1,100)+'</div><p>'+
      t('This one-qubit VQE uses neutral H₂ in STO-3G, independently of the open molecule. Every update samples X and Z for the current angle and both parameter shifts.',
        '現在の分子とは独立に中性 H₂ を STO-3G、1 量子ビットで計算します。各更新で現在の角度と正負のシフトに対して X と Z を測定します。')+'</p></div>'+
      '<div id="sqdPhase" hidden>'+input('Bits','Precision bits','精度ビット数',9,2,12)+select(t('Preparation','初期状態'),'sqdInitial',{hf:'HF',vqe:'VQE'})+
       '<p>'+t('Phase estimation · one H₂ target qubit and a counting register. Save JSON for local circuit emulators.','H₂ の標的 1 量子ビットと位相レジスターを使用します。JSONでローカルエミュレーターに渡せます。')+'</p></div>'+
      '<div class="note" id="sqdInfo" role="status"></div>'+
      deviceUI('sqd')+bar(button('Go','','btn primary'))+'<div id="sqdExport"></div>',true);
    $('#sqdBasis').value=m.basisSet||'sto-3g';
    if(same)$('#sqdPrevious').onclick=()=>present(recent.output);
    function options(){
      const shots=read('Shots'),seed=read('Seed');
      if($('#sqdTask').value==='qpe')return {qpe:{shots,seed,distance:read('Distance'),bits:read('Bits'),initial:$('#sqdInitial').value}};
      if($('#sqdTask').value==='vqe')return {shotVQE:{shots,seed,distance:read('Distance'),steps:read('Steps')}};
      return {sqd:{atoms:m.atoms,charge:m.charge||0,multiplicity:m.multiplicity||1,basisSet:$('#sqdBasis').value,
        shots,seed,repeats:read('Repeats'),amplitudeScale:read('Scale'),maxDeterminants:read('Limit'),
        occupied:read('Occupied'),virtual:read('Virtual')}};
    }
    function update(){
      const {sqd,shotVQE,qpe}=options(),message=$('#sqdInfo');
      $('#sqdPhase').hidden=!qpe;
      $('#sqdHydrogen p').hidden=!!qpe;
      $('#sqdSteps').parentElement.hidden=!!qpe;
      $('#sqdMolecule').hidden=!sqd;
      $('#sqdHydrogen').hidden=!!sqd;
      $('#sqdShots').min=sqd?1:2;
      $('#sqdGo').disabled=false;
      try{
        if(qpe){
          message.textContent=t('Energy spacing','エネルギー刻み')+' · '+(6/2**qpe.bits).toFixed(6)+' Ha';
        }else if(sqd){
          const s=SQD.activeSpace(sqd);
          message.textContent=t(`${s.electrons} active electrons in ${s.orbitals} orbitals · ${s.qubits} qubits · ${s.dimension} determinants · ${s.frozen} frozen orbitals`,
            `活性電子 ${s.electrons} 個 · 活性軌道 ${s.orbitals} 個 · ${s.qubits} 量子ビット · ${s.dimension} 行列式 · 凍結軌道 ${s.frozen} 個`);
        }else{
          const total=shotVQE.shots*(6*shotVQE.steps+2);
          message.textContent=t(`${total.toLocaleString('en')} total shots including an independent final measurement.`,
            `独立した最終測定を含め、合計 ${total.toLocaleString('ja')} ショット`);
        }
      }catch(e){$('#sqdGo').disabled=true;message.textContent=e.message}
    }
    for(const el of panel.querySelectorAll('select[id^="sqd"],input[id^="sqd"]'))el.oninput=update;
    restoreConditions('sqd');
    if(before)for(const [id,value] of Object.entries(before))$('#'+id).value=value;
    const destination=device('sqd',$('#sqdGo'),t('Run simulation','シミュレーション実行'));
    $('#sqdGo').onclick=async()=>{
      try{
        const input=options(),opts=Object.values(input)[0];
        const controls=Object.fromEntries(Array.from(panel.querySelectorAll('select[id^=sqd],input[id^=sqd]:not([type=file])'),e=>[e.id,e.value]));
        opts.hardware=await destination.read();
        start(input,{controls});
      }catch(err){$('#sqdInfo').textContent=err.message}
    };
    update();if(job)handoff($('#sqdExport'),job);
  }
  function start(input,previous){
    if(input.qpe){
      let r;
      try{r=AetherQPE.run(input.qpe)}catch(e){$('#sqdInfo').textContent=e.message;return}
      if(r.circuits)return handoff($('#sqdExport'),r);
      show('H₂ · QPE · STO-3G','',bar(button('Again',t('Settings','設定'))+button('JSON','JSON')+button('Qasm','OpenQASM 2'))+
        '<h3>'+t('Most frequent energy bin','最多のエネルギー区間')+' · '+r.modeHa.toFixed(7)+' Ha</h3>'+
        '<p>'+countsLabel(r.twoQubitGates,r.measurements)+'</p><p>'+r.shots+' shots · '+r.bits+' + 1 qubits · ΔE = '+r.binHa.toFixed(7)+' Ha</p>'+
        '<p>'+(r.simulation?'':t('External counts. ','外部測定データ。'))+t('A mode can correspond to an excited state. The exact energy below is a check for this restricted model.','最頻値が励起状態の場合もあります。下の厳密値はこのモデルでの検算用です。')+'</p>'+
        '<p>E₀ = '+r.levels[0].energy.toFixed(9)+' Ha</p><table><thead><tr><th>Bits</th><th>Ha</th><th>Shots</th><th>P</th></tr></thead><tbody>'+
        r.peaks.map(p=>'<tr><td>'+p.word+'</td><td>'+p.energyHa.toFixed(7)+'</td><td>'+p.count+'</td><td><meter min="0" max="1" value="'+p.count/r.shots+'"></meter></td></tr>').join('')+'</tbody></table>');
      $('#sqdAgain').onclick=()=>{configure();$('#sqdTask').value='qpe';for(const key of ['Distance','Bits','Seed','Shots','Initial'])$('#sqd'+key).value=r[key.toLowerCase()];$('#sqdTask').oninput()};
      $('#sqdJSON').onclick=()=>download('qpe.json',JSON.stringify(r),'application/json');
      $('#sqdQasm').onclick=()=>download('qpe.qasm',r.qasm,'text/plain');return;
    }
    TaskDesk.launch({title:input.sqd?'SQD':'H₂ · VQE',level:input.sqd?.basisSet||'VQE',input,stopId:'sqdStop',configure,
      progress:p=>p.stage.toUpperCase()+' · '+p.done+' / '+p.total,
      present:output=>{if(output.circuits)return configure(previous,output);recent={key:moleculeKey(state.m),output};present(output)}});
  }
  function showCounts(r){
    return r.runs?.every(x=>Math.abs(x.energy-r.exactEnergy)<1e-10);
  }
  function plot(r){
    const energies=r.runs?r.runs.map(x=>x.energy):r.history.map(x=>x.energy).concat(r.energy);
    // When every sampled subspace reaches the exact energy, the change in
    // non-reference shot counts is more informative than a flat zero line.
    const counts=showCounts(r);
    const values=counts?r.runs.map(x=>x.shots-(x.counts[r.preparation.reference]||0)):energies.map(e=>(e-r.exactEnergy)*1000);
    const hi=Math.max(counts?1:.000001,...values),lo=Math.min(0,...values);
    const x=i=>energies.length===1?306:(counts?77:60)+(counts?444:496)*i/(energies.length-1);
    const y=v=>125-94*(v-lo)/(hi-lo);
    const path=values.map((v,i)=>(i?'L':'M')+x(i).toFixed(2)+' '+y(v).toFixed(2)).join('');
    const step=Math.max(1,Math.ceil(energies.length/6));
    return `<svg width="100%" viewBox="0 0 580 161" role="img" aria-label="${counts?'Non-reference shots per batch':'Energy difference from exact solution in millihartree'}" xmlns="http://www.w3.org/2000/svg">
      <rect width="580" height="161" rx="14" fill="#f5f8fd"/>
      <g font-family="Segoe UI,sans-serif" font-size="11.5" fill="#42526a">
      <text x="16" y="18">${counts?t('Shots','ショット数'):'ΔE / mHa'}</text><text x="557" y="18" text-anchor="end">${counts?t('Outside RHF','RHF 以外'):(r.runs?'SQD':'VQE')+' − exact'}</text>
      ${[lo,(lo+hi)*.5,hi].map(v=>`<text x="53" y="${y(v)+4}" text-anchor="end">${+v.toPrecision(3)}</text><path d="M60 ${y(v)}H556" stroke="#d4deea"/>`).join('')}
      <path d="M60 ${y(0)}H556" stroke="#168679" stroke-dasharray="4 2"/>
      ${counts?'':`<path d="${path}" stroke="#215ace" stroke-width="1.8" fill="none"/>`}
      ${values.map((v,i)=>(counts?`<rect x="${x(i)-9}" y="${y(v)}" width="18" height="${125-y(v)}" fill="#2466db" rx="4"/><text x="${x(i)+12}" y="${y(v)+9}">${v}</text>`:
        `<circle cx="${x(i)}" cy="${y(v)}" r="${energies.length>35?1.5:3.5}" fill="#2057c8"/>`)+
        (i%step?'':`<text x="${x(i)}" y="146" text-anchor="middle">${i+Number(!!r.runs)}</text>`)).join('')}</g></svg>`;
  }
  function histogram(r,k){
    const run=r.runs[k],counts=Object.entries(run.counts).sort((a,b)=>b[1]-a[1]);
    const rows=counts.map(([word,n])=>{
      const m=r.space.orbitals;
      return `<tr><td><code>${word.slice(0,m)} ${word.slice(m)}</code></td><td>${n}</td><td>${num(100*n/run.shots,2)}%</td><td>${run.selected.includes(word)?'✓':'—'}</td></tr>`;
    }).join('');
    $('#sqdCounts').innerHTML=metric(t('Batch energy','バッチのエネルギー'),num(run.energy,10),'Ha')+
      metric(t('Distinct samples','観測された配置数'),run.distinct)+metric(t('Subspace dimension','部分空間の次元'),run.dimension)+
      `<div class="tableWrap"><table><thead><tr><th>β · α</th><th>${t('Shots','回数')}</th><th>${t('Frequency','頻度')}</th><th>${t('Used','採用')}</th></tr></thead><tbody>${rows}</tbody></table></div>`;
  }
  function present(r){
    const sqd=!!r.runs,id=sqd?'sqd':'vqe',file=sqd?state.m.name+'-sqd':'H2-vqe-shots';
    const context=sqd?`${r.basisSet.toUpperCase()} · CAS(${r.space.electrons},${r.space.orbitals}) · ${r.space.qubits} qubits`:
      `H₂ · STO-3G · ${num(r.distance,4)} Å`;
    let extra;
    if(sqd){
      extra=metric(t('Mean across batches','バッチ平均'),num(r.meanEnergy,10),'Ha')+
        metric(t('Sample standard deviation','標本標準偏差'),num(r.standardDeviation,8),'Ha')+
        '<p>'+t('The exact value is for this active space. Each batch reuses the same prepared state and draws fresh shots. The bitstrings show β then α occupations, with orbital 1 on the right of each block.',
          '厳密値はこの活性空間の中での値です。同じ状態から各バッチで独立に測定します。ビット列は左が β、右が α で、各ブロックの右端が第 1 軌道です。')+'</p>'+
        select(t('Batch','バッチ'),'sqdBatch',Object.fromEntries(r.runs.map((x,i)=>[i,'#'+(i+1)+'　'+num(x.energy,9)+' Ha'])))+
        '<div id="sqdCounts"></div>';
    }else{
      extra=metric(t('Measurement standard error','測定の標準誤差'),num(r.standardError,8),'Ha')+
        metric(t('Ideal energy at final angle','最終角度での理想値'),num(r.idealAtTheta,10),'Ha')+
        metric('θ',num(r.theta,7),'rad')+metric(t('Total shots','総ショット数'),r.totalShots)+
        '<div class="tableWrap"><table><thead><tr><th>'+t('Final basis','最終測定の基底')+'</th><th>0</th><th>1</th></tr></thead><tbody>'+
        ['x','z'].map(a=>`<tr><td>${a.toUpperCase()}</td><td>${r.counts[a][0]}</td><td>${r.counts[a][1]}</td></tr>`).join('')+'</tbody></table></div>'+
        '<p>'+t('Finite-shot estimates can fall below the exact ground energy. The standard error covers final measurement noise only.',
          '有限回の測定では推定値が厳密な基底状態エネルギーを下回ることがあります。標準誤差は最終測定のばらつきだけを表します。')+'</p>';
    }
    show(id.toUpperCase()+' · '+(r.measurements?t('External counts','外部測定結果'):t('Simulation results','シミュレーション結果')),'',
      `<div id="sqdResult"><span class="pill">${context}</span><p>${countsLabel(r.twoQubitGates,r.measurements)}</p>`+
      metric(sqd?t('Best sampled energy','最良のサンプルエネルギー'):t('Measured energy','測定エネルギー'),num(r.energy,10),'Ha')+
      metric('RHF',num(r.hfEnergy,10),'Ha')+metric(sqd?t('Exact active-space energy','活性空間の厳密値'):t('Exact H₂ energy','H₂ の厳密値'),num(r.exactEnergy,10),'Ha')+
      metric('ΔE',num((r.energy-r.exactEnergy)*1000,6),'mHa')+'</div>'+
      '<h3>'+(showCounts(r)?t('Non-reference shots by batch','バッチごとの参照配置以外のショット数'):sqd?t('Independent batches','バッチごとの結果'):t('Parameter updates','パラメーター更新'))+'</h3>'+plot(r)+extra+
      bar(button('JSON',t('Results JSON','結果 JSON'))+button('CSV',t('Data CSV','数値 CSV'))+button('Again',t('Edit settings','条件を変更'),'btn primary')),true);
    if(sqd){
      const picker=$('#sqdBatch');
      picker.onchange=()=>histogram(r,+picker.value);
      picker.value=String(r.runs.findIndex(x=>x.energy===r.energy));picker.onchange();
    }
    $('#sqdAgain').onclick=configure;
    $('#sqdJSON').onclick=()=>download(file+'.json',JSON.stringify(r),'application/json');
    $('#sqdCSV').onclick=()=>{
      const lines=sqd?['batch,energy_Ha,bitstring_beta_alpha,count,selected',...r.runs.flatMap((run,k)=>
        Object.entries(run.counts).map(([word,n])=>[k+1,run.energy,word,n,run.selected.includes(word)].join(',')))]:
        ['step,theta_rad,energy_Ha,plus_Ha,minus_Ha,gradient_Ha_per_rad',...r.history.map((v,i)=>
          [i,v.theta,v.energy,v.plus,v.minus,v.gradient].join(',')),[r.steps,r.theta,r.energy,'','',''].join(',')];
      download(file+'.csv',lines.join('\r\n'),'text/csv');
    };
  }
  // Ordinary editable AS-SQD calculation. Coaching only decorates controls
  // and never provides orbitals, integrals, measurements or curve values.
  function activePlot(result){
    const scan=!!result.settings.scan;
    const rows=scan?result.rows:result.rows[0].history.map(x=>({...x,r:x.step,exactEnergy:result.rows[0].exactEnergy}));
    const xs=rows.map(x=>x.r),ys=rows.flatMap(x=>[x.energy,x.exactEnergy]);
    const lo=Math.min(...ys),hi=Math.max(...ys),first=xs[0];
    const X=x=>105+404*(x-first)/(xs.at(-1)-first||1),Y=y=>170-130*(y-lo)/(hi-lo||1);
    const series=(key,color,stroke)=>`<path d="M${rows.map(x=>X(x.r)+','+Y(x[key])).join('L')}" fill="none" stroke="${color}" stroke-width="2.3" stroke-dasharray="${stroke}"/>`+
      rows.map(x=>`<circle cx="${X(x.r)}" cy="${Y(x[key])}" r="3.3" fill="${color}"/>`).join('');
    const label=scan?t('Distance (Å)','距離（Å）'):t('Selection round','追加した回数');
    return `<svg viewBox="0 0 535 226" role="img" aria-label="${label} · AS-SQD / CASCI" xmlns="http://www.w3.org/2000/svg" font-family="Arial,sans-serif" font-size="15">
      <rect width="535" height="226" fill="white"/><text x="15" y="19">E / Ha</text>
      <text x="107" y="19" fill="#1b55ad">● AS-SQD</text><text x="251" y="19" fill="#1b8269">┄ CASCI</text>
      ${(hi===lo?[0]:[0,.5,1]).map(p=>`<text x="89" y="${175-p*130}" text-anchor="end">${(lo+p*(hi-lo)).toFixed(4)}</text><path d="M97 ${170-p*130}h413" stroke="#d7dce0"/>`).join('')}
      ${rows.filter((_,i)=>i%Math.ceil(rows.length/6)===0).map(x=>`<text x="${X(x.r)}" y="196" text-anchor="middle">${scan?x.r.toFixed(2):x.r}</text>`).join('')}
      <text x="303" y="219" text-anchor="middle">${label}</text>
      ${series('exactEnergy','#1b8269','6 4')}${series('energy','#1b55ad','none')}
    </svg>`;
  }
  function openActive(m,guide=null,saved=null,registered=null,resume={}){
    const sim=globalThis.NitrogenCircuit,syntax=globalThis.ENExpression;
    const preset=saved?.settings||resume.settings,previous=preset?.design;
    const atoms=structuredClone(m.atoms),labels=Object.fromEntries(atoms.map((a,i)=>[i,(i+1)+' · '+a.el]));
    const molecule={atoms,charge:m.charge||0,multiplicity:m.multiplicity||1};
    const formula=Molecule.formula(atoms),diatomic=atoms.length===2;
    const n2=diatomic&&atoms.every(a=>a.el==='N')&&!molecule.charge&&molecule.multiplicity===1;
    const dist=atoms.length>=2?Molecule.distance(...atoms):1;
    const methods={LUCJ:'LUCJ',UCCSD:'UCCSD',PairUCCD:'Pair UCCD',HEA:'HEA',RealAmplitudes:'RealAmplitudes',EfficientSU2:'EfficientSU2',HF:'HF'};
    const title='AS-SQD';
    const control=(id,label,x)=>field(label,id,x,'number','step="any"');
    const pair=t('Move a pair','電子ペアを移す');
    const electronPairs=Molecule.electrons(molecule)/2,frozenDefault=Math.max(0,Math.floor(electronPairs)-5);
    const rootId='molecularSQD';
    show(title,'',`<section id="${rootId}" translate="no">
      <p><b>${esc(formula)}</b> · ${t('Compute orbitals and integrals for your structure, measure a circuit, then improve the energy by adding electron arrangements.', '今開いている分子の電子軌道と積分を計算します。回路で電子の並びを測定し、見逃した並びを加えてエネルギーを求めます。')}</p>
      <fieldset>
      <div class="asGrid">
        ${select(t('Basis set','基底関数'),'asBasis',{'sto-3g':'STO-3G','3-21g':'3-21G','6-31g':'6-31G'})}
        ${select(t('Circuit','回路'),'n2Ansatz',methods)}
      </div>
      <output id="asSpace"></output>
      <details id="asSettings"><summary>${t('Orbitals, circuit design & import','軌道・回路設計・読み込み')}</summary>
        <div class="asGrid">
          ${control('asOccupied',t('Occupied · 0 auto','占有軌道 · 0で自動'),preset?.occupied??0)}
          ${control('asVirtual',t('Virtual · 0 auto','空軌道 · 0で自動'),preset?.virtual??0)}
          ${control('asLayers',t('Layers','層数'),previous?.layers??1)}
          ${control('asScale',t('Amplitude scale','混ぜる強さ'),previous?.scale??1)}
          ${control('asPhase',t('LUCJ phase (rad)','LUCJ 位相 (rad)'),previous?.phase??1.55)}
          ${control('asSingles',t('Singles (rad)','一電子励起 (rad)'),previous?.singles??0)}
        </div>
        <label>${t('Import circuit · OpenQASM 2 or Aether JSON','回路を読み込む · OpenQASM 2 または Aether JSON')}<input id="asLoad" type="file" accept=".json,.qasm,.txt"></label>
        <div id="asParams" class="asGrid"></div>
        <p id="asSpin"></p>
        <label>${t('Extra fermionic gates · S, D, J','追加するゲート · S、D、J')}<textarea dir="ltr" id="asCustom" rows="2" spellcheck="false">${esc(previous?.custom||'')}</textarea></label>
        <button class="btn" id="asPair">${pair}</button>
      </details>
      <label class="check"><input type="checkbox" id="n2Compress" ${previous?.compress?'checked':''}>${t('Compress sampling circuit','測定用の回路を圧縮する')}</label>
      <div class="asGrid">
        ${control('asShots',t('Measurements','量子測定回数'),preset?.shots??4096)}
        ${control('asSeed',t('Random seed','乱数の種'),preset?.seed??42)}
      </div>
      <label class="check" ${atoms.length<2?'hidden':''}><input type="checkbox" id="asScan" ${preset?preset.scan?'checked':'':n2?'checked':''}>${t('Scan a distance · PES','距離を変えてエネルギー曲線を描く')}</label>
      <div id="asRange" hidden>
        <div class="asGrid">
          ${select(t('Fixed atom','固定する原子'),'asFixed',labels)}${select(t('Moving atom','動かす原子'),'asMoving',labels)}
          ${control('asFrom',t('Start (Å)','はじめ（Å）'),preset?.scan?.from??(n2 ? .9 :Math.max(.3,+(.8*dist).toFixed(3))))}
          ${control('asTo',t('End (Å)','おわり（Å）'),preset?.scan?.to??(n2?2.1:+(1.3*dist).toFixed(3)))}
          ${control('asPoints',t('Points','計算点'),preset?.scan?.points??9)}
        </div>
        <p>${t('Only the moving atom slides along the original line. Other atoms stay fixed.','選んだ原子だけを2点を結ぶ線に沿って動かし、他の原子は固定します。')}</p>
      </div>
      <details id="asSelection"><summary>${t('Acquisition function · TeX','獲得関数 · 電子の並びを選ぶ式')}</summary>
        <div class="asGrid">
          ${control('asInitial',t('Measured states to keep','最初に残す並びの数'),preset?.initial??4)}
          ${control('asBatch',t('Add per round','1回に加える数'),preset?.batch??4)}
          ${control('asSteps',t('Rounds','追加する回数'),preset?.steps??5)}
        </div>
        <p>${t('V is the coupling. E is the current energy and D the candidate energy. Larger scores come first.','V はつながりの強さ、E は現在のエネルギー、D は候補のエネルギーです。式の値が大きい順に加えます。')}</p>
        ${field(t('Score · TeX','評価式 · TeX'),'n2Tex',preset?.tex??syntax.standard)}
        <div class="row"><button class="btn" id="asEN">${t('EN · standard','EN · 標準式')}</button><button class="btn" id="asSquare">V²</button></div>
        <div id="asMath" dir="ltr"></div>
      </details>
      ${deviceUI('as')}
      <details id="asHybrid">
        <summary>${t('Quantum + HPC · Python','量子・HPC 連携 · Python')}</summary>
        <p>${t('Export this geometry, basis, distance scan and shot count. The Python workflow uses its own pair circuit and EN selection. No upload or submission on download.','分子構造・基底関数・距離走査・測定回数を引き継ぎます。Python版は専用の電子対回路とEN選択を使います。保存時に外部への送信や計算の投入はありません。')}</p>
        <div class="asGrid">
          ${control('asHybridFreeze',t('Frozen occupied orbitals','凍結する占有軌道数'),frozenDefault)}
          ${control('asHybridN',t('Active orbitals','活性軌道数'),Math.min(8,(electronPairs-frozenDefault)*2))}
        </div>
        <p>${t('Neutral singlets · up to 10 active orbitals and 20,000 configurations. Run locally with Aer, optionally use IBM calibration or import measurements, then solve locally or on ROQUO. See README.md.','中性一重項、活性軌道10個・配置数20,000まで。Aerで模擬測定し、手元かROQUOで解析します。IBMの校正情報や手持ちの測定結果も使えます。手順はREADME.mdにあります。')}</p>
        <button class="btn" type="button" id="asHybridZip">${t('Save hybrid kit · ZIP','連携キットを保存 · ZIP')}</button>
      </details>
      <output id="asError" role="alert"></output>
      <button class="btn primary" id="asGo">${t('Run AS-SQD','AS-SQD を実行')}</button>
      </fieldset>
      <output id="asLive" role="status"></output>
      <div id="asResult"></div>
      <p>${t('In-app solver · RHF singlets · up to 24 atomic basis functions and six active orbitals. The reference includes every configuration in the same spin-count sector of this active space.','画面内での計算はRHF 一重項、原子基底関数24個、活性軌道6個まで。比較対象は同じ活性空間で電子数とスピンの内訳をそろえた全配置の計算です。')}</p>
      <div id="asReference"></div>
    </section>`,true);
    const root=$('#'+rootId),get=id=>root.querySelector('#'+id),number=id=>get(id).valueAsNumber;
    const go=get('asGo'),family=get('n2Ansatz'),out=get('asResult'),issue=get('asError'),live=get('asLive');
    get('asReference').append(globalThis.lessonSources('assqd'));
    get('asBasis').value=preset?.basisSet||(['sto-3g','3-21g','6-31g'].includes(m.basisSet)?m.basisSet:'sto-3g');
    get('asFixed').value=preset?.scan?.fixed??0;
    get('asMoving').value=preset?.scan?.moving??1;
    const circuits=new Map(sim.list().map(x=>['ext/'+x.id,x]));
    if(previous?.source)circuits.set(previous.ansatz,previous.source);
    for(const [key,c] of circuits)family.add(new Option(c.name+' · '+c.qubits+'q',key));
    family.value=registered||(previous?.ansatz&&previous.ansatz!=='EN'?previous.ansatz:'LUCJ');
    if(preset?.hardware)get('asDevice').value='hardware';
    const destination=device('as',go,t('Run AS-SQD','AS-SQD を実行'));
    function matchWidth(){
      const target=circuits.get(family.value)?.qubits/2;
      if(!Number.isInteger(target)||target<2||target>6)return;
      // Keep as many occupied orbitals as possible for a smaller circuit.
      // Show the chosen counts in editable fields. Mismatches remain visible.
      try{
        const s=SQD.activeSpace({...molecule,basisSet:get('asBasis').value});
        if(target>s.orbitals||target===number('asOccupied')+number('asVirtual'))return;
        const o=Math.min(s.occupied,target-1);
        get('asOccupied').value=o;get('asVirtual').value=target-o;
      }catch{/* refresh reports unsupported molecules and incompatible widths */}
    }
    if(registered){get('asSettings').open=true;matchWidth()}
    function parameters(){
      const c=circuits.get(family.value);
      get('asParams').innerHTML=Object.entries(c?.parameters||{}).map(([name,val])=>control('asP_'+name,name,previous?.ansatz===family.value?previous.parameters?.[name]??val:val)).join('');
    }
    parameters();
    function settings(){
      const source=circuits.get(family.value),parameters=Object.fromEntries(Object.keys(source?.parameters||{}).map(name=>[name,number('asP_'+name)]));
      return {...molecule,shots:number('asShots'),seed:number('asSeed'),basisSet:get('asBasis').value,
        occupied:number('asOccupied'),virtual:number('asVirtual'),steps:number('asSteps'),batch:number('asBatch'),initial:number('asInitial'),tex:get('n2Tex').value,
        design:{ansatz:family.value,layers:number('asLayers'),scale:number('asScale'),phase:number('asPhase'),singles:number('asSingles'),custom:get('asCustom').value,
          compress:get('n2Compress').checked,source,parameters},
        scan:get('asScan').checked?{fixed:+get('asFixed').value,moving:+get('asMoving').value,from:number('asFrom'),to:number('asTo'),points:number('asPoints')}:null};
    }
    get('asHybridZip').onclick=()=>{
      issue.textContent='';
      try{
        const p=settings(),frozen=number('asHybridFreeze'),orbitals=number('asHybridN'),pairs=electronPairs-frozen;
        const {fixed=0,moving=1,from,to,points=1}=p.scan||{};
        if(p.charge||p.multiplicity!==1||!Number.isInteger(electronPairs)||!atoms[fixed]||!atoms[moving])
          throw Error(t('Use a neutral singlet with at least two atoms.','原子が2つ以上の中性一重項を選んでください。'));
        if(!Number.isSafeInteger(frozen)||frozen<0||!Number.isSafeInteger(orbitals)||pairs<1||pairs>=orbitals||orbitals>10)
          throw Error(t('Check the frozen and active orbitals. Leave at least one virtual orbital.','凍結数と活性軌道数を確認し、空軌道を1つ以上含めてください。'));
        let dim=1;
        for(let i=1;i<=pairs;i++)dim=dim*(orbitals-i+1)/i;
        if(dim*dim>20000)throw Error(t('More than 20,000 configurations. Reduce the active space.','配置が20,000を超えます。活性空間を小さくしてください。'));
        const length=Molecule.distance(atoms[fixed],atoms[moving]);
        if(!(length>1e-6)||!Number.isSafeInteger(points)||points>10000||p.scan&&
           (points<2||!(from>0&&from<100&&to>0&&to<100)||from===to))
          throw Error(t('Check the scan atoms, distances and point count (2–10,000).','原子・距離・点数（2～10,000）を確認してください。'));
        if(!Number.isSafeInteger(p.shots)||p.shots<1||p.shots>1000000)
          throw Error(t('Use 1–1,000,000 shots.','測定回数は1～1,000,000で指定してください。'));
        const distances=p.scan?Array.from({length:points},(_,i)=>from+(to-from)*i/(points-1)):[length];
        const job={format:'aether.hybrid.v1',atoms:atoms.map(({el,x,y,z})=>({el,x,y,z})),fixed,moving,
                   basis:p.basisSet,distances,shots:p.shots,frozen,orbitals};
        const z=FrameExport.archive();
        for(const [k,v] of Object.entries(hybridFiles))z.add(k,v);
        z.add('input.json',JSON.stringify(job,null,2));
        download('Aether-hybrid.zip',z.finish('application/zip'));
      }catch(e){issue.textContent=e.message}
    };
    function refresh(){
      issue.textContent='';live.textContent='';go.disabled=true;out.replaceChildren();
      get('asRange').hidden=!get('asScan').checked;
      get('asLayers').parentElement.hidden=!['HEA','RealAmplitudes','EfficientSU2','UCCSD','PairUCCD','LUCJ'].includes(family.value);
      get('asPhase').parentElement.hidden=family.value!=='LUCJ';
      get('asSingles').parentElement.hidden=family.value!=='UCCSD';
      get('asScale').parentElement.hidden=family.value==='HF'||circuits.has(family.value);
      get('asSpace').textContent='';get('asSpin').textContent='';get('asMath').replaceChildren();
      try{
        const cfg=settings(),s=SQD.activeSpace(cfg),o=s.occupied,m=s.orbitals;
        get('asSpace').textContent='CAS('+s.electrons+', '+m+') · '+s.qubits+t(' spin orbitals · ',' スピン軌道 · ')+s.dimension+t(' configurations',' 通りの電子配置');
        get('asSpin').textContent='α 0–'+(m-1)+' / β '+m+'–'+(2*m-1)+' · S i a θ / D i j a b θ / J i j θ';
        get('asPair').onclick=()=>{get('asCustom').value+=(cfg.design.custom?'\n':'')+'D '+[o-1,o-1+m,o,o+m,'-0.12'].join(' ');refresh()};
        if(cfg.design.source&&cfg.design.source.qubits!==s.qubits)throw Error(t('Circuit width must equal ','回路の量子ビット数を合わせてください。必要数 ')+s.qubits);
        sim.parse(cfg.design.custom,m);
        try{get('asMath').innerHTML=syntax.parse(cfg.tex).math}
        catch{throw Error(t('Check the selection formula.','選択式を確認してください。'))}
        go.disabled=false;
      }catch(e){issue.textContent=e.message}
    }
    family.importCircuit=(s)=>{
      const def=sim.validate(s.trim().startsWith('{')?JSON.parse(s):sim.fromQasm(s));
      const key='ext/'+def.id;
      if(!circuits.has(key))family.add(new Option(def.name+' · '+def.qubits+'q',key));
      circuits.set(key,def);family.value=key;matchWidth();parameters();refresh();
    };
    get('asLoad').onchange=async e=>{
      const file=e.target.files[0];if(!file)return;
      try{
        family.importCircuit(await file.text());
      }catch(e){issue.textContent=e.message}
      finally{e.target.value=''}
    };
    get('asEN').onclick=()=>{get('n2Tex').value=syntax.standard;refresh()};
    get('asSquare').onclick=()=>{get('n2Tex').value='V^2';refresh()};
    family.oninput=()=>{matchWidth();parameters()};
    root.querySelector('fieldset').addEventListener('input',refresh);
    refresh();
    const guided=()=>guide?.live()&&root.isConnected&&panel.open;
    const ask=(id,msg,index,done,event='click')=>guide.requireAction(get(id),msg,index,8,done,{event,chapter:'AS-SQD'});
    const note=(id,msg,index,next)=>guide.cue(get(id),msg,index,8,next,null,null,null,null,'AS-SQD');
    let stage=resume.stage||0;
    function promptRun(second){
      stage=second?2:1;
      ask('asGo',second?t('Run again with the new rule. Keep the seed and measurements fixed.','同じ乱数と測定回数で、式を変えてもう一度計算します。'):
        t('Run the circuit. Aether rebuilds the electronic problem from your structure at each point.','計算を実行します。距離ごとに電子の状態を計算し、回路を使って電子の並びを測ります。'),second?7:4,()=>{});
    }
    function coach(r,best){
      if(stage===1){
        const desc=r.settings.scan?t('The lowest sampled point is '+best.r.toFixed(3)+' Å. Read the distance along the bottom axis.','調べた点の中でエネルギーが一番低い距離は '+best.r.toFixed(3)+' Å です。図の下に距離が書いてあります。'):
          t('The curve shows how the energy changes as we add configurations.','電子の並びを加えるたびにエネルギーがどれだけ変わったかを示します。');
        note('asPlot',desc,5,()=>{
          get('asSelection').open=true;
          ask('asSquare',t('Try V². This rule only uses how strongly a candidate couples to the current state.','「V²」を選びます。電子の並びを、今の状態とのつながりの強さだけで選ぶ式です。'),6,()=>promptRun(true));
        });
      }else if(stage===2){
        stage=0;
        const mean=x=>(1000*x).toFixed(5)+' mHa';
        const conclude=()=>globalThis.showLessonConclusion('assqd',{conclusion:()=>({
          value:r.settings.scan?best.r.toFixed(3)+' Å':mean(r.meanError),
          message:(r.settings.scan?t('Lowest energy among the distances you tested. ','調べた距離の中で最もエネルギーが低い位置です。'):'')+
            t('Mean deviation · standard ','平均のずれ　標準式 ')+mean(r.standardError)+t(' · your rule ','　今の式 ')+mean(r.meanError),
          detail:t('Compared with all configurations in your active space. The molecule, basis, circuit and sample size affect the result.',
            '選んだ軌道内の全配置と比べました。分子・基底・回路・量子測定回数で結果は変わります。')
        })},compare,guide.done);
        const compare=()=>note('asCompare',t('Smaller means closer to all configurations. Change the molecule in Structure, then use the same Calculate command.','数値が小さいほど全配置の計算に近い結果です。「構造」で別の分子を描けば同じ「計算」メニューで試せます。'),8,conclude);
        compare();
      }
    }
    function render(r){
      const rows=r.rows,mean=x=>(1000*x).toFixed(5)+' mHa',best=rows.reduce((a,b)=>b.energy<a.energy?b:a);
      const path=!!r.settings.scan,base=formula+'-AS-SQD';
      out.innerHTML=`<div class="asGrid" id="asCompare">
        <div class="asPair">${t('Mean deviation · standard','平均のずれ · 標準式')}<strong>${mean(r.standardError)}</strong></div>
        <div class="asPair">${t('Mean deviation · current','平均のずれ · 今の式')}<strong>${mean(r.meanError)}</strong></div>
        </div>
        <div id="asPlot">${activePlot(r)}</div>
        ${path?select(t('Inspect a point (Å)','数値を見る距離（Å）'),'asSelected',Object.fromEntries(rows.map((x,i)=>[i,x.r.toFixed(5)]))):''}
        <output id="asPoint"></output>
        <div class="row"><button class="btn" id="asJSON">JSON</button><button class="btn" id="asCSV">CSV</button><button class="btn" id="asQASM">${t('Sampling circuit','測定回路')} · QASM</button></div>`;
      function inspect(idx){
        const x=rows[idx];
        get('asPoint').textContent='RHF '+x.hf.toFixed(9)+' Ha · SQD '+x.plain.toFixed(9)+' Ha · AS-SQD '+x.energy.toFixed(9)+' Ha · CASCI '+x.exactEnergy.toFixed(9)+' Ha · '+
          t('Sampling gates ','測定用ゲート数 ')+x.rawGates+' → '+x.gates+' · '+x.samplingQubits+t(' sampling qubits · ',' 測定用量子ビット · ')+
          countsLabel(x.rawTwoQubitGates+' → '+x.twoQubitGates,r.settings.hardware,idx)+' · '+
          (r.settings.hardware?t('External counts · rejected ','外部測定 · 除外 ')+x.rejected+' · ':'')+
          t('Retained probability ','指定電子数の確率 ')+(100*x.retained).toPrecision(5)+'%';
        get('asQASM').onclick=()=>download(base+'-'+idx+'.qasm',x.qasm);
      }
      if(path){get('asSelected').value=rows.indexOf(best);get('asSelected').onchange=e=>inspect(+e.target.value)}
      inspect(rows.indexOf(best));
      get('asJSON').onclick=()=>download(base+'.json',JSON.stringify(r,null,2),'application/json');
      get('asCSV').onclick=()=>download(base+'.csv',['distance_A,RHF_Ha,SQD_Ha,AS_SQD_Ha,standard_Ha,full_sector_Ha,deviation_Ha,two_qubit_before,two_qubit_after,rejected_shots',
        ...rows.map(x=>[x.r,x.hf,x.plain,x.energy,x.standard,x.exactEnergy,x.error,x.rawTwoQubitGates,x.twoQubitGates,x.rejected].join(','))].join('\r\n'),'text/csv');
      if(guide?.live()&&root.isConnected)coach(r,best);
      else if(panel.open&&root.isConnected)out.scrollIntoView({block:'nearest'});
    }
    go.onclick=async()=>{
      if(go.disabled)return;
      const activeSqd=settings(),controls=root.querySelector('fieldset');
      controls.disabled=true;out.replaceChildren();issue.textContent='';live.textContent='RHF…';
      let worker,cancel;
      try{
        activeSqd.hardware=await destination.read();
        const resume={stage,settings:activeSqd};
        const present=(value,error)=>openActive({...molecule,name:formula},guide?.live()?guide:null,value,null,{...resume,error});
        await TaskDesk.submit({title,level:[activeSqd.basisSet,activeSqd.design.ansatz,activeSqd.shots+' shots'].join(' · '),
          stages:['RHF',t('Sample','量子測定'),'AS-SQD'],
          summary:r=>r.circuits?r.circuits.length+' × OpenQASM':r.rows.length+' × '+activeSqd.shots+' · '+t('Mean deviation','平均のずれ')+' '+(r.meanError*1000).toFixed(5)+' mHa',
          compute:report=>new Promise((resolve,reject)=>{
            cancel=()=>reject(new DOMException('Stopped','AbortError'));
            worker=new Worker(workerURL);
            worker.onmessage=({data})=>{
              if(data.error)return reject(Error(data.error));
              if(data.result)return resolve(data.result);
              if(data.progress){
                const {stage,done,total}=data.progress;
                live.textContent=stage+' · '+done+' / '+total;report(stage,done,total);
              }
            };
            worker.onerror=e=>reject(Error(e.message));
            worker.postMessage({activeSqd});
          }),stop:()=>cancel?.(),present,configure:error=>present(null,error)});
      }catch(e){issue.textContent=e.message;live.textContent=''}
      finally{worker?.terminate();controls.disabled=false}
    };
    if(saved?.circuits){handoff(out,saved);if(guided())promptRun(stage===2);return}
    if(saved){render(saved);return}
    if(resume.error){
      issue.textContent=resume.error;
      if(guided())promptRun(stage===2);
      return;
    }
    if(guided())ask('n2Ansatz',t('Choose UCCSD or HEA. UCCSD uses a chemistry model of one- and two-electron excitations. HEA combines operations that run well on quantum hardware.','化学の理論から電子が1個、2個と移る様子を組み立てる UCCSD か、量子コンピュータが得意な操作を組み合わせる HEA を選びます。'),1,
      ()=>ask('n2Compress',t('Compress the measurement circuit. We check that this preserves its probabilities.','測定回路の圧縮にチェックを入れます。測定の確率が変わらないことも確認します。'),2,
        ()=>note('asRange',t('Keep this range or change its endpoints. Only one atom moves. Compare energies at several distances.','距離の範囲は変更できます。片方の原子を動かし、距離とエネルギーの関係を調べます。'),3,()=>promptRun(false))),'change');
  }
  globalThis.MolecularSQD=Object.freeze({open:openActive});
  actions.sqd=configure;
})();
