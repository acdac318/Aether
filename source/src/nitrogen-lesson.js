;(function(){
'use strict';
const en=globalThis.ENExpression;
const palette={main:'#1762ce',ref:'#008474',muted:'#738097',accent:'#bf266c'};
const pointLabel=x=>x.toFixed(2)+' Å';
function setup(options){
  const {card,ja,panel}=options,t=(a,b)=>ja?b:a;
  if(globalThis.assqdLegacy){
    const legacy=globalThis.tutorialKernel(options,true);
    const back=document.createElement('button');
    back.type='button';back.textContent=t('Back to nitrogen','窒素の実験に戻る');
    back.onclick=()=>{globalThis.assqdLegacy=false;globalThis.restartSqdLesson()};
    card.querySelector('#tutorialResult').append(back);
    return legacy;
  }
  const main=document.createElement('section');
  main.id='tutorialResult';main.className='n2Lesson';
  main.innerHTML=String.raw`
  <header><h3>${t('N₂ · Distance and energy','窒素分子 N₂ · 間隔とエネルギー')}</h3>
  <small>${t('A computer simulation of N₂ · 20 distances','窒素分子 N₂ のシミュレーション · 20通りの距離')}</small></header>
  <div class="n2Strip"><svg viewBox="0 0 310 96" role="img" aria-label="${t('Distance between two nitrogen atoms','窒素原子2つの間隔')}">
  <defs><radialGradient id="n2a" cx="30%" cy="24%" r="82%"><stop stop-color="#98bdff"/><stop offset=".5" stop-color="#416ccc"/><stop offset="1" stop-color="#163c8e"/></radialGradient></defs>
  <line id="n2Bar" y1="68" y2="68" stroke="#8ba6cc" stroke-width="2" stroke-dasharray="4 3"/>
  ${[0,1].map(i=>`<g id="n2Atom${i}"><path d="M0 49V76" stroke="#7793c2" stroke-width="1.6"/><circle cy="33" r="26" fill="url(#n2a)"/><text y="40" text-anchor="middle" fill="white" font-size="21" font-weight="600">N</text></g>`).join('')}</svg>
  <div><small>${t('Distance','原子の間隔')}</small><b id="n2Dist"></b></div></div>
  <input id="n2Distance" aria-label="${t('Distance','原子の間隔')}" type="range" dir="ltr" min="0" max="19" step="1" value="6">
  <details id="n2Circuit"><summary>${t('Design the quantum circuit','量子回路を設計する')}</summary>
    
    <label>${t('State preparation','電子の並びの作り方')}
      <select id="n2Ansatz" dir="ltr">
        <option value="EN">${t('First-order estimate','一次摂動（標準）')}</option>
        <option value="LUCJ">LUCJ</option><option value="UCCSD">UCCSD</option>
        <option value="PairUCCD">Pair UCCD</option><option>HEA</option><option>RealAmplitudes</option><option>EfficientSU2</option><option value="HF">${t('Hartree–Fock + custom gates','Hartree–Fock ＋ 自作ゲート')}</option>
      </select>
    </label>
    <div class="n2Controls">
      <button id="n2Import" type="button">${t('Import JSON / QASM…','JSON・QASMを読み込む…')}</button>
      <input id="n2File" type="file" accept=".json,.qasm,.qasm2,application/json,text/x-qasm" hidden>
      <button id="n2Export" type="button">${t('Save template','ひな形を保存')}</button>
      <button id="n2ExportQasm" type="button">${t('Input gates · QASM','入力ゲート · QASM')}</button>
      <button id="n2Forget" type="button" hidden>${t('Remove from list','一覧から外す')}</button>
    </div>
    <div id="n2ImportStatus" role="status"></div>
    <div class="n2Controls" id="n2Params"></div>
    <details id="n2Ops" hidden><summary>${t('Inspect the input circuit','入力回路のゲートを見る')}</summary>
      <div id="n2Wires" dir="ltr" style="overflow:auto;background:white" tabindex="0"></div>
      <small>${t('Each line is one spin orbital. The diagram below the compression control shows the separate circuit used to sample the selected sector.','横線1本が電子の席です。圧縮ボタンの下には対称性で絞った並びを測定する別の回路を表示します。')}</small>
    </details>
    <p id="n2Explain"></p>
    <div class="n2Controls">
      <label>${t('Mixing strength','混ぜる強さ')}<input type="number" id="n2Scale" step="any" value="1"></label>
      <label><span id="n2LayerText"></span><input type="number" id="n2Layers" min="1" step="1" value="1"></label>
      <label>${t('Local phase (rad)','局所位相 (rad)')}<input type="number" id="n2Phase" step="any" value="1.55"></label>
      <label>${t('Singles scale (rad)','一電子励起 (rad)')}<input type="number" id="n2Singles" step="any" value="0"></label>
    </div>
    <section id="n2Composer">
      
      <b>${t('Move an electron pair','電子のペアを移す')}</b>
      <p>${t('Choose a filled seat on the left and a free one on the right. The angle sets how strongly they mix.','左の席と右の空席を一つずつ選びます。角度で、別の並びが現れる確率を変えます。')}</p>
      <div class="rail" dir="ltr">${Array.from({length:6},(_,i)=>`<button type="button" data-seat="${i}" aria-pressed="${i===0||i===3}">${i<3?'●':'○'} ${i+1}</button>`).join('')}</div>
      <div class="n2Controls">
        <label>${t('Angle · rad','角度 · rad')}<input id="n2Theta" type="number" step="any" value="-0.12"></label>
        <button id="n2Add" type="button"></button>
      </div>
      <div id="n2OpList" dir="ltr"></div>
      <small id="n2OpStatus" role="status"></small>
    </section>
    <details id="n2Gates"><summary>${t('Add your own gates','ゲートを自分で追加')}</summary>
      <p>${t('Number positions 0–5 for spin α and 6–11 for β. Type operations in order. All angles use radians.','電子の席は α が0〜5、β が6〜11です。1行に操作を1つずつ書きます。角度はラジアンです。')}</p>
      <small dir="ltr">S 0 3 0.2　${t('mix two positions','2席を混ぜる')}<br>D 0 6 3 9 -0.4　${t('move a pair','2個まとめて動かす')}<br>J 0 6 1.5　${t('phase if both occupied','両方に電子がいたら位相を変える')}</small>
      <textarea id="n2Custom" dir="ltr" rows="3" spellcheck="false" placeholder="D 0 6 3 9 -0.4" aria-label="${t('Additional gates','追加ゲート')}"></textarea>
      <div class="n2Controls"><button type="button" id="n2Pair">+ D 0 6 3 9</button><button type="button" id="n2Clear">${t('Clear gates','追加分を消す')}</button></div>
    </details>
    <label class="n2CompressLabel"><input id="n2Compress" type="checkbox">${t('Compress the sampling circuit','測定用の回路を圧縮する')}</label>
    <div id="n2CircuitError" aria-live="polite"></div>
    <div id="n2GateStat" aria-live="polite"></div>
    <div id="n2GateMap" dir="ltr" tabindex="0"></div>
    <small id="n2Retained"></small>
    <small>${t('Each line is one qubit. Read left to right. RY changes the probabilities. A solid dot controls a flip ⊕. Scroll to inspect more gates.','横線1本が量子ビット1個です。左から右へ読みます。RY は確率を変える操作、黒い点と ⊕ は条件つきで反転する操作です。左右にスクロールできます。')}</small>
    <div class="n2Controls"><button type="button" id="n2Qasm">${t('Sampling · QASM','測定用 · QASM')}</button><button type="button" id="n2Plan">${t('Circuit design · JSON','回路設計 · JSON')}</button></div>
    <small>${t('The orbital operations run on this device. The diagram and QASM prepare the resulting probabilities after symmetry selection. They do not encode the original 12-mode unitary.','12席の操作はこの端末で計算します。図とQASMは対称性で絞った後の測定確率を再現する回路です。元の12席の演算全体は再現しません。')}</small>
  </details>
  <section id="n2Draws" dir="ltr" hidden></section>
  <section id="n2Growth" hidden>
    <p id="n2Used"></p>
    <div class="n2Matrix" aria-hidden="true">${Array.from({length:56},()=>'<i></i>').join('')}</div>
    <div class="n2Controls"><span class="n2Measured">${t('From measurements','測定で選ぶ')}</span><span class="n2Added">${t('Added by AS-SQD','計算で加える')}</span></div>
    <input id="n2Rounds" type="range" dir="ltr" min="0" max="5" value="0" step="1" aria-label="${t('Rounds of adding patterns','並びを加えた回数')}">
    <small id="n2RoundError"></small>
  </section>
  <div class="n2Controls"><button type="button" id="n2Run">${t('Calculate 20 points','20点を計算')}</button><button type="button" id="n2Low">${t('Find the lowest point','いちばん低い点へ')}</button></div>
  <small id="n2Source" role="status"></small>
  <div data-tut-chart dir="ltr"></div>
  <output></output>
  <div class="n2Score"></div>
  <details id="n2Editor"><summary>${t('Try a different selection rule · EN','候補の選び方を変える · EN式')}</summary>
    <p>${t('The standard rule considers how strongly each new pattern connects to the selected ones and how close their energies are.','標準式は、今の並びとの「つながりの強さ」と「エネルギーの近さ」で、次に加える並びを選びます。')}</p>
    <div class="n2Controls"><button type="button" data-form="0">${t('Standard EN','標準のEN式')}</button><button type="button" id="n2V2" data-form="1">V²</button><button type="button" data-form="2">V² / d²</button></div>
    <label for="n2Tex">${t('Score in TeX','点数の式をTeXで入力')}</label>
    <textarea id="n2Tex" rows="2" dir="ltr" maxlength="240" spellcheck="false"></textarea>
    <div class="n2Math" dir="ltr" aria-live="polite"></div><div role="alert"></div>
    <details><summary>${t('Symbols and TeX commands','式に使える文字と記号')}</summary>
    <small>${t('V measures how strongly a new arrangement connects to the current ones. E is the current energy. D is the energy of the new arrangement alone. d = |E − D|. ε = 0.000001 prevents division by zero. r is the distance in Å.','V は今の並びとのつながりの強さ、E は今のエネルギー、D は候補だけのエネルギー。差の大きさが d = |E − D| です。ゼロで割らないよう ε = 0.000001 を使います。r は原子の間隔（Å）です。')}</small>
    <small>+ − * / ^ · \frac{}{} · \sqrt{} · \max(a,b) · \min(a,b) · \ln · \exp</small></details>
    <div class="n2Controls" id="n2ShotRow"><label>${t('Quantum measurements','量子測定回数')}<select id="n2Shots"><option>32</option><option>64</option><option selected>256</option><option>1024</option></select></label>
    <label>${t('Trial','試行')}<select id="n2Trial">${Array.from({length:6},(_,i)=>`<option>${i+1}</option>`).join('')}</select></label></div>
    <div class="n2Controls"><button type="button" id="n2Apply">${t('Calculate and compare','再計算して比べる')}</button></div>
    <small id="n2Status" role="status"></small>
  </details>
  <details class="n2About"><summary>${t('What did we calculate?','計算の中身を見る')}</summary>
  <p>${t('The browser simulator runs on Web. Desktop runs Qiskit Aer locally. Up to six qubits represent 56 possible arrangements of six electrons.','Web版ではブラウザ上のシミュレーター、デスクトップの計算環境では Qiskit Aer を使います。最大6個の量子ビットの値が電子6個の並び56通りのどれかを表します。')}</p>
  <p>${t('Start with up to four common patterns. Add up to four new ones at a time, five times. Each step finds the lowest energy made by combining the chosen patterns. Only then compare to the full answer for this model.','よく出た並びを最大4個選びます。次に、新しい並びを最大4個ずつ、5回加えます。毎回、選んだ並びを組み合わせていちばん低いエネルギーを探します。最後に、この模型で全候補を使った答えと比べます。')}</p>
  <small>PySCF ${packageResources.nitrogen.pyscf} · RHF / STO-3G · CASCI(6,6) · D₂h Ag · 56 / 400 · τ = 10⁻⁴ · ε = 10⁻⁶ Ha
  <br>${t('The matrices are precomputed. LUCJ and product-form UCCSD use trial parameters without variational optimization.','行列は計算済みです。LUCJ と積公式の UCCSD では試行用のパラメータを使い、変分最適化は行いません。')}</small>
  <button type="button" id="n2Legacy">${t('Try hydrogen and spin models','水素やスピンでも試す')}</button></details>`;
  main.querySelector('.n2About').append(globalThis.lessonSources('assqd'));
  card.append(main);
  const el=q=>main.querySelector(q),input=el('#n2Tex'),display=el('.n2Math'),err=el('[role="alert"]');
  const graph=el('[data-tut-chart]'),slider=el('#n2Distance'),stat=el('#n2Status'),out=el('output');
  const presets=[en.standard,'V^2',String.raw`\frac{V^2}{\max(d^2,\epsilon)}`];
  input.value=en.standard;
  const points=packageResources.nitrogen.points;
  let index=6,data,base,used,best,timer,stage=3;
  const matrix=el('.n2Matrix'),rounds=el('#n2Rounds');
  const controls=[...main.querySelectorAll('[data-form]')];
  const unit=27.211386245981;
  const selectedRule=()=>controls.forEach(b=>b.setAttribute('aria-pressed',String(input.value===presets[+b.dataset.form])));
  const average=rows=>rows.reduce((s,row)=>s+row.error,0)*1000/rows.length;
  const stop=()=>{clearInterval(timer)};
  function validate(){
    selectedRule();err.textContent='';
    try{
      const syntax=en.parse(input.value);
      display.innerHTML=syntax.math;
      stat.textContent=t('Preview only. Calculate to apply the new settings.','プレビューです。再計算すると新しい条件が反映されます。');
      return syntax;
    }catch{
      display.replaceChildren();
      err.textContent=t('Check the brackets and variable names. Your last plot is unchanged.','かっこと文字を確かめてください。グラフは前の結果のままです。');
      stat.textContent='';
    }
  }
  const source=el('#n2Source'),local=!!globalThis.studyAPI?.ready(),sim=globalThis.NitrogenCircuit;
  let activeRun,waiting=false,previewKey;
  const family=()=>['HEA','RealAmplitudes','EfficientSU2'].includes(el('#n2Ansatz').value);
  const preset=el('#n2Ansatz'),params=el('#n2Params'),msg=el('#n2ImportStatus');
  let chosen=null;
  function refresh(id=preset.value){
    const select=el('#n2Ansatz');
    select.querySelectorAll('option[data-extension]').forEach(x=>x.remove());
    const all=sim.list().filter(def=>def.qubits===12);
    for(const def of all){
      const o=new Option(def.name,'ext/'+def.id);
      o.dataset.extension=def.id;select.add(o);
    }
    select.value=id;
    if(!select.value)select.value='EN';
    chosen=all.find(x=>'ext/'+x.id===select.value)||null;
    params.replaceChildren();
    if(chosen)for(const [k,v] of Object.entries(chosen.parameters)){
      const label=document.createElement('label');
      label.textContent=k;
      const f=document.createElement('input');
      f.type='number';f.step='any';f.value=v;f.dataset.name=k;
      label.append(f);params.append(label);
    }
    params.hidden=!chosen;
    el('#n2Forget').hidden=!chosen;
    el('#n2ExportQasm').hidden=el('#n2Export').hidden=!chosen&&!family();
    previewKey=null;renderCircuit();
  }
  preset.addEventListener('change',()=>refresh());
  function registryChanged(){
    if(!main.isConnected){window.removeEventListener('aether-circuits',registryChanged);return}
    refresh();
  }
  window.addEventListener('aether-circuits',registryChanged);
  el('#n2Forget').onclick=()=>{if(chosen)sim.unregister(chosen.id)};
  el('#n2Import').onclick=()=>el('#n2File').click();
  el('#n2File').onchange=async e=>{
    const f=e.target.files[0];if(!f)return;
    try{
      const text=await f.text();
      const qasm=/\.qasm2?$/i.test(f.name)||/^\s*(?:\/\/[^\n]*\n\s*)*OPENQASM/.test(text);
      let hash=2166136261;
      if(qasm)for(const ch of text)hash=Math.imul(hash^ch.codePointAt(0),16777619);
      const payload=qasm?sim.fromQasm(text,{id:'qasm-'+(hash>>>0).toString(16),name:f.name}):JSON.parse(text);
      const def=sim.validate(payload.source??payload);
      if(def.qubits!==12)throw Error(t('Select a 12-wire input circuit. Sampling QASM is for a different register.','12本の入力回路を選んでください。測定用QASMは別の回路です。'));
      let id;
      try{
        id=sim.register(def,{persist:true});
        msg.textContent=t('Saved on this device.','この端末に保存しました。');
      }catch(e){
        if(!['QuotaExceededError','SecurityError'].includes(e.name))throw e;
        id=sim.register(def);msg.textContent=t('Available in this session.','今回はセッション内のみ使えます。');
      }
      el('#n2Custom').value='';
      refresh(id);
      if(qasm)msg.textContent+=' '+t('Starts from zero. Terminal measurements use Aether’s sampling stage.','初期状態は全て0です。末尾の測定は Aether 側で行います。');
      if(payload.source&&payload.design){
        for(const node of params.querySelectorAll('input')){
          const v=payload.design.parameters?.[node.dataset.name];
          if(Number.isFinite(v))node.value=v;
        }
        el('#n2Custom').value=typeof payload.design.custom==='string'?payload.design.custom:'';
        el('#n2Compress').checked=payload.design.compress===true;
        renderCircuit();
      }
    }catch(error){msg.textContent=t('Import failed. ','読み込めません。')+error.message}
    finally{e.target.value=''}
  };
  el('#n2ExportQasm').onclick=()=>{
    try{
      const cfg=design();
      const def=chosen||sim.template(cfg.ansatz,cfg.layers,cfg.scale);
      if(cfg.custom.trim())throw Error(t('Use circuit design JSON to include additional fermionic gates.','追加ゲートを含めるには「回路設計 · JSON」を使います。'));
      const content=sim.inputQasm(def,cfg.parameters,[0,1,2,6,7,8]);
      const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([content],{type:'text/plain'}));
      a.download=def.id+'-input.qasm';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),10000);
    }catch(error){msg.textContent=error.message}
  };
  el('#n2Export').onclick=()=>{
    try{
      const cfg=design();
      const saved=sim.validate(chosen?{...chosen,parameters:cfg.parameters}:sim.template(cfg.ansatz,cfg.layers,cfg.scale));
      const a=document.createElement('a');a.href=URL.createObjectURL(new Blob([JSON.stringify(saved,null,2)],{type:'application/json'}));
      a.download=saved.id+'.json';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),10000);
    }catch(e){issue.textContent=e.message}
  };
  function sourceDiagram(source){
    const frame=el('#n2Wires');
    el('#n2Ops').hidden=!source;
    if(!source)return;
    const n=source.qubits,x=i=>50+48*i,y=i=>15+27*i,w=x(Math.max(1,source.gates.length));
    const wires=Array.from({length:n},(_,i)=>`<text x="0" y="${y(i)+4}">q${i}</text><path d="M25 ${y(i)}H${w}" stroke="#bbb"/>`);
    const blocks=source.gates.map(({op,wires},i)=>{
      const ys=wires.map(y);
      return `<path d="M${x(i)} ${Math.min(...ys)}V${Math.max(...ys)}" stroke="black"/>`+
        wires.map((j,l)=>l<wires.length-1?`<circle cx="${x(i)}" cy="${y(j)}" r="3"/>`:
        `<rect x="${x(i)-21}" y="${y(j)-11}" width="42" height="22" rx="3" fill="#222"/><text text-anchor="middle" x="${x(i)}" y="${y(j)+4}" fill="white">${op}</text>`).join('');
    });
    frame.innerHTML=`<svg role="img" aria-label="${source.id}" style="width:${w}px;height:330px;max-width:none" viewBox="0 0 ${w} 330" font-size="12" font-family="Arial" fill="#111">${wires.join('')}${blocks.join('')}</svg>`;
  }
  const design=()=>{
    const ansatz=el('#n2Ansatz').value;
    return {ansatz,parameters:Object.fromEntries([...params.querySelectorAll('input')].map(f=>[f.dataset.name,f.valueAsNumber])),scale:chosen||ansatz==='HF'?1:el('#n2Scale').valueAsNumber,
      layers:family()||['LUCJ','UCCSD','PairUCCD'].includes(ansatz)?el('#n2Layers').valueAsNumber:1,
      singles:ansatz==='UCCSD'?el('#n2Singles').valueAsNumber:0,
      phase:ansatz==='LUCJ'?el('#n2Phase').valueAsNumber:0,
      compress:el('#n2Compress').checked,custom:el('#n2Custom').value};
  };
  const signature=()=>JSON.stringify([design(),chosen]);
  const issue=el('#n2CircuitError');
  function renderCircuit(){
    const cfg=design(),a=cfg.ansatz;
    showGates();
    const id=index+signature();
    if(previewKey===id)return;
    previewKey=id;
    el('#n2Scale').parentNode.hidden=!!chosen||a==='HF';
    el('#n2Phase').parentNode.hidden=a!=='LUCJ';
    el('#n2Layers').parentNode.hidden=!family()&&!['UCCSD','LUCJ','PairUCCD'].includes(a);
    el('#n2LayerText').textContent=family()||a==='LUCJ'?t('Layers','層数'):t('Trotter steps','分割数');
    el('#n2Singles').parentNode.hidden=a!=='UCCSD';
    el('#n2Explain').textContent={
      EN:t('Estimate likely patterns from the first change in the energy matrix.','電子の並びが変わりやすいか、最初の並びとのつながりから見積もります。'),
      LUCJ:t('Mix nearby orbitals, add a phase when two electrons share one, then undo the mixing. The phase changes which patterns are likely.','電子の席を混ぜ、2個が同じ席に重なったときだけ波をずらし、混ぜ方を元に戻します。波のずれで出やすい並びが変わります。'),
      UCCSD:t('Move electrons individually or in pairs. Set the singles scale above zero to add single moves to the pair rotations.','1個ずつ、または2個まとめて電子を動かします。一電子励起を0より大きくすると、1個ずつ動かす操作も加わります。'),
      PairUCCD:t('Move opposite-spin electron pairs together.','逆向きのスピンを持つ電子2個を組にして動かします。'),
      HEA:t('Set the rotation strength and layers of a hardware-efficient circuit with a ring of CZ gates. Save the template to edit its wiring.','回路の層数と回転の強さを決めます。CZ で輪につないだ配線は、ひな形を保存して編集できます。'),
      EfficientSU2:t('RY and RZ rotations, then a chain of controlled flips. Check how much probability survives selection.','RY と RZ で回転し、隣り合う席に条件つき反転を加えます。どれくらい確率が残るか確認します。'),
      RealAmplitudes:t('Real rotations and a chain of controlled flips.','RY で回転し、隣り合う席に条件つき反転を加えます。'),
      HF:t('Start from the single reference pattern. Add gates below to change it.','最初の並び1個から始めます。「ゲートを自分で追加」で変えてみましょう。')
    }[a]||t("Imported circuit. Edit the parameters above.","読み込んだ回路です。上の数値を変えて試せます。");
    const picture=el('#n2GateMap'),summary=el('#n2GateStat'),more=el('#n2Retained');
    picture.replaceChildren();summary.textContent=more.textContent=issue.textContent='';
    if(data&&used.signature!==signature())source.textContent=t('Design changed. Calculate to update the results below.','設計を変更しました。計算すると下の結果が更新されます。');
    else if(used)describe();
    let plan;
    try{plan=sim.compile(points[index],cfg)}catch(e){issue.textContent=e.message;return}
    sourceDiagram(plan.source);
    const {gates,qubits:n}=plan.circuit;
    const x=i=>50+38*i,y=i=>15+27*i,w=x(Math.max(1,gates.length));
    const wires=Array.from({length:n},(_,i)=>`<text x="0" y="${y(i)+4}">q${i}</text><path d="M22 ${y(i)}H${w}" stroke="#777"/>`);
    const symbols=gates.map(([op,a,b],i)=>op==='ry'?
      `<g><title>RY(${b.toFixed(7)}) · q${a}</title><rect x="${x(i)-15}" y="${y(a)-11}" width="30" height="22" rx="3" fill="#222"/><text text-anchor="middle" x="${x(i)}" y="${y(a)+4}" fill="white">RY</text></g>`:
      `<g><title>CX · q${a} → q${b}</title><path d="M${x(i)} ${y(a)}V${y(b)}" stroke="black"/><circle cx="${x(i)}" cy="${y(a)}" r="4"/><circle cx="${x(i)}" cy="${y(b)}" r="8" fill="white" stroke="black"/><path d="M${x(i)-8} ${y(b)}h16m-8 -8v16" stroke="black"/></g>`);
    picture.innerHTML=`<svg role="img" aria-label="RY, CX" viewBox="0 0 ${w} 166" font-size="12" font-family="Arial" fill="#111">${wires.join('')}${symbols.join('')}</svg>`;
    summary.textContent=pointLabel(points[index].r)+' · '+n+t(' qubits · ','量子ビット · ')+(cfg.compress?plan.raw+' → ':'')+gates.length+t(' gates','ゲート');
    more.textContent=(plan.kept<.1?t('Warning · Over 90% discarded. ','注意 · 90%以上を除外しました。'):'')+t('Probability retained after particle, spin and symmetry selection ','電子数・スピン・対称性で残る確率 ')+(plan.kept*100).toFixed(2)+'% · '+t('Sampling error before shots ','測定前の確率のずれ ')+plan.error.toExponential(1);
  }
  function savePlan(qasm){
    try{
      const cfg=design(),p=points[index],v=sim.compile(p,cfg);
      const content=qasm?sim.qasm(v,p):JSON.stringify({format:'aether.n2-circuit.v1',design:cfg,source:v.source,sourceSHA256:packageResources.nitrogenAer[0].sourceSHA256,
        shots:+el('#n2Shots').value,seed:41+Number(el('#n2Trial').value),points:points.map(p=>{const plan=sim.compile(p,cfg);return {distanceA:p.r,operations:plan.ops,retained:plan.kept,labels:p.labels,sampling:plan.circuit}})},null,2);
      const a=document.createElement('a');
      a.href=URL.createObjectURL(new Blob([content],{type:qasm?'text/plain':'application/json'}));
      a.download='N2-'+cfg.ansatz+(qasm?'-'+p.r+'A.qasm':'.json');a.click();setTimeout(()=>URL.revokeObjectURL(a.href),10000);
    }catch(e){issue.textContent=e.message}
  }
  el('#n2Qasm').onclick=()=>savePlan(true);
  el('#n2Plan').onclick=()=>savePlan(false);
  el('#n2Circuit').oninput=e=>{if(e.target!==preset)renderCircuit()};
  el('#n2Pair').onclick=()=>{const f=el('#n2Custom');f.value=(f.value.trim()+'\nD 0 6 3 9 -0.4').trim();renderCircuit()};
  el('#n2Clear').onclick=()=>{el('#n2Custom').value='';renderCircuit()};
  let left=0,right=3;
  const manual=el('#n2Custom'),addGate=el('#n2Add'),theta=el('#n2Theta'),opsPanel=el('#n2OpList');
  function chooseGate(){
    for(const node of main.querySelectorAll('[data-seat]'))node.setAttribute('aria-pressed',String([left,right].includes(+node.dataset.seat)));
    addGate.textContent=t('Add ','追加 ')+(left+1)+' → '+(right+1);
    addGate.disabled=!Number.isFinite(theta.valueAsNumber)||Math.abs(theta.valueAsNumber)>100;
  }
  function showGates(){
    opsPanel.replaceChildren();
    const lines=manual.value.split(/\r?\n/);
    lines.forEach((s,i)=>{
      if(!s.trim()||s.trim().startsWith('#'))return;
      const b=document.createElement('button');b.type='button';b.textContent=s+' ×';b.title=t('Remove this operation','この操作を取り消す');
      b.onclick=()=>{lines.splice(i,1);manual.value=lines.join('\n');renderCircuit()};
      opsPanel.append(b);
    });
  }
  for(const node of main.querySelectorAll('[data-seat]'))node.onclick=()=>{const i=+node.dataset.seat;if(i<3)left=i;else right=i;chooseGate()};
  theta.oninput=chooseGate;chooseGate();
  addGate.onclick=()=>{
    if(addGate.disabled)return;
    const s=['D',left,left+6,right,right+6,theta.valueAsNumber].join(' ');
    manual.value=(manual.value.trim()+'\n'+s).trim();renderCircuit();
    el('#n2OpStatus').textContent=t('Click an operation to remove it.','追加した操作を押すと取り消せます。');
  };
  function describe(){
    const a=used.aer;
    source.textContent=used.cfg.ansatz+' · '+a.backend+(a.aer?' '+a.aer:'')+' · '+(used.live||!local?t('20 circuits run here','この端末で20回路を実行済み'):
      t('Web preview. Calculate to run with Aer.','Webでの試算です。計算ボタンで Aer を実行します。'));
  }
  function available(){
    for(const b of card.querySelectorAll('.tExports button,#tutorialRecap'))b.disabled=waiting||!data;
  }
  function accept(run){
    data=run.rows;base=run.base;used=run.used;
    if(used.live)activeRun={...used.aer,signature:used.signature};
    best=data.reduce((k,r,i)=>r.energy<data[k].energy?i:k,0);
    describe();
    stat.textContent=base===data?t('Standard rule applied.','標準式で計算しました。'):t('Updated. Both rules use identical measurement results.','同じ測定結果で2つの式を比べました。');
  }
  function grow(n){
    const row=data[index],history=row.history;
    const k=Math.max(0,Math.min(history.length-1,n)),step=history[k];
    rounds.max=history.length-1;
    rounds.value=k;
    const initial=new Set(row.initialBits);
    const more=new Set(history.slice(1,k+1).flatMap(d=>d.added.map(item=>item.bits)));
    const labels=points[index].labels;
    for(let i=0;i<labels.length;i++){
      matrix.children[i].className=initial.has(labels[i])?'n2Measured':more.has(labels[i])?'n2Added':'';
    }
    const error=(Math.abs(step.energy-row.ref)*unit).toFixed(3);
    el('#n2Used').textContent=t(step.size+' of '+labels.length+' patterns selected',labels.length+'通りのうち '+step.size+' 通りを使用');
    el('#n2RoundError').textContent=t('Round '+k+' · '+error+' eV above the full result',k+'回追加 · 全部使った答えとの差 '+error+' eV');
  }
  rounds.oninput=()=>{stop();grow(+rounds.value)};
  function growDemo(){
    const n=data[index].history.length-1;
    if(matchMedia('(prefers-reduced-motion: reduce)').matches||!n){grow(n);return}
    let i=0;grow(i);
    timer=setInterval(()=>{
      if(!main.isConnected||!panel.open||++i>n)return stop();
      grow(i);
    },680);
  }
  const prep=mode=>{
    const pres=mode===5,showPlot=mode>=2&&!pres;
    el('#n2Circuit').hidden=mode===0||pres||mode===2;
    el('#n2Growth').hidden=!pres;
    el('#n2Draws').hidden=mode!==1;
    el('#n2Run').parentElement.hidden=mode===0||pres;
    el('#n2Low').hidden=!showPlot;
    source.hidden=mode===0;
    for(const node of [graph,out])node.hidden=!showPlot;
    el('#n2Editor').hidden=mode<3||pres;
    el('.n2Score').hidden=mode<3||pres;
  };
  function draw(idx,count=data?.length||0){
    index=Math.max(0,Math.min(points.length-1,Math.round(idx)));
    slider.value=String(index);renderCircuit();
    const row=(data||points)[index],x0=155-row.r*44,x1=310-x0;
    el('#n2Dist').textContent=pointLabel(row.r);
    el('#n2Atom0').setAttribute('transform','translate('+x0+' 0)');
    el('#n2Atom1').setAttribute('transform','translate('+x1+' 0)');
    el('#n2Bar').setAttribute('x1',x0);el('#n2Bar').setAttribute('x2',x1);
    if(!data){
      prep(stage);
      for(const node of [graph,out,el('#n2Draws'),el('#n2Growth'),el('#n2Low'),el('.n2Score')])node.hidden=true;
      source.textContent=t('Calculate to sample the circuit and solve for energies.','計算すると、回路を測定し、エネルギーを求めます。');
      return;
    }
    const lo=Math.min(...data.map(x=>x.ref)),hi=Math.max(...data.flatMap(r=>[r.energy,r.ref]));
    const energy=y=>(y-lo)*27.211386245981;
    const xmax=points.at(-1).r,limit=energy(hi)*1.025;
    const x=r=>54+392*(r-.8)/(xmax-.8),y=e=>209-165*energy(e)/limit;
    const text=(u,v,str,color='#4c5a71',size=14,anchor='middle')=>`<text x="${u}" y="${v}" fill="${color}" font-size="${size}" text-anchor="${anchor}">${str}</text>`;
    const line=(u,v,w,z,color)=>`<path d="M${u} ${v}L${w} ${z}" fill="none" stroke="${color}"/>`;
    function trace(key,color,n,dash=false){
      const samples=data.slice(0,n),pts=samples.map(r=>x(r.r)+','+y(r[key])).join(' ');
      return `<polyline points="${pts}" fill="none" stroke="${color}" stroke-width="${dash?2:3}" stroke-linejoin="round" ${dash?'stroke-dasharray="6 5"':''}/>`+
        (dash?'':samples.map(r=>`<circle cx="${x(r.r)}" cy="${y(r[key])}" r="3.3" fill="${color}"/>`).join(''));
    }
    prep(stage);
    if(stage===5)grow(+rounds.value);
    const draws=el('#n2Draws');
    if(!draws.hidden){
      draws.innerHTML='<small>'+t('Most frequent patterns · '+used.shots+' quantum measurements','よく出た並び · 量子測定 '+used.shots+'回')+'</small>'+
        row.counts.slice(0,3).map(c=>'<div><code>'+points[index].labels[c.index]+'</code><i><b style="width:'+100*c.count/used.shots+'%"></b></i>'+c.count+'</div>').join('')+
        '<small>'+t('1 = occupied · 0 = empty. The number on the right is the count.','1 は電子あり、0 は空き。右の数字は出た回数です。')+'</small>';
    }
    const compare=stage>=3;
    graph.innerHTML=`<svg viewBox="0 0 472 269" role="img" aria-label="${t('Energy against distance','原子の間隔とエネルギー')}" font-family="Arial, sans-serif">
      ${text(8,19,t('Energy (eV)','エネルギー（eV）'),'#162b41',15,'start')}
      ${text(280,19,used.tex===en.standard?'● AS-SQD':t('● Trial','● 変更した式'),palette.main,15)}
      ${compare?text(407,19,t('┄ Reference','┄ 全候補'),palette.ref,15):''}
      ${[0,.25,.5,.75,1].map(f=>line(54,209-165*f,446,209-165*f,'#d7e1ef')+text(42,214-165*f,(limit*f).toFixed(1),palette.muted,14,'end')).join('')}
      ${[.8,1.2,1.6,2,2.4,2.75].map(r=>text(x(r),230,r.toFixed(r===2.75?2:1))).join('')}
      ${text(252,258,t('Distance (Å)','原子の間隔（Å）'),'#162b41',16)}
      ${trace('energy',palette.main,count)}
      ${compare?trace('ref',palette.ref,data.length,true):''}
      ${text(Math.min(436,Math.max(58,x(row.r))),36,pointLabel(row.r),palette.accent,14)}
      ${line(x(row.r),39,x(row.r),209,'#bd276b')}
      <circle cx="${x(row.r)}" cy="${y(row.energy)}" r="6.3" fill="${palette.accent}" stroke="white" stroke-width="2"/>
      </svg>`;
    out.textContent=pointLabel(row.r)+'  ·  '+energy(row.energy).toFixed(3)+' eV  ·  '+t('zero at the reference minimum','全候補の最低値を0とした高さ');
    const box=el('.n2Score');
    const delta=average(data)-average(base),deltaText=Math.abs(delta).toFixed(3)+' mHa';
    const verdict=Math.abs(delta)<.0005?t('Equal to three decimals','小数第3位までは同じです'):
       delta<0?t('The edited rule reduced the error by '+deltaText+' in this trial.','今回は変更後の式でずれが '+deltaText+' 小さくなりました。'):
               t('The standard rule had '+deltaText+' less error in this trial.','今回は標準式のほうがずれが '+deltaText+' 小さくなりました。');
    box.innerHTML=`<span>${t('Lowest sampled point','いちばん低い点')}<b>${pointLabel(data[best].r)}</b></span>
      <span>${t('Mean error · standard','平均のずれ · 標準式')}<b>${average(base).toFixed(3)} mHa</b></span>
      ${base!==data?`<span>${t('Mean error · edited','平均のずれ · 変更後')}<b>${average(data).toFixed(3)} mHa</b></span><p>${verdict}</p>`:''}
      <small>${t('We average the distance between the curves at all 20 points. Smaller is better. A millihartree (mHa) is a unit of energy.','20点で緑の線とのずれを平均しました。小さいほど正確です。mHa はエネルギーの単位です。')}</small>`;
  }
  function play(final=false){
    stop();stage=2;
    if(matchMedia('(prefers-reduced-motion: reduce)').matches){if(final)stage=3;draw(best);return}
    let i=0;
    draw(i,1);
    timer=setInterval(()=>{
      if(!main.isConnected||!panel.open||++i>=data.length){
        stop();if(final)stage=3;if(main.isConnected)draw(best);return;
      }
      draw(i,i+1);
    },125);
  }
  async function run(animate){
    if(waiting||!validate())return;
    stop();
    const cfg=design(),id=signature(),tex=input.value;
    const shots=+el('#n2Shots').value,seed=41+Number(el('#n2Trial').value);
    const controls=[...main.querySelectorAll('button,textarea,select,input'),document.querySelector('#tutorialBubble .tAdvance')].filter(o=>o&&!o.disabled);
    const controller=new AbortController();
    waiting=true;available();controls.forEach(o=>o.disabled=true);
    source.textContent=stat.textContent=t('Running 20 circuits…','20個の回路を計算中…');
    try{
      const result=await TaskDesk.submit({
        title:'AS-SQD · N₂',background:true,name:'N₂',
        level:[local?'Aer':'Web',cfg.ansatz,shots+' '+t('shots','回'),'seed '+seed,tex].join(' · '),
        stop:local?undefined:()=>controller.abort(),
        compute:async report=>{
          const nitrogen={cfg,signature:id,shots,seed,tex,live:local};
          // Desktop Aer and locally imported extensions require the main
          // registry. All standard browser circuits compile in the worker.
          if(local||chosen)nitrogen.plans=points.map(p=>sim.compile(p,cfg));
          if(local){
            let res=activeRun;
            if(animate||res?.seed!==seed||res?.shots!==shots||res?.signature!==id){
              const job={kind:'n2Aer',seed,shots,cores:1,memoryMB:512,maxSeconds:90,circuits:nitrogen.plans.map(p=>p.circuit)};
              res=await studyAPI.call('quantumStudy',{job});
            }
            if(res.kind!=='n2Aer'||!Array.isArray(res.probabilities)||res.probabilities.length!==20||
              res.probabilities.some((row,i)=>row.length!==56||row.some((p,j)=>!Number.isFinite(p)||Math.abs(p-nitrogen.plans[i].simulated[j])>1e-11)))
              throw Error('Sampling circuit mismatch');
            nitrogen.aer=res;
          }
          return tutorialScan({key:'nitrogen',nitrogen,signal:controller.signal,
            progress:(i,n)=>report('AS-SQD · '+i+' / '+n,i,n)});
        },
        present:snapshot=>{
          show('AS-SQD · N₂','','',true);
          const card=panel.querySelector('.panelBody');
          const result=setup({card,ja,panel,scan:snapshot});
          const save=document.createElement('button');
          save.className='btn';save.textContent=t('Calculation · JSON','計算記録 · JSON');
          save.onclick=()=>download('N2-AS-SQD.json',JSON.stringify({scan:snapshot,csv:result.csv()}),'application/json');
          card.append(save);
        }
      });
      if(!result)return;
      accept(result);
      if(animate)play(true);
      else{stage=3;draw(best)}
      el(animate?'#n2Run':'#n2Apply').dispatchEvent(new CustomEvent('n2ready',{bubbles:true}));
    }catch(e){
      source.textContent=stat.textContent=e.name==='AbortError'?t('Stopped','中止しました'):e.message;
      if(e.message==='domain')err.textContent=t('The score must be finite and non-negative.','選択式は有限で、0以上にしてください。');
    }finally{
      waiting=false;controls.forEach(o=>o.disabled=false);available();
    }
  }
  slider.oninput=()=>{stop();draw(+slider.value)};
  graph.onclick=e=>{
    stop();const rect=graph.querySelector('svg').getBoundingClientRect();
    const r=.8+(xmaxValue()-.8)*((e.clientX-rect.left)*472/rect.width-54)/392;
    draw(data.reduce((k,p,i)=>Math.abs(p.r-r)<Math.abs(data[k].r-r)?i:k,0));
  };
  function xmaxValue(){return points.at(-1).r}
  input.oninput=validate;
  for(const s of main.querySelectorAll('#n2ShotRow select'))s.onchange=validate;
  for(const b of main.querySelectorAll('[data-form]'))b.onclick=()=>{input.value=presets[+b.dataset.form];validate()};
  el('#n2Apply').onclick=()=>run(false);
  el('#n2Run').onclick=()=>run(true);
  el('#n2Low').onclick=()=>{stop();stage=3;draw(best)};
  el('#n2Legacy').onclick=()=>{stop();globalThis.assqdLegacy=true;globalThis.restartSqdLesson()};
  if(options.scan){
    const {cfg,tex,shots,seed}=options.scan.used;
    refresh(cfg.ansatz);
    for(const [name,v] of Object.entries({Scale:cfg.scale,Layers:cfg.layers,Singles:cfg.singles,Phase:cfg.phase,Custom:cfg.custom,Shots:shots,Trial:seed-41,Tex:tex}))
      el('#n2'+name).value=v;
    el('#n2Compress').checked=cfg.compress;
    for(const f of params.querySelectorAll('input'))f.value=cfg.parameters[f.dataset.name];
    validate();accept(options.scan);draw(best);
  }else{
    refresh();validate();draw(index);
  }
  queueMicrotask(available);
  function cue(anchor,enText,jpText,stageNo,chapter,onStart,interact){
    return {anchor:el(anchor),text:t(enText,jpText),chapter,interact,start(){
      stop();stage=stageNo;
      el('#n2Editor').open=stageNo===4;
      el('#n2Circuit').open=['#n2Ansatz','#n2Composer','#n2Add','#n2Compress','#n2GateStat'].includes(anchor);
      draw(index);
      onStart?.();
      return ()=>{stop();draw(index)};
    }};
  }
  const action=(selector,event,a,b)=>({selector,event,hint:t(a,b)});
  const see=t('Explore','動かす'),calc=t('Calculate','計算する'),read=t('Read the graph','グラフを読む'),test=t('Try a new rule','式を試す');
  const steps=[
    cue('.n2Strip','Most of the air around you is nitrogen. Each blue ball is one nitrogen atom. How far apart do the two atoms in a nitrogen molecule (N₂) settle?','空気の大部分は窒素です。青い玉は窒素の原子で、2個が結びつくと窒素分子 N₂ になります。どのくらいの間隔で落ち着くでしょう？',0,see,()=>draw(6)),
    cue('#n2Distance','Slide left to bring the atoms closer or right to pull them apart. The number gives the distance between their centers. One Å is one ten-billionth of a meter.','つまみを左に動かすと原子が近づき、右に動かすと離れます。数字は中心どうしの間隔です。1 Å は1メートルの100億分の1です。',0,see,null,
      action('#n2Distance','input','Move the slider and watch the distance between the atoms change. One Å is one ten-billionth of a meter.','つまみを左右に動かして、原子の間隔を変えてみましょう。1 Å は1メートルの100億分の1です。')),
    cue('#n2Ansatz','A quantum circuit is a sequence of instructions. Its design changes which arrangements appear most often. LUCJ mixes positions and shifts waves. UCCSD moves one or two electrons at a time.','量子回路は、電子の並びを作る手順です。手順を変えると出やすい並びが変わります。LUCJ は波をずらし、UCCSD は1個か2個ずつ電子を動かします。',1,calc,null,
      action('#n2Ansatz','change','Choose a starting circuit. Try HEA for layers of rotations, LUCJ for phases or UCCSD for electron moves.','量子回路は電子の並びを作る手順です。回転を重ねる HEA、波をずらす LUCJ、電子を動かす UCCSD などから出発します。')),
    cue('#n2Composer','Pick a filled seat and a free one. An electron pair can move between them. The angle sets how much the pattern changes.','左の黒丸と右の白丸を一つずつ選びます。電子2個をどの席からどこに動かすか、自分で決めてみましょう。',1,calc),
    cue('#n2Add','Add your instruction. It will be applied at every distance.','「追加」で、選んだ席をつなぎます。20通りの原子間隔すべてに、この操作が入ります。',1,calc,null,
      action('#n2Add','click','Add the pair move. The circuit below updates immediately.','「追加」で2個の電子を動かす指示を入れます。下の回路図が変わります。')),
    cue('#n2Compress','A gate is one instruction. Compressing the sampling circuit leaves out redundant instructions while preserving the probabilities.','回路の操作1つをゲートと呼びます。測定用の回路を圧縮して、確率を保ったまま余分な操作を減らします。',1,calc,null,
      action('#n2Compress','change','A gate is one instruction. Check the box to remove redundant instructions before measuring.','操作1つをゲートと呼びます。チェックを入れて、測定用の回路から余分な操作を省きましょう。')),
    cue('#n2GateStat','Compare the gate counts before and after compression. Each horizontal line below represents one qubit. The next calculation uses this circuit at each distance.','矢印の前後でゲートが何個減りましたか？ 下の横線1本が量子ビット1個です。このあと距離ごとに回路を作って測定します。',1,calc),
    cue('#n2Run','We want the lowest energy, where the atoms are most stable. Try 20 distances. At each one, the calculation starts from the most common patterns.','原子はエネルギーが低いほど安定です。20通りの間隔で、よく出た並びを手がかりにエネルギーを計算しましょう。',1,calc,null,
      action('#n2Run','n2ready','Lower energy means more stable atoms. Press Calculate 20 points to find the energy at 20 distances.','エネルギーが低いほど、原子は安定です。「20点を計算」を押して、20通りの間隔でエネルギーを調べましょう。')),
    cue('#n2Draws','Tiny particles called electrons help hold the atoms together. Each row shows a different way to arrange six of them. A 1 means an electron is there. A 0 means the spot is empty.','原子を結びつけるのは「電子」という小さな粒です。この模型では電子6個に注目します。1 は電子がいる場所、0 は空き。横1列で1通りの並びです。',1,calc),
    cue('#n2Draws','A quantum computer can give a different pattern each time we measure it. Here a simulator imitates the computer. A longer bar means that pattern came up more often.','量子コンピューターは、電子のような小さな粒の性質を使う計算機です。測るたびに違う並びが出ることがあります。ここではその動きを再現した測定結果を使います。長い棒ほど多く出た並びです。',1,calc),
    cue('#n2Growth','Each dot is one possible pattern. We start with the green ones. AS-SQD looks for useful patterns we missed and adds them in blue. Move the lower slider to replay each round.','点1個が電子の並び1通りです。緑はよく出た並び。そこから、見逃した大事な並びを探して青で加えるのが AS-SQD です。下のつまみで順に見られます。',5,calc,growDemo),
    cue('[data-tut-chart]','Now each blue dot represents one distance. Farther right means farther apart. The height is energy. Look for the bottom of the valley.','今度の青い点は、間隔ごとの計算結果です。右に行くほど原子は離れ、上に行くほどエネルギーが高くなります。線のいちばん低いところを探してみましょう。',2,read,()=>play()),
    cue('#n2Low','Think of a ball rolling into a dip. The bottom of this curve shows the most stable distance we tried. Find it and watch the two atoms move.','坂道に置いたボールが谷底で止まるように、この線の谷底がいちばん安定した間隔です。谷底を選ぶと原子もその間隔に動きます。',2,read,null,
      action('#n2Low','click','Press Find the lowest point to move the atoms to the most stable distance we tried.','「いちばん低い点へ」を押しましょう。試した中で、いちばん安定した間隔へ原子が動きます。')),
    cue('[data-tut-chart]','Tap the graph on either side of the dip. Too close or too far apart raises the energy. We only tried 20 distances, so the exact bottom could be between dots.','グラフの谷底の左側と右側を順に押してみましょう。近すぎても離れすぎても、エネルギーが上がります。20通りだけなので、点の間に本当の谷底があるかもしれません。',3,read,()=>draw(best)),
    cue('.n2Score','For comparison we used all 56 patterns to draw the green line. The mean error tells us how far the blue dots are from it on average. Smaller is better.','緑の点線は、この模型で56通りの並びを全部使った答えです。青い点が緑の線からどれくらい離れているか、20点で平均した値が「平均のずれ」です。',3,read),
    cue('#n2V2','The standard rule adds patterns based on connection strength and closeness in energy. Try V² to use connection strength alone. Will that change the error?','次に加える並びは、今の並びとの「つながりの強さ」と「エネルギーの近さ」で選びました。「V²」で強さだけに変えると、ずれはどうなるでしょう？',4,test,null,
      action('#n2V2','click','The standard rule considers connection strength and closeness in energy. Press V² to use connection strength alone.','標準式は「つながりの強さ」と「エネルギーの近さ」で次の並びを選びます。「V²」を押して、強さだけで選んでみましょう。')),
    cue('#n2Tex','You can leave this formula as it is. To try your own rule, type it here in TeX. The formula below changes as you type.','このまま進めて大丈夫です。自分の式を試したいときは、ここに TeX という書き方で入力します。下に数式がすぐ表示されます。',4,test),
    cue('#n2Shots','This is how many times the quantum circuit is measured at each distance. Keep 256 for now. Later, try 32 to see what happens with fewer measurements.','「量子測定回数」は間隔ごとに何回測るかです。まずは256回のままで。あとで32回に減らすと、選ばれる並びが変わるか試せます。',4,test),
    cue('#n2Apply','Now test the two rules with exactly the same measurements, so only the way we choose patterns changes.','同じ測定結果を使って、並びの選び方だけを変えて計算します。どちらの式が、全部使った答えに近づくでしょう？',4,test,null,
      action('#n2Apply','n2ready','Press Calculate and compare. We will use the same measurements for both rules.','「再計算して比べる」を押しましょう。同じ測定結果を使って、並びの選び方だけを変えて計算します。')),
    cue('.n2Score','Compare the two mean errors. The smaller number is closer to the full result in this trial. You can change the trial to see if the same rule wins again.','「平均のずれ」が小さいほど、全部使った答えに近づいています。今回はどちらが小さくなりましたか？「試行」を変えると、別の測定結果でも試せます。',3,read),
    cue('[data-tut-chart]','A map of energy as atoms move is called a potential energy surface (PES). Your curve is one slice through that map. Save it to show where the atoms settle.','原子の位置でエネルギーがどう変わるかを示す地図を「PES」と呼びます。今描いたのは、間隔だけを変えた地図の断面です。谷底の位置が分かる図を保存しましょう。',3,read,()=>draw(best))
  ];
  function plot(){
    const zero=Math.min(...data.map(x=>x.ref));
    const series=(rows,key,label,color)=>({x:rows.map(r=>r.r),y:rows.map(r=>(r[key]-zero)*unit),type:'line',label,color});
    return {
      title:t('N₂ · Energy versus distance','窒素分子 N₂ · 間隔とエネルギー'),
      xLabel:t('Distance (Å)','原子の間隔（Å）'),
      yLabel:t('Energy above full-model minimum (eV)','全候補の最低値からの高さ（eV）'),
      series:[
        series(data,'ref',t('All 56 patterns','全56通り'),palette.ref),
        ...(base===data?[]:[series(base,'energy',t('Standard EN','標準式'),palette.muted)]),
        series(data,'energy',base===data?t('Standard EN','標準式'):t('Edited rule','変更後'),palette.main)
      ]
    };
  }
  function csv(){
    return [['distance_A','AS_SQD_Ha','reference_CASCI_Ha','standard_EN_Ha','initial_SQD_Ha','random_Ha','error_mHa','states','shots','control_seed','rule_TeX','basis','active_space','DOI','backend','Aer_version','Qiskit_version','circuit_seed','source','input_SHA256','shots_encoded','ansatz','design_JSON','projected_mass','qubits','gates','TV_error'],
      ...data.map((r,i)=>[r.r,r.energy,r.ref,base[i].energy,r.plain,r.random,r.error*1000,r.size,used.shots,used.seed+i*1009,used.tex,'STO-3G','CAS(6,6)','10.1109/QCNC69040.2026.00163',used.aer.backend,used.aer.aer,used.aer.qiskit,used.seed,used.live?'local':'browser',used.aer.sourceSHA256,used.aer.measurements[i].slice(0,used.shots),used.cfg.ansatz,JSON.stringify(used.cfg),used.plans[i].kept,used.plans[i].circuit.qubits,used.plans[i].circuit.gates.length,used.plans[i].error])];
  }
  function conclusion(){
    stop();stage=3;draw(best);
    const min=data[best],ref=data.reduce((a,b)=>a.ref<b.ref?a:b);
    return {value:pointLabel(min.r),message:t('Of the 20 distances we tried, this gave the most stable nitrogen pair.','試した20通りの中で、窒素の原子2つがいちばん安定した間隔です。'),
      bars:[[t('Closer','近づける'),data[0]],[t('Lowest','谷底'),min],[t('Farther','離す'),data.at(-1)]].map(([label,p])=>{
        const gap=(p.energy-min.energy)*27.211386245981;
        return [label+' · '+pointLabel(p.r),gap,gap.toFixed(2)+' eV',p===min?'teal':'blue']}),
      detail:t('AS-SQD · Simulated N₂, not a measured length. Full-model minimum: ','AS-SQD · 窒素分子の模型での計算です。全候補での谷底は ')+pointLabel(ref.r)+'\n'+
        t('Mean error ','平均のずれ ')+average(data).toFixed(3)+' mHa · '+used.cfg.ansatz+' · '+used.aer.backend+' · '+used.shots+t(' quantum measurements per distance','回の量子測定（各距離）')};
  }
  return {steps,anchor:graph,explanation:steps[0].text,conclusion,csv,plot,explore(){stop();stage=3;draw(best??index)}};
}
globalThis.nitrogenLesson=setup;
})();
