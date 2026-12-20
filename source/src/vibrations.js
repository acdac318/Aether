'use strict';
// A dedicated worker keeps the main calculation and orbitals independent.
;(() => {
  const tasks={optfreq:'最適化 → 振動・IR・熱化学',opt:'構造最適化だけ',freq:'現在の構造で振動・IR'};
  const methods={rhf:'RHF',uhf:'UHF',mp2:'MP2','scs-mp2':'SCS-MP2'};
  const bases={'sto-3g':'STO-3G','3-21g':'3-21G','6-31g':'6-31G'};
  let last=null;
  const recentIR=new WeakMap();
  const tr=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const keyOf=m=>JSON.stringify([m.atoms,m.charge,m.multiplicity||1]);
  const controls=(id,text,cls='btn')=>`<button id="${id}" class="${cls}">${text}</button>`;
  function configure(task='optfreq',irOnly=false) {
    const m=state.m, same=last && (last.key===keyOf(m)||keyOf(last.result)===keyOf(m));
    const multi=m.multiplicity||1;
    const previous=same&&(!irOnly||last.result.modes.length) ? controls('dynPrevious','前回の結果を開く','link'):'';
    const choices=irOnly?{optfreq:tr('Optimize the structure first','形を最適化してから計算'),freq:tr('Use the current geometry','今の形で計算')}:tasks;
    show(irOnly?tr('Infrared spectrum','赤外吸収スペクトル'):'構造最適化と振動解析','',bar(named()+previous)+
      (irOnly?'<p>'+tr('Find which infrared wavelengths this molecule absorbs. Each peak comes from a vibration.','この分子がどんな赤外線を吸収するか調べます。計算した振動が、グラフの山になります。')+'</p>':'')+
      select(irOnly?tr('Structure','構造'):'計算の種類','dynTask',choices)+
      '<div class="split">'+select('電子状態','dynMethod',methods)+select('基底関数','dynBasis',bases)+
      (irOnly?'</div><details><summary>'+tr('Thermochemistry and optimization','熱化学と構造最適化の設定')+'</summary><div class="split">':'')+
      field('温度（K）','dynTemp',298.15,'number','min="0.01" step="any"')+
      field('圧力（kPa）','dynPressure',101.325,'number','min="0.001" step="any"')+
      field('回転対称数（0 は自動）','dynSigma',0,'number','min="0" step="1"')+
      field('最適化の上限（回）','dynLimit',40,'number','min="1" max="200"')+'</div>'+
      `<p>電荷 ${m.charge||0}　多重度 ${multi}　MP2 の内殻は${m.frozenCore?'凍結':'相関に含める'}設定です。熱化学は気相の剛体回転子・調和振動子近似です。</p>`+
      (irOnly?'</details>':'')+
      '<div class="note" id="dynInfo"></div><div id="dynChecks"></div>'+controls('dynStart',irOnly?tr('Calculate IR','IRを計算'):'この端末で計算','btn primary'));
    $('#dynTask').value=task;
    $('#dynMethod').value=multi!==1?'uhf':Object.hasOwn(methods,state.method)?state.method:'rhf';
    $('#dynBasis').value=m.basisSet||'sto-3g';
    if(previous)$('#dynPrevious').onclick=()=>present(last.result,irOnly);
    function update() {
      const mode=$('#dynTask').value, n=m.atoms.length, d=Math.max(1,3*n-(n===2?5:6));
      globalThis.RunInsights?.dynamicChecks($('#dynChecks'),{...m,method:$('#dynMethod').value,basisSet:$('#dynBasis').value,task:mode});
      $('#dynLimit').disabled=mode==='freq';
      for(const id of ['#dynTemp','#dynPressure','#dynSigma'])$(id).disabled=mode==='opt';
      $('#dynInfo').textContent=(mode==='freq'?'':`最適化は各ステップ約 ${2*d+1} 回、`)+
        (mode==='opt'?'':`振動解析は約 ${2*d*(d+1)} 回、`)+
        '電子状態を計算します。'+(n>5||$('#dynBasis').value!=='sto-3g'?'時間がかかる場合があります。最初は水や水素をおすすめします。':'計算は途中で中止できます。');
    }
    $('#dynTask').onchange=$('#dynBasis').onchange=$('#dynMethod').onchange=update;update();
    $('#dynStart').onclick=()=>{
      const args={atoms:m.atoms,charge:m.charge||0,multiplicity:multi,method:$('#dynMethod').value,
        basisSet:$('#dynBasis').value,frozenCore:!!m.frozenCore,task:$('#dynTask').value,
        maxSteps:$('#dynLimit').disabled?40:+$('#dynLimit').value,temperature:+$('#dynTemp').value,
        pressure:1000*$('#dynPressure').value,symmetry:+$('#dynSigma').value};
      if(m.atoms.length<2)return notify('振動解析と最適化には 2 原子以上の分子を指定してください。');
      if(args.multiplicity!==1 && args.method!=='uhf')return notify('開殻系には UHF を選択してください。');
      if(!args.basisSet)return notify('基底関数を選択してください。');
      if(args.task!=='opt' && (!(args.temperature>0 && args.pressure>0)||!Number.isInteger(args.symmetry)||args.symmetry<0))return notify('温度・圧力には正の値、回転対称数には 0 以上の整数を入力してください。');
      if(!Number.isInteger(args.maxSteps)||args.maxSteps<1||args.maxSteps>200)return notify('最適化の上限は 1〜200 回です。');
      if(typeof captureConditions==='function')captureConditions();
      start(args,irOnly);
    };
    if(typeof restoreConditions==='function')restoreConditions({opt:'optimize',freq:'frequencies',optfreq:'dynamics'}[task]);
  }
  // Start siblings in the page, including for file: origins which cannot
  // spawn nested workers. Samples travel directly between MessagePorts.
  function vibrationWorker(lanes){
    const main=new Worker(workerURL),pool=[],ports=[];
    const terminate=()=>{main.terminate();for(const w of pool)w.terminate()};
    try{
      if(lanes>1)for(let i=0;i<Math.min(lanes,4);i++){
        const w=new Worker(workerURL),channel=new MessageChannel();
        pool.push(w);
        w.onerror=e=>main.onerror?.(e);
        w.postMessage({irPort:channel.port1},[channel.port1]);
        ports.push(channel.port2);
      }
    }catch{
      for(const w of pool)w.terminate();
      for(const port of ports)port.close();
      ports.length=0;
    }
    return {terminate,postMessage:vibration=>main.postMessage({vibration,ports},ports),
      set onmessage(fn){main.onmessage=fn},set onerror(fn){main.onerror=fn}};
  }
  globalThis.vibrationWorker=vibrationWorker;
  function start(input,irOnly=false) {
    const args=structuredClone(input),owner=state.m,original=structuredClone({...owner,atoms:args.atoms,charge:args.charge,multiplicity:args.multiplicity,basisSet:args.basisSet});
    const key=keyOf(original);
    const cores=navigator.hardwareConcurrency||2;
    const heavy=args.atoms.length>3||args.basisSet!=='sto-3g'||(args.atoms.length===3&&args.task==='optfreq');
    const lanes=heavy&&cores>=4&&!TaskDesk.busy()&&(navigator.deviceMemory??4)>=4?Math.min(4,Math.floor(cores/2)):1;
    let job;
    try {job=vibrationWorker(lanes)}
    catch(e){notify(e.message);return}
    close();panel.replaceChildren();$('#inspector').close();
    const insights=RunInsights.dynamics(args);
    const same=()=>state.m===owner&&keyOf(state.m)===key;
    function presentResult(result){
      if(keyOf(state.m)!==key)openMolecule(original,{method:args.method,run:false,record:false});
      last={key,result};
      if(result.modes.length)recentIR.set(state.m,last);
      present(result,irOnly);
    }
    function finish(result,error){
      if(!TaskDesk.has(job))return;
      const follow=TaskDesk.watching(task)&&same();
      job.onerror=job.onmessage=null;job.terminate();
      insights.finish(result);
      if(result?.modes.length&&keyOf(owner)===key)recentIR.set(owner,{key,result});
      TaskDesk.finish(job,result,error);
      if(result&&follow)presentResult(result);
      else if(error){if(follow)configure(args.task,irOnly);notify(error)}
      else if(result)notify(original.name+' · '+tr('Ready in Tasks','タスクで結果を確認できます'));
    }
    const task=TaskDesk.begin(job,{kind:'dynamics',name:original.name,task:args.task,maxSteps:args.maxSteps,
      level:args.method.toUpperCase()+' / '+args.basisSet.toUpperCase(),expanded:true,
      trace:insights.trace,start:insights.start,estimate:insights.estimate,present:presentResult,
      stop(){finish();if(same()&&!document.querySelector('dialog[open]'))configure(args.task,irOnly)}});
    TaskDesk.watch(task);
    job.onerror=e=>finish(null,e.message||'計算用 Worker を起動できません。');
    job.onmessage=({data})=>{
      if(data.error)return finish(null,data.error);
      if(data.progress){
        insights.update(data.progress);
        TaskDesk.step(job,data.progress);
      }else if(data.result)finish(data.result);
    };
    try{job.postMessage(args)}catch(e){finish(null,e.message)}
  }
  function thermal(t) {
    return '<details open><summary style="cursor:pointer">熱化学　'+num(t.temperature,2)+' K · '+num(t.pressure/1000,3)+' kPa</summary>'+
      metric('ゼロ点エネルギー',num(t.zpe,8),'Ha')+metric('内部エネルギー U',num(t.internal,8),'Ha')+
      metric('エンタルピー H',num(t.enthalpy,8),'Ha')+metric('Gibbs エネルギー G',num(t.gibbs,8),'Ha')+
      metric('エントロピー S',num(t.entropy,3),'J mol⁻¹ K⁻¹')+metric('定圧熱容量 Cₚ',num(t.cp,3),'J mol⁻¹ K⁻¹')+
      '<p>理想気体 · 回転対称数 '+t.symmetry+' · '+(t.linear?'直線分子':'非直線分子')+' · 振動数は未補正</p></details>';
  }
  function spectrumFigure(data) {
    return {xLabel:'Wavenumber (cm⁻¹)',yLabel:'Absorption density (km mol⁻¹ per cm⁻¹)',reverseX:true,zeroY:true,
      series:[{x:data.map(p=>p.frequency),y:data.map(p=>p.intensity)}]};
  }
  function isWater(r) {
    return r.atoms.length===3&&r.atoms.map(a=>a.el).sort().join(',')==='H,H,O'&&
      (r.charge??0)===0&&(r.multiplicity??1)===1;
  }
  // Orient the viewing frame only. Keep the calculated displacements and
  // coordinates in their original common frame, including after SMILES input.
  function waterFrame(atoms) {
    const [a,b]=atoms.filter(v=>v.el==='H'),o=atoms.find(v=>v.el==='O');
    const delta=(i,j)=>['x','y','z'].map(k=>i[k]-j[k]);
    const unit=v=>v.map(t=>t/Math.hypot(...v));
    const x=unit(delta(b,a)),u=delta(o,a);
    const dot=x.reduce((s,t,i)=>s+t*u[i],0);
    const y=unit(u.map((t,i)=>t-dot*x[i]));
    const z=x.map((_,i)=>x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3]);
    const rotation=[...x,...y,...z];
    return rotation.every(Number.isFinite)&&Math.hypot(...z)>.99999?rotation:view.m.slice();
  }
  // Project the relative motions onto each bond. Frequency order alone cannot
  // distinguish stretching in phase from stretching out of phase.
  function waterMotion(atoms,d) {
    const o=atoms.findIndex(a=>a.el==='O');
    const radial=[];
    for(let i=0;i<atoms.length;i++)if(i!==o){
      const bond=['x','y','z'].map(k=>atoms[i][k]-atoms[o][k]);
      const move=bond.map((_,j)=>d[i*3+j]-d[o*3+j]);
      radial.push(bond.reduce((s,v,j)=>s+v*move[j],0)/(Math.hypot(...bond)*Math.hypot(...move)||1));
    }
    const [a,b]=radial;
    if(Math.max(Math.abs(a),Math.abs(b))<.5)return tr('Bend · The angle between the two bonds opens and closes.','曲げ · 2本の結合の間が開いたり閉じたりします。');
    if(Math.min(Math.abs(a),Math.abs(b))<.5)return tr('One O–H bond changes length more strongly.','片方の O–H 結合が大きく伸び縮みします。');
    return a*b>0?tr('Both O–H bonds stretch and shrink together.','2本の結合が同時に伸び、同時に縮みます。'):tr('As one O–H bond stretches, the other shrinks.','片方の結合が伸びると、もう片方は縮みます。');
  }
  function modeHint(r,m) {
    if(m.frequency<=0)return tr('An unstable or zero mode has no absorption peak on this plot.','虚振動やゼロ振動はこの図に表示しません。');
    if(m.intensity==null)return tr('This record contains no IR intensity for this mode.','この振動の赤外吸収強度は記録されていません。');
    if(!m.intensity)return tr('This motion gives no absorption peak.','この動きでは赤外線を吸収しません。');
    if(!m.displacements)return tr('There is no motion data for this peak.','この山に対応する振動の動きは記録されていません。');
    if(isWater(r))return waterMotion(r.atoms,m.displacements);
    return tr('The atoms move in the selected pattern when the molecule absorbs light at this peak.','この山の位置の光を吸収すると、原子がこのように動きます。');
  }
  const irCSS=`<style>
    .irPane{container-type:inline-size;display:grid;min-width:0;gap:8px}
    .irPane .irPlot{background:white;color:#111;display:grid;gap:4px;padding-top:5px}
    .irPane .irMotion{display:flex;align-items:center;gap:10px;position:relative;margin:0 6px 6px;background:#f0f1f3;border-radius:8px;padding:5px 12px;color:#19191b;line-height:1.45}
    .irPane .irMotion::after{content:"";position:absolute;bottom:-8px;left:var(--plot-focus,50%);transform:translateX(-50%);border-top:9px solid #f0f1f3;border-left:9px solid transparent;border-right:9px solid transparent}
    .irPane #dynCanvas{width:24%;height:104px;flex:none;display:block;touch-action:none;cursor:grab}
    .irPane #dynCaption{display:block;font-size:15px;line-height:1.3;font-variant-numeric:tabular-nums;margin-bottom:3px}
    .irPane #dynHint,.irPane #dynWidthLabel,.irPane #dynInfoText{font-size:13px}
    .irPane #dynInfoText{display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:6px}
    .irPane #dynIR{min-width:0}
    .irPane #dynIR svg{display:block;width:100%;height:auto}
    .irPane #dynIR svg text{user-select:none}
    .irPane .irExport{display:flex;align-items:center;gap:6px;flex-wrap:wrap}
    .irPane .irExport button{min-width:56px;flex:auto}
    .irPane .irWidth{flex:1;min-width:160px}
    .irPane .irWidth input{padding:0}
    .irPane .irExport small{font-size:13px}
    .irPane .irMotion small{font-size:12px;color:#434549}
    .irPane #dynIR:focus-visible{outline:2px solid var(--blue);outline-offset:1px}
    @container(max-width:455px) {
      .irPane #dynCanvas{height:80px;width:28%}
      .irPane .irMotion{padding:5px 7px;gap:6px}
      .irPane #dynCaption{font-size:13px}
      .irPane #dynHint,.irPane .irMotion small{font-size:11px}
      .irPane .irWidth{flex-basis:100%}
      .irPane .irExport small{display:none}
    }
  </style>`;
  function present(r,irOnly=false) {
    const modes=r.modes, has=modes.length>0, steps=r.trajectory;
    if(has){globalThis.lastModes={key:keyOf(state.m),r};}
    const file=state.m.name+'-'+r.task;
    const cap=r.external?tr('Output geometry','出力ファイルの構造'):r.converged===false?tr('Not converged','最適化未収束'):
      r.converged?tr('Optimized','最適化収束'):tr('Input geometry','入力構造');
    const choices=modes.map((m,i)=>opt(i,'#'+(i+1)+'　'+num(m.frequency,1)+' cm⁻¹　'+(m.frequency<0?'虚振動':m.intensity==null?'強度不明':num(m.intensity,2)+' km/mol'))).join('');
    const main=has?'<label>振動モード<div class="select"><select id="dynMode">'+choices+'</select></div></label>':'';
    const tools=has?bar(controls('dynPlay','停止')+'<label style="flex:1;min-width:125px">変位の倍率<input type="range" id="dynAmp" min="1" max="24" value="13"></label>'):
      '<label>最適化のステップ<input type="range" id="dynFrame" min="0" max="'+(steps.length-1)+'" value="'+(steps.length-1)+'"></label>';
    const warning=r.warnings.map(w=>'<p class="note error">'+esc(w)+'</p>').join('');
    const canvas='<canvas id="dynCanvas" aria-label="分子の変位を表示"></canvas>';
    const scene=has?irCSS+`<section class="irPane">
      <div id="dynInfoText"><strong>FT-IR</strong>${tr('Pick a peak to see the motion','山を押すと、対応する動きが見られます')}</div>
      <div class="irPlot">
        <div class="irMotion">${canvas}
          <div aria-live="polite"><b id="dynCaption"></b><div id="dynHint"></div><small>${tr('Motion slowed and magnified','動きを拡大してスロー再生')}</small></div>
        </div>
        <div id="dynIR" tabindex="0" role="group" aria-label="${tr('IR spectrum, arrow keys select a mode','赤外吸収スペクトル、左右キーで振動を切り替え')}"></div>
      </div>
      <div class="irExport"><label class="irWidth"><span id="dynWidthLabel"></span><input type="range" id="dynWidth" min="5" max="120" step="5" value="20"></label>
        <small>${tr('Save graph','図を保存')}</small>
        ${controls('dynSVG','SVG')+controls('dynPNG','PNG')+controls('dynSpectrum','CSV')}
      </div>
      ${main+tools}
      <details><summary>${tr('Reading the chart','図の見方')}</summary><p>${tr('From left to right, the vibrations get slower. A larger area under a peak means stronger absorption. Width only changes how the peaks are drawn. Negative frequencies mark unstable directions and are left out.','左から右に行くほど遅い振動です。山の面積が大きいほど赤外線を強く吸収します。幅を変えても計算した振動数は変わりません。虚振動は山に含めていません。')}</p><span id="dynDerivative"></span></details>
    </section>`:'<div class="trajScene">'+canvas+'<span class="pill" id="dynCaption"></span></div>'+tools;
    const summary='<div>'+(r.energy==null?'':metric('電子エネルギー（核間反発込み）',num(r.energy,9),'Ha'))+
      (steps.length?metric('最大勾配',steps.at(-1).gradient.toExponential(3),'Ha/Å')+metric('最適化の反復',steps.length-1,'回'):'')+
      (r.external?'':metric('電子状態を計算した回数',r.evaluations,'回'))+'</div>';
    const title=r.external?[r.external,r.method,r.basisSet].filter(Boolean).join(' · '):methods[r.method]+' / '+bases[r.basisSet];
    show(has?(irOnly?tr('Infrared spectrum','赤外吸収スペクトル'):'振動解析と IR'):'構造最適化','',bar('<span class="pill">'+esc(title)+'</span><span class="pill">'+cap+'</span>')+
      warning+scene+(has?bar(btn('modeAudit','Check stationary point')+btn('modeEnsemble','Mix spectra & entropy')):'')+summary+(globalThis.RunInsights?.dynamicHistory(r)||'')+(r.thermo?thermal(r.thermo):'')+
      bar(controls('dynJSON','解析結果 JSON')+controls('dynCSV','数値 CSV')+controls('dynXYZ','最終構造 XYZ'))+
      (steps.length>1?FrameExport.controls('dynOut',globalThis.interfaceLanguage==='ja'?'最適化の履歴':'Optimization path'):'')+
      (modes.some(m=>m.displacements)?FrameExport.controls('modeOut',globalThis.interfaceLanguage==='ja'?'振動モードの一周期':'One vibrational cycle'):'')+
      bar(controls('dynAgain',r.external?'元ファイルへ':'条件を変更','link')+(steps.length?controls('dynApply','最終構造を開く','btn primary'):'')),true);
    const painter=Renderer.create($('#dynCanvas'),null,()=>{},()=>{}), model=painter.state;
    painter.load({atoms:r.atoms,angle:state.m.angle},false);
    model.finish=view.finish;model.m=has&&isWater(r)?waterFrame(r.atoms):view.m.slice();
    let playing=has && !matchMedia('(prefers-reduced-motion: reduce)').matches, raf=0;
    const pause=()=>{if(playing)$('#dynPlay').click()};
    const cancelPath=steps.length>1?FrameExport.bind('dynOut',{view:model,name:file+'-opt',stop:pause,
      frames:steps.map((s,i)=>({...s,step:i,title:state.m.name,subtitle:'Optimization · '+title,energyUnit:'Ha',
        caption:'E = '+s.energy.toFixed(9)+' Ha     ·     Max. gradient = '+s.gradient.toExponential(3)+' Ha/Å'}))}):null;
    const cancelMode=modes.some(m=>m.displacements)?FrameExport.bind('modeOut',{view:model,name:file+'-mode',stop:pause,min:4,limit:49,frames:()=>{
      const index=+$('#dynMode').value,m=modes[index];
      if(!m.displacements)throw Error(globalThis.interfaceLanguage==='ja'?'変位データのあるモードを選んでください。':'Choose a mode with displacements.');
      return Array.from({length:49},(_,i)=>({atoms:displaced(Math.sin(i*Math.PI/24)),step:i,frequency:m.frequency,
        phase:7.5*i,title:state.m.name,subtitle:'Mode '+(index+1)+' · '+title,
        caption:m.frequency.toFixed(2)+' cm⁻¹     ·     Phase '+(7.5*i)+'°     ·     Illustrative amplitude '+(+$('#dynAmp').value/100)+' Å'}));
    }}):null;
    let chartFrame;
    const amplitudes=new Map();
    clearPlayback=()=>{cancelPath?.();cancelMode?.();cancelAnimationFrame(raf);cancelAnimationFrame(chartFrame);painter.dispose()};
    function displaced(phase) {
      const d=modes[+$('#dynMode').value].displacements;
      if(!d)return r.atoms;
      if(!amplitudes.has(d)){
        let length=0;
        for(let i=0;i<d.length;i+=3)length=Math.max(length,Math.hypot(d[i],d[i+1],d[i+2]));
        amplitudes.set(d,length);
      }
      const largest=amplitudes.get(d);
      if(!largest)return r.atoms;
      const z=phase*Number($('#dynAmp').value)/100/largest;
      return r.atoms.map((a,i)=>({el:a.el,x:a.x+z*d[i*3],y:a.y+z*d[i*3+1],z:a.z+z*d[i*3+2]}));
    }
    function displace(phase) {
      model.atoms=displaced(phase);
      painter.draw(playing);
    }
    const limit=Math.max(1,...modes.map(m=>m.frequency));
    function loop(t) {
      if(!playing||!modes[+$('#dynMode').value].displacements)return;
      // Slow playback preserves mode frequency ratios in the selected molecule.
      const speed=Math.max(.08,Math.abs(modes[+$('#dynMode').value].frequency)/limit);
      displace(Math.sin(2*Math.PI*t*speed/840));
      raf=requestAnimationFrame(loop);
    }
    if(has) {
      let inspection,cached,drawn;
      function spectrumData(){
        const width=+$('#dynWidth').value;
        if(cached?.width!==width){
          const data=Dynamics.spectrum(modes,{fwhm:width});
          cached={width,data,figure:spectrumFigure(data)};
        }
        return cached;
      }

      const first=irOnly?modes.reduce((best,m,i)=>m.frequency>0&&(m.intensity||0)>(modes[best].intensity||0)?i:best,0):0;
      $('#dynMode').value=String(first);
      const hasIR=modes.some(m=>m.frequency>0&&Number.isFinite(m.intensity));
      function chart(){
        const index=+$('#dynMode').value, width=+$('#dynWidth').value,m=modes[index];
        cancelAnimationFrame(chartFrame);
        const spectrum=spectrumData(),data=spectrum.data;
        const point=data[Math.max(0,Math.min(data.length-1,Math.round(m.frequency/2)))];
        const selected=m.frequency>0&&m.intensity>0;
        const focus=selected?{x:m.frequency,y:point.intensity}:{};
        if(drawn===spectrum)inspection.highlight(focus);
        else{inspection=AetherPlot.inspect($('#dynIR'),spectrum.figure,focus);drawn=spectrum}
        $('#dynCaption').textContent=num(m.frequency,1)+' cm⁻¹'+(m.intensity!=null?'   ·   '+num(m.intensity,2)+' km/mol':'');
        $('#dynHint').textContent=modeHint(r,m);
        const d=m.dipoleDerivative;
        $('#dynDerivative').textContent=d?'∂μ/∂Q (D / Å √u) = ['+d.map(x=>num(x,3)).join(', ')+']':'';
        $('#dynWidthLabel').textContent=tr('Peak width','山の幅')+'   '+width+' cm⁻¹';
      }
      function toggle(){
        cancelAnimationFrame(raf);
        const active=!!modes[+$('#dynMode').value].displacements;
        $('#dynPlay').disabled=$('#dynAmp').disabled=!active;
        $('#dynPlay').textContent=active?(playing?'停止':'再生'):'変位なし';
        if(playing&&active)raf=requestAnimationFrame(loop);else displace(0);
      }
      $('#dynPlay').onclick=()=>{playing=!playing;toggle()};
      $('#dynMode').onchange=()=>{chart();toggle();if(!playing)displace(1)};
      $('#dynWidth').oninput=()=>{cancelAnimationFrame(chartFrame);chartFrame=requestAnimationFrame(chart)};
      $('#dynSpectrum').disabled=$('#dynWidth').disabled=!hasIR;
      $('#dynIR').style.cursor=hasIR?'pointer':'auto';
      const pick=index=>{
        if(index<0)return;
        $('#dynMode').value=String(index);
        $('#dynMode').dispatchEvent(new Event('change',{bubbles:true}));
      };
      $('#dynIR').onclick=e=>pick(inspection.nearest(e,modes.map(m=>m.frequency>0&&m.intensity>0?m.frequency:null)));
      $('#dynIR').onkeydown=e=>{
        if(e.key==='ArrowLeft'||e.key==='ArrowRight'){
          e.preventDefault();
          pick((+$('#dynMode').value+(e.key==='ArrowLeft'?1:-1)+modes.length)%modes.length);
        }
      };
      $('#dynAmp').oninput=()=>{if(!playing)displace(1)};
      $('#dynSpectrum').onclick=()=>{
        const {data}=spectrumData();
        download(file+'-ir.csv','wavenumber_cm-1,absorption_density_km_mol-1_per_cm-1\r\n'+data.map(p=>[p.frequency,p.intensity].join(',')).join('\r\n'),'text/csv');
      };
      const exportIR=()=>AetherPlot.svg(spectrumData().figure);
      $('#dynSVG').disabled=$('#dynPNG').disabled=!modes.some(m=>m.frequency>0&&Number.isFinite(m.intensity));
      $('#dynSVG').onclick=()=>download(file+'-ir.svg',exportIR(),'image/svg+xml');
      $('#dynPNG').onclick=()=>AetherPlot.downloadPNG(exportIR(),file+'-ir.png').catch(e=>notify(e.message));
      chart();toggle();
    } else {
      const range=$('#dynFrame');
      range.oninput=()=>{
        const step=steps[+range.value];
        model.atoms=step.atoms;model.bonds=Molecule.bonds(step.atoms);painter.update();
        $('#dynCaption').textContent=range.value+' / '+(steps.length-1)+'　'+num(step.energy,7)+' Ha';
      };
      range.oninput();
    }
    $('#dynAgain').onclick=()=>r.external?actions.source():configure(r.task,irOnly);
    $('#dynXYZ').onclick=()=>download(file+'.xyz',Molecule.toXYZ({name:file,atoms:r.atoms}));
    $('#dynJSON').onclick=()=>download(file+'.json',JSON.stringify({format:'aether.dynamics.v1',...r},null,2),'application/json');
    $('#dynCSV').onclick=()=>{
      const rows=['step,energy_Ha,max_gradient_Ha_per_A',...steps.map((s,i)=>[i,s.energy,s.gradient].join(',')),
        '','mode,frequency_cm-1,intensity_km_mol-1,reduced_mass_u',...modes.map((m,i)=>[i+1,m.frequency,m.intensity,m.reducedMass].join(','))];
      if(r.thermo)rows.push('',Object.keys(r.thermo).join(','),Object.values(r.thermo).join(','));
      download(file+'.csv',rows.join('\r\n'),'text/csv');
    };
    if(steps.length)$('#dynApply').onclick=()=>{
      close();
      openMolecule({name:(state.m.name+' · '+cap).slice(0,64),atoms:r.atoms,charge:r.charge,multiplicity:r.multiplicity,
        basisSet:r.basisSet,frozenCore:r.frozenCore,angle:state.m.angle},{method:r.method,run:false});
    };
  }
  actions.ir=()=>{
    const m=state.m,previous=recentIR.get(m)||last;
    const matches=previous&&(previous.key===keyOf(m)||keyOf(previous.result)===keyOf(m));
    if(matches&&previous.result.modes.length)return present(previous.result,true);
    configure('optfreq',true);
  };
  actions.dynamics=()=>configure();
  actions.optimize=()=>configure('opt');
  globalThis.presentVibration=present;
  globalThis.configureVibration=configure;
  globalThis.runVibration=start;
  actions.frequencies=()=>configure('freq');
  actions.logModes=()=>present(LogModes.parse(sourceText(),state.m.source.filename));
})();
