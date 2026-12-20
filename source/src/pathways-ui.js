// All jobs run in the same local worker as ordinary single points.
;(() => {
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const by=k=>document.getElementById('path'+k);
  const value=k=>by(k).value.trim();
  const button=(k,title,cls='')=>'<button type="button" class="btn '+cls+'" id="path'+k+'">'+esc(title)+'</button>';
  const num=(k,label,v)=>field(label,'path'+k,v,'number','step="any"');
  const text=(k,label,v='')=>field(label,'path'+k,v,'text');
  const check=(k,label,on=false)=>'<label class="row"><input type="checkbox" id="path'+k+'" '+(on?'checked':'')+'>'+esc(label)+'</label>';
  const area=(k,label,n=5)=>'<label class="small">'+esc(label)+'<textarea spellcheck="false" style="width:100%;resize:vertical;min-height:'+n*1.5+'em;height:'+n*1.5+'em;font-family:monospace;font-size:12px" id="path'+k+'"></textarea></label>';
  const grid=(...fields)=>'<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,155px),1fr));gap:8px;align-items:center">'+fields.join('')+'</div>';
  const only=(tasks,...contents)=>'<div data-path="'+tasks+'">'+contents.join('')+'</div>';
  const xyz=atoms=>Molecule.toXYZ({atoms,name:'Aether'});
  const nh=(h,r=.940558)=>[{el:'N',x:0,y:0,z:h},...[0,2,4].map(i=>({el:'H',x:r*Math.cos(i*Math.PI/3),y:r*Math.sin(i*Math.PI/3),z:0}))];
  const display=(v,n=3)=>Number.isFinite(v)?v.toFixed(n):'—';
  const exp=v=>Number.isFinite(v)?v.toExponential(2):'—';
  function profile(canvas,r,i){
    const c=canvas.getContext('2d'),f=r.frames;
    const solvent=r.task==='solvate',cross=r.task==='mecp',pairs=r.task==='interactions';
    const xs=f.map(p=>p.coordinate),series=cross?['energyA','energyB'].map(k=>f.map(p=>(p[k]-r.minimum)*2625.49963948)):[f.map(p=>solvent?p.clearance:pairs?p.interaction:p.delta)];
    const ys=series.flat(),x0=Math.min(...xs),x1=Math.max(...xs),max=Math.max(...ys),min=Math.min(...ys);
    const x=j=>x1===x0?470:120+(xs[j]-x0)/(x1-x0)*710;
    const y=v=>max===min?232:394-(v-min)/(max-min)*310;
    canvas.width=882;canvas.height=504;c.fillStyle='#f3f7fc';c.fillRect(0,0,882,504);
    const label=(s,x,y,align='left',color='#46607d',size=23)=>{c.fillStyle=color;c.textAlign=align;c.font='500 '+size+'px "Segoe UI",sans-serif';c.fillText(s,x,y,align==='right'?104:790)};
    label(solvent?t('Shortest contact · Å','最短接触距離 · Å'):pairs?'ΔEᵢₙₜ · kJ/mol':cross?'A  /  B  ·  kJ/mol':'ΔE · kJ/mol',32,44,'left','#162d47',28);
    if(cross){label('A',655,44,'center','#007f88',28);label('B',745,44,'center','#be575f',28)}
    const format=n=>Number(n.toPrecision(4)).toString();
    for(let j=0;j<=4;j++){
      if(max===min&&j!==2)continue;
      const z=min+(max-min)*j/4,h=y(z);
      c.fillStyle='#d7e2ed';c.fillRect(120,h,710,2);label(format(z),105,h+7,'right');
    }
    for(const [k,values] of series.entries()){
      const color=k?'#be575f':'#007f88';
      c.strokeStyle=color;c.lineWidth=4;c.beginPath();values.forEach((v,j)=>j?c.lineTo(x(j),y(v)):c.moveTo(x(j),y(v)));c.stroke();
      for(const [j,v] of values.entries()){
        c.fillStyle=f[j].converged===false?'#d37e09':color;c.beginPath();c.arc(x(j),y(v),j===i?12:f.length<50?6:3,0,2*Math.PI);c.fill();
        if(i===j){c.strokeStyle='white';c.lineWidth=4;c.stroke()}
      }
    }
    label(format(x0),120,435,'center');if(x1!==x0)label(format(x1),830,435,'center');
    const title=r.failedTS?t('TS iteration','TS 反復'):({irc:'IRC · √u Å',neb:t('Path length · Å','経路長 · Å'),scan:r.expression,solvate:t('Solvent molecules','溶媒分子数'),conformers:t('Energy rank','エネルギー順位'),interactions:t('Energy rank','エネルギー順位')})[r.task]||t('Iteration','反復回数');
    label(title,460,478,'center','#162d47',25);
    return xs.map((_,j)=>x(j)/882);
  }
  function description(r){
    const a=[];
    if(r.converged!==undefined)a.push(r.converged?t('Converged','収束'):t('Unconverged · inspect residuals','未収束・残差を確認'));
    if(r.task==='neb'){
      a.push('CI-NEB '+(r.residual==null?t('off','無効'):exp(r.residual)+' Ha/Å'));
      a.push(t('Band peak','バンド内の山')+' '+display(r.barrier)+' / '+display(r.reverseBarrier)+' kJ/mol');
    }
    if(r.ts){
      a.push((r.tsVerified?t('First-order saddle','一次鞍点'):t('Unverified saddle','鞍点未確認'))+' · '+display(r.ts.energy,10)+' Ha');
      a.push(t('Imaginary modes','虚振動')+' '+r.order+' · '+display(r.frequencies[0],1)+' cm⁻¹');
      if(r.tsVerified&&r.tsBarrier!=null)a.push('ΔE‡ '+display(r.tsBarrier)+' / '+display(r.reverseTSBarrier)+' kJ/mol');
    }
    if(r.branches)a.push(r.branches.map(b=>b.status+' '+exp(b.gradient)).join(' / '));
    if(r.spinSquared)a.push('⟨S²⟩ '+r.spinSquared.map(x=>display(x)).join(' / '));
    if(r.contaminated)a.push(t('Warning · spin contamination above 0.1','注意・スピン汚染が 0.1 を超えています'));
    if(r.task==='scan')a.push(t('Converged points','収束点')+' '+r.frames.filter(f=>f.converged).length+'/'+r.frames.length);
    if(r.rotors)a.push(t('Rotors','回転軸')+' '+r.rotors.map(a=>a.map(i=>i+1).join('–')).join(', ')+' · '+(r.relaxed?t('Relaxed','最適化済み'):t('Rigid','剛体'))+' · '+r.temperature+' K');
    if(r.failed!=null)a.push(t('Skipped','除外')+' '+r.failed);
    if(r.duplicates!=null)a.push(t('Duplicates','重複')+' '+r.duplicates);
    if(r.monomers)a.push('Eₐ '+display(r.monomers[0],8)+'  Eᵦ '+display(r.monomers[1],8)+' Ha');
    if(r.settings.method)a.push((r.referenceMethods?.join(' + ')||r.settings.method).toUpperCase()+' / '+r.settings.basisSet.toUpperCase());
    return a.join('   ·   ');
  }
  function open(task='ts',initial,cache){
    const tasks={ts:t('Transition state · mode following','遷移状態・モード追跡'),neb:t('2 / 3 structures · CI-NEB → TS','2 / 3 構造・CI-NEB → TS'),
      irc:t('IRC · both directions','IRC・両方向'),opt:t('Constrained optimization','拘束付き構造最適化'),scan:t('Relaxed coordinate scan','緩和スキャン'),
      mecp:t('Spin crossing · MECP candidate','スピン交差・MECP 候補'),conformers:t('Conformer search','配座探索'),solvate:t('Solvent packing','溶媒配置'),interactions:t('Pair interaction search','分子対相互作用探索')};
    const help={
      ts:t('Start near a saddle. Follow one Hessian mode uphill, then verify curvature. Up to 10 atoms.','鞍点近傍からヘッセ行列の1モードを上り、曲率を確認します。10原子まで。'),
      neb:t('Keep atom order identical. Supply optimized endpoints and optionally a midpoint. Set band steps to 0 for interpolation only before optional TS refinement.','最適化済みの両端と任意の中間構造を同一の原子順で入力。バンド反復 0 では補間後に任意で TS 精密化します。'),
      irc:t('A first-order saddle is required. Refine it, then trace both mass-weighted downhill paths. Verify endpoints separately.','一次鞍点を精密化後、質量加重座標で両方向へ下ります。終点の極小確認は別途行います。'),
      opt:t('One rule per line. Atom numbers start at 1. Angles and torsions in degrees. Distances in Å.','各行に拘束を1つ指定。原子番号は1から。角度と二面角は度、距離は Å。'),
      scan:t('One coordinate is scanned while others relax under any fixed rules. Each point starts from the previous structure.','指定座標を変化させ、各点で他の自由度を拘束下で緩和。前の点の構造から開始。'),
      mecp:t('Seek zero gap and zero seam gradient. Check spin contamination. No spin–orbit coupling or minimum test.','エネルギー差と交差面内の勾配をゼロに近づけます。スピン汚染に注意。スピン軌道相互作用と極小判定は含みません。'),
      conformers:t('Sample non-ring torsions and cluster by aligned RMSD. Weights use electronic energies of retained samples only.','非環状の回転軸を探索して重ね合わせ RMSD で重複を除きます。重みは採択構造の電子エネルギーのみから算出。'),
      solvate:t('Rigid neutral solvent. Geometric contact filtering only. No energy, density or equilibration.','中性溶媒を剛体として幾何学的に配置。エネルギー、密度調整、平衡化は含みません。'),
      interactions:t('Two rigid closed-shell molecules. Rank random contact poses by E(AB) − E(A) − E(B). No BSSE correction.','閉殻の剛体分子対の接触配置を E(AB) − E(A) − E(B) で比較。BSSE 未補正。')};
    const m=state.m,run=t('Calculate','計算する'),play=t('Play','再生');
    show(t('Reaction paths & ensembles','反応経路と分子集団'),'',[
      '<div id="pathSetup">',grid(select(t('Search','探索方法'),'pathTask',tasks),button('Demo',t('Load example','例を読み込む'))),
      '<div class="note" id="pathTip"></div><details id="pathInput" open><summary style="cursor:pointer">'+t('Geometries & conditions','構造と計算条件')+'</summary>',
      grid(area('Start',t('Start · XYZ Å','初期構造 · XYZ Å')),only('neb',area('Product',t('Product · XYZ Å','生成物 · XYZ Å'))),
      only('neb',area('Guess',t('Midpoint · optional','中間構造・任意'))),only('solvate interactions',area('Guest',t('Solvent / partner · XYZ Å','溶媒 / 相手分子 · XYZ Å')))),
      '<div class="row" style="flex-wrap:wrap">'+button('Current',t('Use workspace geometry','作業中の構造を使用'))+button('Import',t('Read XYZ…','XYZ 読み込み…'))+
      '<select id="pathDestination" aria-label="XYZ target"><option value="Start">Start</option><option value="Product">Product</option><option value="Guess">Midpoint</option><option value="Guest">Partner</option></select><input id="pathFile" type="file" accept=".xyz,.txt" hidden></div>',
      grid(num('Charge',t('Charge','電荷'),m.charge||0),num('Spin',t('Multiplicity','多重度'),m.multiplicity||1),
      only('mecp',num('SpinB',t('Multiplicity B','多重度 B'),3)),only('interactions',num('ChargeB',t('Partner charge','相手の電荷'),0))),
      only('ts neb irc scan opt mecp interactions conformers',grid(select(t('Method','手法'),'pathMethod',{rhf:'RHF',uhf:'UHF',mp2:'MP2','scs-mp2':'SCS-MP2'}),
      select(t('Basis','基底関数'),'pathBasis',{'sto-3g':'STO-3G','3-21g':'3-21G','6-31g':'6-31G'}),check('Frozen',t('Frozen core · MP2','凍結内殻 · MP2')))),
      only('neb',grid(num('Images',t('Images','経路点'),7),num('Band',t('Band steps','バンド反復'),20),num('Spring',t('Spring · Ha/Å²','ばね · Ha/Å²'),.25),num('BandTol',t('Band force · Ha/Å','収束力 · Ha/Å'),.0015),
      check('Align',t('Align structures','重ね合わせ'),true),check('Refine',t('Refine TS','TS 精密化'),true))),
      only('ts irc',num('Mode',t('Starting mode · 1 = lowest','初期モード · 1 が最低'),1)),
      only('ts irc neb',num('Trust',t('TS step limit · Å','TS ステップ上限 · Å'),.09)),
      only('irc',grid(num('Branches',t('Steps per side','片側ステップ数'),32),num('Length',t('Step · √u Å','刻み · √u Å'),.055))),
      only('mecp',grid(num('Gap',t('Gap tolerance · Ha','許容差 · Ha'),.00001),check('RHF',t('RHF for singlet','一重項に RHF を使用'),true))),
      only('scan',grid(text('Expression',t('Coordinate','走査座標'),'D(1,2)'),num('Lo',t('From','開始'),.85),num('Hi',t('To','終了'),1.15),num('Points',t('Points','点数'),7))),
      only('scan opt',area('Rules',t('Fixed rules · optional','固定条件・任意'),3),'<div class="small">FIX 1 3  ·  D(1,2)−D(2,3)=0.1  ·  A(1,2,3)=107  ·  T(1,2,3,4)=60</div>'),
      only('conformers solvate interactions',grid(num('Samples',t('Samples / count','試行数 / 分子数'),12),num('Seed',t('Random seed','乱数シード'),41))),
      only('solvate interactions',num('Contact',t('Contact · × vdW','接触係数 · × vdW'),.84)),
      only('conformers',grid(text('Rotor',t('Rotor · e.g. 2,3 · blank = all','回転軸 · 例 2,3 · 空欄で全て')),num('Temp','K',298.15),num('RMSD','RMSD · Å',.1),
      check('Relax',t('Relax top candidates','上位候補を最適化')),num('RefineN',t('Top N','上位数'),4))),
      only('ts neb irc opt scan mecp conformers',grid(num('Max',t('Iteration limit','最適化反復上限'),24),num('Tol',t('Gradient tolerance','勾配許容値'),.0001))),
      '</details></div>',bar('<span class="small" role="status" id="pathStatus" style="overflow-wrap:anywhere"></span>'+button('Run',run,'primary')),
      '<div id="pathResults" hidden><div id="pathSummary" class="note"></div>',
      gridCanvas(),'<div id="pathInfo" class="small" style="font-variant-numeric:tabular-nums"></div>',
      bar(button('Play',play)+'<input id="pathSlider" type="range" min="0" style="min-width:75px;flex:1" aria-label="Frame">'+button('Focus',t('Key frame','注目点'))),
      '<div class="row" style="flex-wrap:wrap">'+button('Use',t('Open structure','構造を開く'))+button('CSV','CSV')+button('XYZ','XYZ')+
      button('Saddle','TS · XYZ')+button('IRC',t('TS → IRC setup','TS → IRC 設定'))+'</div><div id="pathLandscape"></div></div>'
    ].join(''),true);
    function gridCanvas(){
      return '<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,270px),1fr));gap:8px;align-items:center"><canvas style="width:100%;border-radius:12px;cursor:crosshair;touch-action:pan-y" id="pathChart" aria-label="Profile"></canvas><div class="trajScene"><canvas id="pathScene" aria-label="3D"></canvas></div></div>';
    }
    const root=by('Results'),observer=new MutationObserver(()=>{if(!root.isConnected)dispose()});
    let w=null,r=null,timer=null,painter=null,locations=[],alive=true,landscape=null;
    function stop(){clearInterval(timer);timer=null;if(root.isConnected)by('Play').textContent=play}
    function end(){
      w?.terminate();w=null;
      if(root.isConnected){by('Setup').inert=false;by('Run').textContent=run}
    }
    function reset(){
      stop();end();painter?.dispose();painter=null;landscape?.dispose();landscape=null;r=null;root.hidden=true;
      if(root.isConnected)by('Status').textContent='';
    }
    function dispose(){
      if(!alive)return;
      alive=false;reset();observer.disconnect();panel.removeEventListener('close',dispose);
    }
    panel.addEventListener('close',dispose);observer.observe(panel,{childList:true});
    const type=()=>value('Task');
    const set=(k,v)=>{by(k).value=v};
    function options(){
      const key=type();
      by('Tip').textContent=help[key];
      for(const el of by('Setup').querySelectorAll('[data-path]'))el.hidden=!el.dataset.path.split(' ').includes(key);
      by('Method').disabled=key==='mecp';
      if(key==='mecp')set('Method','uhf');
      for(const option of by('Destination').options)option.hidden=by(option.value).closest('[hidden]')!==null;
      if(by('Destination').selectedOptions[0]?.hidden)set('Destination','Start');
    }
    function useMolecule(m){
      set('Start',xyz(m.atoms));set('Charge',m.charge||0);set('Spin',m.multiplicity||1);
      set('Basis',m.basisSet||'sto-3g');if(!value('Basis'))set('Basis','sto-3g');
      set('Method',m.method||'rhf');if(!value('Method'))set('Method','rhf');
      by('Frozen').checked=!!m.frozenCore;options();
    }
    function demo(){
      reset();
      const start={neb:nh(.425977),ts:nh(0,1.015),irc:nh(0,.974),
        mecp:[{el:'C',x:0,y:0,z:0},{el:'H',x:.85,y:.67,z:0},{el:'H',x:-.85,y:.67,z:0}],
        conformers:[{el:'H',x:-.9,y:.93,z:0},{el:'O',x:-.725,y:0,z:0},{el:'O',x:.725,y:0,z:0},{el:'H',x:.9,y:-.34,z:.87}]};
      useMolecule({atoms:start[type()]||Ensemble.water});
      set('Guest',xyz(Ensemble.water));set('Product',xyz(nh(-.425977)));
      set('Guess','');set('Rules',type()==='opt'?'D(1,2)-D(1,3)=0.02\nA(2,1,3)=107':'');
      set('Expression','D(1,2)');set('Rotor','');
      const defaults={Mode:1,Images:7,Band:20,Spring:.25,BandTol:.0015,Trust:.09,Branches:32,Length:.055,Gap:.00001,
        SpinB:3,ChargeB:0,Lo:.85,Hi:1.15,Points:7,Samples:12,Seed:41,Contact:.84,Temp:298.15,RMSD:.10,RefineN:4,Max:24,Tol:.0001};
      Object.entries(defaults).forEach(([k,v])=>set(k,v));
      by('Align').checked=by('Refine').checked=by('RHF').checked=true;by('Relax').checked=false;
      by('Input').open=true;globalThis.captureConditions?.();
    }
    const read=k=>Molecule.parseXYZ(value(k)).atoms;
    function spec(){
      const task=type(),params={task,atoms:read('Start'),method:value('Method'),basisSet:value('Basis'),frozenCore:by('Frozen').checked};
      const numbers={charge:'Charge',multiplicity:'Spin',maxSteps:'Max',tolerance:'Tol',mode:'Mode',trust:'Trust',
        secondSpin:'SpinB',gapTolerance:'Gap',images:'Images',bandSteps:'Band',bandTolerance:'BandTol',spring:'Spring',
        steps:'Branches',step:'Length',samples:'Samples',seed:'Seed',rmsd:'RMSD',temperature:'Temp',refineCount:'RefineN',
        contact:'Contact',guestCharge:'ChargeB',lo:'Lo',hi:'Hi',points:'Points'};
      for(const [key,k] of Object.entries(numbers))if(!by(k).closest('[hidden]')){
        if(!value(k))throw Error(t('Enter a number for ','数値を入力 ')+key);
        params[key]=+value(k);
      }
      if(task==='neb')Object.assign(params,{product:read('Product'),guess:value('Guess')?read('Guess'):null,alignFrames:by('Align').checked,refine:by('Refine').checked});
      if(task==='mecp')params.restrictSinglet=by('RHF').checked;
      if(task==='scan'||task==='opt')Object.assign(params,{constraints:value('Rules').replace(/−/g,'-'),expression:value('Expression').replace(/−/g,'-')});
      if(task==='solvate'||task==='interactions')params.guest=read('Guest');
      if(task==='conformers'){
        params.relax=by('Relax').checked;
        if(value('Rotor')){
          const ids=value('Rotor').split(/[,\s]+/).map(k=>Number(k)-1);
          if(ids.length!==2||ids.some(k=>!Number.isInteger(k)))throw Error(t('Choose one bond, e.g. 2,3','1本の結合を指定してください。例 2,3'));
          params.rotor=ids;
        }
        if(m.links&&value('Start')===xyz(m.atoms).trim())params.links=m.links;
      }
      return params;
    }
    const index=()=>+value('Slider');
    function draw(i){
      if(!r)return;
      set('Slider',i);
      const f=r.frames[index()],a=[(index()+1)+' / '+r.frames.length,'s '+display(f.coordinate,4)];
      if(Number.isFinite(f.energy))a.push(display(f.energy,10)+' Ha','ΔE '+display(f.delta)+' kJ/mol');
      if(f.population!=null)a.push(t('Weight','重み')+' '+display(100*f.population,2)+' %');
      if(f.angles)a.push(t('Trial rotation','初期回転')+' '+f.angles.map(v=>display(v,1)+'°').join(', '));
      if(f.gap!=null)a.push('A '+display(f.energyA,8)+'  B '+display(f.energyB,8)+' Ha','Δ '+exp(f.gap)+' Ha');
      if(f.clearance!=null)a.push('dₘᵢₙ '+display(f.clearance)+' Å');
      if(f.interaction!=null)a.push('ΔEᵢₙₜ '+display(f.interaction)+' kJ/mol');
      if(f.gradient!=null)a.push('‖g‖∞ '+exp(f.gradient));
      if(f.residual!=null)a.push(t('Residual','残差')+' '+exp(f.residual));
      if(f.frequency!=null)a.push(display(f.frequency,1)+' cm⁻¹');
      if(f.converged===false)a.push(t('Unconverged','未収束'));
      by('Info').textContent=a.join('   ·   ');
      landscape?.select(index());
      locations=profile(by('Chart'),r,index());
      if(!painter){
        painter=Renderer.create(by('Scene'),null,()=>{},()=>{});
        painter.load({atoms:f.atoms},false);painter.state.finish=view.finish;
      }else if(painter.state.atoms.length!==f.atoms.length)painter.load({atoms:f.atoms,angle:painter.state.angle},false);
      painter.state.atoms=f.atoms;painter.state.bonds=Molecule.bonds(f.atoms);painter.draw(false);
    }
    function status(msg){if(root.isConnected)by('Status').textContent=msg}
    function launch(){
      if(w){reset();status(t('Cancelled','中止しました'));return}
      reset();
      try{
        globalThis.captureConditions?.();
        const pathways=spec(),restore=TaskDesk.options('path');
        const kind=value('Task');
        TaskDesk.launch({title:tasks[kind],input:{pathways},level:[pathways.method,pathways.basisSet].filter(Boolean).join(' / '),
          progress:p=>p.stage+' · '+p.iteration+' / '+p.total+(p.gradient!=null?'   ‖g‖∞ '+exp(p.gradient):p.residual!=null?'   ‖F‖∞ '+exp(p.residual):''),
          configure:()=>{open(kind);restore()},present:result=>open(kind,null,{restore,result})});
      }catch(e){end();status(e.message)}
    }
    by('Setup').oninput=e=>{if(e.target!==by('Destination')&&e.target!==by('File'))reset()};
    by('Task').onchange=()=>{reset();options();by('Input').open=true;globalThis.captureConditions?.()};
    by('Demo').onclick=demo;
    by('Current').onclick=()=>{reset();useMolecule({...m,method:state.method});globalThis.captureConditions?.()};
    by('Import').onclick=()=>by('File').click();
    by('File').onchange=async()=>{
      const file=by('File').files[0],dest=value('Destination');set('File','');if(!file)return;
      try{
        if(file.size>128*1024)throw Error('XYZ ≤ 128 KiB');
        const atoms=Molecule.parseXYZ(await file.text()).atoms;
        if(!alive||!root.isConnected||w)return;
        reset();set(dest,xyz(atoms));globalThis.captureConditions?.();
      }catch(e){status(e.message)}
    };
    by('Run').onclick=launch;
    by('Chart').onpointerdown=by('Chart').onpointermove=e=>{
      if(!r||!(e.buttons&1))return;
      const bounds=by('Chart').getBoundingClientRect(),u=(e.clientX-bounds.left)/bounds.width;
      stop();draw(locations.reduce((j,v,k)=>Math.abs(v-u)<Math.abs(locations[j]-u)?k:j,0));
    };
    by('Slider').oninput=()=>{stop();draw(index())};
    by('Play').onclick=()=>{
      if(timer){stop();return}
      by('Play').textContent=t('Pause','一時停止');timer=setInterval(()=>draw((index()+1)%r.frames.length),375);
    };
    by('Focus').onclick=()=>{stop();draw(r.focus)};
    by('CSV').onclick=()=>download('aether-'+r.task+'.csv',Pathways.csv(r),'text/csv');
    by('XYZ').onclick=()=>download('aether-'+r.task+'.xyz',Pathways.xyz(r),'chemical/x-xyz');
    by('Saddle').onclick=()=>download(r.tsVerified?'saddle.xyz':'candidate.xyz',Pathways.xyz({task:'ts',frames:[r.ts]}),'chemical/x-xyz');
    by('IRC').onclick=()=>{
      const input={...r.settings,atoms:r.ts.atoms};
      reset();set('Task','irc');set('Mode',1);useMolecule(input);by('Input').open=true;globalThis.captureConditions?.();
    };
    by('Use').onclick=()=>{
      const s={...r.settings},frame={...s,name:'Aether '+r.task+' '+(index()+1),atoms:r.frames[index()].atoms};
      if(r.referenceMethods)s.method=r.referenceMethods[0];
      dispose();close();openMolecule(frame,{method:s.method||'rhf',run:false});
    };
    set('Task',task);set('Guest',xyz(Ensemble.water));useMolecule({...m,method:state.method});
    globalThis.restoreConditions?.('pathways');set('Task',task);options();
    if(initial){
      useMolecule(initial);
      if(initial.product)set('Product',xyz(initial.product));
      if(initial.guess)set('Guess',xyz(initial.guess));
      globalThis.captureConditions?.();
    }
    if(cache){
      cache.restore();options();
          r=cache.result;by('Input').open=false;root.hidden=false;
          status((r.evaluations||'')+(r.evaluations?t(' energy evaluations',' 回のエネルギー評価'):''));
          by('Summary').textContent=description(r);
          if(r.task==='neb')Object.assign(by('Chart').dataset,{
            barrierKjMol:r.barrier,converged:r.bandConverged,points:r.frames.length
          });
          by('Slider').max=r.frames.length-1;by('Play').disabled=r.frames.length<2;
          by('Saddle').hidden=!r.ts;by('IRC').hidden=!r.tsVerified||r.task==='irc';
          landscape=globalThis.PESLandscape?.attach(by('Landscape'),r,i=>{stop();draw(i)},r.focus);
          draw(r.focus);

    }
  }
  globalThis.openPathway=open;
  for(const [action,task] of Object.entries({pathways:'ts',pathTS:'ts',pathNEB:'neb',pathIRC:'irc',pathConstraints:'opt',pathScan:'scan',
    pathMECP:'mecp',conformers:'conformers',solvate:'solvate',interactions:'interactions'}))actions[action]=()=>open(task);
})();
