'use strict';
;(() => {
  const titles={md:'古典分子動力学',bomd:'Born–Oppenheimer MD',qmmm:'QM/MM 分子動力学'};
  const methods={rhf:'RHF',uhf:'UHF',mp2:'MP2','scs-mp2':'SCS-MP2'};
  const bases={'sto-3g':'STO-3G','3-21g':'3-21G','6-31g':'6-31G'};
  const names={nve:'NVE · Velocity Verlet',langevin:'Langevin · BAOAB',berendsen:'Berendsen'};
  const button=(id,text,cls='btn')=>'<button id="'+id+'" class="'+cls+'">'+text+'</button>';
  const group=html=>'<div class="split">'+html+'</div>';
  const numeric=(id,title,value,extra='step="any"')=>field(title,'md'+id,value,'number',extra);
  const area=(id,title,n)=>'<label>'+title+'<textarea id="md'+id+'" class="mono" rows="'+n+'" spellcheck="false"></textarea></label>';
  const get=id=>$('#md'+id);
  const pick=id=>get(id).value;
  const set=(id,v)=>get(id).value=v;
  const saveFields=()=>{if(typeof captureConditions==='function')captureConditions()};
  const indexList=raw=>raw.trim()?raw.trim().split(/[\s,、]+/).map(s=>Number(s)-1):[];
  const textXYZ=a=>a.map(p=>[p.el,p.x,p.y,p.z].join(' ')).join('\n');
  const water=Molecule.library.find(a=>a.name==='Water').atoms;
  const dimer=water.concat(water.map(a=>({el:a.el,x:a.x,y:a.y+3,z:a.z})));
  function argon(){
    const out=[];
    for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let k=0;k<4;k++){
      if((i+j+k)%2===0)out.push({el:'Ar',x:(i-1.5)*2.7,y:(j-1.5)*2.7,z:(k-1.5)*2.7});
    }
    return out;
  }
  function editField(ff,offset){
    if(!ff||!Array.isArray(ff.charges))throw Error('力場 JSON の charges を確認してください。');
    for(const [key,n] of [['bonds',2],['angles',3]]){
      if(ff[key]==null)ff[key]=[];
      if(!Array.isArray(ff[key]))throw Error('力場の結合と角度は配列で指定してください。');
      ff[key]=ff[key].map(row=>row.map((x,i)=>i<n?x+offset:x));
    }
    return ff;
  }
  function driveEditor(){
    return '<details id="mdDrivePanel"><summary>ばね・固定・回転駆動</summary>'+
      '<div class="trajScene"><canvas id="mdPreview" aria-label="Atom picker"></canvas><span id="mdChosen" class="pill"></span></div>'+
      '<p>原子をクリックして選択します。背景で選択を解除します。</p>'+
      group(field('選択する原子番号','mdPick','1 2')+numeric('K','力定数（kJ/mol/Å²）',500))+
      bar(button('mdBind','ばねを追加')+button('mdPin','アンカーを追加')+button('mdFix','選択原子を固定')+button('mdSpin','回転させる'))+
      field('固定原子番号（空白で区切る）','mdFrozen')+
      area('Springs','ばね [i, j, r₀, k]',2)+area('Anchors','アンカー [i, x, y, z, k]',2)+
      select('回転駆動','mdDrive',{off:'無効',on:'回転する目標点につなぐ'})+
      '<div id="mdMotorFields">'+field('回転させる原子番号','mdRotor','2')+
      group(field('軸の中心（Å）','mdOrigin','0 0 0')+field('軸の方向','mdAxis','0 0 1')+
        numeric('Rate','角速度（°/ps）',360)+numeric('TorqueK','回転用の力定数（kJ/mol/Å²）',500))+
      '<p>目標点を回転させて外部から仕事を加えます。全エネルギーは保存されません。</p></div>'+
      '<p>原子番号は 1 から。ばねの自然長とアンカーの座標は Å です。追加後に数値を編集できます。周期境界は使えません。</p></details>';
  }
  function bindDrive(atoms){
    const block=get('DrivePanel');
    let preview;
    function sync(){
      if(!preview||!block.open)return;
      const chosen=indexList(pick('Pick')).filter(i=>Number.isInteger(i)&&preview.state.atoms[i]);
      preview.state.selected=chosen;
      get('Chosen').textContent=chosen.map(i=>preview.state.atoms[i].el+(i+1)).join(' · ')||'—';
      preview.draw(false);
    }
    function picked(i){
      const list=new Set(indexList(pick('Pick')));
      if(i==null)list.clear();
      else if(list.has(i))list.delete(i);else list.add(i);
      set('Pick',[...list].map(x=>x+1).join(' '));sync();saveFields();
    }
    function reset(){
      if(!block.open)return;
      try{
        const a=atoms();
        if(!preview)preview=Renderer.create(get('Preview'),null,picked,()=>{});
        preview.load({atoms:a},false);preview.state.finish=view.finish;sync();
      }catch(e){notify(e.message)}
    }
    clearPlayback=()=>preview?.dispose();
    block.ontoggle=reset;
    get('XYZ').addEventListener('change',reset);
    get('Pick').oninput=sync;
    const showMotor=()=>get('MotorFields').hidden=pick('Drive')!=='on';
    get('Drive').onchange=showMotor;
    showMotor();
    for(const key of ['Bind','Pin','Fix','Spin'])get(key).onclick=()=>{
      try{
        const a=atoms(),sel=[...new Set(indexList(pick('Pick')))],k=+pick('K');
        if(!sel.length||!sel.every(i=>Number.isInteger(i)&&a[i]))throw Error('原子を選択してください。');
        if(!(k>0))throw Error('力定数は正の値にしてください。');
        const ids=sel.map(i=>i+1).join(' ');
        if(key==='Fix')set('Frozen',ids);
        if(key==='Bind'){
          if(sel.length!==2)throw Error('ばねの両端に使う原子を 2 個選択してください。');
          const [i,j]=sel;
          const rows=JSON.parse(pick('Springs')||'[]');
          rows.push([i+1,j+1,+Molecule.distance(a[i],a[j]).toFixed(7),k]);
          set('Springs',JSON.stringify(rows));
        }
        if(key==='Pin'){
          const rows=JSON.parse(pick('Anchors')||'[]');
          for(const i of sel)rows.push([i+1,a[i].x,a[i].y,a[i].z,k]);
          set('Anchors',JSON.stringify(rows));
        }
        if(key==='Spin'){
          set('Drive','on');set('Rotor',ids);set('TorqueK',k);
          const center=['x','y','z'].map(c=>sel.reduce((s,i)=>s+a[i][c],0)/sel.length);
          if(sel.length>1)set('Origin',center.map(v=>+v.toFixed(7)).join(' '));
          showMotor();
        }
        saveFields();
      }catch(e){notify(e.message)}
    };
    return {reset,showMotor};
  }
  function driveInputs(){
    const rows=(id,n)=>{
      const a=JSON.parse(pick(id).trim()||'[]');
      if(!Array.isArray(a))throw Error('ばねとアンカーは配列で指定してください。');
      return a.map(row=>row.map((v,i)=>i<n?v-1:v));
    };
    const vec=id=>pick(id).trim().split(/[\s,]+/).map(Number);
    return {springs:rows('Springs',2),anchors:rows('Anchors',1),motor:pick('Drive')==='on'?
      {atoms:indexList(pick('Rotor')),axis:vec('Axis'),origin:vec('Origin'),speed:+pick('Rate'),k:+pick('TorqueK')}:null};
  }
  let last=null;
  function configure(mode) {
    const m=state.m,quantum=mode!=='md',hybrid=mode==='qmmm';
    const presets={current:'作業中の分子',water:'水分子',dimer:'水二量体',hydrogen:'水素分子',ar:'Ar × 32 · 周期境界'};
    if(quantum)delete presets.ar;
    if(hybrid){delete presets.hydrogen;delete presets.water}
    const ff=hybrid?{water:'SPC/Fw · 水',custom:'個別に指定'}:{water:'SPC/Fw · 水',argon:'Lennard-Jones · Ar',network:'初期構造のばねモデル',custom:'個別に指定'};
    show(titles[mode],'',bar('<span class="pill" id="mdSystem"></span>'+(last?button('mdPrevious','直前の軌跡','link'):''))+
      '<div class="row">'+Object.keys(titles).map(k=>button('mdOpen'+k,{md:'MD',bomd:'BOMD',qmmm:'QM/MM'}[k],k===mode?'btn primary':'btn')).join('')+'</div>'+
      group(select('初期構造','mdPreset',presets)+select('温度制御','mdThermostat',names)+
      numeric('Steps','ステップ数',100,'min="1" max="1000000"')+numeric('Dt','時間刻み（fs）',.2)+
      numeric('Temp','温度（K）',298.15)+numeric('Tau','緩和時間（fs）',50))+
      (quantum?group(select('電子状態','mdMethod',methods)+select('基底関数','mdBasis',bases)+
        numeric('Charge',hybrid?'QM 領域の電荷':'電荷',0,'step="1"')+numeric('Multi','多重度',1,'min="1" step="1"')+
        select('MP2 の内殻','mdCore',{all:'相関に含める',frozen:'凍結'})):'')+
      (hybrid?field('QM 原子番号（先頭は 1、空白で区切る）','mdQM','1 2 3')+
        '<p>MM の点電荷を電子状態に含めます。共有結合を分断せず、分子単位で領域を指定してください。</p>':'')+
      (mode==='bomd'?'':select('力場','mdModel',ff)+
        '<div id="mdFieldEdit"><details id="mdFieldBox"><summary>力場パラメーター</summary>'+
        area('Field','charges, sigma, epsilon, bonds, angles（原子番号は 1 から）',6)+
        button('mdGenerate','現在のモデルから個別設定を作る','link')+
        '<p>結合は [i, j, r₀, k]、角度は [i, j, k, θ₀, kθ]。距離は Å、平衡角は度、力定数は kJ/mol/Å² または kJ/mol/rad²。点電荷は e、ε は kJ/mol。</p></details></div>')+
      driveEditor()+'<details><summary>座標・初速度・記録間隔</summary>'+
      group(numeric('Seed','乱数種',12345,'step="1"')+numeric('Stride','記録間隔',1,'min="1" step="1"')+
        (quantum?'':numeric('Box','周期箱の一辺（Å）',0))+
        select('重心速度','mdCOM',{yes:'除去する',no:'保持する'}))+
      area('XYZ','全原子の座標（Å）',5)+area('Velocity','初速度の JSON 配列（Å/fs、空欄で自動）',2)+'</details>'+
      '<div class="note" id="mdInfo"></div>'+button('mdStart','この端末で計算','btn primary')+
      '<details><summary>再開ファイルから続ける</summary><p>ファイル内の座標、速度、力場、乱数の状態を復元します。上で指定したステップ数だけ追加します。</p>'+
      '<input type="file" id="mdResume" accept=".json,.gz,application/json,application/gzip"></details>',true);
    for(const key of Object.keys(titles))get('Open'+key).onclick=()=>{saveFields();configure(key)};
    if(last)get('Previous').onclick=()=>{saveFields();present(last)};
    const qm=()=>hybrid?indexList(pick('QM')):[];
    const atoms=()=>Molecule.parseXYZ(pick('XYZ')).atoms;
    const drive=bindDrive(atoms);
    function update(){
      let count=0;
      try{
        const structure=atoms();
        count=structure.length;
        get('System').textContent=Molecule.formula(structure);
      }catch{get('System').textContent='—'}
      const steps=+pick('Steps'),dt=+pick('Dt');
      get('Tau').disabled=pick('Thermostat')==='nve';
      if(quantum)get('Core').disabled=!pick('Method').includes('mp2');
      const model=get('Model')?.value;
      if(get('Field')){
        get('Field').parentElement.style.display=model==='custom'?'':'none';
        get('Generate').hidden=model==='custom';
        if(model==='custom')get('FieldBox').open=true;
      }
      const note=model==='network'?'初期の結合距離と隣接原子間距離を保つ調和ばねを使用します。実在物質の力場パラメーターではありません。':
        model==='argon'?'周期境界では箱の半分の距離で力とエネルギーを滑らかに切ります。':
        model==='water'?'水分子は伸縮と変角を許します。周期境界は使用しません。':'';
      get('Info').textContent=count+' 原子 · '+num(dt*steps,2)+' fs　'+note+' '+
        (quantum?'各ステップで電子状態を繰り返し計算します。小分子と短い時間から試してください。':'')+
        (pick('Thermostat')==='berendsen'?' Berendsen 法は厳密な正準分布を再現しません。':'');
    }
    function preset(){
      const p=pick('Preset'),own=p==='current';
      const a=own?m.atoms:p==='ar'?argon():p==='water'?water:p==='dimer'?dimer:Molecule.library.find(o=>o.name==='Hydrogen').atoms;
      set('XYZ',textXYZ(a));set('Velocity','');set('Frozen','');
      set('Springs','[]');set('Anchors','[]');set('Drive','off');set('Pick',a.length>1?'1 2':'1');
      drive.showMotor();drive.reset();
      set('Dt',p==='ar'?2:quantum ? .2 : .25);
      set('Temp',p==='ar'?90:298.15);
      set('Steps',quantum?(p==='hydrogen'?160:32):1000);
      set('Stride',quantum?1:4);
      set('Thermostat','nve');
      if(quantum){
        const priority=own&&!hybrid;
        set('Charge',priority?m.charge||0:0);set('Multi',priority?m.multiplicity||1:1);
        set('Method',+pick('Multi')!==1?'uhf':priority&&Object.hasOwn(methods,state.method)?state.method:'rhf');
        set('Basis',priority&&Object.hasOwn(bases,m.basisSet)?m.basisSet:'sto-3g');
        set('Core',m.frozenCore?'frozen':'all');
      }
      if(hybrid)set('QM',a.length>=4?'1 2 3':'1');
      if(!quantum)set('Box',p==='ar'?10.8:0);
      if(get('Model')){
        let model=a.every(v=>v.el==='Ar')&&!hybrid?'argon':'water';
        try{MD.field(a,model,qm())}catch{model=hybrid?'custom':'network'}
        set('Model',model);set('Field','');
        if(model==='custom')set('Field',JSON.stringify(editField(MD.field(a,'none'),1)));
      }
      update();
    }
    set('Preset',hybrid?'dimer':quantum&&m.atoms.length>5?'hydrogen':'current');
    preset();
    get('Preset').onchange=()=>{preset();saveFields()};
    for(const id of ['Thermostat','Method','Steps','Dt','XYZ','QM','Model'])if(get(id))get(id).oninput=update;
    if(get('Generate'))get('Generate').onclick=()=>{
      try{
        set('Field',JSON.stringify(editField(MD.field(atoms(),pick('Model'),qm()),1)));
        set('Model','custom');update();saveFields();
      }catch(e){notify(e.message)}
    };
    get('Start').onclick=()=>{
      try{
        saveFields();
        const a=atoms(),indices=qm();
        const params={...driveInputs(),atoms:a,mode,qm:indices,steps:+pick('Steps'),dt:+pick('Dt'),temperature:+pick('Temp'),
          tau:+pick('Tau'),thermostat:pick('Thermostat'),seed:+pick('Seed'),stride:+pick('Stride'),
          frozen:indexList(pick('Frozen')),removeCOM:pick('COM')==='yes',box:quantum?0:+pick('Box')};
        if(quantum)Object.assign(params,{method:pick('Method'),basisSet:pick('Basis'),charge:+pick('Charge'),multiplicity:+pick('Multi'),frozenCore:pick('Core')==='frozen'});
        if(get('Model'))params.forceField=pick('Model')==='custom'?editField(JSON.parse(pick('Field')), -1):MD.field(a,pick('Model'),indices);
        if(pick('Velocity').trim())params.velocities=JSON.parse(pick('Velocity'));
        start(params,mode);
      }catch(e){notify(e.message)}
    };
    get('Resume').onchange=async()=>{
      const file=get('Resume').files[0],control=get('Resume'),steps=+pick('Steps');
      if(!file)return;
      try{
        saveFields();
        const json=await decode(file);
        const resume=json.format==='aether.md.v1'?json.restart:json;
        if(!Object.hasOwn(titles,resume.settings?.mode))throw Error('再開ファイルを確認してください。');
        if(control.isConnected)start({resume,steps},resume.settings.mode);
      }catch(e){if(control.isConnected)notify(e.message)}
    };
    if(typeof restoreConditions==='function')restoreConditions(mode);
    update();
  }
  async function decode(file){
    let stream=file.stream();
    if(file.size>48*1024*1024)throw Error('再開ファイルは 48 MiB 以下にしてください。');
    if(/\.gz$/i.test(file.name))stream=stream.pipeThrough(new DecompressionStream('gzip'));
    const reader=stream.getReader(),chunks=[];let size=0;
    while(true){
      const {value,done}=await reader.read();
      if(done)break;
      if((size+=value.length)>48*1024*1024){await reader.cancel();throw Error('展開後のサイズが上限を超えました。')}
      chunks.push(value);
    }
    return JSON.parse(await new Blob(chunks).text());
  }
  function start(input,mode){
    const script=$('#compute').textContent+'\n;globalThis.onmessage=({data})=>{try{postMessage({result:MD.run(data,progress=>postMessage({progress}))})}catch(e){postMessage({error:e.message})}};';
    TaskDesk.launch({title:titles[mode],level:mode.toUpperCase(),input,source:script,stopId:'mdCancel',configure:()=>configure(mode),
      curve:{title:RunInsights.text('Temperature','温度'),x:'fs',y:'K',value:p=>[p.time,p.temperature]},
      progress:p=>p.step+' / '+p.steps+' · '+num(p.time,2)+' fs · '+num(p.temperature,2)+' K · '+num(p.total,5)+' kJ/mol',
      present:result=>{last=result;present(result)}});
  }
  const cols=['step','time','temperature','potential','kinetic','total','heat','error','motorWork'];
  const parts=['bonded','lj','electrostatic','quantum','embedding','spring','anchor','drive'];
  function csv(frames){
    const labels=['step','time_fs','temperature_K','potential_kJ_mol','kinetic_kJ_mol','total_kJ_mol','bath_heat_kJ_mol','error_kJ_mol',
      'motor_work_kJ_mol','bonded_kJ_mol','LJ_kJ_mol','MM_Coulomb_kJ_mol','QM_embedded_kJ_mol','embedding_included_kJ_mol',
      'springs_kJ_mol','anchors_kJ_mol','motor_kJ_mol'];
    return [labels.join(','),...frames.map(p=>[...cols.map(k=>p[k]),...parts.map(k=>p.meta?.[k])].join(','))].join('\r\n');
  }
  async function compact(name,value){
    const blob=new Blob([JSON.stringify(value)],{type:'application/json'});
    if(typeof CompressionStream!=='function')return download(name+'.json',blob);
    const packed=await new Response(blob.stream().pipeThrough(new CompressionStream('gzip'))).blob();
    download(name+'.json.gz',packed);
  }
  function chart(frames,key){
    const values=frames.map(p=>p[key]??p.meta[key]);
    const lo=Math.min(...values),hi=Math.max(...values),first=frames[0].time,span=frames.at(-1).time-first;
    const y=v=>lo===hi?60:102-82*(v-lo)/(hi-lo);
    const points=frames.map((p,i)=>num(18+520*(p.time-first)/span,2)+','+num(y(values[i]),2)).join(' ');
    return '<svg width="100%" viewBox="0 0 556 134" aria-label="MD" style="cursor:crosshair">'+
      '<rect width="556" height="134" rx="12" fill="#f4f7fc"/>'+
      '<g font-family="Segoe UI,sans-serif" fill="#516179" font-size="11"><text x="17" y="14">'+num(hi,5)+'</text>'+
      '<text x="17" y="117">'+num(lo,5)+'</text><text x="538" y="14" text-anchor="end">'+(key==='temperature'?'K':'kJ/mol')+'</text>'+
      '<text x="18" y="131">'+num(first,2)+' fs</text><text x="538" y="131" text-anchor="end">'+num(first+span,2)+' fs</text></g>'+
      '<path stroke="#ccd6e8" fill="none" d="M18 20H538 M18 61H538 M18 102H538"/>'+
      '<polyline points="'+points+'" fill="none" stroke="#2065bc" stroke-linejoin="round" stroke-width="1.5"/>'+
      '<path id="mdMarker" d="M0 17V110" stroke="#e46033" stroke-width="2"/></svg>';
  }
  function present(r){
    const {frames,settings:s}=r,mode=s.mode,unit='kJ/mol',file='Aether-'+mode+'-'+r.restart.step;
    const graphs={error:s.thermostat==='nve'?'エネルギー変化':'熱浴の授受を除いた変化',total:'全エネルギー',temperature:'温度',kinetic:'運動エネルギー',potential:'ポテンシャル'};
    if(mode==='qmmm')graphs.embedding='埋め込み相互作用';
    if(s.motor){graphs.error='外部仕事と熱を除いた変化';graphs.motorWork='回転駆動の仕事';graphs.drive='回転ばねのエネルギー'}
    if(s.springs.length)graphs.spring='ばねのエネルギー';
    if(s.anchors.length)graphs.anchor='アンカーのエネルギー';
    const summary=metric('平均温度',num(r.averageTemperature,1),'K')+
      metric('最大エネルギー誤差',num(r.maxEnergyError,6),unit)+
      metric('実行時間',num(r.elapsedMs/1000,3),'s')+
      metric('計算速度',num(s.steps*1000/Math.max(.01,r.elapsedMs),1),'step/s')+
      (r.electronicEvaluations?metric('電子状態の計算回数',r.electronicEvaluations,'回'):'')+
      metric('実際の記録間隔',r.stride,'step');
    show(titles[mode],'',bar('<span class="pill">'+names[s.thermostat]+' · '+s.dt+' fs</span>'+
      '<span class="pill">'+frames.length+' frames</span>')+
      '<div class="trajScene"><canvas id="mdCanvas" aria-label="MD"></canvas><span class="pill" id="mdCaption"></span></div>'+
      '<div class="row">'+button('mdPlay','停止')+'<input aria-label="Frame" type="range" style="min-width:80px;flex:1" id="mdFrame" min="0" max="'+(frames.length-1)+'" value="0">'+
      '<select id="mdSpeed" aria-label="Playback FPS">'+[5,12,24,48].map(n=>opt(n,n+' fps')).join('')+'</select></div>'+
      '<div class="mono" id="mdData"></div>'+select('時間変化','mdPlot',graphs)+'<div id="mdGraph"></div>'+
      bar(button('mdSVG','SVG')+button('mdPNG','PNG'))+
      '<details open><summary>計算の詳細</summary>'+summary+
      '<p>誤差は初期の全エネルギーからの変化です。温度制御中は熱浴との授受を差し引きます。 '+
      (s.motor?'回転駆動による外部仕事も差し引きます。全エネルギーは保存されません。 ':'')+
      (mode==='qmmm'?'埋め込み相互作用は QM エネルギーに含まれます。 ':'')+
      (s.box?'座標は周期箱の中央に折り返して表示します。':'')+'</p></details>'+
      bar(button('mdCSV','数値 CSV')+button('mdExport','軌跡 JSON')+button('mdXYZOut','軌跡 XYZ')+
        (globalThis.MediaExport?.supported()?button('mdVideo','動画 WebM'):''))+
      (frames.length>1?FrameExport.controls('mdOut'):'')+
      bar(button('mdRestart','再開データを保存')+button('mdMore','同じ長さを続ける'))+
      bar(button('mdAgain','条件を変更','link')+button('mdApply','表示中の構造を開く','btn primary')),true);
    Object.assign(get('Graph').dataset,{maxError:r.maxEnergyError,steps:s.steps,dt:s.dt,thermostat:s.thermostat});
    const painter=Renderer.create(get('Canvas'),null,()=>{},()=>{}),model=painter.state;
    painter.load({atoms:frames[0].atoms},false);
    model.finish=view.finish;
    set('Speed','24');
    let playing=!matchMedia('(prefers-reduced-motion: reduce)').matches,raf=0,lastTime=0,encoding;
    const frame=()=>frames[Number(pick('Frame'))];
    const cancelFrames=frames.length>1?FrameExport.bind('mdOut',{view:model,name:file,stop:()=>play(false),
      frames:frames.map(p=>({atoms:p.atoms,step:p.step,time:p.time,timeUnit:'fs',energy:p.total,energyUnit:unit,
        temperature:p.temperature,title:'Aether · '+mode.toUpperCase(),subtitle:names[s.thermostat],
        caption:p.time.toFixed(3)+' fs     ·     '+p.temperature.toFixed(2)+' K     ·     E = '+p.total.toFixed(6)+' '+unit}))}):null;
    clearPlayback=()=>{cancelFrames?.();cancelAnimationFrame(raf);encoding?.abort();painter.dispose()};
    function display(){
      const p=frame(),key=pick('Plot'),temp=key==='temperature';
      model.atoms=p.atoms;
      if(mode!=='md')model.bonds=Molecule.bonds(p.atoms);
      painter.draw(playing);
      get('Caption').textContent=num(p.time,2)+' fs · '+num(p.temperature,1)+' K';
      get('Data').textContent=p.step+' step　'+num(p[key]??p.meta[key],temp?2:6)+' '+(temp?'K':unit);
      const pos=18+520*(p.time-frames[0].time)/(frames.at(-1).time-frames[0].time);
      get('Marker').setAttribute('transform','translate('+pos+' 0)');
    }
    function plot(){get('Graph').innerHTML=chart(frames,pick('Plot'));display()}
    function loop(t){
      if(!playing)return;
      const period=1000/Number(pick('Speed'));
      if(t-lastTime>=period){
        set('Frame',(Number(pick('Frame'))+1)%frames.length);
        lastTime=t-(t-lastTime)%period;
        display();
      }
      raf=requestAnimationFrame(loop);
    }
    function play(active){
      cancelAnimationFrame(raf);
      playing=active;
      get('Play').textContent=active?'停止':'再生';
      if(active){lastTime=performance.now();raf=requestAnimationFrame(loop)}
      else display();
    }
    get('Graph').onclick=e=>{
      const svg=$('#mdGraph svg'),ctm=svg.getScreenCTM();
      if(!ctm)return;
      const x=new DOMPoint(e.clientX,e.clientY).matrixTransform(ctm.inverse()).x;
      const t=frames[0].time+(x-18)/520*(frames.at(-1).time-frames[0].time);
      set('Frame',frames.reduce((i,p,j)=>Math.abs(p.time-t)<Math.abs(frames[i].time-t)?j:i,0));
      play(false);
    };
    get('Frame').oninput=()=>play(false);
    get('Play').onclick=()=>play(!playing);
    get('Plot').onchange=plot;
    const figure=()=>{
      const key=pick('Plot'),name={temperature:'Temperature',total:'Total energy',kinetic:'Kinetic energy',potential:'Potential energy',
        error:'Energy drift',embedding:'Embedding interaction',motorWork:'Drive work',drive:'Drive energy',spring:'Spring energy',anchor:'Anchor energy'}[key];
      return AetherPlot.svg({xLabel:'Time (fs)',yLabel:name+(key==='temperature'?' (K)':' (kJ mol⁻¹)'),
        series:[{x:frames.map(p=>p.time),y:frames.map(p=>p[key]??p.meta[key])}]});
    };
    get('SVG').onclick=()=>download(file+'-'+pick('Plot')+'.svg',figure(),'image/svg+xml');
    get('PNG').onclick=()=>AetherPlot.downloadPNG(figure(),file+'-'+pick('Plot')+'.png').catch(e=>notify(e.message));
    get('CSV').onclick=()=>download(file+'.csv',csv(frames),'text/csv');
    get('XYZOut').onclick=()=>download(file+'.xyz',frames.map(p=>Molecule.toXYZ({name:p.step+' step, '+p.time+' fs, '+p.total+' kJ/mol',atoms:p.atoms})).join(''));
    get('Export').onclick=()=>compact(file,r).catch(e=>notify(e.message));
    get('Restart').onclick=()=>compact(file+'-restart',r.restart).catch(e=>notify(e.message));
    get('More').onclick=()=>start({resume:r.restart,steps:s.steps},mode);
    get('Again').onclick=()=>configure(mode);
    get('Apply').onclick=()=>{
      const {atoms,time}=frame();
      const charge=mode==='bomd'?s.charge:mode==='qmmm'?Math.round(s.charge+s.forceField.charges.reduce((a,c,i)=>a+(s.qm.includes(i)?0:c),0)):
        Math.round(s.forceField.charges.reduce((a,c)=>a+c,0));
      close();
      openMolecule({name:'MD · '+num(time,2)+' fs',atoms,charge,multiplicity:mode==='bomd'?s.multiplicity:1,basisSet:s.basisSet},
        {method:mode==='bomd'?s.method:'rhf',run:false});
    };
    const video=get('Video');
    if(video)video.onclick=async()=>{
      if(encoding){encoding.abort();return}
      play(false);
      encoding=new AbortController();
      const count=Math.min(240,frames.length);
      const selected=Array.from({length:count},(_,i)=>frames[Math.round(i*(frames.length-1)/(count-1))]);
      try{
        const blob=await MediaExport.video(model,{frames:selected,seconds:Math.min(30,Math.max(.25,count/Number(pick('Speed')))),signal:encoding.signal,
          onProgress:p=>video.textContent='中止 · '+Math.round(100*p)+'%'});
        if(video.isConnected)download(file+'.webm',blob);
      }catch(e){if(!encoding.signal.aborted&&video.isConnected)notify(e.message)}
      finally{video.textContent='動画 WebM';encoding=null}
    };
    plot();play(playing);
  }
  for(const key of Object.keys(titles))actions[key]=()=>configure(key);
})();
