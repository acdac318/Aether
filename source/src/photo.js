'use strict';
// An independent worker runs the excited-state job while the editor remains available.
;(()=>{
  const titles={vertical:'垂直励起・吸収スペクトル',scan:'励起状態の距離スキャン',trajectory:'励起状態の分子動力学'};
  const spins={singlet:'一重項',triplet:'三重項',both:'一重項と三重項'};
  const bases={'sto-3g':'STO-3G','3-21g':'3-21G','6-31g':'6-31G'};
  const control=(id,text,cls='btn')=>`<button id="${id}" class="${cls}">${text}</button>`;
  const number=(name,id,value,min,max,step=1)=>field(name,'photo'+id,value,'number',`min="${min}" max="${max}" step="${step}"`);
  const read=id=>$('#photo'+id).valueAsNumber;
  const idKey=m=>JSON.stringify([m.atoms,m.charge,m.multiplicity||1]);
  const palette=['#205dc2','#009082','#cb5627','#8b52cb','#315f68','#d03d7a'];
  let recent,settings;
  function configure(){
    const m=state.m,atoms=m.atoms,key=idKey(m),same=recent?.key===key;
    const pairs=view.bonds.map(([i,j])=>[i,j]);
    if(view.selected.length===2)pairs.unshift([...view.selected]);
    if(!pairs.length&&atoms.length>1)pairs.push([0,1]);
    const choices=Object.fromEntries(pairs.map(([i,j])=>[i+'-'+j,atoms[i].el+(i+1)+' → '+atoms[j].el+(j+1)]));
    show('光化学・励起状態','',bar(named()+(same?control('photoPrevious','前回の結果','link'):''))+
      select('計算の種類','photoTask',titles)+
      '<div class="split">'+select('基底関数','photoBasis',bases)+select('励起先のスピン','photoSpin',spins)+
      number('各スピンの状態数','Roots',6,1,50)+number('半値全幅（eV）','Width',.3,.01,10,.01)+'</div>'+
      '<div id="photoScan" hidden>'+select('固定原子 → 動かす原子','photoPair',choices)+
      '<div class="split">'+number('始点（Å）','Start',.7,.15,50,.01)+number('終点（Å）','End',1,.15,50,.01)+
      number('点数','Points',9,2,81)+'</div><p>指定した原子だけを結合軸に沿って動かし、ほかの座標を固定します。</p></div>'+
      '<div id="photoTrajectory" hidden><div class="split">'+number('追跡する状態番号','Root',1,1,50)+
      number('時間刻み（fs）','Dt',.05,.001,.5,.01)+number('ステップ数','Steps',10,1,250)+
      number('初期温度（K）','Temperature',0,0,3000)+number('乱数種','Seed',123,0,4294967295)+'</div>'+
      '<p>単一断熱面での NVE 計算です。状態間の遷移は扱いません。初期温度が 0 K の場合は静止状態から開始します。</p></div>'+
      '<details id="photoSpace"><summary>励起に使う軌道の範囲</summary><div class="split">'+
      number('占有軌道数','Occupied',0,0,64)+number('空軌道数','Virtual',0,0,64)+'</div>'+
      '<p>0 はすべての軌道を使います。数を指定すると HOMO と LUMO に近い軌道から選びます。</p></details>'+
      '<div class="note" id="photoInfo" role="status"></div>'+
      bar('<span class="pill">RHF → CIS</span>'+control('photoGo','この端末で計算','btn primary')),true);
    if(same)$('#photoPrevious').onclick=()=>present(recent.result);
    $('#photoBasis').value=m.basisSet||'sto-3g';
    const fields=Array.from(panel.querySelectorAll('input[id^="photo"],select[id^="photo"]'));
    function options(){
      const task=$('#photoTask').value,basisSet=$('#photoBasis').value,spin=$('#photoSpin').value;
      return {atoms,charge:m.charge||0,multiplicity:m.multiplicity||1,basisSet,task,spin,
        roots:read('Roots'),occupied:read('Occupied'),virtual:read('Virtual'),fwhm:read('Width'),
        scan:{pair:$('#photoPair').value.split('-').map(Number),start:read('Start'),end:read('End'),points:read('Points')},
        trajectory:{root:read('Root'),steps:read('Steps'),temperature:read('Temperature'),dt:read('Dt'),seed:read('Seed')}};
    }
    function update(){
      const job=options(),md=job.task==='trajectory',scan=job.task==='scan',note=$('#photoInfo');
      $('#photoScan').hidden=!scan;
      $('#photoTrajectory').hidden=!md;
      $('#photoWidth').disabled=md||job.spin==='triplet';
      $('#photoSpin').querySelector('[value="both"]').disabled=md;
      if(md&&job.spin==='both')$('#photoSpin').value='singlet';
      $('#photoGo').disabled=true;
      try{
        const s=Excited.space(job);
        if(s.dimension>Excited.maxConfigurations){
          $('#photoSpace').open=true;
          throw Error('励起配置が多すぎます。占有軌道数と空軌道数の積を 324 以下にしてください。');
        }
        if(md&&(atoms.length>6||atoms.length<2||s.n>16||s.truncated))throw Error('励起状態 MD は 2〜6 原子、16 基底関数までです。すべての軌道を使用してください。');
        if(scan&&!pairs.length)throw Error('スキャンには原子が 2 個以上必要です。');
        const count=md?(job.trajectory.steps+1)*(6*atoms.length-5):scan?job.scan.points:1;
        note.textContent=`${s.occupied} × ${s.virtual} = ${s.dimension} 配置　各スピン最大 ${Math.min(job.roots,s.dimension)} 状態　電子状態計算 ${count} 回`;
        $('#photoGo').disabled=false;
      }catch(e){note.textContent=e.message}
    }
    function resetDistance(){
      if(!pairs.length)return;
      const [a,b]=$('#photoPair').value.split('-').map(Number);
      if(!atoms[a]||!atoms[b])return;
      const d=Molecule.distance(atoms[a],atoms[b]);
      $('#photoStart').value=(d*.85).toFixed(3);
      $('#photoEnd').value=(d*1.3).toFixed(3);
    }
    resetDistance();
    if(settings?.key===key)for(const el of fields){
      const value=settings.values[el.id];
      if(el.tagName!=='SELECT'||Array.from(el.options).some(o=>o.value===value))el.value=value;
    }
    for(const el of fields)el.oninput=update;
    $('#photoPair').onchange=()=>{resetDistance();update()};
    $('#photoGo').onclick=()=>{
      settings={key,values:Object.fromEntries(fields.map(e=>[e.id,e.value]))};
      start(options());
    };
    if(typeof restoreConditions==='function')restoreConditions('photo');
    update();
  }
  function start(input){
    const source=$('#compute').textContent+'\n;globalThis.onmessage=({data})=>{try{const result=Excited.run(data,progress=>postMessage({progress}));postMessage({result});}catch(e){postMessage({error:e.message});}};';
    TaskDesk.launch({title:titles[input.task],level:'CIS / '+input.basisSet.toUpperCase(),input,source,stopId:'photoStop',configure,
      progress:p=>titles[p.task]+' · '+p.done+' / '+p.total,
      present:result=>{recent={key:idKey(input),result};present(result)}});
  }
  function chart(xvalues,curves,axis,yTitle,cursor,sticks=[]){
    const left=55,width=525,lo=Math.min(...xvalues),hi=Math.max(...xvalues);
    let floor=0,ceil=0;
    for(const {data} of curves)for(const v of data){floor=Math.min(floor,v);ceil=Math.max(ceil,v)}
    const span=ceil-floor||1;
    const x=v=>left+(v-lo)*width/(hi-lo||1),y=v=>153-119*(v-floor)/span;
    const tick=(a,b,i,n)=>a+(b-a)*i/n;
    const path=data=>data.map((v,i)=>(i?'L':'M')+x(xvalues[i]).toFixed(2)+' '+y(v).toFixed(2)).join('');
    const labels=Array.from({length:6},(_,i)=>tick(lo,hi,i,5));
    const lines=Array.from({length:4},(_,i)=>tick(floor,floor+span,i,3));
    return `<svg xmlns="http://www.w3.org/2000/svg" width="100%" viewBox="0 0 600 200" role="img" aria-label="${yTitle}">
      <rect width="600" height="200" rx="14" fill="#f7f9fc"/>
      <g font-family="Segoe UI,sans-serif" font-size="11" fill="#48566c">
      <text x="16" y="19">${yTitle}</text>
      ${lines.map(v=>`<path stroke="#dce4ec" d="M55 ${y(v)} H580"/><text x="49" y="${y(v)+4}" text-anchor="end">${+v.toPrecision(3)}</text>`).join('')}
      ${labels.map(v=>`<text x="${x(v)}" y="171" text-anchor="middle">${+v.toPrecision(4)}</text>`).join('')}
      <text x="317" y="191" text-anchor="middle">${axis}</text></g>
      ${curves.length===1?`<path fill="#dce9fc" d="${path(curves[0].data)}L${x(xvalues.at(-1))} 153L${x(xvalues[0])} 153Z"/>`:''}
      ${sticks.map(([pos,h])=>`<path stroke="#149889" stroke-width="1.5" d="M${x(pos)} 153v-${115*h}"/>`).join('')}
      ${curves.map(c=>`<path stroke="${c.color}" stroke-width="${c.emphasis?2.6:1.55}" stroke-opacity="${c.faint?.32:1}" fill="none" d="${path(c.data)}"/>`).join('')}
      ${Number.isFinite(cursor)&&cursor>=lo&&cursor<=hi?`<path stroke="#ca4c2b" stroke-width="1.6" stroke-dasharray="4 3" d="M${x(cursor)} 28V154"/>`:''}
      </svg>`;
  }
  function present(r){
    const md=!!r.trajectory,series=md?r.trajectory.frames:r.scan||[r],moving=series.length>1;
    const file=state.m.name+'-cis-'+r.task,first=series[0];
    const states=p=>md?[p.meta]:p.states;
    const initial=states(first),brightest=initial.reduce((i,line,j)=>line.oscillatorStrength>initial[i].oscillatorStrength?j:i,0);
    const controls=moving?'<div class="trajScene"><canvas id="photoCanvas" aria-label="分子の構造"></canvas><span id="photoCaption" class="pill"></span></div>'+
      bar(control('photoPlay','再生')+`<label style="flex:1">${md?'時間ステップ':'スキャン点'}<input id="photoFrame" type="range" min="0" max="${series.length-1}" value="0"></label>`+control('photoApply','この構造を開く'))+
      '<div id="photoTrace"></div><p id="photoTraceInfo"></p>':'';
    const uv=!md&&r.spin!=='triplet';
    show(titles[r.task],'',bar(named()+`<span class="pill">CIS / ${r.basisSet.toUpperCase()} · ${r.space.dimension} 配置</span>`)+
      r.warnings.map(w=>'<p class="note">'+esc(w)+'</p>').join('')+controls+
      '<div id="photoTransition"></div><div id="photoDetails"></div>'+
      (uv?'<h3>UV–Vis 吸収スペクトル</h3><div id="photoSpectrum"></div>'+
        '<div class="split">'+select('横軸','photoAxis',{ev:'励起エネルギー（eV）',nm:'波長（nm）'})+
        `<label><span id="photoFwhmLabel"></span><input id="photoFwhm" type="range" min="0.01" step="0.01" max="${Math.max(1.5,r.fwhm)}" value="${r.fwhm}"></label>`+'</div>'+
        '<p>棒は振動子強度の相対値、曲線はガウス関数で広げた吸収です。線を選ぶと遷移の詳細を確認できます。</p>'+
        bar(control('photoProfile','スペクトル CSV')+control('photoSVG','グラフ SVG')+control('photoPNG','PNG')):'')+
      '<p>CIS は一電子励起のみを含みます。三重項への直接遷移はスピン禁制です。</p>'+
      bar(control('photoCSV','数値 CSV')+control('photoJSON','解析結果 JSON')+(moving?control('photoXYZ','連続 XYZ'):''))+
      (moving?FrameExport.controls('photoOut'):'')+
      bar(control('photoAgain','条件を変更','link')+(moving?control('photoTraceSVG','曲線 SVG')+control('photoTracePNG','PNG'):'')),true);
    if(uv&&!moving){
      const line=initial[brightest];
      Object.assign($('#photoSpectrum').dataset,{brightestNm:line.wavelengthNm,strength:line.oscillatorStrength,roots:initial.length});
    }
    let frame=0,line=brightest,playing=false,raf=0,painter,lastTime=0,profile;
    if(moving){
      painter=Renderer.create($('#photoCanvas'),null,()=>{},()=>{});
      painter.load({atoms:first.atoms,angle:state.m.angle},false);
      painter.state.finish=view.finish;painter.state.m=view.m.slice();
      const range=$('#photoFrame');
      range.oninput=()=>{pause();frame=+range.value;draw()};
      $('#photoApply').onclick=()=>{
        close();
        openMolecule({name:(state.m.name+' · CIS '+frame).slice(0,64),atoms:series[frame].atoms,
          charge:r.charge,multiplicity:1,basisSet:r.basisSet,angle:state.m.angle},{method:'rhf',run:false});
      };
      function play(t){
        if(!playing)return;
        if(t-lastTime>120){frame=(frame+1)%series.length;range.value=frame;draw();lastTime=t}
        raf=requestAnimationFrame(play);
      }
      $('#photoPlay').onclick=()=>{
        if(playing){pause();return}
        playing=true;$('#photoPlay').textContent='停止';raf=requestAnimationFrame(play);
      };
      $('#photoXYZ').onclick=()=>download(file+'.xyz',series.map((p,i)=>Molecule.toXYZ({name:'CIS '+i,atoms:p.atoms}).trim()).join('\n')+'\n');
    }
    function pause(){playing=false;cancelAnimationFrame(raf);if($('#photoPlay'))$('#photoPlay').textContent='再生'}
    const cancelFrames=moving?FrameExport.bind('photoOut',{view:painter.state,name:file,stop:pause,limit:series.length,
      frames:()=>series.map((p,i)=>{
        const transition=states(p)[line],coordinate=md?p.time.toFixed(3)+' fs':p.distance.toFixed(4)+' Å';
        return {atoms:p.atoms,step:md?p.step:i+1,time:p.time,timeUnit:md?'fs':undefined,
          energy:transition.energyEV,energyUnit:'eV',title:state.m.name,
          subtitle:'CIS / '+r.basisSet.toUpperCase()+' · '+transition.label+' · '+(md?'Excited-state dynamics':'Distance scan'),
          caption:coordinate+'     ·     ΔE = '+transition.energyEV.toFixed(5)+' eV     ·     E = '+transition.totalEnergy.toFixed(8)+' Ha'};
      })}):null;
    clearPlayback=()=>{cancelFrames?.();cancelAnimationFrame(raf);painter?.dispose()};
    function trace(){
      const x=series.map(p=>md?p.time:p.distance),ground=p=>md?p.meta.groundEnergy:p.groundEnergy;
      const ref=ground(first);
      const curves=[{color:'#6a7384',data:series.map(p=>(ground(p)-ref)*Ha)}];
      for(let j=0;j<initial.length;j++)if(j<6||j===line)curves.push({color:palette[j%palette.length],
        data:series.map(p=>(states(p)[j].totalEnergy-ref)*Ha),emphasis:j===line,faint:j!==line});
      $('#photoTrace').innerHTML=chart(x,curves,md?'fs':'Å','ΔE / eV',x[frame]);
      const traceFigure=()=>AetherPlot.svg({xLabel:md?'Time (fs)':'Distance (Å)',yLabel:'Relative energy (eV)',series:curves.map((c,i)=>({
        x,y:c.data,color:c.color,label:i===0?'S₀':initial[i>6?line:i-1].label}))});
      $('#photoTraceSVG').onclick=()=>download(file+'.svg',traceFigure(),'image/svg+xml');
      $('#photoTracePNG').onclick=()=>AetherPlot.downloadPNG(traceFigure(),file+'.png').catch(e=>notify(e.message));
      $('#photoTraceInfo').textContent='最初の基底状態を 0 eV とする相対エネルギー。灰色は S0、太線は '+initial[line].label+'。'+
        (md?'　全エネルギーの最大変動 '+num(r.trajectory.maxEnergyError,5)+' kJ/mol':initial.length>6?'先頭 6 本と選択中の曲線を表示。':'');
      $('#photoTrace svg').onclick=e=>{
        const rect=e.currentTarget.getBoundingClientRect(),p=(600*(e.clientX-rect.left)/rect.width-55)/525;
        pause();frame=Math.max(0,Math.min(x.length-1,Math.round((x[0]<x.at(-1)?p:1-p)*(x.length-1))));
        $('#photoFrame').value=frame;draw();
      };
    }
    function absorption(){
      const lines=states(series[frame]),width=read('Fwhm'),nm=$('#photoAxis').value==='nm';
      const visible=lines.filter(t=>t.energy>0&&t.spin==='singlet');
      $('#photoFwhmLabel').textContent='半値全幅 '+num(width,2)+' eV';
      const minEV=visible.length?Math.max(.01,Math.min(...visible.map(t=>t.energyEV))-2*width):0;
      const maxEV=Math.max(1,...visible.map(t=>t.energyEV))+2*width;
      profile=Excited.spectrum(lines,{fwhm:width,minEV:Math.max(.001,minEV),maxEV,points:Math.min(10000,Math.max(701,Math.ceil(8*(maxEV-minEV)/width)))});
      const coordinate=t=>nm?t.wavelengthNm:t.energyEV;
      const norm=Math.max(1e-12,...visible.map(t=>t.oscillatorStrength));
      const xs=profile.map(p=>nm?1239.841984332/p.energyEV:p.energyEV);
      const data=profile.map((p,i)=>nm?p.intensity*p.energyEV/xs[i]:p.intensity);
      const sticks=visible.map(t=>[coordinate(t),t.oscillatorStrength/norm]);
      $('#photoSpectrum').innerHTML=chart(xs,[{color:palette[0],data,emphasis:true}],nm?'nm':'eV',nm?'df / dλ (nm⁻¹)':'df / dE (eV⁻¹)',coordinate(lines[line]),sticks);
      const uvFigure=()=>AetherPlot.svg({xLabel:nm?'Wavelength (nm)':'Excitation energy (eV)',yLabel:nm?'df / dλ (nm⁻¹)':'df / dE (eV⁻¹)',zeroY:true,series:[{x:xs,y:data}]});
      $('#photoSVG').onclick=()=>download(file+'-spectrum.svg',uvFigure(),'image/svg+xml');
      $('#photoPNG').onclick=()=>AetherPlot.downloadPNG(uvFigure(),file+'-spectrum.png').catch(e=>notify(e.message));
      $('#photoSpectrum svg').onclick=e=>{
        const rect=e.currentTarget.getBoundingClientRect(),frac=(600*(e.clientX-rect.left)/rect.width-55)/525;
        const pos=Math.min(...xs)+Math.abs(xs[0]-xs.at(-1))*frac;
        let delta=Infinity;
        lines.forEach((t,i)=>{if(visible.includes(t)&&Math.abs(pos-coordinate(t))<delta){line=i;delta=Math.abs(pos-coordinate(t))}});
        draw();
      };
    }
    function draw(){
      const p=series[frame],lines=states(p),t=lines[line];
      if(moving){
        const model=painter.state;
        model.atoms=p.atoms;model.bonds=Molecule.bonds(p.atoms);painter.update();
        $('#photoCaption').textContent=(md?num(p.time,3)+' fs':num(p.distance,3)+' Å')+' · '+t.label+'　'+num(t.energyEV,3)+' eV';
        if(!md&&r.spin==='singlet')Object.assign($('#photoTrace').dataset,{distance:p.distance,s1GapEv:lines[0].energyEV});
        trace();
      }
      $('#photoTransition').innerHTML=md?'':select('励起状態','photoState',Object.fromEntries(lines.map((s,i)=>[i,
        `${s.label}　${num(s.energyEV,3)} eV　${num(s.wavelengthNm,2)} nm　f = ${num(s.oscillatorStrength,5)}`])));
      if(!md){
        $('#photoState').value=line;
        $('#photoState').onchange=()=>{line=+$('#photoState').value;draw()};
      }
      $('#photoDetails').innerHTML=metric(t.label+'　励起エネルギー',num(t.energyEV,5),'eV')+
        metric('波長',num(t.wavelengthNm,3),'nm')+metric('振動子強度 f',num(t.oscillatorStrength,6))+
        metric('励起状態の全エネルギー',num(t.totalEnergy,8),'Ha')+
        (md?metric('運動エネルギー',num(p.kinetic,4),'kJ/mol')+metric('運動温度',num(p.temperature,2),'K'):
          '<div class="note">'+t.contributions.slice(0,3).map(c=>`MO ${c.from} → ${c.to}　${num(c.weight*100,1)}%`).join('　·　')+'</div>');
      if(uv)absorption();
    }
    if(uv){
      $('#photoFwhm').oninput=$('#photoAxis').onchange=absorption;
      $('#photoProfile').onclick=()=>download(file+'-spectrum.csv','energy_eV,wavelength_nm,df_per_eV,df_per_nm\r\n'+
        profile.map(p=>[p.energyEV,1239.841984332/p.energyEV,p.intensity,p.intensity*p.energyEV**2/1239.841984332].join(',')).join('\r\n'),'text/csv');
    }
    $('#photoCSV').onclick=()=>{
      const rows=['frame,distance_A,time_fs,state,ground_Ha,total_Ha,excitation_Ha,excitation_eV,wavelength_nm,f,mu_x_au,mu_y_au,mu_z_au,kinetic_kJ_mol,total_kJ_mol'];
      series.forEach((p,i)=>states(p).forEach(t=>rows.push([i,p.distance,p.time,t.label,md?p.meta.groundEnergy:p.groundEnergy,
        t.totalEnergy,t.energy,t.energyEV,t.wavelengthNm,t.oscillatorStrength,...t.transitionDipole,p.kinetic,p.total].join(','))));
      download(file+'.csv',rows.join('\r\n'),'text/csv');
    };
    $('#photoJSON').onclick=()=>download(file+'.json',JSON.stringify({...r,...(uv?{fwhm:read('Fwhm')}:{})}),'application/json');
    $('#photoAgain').onclick=configure;
    draw();
  }
  actions.photo=configure;
})();
