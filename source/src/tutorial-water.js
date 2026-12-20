;(function(){
  'use strict';
  // A water lesson never sends the structure or report to a server. Only the IR
  // positions, intensities and eigenvectors originate from the local calculation.
  const gas=[1595,3657,3756], shifts=[1.6,2.1,3.3], magic=Math.acos(1/Math.sqrt(3))*180/Math.PI;
  const factor=angle=>(3*Math.cos(angle*Math.PI/180)**2-1)/2;
  const refs=[
    ['NIST CCCBDB','https://cccbdb.nist.gov/exp2x.asp?casno=7732185&charge=0'],
    ['Stanford NMR','https://web.stanford.edu/group/chem-NMR/help_docs/water_in_solvents.htm'],
    ['An Introduction to Solid-state NMR and Potential Applications for MOFs and COFs','https://doi.org/10.1039/9781839167287-00001'],
    ['NIST · EI','https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Mask=200']
  ];
  const dot=(a,b)=>a.reduce((s,n,i)=>s+n*b[i],0);
  const minus=(a,b)=>a.map((n,i)=>n-b[i]);
  const unit=a=>a.map(n=>n/Math.hypot(...a));
  function waterData(report){
    const row=report?.rows?.find(r=>r.ok!==false && r.converged!==false && r.stationary!==false && r.frequenciesCm?.length===3);
    const atoms=row?.finalAtoms;
    if(!Array.isArray(atoms)||atoms.map(a=>a.el).sort().join(',')!=='H,H,O')return null;
    const o=atoms.findIndex(a=>a.el==='O');
    const order=[o,...[0,1,2].filter(i=>i!==o)];
    const xyz=order.map(i=>[atoms[i].x,atoms[i].y,atoms[i].z]);
    if(!xyz.flat().every(Number.isFinite))return null;
    // Use the *same* molecular frame for the equilibrium geometry and mode
    // displacements, even after the water was rotated or translated.
    const x=unit(minus(xyz[2],xyz[1])), v=minus(xyz[1],xyz[0]);
    const y=unit(minus(v,x.map(t=>t*dot(v,x))));
    const project=r=>[dot(x,r),dot(y,r)];
    const base=xyz.map(r=>project(minus(r,xyz[0])));
    if(!base.flat().every(Number.isFinite))return null;
    const modes=row.frequenciesCm.map((frequency,i)=>{
      const mode=row.waterModes?.[i], d=mode?.displacements;
      if(!Number.isFinite(frequency)||frequency<=0||frequency>10000||!mode||mode.frequency!==frequency ||
        !Array.isArray(d)||d.length!==9||!d.every(Number.isFinite)||!Number.isFinite(mode.intensity)||mode.intensity<0)return null;
      const delta=order.map(j=>project(d.slice(3*j,3*j+3)));
      const norm=Math.max(...delta.map(r=>Math.hypot(...r)));
      if(!(norm>0))return null;
      return {frequency,intensity:mode.intensity,delta:delta.map(r=>r.map(t=>t/norm))};
    });
    if(modes.some(m=>!m))return null;
    // The order of fundamentals in the bundled isolated H₂O RHF/STO-3G lesson.
    return {base,modes:modes.sort((a,b)=>a.frequency-b.frequency)};
  }
  const css=`
    .twLesson{container-type:inline-size;display:grid;gap:8px;min-width:0;--tw-bg:white;--tw-axis:color-mix(in srgb,currentColor 34%,transparent)}
    :root[data-theme=dark] .twLesson{--tw-bg:#222932}
    .twLesson .twNav,.twLesson .twButtons{display:flex;align-items:stretch;gap:5px;flex-wrap:wrap}
    .twLesson button{font:inherit;font-weight:550;font-size:13px;border-radius:8px;min-height:34px;padding:5px 11px;background:var(--tw-bg);color:inherit}
    .twLesson button:hover{background:var(--soft);color:var(--blue)}
    .twLesson button[aria-pressed=true]{color:var(--accent-text);background:var(--blue)}
    .twLesson :focus-visible{outline:2px solid var(--blue);outline-offset:2px}
    .twLesson .twGrid{display:grid;grid-template-columns:minmax(0,1fr);gap:5px;background:var(--tw-bg);border-radius:8px;padding:12px}
    .twLesson .twView{display:flex;align-items:center;gap:8px;position:relative;margin:0 6px 6px;padding:6px 12px;border-radius:8px;background:#f0f1f3;color:#17191c}
    .twLesson .twView::after{content:"";position:absolute;bottom:-8px;left:var(--plot-focus,50%);transform:translateX(-50%);border-top:9px solid #f0f1f3;border-left:9px solid transparent;border-right:9px solid transparent}
    .twLesson .twView button,.twLesson .twButtons button[aria-pressed=false],.twLesson .twButtons button:not([aria-pressed]){background:var(--field)}
    .twLesson .twView button{background:white}
    .twLesson .twView svg{display:block;width:clamp(84px,22%,128px);flex:none;overflow:visible}
    .twLesson .twChart{align-self:center;display:grid;gap:5px;min-width:0;background:#fff;color:#161616}
    .twLesson .twPeak{min-width:0;display:grid;gap:2px;line-height:1.45}
    .twLesson .twNote{font-size:13px;font-weight:450}
    .twLesson .twSpread:not([hidden]){display:flex;align-items:center;gap:8px;justify-content:center;line-height:1.45;font-size:12px;padding:4px 6px}
    .twLesson .twSpread svg{width:45%;max-width:180px}
    .twLesson .twPlot svg{display:block;touch-action:pan-y}
    .twLesson .twPlot[data-pick=yes]{cursor:pointer}
    .twLesson .twControls{display:flex;align-items:center;justify-content:center;gap:8px;flex-wrap:wrap}
    .twLesson .twButtons button{flex:1;display:grid;justify-items:center;gap:0;line-height:1.4;padding:6px;min-width:68px}
    .twLesson .twButtons span{font-size:12px;font-variant-numeric:tabular-nums}
    .twLesson .twButtons label{flex:1;min-width:120px;display:grid;gap:2px;font-size:12px;align-content:center}
    .twLesson input[type=range]{width:100%;padding:0;accent-color:var(--blue)}
    .twLesson .twReadout{font-weight:550;font-size:14px;font-variant-numeric:tabular-nums}
    .twLesson .twHelp{font-size:13px;overflow-wrap:anywhere;line-height:1.5}
    .twLesson .twSource{font-size:12px;opacity:.86}
    .twLesson .twSource a{color:inherit;text-decoration:underline;text-underline-offset:2px}
    .twLesson .twMotion{display:flex;align-items:center;gap:4px;justify-content:center;flex-wrap:wrap}
    .twLesson .twMotion button{font-size:12px;padding:4px 8px;min-height:31px}
    .twLesson .twStatus{font-size:12px;text-align:center;font-variant-numeric:tabular-nums}
    .twLesson .twOrigin{font-size:12px;line-height:1.35;opacity:.85}
    .twLesson details.twMore{background:transparent;padding:0;margin:0;font-size:13px}
    .twLesson .twMore summary{cursor:pointer;font-size:13px;padding:4px 0}
    .twLesson .twMore[open] .twHelp{padding:3px 0}
    .twLesson .twMore[open] .twSource{padding-bottom:4px}
    @container(max-width:540px){
      .twLesson .twGrid{grid-template-columns:minmax(0,1fr);gap:6px;padding:10px}
      .twLesson .twView{gap:4px;padding:5px 7px;margin:0 0 6px}
      .twLesson .twView svg{width:74px}
      .twLesson .twNote,.twLesson .twOrigin{font-size:11px}
      .twLesson .twReadout{font-size:12px}
      .twLesson .twNav button{flex:1;padding:5px}
      .twLesson .twButtons button{font-size:12px;padding:5px 2px}
    }`;
  let serial=0;
  globalThis.tutorialWater=function({card,language,ja=language==='ja',panel,report}){
    const t=(en,jp)=>ja?jp:en;
    const data=waterData(report);
    if(!data)throw Error(t('The vibration calculation was incomplete. Recalculate before plotting.',
      '振動の計算結果がそろいませんでした。図を描くには再計算してください。'));
    const base=data.base,peaks=data.modes.map(m=>m.frequency);
    // At 400 MHz one part per million corresponds to a 400 Hz offset.
    // Electrons removed from a singly charged fragment do not change its
    // nominal mass. The fragments retain O and zero, one or two of the Hs.
    const fieldMHz=400,offsets=shifts.map(ppm=>ppm*fieldMHz);
    const oxygen=16,hydrogen=1,charge=1,masses=[0,1,2].map(n=>(oxygen+n*hydrogen)/charge);
    const titles=['FT-IR','¹H NMR','MAS','MS'];
    const names=[
      t(['Bend','Together','Opposite'],['曲げ','同時に伸縮','交互に伸縮']),
      ['CDCl₃','CD₃CN','DMSO-d₆'],[],['O⁺','OH⁺','H₂O⁺·']
    ];
    const hints=[
      t(['The H–O–H angle opens and closes.','Both O–H bonds stretch and shrink together.','One O–H bond stretches while the other shrinks.'],
        ['2本の結合の間の角度が開閉します。','2本の O–H 結合が同時に伸び縮みします。','片方の O–H 結合が伸びると、もう片方は縮みます。']),
      t(['Chloroform','Acetonitrile','Dimethyl sulfoxide'],['クロロホルム','アセトニトリル','ジメチルスルホキシド']),[],
      t(['An oxygen ion remains.','This fragment has one hydrogen.','The ion still contains the whole water molecule.'],
        ['酸素イオンが残っています。','この断片には水素が1つ残っています。','水分子全体がイオンになっています。'])
    ];
    const id='tw'+(++serial);
    const box=document.createElement('section');
    box.className='twLesson';box.lang=ja?'ja':'en';box.dir='ltr';
    box.setAttribute('aria-label',t('Water spectroscopy','水のスペクトル'));
    box.innerHTML=`<style>${css}</style><div class="twNav" role="group" aria-label="${t('Technique','測定方法')}"></div>
      <div class="twGrid">
        <div class="twChart">
          <div class="twView"><svg viewBox="0 0 220 145" role="img"></svg><div class="twPeak">
            <div class="twReadout" role="status" aria-live="polite"></div><div class="twNote"></div><div class="twOrigin"></div>
          </div></div>
          <div class="twPlot"></div>
        </div>
        <div class="twSpread" hidden></div>
        <div class="twButtons" role="group"></div>
        <div class="twControls"><div class="twStatus"></div>
          <div class="twMotion"><button type="button" class="twPlay"></button><button type="button" class="twReplay">${t('Replay','もう一度')}</button></div>
        </div>
      </div>
      <details class="twMore"><summary>${t('How to read this · source','見方と出典')}</summary>
        <div class="twHelp"></div><div class="twSource"></div></details>`;
    card.querySelector('.twLesson')?.remove();card.append(box);
    const get=selector=>box.querySelector(selector);
    const svg=get('.twView svg'), play=get('.twPlay'), plot=get('.twPlot'), controls=get('.twButtons');
    const button=(target,text,click)=>{
      const b=document.createElement('button');b.type='button';b.textContent=text;b.onclick=click;target.append(b);return b;
    };
    let tab=0, angle=magic, raf=0, phase=0, last;
    let playing=!globalThis.matchMedia?.('(prefers-reduced-motion: reduce)').matches;
    // Demo stages select actual spectra or discrete reference snapshots. Only the
    // IR displacement rate is quantitative, scaled to the lowest frequency.
    const all=[[0,1,2],[0,1,2],[0,30,magic],[2,1,0]];
    const choices=[0,0,0,2], replay=get('.twReplay'),status=get('.twStatus');
    let tour=null, replayOrder=all[0];
    const relative=()=>peaks[choices[0]]/peaks[0];
    function motionStatus(){
      const stage=tour?String(tour.stage+1)+' / '+tour.order.length:'';
      const ratio=tab===0?'×'+relative().toFixed(2):'';
      status.textContent=[stage,ratio].filter(Boolean).join(' · ');
      status.hidden=!status.textContent;
      status.dataset.stage=tour?String(tour.stage+1):'';
      status.dataset.rate=ratio?String(relative()):'';
    }
    const tabs=titles.map((title,i)=>button(get('.twNav'),title,()=>{tour=null;replayOrder=all[i];switchTab(i)}));
    function drawSetup(){
      if(tab===2){
        svg.setAttribute('aria-label',t('Rotor axis tilted from a vertical magnetic field','鉛直の磁場に対して傾いた試料の回転軸'));
        svg.innerHTML=`<path d="M37 130V15m-6 7 6-7 6 7" fill="none" stroke="currentColor" stroke-width="2"/>
          <text x="15" y="77" fill="currentColor" font-size="15">B₀</text>
          <path d="M126 7V138" stroke="currentColor" stroke-dasharray="3 4" opacity=".55"/>
          <g class="twRotor"><path d="M126 4V140" stroke="var(--blue)" stroke-width="2"/>
          <rect x="107" y="24" rx="8" width="38" height="96" fill="#8496ac"/>
          <rect x="107" y="35" rx="3" width="38" height="74" fill="#b9c9de"/>
          <rect class="twStripe" x="125" y="35" width="4" height="74" rx="2" fill="#304866"/>
          <ellipse cx="126" cy="27" rx="18" ry="5" fill="#dbe4ef"/></g>`;
        return;
      }
      svg.setAttribute('aria-label',tab===0?hints[0][choices[0]]:tab===1?t('The two water protons give one signal','水の水素2つは同じ位置に信号を出します'):names[3][choices[3]]);
      const count=tab===3?choices[3]:2;
      const gradient=(key,colors)=>`<radialGradient id="${id+key}" cx=".34" cy=".24" r=".8">${colors.map((c,i)=>`<stop offset="${[0,.43,1][i]}" stop-color="${c}"/>`).join('')}</radialGradient>`;
      svg.innerHTML=`<defs>${gradient('O',['#fa8876','#cf463b','#862729'])}${gradient('H',['#f2f5f8','#c7d1dc','#7c8c9f'])}</defs>`+
        Array.from({length:count},()=>'<line stroke="#8897a5" stroke-width="10" stroke-linecap="round"/>').join('')+
        Array.from({length:count+1},(_,i)=>`<g class="twAtom">${tab===1&&i?'<circle class="twProton" r="23" fill="none" stroke="var(--blue)" stroke-width="2.5"/>':''}<circle r="${i?17:28}" fill="url(#${id+(i?'H':'O')})"/>
          <text text-anchor="middle" y="5" font-size="15" font-weight="650" fill="${i?'#29354b':'#fff'}">${i?'H':'O'}</text></g>`).join('');
    }
    function drawFrame(){
      if(tab===2){
        get('.twRotor').setAttribute('transform',`rotate(${angle} 126 72)`);
        get('.twStripe').setAttribute('x',124+16*Math.sin(phase));
        get('.twStripe').setAttribute('opacity',Math.max(0,Math.cos(phase)));
        return;
      }
      if(tab===1)svg.querySelectorAll('.twProton').forEach(r=>r.setAttribute('r',22+2*Math.sin(phase)));
      const mode=tab===0?data.modes[choices[0]]:null;
      const shift=tab===3?choices[3]===0?[0,23]:choices[3]===1?[31,0]:[0,0]:[0,0];
      const coords=base.map((r,i)=>r.map((v,j)=>[110,47][j]+shift[j]+87*v+(mode?19*Math.sin(phase)*mode.delta[i][j]:0)));
      svg.querySelectorAll('.twAtom').forEach((a,i)=>a.setAttribute('transform',`translate(${coords[i].join(' ')})`));
      svg.querySelectorAll('line').forEach((line,i)=>['x1','y1','x2','y2'].forEach((attr,j)=>line.setAttribute(attr,coords[j<2?0:i+1][j%2])));
    }
    function frame(time){
      if(!box.isConnected||panel?.open===false)return;
      const elapsed=Math.min(100,time-(last??time));
      last=time;
      if(tour&&!tour.done){
        tour.elapsed+=elapsed;
        if(tour.elapsed>=tour.duration){
          if(tour.stage+1<tour.order.length){
            tour.stage++;tour.elapsed=0;showStage();
            return; // showStage schedules the next frame.
          }
          tour.done=true;
          animate();
          return;
        }
      }
      phase+=elapsed*Math.PI*.002*(tab===0 ? .8*relative() : 1);
      drawFrame();raf=requestAnimationFrame(frame);
    }
    function animate(){
      cancelAnimationFrame(raf);last=null;
      play.hidden=!(tour&&!tour.done||tab!==3);
      play.textContent=playing?t('Pause','一時停止'):t('Play','再生');
      drawFrame();motionStatus();
      if(!play.hidden&&playing)raf=requestAnimationFrame(frame);
    }
    function showStage(){
      const index=tour.order[tour.stage];
      phase=0;
      if(tab===2){
        angle=index;
        updateAngle();
        animate();
      }else choose(index);
    }
    function runTour(index,order){
      tour=null;replayOrder=order;
      const active=tab===index;
      if(!active)switchTab(index);
      tour={order,stage:0,elapsed:0,duration:tab===0?2350:1750,done:false};
      showStage();
    }
    play.onclick=()=>{playing=!playing;animate()};
    replay.onclick=()=>{playing=true;runTour(tab,replayOrder)};
    function manual(index){
      tour=null;replayOrder=all[tab];choose(index);
    }
    function updateAngle(){
      const slider=controls.querySelector('input');
      slider.value=angle;
      slider.setAttribute('aria-valuetext',angle.toFixed(2)+'°');
      renderChart();
    }
    function renderChart(){
      const k=choices[tab];
      const values=tab===0?peaks:tab===1?[shifts[k]]:tab===2?[angle]:masses;
      let readout,help,source;
      if(tab===0){
        readout=t('Infrared','赤外吸収')+' · '+peaks[k].toFixed(2)+' cm⁻¹';
        help=hints[0][k]+' '+t('Select a peak to see which motion absorbs light. In liquid water, hydrogen bonds broaden the stretch bands.','ピークを選ぶと、赤外線を吸収する動きがわかります。液体の水では水素結合で伸縮の帯が広がります。');
        source=t(`This run · harmonic IR sticks, exaggerated slow motion. Dashed line · gas measurement ${gas[k]} cm⁻¹. `,`今回の計算値と相対強度。振動を拡大して低速で表示。破線は気体の実測値 ${gas[k]} cm⁻¹。`);
      }else if(tab===1){
        readout=hints[1][k]+' · '+shifts[k].toFixed(1)+' ppm ≈ '+offsets[k].toFixed(0)+' Hz';
        help=t('Both water hydrogens give one signal. Change the solvent to see where traces of water can appear in a sample.','水の2つの水素は同じ位置に信号を出します。溶媒を変えて、試料に混じった水の信号を探しましょう。');
        source=t('Multiply a reference position in ppm by 400 for the offset in Hz on a 400 MHz spectrometer. Temperature and concentration can shift the signal. ',
          '400 MHz の装置では参考値の ppm に400をかけると、基準からのずれが Hz でわかります。温度や濃度でも変わります。');
      }else if(tab===2){
        readout=t('Solid-state NMR','固体 NMR')+' · '+angle.toFixed(2)+'° · P₂ = '+(Math.abs(factor(angle))<.0005?0:factor(angle)).toFixed(3);
        help=t('Tilt the rotor relative to the magnetic field B₀. Near 54.74° fast spinning averages out a source of line broadening in solids such as ice.','氷などの固体を入れた容器の軸を磁場 B₀ に対して傾けます。約54.74°で高速回転すると、信号を広げる向きの影響の一部が平均化されます。');
        source=t('Magic-angle spinning · ideal angular factor (3 cos²θ − 1)/2. Schematic, no spectrum calculated. ','マジック角回転法。図は角度の効果 (3 cos²θ − 1)/2 を示す模式図。');
      }else{
        readout=t('Mass spectrometry','質量分析')+' · '+names[3][k]+' · m/z '+values[k];
        help=hints[3][k]+' '+t('Select an ion to see which atoms remain after electron ionization. The horizontal axis gives mass divided by charge number.','イオンを選ぶと、電子イオン化の後に残る原子がわかります。横軸は質量を電荷数で割った値です。');
        source=t('O contributes 16 and each H adds 1. Divide the total by the charge number, here 1. Heights do not show abundance. ','酸素の16に水素1つにつき1を足して、電荷の数（ここでは1）で割ります。高さは量を表しません。');
      }
      get('.twOrigin').textContent=[
        t('Calculated · slow motion · dashed line = gas data','計算値 · スロー再生 · 破線は気体の実測値'),
        t('Reference ppm → offset at 400 MHz','溶媒別の参考値から400 MHzで換算'),t('Calculated angle factor','角度の効果を計算'),t('Nominal mass ÷ charge number','整数の質量 ÷ 電荷の数')
      ][tab];
      const demo=get('.twSpread');
      demo.hidden=tab!==2;
      if(tab===2){
        // Illustrative linewidths only. This is separate from the quantitative angle plot.
        const width=7+31*Math.abs(factor(angle));
        const values=Array.from({length:201},(_,i)=>[78,122].reduce((s,c)=>s+Math.exp(-.5*((i-c)/width)**2),0));
        const peak=Math.max(...values);
        const d=values.map((v,i)=>(i?'L':'M')+i+' '+(45-40*v/peak).toFixed(2)).join('');
        demo.innerHTML='<svg viewBox="0 0 200 48" width="172" aria-hidden="true"><path stroke="currentColor" opacity=".24" d="M1 45H199"/><path d="'+d+'" stroke="currentColor" stroke-width="2.1" fill="none"/></svg><span>'+
          t('Illustration · Can you distinguish two peaks?','模式図 · 2つの山が見えますか？')+'</span>';
      }
      get('.twReadout').textContent=readout;get('.twHelp').textContent=help;
      get('.twSource').innerHTML=source+`<a href="${refs[tab][1]}" target="_blank" rel="noopener noreferrer">${refs[tab][0]}</a>`;
      const point=tab===0?peaks[k]:tab===1?shifts[k]:tab===2?angle:masses[k];
      const spec=figure();
      const height=tab===0?spec.series[0].y[k]:tab===2?factor(angle):1;
      const inspect=AetherPlot.inspect(plot,spec,{x:point,y:height,reference:tab===0?gas[k]:undefined});
      get('.twNote').textContent=[
        hints[0][k],
        t('One peak from two equivalent H atoms. This single line is called a singlet.','丸を付けた2つの水素は同じ位置に山を作ります。山が1本の信号をシングレットと呼びます。'),
        Math.abs(factor(angle))<.0005
          ?t('Here the curve crosses zero. Fast spinning at this tilt reduces a cause of peak overlap.','ここで線がゼロを通ります。この傾きで高速回転すると、重なった山を見分けやすくなります。')
          :t('Tilt the spinning tube. As the point nears zero, two overlapping peaks can separate.','試料を回す筒を傾けてみましょう。点がゼロに近づくと、重なった山が分かれます。'),
        hints[3][k]
      ][tab];
      plot.dataset.pick='yes';
      plot.onclick=event=>{
        const i=inspect.nearest(event,spec.series[0].x);
        if(i<0)return;
        if(tab===2){tour=null;angle=spec.series[0].x[i];updateAngle();animate()}
        else if(tab===1){playing=true;phase=0;animate()}
        else manual(i);
      };
    }
    function choose(index){
      choices[tab]=index;
      controls.querySelectorAll('button').forEach((b,i)=>b.setAttribute('aria-pressed',String(i===index)));
      drawSetup();renderChart();animate();
    }
    function switchTab(index){
      tab=index;
      tabs.forEach((b,i)=>b.setAttribute('aria-pressed',String(i===tab)));
      controls.replaceChildren();controls.setAttribute('aria-label',[t('Vibration','振動'),t('Solvent','溶媒'),t('Rotor','回転軸'),t('Ion','イオン')][tab]);
      if(tab===2){
        const label=document.createElement('label');
        label.textContent=t('Rotor angle','回転軸の角度');
        const slider=document.createElement('input');slider.type='range';slider.min=0;slider.max=90;slider.step='any';slider.value=angle;
        label.append(slider);controls.append(label);
        function tilt(value){tour=null;angle=value;updateAngle();animate()}
        slider.oninput=()=>tilt(Number(slider.value));slider.setAttribute('aria-valuetext',angle.toFixed(2)+'°');
        button(controls,t('Magic angle','マジック角'),()=>tilt(magic));
        drawSetup();renderChart();animate();
      }else{
        names[tab].forEach((name,i)=>{
          const b=button(controls,name,()=>manual(i));
          const value=document.createElement('span');
          value.textContent=tab===0?peaks[i].toFixed(0)+' cm⁻¹':tab===1?shifts[i].toFixed(1)+' ppm':'m/z '+masses[i];
          b.append(value);
        });
        choose(choices[tab]);
      }
    }
    switchTab(0);
    function scene(index,anchor,text,order=all[index]){
      return {anchor,text,start(){
        runTour(index,order);
        return ()=>{
          tour=null;
          cancelAnimationFrame(raf);
          // Leave independent vibrational or rotor playback available after
          // leaving the guide. Never advance to another selection on its own.
          if(box.isConnected&&panel?.open!==false)animate();
        };
      }};
    }
    const steps=[
      scene(0,controls,t('Watch the two small hydrogen atoms move. The numbers below the graph measure how fast they vibrate. Bigger numbers mean faster motion.','小さな水素2つの動きを見てください。図の下の数字が大きいほど、速く振動します。')),
      scene(0,get('.twView'),t('An atom’s link to a neighbor is called a bond. Watch both bonds stretch together, then take turns.','粒どうしのつながりを「結合」と呼びます。2本の結合は同時に伸びますか、それとも交互ですか？'),[1,2]),
      scene(1,get('.twReadout'),t('NMR uses a magnet to look for hydrogen. A single peak marks a trace of water. Switch the surrounding liquid, called the solvent, and the line moves.','NMR は磁石を使った検査です。1本の山が水の水素のしるし。周りの液体（溶媒）を変えると線が動きます。')),
      scene(2,get('.twView'),t('When NMR peaks overlap in ice, spin the sample. The curve shows how much the direction matters. At 54.74° it crosses zero and this source of broadening cancels.','氷のNMRでは、分子の向きによって山が広がり重なります。点がゼロを通る54.74°に筒を傾けて高速回転させると、その広がりが減ります。これがMASです。')),
      scene(3,get('.twReadout'),t('Mass spectrometry sorts charged pieces by mass and charge. Here each has one positive charge. Water is at 18. Losing one hydrogen takes it to 17.','質量分析は電気を帯びた粒を重さと電気の量で分けます。ここでは電気の量は同じです。18の水から水素が1つ取れると17です。')),
      scene(0,plot,t('Return to the first graph, FT-IR. It shows which invisible infrared light water absorbs. Tap a peak to play that motion.','最初の FT-IR に戻りました。水が吸収する目に見えない光「赤外線」を調べる図です。棒を押すと動きを選べます。'),[0]),
      {anchor:controls,text:t('Try all three buttons. A tall line means stronger absorption. The dashed line marks a gas measurement so you can check the calculation.','下の3つのボタンを試しましょう。棒が高いほど光をよく吸収します。破線は実物の水蒸気で測った位置です。')},
      {anchor:get('.twNav'),text:t('Choose which plot to keep. FT-IR uses the calculated vibrations. The other tabs turn reference data, angles or atom counts into numbers.','残したい図を選びます。FT-IR は計算した振動、ほかの図は参考値や角度、原子の数を使った計算です。')}
    ];
    function conclusion(){
      const bars=peaks.map((v,i)=>[names[0][i],v,v.toFixed(2)+' cm⁻¹',['teal','violet','pink'][i]]);
      const observation=[
        t('The largest number marks the fastest vibration.','数値が大きい振動ほど速く動きます。'),
        t('The solvent changes where the water signal appears.','溶媒を変えると水の信号の位置も変わります。'),
        t('At 54.74° fast spinning can narrow peaks in solids.','固体では約54.74°傾けて高速で回すと、信号の広がりを抑えられます。'),
        t('The whole water ion is at m/z 18.','水分子全体のイオンは m/z 18 に現れます。')
      ][tab];
      const origin=t('Calculated infrared peaks','赤外吸収の計算値');
      return {
        value:t('3 vibrations','3つの振動'),
        message:t('Water has one bending motion and two stretching motions.','水分子には、曲がる動きが1つ、伸び縮みする動きが2つあります。'),
        bars,detail:origin+'\n'+get('.twReadout').textContent+'\n'+observation
      };
    }
    function csv(){
      if(tab===0)return [['motion','calculated_cm^-1','calculated_intensity','gas_reference_cm^-1','selected'],
        ...gas.map((v,i)=>[names[0][i],data.modes[i].frequency,data.modes[i].intensity,v,+(i===choices[0])])];
      if(tab===1)return [['solvent','reference_ppm','field_MHz','offset_Hz','selected'],...shifts.map((v,i)=>[names[1][i],v,fieldMHz,offsets[i],+(i===choices[1])])];
      if(tab===2)return [['angle_deg','P2_model','selected'],...[...new Set([...Array(91).keys(),angle])].sort((a,b)=>a-b).map(v=>[v,factor(v),+(v===angle)])];
      return [['ion','number_of_H','charge_number','nominal_m_over_z','selected'],...names[3].map((s,i)=>[s,i,charge,masses[i],+(i===choices[3])])];
    }
    function figure(){
      if(tab===0){
        const scale=Math.max(...data.modes.map(m=>m.intensity),1e-14);
        return {title:'FT-IR   ·   H₂O',xLabel:'Wavenumber / cm⁻¹',yLabel:'Relative intensity',reverseX:true,zeroY:true,
          xRange:[400,Math.max(4000,Math.ceil((peaks[2]+150)/500)*500)],series:[{x:peaks,y:data.modes.map(m=>m.intensity/scale),type:'sticks'}]};
      }
      if(tab===1)return {title:'¹H NMR   ·   H₂O in '+names[1][choices[1]],xLabel:'Chemical shift δ / ppm',yLabel:'Signal (normalized)',reverseX:true,
        xRange:[0,5],zeroY:true,series:[{x:[shifts[choices[1]]],y:[1],type:'sticks'}]};
      if(tab===2){
        const x=Array.from({length:361},(_,i)=>i/4);
        return {title:'MAS   ·   Angular dependence',xLabel:'Rotor angle θ / °',yLabel:'P₂(cos θ)',guideY:0,xRange:[0,90],
          series:[{x,y:x.map(factor),color:'#111111'},{x:[angle],y:[factor(angle)],color:'#111111',label:angle.toFixed(2)+'°',type:'points'}]};
      }
      return {title:'MS   ·   H₂O',xLabel:'m/z',yLabel:'Ion position (unit height)',zeroY:true,xRange:[15,19],
        series:[{x:masses,y:masses.map(()=>1),type:'sticks'}]};
    }
    function practiceSteps(){
      const select=(selector,text,start)=>({anchor:()=>get(selector),text,start,interact:{selector,event:'click',hint:text}});
      const note=(selector,text)=>({anchor:()=>get(selector),text});
      const nav=i=>'.twNav button:nth-child('+i+')';
      const option=i=>'.twButtons button:nth-of-type('+i+')';
      const ready=i=>()=>{tour=null;if(tab!==i)switchTab(i)};
      return [
        select(option(1),t('Press Bend. Watch the angle between the two short bonds open and close.','「曲げ」を押すと、2本の棒の間が開いたり閉じたりします。'),ready(0)),
        select(option(3),t('Choose Opposite. A larger number means a faster vibration. Look for one bond stretching as the other shrinks.','「交互に伸縮」を押します。数字が大きいほど振動は速くなります。片方が伸びると、もう片方は縮みます。'),ready(0)),
        note('.twPlot',t('A high stick means the molecule absorbs more infrared light there. The dashed mark is a gas measurement.','棒の高さは光の吸収の強さです。横の位置は振動の速さ。破線は水蒸気で測った位置です。')),
        select(nav(2),t('Choose ¹H NMR to find traces of water mixed into a liquid. Find the single line.','液体に水が混ざっていないか調べたいときは「¹H NMR」を押します。1本の線が水の目印です。')),
        select(option(3),t('Choose DMSO-d₆. A change of liquid moves the reference signal to 3.3 ppm. Look for water near this number.','「DMSO-d₆」を押します。水を溶かす液体が変わると、探す場所も変わります。この液体では3.3 ppm付近が目安です。'),ready(1)),
        select(nav(3),t('Now try MAS. In solid ice, water molecules point in different directions. Their NMR signals can spread out and overlap.','次は氷のような固体です。分子の向きによって信号の位置が少しずつ違い、山が広がって重なります。「MAS」を押します。'),()=>{angle=0;if(tab===2)switchTab(2)}),
        note('.twPlot',t('The graph shows how the tilt of a spinning tube affects a source of broadening. The closer the dot is to the zero line, the smaller this effect.','試料の入った筒を傾けて高速で回すと、山の重なりを減らせます。横軸は傾き、点とゼロの線の距離が小さいほど、向きの影響も小さくなります。')),
        select('.twButtons button',t('Press Magic angle to tilt the tube. Find the point where the curve crosses zero.','「マジック角」を押してください。上の点がゼロの線まで移動します。下の模式図で山が分かれるか見ましょう。'),ready(2)),
        note('.twReadout',t('At 54.74° this effect cancels. Spinning at this tilt helps separate nearby peaks in solid-state NMR. The curve predicts the angle, not peak positions.','54.74°では向きによる広がりの一部が消えます。近い山を見分けるために、この角度で回すのがMASです。この図から読み取るのは筒の角度です。')),
        select(nav(4),t('Choose MS to identify charged fragments by mass. Each ion shown carries one positive charge.','「MS」は質量分析です。分子がどんな破片に分かれたかを重さから調べます。押して水の例を見ましょう。')),
        select(option(2),t('Press OH⁺. Removing one hydrogen changes 18 to 17. Here the bars show possible masses only.','「OH⁺」を押します。水の18から水素1つが取れると17です。この図では棒の位置だけを比べます。'),ready(3)),
        select(nav(1),t('Return to FT-IR for export. You can save the other charts one at a time by changing this tab.','「FT-IR」に戻してこの図だけを保存しましょう。ほかの図が欲しいときも、ここで切り替えてから保存します。'))
      ];
    }
    return {anchor:controls,explanation:steps[0].text,steps,practiceSteps,conclusion,csv,plot:figure};
  };
})();
