'use strict';
// Each frame is a printed geometry, without interpolation or inferred missing energies.
let clearPlayback;
function endPlayback(){clearPlayback?.();clearPlayback=null}
panel.addEventListener('close',endPlayback);
actions.trajectory=function(){
  const text=sourceText();
  if(!text)throw Error('元の出力ログをもう一度開いてください。');
  const {trajectory:frames=[],frequencies:freq=[]}=Formats.parse(text,state.m.source.filename);
  const first=frames[0],length=frames.length;
  if(!length&&!freq.length)throw Error('対応する構造履歴・振動数を取得できませんでした。');
  const energies=frames.map(f=>f.energy).filter(Number.isFinite);
  const lo=Math.min(...energies),hi=Math.max(...energies);
  const graph=energies.length===length&&length>1?
    `<svg viewBox="0 0 480 64" aria-label="エネルギーの履歴" class="trajPlot"><path d="M6 56H474" stroke="var(--line)" stroke-dasharray="3 3"/><path d="M${frames.map((f,i)=>[6+i/(length-1)*468,56-48*(f.energy-lo)/(hi-lo||1)].join(' ')).join('L')}" fill="none" stroke="var(--blue)" stroke-linecap="round" stroke-linejoin="round" stroke-width="2"/><circle id="cursor" r="4.5" fill="var(--blue)"/></svg>`:'';
  show('構造履歴と振動数','Activity',
    (length>1?`<div class="trajScene"><canvas id="frameModel" aria-label="最適化の構造を回転して確認"></canvas>
    <span class="pill" id="frameNum"></span><span class="pill" id="frameEnergy"></span></div>${graph}
    <div class="row"><button data-action="toggleMovie" class="btn" id="movie">再生</button><input type="range" style="flex:1;accent-color:var(--blue);height:22px" id="frameIndex" min="0" max="${length-1}" value="0" aria-label="構造ステップ"></div>
    <p>出力にある構造を順に表示します。時間発展を表す動画ではありません。エネルギーは対応を確認できた場合に表示します。</p>`:'')+
    (freq.length?`<h3>振動数（cm⁻¹）</h3><div class="row">${freq.map(v=>`<span class="pill ${v<0?'danger':''}">${num(v,2)}${v<0?' · 虚振動':''}</span>`).join('')}</div>`:'')+
    (length>1?FrameExport.controls('trajOut'):'')+
    bar(btn('saveMovie','解析値 CSV','Download')+(length>1?primary('useFrame','この構造を開く','Box'):btn('source','元ファイルへ'))),true);
  let pos=0,playing,viewer;
  const stop=()=>{clearInterval(playing);playing=null;if($('#movie'))$('#movie').textContent='再生'};
  clearPlayback=()=>{stop();viewer?.dispose()};
  actions.saveMovie=()=>download(state.m.name+'-analysis.csv',[
    'frame,energy_Ha',...frames.map((f,i)=>[i+1,f.energy??''].join(',')),'','index,wavenumber_cm-1',...freq.map((v,i)=>[i+1,v].join(','))
  ].join('\r\n'),'text/csv');
  if(length<2)return;
  viewer=Renderer.create($('#frameModel'),document.createElement('canvas'),()=>{},()=>{});
  viewer.load({atoms:first.atoms,angle:state.m.angle},false);
  function render(n){
    pos=n;
    const f=frames[n],v=viewer.state;
    v.atoms=f.atoms;v.bonds=Molecule.bonds(f.atoms);
    $('#frameIndex').value=pos;
    $('#frameNum').textContent=(pos+1)+' / '+length;
    $('#frameEnergy').textContent=Number.isFinite(f.energy)?num(f.energy,9)+' Ha':'エネルギー記載なし';
    const cursor=$('#cursor');
    if(cursor){cursor.setAttribute('cx',6+n/(length-1)*468);cursor.setAttribute('cy',56-48*(f.energy-lo)/(hi-lo||1))}
    viewer.update();
  }
  render(0);
  const cancel=FrameExport.bind('trajOut',{view:viewer.state,name:state.m.name+'-trajectory',stop,
    frames:frames.map((p,i)=>({...p,step:i+1,title:state.m.name,subtitle:'Geometry history',energyUnit:'Ha',
      caption:Number.isFinite(p.energy)?'E = '+p.energy.toFixed(9)+' Ha':'Geometry '+(i+1)+' / '+length}))});
  clearPlayback=()=>{cancel();stop();viewer.dispose()};
  $('#frameIndex').oninput=e=>{stop();render(+e.target.value)};
  actions.toggleMovie=()=>{
    if(playing)return stop();
    if(pos===length-1)render(0);
    $('#movie').textContent='停止';
    playing=setInterval(()=>{render(pos+1);if(pos===length-1)stop()},Math.max(110,Math.min(640,4300/length)));
  };
  actions.useFrame=()=>{
    const m={atoms:frames[pos].atoms,charge:state.m.charge,name:state.m.name+' · '+(pos+1),multiplicity:state.m.multiplicity||1};
    close();openMolecule(m,{run:false});
  };
};
