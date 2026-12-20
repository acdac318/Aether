// Local single-coordinate spectroscopy. No implicit electronic-structure requests.
;(() => {
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const el=k=>document.getElementById('vc'+k);
  const {min,max,abs,round}=Math;
  const number=(k,label,v)=>field(label,'vc'+k,v,'number','step="any"');
  const btn=(k,label,cls='')=>'<button type="button" class="btn '+cls+'" id="vc'+k+'">'+esc(label)+'</button>';
  const grid=(...fields)=>'<div style="display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,164px),1fr));gap:8px;align-items:center">'+fields.join('')+'</div>';
  const fmt=(n,d=2)=>Number.isFinite(n)?n.toFixed(d):'—';
  const sci=n=>Number.isFinite(n)?n.toExponential(3):'—';
  const tag=l=>l.from+' → '+l.to;
  const ink='#102644',muted='#415e76',lineColor='#2e5dbd',teal='#087c80',orange='#b84820';
  const tx=(s,x,y,size=20,color=muted,anchor='start',weight=450)=>'<text x="'+x+'" y="'+y+'" font-size="'+size+'" fill="'+color+'" text-anchor="'+anchor+'" font-weight="'+weight+'">'+esc(s)+'</text>';
  const seg=(x,y,X,Y,c='#d8e3ed',w=1)=>'<path d="M'+x+' '+y+'L'+X+' '+Y+'" fill="none" stroke="'+c+'" stroke-width="'+w+'"/>';
  const path=(a,c,w,fill='none')=>'<path d="M'+a.map(([u,v])=>fmt(u)+' '+fmt(v)).join('L')+'" stroke="'+c+'" stroke-width="'+w+'" fill="'+fill+'" stroke-linejoin="round"/>';
  function chart(r,selected,levels){
    const line=r.lines[selected];
    const x0=110,x1=936,y0=101,y1=424;
    const lo=levels?r.xs[0]:r.lo,hi=levels?r.xs.at(-1):r.hi;
    const low=0,high=levels?r.states.at(-1).energy*1.18:1.08;
    const x=v=>x0+(x1-x0)*(v-lo)/(hi-lo),y=v=>y1-(y1-y0)*(v-low)/(high-low);
    const caption=levels?t('Stretch levels','伸縮振動の準位'):r.model==='stretch'?t('Stretch transitions','伸縮振動遷移'):
      (r.emission?t('Emission','発光'):t('Absorption','吸収'))+(r.derivative?' · FC + HT':' · FC');
    let svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 544" width="1000" height="544" font-family="Segoe UI,Arial,sans-serif">'+
      '<rect width="1000" height="544" fill="white"/><defs><clipPath id="vcClip"><rect x="110" y="92" width="826" height="334"/></clipPath></defs>'+
      tx(caption,32,45,29,ink,'start',650)+tx(tag(line)+'   ·   '+fmt(line.wavenumber)+' cm⁻¹',962,45,25,orange,'end',650);
    svg+=tx(levels?'V − Vₘᵢₙ   /   cm⁻¹':t('Relative line strength','相対線強度'),32,83,19);
    const sub=levels?'μ = '+fmt(r.mass,4)+' u':t('Gaussian FWHM','ガウス半値幅')+' '+fmt(r.fwhm,1)+' cm⁻¹';
    svg+=tx(sub,962,83,18,muted,'end');
    for(let j=0;j<=4;j++){
      const v=levels?high*j/4:j/4;
      svg+=seg(x0,y(v),x1,y(v))+tx(fmt(v,levels?0:2),x0-12,y(v)+6,17,muted,'end');
    }
    for(let j=0;j<=5;j++){
      const f=lo+(hi-lo)*j/5;
      svg+=seg(x(f),y1,x(f),y1+7,muted)+tx(fmt(f,levels?2:0),x(f),y1+30,17,muted,'middle');
    }
    svg+='<g clip-path="url(#vcClip)">';
    if(levels){
      const active=r.states[line.to];
      for(const state of r.states){
        const selected=state===active;
        const h=y(state.energy);
        svg+=seg(x0,h,x1,h,selected?orange:state.index===0?teal:'#a7b5c9',selected?2.8:1.35);
        if(r.states.length<=10||selected)svg+=tx('v '+state.index,x1-7,h-5,15,selected?orange:muted,'end');
      }
      const amp=max(...active.psi.map(abs)),height=min(29,(y1-y0)/r.states.length*.56);
      const values=r.xs.map((q,i)=>[x(q),y(active.energy)-height*active.psi[i]/amp]);
      svg+=path(values,orange,2.1,'#bd572329');
      svg+=path(r.xs.map((q,i)=>[x(q),max(-100,y(r.potential[i]))]),lineColor,3.5);
      svg+=seg(x(r.rMin),y(r.states[0].energy),x(r.rMin),y(active.energy),teal,2.5);
    }else{
      const strongest=max(...r.lines.map(p=>p.strength));
      const a=r.spectrum.map(([q,z])=>[x(q),y(z)]);
      svg+=path([[x0,y1],...a,[x1,y1]],'none',0,'#e8f3f7');
      for(const l of r.lines)if(l.strength>strongest*1e-6)svg+=seg(x(l.wavenumber),y1,x(l.wavenumber),y(l.strength/strongest),'#62b1b8',2);
      svg+=path(a,lineColor,3.7);
      const px=x(line.wavenumber),py=y(line.strength/strongest);
      svg+=seg(px,y1,px,py,orange,3)+'<circle cx="'+px+'" cy="'+py+'" r="6.5" fill="'+orange+'" stroke="white" stroke-width="2"/>';
    }
    svg+='</g>'+seg(x0,y1,x1,y1,muted,1.5)+tx(levels?t('Distance / Å','距離 / Å'):t('Wavenumber / cm⁻¹','波数 / cm⁻¹'),516,486,21,ink,'middle',620);
    let note=r.model==='harmonic'?'νᵢ '+r.initial+'   ·   ν𝒻 '+r.final+' cm⁻¹   ·   Δq '+fmt(r.offset,3)+'   ·   '+r.temperature+' K':
      levels?t('Wavefunction scaled for display','波動関数を表示用に拡大'):r.withDipole?t('Input dipole curve','入力双極子曲線'):t('Model dipole slope','モデル双極子勾配')+' '+r.slope+' D/Å';
    svg+=tx('Aether  /  1D',30,528,17,muted,'start',630)+tx(note,962,528,17,muted,'end')+'</svg>';
    return svg;
  }
  function open(initial){
    const V=Vibronic;
    show(t('Vibronic & stretch spectra','振電・伸縮振動スペクトル'),'',[
      '<style>#panel:has(#vcRoot){width:min(874px,calc(100vw - 24px))}#vcRoot .row{gap:6px;flex-wrap:wrap}#vcPlot svg{width:100%;height:auto;display:block;cursor:crosshair;border-radius:10px}#vcRoot table{width:100%;font-variant-numeric:tabular-nums;white-space:nowrap}#vcRoot td,#vcRoot th{text-align:right;padding:6px 9px}#vcRoot tr[aria-selected=true]{background:#2078da24}#vcRoot button{white-space:normal}</style>',
      '<div id="vcRoot"><div id="vcInputs">',
      grid(select(t('Model','モデル'),'vcModel',{harmonic:t('Vibronic · FC / HT','振電 · FC / HT'),stretch:t('Anharmonic stretch · 1D','非調和伸縮 · 1D')}),btn('Example',t('Load example','例を読み込む'))),
      '<div id="vcHarmonic"><div class="small">'+t('One displaced mode. Set the initial and final frequencies in the direction of the transition. Δq uses the initial oscillator length.','変位した 1 モード。遷移方向に沿って初状態と終状態の振動数を入力します。Δq の単位は初状態の振動子長です。')+'</div>',
      grid(select(t('Process','過程'),'vcProcess',{abs:t('Absorption','吸収'),em:t('Emission','発光')}),number('Origin','0–0 · cm⁻¹',22000),
        number('Initial',t('Initial · cm⁻¹','初状態 · cm⁻¹'),1350),number('Final',t('Final · cm⁻¹','終状態 · cm⁻¹'),1150),
        number('Offset','Δq',1.65),number('Temp',t('Temperature · K','温度 · K'),298.15),number('Mu','μ₀ · D',1),number('HT','dμ / dq · D',.12),
        number('N',t('Final levels','終準位数'),20)),
      '<div class="small">'+t('Set dμ/dq to zero for FC only. The linear HT term includes interference with FC.','FC のみなら dμ/dq を 0 にします。線形 HT では FC との干渉を含めます。')+'</div></div>',
      '<div id="vcStretch"><div class="small">'+t('Distance Å, energy Ha, optional signed dipole component D. Supply one distance scan with an interior minimum.','距離 Å、エネルギー Ha、任意で符号付き双極子成分 D。極小を含む距離走査を入力してください。')+'</div>',
      '<textarea spellcheck="false" id="vcData" aria-label="PES data" style="font-family:monospace;font-size:12px;width:100%;height:112px"></textarea>',
      '<div class="row">'+btn('Import',t('Open PES CSV…','PES CSV を開く…'))+'<input type="file" accept=".csv,.txt,.tsv" id="vcFile" hidden><span class="small" id="vcSource"></span></div>',
      grid(number('Mass',t('Reduced mass · u','換算質量 · u'),.504),number('Count',t('Levels incl. v = 0','v = 0 を含む準位数'),7),
        select(t('Grid intervals','差分区間数'),'vcGrid',{'512':'512','1024':'1024','2048':'2048','4096':'4096'}),number('Slope',t('Model slope · D/Å','モデル勾配 · D/Å'),0)),
      '<div class="small">'+t('Without a dipole curve, a zero slope leaves intensities blank. A nonzero slope assumes a linear dipole.','双極子曲線がないとき、勾配 0 は強度を空欄にします。勾配を指定すると線形双極子を仮定します。')+'</div></div>',
      grid(number('Width',t('Gaussian FWHM · cm⁻¹','ガウス半値幅 · cm⁻¹'),180),btn('Run',t('Calculate','計算する'),'primary')),
      '</div><div id="vcStatus" class="note" role="status"></div><div id="vcResults" hidden>',
      '<div id="vcPlot"></div><div id="vcReadout" class="small"></div>',
      '<div class="row">'+btn('Toggle',t('Spectrum','スペクトル'))+btn('PNG','PNG')+btn('SVG','SVG')+btn('Book',t('Chart XLSX','グラフ XLSX'))+btn('CSV',t('Lines CSV','遷移 CSV'))+btn('Curve',t('Curve CSV','曲線 CSV'))+'</div>',
      '<div id="vcTable" style="overflow:auto;max-height:218px"></div>',
      '<div class="small">'+t('Line strengths exclude frequency factors and absolute cross sections. Each plot trace is independently normalized.','線強度には周波数因子や絶対断面積を含みません。各曲線は独立に規格化します。')+'</div></div></div>'
    ].join(''),true);
    let r=null,selected=0,source='',levels=false;
    const stretch=()=>el('Model').value==='stretch';
    const set=(k,v)=>el(k).value=v;
    const numberAt=k=>{const x=el(k).value.trim();if(!x||!Number.isFinite(+x))throw Error(t('Enter a number for ','数値を入力してください ')+k);return +x};
    const status=s=>el('Status').textContent=s;
    function invalidate(){el('Results').hidden=true;r=null;status('')}
    function mode(){el('Harmonic').hidden=stretch();el('Stretch').hidden=!stretch()}
    function data(points,name){
      set('Data',points.map(p=>[p.r,p.energy,...(p.dipole==null?[]:[p.dipole])].join(',')).join('\n'));
      el('Source').textContent=name;
    }
    function example(){
      invalidate();mode();
      if(stretch()){
        data(V.example(),t('Morse potential · model data','モースポテンシャル・モデルデータ'));
        set('Mass',.504);set('Count',7);set('Grid','1024');set('Slope',0);set('Width',60);
      }else{
        set('Process','abs');set('Temp',298.15);set('Initial',1350);set('Final',1150);set('Origin',22000);
        set('Offset',1.65);set('Mu',1);set('HT',.12);set('N',20);set('Width',180);
      }
      globalThis.captureConditions?.();
    }
    function draw(k){
      selected=k;
      source=chart(r,selected,levels);el('Plot').innerHTML=source;
      const l=r.lines[k];
      const info=[tag(l),fmt(l.wavenumber,3)+' cm⁻¹'];
      if(l.strength!=null)info.push('S '+sci(l.strength)+' D²');
      if(stretch()){
        info.push(t('Spacing','間隔')+' '+fmt(l.spacing)+' cm⁻¹',t('Edge probability','境界確率')+' '+sci(l.edge));
      }else info.push('FC '+sci(l.factor),'μꜰᴄ '+sci(l.fcMoment)+' D','μʜᴛ '+sci(l.htMoment)+' D',t('Interference','干渉')+' '+sci(l.interference)+' D²');
      el('Readout').textContent=info.join('   ·   ');
      el('Toggle').hidden=!stretch()||!r.spectrum;el('Toggle').textContent=levels?t('Spectrum','スペクトル'):t('Levels','準位');
      for(const row of el('Table').querySelectorAll('tr[data-line]'))row.setAttribute('aria-selected',+row.dataset.line===k?'true':'false');
    }
    function table(){
      const h=stretch()?['v','cm⁻¹',t('Spacing','間隔'),'S / D²',t('Edge probability','境界確率')]:
        ['vᵢ → v𝒻','cm⁻¹','FC',t('Population','占有率'),t('Interference · D²','干渉 · D²'),'S / D²'];
      const a=r.lines.map((l,i)=>({l,i})).filter(({l})=>stretch()||l.strength>r.total*1e-9);
      if(!stretch())a.sort((a,b)=>a.l.wavenumber-b.l.wavenumber);
      const rows=a.map(({l,i})=>{
        const cells=stretch()?[fmt(l.spacing),sci(l.strength),sci(l.edge)+(l.nearEdge?' ⚠':'')]:[sci(l.factor),sci(l.population),sci(l.interference),sci(l.strength)];
        return '<tr data-line="'+i+'"><td><button type="button" class="btn">'+tag(l)+'</button></td><td>'+fmt(l.wavenumber,3)+'</td>'+cells.map(v=>'<td>'+esc(v)+'</td>').join('')+'</tr>';
      });
      el('Table').innerHTML='<table><thead><tr>'+h.map(v=>'<th>'+esc(v)+'</th>').join('')+'</tr></thead><tbody>'+rows.join('')+'</tbody></table>';
    }
    function run(){
      invalidate();
      try{
        globalThis.captureConditions?.();
        const fwhm=numberAt('Width'),info=[];
        if(stretch()){
          r=V.stretch({points:V.parse(el('Data').value),mass:numberAt('Mass'),levels:numberAt('Count'),grid:numberAt('Grid'),slope:numberAt('Slope'),fwhm});
          levels=true;
          info.push(t('Levels','準位')+' '+r.states.length,'ZPE '+fmt(r.states[0].energy)+' cm⁻¹','rₘᵢₙ '+fmt(r.rMin,4)+' Å');
          if(r.coarseSampling)info.push(t('Refine sampling near the minimum.','極小近くの走査を細かくしてください。'));
          if(r.lines.some(l=>l.nearEdge))info.push(t('Edge-sensitive levels marked ⚠. Extend the scan.','⚠ の準位は端の影響に注意。走査範囲を広げてください。'));
          if(r.withDipole)info.push(t('Dipole curve from input','入力した双極子曲線を使用'));
          else if(r.slope)info.push(t('Intensities assume a linear model.','強度は線形モデルの仮定値です。'));
        }else{
          r=V.harmonic({origin:numberAt('Origin'),initial:numberAt('Initial'),final:numberAt('Final'),offset:numberAt('Offset'),
            dipole:numberAt('Mu'),derivative:numberAt('HT'),temperature:numberAt('Temp'),levels:numberAt('N'),emission:el('Process').value==='em',fwhm});
          levels=false;
          info.push(t('Strength captured','強度の回収率')+' '+fmt(100*r.captured)+'%',t('Initial levels','初期準位数')+' '+r.initialLevels);
          if(r.thermalTail>1e-4)info.push(t('Thermal tail omitted','熱分布の打ち切り')+' '+fmt(100*r.thermalTail)+'%');
          if(r.captured<.995)info.push(t('Check final-level cutoff and positive photon energies.','終準位の打ち切りと正の光子エネルギー範囲を確認してください。'));
        }
        if(r.underresolved)info.push(t('Increase FWHM for a resolved envelope.','半値幅を広げるとピークを解像できます。'));
        status(info.join('   ·   '));el('Results').hidden=false;table();draw(stretch()?0:r.lines.reduce((a,l,i)=>l.strength>r.lines[a].strength?i:a,0));
      }catch(e){status(e.message)}
    }
    const csv=({headers,rows})=>[headers,...rows].map(row=>row.join(',')).join('\r\n')+'\r\n';
    function book(){
      return levels?{name:'Stretch',headers:['r_A','V_cm-1','psi_v'+r.lines[selected].to],rows:r.xs.map((x,i)=>[x,r.potential[i],r.states[r.lines[selected].to].psi[i]]),
        xCol:0,yCol:1,unit:'cm-1'}:{name:'Spectrum',headers:['Wavenumber_cm-1','Normalized_strength','Area_density_D2_cm'],rows:r.spectrum,xCol:0,yCol:1,unit:'relative'};
    }
    el('Inputs').oninput=e=>{if(e.target!==el('File'))invalidate();if(e.target===el('Data'))el('Source').textContent=''};
    el('Model').onchange=()=>{invalidate();mode();if(stretch()&&!el('Data').value)example()};
    el('Example').onclick=example;el('Run').onclick=run;
    el('Table').onclick=e=>{const row=e.target.closest('tr[data-line]');if(row)draw(+row.dataset.line)};
    el('Toggle').onclick=()=>{levels=!levels;draw(selected)};
    el('Plot').onclick=e=>{
      const rect=el('Plot').getBoundingClientRect(),x=(e.clientX-rect.left)*1000/rect.width,y=(e.clientY-rect.top)*544/rect.height;
      const energy=levels?(424-y)/323*r.states.at(-1).energy*1.18:r.lo+(x-110)/826*(r.hi-r.lo);
      const top=max(...r.lines.map(l=>l.strength||0)),dist=l=>levels?abs(l.level-energy):l.strength>top*1e-8?abs(l.wavenumber-energy):Infinity;
      draw(r.lines.reduce((i,l,j)=>dist(l)<dist(r.lines[i])?j:i,0));
      const row=el('Table').querySelector('tr[aria-selected=true]');if(row)el('Table').scrollTop=max(0,row.offsetTop-el('Table').offsetTop-48);
    };
    el('CSV').onclick=()=>download('vibronic-lines.csv',csv(V.table(r)),'text/csv');
    el('Curve').onclick=()=>download('vibronic-curve.csv',csv(book()),'text/csv');
    el('Book').onclick=()=>download('vibronic.xlsx',EnergyBook.profile(book()));
    function figure(){
      if(!levels)return AetherPlot.svg({width:1000,height:600,title:r.model==='stretch'?'':(r.emission?'Emission':'Absorption')+' · '+(r.derivative?'FC + HT':'FC'),xLabel:'Wavenumber (cm⁻¹)',yLabel:'Relative line strength',zeroY:true,reverseX:r.model==='stretch',series:[AetherPlot.pairs(r.spectrum)]});
      const x=[r.xs[0],r.xs.at(-1)];
      return AetherPlot.svg({xLabel:'Distance (Å)',yLabel:'V − Vₘᵢₙ (cm⁻¹)',yRange:[0,r.states.at(-1).energy*1.18],
        series:[...r.states.map(state=>({x,y:[state.energy,state.energy],color:'#698099'})),{x:r.xs,y:r.potential,color:'#143f80'}]});
    }
    el('SVG').onclick=()=>download('vibronic.svg',figure(),'image/svg+xml');
    el('PNG').onclick=()=>AetherPlot.downloadPNG(figure(),'vibronic.png').catch(e=>status(e.message));
    el('Import').onclick=()=>el('File').click();
    el('File').onchange=async()=>{
      const file=el('File').files[0],root=el('Root');set('File','');if(!file)return;
      try{
        if(file.size>2e6)throw Error('CSV ≤ 2 MB');
        const rows=V.parse(await file.text());if(!root.isConnected)return;
        invalidate();data(rows,file.name);globalThis.captureConditions?.();
      }catch(e){if(root.isConnected)status(e.message)}
    };
    globalThis.restoreConditions?.('vibronic');
    if(initial){
      set('Model','stretch');data(initial.points,initial.name);set('Mass',initial.mass);set('Slope',0);set('Width',60);
      set('Count',7);set('Grid','1024');globalThis.captureConditions?.();
    }
    mode();
  }
  globalThis.openVibronic=open;
  actions.vibronic=()=>open();
})();
