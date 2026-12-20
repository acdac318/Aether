;(() => {
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const by=k=>document.getElementById('pes'+k);
  const button=(k,title,cls='')=>'<button type="button" class="btn '+cls+'" id="pes'+k+'">'+esc(title)+'</button>';
  const palette=[[19,38,92],[37,91,157],[33,151,159],[137,209,153],[251,223,111]];
  const diverge=[[32,82,190],[73,164,203],[249,250,251],[240,142,101],[186,45,73]];
  const ink='#142747',muted='#465d78';
  const clamp=x=>Math.min(1,Math.max(0,x));
  const scale=(list,v)=>{
    const u=clamp(v)*(list.length-1),i=Math.min(list.length-2,Math.floor(u));
    return list[i].map((x,k)=>Math.round(x+(list[i+1][k]-x)*(u-i)));
  };
  const fmt=(v,n=3)=>Number.isFinite(v)?v.toFixed(n):'—';
  const valueLabel=p=>p.distances.map(x=>fmt(x)).join(' × ')+' Å';
  const unit={density:'e/a₀³',difference:'e/a₀³',mo:'a₀⁻³ᐟ²',esp:'Ha/e'};
  const english=en=>en;
  const fieldTitle=(r,p,local=t)=>r.kind==='difference'?'Δρ = ρ − ρ (#'+(r.reference+1)+')':r.kind==='density'?local('Electron density','電子密度'):r.kind==='esp'?local('Electrostatic potential','静電ポテンシャル'):
    'MO '+(p.mo?.number||'')+' '+(p.mo?.spin||'')+' '+local('amplitude','振幅');
  const level=r=>r.settings.method.toUpperCase()+' / '+r.settings.basisSet.toUpperCase();
  function drawText(c,msg,x,y,size=25,align='left',color=ink,bold=false,maxWidth=790){
    c.font=(bold?'600 ':'400 ')+size+'px "Segoe UI","Yu Gothic UI",sans-serif';
    c.textAlign=align;c.fillStyle=color;c.fillText(msg,x,y,maxWidth);
  }
  function line(c,x,y,u,v,color,width=2){
    c.strokeStyle=color;c.lineWidth=width;c.beginPath();c.moveTo(x,y);c.lineTo(u,v);c.stroke();
  }
  function disk(c,x,y,r,color,border,width=2){
    c.beginPath();c.arc(x,y,r,0,Math.PI*2);c.fillStyle=color;c.fill();
    if(border){c.strokeStyle=border;c.lineWidth=width;c.stroke()}
  }
  function key(c,pal,x,y,w,left,right){
    const g=c.createLinearGradient(x,0,x+w,0);
    pal.forEach((v,i)=>g.addColorStop(i/(pal.length-1),'rgb('+v.join(',')+')'));
    c.fillStyle=g;c.fillRect(x,y,w,14);
    drawText(c,left,x,y+44,22,'left',muted);
    drawText(c,right,x+w,y+44,22,'right',muted);
  }
  function raster(c,values,nx,ny,x,y,w,h,pal,transform,flip=false){
    const tmp=document.createElement('canvas'),res=450;
    tmp.width=res;tmp.height=res;
    const ctx=tmp.getContext('2d'),im=ctx.createImageData(res,res);
    const lut=Array.from({length:512},(_,i)=>scale(pal,i/511));
    for(let j=0;j<res;j++){
      const b=(flip?1-j/(res-1):j/(res-1))*(ny-1),v=Math.min(ny-2,Math.floor(b)),f=b-v;
      for(let i=0;i<res;i++){
        const a=i/(res-1)*(nx-1),u=Math.min(nx-2,Math.floor(a)),g=a-u,k=u+nx*v;
        const value=(1-f)*((1-g)*values[k]+g*values[k+1])+f*((1-g)*values[k+nx]+g*values[k+nx+1]);
        const rgb=Number.isFinite(value)?lut[Math.floor(511*clamp(transform(value)))]:[231,235,240];
        const p=4*(i+res*j);
        im.data[p]=rgb[0];im.data[p+1]=rgb[1];im.data[p+2]=rgb[2];im.data[p+3]=255;
      }
    }
    ctx.putImageData(im,0,0);c.drawImage(tmp,x,y,w,h);
  }
  // Subdivide the bilinear interpolation before marching triangles. Never fill gaps.
  function contours(c,r,vals,X,Y,hi){
    if(!hi)return;
    const subX=Math.ceil(40/(r.nx-1)),subY=Math.ceil(40/(r.ny-1));
    const columns=(r.nx-1)*subX+1,rows=(r.ny-1)*subY+1,grid=new Float64Array(columns*rows);
    for(let j=0;j<rows;j++)for(let i=0;i<columns;i++){
      const a=i/subX,b=j/subY,u=Math.min(r.nx-2,Math.floor(a)),v=Math.min(r.ny-2,Math.floor(b));
      const f=a-u,g=b-v,k=u+v*r.nx;
      grid[i+j*columns]=(1-g)*((1-f)*vals[k]+f*vals[k+1])+g*((1-f)*vals[k+r.nx]+f*vals[k+r.nx+1]);
    }
    c.save();c.lineWidth=2;c.strokeStyle='#ffffffaa';
    for(let level=1;level<9;level++){
      const cut=hi*level/9;
      c.beginPath();
      for(let j=0;j<rows-1;j++)for(let i=0;i<columns-1;i++){
        const k=i+j*columns,n=columns;
        for(const tri of [[k,k+1,k+n+1],[k,k+n+1,k+n]]){
          if(tri.some(a=>!Number.isFinite(grid[a])))continue;
          let start=true;
          for(let l=0;l<3;l++){
            const a=tri[l],b=tri[(l+1)%3];
            if((grid[a]<cut)===(grid[b]<cut))continue;
            const f=(cut-grid[a])/(grid[b]-grid[a]);
            const x=X((a%n+(b%n-a%n)*f)/subX),y=Y((Math.floor(a/n)+(Math.floor(b/n)-Math.floor(a/n))*f)/subY);
            if(start)c.moveTo(x,y);else c.lineTo(x,y);start=false;
          }
        }
      }
      c.stroke();
    }
    c.restore();
  }
  const chart={x:125,y:111,w:611,h:425};
  function plot(c,r,active,local=t){
    const {x,y,w,h}=chart,twod=r.ny>1;
    const values=r.points.map(p=>p.delta??NaN);
    const hi=Math.max(...values.filter(Number.isFinite)),span=hi||1;
    const X=i=>x+i*w/(r.nx-1),Y=j=>y+h-j*h/(twod?r.ny-1:span);
    drawText(c,local('Relative energy','相対エネルギー')+' · kJ/mol',38,48,31,'left',ink,true);
    if(twod)key(c,palette,470,26,282,'0',fmt(hi,2));
    drawText(c,twod?r.axes[1].label+' · Å':'ΔE',x,92,24,'left',muted,true);
    if(twod){
      raster(c,values,r.nx,r.ny,x,y,w,h,palette,v=>v/span,true);
      contours(c,r,values,X,Y,hi);
    }else{
      for(let i=0;i<=4;i++)line(c,x,Y(i*span/4),x+w,Y(i*span/4),'#d9e3ed');
      for(let i=1;i<r.nx;i++)if(Number.isFinite(values[i-1])&&Number.isFinite(values[i]))
        line(c,X(i-1),Y(values[i-1]),X(i),Y(values[i]),'#237fc5',5);
    }
    for(let i=0;i<=4;i++){
      const val=k=>{const a=r.axes[k].values;return a[0]+(a.at(-1)-a[0])*i/4};
      drawText(c,fmt(val(0)),x+i*w/4,y+h+40,23,'center',muted);
      const vy=twod?val(1):i*span/4;
      drawText(c,twod?fmt(vy):vy>=10000?vy.toExponential(1):fmt(vy,1),x-15,y+h-i*h/4+8,23,'right',muted,false,103);
    }
    drawText(c,r.axes[0].label+' · Å',x+w/2,626,26,'center',ink,true);
    function marker(i){
      const x0=X(i%r.nx),y0=Y(twod?Math.floor(i/r.nx):values[i]);
      if(!Number.isFinite(values[i])){
        const v=twod?y0:y+h/2;
        line(c,x0-6,v-6,x0+6,v+6,'#ac4451',3);line(c,x0-6,v+6,x0+6,v-6,'#ac4451',3);return;
      }
      disk(c,x0,y0,twod?4:r.nx>35?4:8,twod?'#17233b88':'#2362af',twod?'#ffffff66':'#fff');
      if(i===r.best&&i!==active)disk(c,x0,y0,12,'#19a785','#fff',3);
      if(i===active)disk(c,x0,y0,12,'#ff108d');
    }
    r.points.forEach((_,i)=>{if(i!==active)marker(i)});marker(active);
  }
  function slice(c,r,p,limit,local=t){
    drawText(c,fieldTitle(r,p,local),40,48,30,'left',ink,true,415);
    if(!p.field){drawText(c,p.error||'—',400,335,25,'center',muted,false,690);return}
    const signed=r.kind!=='density',pal=signed?diverge:palette;
    key(c,pal,465,26,295,signed?'−'+limit:'0','+'+limit+' '+unit[r.kind]);
    const x=150,y=85,w=490;
    raster(c,p.field,r.size,r.size,x,y,w,w,pal,signed?v=>.5+.5*v/limit:v=>Math.log1p(Math.max(0,v)*40)/Math.log1p(limit*40));
    const positions=p.atoms.map(a=>PES.project(r.plane,a)).map(([u,v,z])=>[x+u*w,y+(1-v)*w,z]);
    c.save();c.setLineDash([6,7]);
    for(const axis of r.axes){
      const [a,b]=axis.pair.map(i=>positions[i]);
      line(c,a[0],a[1],b[0],b[1],'#15264faa',3);
    }
    c.restore();
    positions.forEach(([u,v,z],i)=>{
      c.globalAlpha=Math.abs(z)<.08?1:.4;
      disk(c,u,v,13,'#fff',ink,2);
      drawText(c,p.atoms[i].el,u,v+7,18,'center',ink,true,23);
    });
    c.globalAlpha=1;
    const length=[.25,.5,1,2,5,10,20].filter(d=>d<r.plane.span*.36).at(-1)||.25;
    const right=x+length*w/r.plane.span;
    line(c,x,609,right,609,ink,4);line(c,x,601,x,617,ink,3);line(c,right,601,right,617,ink,3);
    drawText(c,length+' Å',right+10,617,22,'left',muted);
    drawText(c,r.plane.angle+'° · '+r.size+'²',x+w,617,23,'right',muted);
  }
  function page(canvas,r,index,limit,part){
    const c=canvas.getContext('2d'),p=r.points[index];
    canvas.width=part?1000:1920;canvas.height=part?810:1080;c.fillStyle='#fff';c.fillRect(0,0,canvas.width,canvas.height);
    if(part){c.scale(1.25,1.25);if(part==='plot')plot(c,r,index);else slice(c,r,p,limit);return canvas}
    drawText(c,'Aether   /   '+FrameExport.defaultTitle(r.name),76,88,42,'left',ink,true,1160);
    drawText(c,level(r),1840,88,36,'right',muted);
    drawText(c,r.axes.map((a,i)=>a.label+'  '+fmt(p.distances[i])+' Å').join('     '),76,152,34,'left',muted);
    drawText(c,fmt(p.energy,10)+' Ha      ΔE '+fmt(p.delta,3)+' kJ/mol',1840,152,34,'right',ink,true);
    for(const [x,fn] of [[35,()=>plot(c,r,index,english)],[965,()=>slice(c,r,p,limit,english)]]){
      c.save();c.translate(x,204);c.scale(1.15,1.15);fn();c.restore();
    }
    line(c,76,966,1840,966,'#e1e8f4',2);
    drawText(c,r.relaxed?'Relaxed scan · constrained minima':'Rigid distance scan · independent single points',76,1031,30,'left',muted);
    drawText(c,'#'+(index+1)+' / '+r.points.length+'      '+(p.mo?'MO '+p.mo.number+' · '+fmt(p.mo.energy,5)+' Ha'+(p.mo.overlap!=null?'  |S| '+fmt(p.mo.overlap,3):'')+(p.mo.uncertain?' ⚠':''):'min '+fmt(r.min,9)+' Ha'),1840,1031,30,'right',ink);
    return canvas;
  }
  function sliceCSV(r,p){
    const rows=['x_A,y_A,z_A,'+({density:'density_e_bohr3',difference:'delta_density_e_bohr3_vs_point_'+(r.reference+1),mo:'amplitude_bohr_3over2',esp:'esp_Ha_per_e'})[r.kind]];
    for(let j=0;j<r.size;j++)for(let i=0;i<r.size;i++){
      const v=p.field[j*r.size+i];
      rows.push([...PES.coordinates(r.plane,i/(r.size-1),1-j/(r.size-1)),Number.isFinite(v)?v:''].join(','));
    }
    return rows.join('\r\n')+'\r\n';
  }
  actions.pes=(preset,cache)=>{
    const example=preset==='exchange';
    const m=cache?.m??(example?{name:'H + H₂',charge:0,multiplicity:2,atoms:[-1.63,0,.73].map(x=>({el:'H',x,y:0,z:0}))}:state.m);
    const atoms=m.atoms.map(({el,x,y,z})=>({el,x,y,z}));
    if(atoms.length<2)throw Error(t('Choose a molecule with at least two atoms.','2 原子以上の構造を開いてください。'));
    if(atoms.length>64||atoms.some(a=>Molecule.elements.indexOf(a.el)>18))
      throw Error(t('Use 2–64 atoms from H to Ar.','H〜Ar の 2〜64 原子に対応します。'));
    const labels=Object.fromEntries(atoms.map((a,i)=>[i,a.el+(i+1)]));
    const links=(m.links||Molecule.bonds(atoms)).map(([a,b])=>[a,b]);
    const first=cache?.first??(example?[1,0]:view.selected.length===2?[...view.selected]:links[0]||[0,1]);
    const second=links.find(pair=>pair.some(i=>first.includes(i))&&pair.some(i=>!first.includes(i)))||
      [first[0],atoms.findIndex((a,i)=>!first.includes(i))];
    const fieldOptions={density:t('Electron density','電子密度'),difference:t('Density change · Δρ','差電子密度 · Δρ'),mo:t('Phase-aligned MO','位相を揃えた分子軌道'),esp:t('ESP','静電ポテンシャル')};
    const methods={rhf:'RHF',uhf:'UHF',mp2:'MP2','scs-mp2':'SCS-MP2',lda:'LDA'};
    const pairBlock=k=>'<div id="pesAxis'+k+'" style="display:grid;grid-template-columns:repeat(auto-fit,minmax(86px,1fr));gap:7px">'+
      select(k+' · 1', 'pesA'+k,labels)+select(k+' · 2','pesB'+k,labels)+
      field(t('Start · Å','始点 · Å'),'pesLo'+k,'','number','min="0.15" max="30" step="any"')+
      field(t('End · Å','終点 · Å'),'pesHi'+k,'','number','min="0.15" max="30" step="any"')+
      field(t('Points','点数'),'pesN'+k,k==='X'?7:5,'number','min="2" max="81" step="1"')+'</div>';
    const choices={...(globalThis.FrameExport?.supported('mp4')?{mp4:'MP4 · H.264'}:{}),pptx:'PowerPoint · PPTX',png:'PNG · ZIP',...(globalThis.FrameExport?.supported('webm')?{webm:'WebM'}:{})};
    show(t('Potential energy surface','ポテンシャルエネルギー曲面'),'',[
      '<div class="row" style="flex-wrap:wrap"><span class="small">'+esc(m.name)+' · q '+m.charge+' · M '+(m.multiplicity||1)+' · '+t('Independent grid points','各点で独立に計算')+'</span>'+
        button('Example',example?t('Use workspace molecule','作業中の分子を使用'):t('H + H₂ example','H + H₂ の例'))+'</div>',
      '<details id="pesSetup" open><summary style="cursor:pointer;font-weight:600">'+t('Distances and electronic method','距離と計算手法')+'</summary>',
      '<div id="pesGeometry"><div class="split">'+select(t('Dimensions','次元'),'pesMode',{'1':'1D',...(atoms.length>2?{'2':'2D'}:{})})+
      select(t('Method','手法'),'pesMethod',methods)+select(t('Basis','基底関数'),'pesBasis',{'sto-3g':'STO-3G','3-21g':'3-21G','6-31g':'6-31G'})+
      '<label class="row" style="display:flex;align-items:center"><input id="pesFrozen" type="checkbox">'+t('Frozen core · MP2','凍結内殻 · MP2')+'</label></div>',
      '<div class="split">'+select(t('Geometry','構造'),'pesRelax',{rigid:t('Rigid · single points','剛体・一点計算'),relax:t('Relax · fixed scan distances','緩和・走査距離を固定')})+
      '<div id="pesStepsBox">'+field(t('Iterations per point','各点の反復上限'),'pesRelaxSteps',32,'number','min="1" max="160" step="1"')+'</div></div>'+
      pairBlock('X')+pairBlock('Y')+'</div></details>',
      '<div id="pesOptions" style="display:grid;grid-template-columns:repeat(auto-fit,minmax(130px,1fr));gap:7px">'+
      select(t('Field','電子分布'),'pesKind',fieldOptions)+
      '<div id="pesRefBox">'+field(t('Reference point # · 0 = first valid','基準点番号・0 は最初の収束点'),'pesRef',0,'number','min="0" max="225" step="1"')+'</div>'+
      '<div id="pesOrbitalOptions">'+select(t('Orbital','軌道'),'pesOrbital',{homo:'HOMO',lumo:'LUMO',n:'MO #'})+
      '<div id="pesOther">'+field('MO #','pesMO',1,'number','min="1" max="96" step="1"')+'</div></div>'+
      select(t('Slice angle','断面角度'),'pesAngle',{auto:t('Auto','自動'),'0':'0°','45':'45°','90':'90°','-45':'−45°'})+
      field(t('Color limit','色の上限'),'pesLimit',.25,'number','min="0.000001" max="10000" step="any"')+
      select(t('Resolution','解像度'),'pesSize',{standard:t('Standard','標準'),fine:t('Fine','高精細')})+'</div>',
      bar('<span id="pesStatus" class="small" role="status" style="overflow-wrap:anywhere"></span>'+button('Run',t('Calculate','計算する'),'primary')),
      '<div id="pesResults" hidden><div id="pesCharts" style="display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,260px),1fr));gap:6px">',
      '<canvas id="pesPlot" aria-label="PES" style="width:100%;border-radius:11px;cursor:crosshair"></canvas>',
      '<canvas id="pesField" aria-label="Field" style="width:100%;border-radius:11px"></canvas></div>',
      '<div id="pesReadout" class="note" role="status"></div>',
      bar(button('Play',t('Play','再生'))+'<input style="flex:1;min-width:80px" type="range" min="0" value="0" id="pesPosition" aria-label="Frame">'+button('Min',t('Minimum','最小点'))),
      '<div id="pesInfo" class="small"></div><div id="pesLandscape"></div>',
      '<details id="pesInspect"><summary style="cursor:pointer">'+t('Inspect geometry in 3D','3D 構造を確認')+'</summary><div class="trajScene"><canvas id="pesMolecule" aria-label="3D"></canvas></div>'+
      bar(button('Open',t('Open this structure','この構造を開く'))+button('SampleCSV',t('Slice data · CSV','断面データ · CSV')))+'</details>',
      '<div class="row" style="flex-wrap:wrap">'+button('CSV','PES · CSV')+button('GraphSVG','PES · SVG')+button('GraphPNG','PES · PNG')+button('PNG',t('PES + field · PNG','PES と分布 · PNG'))+
      button('Full',t('Larger view','拡大'))+button('Stretch',t('Anharmonic levels','非調和準位'))+'</div>',
      '<details><summary style="cursor:pointer">'+t('Export animation or slides','動画・スライド書き出し')+'</summary>',
      '<div class="split">'+select(t('Format','形式'),'pesFormat',choices)+field('fps','pesFPS',3,'number','min="1" max="30" step="1"')+'</div>',
      bar('<span class="small" id="pesExportStatus"></span>'+button('Export',t('Export frames','連続出力'))),
      '</details><div id="pes3D"></div></div>'
    ].join(''),true);
    const root=by('Results'),observer=new MutationObserver(()=>{if(!root.isConnected)dispose()});
    let worker=null,busy=false,r=null,step=0,timer=null,painter=null,exporting=null,alive=true,surfaceDispose=null,landscape=null;
    function clearSurface(){
      surfaceDispose?.();surfaceDispose=null;
      landscape?.dispose();landscape=null;
      if(root.isConnected)by('3D').replaceChildren();
    }
    const runLabel=t('Calculate','計算する'),cancel=t('Cancel','中止'),play=t('Play','再生');
    const setStatus=msg=>{if(alive&&root.isConnected)by('Status').textContent=msg};
    function stopPlayback(){
      clearInterval(timer);timer=null;if(root.isConnected)by('Play').textContent=play;
    }
    function dispose(){
      if(!alive)return;
      alive=false;stopPlayback();observer.disconnect();clearSurface();worker?.terminate();painter?.dispose();exporting?.abort();
      panel.removeEventListener('close',dispose);
    }
    panel.addEventListener('close',dispose);observer.observe(panel,{childList:true});
    const pair=k=>[+by('A'+k).value,+by('B'+k).value];
    function distances(k){
      const [a,b]=pair(k),d=Molecule.distance(atoms[a],atoms[b]);
      by('Lo'+k).value=fmt(Math.max(.15,d*.8));by('Hi'+k).value=fmt(d*1.25);
    }
    for(const [k,p] of [['X',first],['Y',second]]){
      by('A'+k).value=p[0];by('B'+k).value=p[1]>=0?p[1]:first[1];
      distances(k);
      for(const field of ['A','B'])by(field+k).onchange=()=>distances(k);
    }
    by('Method').value=(m.multiplicity||1)>1?'uhf':Object.hasOwn(methods,state.method)?state.method:'rhf';
    by('Basis').value=m.basisSet||'sto-3g';by('Frozen').checked=!!m.frozenCore;
    by('Angle').value='auto';
    function visible(){
      const two=by('Mode').value==='2';
      by('StepsBox').hidden=by('Relax').value!=='relax';
      by('AxisY').style.display=two?'grid':'none';by('NX').max=two?21:81;by('NY').max=21;
      by('OrbitalOptions').hidden=by('Kind').value!=='mo';by('RefBox').hidden=by('Kind').value!=='difference';
      by('Other').hidden=by('Orbital').value!=='n';
      if(!busy&&!exporting)by('Frozen').disabled=!by('Method').value.includes('mp2');
    }
    function fieldSpec(){
      const kind=by('Kind').value,angle=by('Angle').value;
      return {kind,angle:angle==='auto'?'auto':Number(angle),reference:by('Ref').valueAsNumber?by('Ref').valueAsNumber-1:undefined,
        orbital:by('Orbital').value==='n'?by('MO').valueAsNumber:by('Orbital').value,
        size:kind==='esp'?(by('Size').value==='fine'?96:56):(by('Size').value==='fine'?160:96)};
    }
    function settings(){
      const axes=(by('Mode').value==='2'?['X','Y']:['X']).map(k=>({pair:pair(k),
        lo:by('Lo'+k).valueAsNumber,hi:by('Hi'+k).valueAsNumber,steps:by('N'+k).valueAsNumber}));
      return {atoms,links,axes,method:by('Method').value,basisSet:by('Basis').value,charge:m.charge||0,multiplicity:m.multiplicity||1,
        frozenCore:by('Method').value.includes('mp2')&&by('Frozen').checked,tuning:m.tuning,
        relax:by('Relax').value==='relax',maxSteps:by('RelaxSteps').valueAsNumber};
    }
    const limit=()=>Number.isFinite(by('Limit').valueAsNumber)&&by('Limit').valueAsNumber>0&&by('Limit').valueAsNumber<=1e4?by('Limit').valueAsNumber:.25;
    const index=()=>r.order[step];
    function draw3d(){
      if(!r||!by('Inspect').open)return;
      if(!painter){
        painter=Renderer.create(by('Molecule'),null,()=>{},()=>{});
        painter.load({atoms:r.atoms,links:r.links,angle:m.angle},false);painter.state.finish=view.finish;
      }
      painter.state.atoms=r.points[index()].atoms;painter.draw(false);
    }
    function draw(){
      if(!r||!alive||!root.isConnected)return;
      const i=index(),p=r.points[i];by('Position').value=step;
      page(by('Plot'),r,i,limit(),'plot');page(by('Field'),r,i,limit(),'field');
      by('Readout').textContent=['#'+(i+1),valueLabel(p),p.error||fmt(p.energy,9)+' Ha',
        p.error?'':'ΔE '+fmt(p.delta,3)+' kJ/mol',p.mo?'MO '+p.mo.number+' · '+fmt(p.mo.energy,5)+' Ha':'',
        p.mo?.overlap!=null?'|S| '+fmt(p.mo.overlap,4):'',p.mo?.uncertain?t('⚠ Check orbital identity','⚠ 軌道の一致を要確認'):'',
        r.relaxed&&p.gradient!=null?'‖g‖∞ '+p.gradient.toExponential(2)+' Ha/Å':''].filter(Boolean).join(' · ');
      by('SampleCSV').disabled=by('Open').disabled=!!p.error;
      landscape?.select(i);
      draw3d();
    }
    function lock(){
      for(const n of panel.querySelectorAll('#pesGeometry :is(select,input),#pesOptions :is(select,input),#pesFormat,#pesFPS'))n.disabled=!!(busy||exporting);
      by('Run').textContent=busy?cancel:runLabel;by('Run').disabled=!!exporting;visible();
    }
    function invalidate(){
      stopPlayback();clearSurface();worker?.terminate();worker=null;r=null;root.hidden=true;
      painter?.dispose();painter=null;
      const two=by('Mode').value==='2',n=+by('NX').value*(two?+by('NY').value:1);
      setStatus(n+t(' points · select two different atoms per axis',' 点・各軸で異なる 2 原子を選択'));visible();
    }
    function launch(replot=false){
      if(exporting)return;
      stopPlayback();globalThis.captureConditions?.();
      try{
        const input=settings(),field=fieldSpec(),restore=TaskDesk.options('pes');
        PES.prepare(input);
        const prior=replot?cache?.scan:null,owner=structuredClone(m),savedStep=replot?step:null;
        TaskDesk.launch({
          title:'PES · '+(input.axes.length===2?'2D':'1D')+' · '+(field.kind==='density'?t('Density','電子密度'):field.kind.toUpperCase()),
          level:input.method.toUpperCase()+' / '+input.basisSet.toUpperCase(),
          input:{pes:{input:prior?null:input,scan:prior,field,retain:true}},
          curve:{value:p=>[p.step,p.energy],title:t('Energy','エネルギー'),x:t('Point','計算点'),y:'Ha'},
          stages:[t('Setup','準備'),t('Energy','エネルギー'),t('Field','電子分布')],
          progress:p=>(p.phase==='energy'?t('Energy','エネルギー'):t('Field','電子分布'))+' · '+p.step+' / '+p.total,
          configure:()=>{actions.pes(preset);restore()},
          present:data=>actions.pes(preset,{m:owner,first,restore,step:savedStep,...data})
        });
      }catch(e){setStatus(e.message)}
    }
    function restoreResult(){
      cache.restore();visible();
      worker=new Worker(workerURL);
      worker.postMessage({restorePES:cache.scan});
          r=cache.result;r.name=m.name;
          step=cache.step??r.order.indexOf(r.best);
          const valid=r.points.filter(p=>!p.error);
          root.hidden=false;by('Setup').open=false;by('Position').max=r.order.length-1;
          by('Info').textContent=[
            t('Click a sample. Green marks the lowest sampled energy.','点を選択できます。緑は計算した点の最低エネルギーです。'),
            r.ny>1?t('Contours are interpolated. Playback reverses alternate rows.','等高線は補間表示です。再生は行ごとに往復します。'):'',
            r.relaxed?t('Each point relaxed under the distance constraints.','各点で走査距離を固定して緩和しました。'):
              r.axes.some(a=>a.ring)?t('For ring paths only the outer atom moves.','環状経路では端点原子のみ移動します。'):'',
            r.kind==='density'?t('Logarithmic colors.','色は対数目盛です。'):t('Blue is negative. Red is positive.','負は青、正は赤です。'),
            r.settings.method.includes('mp2')?t('Fields use the RHF reference.','電子分布は RHF 参照値です。'):'',
            r.kind==='difference'?t('Δρ includes nuclear motion. It does not measure charge-transfer dynamics. Reference #','Δρ は核の移動を含みます。電荷移動の時間発展は示しません。基準点 #')+(r.reference+1):'',
            r.kind==='mo'?t('Phase aligned by orbital overlap. Check low overlap (<0.6) and crossings.','軌道の重なりで位相を揃えます。低い重なり（0.6 未満）や軌道交差にご注意ください。'):''
          ].filter(Boolean).join(' ');
          setStatus(level(r)+' · '+valid.length+'/'+r.points.length+' · min '+fmt(r.min,8)+' Ha');
          by('Export').disabled=!globalThis.FrameExport||valid.length<2;
          by('Stretch').hidden=!globalThis.openVibronic||r.atoms.length!==2||r.ny!==1||valid.length<9||valid.length!==r.points.length;
          landscape=globalThis.PESLandscape?.attach(by('Landscape'),r,i=>{stopPlayback();step=r.order.indexOf(i);draw()},index());
          draw();
          surfaceDispose=globalThis.PESSurface?.attach(worker,r);

    }
    by('Geometry').onchange=invalidate;
    by('Options').onchange=e=>{
      if(e.target===by('Limit')){draw();return}
      if(e.target===by('Kind'))by('Limit').value=({esp:.1,density:.25,difference:.08,mo:.35})[by('Kind').value];
      visible();if(worker&&r&&!busy)launch(true);
    };
    by('Limit').oninput=draw;by('Run').onclick=()=>launch(false);
    by('Inspect').ontoggle=draw3d;
    by('Position').oninput=e=>{if(!r)return;stopPlayback();step=+e.target.value;draw()};
    by('Play').onclick=()=>{
      if(timer){stopPlayback();return}
      const fps=Math.max(1,Math.min(30,+by('FPS').value||3));
      by('Play').textContent=t('Pause','一時停止');
      timer=setInterval(()=>{if(!r)return;step=(step+1)%r.order.length;draw()},1000/fps);
    };
    by('Min').onclick=()=>{stopPlayback();step=r.order.indexOf(r.best);draw()};
    by('Plot').onclick=e=>{
      stopPlayback();const box=by('Plot').getBoundingClientRect();
      const i=Math.round(clamp(((e.clientX-box.left)*800/box.width-chart.x)/chart.w)*(r.nx-1));
      const j=Math.round(clamp(1-((e.clientY-box.top)*648/box.height-chart.y)/chart.h)*(r.ny-1));
      step=r.order.indexOf(i+j*r.nx);draw();
    };
    by('Full').onclick=()=>{
      const wide=by('Charts').style.gridTemplateColumns==='1fr';
      by('Charts').style.gridTemplateColumns=wide?'repeat(auto-fit,minmax(min(100%,260px),1fr))':'1fr';
      by('Full').textContent=wide?t('Larger view','拡大'):t('Compact','縮小');
    };
    by('CSV').onclick=()=>download('pes.csv',PES.csv(r),'text/csv');
    by('Stretch').onclick=()=>{
      const [a,b]=r.atoms.map(v=>Vibronic.masses[v.el]);
      const setup={mass:Vibronic.reducedMass(a,b),name:r.name+' · '+level(r),points:r.points.map(p=>({r:p.distances[0],energy:p.energy}))};
      dispose();openVibronic(setup);
    };
    by('SampleCSV').onclick=()=>download('slice-'+(index()+1)+'.csv',sliceCSV(r,r.points[index()]),'text/csv');
    by('GraphSVG').onclick=()=>download('pes.svg',AetherPlot.pes(r),'image/svg+xml');
    by('GraphPNG').onclick=()=>AetherPlot.downloadPNG(AetherPlot.pes(r),'pes.png').catch(e=>setStatus(e.message));
    by('PNG').onclick=()=>{
      stopPlayback();const i=index();
      page(document.createElement('canvas'),r,i,limit()).toBlob(blob=>{if(blob)download('pes-'+(i+1)+'.png',blob)});
    };
    by('Open').onclick=()=>{
      const p=r.points[index()],s=r.settings;
      dispose();close();
      openMolecule({name:r.name+' · '+valueLabel(p),atoms:p.atoms,...s,links:r.links},{method:s.method,run:true});
    };
    by('Export').onclick=async()=>{
      if(exporting){exporting.abort();return}
      stopPlayback();
      const fps=+by('FPS').value,format=by('Format').value;
      if(!Number.isInteger(fps)||fps<1||fps>30){by('ExportStatus').textContent='1–30 fps';return}
      const button=by('Export'),title=button.textContent;
      const frames=r.order.filter(i=>!r.points[i].error).map(i=>{
        const p=r.points[i];
        return {index:i,step:i+1,title:FrameExport.defaultTitle(r.name)+' · '+valueLabel(p),subtitle:level(r),caption:fieldTitle(r,p,english)+' · '+fmt(p.energy,10)+' Ha',
          energy:p.energy,energyUnit:'Ha'};
      });
      exporting=new AbortController();lock();button.textContent=cancel;
      const signal=exporting.signal,canvas=document.createElement('canvas'),scale=limit();
      try{
        const blob=await FrameExport.make({format,frames,fps,signal,render:async f=>page(canvas,r,f.index,scale),
          progress:(i,n)=>{if(root.isConnected)by('ExportStatus').textContent=i+' / '+n}});
        if(!signal.aborted)download('pes-frames.'+(format==='png'?'zip':format),blob);
      }catch(e){if(root.isConnected)by('ExportStatus').textContent=signal.aborted?t('Cancelled','中止しました'):e.message}
      finally{exporting=null;if(root.isConnected){button.textContent=title;lock()}}
    };
    invalidate();
    by('Example').onclick=()=>{dispose();actions.pes(example?undefined:'exchange')};
    if(example){
      by('Mode').value='2';
      for(const k of ['X','Y']){
        by('A'+k).value='1';by('B'+k).value=k==='X'?'0':'2';
        by('Lo'+k).value='0.73';by('Hi'+k).value='1.63';by('N'+k).value='11';
      }
      invalidate();
    }else globalThis.restoreConditions?.('pes');
    if(cache)restoreResult();
  };
})();
