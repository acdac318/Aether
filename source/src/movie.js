// Bond scans retain each calculated geometry and its matching orbital surface.
// Other scenes keep a fixed geometry and vary only the camera or opacity.
;(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const ratios={portrait:[1080,1350],square:[1080,1080],wide:[1920,1080],tall:[1080,1800]};
  const mul=(a,b)=>a.map((_,i)=>a[i-i%3]*b[i%3]+a[i-i%3+1]*b[i%3+3]+a[i-i%3+2]*b[i%3+6]);
  const smooth=v=>{v=Math.max(0,Math.min(1,v));return v*v*(3-2*v)};
  const tau=Math.PI*2;
  const labels={structure:'Molecular structure',density:'Electron density',esp:'Electrostatic potential',spin:'Spin density',cube:'Cube isosurface'};
  function prepareField(data,signal){
    return new Promise((resolve,reject)=>{
      const w=new Worker(workerURL);
      const finish=(err,mesh)=>{signal.removeEventListener('abort',cancel);w.terminate();err?reject(err):resolve(mesh)};
      const cancel=()=>finish(Error('Stopped'));
      signal.addEventListener('abort',cancel,{once:true});
      if(signal.aborted)return cancel();
      w.onmessage=({data:r})=>finish(r.error?Error(r.error):null,r.mesh);
      w.onerror=()=>finish(Error('Cannot calculate this surface.'));
      w.postMessage({grid:data});
    });
  }
  function extent(snapshot,shots){
    const c=snapshot.center;let radius=0;
    for(const atoms of [snapshot.atoms,...shots.filter(s=>s.atoms).map(s=>s.atoms)])for(const a of atoms){
      const size=(a.el==='H'?.247:a.el==='C'?.39:a.el==='O'?.366:.5)*(snapshot.style==='space'?1.85:1);
      radius=Math.max(radius,Math.hypot(a.x-c[0],a.y-c[1],a.z-c[2])+size);
    }
    for(const {mesh} of shots)if(mesh){
      const p=mesh.points;
      for(let j=0;j<p.length;j+=7)radius=Math.max(radius,Math.hypot(p[j],p[j+1],p[j+2])+mesh.step);
    }
    return radius;
  }
  function director(canvas,sceneData,shots,params){
    const scan=params.scan;
    const [W,H]=[canvas.width,canvas.height],ctx=canvas.getContext('2d',{alpha:false});
    const subject=document.createElement('canvas'),painter=Renderer.create(subject);
    const s=Object.assign(painter.state,sceneData);
    Object.assign(s,{selected:[],labels:false,frame:null,dx:0,dy:0,spin:false,vector:null,appear:1});
    if(scan)Object.assign(s,{layerEnabled:false,style:'ball',finish:'satin'});
    const radius=extent(s,shots),m0=sceneData.m,unit=Math.min(W,H)/1080;
    const dark=params.theme==='black',white=params.theme==='white',film=params.theme==='film',stage=params.theme==='stage';
    const bg=stage?params.background:white?'#ffffff':dark?'#000000':film?'#080b17':'#8180cc';
    const light=bg.slice(1).match(/../g).reduce((n,x,i)=>n+parseInt(x,16)*[.21,.72,.07][i],0)>156;
    const ink=light?'#101622':'#ffffff',sub=light?'#46566f':'#e0e6f4';
    const size=Math.round(Math.min(W*.97,H*(params.captions?(scan ? .70 : .80):.974))),isPreview=W<800;
    const x0=Math.round((W-size)*.5),y0=Math.round((H-size)*.5);
    const spread=ctx.createRadialGradient(W*.45,H*.4,0,W*.5,H*.46,Math.max(W,H)*.65);
    spread.addColorStop(0,'#1c2744');spread.addColorStop(.64,'#090d1d');spread.addColorStop(1,'#04050b');
    const text=(str,x,y,px,weight=500,color=ink,align='left',max=W*.85)=>{
      ctx.font=weight+' '+px*unit+'px "Segoe UI Variable Display","Segoe UI","Helvetica Neue",sans-serif';
      ctx.textAlign=align;ctx.fillStyle=color;ctx.fillText(str,x,y,max);
    };
    function frame(phase){
      const turn=tau*phase,shotTime=phase*shots.length+(shots.length>1?.23:0),segment=shotTime%1;
      const position=.5-.5*Math.cos(turn*2+.8);
      const shot=shots[scan?Math.round(position*(shots.length-1)):Math.floor(shotTime)%shots.length];
      if(scan)s.atoms=shot.atoms;
      const reveal=shots.length===1?1:smooth((.5-Math.abs(segment-.5))/.17);
      const sweep=params.move==='sweep',orbit=params.move==='orbit';
      const yaw=sweep?(scan ? .37 : .93)*Math.sin(turn):orbit?turn:0,tilt=sweep?.21*Math.sin(2*turn):orbit?.14*Math.sin(turn):0;
      const push=params.move==='still'?1:1-(params.move==='zoom'?.08:.024)*(1-Math.cos(turn));
      s.m=mul(Renderer.rotate(tilt,yaw,0),m0);
      s.mode=shot.mesh?'orbital':shot.mode;
      s.mesh=shot.mesh;
      s.surface={...sceneData.surface,density:shot.kind==='density'};
      if(scan){
        s.surface={skin:'glass',opacity:.78,positive:light?'#36bbaa':'#66dac9',negative:light?'#ce3085':'#e8449c'};
      }else if(shots.length>1){
        s.surface.skin='glass';s.surface.opacity=reveal*(shot.kind==='esp'?1:.86);
      }
      if(params.theme==='mesh'&&shot.mesh){s.surface.skin='mesh';s.surface.palette='blue'}
      if(film&&shot.kind==='orbital')s.surface.palette='film';
      if(params.theme==='classic')s.surface.palette='classic';
      if(params.theme==='black'&&s.surface.skin==='mesh')s.surface.palette='blue';
      const factor=isPreview?1:params.hq?2:1;
      painter.draw(false,{width:size,height:size,dpr:1,factor,scale:size*.486*push/radius,labels:false});
      ctx.fillStyle=film?spread:bg;ctx.fillRect(0,0,W,H);
      ctx.drawImage(subject,x0,y0);
      if(!params.captions)return canvas;
      const pad=Math.min(W*.068,76*unit),base=H*.93;
      ctx.textBaseline='middle';
      if(scan){
        const top=H*.07,base=H*.875;
        text(params.title||params.formula,pad,top,52,650,ink,'left',W*.52);
        text(shot.level,W-pad,top,30,500,sub,'right',W*.32);
        const spin=shot.spin==='alpha'?' α':shot.spin==='beta'?' β':'';
        text((params.title===params.formula?'':params.formula+'   /   ')+'MO '+(shot.mo+1)+spin+'   /   Interpolated scan',pad,top+49*unit,29,500,sub);
        text(params.bondLabel+' distance',pad,base,36,550,ink,'left',W*.56);
        text(shot.distance.toFixed(3)+' Å',W-pad,base,48,620,ink,'right',W*.26);
        const span=W-2*pad,y=base+54*unit,min=shots[0].distance,max=shots.at(-1).distance;
        const at=d=>pad+span*(d-min)/(max-min);
        ctx.fillStyle=light?'#10101438':'#ffffff48';
        ctx.fillRect(pad,y-unit,span,2*unit);
        for(const row of shots)if(!row.interpolated){
          const len=unit*(row===shots[0]||row===shots.at(-1)?10:7);
          ctx.fillRect(at(row.distance)-unit,y-len,2*unit,2*len);
        }
        const x=at(shot.distance);
        ctx.fillStyle=ink;ctx.fillRect(pad,y-unit,x-pad,2*unit);
        ctx.beginPath();ctx.arc(x,y,10*unit,0,tau);ctx.fill();
        return canvas;
      }
      text(params.title,pad,H*.08,54,650,ink,'left',W*.63);
      text(params.formula,W-pad,H*.08,34,550,sub,'right',W*.23);
      if(shots.length>1){
        const spacing=12*unit,part=(W-2*pad-spacing*(shots.length-1))/shots.length;
        for(let i=0;i<shots.length;i++){
          ctx.fillStyle=shots[i]===shot?ink:light?'#16253a30':'#ffffff45';
          ctx.fillRect(pad+i*(part+spacing),H*.139,part,3*unit);
        }
      }
      const bar=shot.kind==='esp',positive=s.surface.palette==='film'?'#21e3dc':s.surface.palette==='classic'?'#17c643':'#2e5dfa';
      const negative=s.surface.palette==='film'?'#ff477c':'#f62e32';
      const title=shot.kind==='orbital'?shot.label:labels[shot.kind]||shot.label;
      const value=shot.kind==='orbital'?num(shot.energy*Ha,2)+' eV':shot.kind==='esp'?'ρ = '+shot.iso+' a.u.':shot.iso?'Iso '+shot.iso+' a.u.':'';
      ctx.globalAlpha=shots.length>1?.5+.5*reveal:1;
      text(title,pad,base-54*unit,41,620,ink,'left',W*.67);
      text(value,W-pad,base-54*unit,28,500,sub,'right',W*.24);
      text(params.level,pad,base,27,450,sub,'left',W*.55);
      if(bar){
        const width=Math.min(.29*W,312*unit),left=W-pad-width;
        const gradient=ctx.createLinearGradient(left,0,W-pad,0);
        const stops=s.surface.palette==='diverging'?['#d62327','#eceffa','#1248da']:['#dc1a17','#ff8b11','#f4e822','#25cf5a','#0abde4','#1542eb','#1d1397'];
        stops.forEach((v,i)=>gradient.addColorStop(i/(stops.length-1),v));
        ctx.fillStyle=gradient;ctx.fillRect(left,base-unit*5,width,10*unit);
        text('−'+s.surface.range,left,base+30*unit,22,500,sub);text('+'+s.surface.range,W-pad,base+30*unit,22,500,sub,'right');
      }else if(shot.kind==='orbital'||shot.kind==='spin'){
        for(let i=0;i<2;i++){
          const x=W-pad-(i?23:109)*unit;
          ctx.beginPath();ctx.arc(x-15*unit,base,11*unit,0,tau);ctx.fillStyle=i?negative:positive;ctx.fill();
          text(i?'−':'+',x+6*unit,base,29,500);
        }
      }
      ctx.globalAlpha=1;
      return canvas;
    }
    return {frame,dispose:()=>painter.dispose()};
  }
  actions.motion=()=>{
    if(view.mode==='orbital'&&!view.mesh)throw Error(t('Wait for the surface to finish rendering.','等値面の描画を待ってください。'));
    const snapshot=structuredClone(view),r=state.result,m=structuredClone(state.m),selectedMO=state.mo,methodId=state.method,canStory=!!(r?.basis&&r?.orbitals?.length);
    const labelMO=i=>{
      const {h,l}=frontier(r),o=r.orbitals[i];
      return (i===h?'HOMO':i===l?'LUMO':'MO '+(i+1))+(o.spin==='alpha'?' α':o.spin?' β':'');
    };
    const method=r?.format?r.method:level();
    const filmLevel=/[ぁ-ヿ一-鿿]/u.test(method)?(r?.format||custom()?.id||''):method;
    const activeField=studio.field||(snapshot.mode==='orbital'?'orbital':'structure');
    const current={kind:activeField,mode:snapshot.mode,mesh:snapshot.mesh,iso:$('#fieldIso')?.valueAsNumber||null,
      ...(activeField==='orbital'?{label:labelMO(state.mo),energy:r.orbitals[state.mo].energy,iso:state.iso}:{})};
    const formats={...(FrameExport.supported('mp4')?{mp4:'MP4 · H.264'}:{}),...(FrameExport.supported('webm')?{webm:'WebM'}:{}),png:'PNG · ZIP'};
    const id=k=>document.getElementById('film'+k);
    const atomLabel=i=>m.atoms[i].el+(i+1),pairLabel=([a,b])=>atomLabel(a)+'–'+atomLabel(b);
    const pairs=new Map();
    function addBond([i,j]){
      if(!m.atoms[i]||!m.atoms[j]||i===j)return;
      const key=[Math.min(i,j),Math.max(i,j)].join('-');
      if(!pairs.has(key))pairs.set(key,[i,j]);
    }
    const links=snapshot.bonds||Molecule.bonds(m.atoms);
    if(snapshot.selected?.length===2)addBond(snapshot.selected);
    for(const [a,b] of links)if(m.atoms[a]?.el!=='H'&&m.atoms[b]?.el!=='H')addBond([a,b]);
    for(const pair of links)addBond(pair);
    if(m.atoms.length>=2&&!pairs.size)addBond([0,1]);
    const bondItems=Object.fromEntries(Array.from(pairs,([key,pair])=>[key,pairLabel(pair)]));
    if(m.atoms.length>2)bondItems.custom=t('Choose two atoms…','原子を2つ指定…');
    const choices={...(pairs.size?{scan:t('Bond scan · Molecular orbital','結合距離と分子軌道')}:{ }),current:t('Current view','現在の表示'),...(canStory?{story:'HOMO → LUMO → ESP',esp:t('Electrostatic potential','静電ポテンシャル'),density:t('Electron density','電子密度')}:{})};
    if(canStory&&frontier(r).l<0)delete choices.story;
    show(t('Movie studio','動画スタジオ'),'','<div id="filmStudio"><div id="filmMonitor"><canvas id="filmPreview"></canvas>'+
      '<div class="filmPlayer"><button id="filmPlay" type="button">'+t('Play','再生')+'</button><input id="filmSeek" type="range" min="0" max="999" value="0" aria-label="Timeline"><output id="filmTime">0.00</output></div></div>'+
      '<div id="filmControls">'+select(t('Scene','シーン'),'filmScene',choices)+
      '<div id="filmScanOptions">'+select(t('Atom pair','原子の組'),'filmBond',bondItems)+
      '<div id="filmCustom" hidden></div></div><div class="small" id="filmExample" aria-live="polite"></div>'+
      select(t('Frame','画面比率'),'filmRatio',{portrait:'4:5  ·  1080 × 1350',square:'1:1  ·  1080 × 1080',wide:'16:9  ·  1920 × 1080',tall:'3:5  ·  1080 × 1800'})+
      '<div class="split">'+select(t('Color','色'),'filmTheme',{film:t('Midnight','夜光'),classic:t('Classic','青紫'),black:t('Black','黒'),white:t('White','白'),stage:t('As shown','表示色')})+
      select(t('Camera','カメラ'),'filmMove',{orbit:'360°',sweep:t('Arc','振り子'),zoom:t('Dolly','ズーム'),still:t('Fixed','固定')})+'</div>'+
      field(t('Title','タイトル'),'filmTitle',FrameExport.defaultTitle(m.name,m.atoms),'text','maxlength="64"')+
      '<div class="split">'+select(t('Duration','長さ'),'filmSec',{4:'4 s',6:'6 s',9:'9 s',12:'12 s',15:'15 s'})+
      select('fps','filmFPS',{24:'24',30:'30',40:'40'})+'</div>'+
      '<div class="split">'+select(t('Format','形式'),'filmFormat',formats)+select(t('Sampling','画質'),'filmQuality',{normal:'HD',high:'HD · 2× AA'})+'</div>'+
      '<label class="filmCheck"><input id="filmLabels" type="checkbox" checked>'+t('Title & scientific labels','タイトルと計算条件')+'</label>'+
      '<div id="filmStatus" role="status" class="small"></div><progress id="filmProgress" max="1" value="0" hidden></progress>'+
      '<button class="btn primary" id="filmSave" type="button">'+t('Export movie','動画を書き出す')+'</button></div></div>',true);
    const root=id('Studio'),preview=id('Preview'),play=id('Play'),saveButton=id('Save'),range=id('Seek'),status=id('Status');
    const sharing=window.AetherMovieShare?.(id('Save'));
    const controlsScene=id('Scene'),pairSelect=id('Bond');
    const project={Theme:current.mesh?'stage':'film',Move:'orbit'};
    const scanLook={Theme:document.documentElement.dataset.theme==='dark'?'black':'white',Move:'sweep'};
    let look=null,scanCache=null,scanError='';
    const bond=()=>pairSelect.value==='custom'?[+id('AtomA').value,+id('AtomB').value]:pairs.get(pairSelect.value);
    const message=(en,ja)=>{id('Example').textContent=t(en,ja)};
    function switchScene(){
      const scanning=controlsScene.value==='scan',next=scanning?scanLook:project;
      if(next!==look){
        for(const key of ['Theme','Move']){
          if(look)look[key]=id(key).value;
          id(key).value=next[key];
        }
        look=next;
      }
      id('ScanOptions').hidden=!scanning;
      const custom=id('Custom');
      custom.hidden=!scanning||pairSelect.value!=='custom';
      if(!custom.hidden&&!id('AtomA')){
        const atoms=Object.fromEntries(m.atoms.map((a,i)=>[i,atomLabel(i)]));
        custom.innerHTML='<div class="split">'+select(t('Atom A','原子 A'),'filmAtomA',atoms)+select(t('Atom B','原子 B'),'filmAtomB',atoms)+'</div>';
        const a=id('AtomA'),b=id('AtomB');
        b.value='1';
        for(const [input,other] of [[a,b],[b,a]])input.oninput=()=>{
          if(input.value===other.value)other.value=input.value==='0'?'1':'0';
          refresh();
        };
      }
      if(!pairs.size)message('A distance scan needs two atoms. Showing your current view.','距離の変化を見るには原子が2つ必要です。現在の表示を使います。');
      else if(scanning){
        scanError='';
        message('9 calculated distances. Orbitals between them are interpolated.','距離を変えて9回計算し、その間の軌道は補間します。');
      }
      else if(controlsScene.value==='current'&&scanError)id('Example').textContent=scanError+' '+t('Showing your current view instead.','現在の表示に切り替えました。');
      else id('Example').textContent='';
    }
    id('Sec').value='9';controlsScene.value=pairs.size?'scan':'current';switchScene();
    let previewScene=null,playing=false,raf=0,step=0,ctl=null,busy=false,closed=false;
    const cached=new Map();
    const settings=()=>({scan:look===scanLook,bondLabel:look===scanLook?pairLabel(bond()):'',
      ratio:id('Ratio').value,theme:id('Theme').value,move:id('Move').value,title:id('Title').value,
      captions:id('Labels').checked,level:filmLevel||'',formula:Molecule.formula(m.atoms),
      hq:id('Quality').value==='high',background:currentColor(),fps:+id('FPS').value,seconds:+id('Sec').value,format:id('Format').value});
    const active=()=>!closed&&root.isConnected&&panel.open;
    function stop(){
      playing=false;cancelAnimationFrame(raf);play.textContent=t('Play','再生');
    }
    function dispose(){
      if(closed)return;
      closed=true;sharing?.clear();scanCache=null;stop();ctl?.abort();previewScene?.dispose();observer.disconnect();panel.removeEventListener('close',dispose);
    }
    const observer=new MutationObserver(()=>{if(!root.isConnected)dispose()});observer.observe(panel,{childList:true});
    panel.addEventListener('close',dispose);
    async function shots(signal){
      const kind=id('Scene').value;
      if(kind==='scan'){
        const [i,j]=bond(),key=i+':'+j;
        if(i===j)throw Error(t('Choose two different atoms.','別々の原子を選んでください。'));
        if(scanCache?.key===key)return scanCache.rows;
        const distance=Molecule.distance(m.atoms[i],m.atoms[j]);
        if(!globalThis.AetherMovieScan)throw Error(t('Orbital scan engine unavailable.','軌道スキャン機能を利用できません。'));
        scanCache=null;
        const rows=await AetherMovieScan.run({molecule:{...m,method:methodId,links},bond:[i,j],
          min:distance*.90,max:distance*1.10,count:9,substeps:4,
          mo:activeField==='orbital'?selectedMO:undefined,center:snapshot.center,iso:.05,quality:'normal'},
          {signal,onProgress:({done,total,distance})=>{
            if(!signal.aborted&&active())status.textContent=t('Calculating','計算中')+' · '+done+' / '+total+' · '+distance.toFixed(3)+' Å';
          }});
        if(signal.aborted)throw Error('Stopped');
        if(!rows?.length||!rows.every(row=>row.mesh?.points?.length&&row.atoms?.length===m.atoms.length))
          throw Error(t('No orbital surface for this scan.','この軌道の等値面を作成できませんでした。'));
        scanCache={rows,key};
        return rows;
      }
      if(kind==='current')return [current];
      const {h,l}=frontier(r),layers=[];
      for(const src of kind==='story'?['homo','lumo','esp']:[kind]){
        if(!cached.has(src)){
          const i=src==='homo'?h:src==='lumo'?l:-1;
          const data={kind:i>=0?'orbital':src,center:snapshot.center,atoms:m.atoms,iso:i>=0?.05:.01,
            basis:r.basis,orbitals:r.orbitals,coefficients:r.orbitals[i]?.coefficients,quality:snapshot.surface.quality};
          const mesh=await prepareField(data,signal);
          cached.set(src,{kind:data.kind,mode:'orbital',iso:data.iso,mesh,...(i>=0?{label:labelMO(i),energy:r.orbitals[i].energy}:{})});
        }
        layers.push(cached.get(src));
      }
      return layers;
    }
    function draw(){
      if(!previewScene||!active())return;
      previewScene.frame(step);range.value=Math.round(step*999);
      id('Time').textContent=(step*Number(id('Sec').value)).toFixed(2)+' s';
    }
    function toggle(){
      if(playing)return stop();
      if(!previewScene)return;
      playing=true;play.textContent=t('Pause','停止');
      const start=performance.now()-step*1000*Number(id('Sec').value);
      const loop=now=>{
        if(!active()||!playing)return;
        step=(Math.max(0,now-start)/(1000*Number(id('Sec').value)))%1;draw();raf=requestAnimationFrame(loop);
      };
      raf=requestAnimationFrame(loop);
    }
    async function refresh(event){
      if(busy)return;
      sharing?.clear();switchScene();
      // Editing the title or camera should never restart a running SCF scan.
      if(event&&look===scanLook&&saveButton.disabled&&ctl&&!ctl.signal.aborted&&
        ![id('Scene'),pairSelect,id('AtomA'),id('AtomB')].includes(event.target))return;
      stop();ctl?.abort();const controller=ctl=new AbortController();
      saveButton.disabled=play.disabled=range.disabled=true;status.textContent=t('Preparing preview…','プレビューを作成中…');
      try{
        const layers=await shots(controller.signal);
        if(!active()||ctl!==controller)return;
        const p=settings();
        const [w,h]=ratios[p.ratio],k=540/Math.max(w,h);
        preview.width=Math.round(k*w);preview.height=Math.round(k*h);
        previewScene?.dispose();previewScene=director(preview,snapshot,layers,p);
        status.textContent=p.fps*p.seconds+' '+t('frames','フレーム')+'  ·  '+w+' × '+h;
        saveButton.disabled=play.disabled=range.disabled=false;
        saveButton.textContent=p.format==='png'?t('Save PNG sequence','連番 PNG を保存'):t('Export movie','動画を書き出す');
        draw();
      }catch(e){
        if(!active()||ctl!==controller)return;
        if(look===scanLook){
          scanError=e.message;controlsScene.value='current';
          await refresh();
        }else status.textContent=e.message;
      }
    }
    play.onclick=toggle;
    range.oninput=()=>{stop();step=+range.value/1000;draw()};
    const inputs=()=>Array.from(root.querySelectorAll('#filmControls :is(select,input)'));
    for(const node of inputs())node.oninput=refresh;
    saveButton.onclick=async()=>{
      if(busy){ctl.abort();return}
      sharing?.clear();busy=true;stop();ctl?.abort();const controller=ctl=new AbortController(),signal=controller.signal;
      const controls=inputs();
      const p=settings(),n=p.seconds*p.fps,format=p.format,prog=id('Progress');
      let movie,completed=false;
      controls.forEach(x=>x.disabled=true);play.disabled=range.disabled=true;prog.hidden=false;prog.value=0;
      saveButton.textContent=t('Cancel','中止');
      try{
        const layers=await shots(signal);
        if(signal.aborted)return;
        const canvas=document.createElement('canvas');[canvas.width,canvas.height]=ratios[p.ratio];
        movie=director(canvas,snapshot,layers,p);
        const frames=Array.from({length:n},(_,i)=>({step:i+1,time:i/p.fps,timeUnit:'s',title:p.title,subtitle:p.scan?layers[0].level:p.level}));
        const blob=await FrameExport.make({format,frames,fps:p.fps,signal,render:(_,i)=>movie.frame(i/n),
          progress:(i,total)=>{if(active()){prog.value=i/total;status.textContent=i+' / '+total}}});
        if(signal.aborted||!active())return;
        download((p.title||'Aether')+'-'+p.ratio+'.'+(format==='png'?'zip':format),blob);
        sharing?.ready(blob,format);
        status.textContent=(blob.size/1e6).toFixed(2)+' MB · '+n+' '+t('frames','フレーム');
        completed=true;
      }catch(e){if(active())status.textContent=signal.aborted?t('Stopped','停止しました'):e.message}
      finally{
        movie?.dispose();busy=false;
        if(active()){
          controls.forEach(x=>x.disabled=false);play.disabled=range.disabled=false;
          prog.hidden=true;saveButton.textContent=format==='png'?t('Save PNG sequence','連番 PNG を保存'):t('Export movie','動画を書き出す');
          if(completed){step=0;draw()}
        }
      }
    };
    refresh().then(()=>{if(active()&&previewScene&&!matchMedia('(prefers-reduced-motion: reduce)').matches)toggle()});
  };
})();
