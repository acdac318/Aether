// Numeric figure editing and cancellable tiled path tracing. Worker source is
// constant application code. Figure JSON is only ever treated as plain data.
;(() => {
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const {min,max}=Math;
  const by=k=>document.getElementById('fg'+k);
  const btnF=(k,text,style='')=>'<button id="fg'+k+'" type="button" class="btn '+style+'">'+esc(text)+'</button>';
  const numF=(k,text)=>field(text,'fg'+k,'','number','step="any"');
  const colorF=(k,text)=>field(text,'fg'+k,'#ffffff','color');
  const checkF=(k,text)=>'<label class="row"><input id="fg'+k+'" type="checkbox">'+esc(text)+'</label>';
  const pair=(...html)=>'<div class="fgFields">'+html.join('')+'</div>';
  const row=(...html)=>'<div class="row">'+html.join('')+'</div>';
  const group=(label,body,open=false)=>'<details '+(open?'open':'')+'><summary>'+esc(label)+'</summary>'+body+'</details>';
  const round=x=>Math.round(x*1e4)/1e4;
  const angle=m=>{
    const b=Math.asin(Math.max(-1,Math.min(1,-m[6]))),singular=Math.abs(Math.cos(b))<1e-7;
    return [singular?0:Math.atan2(m[7],m[8]),b,singular?Math.atan2(-m[1],m[4]):Math.atan2(m[3],m[0])].map(r=>round(180*r/Math.PI));
  };
  function open(initial){
    const list=[state.m,...store.history.map(x=>x.m),...Molecule.library].filter(m=>m?.atoms?.length);
    const options=Object.fromEntries(list.map((m,i)=>[i,(i===0?t('Workspace','作業中'):'')+' '+(m.name||Molecule.formula(m.atoms))]));
    const palette=[...new Set(['H','C','N','O',...list.flatMap(m=>m.atoms.map(a=>a.el))])].filter(e=>Molecule.elements.indexOf(e)>0);
    const frame=t('Path preview','試し描き'),cancel=t('Cancel','中止'),render=t('Render PNG','PNG を描画');
    show(t('Publication figure studio','論文用図版スタジオ'),'',[
      '<style>#panel:has(#fgRoot){width:min(1140px,calc(100vw - 24px))}#fgRoot .row{gap:6px;flex-wrap:wrap}#fgLayout{display:grid;grid-template-columns:minmax(0,1.7fr) minmax(285px,1fr);align-items:start;gap:20px}#fgMain{position:sticky;top:64px;min-width:0}#fgControls{min-width:0}#fgRoot details{padding:10px 0;border-bottom:1px solid #8fa0b943}#fgRoot summary{font-weight:650}#fgOutput{display:grid;place-items:center;overflow:hidden;touch-action:none;cursor:grab;border-radius:10px;border:1px solid #8297b033;min-height:178px;background:repeating-conic-gradient(#e9edf2 0 25%,white 0 50%) 0/24px 24px}#fgOutput>canvas,#fgOutput svg{width:100%;height:auto;max-height:54vh;object-fit:contain;display:block;pointer-events:none}#fgControls input[type="color"]{width:100%;height:32px;min-width:38px;padding:0;border:0;border-radius:6px}#fgControls label{min-width:0}#fgControls select{max-width:100%;width:100%}.fgFields{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(95px,100%),1fr));gap:6px;align-items:center;margin:6px 0}#fgSpec{width:100%;height:230px;font-family:monospace;font-size:12px;resize:vertical}#fgStatus{overflow-wrap:anywhere;min-height:28px;margin:8px 0}#fgRoot progress{width:100%;height:5px;border:0;accent-color:#1770c9;margin:8px 0}@media(max-width:750px){#fgLayout{grid-template-columns:1fr}#fgMain{position:static}#fgOutput>canvas,#fgOutput svg{max-height:36vh}}</style>',
      '<div id="fgRoot"><div id="fgLayout"><div id="fgMain">',
      '<div id="fgOutput" role="img" aria-label="Molecular figure"></div><progress id="fgProgress" max="1" value="0" hidden></progress>',
      '<div class="small" id="fgStatus" role="status"></div>',
      row(btnF('Preview',frame),btnF('Vector',t('Vector preview','ベクター確認')),btnF('Render',render,'primary')),
      row(btnF('SVG','SVG'),btnF('PDF','PDF'),btnF('JSON',t('Save JSON','JSON 保存')),btnF('Import',t('Load JSON…','JSON 読込…')),'<input id="fgFile" type="file" accept=".json" hidden>'),
      '<div class="small" style="margin-top:8px">'+t('Drag to rotate all panels. PNG uses sampled lighting. SVG and PDF use editable, flat vector shapes. Titles and labels apply to vector output.','ドラッグで全パネルを回転。PNG は光線追跡、SVG と PDF は編集可能な平面図形です。表題とラベルはベクター出力に適用します。')+'</div>',
      group(t('Numeric scene · JSON','数値設定 · JSON'),'<textarea id="fgSpec" aria-label="Figure JSON" spellcheck="false"></textarea>'+row(btnF('Apply',t('Apply JSON','JSON を適用'),'primary'),btnF('Restore',t('Restore settings','設定を戻す')))),
      '</div><div id="fgControls">',
      group(t('Camera & framing','カメラと構図'),
        pair(select(t('Projection','投影'),'fgProjection',{orthographic:t('Orthographic','正投影'),perspective:t('Perspective','透視投影')}),btnF('View',t('Use workspace angle','作業中の向き')))+
        pair(numF('RX','X · °'),numF('RY','Y · °'),numF('RZ','Z · °'))+
        pair(numF('Zoom',t('Zoom','倍率')),numF('PanX',t('Shift X','横移動')),numF('PanY',t('Shift Y','縦移動')))+
        pair(numF('Fov','FOV · °'),numF('Scale',t('Atom scale','原子倍率')),numF('Bond',t('Bond · Å','結合 · Å'))),true),
      group(t('Sampling & size','画質とサイズ'),
        select(t('Preset','解像度'),'fgPreset',{custom:t('Custom','任意'),'1600':'1600 × 1000','1920':'HD · 1920 × 1080','3840':'4K · 3840 × 2160','7680':'8K · 7680 × 4320'})+
        pair(numF('W','W · px'),numF('H','H · px'),numF('Samples',t('Samples/px','試行/画素')))+
        pair(numF('Bounces',t('Bounces','反射回数')),numF('Tile',t('Tile · px','タイル · px')),numF('Seed',t('Seed','シード'))),true),
      group(t('Material & studio light','材質とスタジオ光源'),
        pair(numF('Rough',t('Roughness','粗さ')),numF('Metal',t('Metallic','金属性')),numF('Exposure',t('Exposure','露出')))+
        pair(numF('LX','X'),numF('LY','Y'),numF('LZ','Z'))+pair(numF('Power',t('Power','光量')),numF('Radius',t('Light radius','光源半径')),numF('Ambient',t('Sky fill','環境光')))+
        pair(colorF('Key',t('Key','主光源')),colorF('Bg',t('Background','背景')),btnF('Soft',t('Soft studio','標準光源')))+
        row(checkF('Transparent',t('Transparent','透過')),checkF('AO',t('Ambient occlusion','環境遮蔽')))),
      group(t('Element palette','元素色'),pair(...palette.map(e=>colorF('Atom'+e,e)))), 
      group(t('Publication · vectors','出版設定・ベクター'),
        select(t('Print size','印刷サイズ'),'fgJournal',{custom:t('Custom','任意'),nature:'Nature · 89 mm','nature-wide':'Nature · 183 mm',macromolecules:'Macromolecules · 3.25 in','macromolecules-wide':'Macromolecules · 7 in'})+
        pair(numF('MM',t('Width · mm','幅 · mm')),numF('FontSize',t('Font · pt','文字 · pt')))+
        pair(select(t('Font','書体'),'fgFont',{Helvetica:'Helvetica',Courier:'Courier','Times-Roman':'Times-Roman'}),
          select(t('Labels','ラベル'),'fgLabels',{none:t('None','なし'),element:t('Element','元素'),index:t('Number','番号')}))+
        field(t('Title · ASCII for PDF','表題 · PDF は半角英数'),'fgTitle')),
      group(t('Synchronized panels','同期パネル'),select(t('Panels','パネル数'),'fgPanels',{'1':'1','2':'2','3':'3','4':'4'})+
        [1,2,3,4].map(i=>'<div id="fgBox'+i+'">'+select('#'+i,'fgMol'+i,options)+'</div>').join('')+
        '<div class="small">'+t('One camera and scale for all structures. Atom alignment is unchanged.','全構造でカメラと縮尺を共有します。原子の向きは自動で揃えません。')+'</div>'),
      '</div></div></div>'
    ].join(''),true);
    const root=by('Root'),observer=new MutationObserver(()=>{if(!root.isConnected)dispose()});
    let settings=Figure.validate({}),alive=true,workers=[],url='',generation=0,schedule=0,full=false,drag=null,raf=0,loading=false;
    const live=()=>alive&&root.isConnected;
    const val=k=>by(k).value,set=(k,v)=>{by(k).value=v};
    const status=v=>{if(live())by('Status').textContent=v};
    const number=k=>val(k).trim()?Number(val(k)):NaN;
    const triplet=k=>['X','Y','Z'].map(q=>number(k+q));
    const pick=()=>Array.from({length:+val('Panels')},(_,i)=>list[+val('Mol'+(i+1))]);
    const molecules=()=>pick().map(({atoms,links})=>({atoms,...(links?{links}:{})}));
    const choice=(k,on)=>by(k).checked=on;
    function lightFields(l){
      if(l==='soft_studio')l=Figure.studio;
      set('LX',l.direction[0]);set('LY',l.direction[1]);set('LZ',l.direction[2]);
      set('Key',l.color);set('Power',l.power);set('Radius',l.radius);set('Ambient',l.ambient);
    }
    function displayPanels(){
      const n=number('Panels');
      for(let i=1;i<=4;i++)by('Box'+i).hidden=i>n;
      const seen=new Set(pick().flatMap(m=>m?.atoms?.map(a=>a.el)||[]));
      for(const e of palette)by('Atom'+e).closest('label').hidden=!seen.has(e);
    }
    function fill(s){
      settings=Figure.validate(s);const c=settings.camera,p=settings.publication;
      const fields={Projection:settings.projection,RX:c.rotation[0],RY:c.rotation[1],RZ:c.rotation[2],Zoom:c.zoom,PanX:c.pan[0],PanY:c.pan[1],
        Fov:c.fov,Scale:settings.atom_scale,Bond:settings.bond_radius,W:settings.resolution[0],H:settings.resolution[1],Samples:settings.samples,
        Bounces:settings.bounces,Tile:settings.tile,Seed:settings.seed,Rough:settings.material.roughness,Metal:settings.material.metallic,
        Exposure:settings.exposure,Bg:settings.background==='transparent'?'#ffffff':settings.background,
        MM:p.width_mm,FontSize:p.font_size,Font:p.font,Labels:p.labels,Title:p.title,Preset:'custom',Journal:'custom'};
      for(const [k,v] of Object.entries(fields))set(k,v);
      choice('AO',settings.ambient_occlusion);choice('Transparent',settings.background==='transparent');
      lightFields(settings.lighting);
      for(const e of palette)set('Atom'+e,settings.atoms[e]||Molecule.color(e));
      displayPanels();set('Spec',JSON.stringify(settings,null,2));
    }
    function read(){
      const colors={...settings.atoms};
      for(const e of palette){
        const v=val('Atom'+e).toUpperCase();
        if(colors[e]||v!==Molecule.color(e)?.toUpperCase())colors[e]=v;
      }
      const lit={direction:triplet('L'),color:val('Key'),power:number('Power'),radius:number('Radius'),ambient:number('Ambient')};
      const std=Figure.studio;
      const soft=lit.direction.every((a,i)=>a===std.direction[i])&&lit.color===std.color&&lit.power===std.power&&lit.radius===std.radius&&lit.ambient===std.ambient;
      const s=Figure.validate({resolution:[number('W'),number('H')],projection:val('Projection'),samples:number('Samples'),seed:number('Seed'),
        tile:number('Tile'),bounces:number('Bounces'),camera:{...settings.camera,rotation:triplet('R'),zoom:number('Zoom'),pan:[number('PanX'),number('PanY')],fov:number('Fov')},
        atom_scale:number('Scale'),bond_radius:number('Bond'),material:{roughness:number('Rough'),metallic:number('Metal')},atoms:colors,
        lighting:soft?'soft_studio':lit,exposure:number('Exposure'),ambient_occlusion:by('AO').checked,
        background:by('Transparent').checked?'transparent':val('Bg'),
        publication:{width_mm:number('MM'),font_size:number('FontSize'),font:val('Font'),title:val('Title'),labels:val('Labels')}});
      settings=s;set('Spec',JSON.stringify(s,null,2));return s;
    }
    function lock(value){
      full=value;
      if(!live())return;
      by('Controls').inert=value;
      for(const k of ['Apply','Restore','Spec','Preview','Vector','SVG','PDF','JSON','Import'])by(k).disabled=value;
      by('Render').textContent=value?cancel:render;
    }
    function terminate(){
      for(const w of workers)w.terminate();workers=[];
      if(url){URL.revokeObjectURL(url);url=''}
    }
    function stop(){
      generation++;terminate();clearTimeout(schedule);cancelAnimationFrame(raf);raf=0;
      if(live())by('Progress').hidden=true;lock(false);
    }
    function dispose(){
      if(!alive)return;
      alive=false;stop();observer.disconnect();panel.removeEventListener('close',dispose);
    }
    panel.addEventListener('close',dispose);observer.observe(panel,{childList:true});
    const dimensions=s=>s.resolution.join(' × ')+' px   ·   '+Math.round(s.resolution[0]*25.4/s.publication.width_mm)+' ppi';
    function vector(){
      stop();
      try{
        const s=read();
        by('Output').innerHTML=Figure.svg(molecules(),s);status(t('Vector','ベクター')+'   ·   '+s.publication.width_mm+' mm   ·   '+s.publication.font_size+' pt');
      }catch(e){status(e.message)}
    }
    function trace(save=false){
      stop();
      const id=generation,active=()=>id===generation&&live();
      const failure=e=>{if(!active())return;stop();status(e.message||t('Rendering failed.','レンダリングできませんでした。'))};
      try{
        const s=read(),m=molecules(),[W,H]=s.resolution,f=min(1,900/W,600/H);
        const spec=save?s:{...s,resolution:[max(m.length*32,Math.round(W*f)),max(32,Math.round(H*f))],samples:min(5,s.samples),bounces:min(2,s.bounces)};
        const scene=Figure.prepare(m,spec),{width,height,tiles}=scene,total=tiles.length;
        const label=save?t('Rendering','描画中'):t('Preview','プレビュー');
        if(save)globalThis.captureConditions?.();
        lock(save);status(label+'   ·   '+width+' × '+height+'   ·   '+scene.s.samples+' spp');
        const canvas=document.createElement('canvas');canvas.width=width;canvas.height=height;
        const ctx=canvas.getContext('2d',{alpha:true,willReadFrequently:save});
        if(s.background!=='transparent'){ctx.fillStyle=s.background;ctx.fillRect(0,0,width,height)}
        by('Output').replaceChildren(canvas);
        const bar=by('Progress');bar.hidden=false;bar.value=0;bar.max=total;
        let next=0,done=0;
        const count=min(total,max(1,(navigator.hardwareConcurrency||4)-1),save?6:3);
        url=URL.createObjectURL(new Blob([Figure.workerSource()],{type:'text/javascript'}));
        const renderStart=performance.now();
        for(let i=0;i<count;i++){
          const w=new Worker(url);workers.push(w);
          w.onerror=failure;w.onmessage=async({data})=>{
            if(!active())return;
            try{
              const {index,rgba}=data,tile=tiles[index];
              ctx.putImageData(new ImageData(rgba,tile.w,tile.h),tile.x,tile.y);
              done++;bar.value=done;
              if(next<total)w.postMessage({index:next++});
              if(done!==total){
                if(done%8===0)status(label+'   ·   '+done+' / '+total+'   ·   '+round(done*100/total)+'%');
                return;
              }
              terminate();
              if(save){
                status(t('Encoding PNG…','PNG 圧縮中…'));
                const raw=ctx.getImageData(0,0,width,height);
                const png=await Figure.encode(raw,s.publication.width_mm);
                if(!active())return;
                download('aether-figure.png',new Blob([png],{type:'image/png'}));
              }
              bar.hidden=true;lock(false);
              status((save?'PNG':t('Preview','プレビュー'))+'   ·   '+width+' × '+height+'   ·   '+scene.s.samples+' spp   ·   '+((performance.now()-renderStart)/1000).toFixed(2)+' s'+
                (save?'':t('   /   Output ','   /   出力 ')+dimensions(s)));
            }catch(e){failure(e)}
          };
          w.postMessage({scene});w.postMessage({index:next++});
        }
      }catch(e){failure(e)}
    }
    function redraw(){
      if(loading||!live())return;
      displayPanels();vector();schedule=setTimeout(()=>{if(live()&&!drag)trace()},330);
    }
    function checked(f){try{f()}catch(e){status(e.message)}}
    function apply(text){
      checked(()=>{
        if(text.length>128000)throw Error('JSON ≤ 128 kB');
        const next=Figure.validate(JSON.parse(text));
        fill(next);redraw();globalThis.captureConditions?.();
      });
    }
    by('Controls').oninput=e=>{
      if(loading)return;
      const k=e.target.id.slice(2);
      if(k==='Preset'&&val(k)!=='custom'){
        const w=number(k);set('W',w);set('H',w===1600?1000:w*9/16);
      }else if(k==='W'||k==='H')set('Preset','custom');
      if(k==='Journal'&&val(k)!=='custom'){
        const p=Figure.presets[val(k)];
        set('MM',p.width_mm);set('FontSize',p.font_size);set('Font',p.font);
      }else if(['MM','FontSize','Font'].includes(k))set('Journal','custom');
      redraw();
    };
    by('Preview').onclick=()=>trace();by('Vector').onclick=vector;
    by('Render').onclick=()=>{if(full){stop();status(t('Cancelled','中止しました'));return}trace(true)};
    by('View').onclick=()=>{const [x,y,z]=angle(view.m);set('RX',x);set('RY',y);set('RZ',z);redraw()};
    by('Soft').onclick=()=>{lightFields('soft_studio');redraw()};
    by('SVG').onclick=()=>checked(()=>download('aether-figure.svg',Figure.svg(molecules(),read()),'image/svg+xml'));
    by('PDF').onclick=()=>checked(()=>download('aether-figure.pdf',new Blob([Figure.pdf(molecules(),read())],{type:'application/pdf'})));
    by('JSON').onclick=()=>checked(()=>download('aether-figure.json',JSON.stringify(read(),null,2),'application/json'));
    by('Restore').onclick=()=>fill(settings);
    by('Apply').onclick=()=>apply(val('Spec'));
    by('Import').onclick=()=>by('File').click();
    by('File').onchange=async()=>{
      const file=by('File').files[0];set('File','');if(!file)return;
      if(file.size>128000){status('JSON ≤ 128 kB');return}
      try{const data=await file.text();if(live()&&!full)apply(data)}catch(e){status(e.message)}
    };
    const area=by('Output');
    area.onpointerdown=e=>{
      if(full||e.button!==0)return;
      area.setPointerCapture(e.pointerId);
      drag={x:e.clientX,y:e.clientY,a:number('RX'),b:number('RY')};
    };
    area.onpointermove=e=>{
      if(!drag)return;
      set('RX',round((drag.a+(e.clientY-drag.y)*.42)%360));
      set('RY',round((drag.b+(e.clientX-drag.x)*.42)%360));
      if(!raf)raf=requestAnimationFrame(()=>{raf=0;vector()});
    };
    area.onpointerup=area.onpointercancel=()=>{
      if(!drag)return;
      drag=null;globalThis.captureConditions?.();redraw();
    };
    for(let i=1;i<=4;i++)set('Mol'+i,i===1?0:Math.min(list.length-1,list.length-Molecule.library.length+i-2));
    loading=true;
    fill({camera:{rotation:angle(view.m)}});
    globalThis.restoreConditions?.('figure');
    if(initial)fill(initial);
    loading=false;displayPanels();redraw();
  }
  globalThis.openFigure=open;
  actions.figure=()=>open();
})();
