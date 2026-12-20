// Produce each isosurface from its own SCF solution. The camera, isovalue
// and color scale are common to every frame, independent of the scan step.
;(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  let serial=0;
  function request(worker,params,signal){
    return new Promise((resolve,reject)=>{
      const id=++serial;
      const clean=()=>{
        clearTimeout(timeout);worker.removeEventListener('message',onData);
        signal.removeEventListener('abort',cancel);
      };
      const cancel=()=>{clean();reject(Error(t('Stopped','停止しました')))};
      const timeout=setTimeout(cancel,120000);
      const onData=({data})=>{
        if(!data.pes3D||data.id!==id)return;
        clean();if(data.error)reject(Error(data.error));else resolve(data.mesh);
      };
      if(signal.aborted)return cancel();
      signal.addEventListener('abort',cancel,{once:true});worker.addEventListener('message',onData);
      worker.postMessage({pes3D:{id,...params}});
    });
  }
  function framePainter(worker,r,settings,signal){
    const c=document.createElement('canvas'),painter=Renderer.create(c),s=painter.state;
    const out=document.createElement('canvas'),ctx=out.getContext('2d');
    out.width=1920;out.height=1080;
    const {iso,skin,quality}=settings,kind=r.kind;
    const orientation=[...view.m];
    const center=['x','y','z'].map(k=>{
      let min=Infinity,max=-Infinity;
      for(const p of r.points)for(const a of p.atoms){min=Math.min(min,a[k]);max=Math.max(max,a[k])}
      return (min+max)/2;
    });
    let radius=0;
    for(const p of r.points)for(const a of p.atoms)radius=Math.max(radius,Math.hypot(a.x-center[0],a.y-center[1],a.z-center[2]));
    const scale=445/(radius+2);
    const surface={...view.surface,skin,density:kind==='density',quality};
    const drawText=(text,x,y,size,color='#13283c',weight=500)=>{
      ctx.fillStyle=color;ctx.font=weight+' '+size+'px "Segoe UI",sans-serif';ctx.fillText(text,x,y,522);
    };
    const label=kind==='mo'?'Orbital amplitude':kind==='esp'?'Electrostatic potential':kind==='difference'?'Density change':'Electron density';
    return {
      dispose:()=>painter.dispose(),
      render:async f=>{
        const p=r.points[f.index];
        const mesh=await request(worker,{index:f.index,center,kind,iso,quality,mo:p.mo,reference:r.reference},signal);
        Object.assign(s,{m:orientation,mode:'orbital',surface,mesh,atoms:p.atoms,bonds:Molecule.bonds(p.atoms),center,appear:1,fw:1,fh:1});
        painter.draw(false,{width:1260,height:1040,dpr:1,factor:2,scale,labels:false});
        ctx.fillStyle='#fff';ctx.fillRect(0,0,1920,1080);ctx.drawImage(c,0,20);
        ctx.fillStyle='#f2f5f8';ctx.fillRect(1260,0,660,1080);
        const x=1320;
        drawText(label,x,122,40,'#182c43',650);
        drawText(r.settings.method.toUpperCase()+' / '+r.settings.basisSet.toUpperCase()+'   ·   '+(f.step)+' / '+r.order.length,x,175,27,'#526579');
        drawText((kind==='mo'?'MO '+p.mo.number+'    ± ':kind==='difference'?'Δρ = ± ':'ρ = ')+iso+(kind==='mo'?' a₀⁻³ᐟ²':' e a₀⁻³'),x,254,32);
        if(kind==='esp'){
          const stops=surface.palette==='diverging'?['#d62327','#eceffa','#1248da']:['#dc1a17','#ff8b11','#f4e822','#25cf5a','#0abde4','#1542eb','#1d1397'];
          const grad=ctx.createLinearGradient(x,0,x+510,0);
          stops.forEach((v,i)=>grad.addColorStop(i/(stops.length-1),v));ctx.fillStyle=grad;ctx.fillRect(x,298,510,25);
          drawText('−'+surface.range+' a.u.',x,364,25);drawText('0',x+252,364,25);drawText('+'+surface.range,x+434,364,25);
        }
        if(kind==='mo'||kind==='difference'){
          drawText(kind==='mo'?'●  Positive':'●  Increase',x,320,26,surface.palette==='classic'?'#1ca955':'#1954db');
          drawText(kind==='mo'?'●  Negative':'●  Decrease',x+254,320,26,'#d82530');
          if(kind==='difference')drawText('Reference #'+(r.reference+1)+(mesh?' · includes motion':' · below isovalue'),x,374,25);
          else if(p.mo.overlap!=null||p.mo.uncertain)drawText((p.mo.overlap==null?'':'|S| = '+num(p.mo.overlap,4))+(p.mo.uncertain?' · check orbital identity':''),x,374,25);
        }
        drawText('Distance / Å',x,461,26,'#546679');
        drawText(f.distance,x,524,46,'#162b41',630);
        drawText('Energy / Ha',x,632,26,'#546679');drawText(num(p.energy,10),x,696,44,'#162b41',620);
        drawText('ΔE   '+num(p.delta,3)+' kJ mol⁻¹',x,759,31,'#33485d');
        drawText('Scan order',x,851,24,'#546679');
        const point=i=>{
          const p=r.points[r.order[i]];
          return [x+510*i/Math.max(1,r.order.length-1),995-100*(p.energy-r.min)/(r.max-r.min||1)];
        };
        ctx.beginPath();let drawing=false;
        for(let i=0;i<r.order.length;i++){
          if(r.points[r.order[i]].error){drawing=false;continue}
          if(drawing)ctx.lineTo(...point(i));else ctx.moveTo(...point(i));
          drawing=true;
        }
        ctx.lineWidth=4;ctx.strokeStyle='#6b849f';ctx.stroke();ctx.beginPath();
        ctx.arc(...point(f.step-1),10,0,Math.PI*2);ctx.fillStyle='#175cfa';ctx.fill();
        return out;
      }
    };
  }
  function attach(worker,r){
    const host=$('#pes3D');if(!host)return;
    const n=r.order.length,kind=r.kind;
    host.innerHTML='<details id="surfaceSeries"><summary>'+t('3D isosurfaces · image sequence, slides & video','3D 等値面・連番画像・スライド・動画')+'</summary>'+
      '<p class="small">'+t('One SCF field per geometry. All images share a fixed view, scale and isovalue. Points are ordered by distance. They do not represent physical time.','各構造の SCF 分布を共通の構図、倍率と等値で描画します。横軸は距離です。時間発展の計算とは区別してください。')+'</p>'+
      '<div class="split">'+select(t('Surface','等値面'),'seriesSkin',{solid:t('Solid','不透明'),glass:t('Transparent','半透明'),mesh:t('Wire mesh','メッシュ')})+
      field(kind==='mo'?'± ψ · a.u.':kind==='difference'?'± Δρ · a.u.':'ρ · a.u.','seriesIso',kind==='mo'?.065:.01,'number','min="0.00001" max="10" step="any"')+
      select(t('Grid','格子'),'seriesQuality',{normal:t('Standard','標準'),draft:t('Draft','粗い'),fine:t('Fine','高密度')})+
      select(t('Format','形式'),'seriesFormat',{...(FrameExport.supported('mp4')?{mp4:'MP4 · H.264'}:{}),pptx:'PowerPoint · PPTX',png:'PNG · ZIP',...(FrameExport.supported('webm')?{webm:'WebM'}:{})})+
      [t('First','開始'),t('Last','終了'),t('Every N steps','間隔'),t('Frames / s','フレーム毎秒')].map((k,i)=>field(k,'series'+i,[1,n,1,3][i],'number','min="1" max="'+(i===3?30:n)+'" step="1"')).join('')+'</div>'+
      '<canvas hidden width="1920" height="1080" id="seriesImage" style="width:100%;height:auto"></canvas>'+
      bar('<span id="seriesInfo" class="small" role="status"></span><button class="btn" type="button" id="seriesPreview">'+t('Preview selected point','選択点を確認')+'</button><button class="btn primary" type="button" id="seriesGo">'+t('Export 3D','3D で出力')+'</button>')+'</details>';
    const el=k=>host.querySelector('#series'+k);
    let running=null;
    async function run(preview){
      if(running){running.abort();return}
      const inputs=Array.from(host.querySelectorAll('input,select'));
      if(!inputs.every(x=>x.reportValidity()&&x.value!==''))return;
      const [from,to,step,fps]=[0,1,2,3].map(i=>el(i).valueAsNumber);
      const first=preview?+$('#pesPosition').value:from-1,last=preview?first:to-1;
      const chosen=[];
      for(let i=first;i<=last;i+=step)chosen.push(i);
      if(!chosen.length||chosen.some(i=>r.points[r.order[i]].error)){
        el('Info').textContent=t('Select a range of converged points.','収束した点の範囲を指定してください。');return;
      }
      const settings={iso:el('Iso').valueAsNumber,skin:el('Skin').value,quality:el('Quality').value};
      const frames=chosen.map(i=>{
        const p=r.points[r.order[i]],distance=p.distances.map(x=>num(x,4)).join('  ·  ');
        return {step:i+1,index:p.index,distance,title:FrameExport.defaultTitle(r.name)+'   /   '+({mo:'Molecular orbital',density:'Electron density',difference:'Density change',esp:'Electrostatic potential'})[kind],
          subtitle:r.settings.method.toUpperCase()+' / '+r.settings.basisSet.toUpperCase()+'    ·    '+(r.relaxed?'Relaxed':'Rigid')+' scan    ·    '+settings.skin,
          caption:'r = '+distance+' Å     E = '+num(p.energy,10)+' Ha     ΔE = '+num(p.delta,3)+' kJ mol⁻¹',energy:p.energy,energyUnit:'Ha'};
      });
      const format=el('Format').value;
      running=new AbortController();
      const {signal}=running,painter=framePainter(worker,r,settings,signal);
      el('Info').textContent='0 / '+frames.length;el('Preview').disabled=true;inputs.forEach(x=>x.disabled=true);
      el('Go').textContent=t('Stop','中止');
      const render=async f=>{
        const c=await painter.render(f);
        if(!signal.aborted){el('Image').hidden=false;el('Image').getContext('2d').drawImage(c,0,0)}
        return c;
      };
      try{
        if(preview){await render(frames[0]);el('Info').textContent=frames[0].distance+' Å'}
        else{
          const data=await FrameExport.make({format,frames,render,fps,signal,progress:(i,n)=>{if(!signal.aborted)el('Info').textContent=i+' / '+n}});
          if(!signal.aborted)download('Aether-'+kind+'-3D.'+(format==='png'?'zip':format),data);
        }
      }catch(e){if(!signal.aborted&&host.isConnected)el('Info').textContent=e.message}
      finally{
        painter.dispose();
        if(host.isConnected&&el('Go')===go){
          if(signal.aborted)el('Info').textContent=t('Stopped','停止しました');
          el('Go').textContent=t('Export 3D','3D で出力');el('Preview').disabled=false;inputs.forEach(x=>x.disabled=false);
        }
        running=null;
      }
    }
    const go=el('Go');go.onclick=()=>run(false);el('Preview').onclick=()=>run(true);
    return ()=>{running?.abort();host.replaceChildren()};
  }
  globalThis.PESSurface={attach};
})();
