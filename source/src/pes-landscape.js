// Interactive potential energy surface and annotated profiles.
// Numeric paths only visit computed samples. Interpolation is a drawing aid.
;(() => {
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const {abs,max,min,hypot,sin,cos,PI,round,floor}=Math,KJ=2625.49963948;
  const valid=p=>!!p&&!p.error&&Number.isFinite(p.energy);
  const clamp=(v,lo=0,hi=1)=>min(hi,max(lo,v));
  const seq=(n,f)=>Array.from({length:n},(_,i)=>f(i));
  const pos=v=>+v.toFixed(2);
  const fmt=(v,d=2)=>Number.isFinite(v)?abs(v)>=10000?v.toExponential(2):(abs(v)<.5*10**-d?0:v).toFixed(d):'—';
  // Lexicographic Dijkstra. Minimize the sampled peak, then the integral
  // of (ΔE + 1 kJ/mol) ds. Only orthogonally adjacent samples are linked.
  function route(scan,ids){
    const {nx,ny,points}=scan,n=nx*ny;
    if(!Array.isArray(ids)||ids.length<2||ids.length>32||ids.some(i=>!Number.isInteger(i)||!valid(points[i])))throw Error(t('Enter 2–32 valid point numbers.','有効な点番号を 2〜32 個指定してください。'));
    const out=[ids[0]],low=min(...points.filter(valid).map(p=>p.energy));
    const z=points.map(p=>valid(p)?(p.energy-low)*KJ:Infinity);
    for(const end of ids.slice(1)){
      const start=out.at(-1);if(end===start)continue;
      const parents=Array(n).fill(-1);
      function find(limit){
        const dist=Array(n).fill(Infinity),seen=new Set();
        dist[start]=limit==null?z[start]:0;
        for(;;){
          let i=-1;
          for(let k=0;k<n;k++)if(!seen.has(k)&&Number.isFinite(dist[k])&&(i<0||dist[k]<dist[i]))i=k;
          if(i<0)throw Error(t('No connected path through converged points.','収束した点をつなぐ経路がありません。'));
          if(i===end)return dist[i];
          seen.add(i);
          const u=i%nx,v=floor(i/nx);
          for(const j of [u>0?i-1:-1,u<nx-1?i+1:-1,v>0?i-nx:-1,v<ny-1?i+nx:-1]){
            if(j<0||!Number.isFinite(z[j])||seen.has(j)||limit!=null&&z[j]>limit)continue;
            const cost=limit==null?max(dist[i],z[j]):dist[i]+hypot(...points[i].distances.map((d,k)=>points[j].distances[k]-d))*(1+(z[i]+z[j])/2);
            if(cost<dist[j]){dist[j]=cost;parents[j]=i}
          }
        }
      }
      find(find());
      const part=[];
      for(let i=end;i!==start;i=parents[i])part.push(i);
      out.push(...part.reverse());
      if(out.length>1024)throw Error(t('Choose a shorter path.','経路を短くしてください。'));
    }
    if(out.length<2)throw Error(t('Choose different points.','異なる点を選択してください。'));
    return out;
  }
  const ink='#142741',muted='#53657b',teal='#087b82',blue='#375ac4',amber='#bd5625',grid='#d6e2ec';
  const palette=['#38147d','#384ddb','#03bad9','#33d989','#ede644','#ff8a20','#c70d22'];
  function color(z){
    const f=clamp(z)*(palette.length-1),i=min(palette.length-2,floor(f)),g=f-i;
    const rgb=k=>palette[k].slice(1).match(/../g).map(x=>parseInt(x,16)),b=rgb(i+1);
    return 'rgb('+rgb(i).map((x,j)=>round(x+(b[j]-x)*g)).join(',')+')';
  }
  const point=([x,y])=>pos(x)+','+pos(y);
  const txt=(s,x,y,size=17,fill=muted,anchor='start',weight=450)=>'<text x="'+pos(x)+'" y="'+pos(y)+'" font-size="'+size+'" text-anchor="'+anchor+'" font-weight="'+weight+'" fill="'+fill+'">'+esc(s)+'</text>';
  const line=(a,b,c=grid,w=1,dash='')=>'<line x1="'+pos(a[0])+'" y1="'+pos(a[1])+'" x2="'+pos(b[0])+'" y2="'+pos(b[1])+'" stroke="'+c+'" stroke-width="'+w+'" '+(dash?'stroke-dasharray="'+dash+'"':'')+'/>';
  const dot=(a,r,c=blue,bg='#fff',w=1.8)=>'<circle cx="'+pos(a[0])+'" cy="'+pos(a[1])+'" r="'+r+'" fill="'+c+'" stroke="'+bg+'" stroke-width="'+w+'"/>';
  const picture=(s,w=680,h=580)=>'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 '+w+' '+h+'" width="'+w+'" height="'+h+'" style="display:block;width:100%;height:auto" font-family="Segoe UI,Arial,sans-serif"><rect width="100%" height="100%" fill="white"/>'+s+'</svg>';
  const marker=p=>dot(p,10,'#ff108d','none',0);
  function terrain(r,ids,camera,fast){
    const {nx,ny,points}=r;
    const theta=camera.yaw,beta=camera.pitch,c=cos(theta),s=sin(theta),b=cos(beta),h=sin(beta);
    const highest=max(0,...points.filter(valid).map(p=>p.delta)),zscale=highest||1;
    const ax=1/(nx-1),ay=1/(ny-1),diagonal=(abs(c)+abs(s));
    const scale=min(510/diagonal,350/(h*diagonal+b*.72)),nearX=s>0?1:0,nearY=c>0?0:1;
    const project=(u,v,z)=>{
      const x=u-.5,y=v-.5,depth=x*s-y*c;
      return [344+scale*(x*c+y*s),294+scale*(depth*h-(z-.5)*.72*b),depth];
    };
    const base=(i,j)=>project(i,j,0);
    const pos3=i=>project(i%nx*ax,floor(i/nx)*ay,points[i].delta/zscale);
    let svg=txt(t('Energy landscape','エネルギー曲面'),25,35,25,ink,'start',650)+txt('ΔE · kJ/mol',650,35,18,muted,'end');
    svg+='<defs><linearGradient id="pesSpectrum">'+palette.map((v,i)=>'<stop offset="'+i/(palette.length-1)+'" stop-color="'+v+'"/>').join('')+'</linearGradient></defs>';
    svg+='<rect x="407" y="53" width="164" height="9" rx="4" fill="url(#pesSpectrum)"/>'+txt('0',396,65,16,muted,'end')+txt(fmt(highest,1),582,65,16);
    const a=1-nearX,d=1-nearY;
    for(let k=0;k<=4;k++){
      const f=k/4;
      svg+=line(base(f,0),base(f,1))+line(base(0,f),base(1,f));
      svg+=line(project(a,0,f),project(a,1,f))+line(project(0,d,f),project(1,d,f));
      svg+=line(project(a,f,0),project(a,f,1))+line(project(f,d,0),project(f,d,1));
    }
    const szX=Math.ceil((fast?12:37)/(nx-1)),szY=Math.ceil((fast?12:37)/(ny-1)),tiles=[];
    for(let j=0;j<ny-1;j++)for(let i=0;i<nx-1;i++){
      const index=i+j*nx,cell=[index,index+1,index+nx,index+nx+1];
      if(!cell.every(k=>valid(points[k])))continue;
      const [p,q,u,v]=cell.map(k=>points[k].delta/zscale);
      const vertex=(x,y)=>{
        const f=x/szX,g=y/szY,z=(1-f)*((1-g)*p+g*u)+f*((1-g)*q+g*v);
        const out=project((i+f)*ax,(j+g)*ay,z);out.push(z);return out;
      };
      for(let y=0;y<szY;y++)for(let x=0;x<szX;x++){
        const poly=[vertex(x,y),vertex(x+1,y),vertex(x+1,y+1),vertex(x,y+1)];
        const z=poly.map(v=>v[3]),fill=color(z.reduce((v,w)=>v+w,0)/4);
        let paint='<polygon points="'+poly.map(point).join(' ')+'" fill="'+fill+'" stroke="'+fill+'" stroke-width=".9"/>';
        if(!fast){
          for(let k=floor(min(...z)*10)+1;k<=max(...z)*10;k++){
            const cut=k/10,cross=[];
            for(let n=0;n<4;n++){
              const m=(n+1)%4;
              if((z[n]<cut)===(z[m]<cut))continue;
              const w=(cut-z[n])/(z[m]-z[n]);
              cross.push(poly[n].map((a,i)=>a+w*(poly[m][i]-a)));
            }
            for(let n=1;n<cross.length;n+=2)paint+=line(cross[n-1],cross[n],'#1a365b',.7);
          }
          if(x===0||x===szX-1)paint+=x===0?line(poly[0],poly[3],'#ffffff',.45):line(poly[1],poly[2],'#ffffff',.45);
          if(y===0||y===szY-1)paint+=y===0?line(poly[0],poly[1],'#ffffff',.45):line(poly[2],poly[3],'#ffffff',.45);
        }
        tiles.push({depth:poly[0][2]+poly[2][2],paint});
      }
    }
    svg+=tiles.sort((a,b)=>a.depth-b.depth).map(q=>q.paint).join('');
    const locations=points.map((p,i)=>valid(p)?pos3(i):null);
    const path=ids.map(i=>point(locations[i])).join(' ');
    if(path)svg+='<polyline points="'+path+'" stroke="white" stroke-width="7" fill="none" stroke-linejoin="round"/><polyline points="'+path+'" stroke="#4a378c" stroke-width="3.5" fill="none" stroke-linejoin="round"/>';
    for(const i of ids)svg+=dot(locations[i],4,'#422b81','#fff',1.5);
    for(const [k,axis] of r.axes.entries()){
      const get=u=>k?base(nearX,u):base(u,nearY),label=axis.label+' / Å';
      svg+=line(get(0),get(1),muted,1.5);
      for(const [u,v] of [[.04,axis.values[0]],[.96,axis.values.at(-1)]]){
        const p=get(u),dx=k?c*(2*nearX-1):s*(2*nearY-1);
        svg+=txt(fmt(v),p[0]+dx*21,p[1]+23,16,muted,'middle');
      }
      const col=k?'#8e4435':blue;
      svg+=txt((k?'r₂  ':'r₁  ')+label,k?648:26,552,20,col,k?'end':'start',600);
      const p=get(.5),dx=k?c*(2*nearX-1):s*(2*nearY-1);
      svg+=txt(k?'r₂':'r₁',p[0]+dx*29,p[1]+28,20,col,'middle',650);
    }
    svg+='<g id="landActive"/>';
    return {svg,locations};
  }
  function thumbnail(atoms){
    const canvas=document.createElement('canvas'),painter=Renderer.create(canvas,null,()=>{},()=>{});
    try{
      painter.load({atoms},false);
      const s=painter.state;
      s.finish=view.finish;
      painter.draw(false,{width:420,height:254,dpr:1,factor:2,scale:min(367/(s.fw+.35),228/(s.fh+.35)),labels:false});
      return canvas.toDataURL('image/png');
    }finally{painter.dispose()}
  }
  function diagram(r,ids,points,images){
    const isGrid=!!r.points,irc=r.task==='irc'&&!r.failedTS,neb=r.task==='neb',two=r.ny>1;
    let arc=0;
    const path=ids.map((i,j)=>{
      const p=points[i];
      if(two&&j>0)arc+=hypot(...p.distances.map((x,k)=>points[ids[j-1]].distances[k]-x));
      return {i,p,x:two?arc:isGrid?p.distances[0]:p.coordinate,e:p.energy};
    });
    const first=path[0],last=path.at(-1),peak=path.reduce((p,q)=>p.e>=q.e?p:q);
    const low=min(...path.map(v=>v.e)),high=peak.e;
    for(const p of path){
      p.delta=(p.e-low)*KJ;
      p.pt=[85+552*(p.x-first.x)/(last.x-first.x||1),high===low?380:478-190*(p.e-low)/(high-low)];
    }
    const interior=peak.e>max(first.e,last.e)+1e-11;
    const saddle=interior&&irc&&r.tsVerified&&peak.i===r.focus;
    const headline=saddle?t('Activation profile','活性化曲線'):t('Energy profile','エネルギー曲線');
    const barrier=(peak.e-first.e)*KJ,change=(last.e-first.e)*KJ;
    const notes=interior?(saddle?'ΔE‡ ':t('Peak − start  ','最高点 − 始点  '))+fmt(barrier):'ΔE '+(change>=0?'+':'')+fmt(change);
    const middle=interior?peak:path[floor(path.length/2)];
    let svg=txt(headline,24,35,25,ink,'start',650)+txt(notes+' kJ/mol',653,34,18,ink,'end',600);
    const labels=[first,middle,last],info=[];
    labels.forEach((item,j)=>{
      if(j===1&&(!interior&&path.length<3))return;
      const x=116+224*j;
      const label=j===0?(neb||saddle?t('Reactant','反応物'):t('Start','始点')):j===2?(neb||saddle?t('Product','生成物'):t('End','終点')):
        saddle?t('Transition state','遷移状態'):interior?t('Sampled peak','走査最高点'):t('Intermediate sample','中間点');
      const color=j===1&&interior?amber:teal;
      if(!images.has(item.i))images.set(item.i,thumbnail(item.p.atoms));
      svg+='<rect x="'+(x-101)+'" y="57" width="202" height="167" rx="11" fill="#f3f7fb"/>';
      svg+=txt(label,x,83,17,color,'middle',630);
      svg+='<image href="'+images.get(item.i)+'" x="'+(x-78)+'" y="88" width="156" height="96"/>';
      svg+=txt('#'+(item.i+1)+'  ·  '+fmt(item.delta,2)+' kJ/mol',x,207,16,ink,'middle');
      info.push({x,item});
    });
    svg+=txt('ΔE  /  kJ mol⁻¹',25,261,18,muted);
    if(interior)svg+=txt(t('End − start  ','終点 − 始点  ')+(change>=0?'+':'')+fmt(change)+' kJ/mol',649,261,17,muted,'end');
    for(let i=0;i<=4;i++){
      const dy=478-190*i/4;
      svg+=line([85,dy],[637,dy])+txt(fmt((high-low)*KJ*i/4,1),75,dy+5,15,muted,'end');
    }
    svg+=line([85,278],[85,481],muted,1.6)+line([85,481],[648,481],muted,1.6);
    for(const j of [0,.25,.5,.75,1]){
      const x=85+552*j;
      svg+=line([x,481],[x,486],muted,1.3)+txt(fmt(first.x+j*(last.x-first.x)),x,508,16,muted,'middle');
    }
    let arrow='';
    if(interior&&peak.pt[1]+22<first.pt[1]){
      const [px,py]=peak.pt;
      arrow+=line(first.pt,[px,first.pt[1]],amber,1.5,'5 5');
      arrow+=line([px,py+10],[px,first.pt[1]],amber,2.5);
      arrow+='<path d="M'+pos(px-5)+' '+pos(py+20)+' l5 -12 l5 12Z" fill="'+amber+'"/>';
      if(first.pt[1]-py>70)arrow+=txt(saddle?'ΔE‡':'ΔE',px+(px>560?-10:10),(first.pt[1]+py)/2+13,19,amber,px>560?'end':'start',700);
    }
    // Shape-preserving piecewise Hermite display with zero slope at extrema.
    const slopes=path.slice(1).map((e,i)=>(e.pt[1]-path[i].pt[1])/(e.pt[0]-path[i].pt[0]||1));
    const m=path.map((_,i)=>!i||i===path.length-1?0:slopes[i-1]*slopes[i]>0?2*slopes[i-1]*slopes[i]/(slopes[i-1]+slopes[i]):0);
    let d='M'+point(first.pt);
    for(let i=1;i<path.length;i++){
      const [x,y]=path[i-1].pt,[u,v]=path[i].pt,dx=(u-x)/3;
      d+=' C'+point([x+dx,y+dx*m[i-1]])+' '+point([u-dx,v-dx*m[i]])+' '+point([u,v]);
    }
    svg+='<path d="'+d+' L637 478 L85 478Z" fill="#edf2fc" fill-opacity=".65"/><path d="'+d+'" fill="none" stroke="'+blue+'" stroke-width="3.8"/>';
    svg+=arrow;
    for(const p of [...path.filter(p=>p!==first&&p!==last),first,last])svg+=dot(p.pt,p===peak&&interior?6.8:path.length>50?2:4.5,p===peak&&interior?amber:p===first||p===last?teal:blue,'white',1);
    const axis=two?t('Cumulative distance · Å','走査平面での累積距離 · Å'):isGrid?r.axes[0].label+' · Å':irc?'IRC · √u Å':neb?t('Path length · Å','経路長 · Å'):r.expression;
    svg+=txt(axis.length<=54?axis:t('Scan coordinate','走査座標'),350,551,19,ink,'middle',570)+'<g id="landPoint"/>';
    return {svg,path,peak,first,last,interior,saddle,info,axis};
  }
  function attach(host,r,onPick,initial){
    if(!host)return;
    const isGrid=!!r.points,two=r.ny>1,points=r.points||r.frames;
    if(!isGrid&&(!['irc','neb','scan'].includes(r.task)||r.failedTS))return;
    const good=points.map((p,i)=>valid(p)?i:-1).filter(i=>i>=0);
    if(good.length<2)return;
    const button=(k,label)=>'<button type="button" class="btn" id="land'+k+'">'+esc(label)+'</button>';
    const start=valid(points[r.nx-1])?r.nx-1:good[0],end=valid(points[points.length-r.nx])?points.length-r.nx:good.at(-1);
    const camera={yaw:.70,pitch:.54},images=new Map();
    let active=initial??good[0],ids=[],surface=null,chart=null,drag=null,raf=0;
    host.innerHTML='<style>#panel:has(#landContent){width:min(1080px,calc(100vw - 24px))}'+
      '#landContent{margin:8px 0}#landContent .row{flex-wrap:wrap;gap:6px}#landPlots{display:grid;gap:8px;grid-template-columns:repeat(auto-fit,minmax(min(100%,340px),1fr))}'+
      '#landPlots>div{background:white;overflow:hidden;border-radius:10px;cursor:crosshair;user-select:none}#landPlots svg{max-width:100%}#landContent summary{font-weight:600}'+
      '#landAnchors{max-width:100%;width:145px;min-width:100px;flex:1}#landSurface{touch-action:none;cursor:grab!important}#landSurface:active{cursor:grabbing!important}</style>'+
      '<details id="landContent" '+(isGrid?'open':'')+'><summary>'+t(two?'3D surface & energy profile':'Annotated energy profile',two?'3D 曲面とエネルギー曲線':'構造付きエネルギー曲線')+'</summary>'+
      (two?'<div class="row"><select id="landMode" aria-label="Layout" style="width:auto;max-width:100%"><option value="both">'+t('Surface + profile','曲面と曲線')+'</option><option value="surface">'+t('Surface only','曲面のみ')+'</option><option value="profile">'+t('Profile only','曲線のみ')+'</option></select><span class="small">'+t('Via points #','経由点 #')+'</span><input id="landAnchors" aria-label="Point numbers" value="'+(start+1)+', '+(end+1)+'">'+
        button('Apply',t('Trace','経路を描く'))+button('Begin',t('Set start','始点にする'))+button('Via',t('Add via','経由点に追加'))+button('End',t('Set end','終点にする'))+button('Reset',t('Reset angle','向きを戻す'))+'</div>':'')+
      '<div id="landMessage" class="small" role="status" style="margin:7px 0;overflow-wrap:anywhere"></div><div id="landPlots">'+
      (two?'<div id="landSurface" tabindex="0" role="img" aria-label="3D PES"></div>':'')+
      '<div id="landChart" style="'+(two?'':'width:min(100%,700px);justify-self:center;')+'" role="img" aria-label="Energy profile"></div></div>'+
      '<div id="landLegend" class="small" style="line-height:1.55;margin:8px 0"></div>'+
      '<label id="landInclude"><input type="checkbox" id="landMolecules"> '+t('Include molecular structures in figure','図に分子構造を含める')+'</label>'+
      '<div class="row">'+button('SVG','SVG')+button('PNG','PNG')+button('CSV',t('Path CSV','経路 CSV'))+
      (globalThis.EnergyBook?button('XLSX',t('Path XLSX','経路 XLSX'))+(isGrid?button('Grid',t('Grid XLSX','格子 XLSX')):''):'')+
      (two?button('Full',t('Expand','拡大')):'')+(isGrid?button('NEB',t('Path → CI-NEB setup','経路 → CI-NEB 設定')):'')+'</div></details>';
    const el=k=>host.querySelector('#land'+k);
    const message=s=>el('Message').textContent=s;
    function setActive(i){
      active=i;
      const p=surface?.locations[i],q=chart?.path.find(v=>v.i===i);
      if(el('Active'))el('Active').innerHTML=p?marker(p):'';
      if(el('Point'))el('Point').innerHTML=q?marker(q.pt):'';
      if(two&&ids.length)message('#'+(i+1)+'   ·   '+points[i].distances.map(d=>fmt(d,3)).join(' × ')+' Å   ·   '+
        (p?'ΔE '+fmt(points[i].delta,2)+' kJ/mol':t('Unconverged','未収束'))+'   ·   '+(q?t('On path','経路上'):t('Outside path','経路外')));
    }
    function rotate(fast=false){
      if(!two)return;
      surface=terrain(r,ids,camera,fast);
      el('Surface').innerHTML=picture(surface.svg);
      setActive(active);
    }
    function layout(){
      const mode=two?el('Mode').value:'profile';
      if(two){
        el('Surface').hidden=mode==='profile'&&!!chart;
        el('Full').hidden=mode!=='both';el('Reset').hidden=mode==='profile';
      }
      el('Chart').hidden=!chart||mode==='surface';el('Include').hidden=el('Chart').hidden;
      if(isGrid)el('NEB').hidden=!chart?.interior||points[0].atoms.length>10||r.settings.method==='lda'||!globalThis.openPathway;
    }
    function trace(){
      chart=null;ids=[];message('');
      try{
        if(two){
          ids=route(r,el('Anchors').value.trim().split(/[\s,]+/).map(n=>Number(n)-1));
        }else{
          if(good.length!==points.length)throw Error(t('The profile contains missing samples.','エネルギーが未取得の点があります。'));
          ids=good;
        }
        chart=diagram(r,ids,points,images);
        el('Chart').innerHTML=picture(chart.svg);
      }catch(e){el('Chart').replaceChildren();message(e.message)}
      layout();
      for(const key of ['CSV','XLSX','SVG','PNG'])if(el(key))el(key).disabled=!chart&&!(['SVG','PNG'].includes(key)&&two);
      rotate();setActive(active);
      el('Legend').textContent=[
        two?t('Drag to rotate. Tap a surface or profile sample. Adjacent points are joined to minimize the highest sampled energy between waypoints.','ドラッグで回転。曲面かグラフをタップして点を選択。経由点の間では、経路上の最高エネルギーが最小となる隣接格子点を結びます。'):'',
        two?t('The surface uses the grid minimum. The profile uses its own minimum.','曲面と経路グラフの基準はそれぞれ格子と経路内の最小値です。'):'',
        chart?.saddle?t('The central saddle has one imaginary mode. The barrier uses the sampled IRC start.','中央の鞍点には虚振動が1本あります。障壁は IRC の始点を基準に計算しています。'):
        t('Curve and surface interpolation are visual guides. Sampled maxima do not verify transition states.','曲線と曲面の補間は表示用です。走査の最高点だけでは遷移状態を判定できません。'),
        r.converged===false?t('Unconverged search.','探索は未収束です。'):''
      ].filter(Boolean).join(' ');
    }
    const pick=i=>{if(i!=null)onPick(i)};
    const coords=(e,n)=>{const b=n.getBoundingClientRect();return [(e.clientX-b.left)*680/b.width,(e.clientY-b.top)*580/b.height]};
    el('Chart').onclick=e=>{
      if(!chart)return;
      const [x,y]=coords(e,el('Chart'));
      const closest=y<=224?chart.info.reduce((a,b)=>abs(a.x-x)<abs(b.x-x)?a:b).item:
        chart.path.reduce((a,b)=>abs(a.pt[0]-x)<abs(b.pt[0]-x)?a:b);
      pick(closest.i);
    };
    if(two){
      const node=el('Surface');
      el('Mode').onchange=layout;
      node.onpointerdown=e=>{
        if(e.button!==0)return;
        node.setPointerCapture(e.pointerId);drag={x:e.clientX,y:e.clientY,yaw:camera.yaw,pitch:camera.pitch,moved:false};
      };
      node.onpointermove=e=>{
        if(!drag)return;
        const dx=e.clientX-drag.x,dy=e.clientY-drag.y;
        if(!drag.moved&&hypot(dx,dy)<4)return;
        drag.moved=true;
        camera.yaw=drag.yaw+dx*.011;camera.pitch=clamp(drag.pitch+dy*.007,.14,1.42);
        if(!raf)raf=requestAnimationFrame(()=>{raf=0;rotate(true)});
      };
      node.onpointerup=e=>{
        if(!drag)return;
        if(!drag.moved){
          const [x,y]=coords(e,node);
          const dist=i=>hypot(surface.locations[i][0]-x,surface.locations[i][1]-y);
          pick(good.reduce((a,b)=>dist(a)<dist(b)?a:b));
        }else{cancelAnimationFrame(raf);raf=0;rotate()}
        drag=null;
      };
      node.onpointercancel=()=>{drag=null;cancelAnimationFrame(raf);raf=0;rotate()};
      node.onkeydown=e=>{
        if(!e.key.startsWith('Arrow'))return;e.preventDefault();
        camera.yaw+=e.key==='ArrowLeft'?-.12:e.key==='ArrowRight'?.12:0;
        camera.pitch=clamp(camera.pitch+(e.key==='ArrowDown'?.09:e.key==='ArrowUp'?-.09:0),.14,1.42);
        rotate();
      };
      el('Reset').onclick=()=>{camera.yaw=.70;camera.pitch=.54;rotate()};
      el('Apply').onclick=trace;
      el('Anchors').onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();trace()}};
      for(const key of ['Begin','Via','End'])el(key).onclick=()=>{
        const list=el('Anchors').value.trim().split(/[,\s]+/);
        if(key==='Begin')list[0]=active+1;
        if(key==='End')list[max(1,list.length-1)]=active+1;
        if(key==='Via')list.splice(max(1,list.length-1),0,active+1);
        el('Anchors').value=list.join(', ');trace();
      };
      el('Full').onclick=()=>{
        const wide=el('Plots').style.gridTemplateColumns==='1fr';
        el('Plots').style.gridTemplateColumns=wide?'':'1fr';
        el('Full').textContent=wide?t('Expand','拡大'):t('Compact','縮小');
      };
    }
    if(isGrid)el('NEB').onclick=()=>{
      if(!chart?.interior)return;
      globalThis.openPathway('neb',{...r.settings,atoms:chart.first.p.atoms,product:chart.last.p.atoms,guess:chart.peak.p.atoms});
    };
    const book=()=>{
      const rows=chart.path.map(({i,x,e,delta,p})=>[i+1,x,e,delta,...(p.distances||[])]);
      return {name:'Reaction path',headers:['Sample','Coordinate','Energy_Ha','Delta_kJ_mol',...(isGrid?['r1_A']:[]),...(two?['r2_A']:[])],
        rows,xCol:1,yCol:3,rawCol:2,labelCol:0,unit:'kJ/mol'};
    };
    el('CSV').onclick=()=>{
      const b=book();
      download('energy-path.csv',[b.headers,...b.rows].map(row=>row.join(',')).join('\r\n')+'\r\n','text/csv');
    };
    if(el('XLSX'))el('XLSX').onclick=()=>download('energy-path.xlsx',EnergyBook.profile(book()));
    if(el('Grid'))el('Grid').onclick=()=>{
      const rows=PES.csv(r).trim().split('\r\n').map(s=>s.split(','));
      const headers=rows.shift();
      const data=rows.map(row=>row.map(v=>v!==''&&Number.isFinite(+v)?+v:v));
      download('energy-grid.xlsx',EnergyBook.table({name:'PES',headers,rows:data}));
    };
    function artwork(){
      const surfaceOn=two&&!el('Surface').hidden,profileOn=!!chart&&!el('Chart').hidden;
      const w=surfaceOn&&profileOn?1370:680;
      let svg=surfaceOn?terrain(r,ids,camera,false).svg:'';
      if(profileOn){
        const {axis,path}=chart;
        const figure=el('Molecules').checked?chart.svg:AetherPlot.svg({xLabel:axis,yLabel:'ΔE (kJ mol⁻¹)',width:680,height:580,
          markers:path.length<=45,series:[{x:path.map(s=>s.x),y:path.map(s=>s.delta)}]});
        svg+='<g transform="translate('+(surfaceOn?690:0)+',0)">'+figure+'</g>';
      }
      if(r.converged===false)svg+=txt(t('Unconverged','未収束'),w-24,608,16,muted,'end');
      return {source:picture(svg,w,632).replace('style="display:block;width:100%;height:auto"',''),w};
    }
    el('SVG').onclick=()=>download('energy-diagram.svg',artwork().source,'image/svg+xml');
    el('PNG').onclick=async()=>{
      const {source,w}=artwork();
      const url=URL.createObjectURL(new Blob([source],{type:'image/svg+xml;charset=utf-8'}));
      try{
        const im=new Image();im.src=url;await im.decode();
        const canvas=document.createElement('canvas');
        canvas.width=w*3;canvas.height=632*3;
        canvas.getContext('2d').drawImage(im,0,0,canvas.width,canvas.height);
        const b=await new Promise(resolve=>canvas.toBlob(resolve));
        if(b&&host.isConnected)download('energy-diagram.png',b);
      }catch(e){if(host.isConnected)message(e.message)}
      finally{URL.revokeObjectURL(url)}
    };
    trace();
    return {select:setActive,path:()=>ids.slice(),dispose(){cancelAnimationFrame(raf);images.clear();host.replaceChildren()}};
  }
  globalThis.PESLandscape=Object.freeze({route,attach});
})();
