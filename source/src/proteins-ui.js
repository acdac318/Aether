'use strict';
;(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const p=id=>document.getElementById('pr'+id);
  const button=(id,label,primary=false)=>'<button id="pr'+id+'" class="btn'+(primary?' primary':'')+'">'+label+'</button>';
  const choose=(id,label,items)=>'<label>'+label+'<select id="pr'+id+'">'+items.map(([v,k])=>opt(v,k)).join('')+'</select></label>';
  const kinds=()=>({protein:t('Protein','タンパク質'),nucleic:t('Nucleic acid','核酸'),ligand:t('Ligand','リガンド'),ion:t('Ion','イオン'),water:t('Water','水'),other:t('Other','その他')});
  const title=()=>t('Protein structures','タンパク質の構造');
  // RCSB PDB 1CRN, DOI 10.2210/pdb1CRN/pdb. Coordinate records, header and
  // resolution only, gzip compressed. No data are fetched by the application.
  const example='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';
  let latest=null;
  async function demo(){
    const stream=new Blob([Uint8Array.from(atob(example),v=>v.charCodeAt(0))]).stream().pipeThrough(new DecompressionStream('gzip'));
    return openProtein(await new Response(stream).text(),'1CRN.pdb');
  }
  function picker(){
    const file=document.createElement('input');
    file.type='file';file.accept='.pdb,.ent,.cif,.mmcif';
    file.onchange=async()=>{
      const item=file.files?.[0];
      if(!item)return;
      try{
        if(item.size>67108864)throw Error(t('Choose a file up to 64 MiB.','64 MiB 以下のファイルを選択してください。'));
        await openProtein(await item.text(),item.name);
      }catch(e){notify(e.message)}
    };
    file.click();
  }
  function start(){
    if(latest)return display(latest);
    show(title(),'', '<h3>'+t('Explore a coordinate file','座標ファイルを見る')+'</h3>'+
      '<p>'+t('Open PDB or mmCIF locally. Inspect the backbone, select residues or ligands, measure atom distances and save a coordinate selection.','PDB・mmCIF を端末内で開き、主鎖、残基、リガンド、原子間距離を確認して選択範囲の座標を保存できます。')+'</p>'+
      bar(button('Load',t('Open PDB / mmCIF','PDB / mmCIF を開く'),true)+button('Demo',t('Try crambin · 1CRN','例を見る · 1CRN')))+
      '<p>'+t('Up to 64 MiB and 300,000 selected atoms. Coordinates only. No simulation or remote lookup.','64 MiB、選択後 30 万原子まで。座標表示専用です。計算や外部検索は行いません。')+'</p>');
    p('Load').onclick=picker;p('Demo').onclick=demo;
  }
  function openProtein(text,filename='',options={}){
    if(text.length<350000){
      latest={text,filename,options,data:Proteins.parse(text,filename,options)};
      display(latest);return;
    }
    show(title(),'', '<div id="prWait">'+t('Reading coordinate records…','座標を読込中…')+'</div><progress></progress>'+button('Abort',t('Cancel','中止')));
    const wait=p('Wait'),url=URL.createObjectURL(new Blob([Proteins.workerSource()],{type:'text/javascript'}));
    const worker=new Worker(url);
    return new Promise(resolve=>{
      clearPlayback=()=>{worker.terminate();URL.revokeObjectURL(url);resolve()};
      const fail=msg=>{if(wait.isConnected){start();notify(msg)}};
      p('Abort').onclick=start;
      worker.onerror=e=>fail(e.message);
      worker.onmessage=({data})=>{
        if(!wait.isConnected)return;
        if(data.error)return fail(data.error);
        latest={text,filename,options,data:data.result};
        display(latest);
      };
      worker.postMessage({text,filename,options});
    });
  }
  function scene(data,canvas,selectAtom){
    const ctx=canvas.getContext('2d',{alpha:false}),atoms=data.atoms,n=atoms.length;
    const xyz=new Float32Array(3*n),colors={C:'#8594af',O:'#ee5353',N:'#476dda',S:'#eebd31',P:'#ef8944',H:'#d8e1eb'};
    const markers=[],chainIndex=new Map(data.chains.map((c,i)=>[c,i]));
    for(const r of data.residues){
      if(r.marker!=null)markers.push(r.marker);
      else if(r.kind!=='water')markers.push(r.atoms[0]);
    }
    if(!markers.length)for(const r of data.residues)markers.push(r.atoms[0]);
    const trace=data.trace.map(([a,b])=>{
      const r=data.residues[atoms[a].residue];
      return {a,b,z:0,hue:(208+chainIndex.get(r.chain)*113-50*r.index/data.residues.length+360)%360};
    });
    const edges=new Map();
    trace.forEach(e=>edges.set(e.a,e.b));
    const prev=new Map(trace.map(e=>[e.b,e.a]));
    let rx=-.24,ry=.41,scale=1,tx=0,ty=0,cx=0,cy=0,cz=0,base=1;
    let focus=[],chosen=[],dots=[],links=[],drag,raf=0,spin=false,last=0,projected=[],w=1,h=1;
    function fit(region){
      const list=region?.length?region:atoms;
      let ax=Infinity,bx=-Infinity,ay=Infinity,by=-Infinity,az=Infinity,bz=-Infinity;
      for(const a of list){
        ax=Math.min(ax,a.x);ay=Math.min(ay,a.y);az=Math.min(az,a.z);
        bx=Math.max(bx,a.x);by=Math.max(by,a.y);bz=Math.max(bz,a.z);
      }
      cx=(ax+bx)/2;cy=(ay+by)/2;cz=(az+bz)/2;
      base=Math.max(6,Math.max(bx-ax,by-ay,bz-az)*1.32);
      scale=1;tx=ty=0;draw();
    }
    function set(indices,pair){
      focus=indices;chosen=pair;
      dots=[];links=[];
      for(const ri of indices){
        const group=data.residues[ri].atoms;
        const remaining=Math.max(0,2500-dots.length);
        if(!remaining)break;
        for(let i=0;i<Math.min(group.length,remaining);i++){
          const a=atoms[group[i]];
          dots.push(a.index);
          if(group.length>160)continue;
          for(let j=0;j<i;j++){
            const b=atoms[group[j]],d=Proteins.distance(data,a.index,b.index);
            if(d>.32&&d<(['H','D','T'].includes(a.el)||['H','D','T'].includes(b.el)?1.21:
              [a.el,b.el].some(v=>['P','S'].includes(v))?2.05:1.85))links.push([a.index,b.index]);
          }
        }
      }
      draw();
    }
    function draw(){
      const dpr=Math.min(2,devicePixelRatio||1);
      w=canvas.clientWidth;h=canvas.clientHeight;if(!w||!h)return;
      if(canvas.width!==Math.round(w*dpr)||canvas.height!==Math.round(h*dpr)){
        canvas.width=Math.round(w*dpr);canvas.height=Math.round(h*dpr);
      }
      ctx.setTransform(dpr,0,0,dpr,0,0);
      ctx.fillStyle='#f0f5fb';ctx.fillRect(0,0,w,h);
      const k=Math.min(w,h)*scale/base,C=Math.cos(ry),S=Math.sin(ry),A=Math.cos(rx),B=Math.sin(rx);
      for(let i=0;i<n;i++){
        const a=atoms[i],x=a.x-cx,y=a.y-cy,z=a.z-cz,v=C*z-S*x;
        xyz[3*i]=w/2+tx+k*(C*x+S*z);
        xyz[3*i+1]=h/2+ty-k*(A*y-B*v);
        xyz[3*i+2]=A*v+B*y;
      }
      const x=i=>xyz[3*i],y=i=>xyz[3*i+1],z=i=>xyz[3*i+2];
      const dim=focus.length>1,fast=trace.length>12000;
      for(const e of trace)e.z=z(e.a)+z(e.b);
      if(!fast)trace.sort((a,b)=>a.z-b.z);
      ctx.lineCap='round';ctx.lineJoin='round';
      const width=Math.min(fast?3:12,Math.max(1.5,k*.57));
      for(const e of trace){
        const {a,b,hue}=e,xa=x(a),xb=x(b),ya=y(a),yb=y(b);
        if(Math.max(xa,xb)<-15||Math.min(xa,xb)>w+15||Math.max(ya,yb)<-15||Math.min(ya,yb)>h+15)continue;
        const light=Math.round(Math.max(34,Math.min(79,58-e.z*27/base)));
        ctx.beginPath();ctx.moveTo(xa,ya);
        if(!fast){
          const c=prev.get(a)??a,d=edges.get(b)??b;
          ctx.bezierCurveTo(xa+(xb-x(c))/6,ya+(yb-y(c))/6,xb-(x(d)-xa)/6,yb-(y(d)-ya)/6,xb,yb);
        }else ctx.lineTo(xb,yb);
        ctx.globalAlpha=dim ? .35 : 1;ctx.lineWidth=width;ctx.strokeStyle='hsl('+Math.round(hue)+' 57% '+light+'%)';ctx.stroke();
        if(width>4&&!fast){ctx.strokeStyle='#ffffff38';ctx.lineWidth=width*.48;ctx.stroke()}
      }
      ctx.globalAlpha=1;
      projected=[];
      const ball=(i,rad,color)=>{
        const u=x(i),v=y(i);
        if(u<-rad||u>w+rad||v<-rad||v>h+rad)return;
        ctx.beginPath();ctx.arc(u,v,rad,0,Math.PI*2);ctx.fillStyle=color;ctx.fill();
        if(rad>5){
          ctx.beginPath();ctx.arc(u-rad*.29,v-rad*.33,rad*.33,0,Math.PI*2);ctx.fillStyle='#ffffff61';ctx.fill();
        }
      };
      for(const i of markers){
        const r=data.residues[atoms[i].residue];
        if(x(i)<-8||x(i)>w+8||y(i)<-8||y(i)>h+8)continue;
        projected.push(i);
        if(r.marker==null)ball(i,Math.max(2,Math.min(k*.35,5)),r.kind==='water'?'#86b5df':'#8c56b7');
        else if(!prev.has(i)&&!edges.has(i))ball(i,3,'#2985af');
      }
      ctx.lineWidth=Math.max(1.5,Math.min(6,k*.17));ctx.strokeStyle='#8c9eb5';
      for(const [a,b] of links){ctx.beginPath();ctx.moveTo(x(a),y(a));ctx.lineTo(x(b),y(b));ctx.stroke()}
      dots.sort((a,b)=>z(a)-z(b));
      for(const i of dots){
        ball(i,Math.max(2.5,Math.min(12,k*.35)),colors[atoms[i].el]||'#9a60ad');
        projected.push(i);
      }
      if(chosen.length===2){
        ctx.setLineDash([5,4]);ctx.strokeStyle='#162c48';ctx.lineWidth=1.6;
        ctx.beginPath();ctx.moveTo(x(chosen[0]),y(chosen[0]));ctx.lineTo(x(chosen[1]),y(chosen[1]));ctx.stroke();ctx.setLineDash([]);
      }
      chosen.forEach((v,j)=>{
        const color=j?'#cb5613':'#164dcc';
        ctx.beginPath();ctx.arc(x(v),y(v),Math.max(7,Math.min(16,k*.35+4)),0,Math.PI*2);
        ctx.strokeStyle=color;ctx.lineWidth=2.8;ctx.stroke();
        ctx.font='600 12px Segoe UI,sans-serif';
        const label=(j?'B · ':'A · ')+atoms[v].name;
        const labelW=ctx.measureText(label).width+14;
        const dx=Math.max(4,Math.min(w-labelW-4,x(v)+9)),dy=y(v)+(j?13:-33);
        ctx.fillStyle=color;ctx.beginPath();ctx.roundRect(dx,dy,labelW,20,6);ctx.fill();
        ctx.fillStyle='#fff';ctx.fillText(label,dx+7,dy+14);
      });
      const bar=10**Math.floor(Math.log10(92/k));
      ctx.fillStyle='#405672';ctx.fillRect(18,h-20,bar*k,2);
      ctx.font='11px Segoe UI,sans-serif';ctx.fillText(Number(bar.toPrecision(1))+' Å',18,h-26);
    }
    function zoom(factor){scale=Math.max(.15,Math.min(200,scale*factor));draw()}
    canvas.onwheel=e=>{e.preventDefault();zoom(Math.exp(-.001*e.deltaY))};
    canvas.onpointerdown=e=>{
      canvas.setPointerCapture(e.pointerId);
      drag={x:e.clientX,y:e.clientY,a:rx,b:ry,tx,ty,pan:e.shiftKey,move:false};
    };
    canvas.onpointermove=e=>{
      if(!drag)return;
      const dx=e.clientX-drag.x,dy=e.clientY-drag.y;
      if(Math.hypot(dx,dy)>3)drag.move=true;
      if(!drag.move)return;
      if(drag.pan){tx=drag.tx+dx;ty=drag.ty+dy}
      else{rx=drag.a+dy*.008;ry=drag.b+dx*.008}
      draw();
    };
    canvas.onpointercancel=()=>{drag=null};
    canvas.onpointerup=e=>{
      const click=drag&&!drag.move;drag=null;if(!click)return;
      const box=canvas.getBoundingClientRect();
      let best=16,id=-1;
      for(const i of projected){
        const d=Math.hypot(e.clientX-box.left-xyz[3*i],e.clientY-box.top-xyz[3*i+1]);
        if(d<=best){id=i;best=d}
      }
      if(id>=0)selectAtom(id);
    };
    function animate(time){
      if(!spin)return;
      if(!drag){ry+=Math.min(time-last,50)*.00035;draw()}
      last=time;raf=requestAnimationFrame(animate);
    }
    const ob=new ResizeObserver(draw);ob.observe(canvas);
    fit();
    return {set,fit,zoom,toggle(){
      spin=!spin;cancelAnimationFrame(raf);if(spin){last=performance.now();raf=requestAnimationFrame(animate)}return spin;
    },dispose(){cancelAnimationFrame(raf);ob.disconnect()}};
  }
  function display(entry){
    const {data:d,text,filename,options}=entry,kind=kinds(),q=d.quality,atoms=d.atoms,rs=d.residues;
    const metric=(label,v)=>'<div><span>'+label+'</span><b>'+esc(v)+'</b></div>';
    const all=t('All','すべて');
    let active=rs.find(r=>r.kind==='ligand')?.index??0,selection=[active],pointA,pointB,neighbors=[],page=0,mode='single';
    const details=[
      [t('Resolution','分解能'),d.resolution?d.resolution+' Å':'—'],[t('Trace breaks','主鎖の途切れ'),q.gaps],
      [t('Incomplete backbone','主鎖原子の不足'),q.missingBackbone],[t('Occupancy < 1','占有率 1 未満'),q.lowOccupancy],
      [t('Missing occupancy','占有率なし'),q.missingOccupancy],[t('No B value','B 値なし'),q.missingB],
      [t('Mean B','平均 B 値'),q.meanB==null?'—':q.meanB.toFixed(2)],[t('Alt. records','別配置の記録'),q.altRecords],
      [t('Duplicate atoms','重複した原子名'),q.duplicates],[t('Unknown elements','不明な元素'),q.unknownElements],
      [t('Invalid occupancy','不正な占有率'),q.invalidOccupancy],[t('Removed H / D','除いた H / D'),q.hydrogensRemoved]
    ];
    const count=value=>value.toLocaleString('en-US');
    const pairLabel=(v,id)=>v==null?'—':id+' · '+rs[atoms[v].residue].key+' / '+atoms[v].name;
    show(title(),'', '<section class="prSpace" id="prWorkspace" translate="no">'+
      '<div class="prTop"><strong>'+esc(d.name)+'</strong><span>'+count(atoms.length)+' '+t('atoms','原子')+' · '+count(rs.length)+' '+t('residues','残基')+' · '+d.chains.length+' '+t('chains','鎖')+'</span>'+
      '<div class="spacer"></div>'+button('Load',t('Open file','ファイルを開く'))+button('Demo','1CRN')+'</div>'+
      '<div class="prColumns"><div class="prLeft"><div class="prCanvas"><canvas id="prScene" aria-label="3D"></canvas>'+
      '<div class="prControls">'+button('Minus','−')+button('Plus','+')+button('Fit',t('Fit all','全体'))+button('Near',t('Focus','拡大'))+button('Spin',t('Rotate','回転'))+'</div>'+
      '<div id="prNote"></div></div>'+
      '<div class="prNumbers"><strong id="prDistance"></strong><div><span id="prA"></span><span id="prB"></span></div>'+button('Reset',t('Clear','解除'))+'</div>'+
      '<div class="prForm">'+choose('Model',t('Model','モデル'),d.models.map(m=>[m,m]))+
      choose('Alt',t('Alt. location','別配置'),[['',t('Occupancy','占有率')],...d.altlocs.map(a=>[a,a])])+
      choose('Hydrogen',t('Hydrogen','水素'),[['show',t('Keep','残す')],['hide',t('Remove','除外')]])+
      choose('View',t('Detail','表示範囲'),[['single',t('Selection','選択')],['area',t('Neighbors','周辺')],['trace',t('Trace only','主鎖のみ')]])+'</div>'+
      '<details><summary>'+t('Coordinate quality','座標の品質')+'</summary><div class="prQuality">'+details.map(v=>metric(...v)).join('')+'</div>'+
      '<p>'+t('Counts refer to retained atoms. Trace breaks use Cα or phosphate spacing and do not establish missing sequence. B values depend on the source.','読込後の原子を集計。主鎖の途切れは Cα またはリン原子の間隔で判定し、欠損配列の確定には使えません。B 値の意味は元データに依存します。')+'</p>'+
      (d.id==='1CRN'?'<p>Crambin · RCSB PDB 1CRN · DOI 10.2210/pdb1CRN/pdb</p>':'')+'</details></div>'+
      '<div class="prSide"><div class="prFilters">'+choose('Chain',t('Chain','鎖'),[['*',all],...d.chains.map(c=>[c,c||'–'])])+
      choose('Kind',t('Residue type','種別'),[['*',all],...Object.entries(kind).filter(([k])=>d.counts[k]).map(([k,v])=>[k,v+' · '+d.counts[k]])])+'</div>'+
      '<input id="prSearch" type="search" placeholder="'+t('Find a residue or ligand','残基・リガンドを検索')+'">'+
      '<div class="prList" id="prList"></div><div class="prPager">'+button('Prev','‹')+'<span id="prPage"></span>'+button('Next','›')+'</div>'+
      '<div class="prForm">'+choose('Atom',t('Atom','原子'),[])+button('SetA',t('Set A','A を指定'))+button('SetB',t('Set B','B を指定'))+'</div>'+
      '<div class="prNear"><b id="prActive"></b><label>Å <input id="prRadius" type="number" value="4.5" min="0.1" max="20" step="0.1"></label></div>'+
      '<div class="prList" id="prContacts"></div><small id="prContactCount"></small>'+
      '</div></div>'+
      '<div class="prSave">'+choose('Region',t('Export coordinates','座標を取り出す'),[['selection',t('Selection','選択')],['near',t('Within radius','半径内')]])+
      '<div class="spacer"></div><span id="prCount"></span>'+button('Pdb','PDB')+button('Xyz','XYZ')+button('CSV',t('Contacts CSV','接触 CSV'))+
      button('Open',t('Open fragment','断片を開く'),true)+'</div>'+
      '<small>'+t('Drag to rotate, Shift-drag to pan, scroll to zoom. Click to measure A–B. Selected sticks are inferred from distances. Extracted fragments are uncapped. Verify bonds, hydrogens, charge and spin before calculations.','ドラッグで回転、Shift とドラッグで移動、ホイールで拡大。クリックで A–B 間を測定。棒は距離から推定。切り出し後は末端未処理です。計算前に結合、水素、電荷、多重度を確認してください。')+'</small></section>',true);
    p('Load').onclick=picker;p('Demo').onclick=demo;
    p('Model').value=d.model;p('Alt').value=options.altloc||'';p('Hydrogen').value=options.includeHydrogens===false?'hide':'show';
    const renderer=scene(d,p('Scene'),id=>select(id));
    clearPlayback=renderer.dispose;
    p('Spin').onclick=()=>p('Spin').textContent=renderer.toggle()?t('Stop','停止'):t('Rotate','回転');
    p('Plus').onclick=()=>renderer.zoom(1.35);p('Minus').onclick=()=>renderer.zoom(1/1.35);p('Fit').onclick=()=>renderer.fit();
    p('Near').onclick=()=>renderer.fit(visible().flatMap(i=>rs[i].atoms.map(j=>atoms[j])));
    for(const id of ['Model','Alt','Hydrogen'])p(id).onchange=()=>{
      try{openProtein(text,filename,{model:p('Model').value,altloc:p('Alt').value,includeHydrogens:p('Hydrogen').value==='show'})}
      catch(e){notify(e.message)}
    };
    const selected=()=>[...new Set([active,...[pointA,pointB].filter(i=>i!=null).map(i=>atoms[i].residue)])];
    function visible(){
      if(mode==='trace')return [];
      if(mode==='single')return selected();
      return [...new Set([...selected(),...neighbors.slice(0,100).map(v=>v.residue)])];
    }
    function pageList(){
      const chain=p('Chain').value,filter=p('Kind').value,query=p('Search').value.toLowerCase().trim();
      const rows=rs.filter(r=>(chain==='*'||chain===r.chain)&&(filter==='*'||filter===r.kind)&&(!query||r.key.toLowerCase().includes(query)));
      const start=page*60;
      p('Page').textContent=(rows.length?start+1:0)+'–'+Math.min(start+60,rows.length)+' / '+count(rows.length);
      p('Prev').disabled=page===0;p('Next').disabled=start+60>=rows.length;
      p('List').innerHTML=rows.slice(start,start+60).map(r=>'<button data-res="'+r.index+'" class="'+(r.index===active?'prCurrent':'')+'">'+
        '<b>'+esc(r.key)+'</b><span>'+kind[r.kind]+' · '+r.atoms.length+'</span></button>').join('');
    }
    for(const id of ['Chain','Kind','Search'])p(id).oninput=()=>{page=0;pageList();p('List').scrollTop=0};
    p('Prev').onclick=()=>{page--;pageList();p('List').scrollTop=0};
    p('Next').onclick=()=>{page++;pageList();p('List').scrollTop=0};
    function saveCount(){
      selection=p('Region').value==='near'?[...new Set([active,...neighbors.map(v=>v.residue)])]:selected();
      const indices=selection.flatMap(i=>rs[i].atoms);
      p('Count').textContent=count(indices.length)+' '+t('atoms','原子');
      p('Open').disabled=indices.length>256||indices.some(i=>Molecule.elements.indexOf(atoms[i].el)<1);
      p('Open').title=t('Up to 256 atoms, H through Ar. Coordinates only.','H〜Ar、256 原子まで。座標のみ。');
    }
    function mark(){
      const ids=[pointA,pointB].filter(v=>v!=null);
      p('Distance').textContent=ids.length===2?Proteins.distance(d,...ids).toFixed(3)+' Å':'A ↔ B';
      p('A').textContent=pairLabel(pointA,'A');p('B').textContent=pairLabel(pointB,'B');
      const truncated=visible().reduce((s,i)=>s+rs[i].atoms.length,0)>2500;
      p('Note').textContent=rs[active].key+' · '+kind[rs[active].kind]+(truncated?t(' · first 2,500 atoms shown',' · 先頭 2,500 原子を表示'):'');
      renderer.set(visible(),ids);saveCount();
    }
    function contacts(){
      try{
        neighbors=Proteins.contacts(d,active,+p('Radius').value);
        p('Contacts').innerHTML=neighbors.slice(0,100).map((v,i)=>'<button data-pair="'+i+'"><b>'+esc(v.key)+'</b><span>'+
          esc(atoms[v.atomA].name)+'–'+esc(atoms[v.atomB].name)+'　'+v.distance.toFixed(2)+' Å</span></button>').join('');
        p('ContactCount').textContent=count(neighbors.length)+' '+t('nearby residues · heavy atoms','近接残基 · 重原子')+(neighbors.length>100?' · '+t('first 100 shown','100 件表示'):'');
      }catch(e){neighbors=[];p('Contacts').textContent='';p('ContactCount').textContent=e.message}
      mark();
    }
    function select(id,initial=false){
      active=atoms[id].residue;
      const r=rs[active];
      if(!initial&&pointA!=null&&pointB==null&&pointA!==id)pointB=id;
      else {pointA=id;pointB=null}
      p('Active').textContent=r.key;
      p('Atom').innerHTML=r.atoms.map(i=>opt(i,atoms[i].name+' · '+atoms[i].el)).join('');
      p('Atom').value=id;pageList();contacts();
    }
    p('Reset').onclick=()=>{pointA=pointB=null;mark()};
    p('SetA').onclick=()=>{pointA=+p('Atom').value;mark()};
    p('SetB').onclick=()=>{if(pointA==null)pointA=rs[active].marker??rs[active].atoms[0];pointB=+p('Atom').value;mark()};
    p('Atom').onchange=()=>{if(pointA==null)pointA=+p('Atom').value;else pointB=+p('Atom').value;mark()};
    p('List').onclick=e=>{
      const el=e.target.closest('button[data-res]');if(!el)return;
      const r=rs[+el.dataset.res];select(r.marker??r.atoms[0]);
    };
    p('Contacts').onclick=e=>{
      const el=e.target.closest('button[data-pair]');if(!el)return;
      const v=neighbors[+el.dataset.pair];pointA=v.atomA;pointB=v.atomB;p('Atom').value=pointA;mark();
    };
    p('Radius').onchange=contacts;p('Region').onchange=saveCount;
    p('View').onchange=()=>{mode=p('View').value;mark()};
    const name=d.name.replace(/\.(?:pdb|ent|mmcif|cif)$/i,'');
    for(const ext of ['Pdb','Xyz'])p(ext).onclick=()=>{
      try{const type=ext.toLowerCase();download(name+'-selection.'+type,Proteins.write(d,selection,type))}
      catch(e){notify(e.message)}
    };
    const csv=s=>'"'+(/^[=+\-@\s]/.test(s)?"'":'')+s.replaceAll('"','""')+'"';
    p('CSV').onclick=()=>download(name+'-contacts.csv',['residue_A,atom_A,residue_B,atom_B,distance_Angstrom',
      ...neighbors.map(v=>[csv(rs[active].key),csv(atoms[v.atomA].name),csv(v.key),csv(atoms[v.atomB].name),v.distance].join(','))].join('\r\n'),'text/csv');
    p('Open').onclick=()=>{
      try{
        const m=Molecule.parseXYZ(Proteins.write(d,selection,'xyz'));
        const charge=0,multiplicity=Molecule.electrons({atoms:m.atoms,charge})%2?2:1;
        close();openMolecule({name:name+' · '+rs[active].key,atoms:m.atoms,charge,multiplicity},{method:multiplicity===1?'rhf':'uhf',run:false});
        notify(t('Uncapped fragment. Check charge, spin and missing bonds.','末端未処理です。電荷、スピン、切断された結合を確認してください。'));
      }catch(e){notify(e.message)}
    };
    select(rs[active].marker??rs[active].atoms[0],true);
  }
  globalThis.openProtein=openProtein;
  globalThis.showProteinExample=demo;
  actions.proteins=start;
})();
