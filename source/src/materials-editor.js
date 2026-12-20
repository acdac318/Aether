// The materials workspace is independent of the finite-molecule Hamiltonians.
;(() => {
  'use strict';
  const M=Materials;
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const colors={Cs:'#439fba',Pb:'#50586d',I:'#9367c5',Br:'#d97c57',Cl:'#68ac6c',O:'#dd665a',Na:'#7471cc',Mg:'#46ae9e',
    K:'#617ada',Sn:'#4f6185',Ti:'#55839a',Ca:'#9cbe66',Ba:'#3d9d97',Sr:'#7694d5',La:'#75ab81',Al:'#8498ae',Ta:'#71589e',
    Si:'#7494a4',Cu:'#c98051',Au:'#d6a440',F:'#59a875',H:'#a3b6c4',C:'#3b4658',N:'#4c6de1'};
  const palette=['#3c998f','#7672c6','#b07048','#5c8bb4','#ad5883','#779552'];
  const color=el=>colors[el]||palette[M.elements.indexOf(el)%palette.length];
  const val=(v,n=2)=>Number.isFinite(v)?Number(v.toFixed(n)).toString():'—';
  const list=a=>Object.fromEntries(a.map(x=>[x,x]));
  const button=(key,title,main=false)=>'<button type="button" class="btn'+(main?' primary':'')+'" id="mat-'+key+'">'+title+'</button>';
  const num=(label,key,value,min,max,step='any')=>field(label,'mat-'+key,value,'number','min="'+min+'" max="'+max+'" step="'+step+'"');
  const pick=(label,key,map)=>select(label,'mat-'+key,map);
  const tick=(title,key)=>'<label class="matTick"><input type="checkbox" id="mat-'+key+'">'+title+'</label>';
  const row=(...body)=>'<div class="matRow">'+body.join('')+'</div>';
  const columns=(...body)=>'<div class="matColumns">'+body.join('')+'</div>';
  const metric=(label,value)=>'<div><small>'+label+'</small><strong>'+value+'</strong></div>';
  const repeat=(prefix='')=>columns(...['x','y','z'].map(k=>num('N'+k,prefix+(prefix?'N':'n')+k,1,1,12,1)));
  function preview(canvas,getModel,onPick){
    const c=canvas.getContext('2d');
    let yaw=-.48,pitch=.36,zoom=1,selected=0,hits=[],drag=null,frame;
    const project=(x,y,z)=>{
      const h=x*Math.cos(yaw)-y*Math.sin(yaw),d=x*Math.sin(yaw)+y*Math.cos(yaw);
      return [h,d*Math.sin(pitch)-z*Math.cos(pitch),d*Math.cos(pitch)+z*Math.sin(pitch)];
    };
    function draw(){
      if(!canvas.isConnected)return;
      const m=getModel(),w=canvas.clientWidth,h=canvas.clientHeight,ratio=Math.min(2.5,devicePixelRatio||1);
      if(!w||!h)return;
      if(canvas.width!==Math.round(w*ratio)||canvas.height!==Math.round(h*ratio)){
        canvas.width=Math.round(w*ratio);canvas.height=Math.round(h*ratio);
      }
      c.setTransform(ratio,0,0,ratio,0,0);c.clearRect(0,0,w,h);
      const [X,Y,Z]=m.cell.map((a,i)=>a[i]),size=Math.min((w-50)/Math.hypot(X,Y),(h-48)/(Math.abs(Math.cos(pitch))*Z+Math.abs(Math.sin(pitch))*Math.hypot(X,Y)+.4))*zoom;
      const point=(x,y,z)=>{
        const [u,v,d]=project(x-X/2,y-Y/2,z-Z/2);
        return {x:w/2+u*size,y:h/2+v*size,d};
      };
      const corners=Array.from({length:8},(_,i)=>point(i&1?X:0,i&2?Y:0,i&4?Z:0));
      function line(a,b,width,shade){
        c.beginPath();c.moveTo(a.x,a.y);c.lineTo(b.x,b.y);c.lineWidth=width;c.strokeStyle=shade;c.stroke();
      }
      const dark=document.documentElement.dataset.theme==='dark';
      c.setLineDash([4,3]);
      corners.forEach((v,i)=>{for(const k of [1,2,4])if(!(i&k))line(v,corners[i+k],1,dark?'#aebed58c':'#66799470')});
      c.setLineDash([]);
      const pts=m.atoms.map((a,i)=>{
        const r=m.sites[i],lattice=r.part==='film'?m.options.filmA:m.options.a;
        const radius=lattice*(r.role==='X'?.103:r.role==='A'?.138:.118);
        return {...point(a.x,a.y,a.z),i,r:Math.max(1.7,Math.min(49,size*radius)),el:a.el};
      });
      const items=pts.concat(m.bonds.map(([a,b])=>({a:pts[a],b:pts[b],d:(pts[a].d+pts[b].d)/2-.001}))).sort((a,b)=>a.d-b.d);
      hits=[];
      for(const p of items){
        if(p.a){line(p.a,p.b,Math.max(1,Math.min(p.a.r,p.b.r)*.35),'#a4b3c5');continue}
        const {x,y,r}=p,col=color(p.el);hits.push(p);
        if(p.i===selected){
          c.beginPath();c.arc(x,y,r+3.4,0,2*Math.PI);c.strokeStyle=dark?'#82baff':'#185de4';c.lineWidth=1.8;c.stroke();
        }
        c.beginPath();c.arc(x,y,r,0,2*Math.PI);c.fillStyle=col;c.fill();
        if(r>=3){
          const g=c.createRadialGradient(x-.32*r,y-.38*r,.05*r,x-.19*r,y-.2*r,1.26*r);
          g.addColorStop(0,'#ffffff97');g.addColorStop(.45,'#ffffff10');g.addColorStop(.56,'#12214105');g.addColorStop(.96,'#12214171');
          c.fillStyle=g;c.fill();
        }
      }
      c.font='600 11px system-ui';c.textAlign='center';c.textBaseline='middle';
      [[1,0,0],[0,1,0],[0,0,1]].forEach((a,i)=>{
        const [u,v]=project(...a),x=37,y=h-38,d=(dark?['#ff9189','#74d69e','#91b8ff']:['#c4554a','#388c60','#4a72ca'])[i];
        line({x,y},{x:x+u*19,y:y+v*19},2,d);
        c.fillStyle=d;c.fillText('xyz'[i],x+u*27,y+v*27);
      });
    }
    const schedule=()=>{cancelAnimationFrame(frame);frame=requestAnimationFrame(draw)};
    const observer=new ResizeObserver(schedule);observer.observe(canvas);
    const theme=new MutationObserver(schedule);
    theme.observe(document.documentElement,{attributes:true,attributeFilter:['data-theme']});
    canvas.onpointerdown=e=>{canvas.setPointerCapture(e.pointerId);drag={x:e.clientX,y:e.clientY,yaw,pitch}};
    canvas.onpointermove=e=>{
      if(!drag)return;
      yaw=drag.yaw+(e.clientX-drag.x)*.011;
      pitch=Math.max(-Math.PI/2,Math.min(Math.PI/2,drag.pitch+(e.clientY-drag.y)*.011));schedule();
    };
    canvas.onpointerup=e=>{
      if(!drag)return;
      if(Math.hypot(e.clientX-drag.x,e.clientY-drag.y)<5){
        const r=canvas.getBoundingClientRect();
        const p=hits.slice().reverse().find(a=>Math.hypot(a.x-e.clientX+r.left,a.y-e.clientY+r.top)<Math.max(6,a.r));
        if(p)onPick(p.i);
      }
      drag=null;
    };
    canvas.onpointercancel=()=>{drag=null};
    canvas.onwheel=e=>{e.preventDefault();zoom=Math.max(.35,Math.min(8,zoom*Math.exp(-.0012*e.deltaY)));schedule()};
    return {select(i){selected=i;schedule()},view(y,p){yaw=y;pitch=p;zoom=1;schedule()},stop(){observer.disconnect();theme.disconnect();cancelAnimationFrame(frame)}};
  }
  let saved=null,active=null;
  function matchTask(options,previous){
    let cancel;
    const strain=t('Film strain x / y','薄膜ひずみ x / y');
    return TaskDesk.submit({
      title:t('Find lattice match','格子整合を探索'),name:options.film+' / '+options.preset,
      level:'('+options.orientation+') · '+options.filmA+' / '+options.a+' Å',
      stages:[t('Input','入力'),t('Match repeats','繰り返し数を探索'),t('Interface','界面')],
      compute:async report=>{
        const url=URL.createObjectURL(new Blob([M.workerSource()],{type:'text/javascript'}));
        let worker;
        try{
          worker=new Worker(url);
          return await new Promise((resolve,reject)=>{
            cancel=()=>resolve(null);
            worker.onerror=e=>reject(Error(e.message));
            worker.onmessage=({data})=>{
              if(data.building)report(t('Checking distances','距離を確認')+' · '+data.building+' '+t('sites','サイト'));
              else if(data.unmatched)reject(Error(t('No match within 2048 sites.','2048 原子以内に候補がありません。')));
              else if(data.error)reject(Error(data.error));
              else resolve(data.result);
            };
            worker.postMessage(options);
          });
        }finally{worker?.terminate();URL.revokeObjectURL(url)}
      },
      stop:()=>cancel?.(),
      summary:r=>strain+' · '+r.fit.strain.map(x=>val(x)+'%').join(' / '),
      configure:error=>open(null,{model:previous,draft:options,error}),
      present:model=>open(null,{model,matched:true})
    });
  }
  function open(input,run={}){
    let m=run.model||(input?M.build(input):saved||M.build({nx:2,ny:2,nz:2}));
    const names=list(Object.keys(M.presets)),history=[];
    active?.stop();
    show(t('Materials studio','材料設計'),'',`
      <section id="matApp" translate="no">
        <aside>
          <div id="mat-builder">
            ${columns(pick(t('Model','モデル'),'mode',{bulk:t('Bulk','バルク'),slab:t('Surface','表面'),interface:t('Interface','界面')}),
              pick(t('Plane','面方位'),'orientation',{'001':'(001)','110':'(110)','111':'(111)'}))}
            ${columns(pick(t('Crystal / substrate','結晶・基板'),'preset',names),num('a · Å','a','',2,12))}
            ${repeat()}
            <div class="matSlab">
              ${columns(pick(t('Top face','上面終端'),'termination',{}),num(t('Vacuum · Å','真空層 · Å'),'vacuum',16,0,100))}
              ${tick(t('Same terminations on both faces','上下を同じ終端にする'),'symmetric')}
            </div>
            <div class="matFilm">
              ${columns(pick(t('Film','薄膜'),'film',names),num('a · Å','filmA','',2,12))}
              ${repeat('film')}
              ${columns(pick(t('Film bottom','薄膜下面'),'filmTermination',{}),num(t('Gap · Å','界面間隔 · Å'),'gap',2.5,.5,15))}
              ${columns(num(t('Shift x · cells','x 変位 · セル'),'shiftX',0,-1,1),num(t('Shift y · cells','y 変位 · セル'),'shiftY',0,-1,1))}
              ${button('match',t('Find lattice match','格子整合を探索'))}
            </div>
          </div>
          <div class="matHelp" id="mat-help"></div>
          ${button('build',t('Rebuild crystal','結晶を再構築'),true)}
          <div class="matError" id="mat-error" role="alert"></div>
        </aside>
        <div class="matMain">
          <div class="matPlot">
            <div class="matTop"><b id="mat-title"></b>${row(button('side',t('Side','側面')),button('top',t('Top','上面')),button('iso','3D'))}</div>
            <canvas id="mat-view" aria-label="${t('Crystal preview','結晶プレビュー')}"></canvas>
            <div class="matLegend" id="mat-legend"></div>
          </div>
          <div class="matHelp">${t('Drag to rotate, scroll to zoom, select a site to edit. Dashed edges mark the unit cell.','ドラッグで回転、スクロールで拡大、原子を選んで編集。破線はセルの境界です。')}</div>
          <div class="matStats" id="mat-stats"></div>
          <div class="matHelp" id="mat-info"></div>
          <div class="matAlert" id="mat-alert" role="status"></div>
          <details id="mat-site">
            <summary id="mat-siteTitle"></summary>
            ${columns(num(t('Site #','サイト番号'),'index',1,1,M.limit,1),pick(t('Element','元素'),'element',list(M.elements)))}
            ${columns(...['x','y','z'].map(k=>num(k+' · Å',k,0,0,1000)))}
            ${row(button('apply',t('Apply site','変更を適用'),true),button('remove',t('Vacancy','空孔を作成')),button('add',t('Add atom','原子を追加')),button('undo',t('Undo','元に戻す')))}
            <div class="matError" id="mat-siteError" role="alert"></div>
          </details>
          <details><summary id="mat-planeTitle"></summary><div id="mat-planes"></div></details>
          <details id="mat-qe">
            <summary>${t('Quantum ESPRESSO settings','Quantum ESPRESSO 設定')}</summary>
            ${columns(pick(t('Task','計算'),'task',{scf:'scf',relax:'relax'}),num(t('Fixed bottom planes','下部の固定層数'),'freeze',0,0,999,1))}
            ${columns(num('ecutwfc · Ry','ecutwfc',60,5,500),num('ecutrho · Ry','ecutrho',480,20,10000))}
            ${columns(...['kx','ky','kz'].map(k=>num(k,k,1,1,48,1)))}
            ${row(tick(t('Spin–orbit coupling','スピン軌道相互作用'),'soc'),tick(t('Smearing','スメアリング'),'smearing'))}
            <div class="matHelp">${t('Supply compatible UPF files next to the input. SOC requires fully relativistic pseudopotentials. Converge the mesh, cutoffs and vacuum before production.','入力と同じ場所に互換性のある UPF を用意してください。SOC には完全相対論的な擬ポテンシャルが必要です。メッシュ、カットオフ、真空層の収束を確認してください。')}</div>
            <div id="mat-upf"></div>
          </details>
          ${row(button('cif','CIF'),button('xyz','XYZ'),button('pw','QE · .in'),button('editor',t('Copy finite cluster','有限クラスターをコピー')))}
          <div class="matHelp" id="mat-limit"></div>
          <div class="matError" id="mat-exportError" role="alert"></div>
        </div>
      </section>`,true);
    const el=key=>document.getElementById('mat-'+key),v=k=>el(k).value;
    const number=k=>el(k).valueAsNumber;
    let index=0,dirty=false;
    const view=preview(el('view'),()=>m,i=>{choose(i);el('site').open=true});
    active=view;
    // A close event from the previous dialog can arrive after this one opens.
    function onClose(){
      if(panel.open&&el('view')&&active===view)return;
      panel.removeEventListener('close',onClose);
      view.stop();
    }
    panel.addEventListener('close',onClose);
    const warn={
      overlap:t('Overlapping sites or periodic images. Resolve before export.','原子または周期像が重複しています。解消後に出力できます。'),
      close:t('Short contact below 1 Å. Check neighboring cells.','1 Å 未満の近接があります。周期像を確認してください。'),
      strain:t('Film strain exceeds 5%. Try a lattice match.','薄膜のひずみが 5% を超えます。格子整合を探索してください。'),
      vacuum:t('Vacuum below 10 Å. Check image coupling.','真空層が 10 Å 未満です。周期像の影響を確認してください。'),
      crossing:t('Substrate and film overlap along z.','基板と薄膜が z 方向で交差しています。'),
      charge:t('Nonzero formal ion sum. Check stoichiometry and compensation.','形式イオン電荷の和が非ゼロです。組成と補償を確認してください。'),
      unknownCharge:t('Site edits leave the formal ion sum unknown.','元素の変更・追加により形式電荷は未定です。'),
      polar:t('Charged planes. Consider reconstruction and dipole effects.','帯電層があります。再構成と双極子の影響を検討してください。')
    };
    function choose(i){
      index=Math.max(0,Math.min(m.atoms.length-1,i));
      const a=m.atoms[index];
      el('index').value=index+1;el('index').max=m.atoms.length;el('element').value=a.el;
      for(const k of ['x','y','z'])el(k).value=a[k];
      el('siteTitle').textContent=t('Edit site','サイト編集')+'  ·  '+a.el+' #'+(index+1);
      el('siteError').textContent='';view.select(index);
    }
    function refresh(reset){
      saved=m;
      delete el('stats').dataset.matched;
      const a=m.analysis,o=m.options,els=Object.keys(a.counts);
      el('title').textContent=a.formula+'  ·  ('+o.orientation+')';
      el('legend').innerHTML=els.map(k=>'<span><i style="background:'+color(k)+'"></i>'+k+' × '+a.counts[k]+'</span>').join('');
      const xy=arr=>arr.map(n=>val(n)+'%').join(' / ');
      const cell=m.cell.map((r,i)=>val(r[i],3)).join(' × ')+' Å';
      el('stats').innerHTML=metric(t('Sites','サイト数'),a.count)+metric(t('Plane area','面積'),val(a.area)+' Å²')+
        metric(t('Min. distance','最小距離'),val(a.nearestDistance,3)+' Å')+
        (m.pbc[2]?metric(t('Density','密度'),val(a.density)+' g/cm³'):metric(t('Vacuum','真空層'),val(a.vacuum)+' Å'))+
        (m.fit?metric(t('Mismatch x / y','不整合率 x / y'),xy(m.fit.mismatch))+metric(t('Film strain x / y','薄膜ひずみ x / y'),xy(m.fit.strain))+
          metric(t('Plane gap','層間隔'),val(a.gap)+' Å')+metric(t('Across interface','界面最小距離'),val(a.interfaceDistance)+' Å'):'');
      el('info').textContent=[cell,'PBC '+(m.pbc[2]?'xyz':'xy'),t('z image','z 周期像')+' '+val(a.zImageDistance)+' Å',
        t('Formal ion sum','形式電荷和')+' '+val(a.formalCharge)+' e',...(a.coordination?['B–X '+val(a.coordination.mean)+' '+t('mean','平均'),
          a.coordination.under+'/'+a.coordination.centers+' '+t('below six','6 配位未満')]:[])].join('  ·  ');
      el('alert').textContent=a.warnings.map(k=>warn[k]).join(' ');
      el('planeTitle').textContent=t('Planes','原子層')+'  ·  '+a.layers.length+'  ·  '+a.layers[0].label+' → '+a.layers.at(-1).label;
      el('planes').innerHTML=a.layers.map((l,i)=>'<button type="button" data-plane="'+i+'"><span>'+(i+1)+' · '+l.label+'</span><span>z '+val(l.z,3)+' Å</span><span>'+val(l.formalCharge)+' e</span></button>').join('');
      el('undo').disabled=!history.length;
      el('editor').disabled=!a.canEdit;
      el('limit').textContent=a.canEdit?t('The molecular editor receives a finite neutral cluster without periodicity.','分子エディターには周期性のない中性クラスターを渡します。'):
        t('The molecular editor accepts 1–256 H–Ar atoms only. Heavy elements stay in this workspace.','分子エディターの対象は H–Ar の 1〜256 原子です。重元素はここで編集できます。');
      for(const key of ['cif','xyz','pw'])el(key).disabled=!a.valid;
      const files=Object.fromEntries(els.map(e=>[e,el('upf-'+e)?.value||e+'.UPF']));
      el('upf').innerHTML=els.map(e=>field(e,'mat-upf-'+e,files[e])).join('');
      if(reset){
        ['kx','ky','kz'].forEach((k,i)=>el(k).value=!m.pbc[i]?1:Math.max(1,Math.ceil(24/m.cell[i][i])));
        el('kz').disabled=!m.pbc[2];el('freeze').value=0;
        el('smearing').checked=els.some(k=>['Cu','Au','Al'].includes(k));
      }
      el('freeze').max=a.layers.length-1;
      el('exportError').textContent='';
      choose(index);help();
    }
    function help(){
      el('help').textContent=dirty?t('Rebuild to apply changes. Site edits will be reset.','再構築すると条件を反映し、原子編集をリセットします。'):
        t('Ideal cubic seeds in Å. Lattice constants are editable examples.','理想立方晶の初期構造です。格子定数は変更可能な例です。');
    }
    function sync(){
      document.querySelector('#mat-builder .matSlab').hidden=v('mode')==='bulk';
      document.querySelector('#mat-builder .matFilm').hidden=v('mode')!=='interface';
      for(const [key,p] of [['termination','preset'],['filmTermination','film']]){
        const face=M.terminations(v(p),v('orientation')),old=v(key);
        el(key).innerHTML=Object.entries(face).map(([k,f])=>'<option value="'+k+'">'+k+' · '+f+'</option>').join('');
        el(key).value=old||'A';
      }
    }
    const initial=run.draft||m.options;
    for(const k of ['mode','preset','orientation','film'])el(k).value=initial[k];
    sync();
    for(const [k,value] of Object.entries(initial)){
      if(k==='symmetric')el(k).checked=value;else el(k).value=value;
    }
    function opts(){
      return Object.fromEntries(Object.keys(m.options).map(k=>[k,k==='symmetric'?el(k).checked:el(k).type==='number'?number(k):v(k)]));
    }
    function rebuild(){
      try{
        m=M.build(opts());dirty=false;index=0;history.length=0;el('error').textContent='';refresh(true);
      }catch(e){dirty=true;help();el('error').textContent=e.message}
    }
    el('builder').oninput=()=>{delete el('stats').dataset.matched;dirty=true;help()};
    el('builder').onchange=e=>{
      if(e.target===el('preset'))el('a').value=M.presets[v('preset')].a;
      if(e.target===el('film'))el('filmA').value=M.presets[v('film')].a;
      sync();if(!m.edits)rebuild();
    };
    el('build').onclick=rebuild;
    el('match').onclick=()=>matchTask(opts(),m);
    el('index').onchange=()=>choose(Math.trunc(number('index')||1)-1);
    el('planes').onclick=e=>{
      const b=e.target.closest('[data-plane]');
      if(b){choose(m.analysis.layers[Number(b.dataset.plane)].indices[0]);el('site').open=true}
    };
    function change(op){
      try{
        const next=M.edit(m,{op,index,el:v('element'),x:number('x'),y:number('y'),z:number('z')});
        history.push({m,index});if(history.length>12)history.shift();
        m=next;if(op==='add')index=m.atoms.length-1;
        refresh(false);
      }catch(e){el('siteError').textContent=e.message}
    }
    el('apply').onclick=()=>change('move');
    el('remove').onclick=()=>change('remove');
    el('add').onclick=()=>change('add');
    el('undo').onclick=()=>{if(history.length){({m,index}=history.pop());refresh(false)}};
    el('side').onclick=()=>view.view(0,0);
    el('top').onclick=()=>view.view(0,Math.PI/2);
    el('iso').onclick=()=>view.view(-.48,.36);
    el('editor').onclick=()=>{const copy=M.cluster(m);close();openMolecule(copy,{run:false})};
    el('task').onchange=()=>{el('freeze').disabled=v('task')!=='relax';if(el('freeze').disabled)el('freeze').value=0};
    el('task').onchange();
    for(const [key,format] of [['cif','cif'],['xyz','xyz'],['pw','qe']])el(key).onclick=()=>{
      try{
        const qe={task:v('task'),soc:el('soc').checked,smearing:el('smearing').checked,
          pseudo:Object.fromEntries(Object.keys(m.analysis.counts).map(e=>[e,v('upf-'+e)]))};
        for(const k of ['ecutwfc','ecutrho','kx','ky','kz','freeze'])qe[k]=number(k);
        const text=M.write(m,format,qe);el('exportError').textContent='';
        download(m.name+'.'+(format==='qe'?'in':format),text);
      }catch(e){el('exportError').textContent=e.message}
    };
    refresh(true);
    if(run.error){dirty=true;help();el('error').textContent=run.error}
    if(run.matched){
      el('stats').dataset.matched='true';
      document.dispatchEvent(new Event('aether-interface-ready'));
    }
  }
  actions.materials=()=>open();
  globalThis.openMaterial=open;
})();
