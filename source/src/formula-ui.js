'use strict';
;(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const button=(id,label,cls='btn')=>`<button type="button" class="${cls}" id="formula${id}">${label}</button>`;
  const palette={O:'#cb3639',N:'#2851d8',F:'#237748',Cl:'#18783d',S:'#956400',P:'#a7571d',B:'#a74b78',H:'#5c697d'};
  const labels={
    'A formula specifies composition only. These are suggested structures, not an exhaustive isomer list.':'分子式から結合は一意に決まりません。表示する異性体は候補の一部です。',
    'Approximate starting geometry. Check connectivity, stereochemistry, charge and spin, then optimize.':'初期構造の推定値です。結合・立体配置・電荷・スピンを確認してから最適化してください。',
    'Hydrogen completion is off. Open valences may require a different charge or spin.':'水素補完は無効です。未結合の原子価に応じて電荷とスピンを確認してください。',
    'Check the proposed spin multiplicity before calculation.':'計算前にスピン多重度を確認してください。',
    'Enter 1–256 characters.':'1～256 文字で入力してください。',
    'Enter a single expression without spaces.':'空白を含まない式を 1 つ入力してください。',
    'A repeated group may contain at most 24 copies.':'繰り返し単位は 24 回までです。',
    'An atom, branch or ring is incomplete.':'原子・分岐・環の指定を確認してください。',
    'A condensed group exceeds its valence.':'示性式の結合数が原子価を超えています。',
    'A bond must connect two atoms.':'結合には 2 つの原子が必要です。',
    'Check the branch position or nesting depth.':'分岐の位置と括弧の数を確認してください。',
    'Empty or unmatched branch.':'空の分岐または対応しない括弧があります。',
    'Unknown molecular formula. Supply an explicit structure or choose SMILES.':'未対応の分子式です。示性式か SMILES で指定してください。',
    'Hydrogen counts do not match the drawn connectivity. Specify bond orders or use SMILES.':'水素数と結合数が対応していません。結合次数を明示するか SMILES を入力してください。',
    'Separate coincident atoms in the sketch.':'重なった原子の位置をずらしてください。',
    'The sketch contains overlapping atoms. Clean up the layout and retry.':'原子が重なっています。自動整形してから再試行してください。',
    'Crowded structure. Rearrange the sketch or simplify the molecule.':'原子が密集しすぎています。配置や結合を見直してください。',
    'The sketch is limited to 48 atoms.':'作図できる原子は 48 個までです。',
    'Draw between 1 and 48 atoms before adding hydrogen.':'水素を追加する前の原子数は 1～48 にしてください。',
    'Connect all atoms into one molecule or remove isolated fragments.':'分断された構造を結合するか、孤立した原子を削除してください。'
  };
  const message=text=>t(text,labels[text]||text
    .replace(/^Too many bonds at (.+?)\. Reduce a bond order or remove a bond\.$/,'$1 の結合数が多すぎます。結合次数を減らすか、結合を削除してください。')
    .replace(/^Unsupported atom or notation near (.+?)\. Try .+$/,'$1 付近に未対応の原子または表記があります。CCO、CC(=O)O、c1ccccc1 などをお試しください。'));
  const W=720,H=414;
  const shapes={
    move:'<path d="M6 3L20 15l-7 1-4 6Z" fill="currentColor" stroke="none"/>',
    erase:'<path d="m4 14 10-11 7 6L11 20H8Zm4-4 7 6M10 20h11"/>',
    1:'<path d="M3 18 21 6"/>',2:'<path d="M3 16 19 5M5 20 21 9"/>',3:'<path d="M2 14 17 4M4 17 19 7M6 20 21 10"/>',
    up:'<path d="M3 19 18 3 22 10Z" fill="currentColor" stroke="none"/>',
    down:'<path d="M4 18l.5.6M7 15l1.4 2M10 12l2 3M13 9l3 4M16 6l3.6 5M19 3l4 6"/>',
    either:'<path d="M2 15q1-8 4-3t4-3 4-3 4-3" transform="translate(1 3)"/>',
    arrow:'<path d="M2 12h20m-6-5 6 5-6 5"/>',equilibrium:'<path d="M2 9h19l-5-4M22 15H3l5 4"/>',
    atom:'<path d="M5 19 11 5h2l6 14m-12-4h10"/>',plus:'<path d="M5 12h14M12 5v14"/>'
  };
  for(const k of [3,4,5,6,7,8,'Ph']){
    const size=k==='Ph'?6:k,q=Array.from({length:size},(_,i)=>{const a=(i*2+(size%2?0:1))*Math.PI/size;return (12+10*Math.sin(a))+','+(12-10*Math.cos(a))});
    shapes[k==='Ph'?k:'r'+k]='<polygon points="'+q.join(' ')+'"/>'+(k==='Ph'?'<path d="M8.6 6h6.8m3 5.3-3.4 6M9 17.3l-3.4-6"/>':'');
  }
  const icon=k=>shapes[k]?'<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round">'+shapes[k]+'</svg>':k;
  const tools=[['move','Select & move · V'],['erase','Eraser · E'],['1','Single · 1'],['2','Double · 2'],['3','Triple · 3'],['either','Wavy bond'],['up','Solid wedge'],['down','Hashed wedge'],['Ph','Benzene'],['r6','Cyclohexane'],['r5','Cyclopentane'],['r4','Cyclobutane'],['r3','Cyclopropane'],['r7','Cycloheptane'],['+','Positive charge'],['−','Negative charge'],['arrow','Reaction arrow'],['equilibrium','Equilibrium'],['plus','Plus sign'],['T','Annotation'],['atom','Replace atom · A'],['¹³C','Isotope']];
  actions.formula=function(){
    const btn=(k,s)=>button(k,s,'skBtn');
    show(t('Structure editor','構造式エディター'),'',
      '<div class="formulaWorkbench"><div class="formulaEntry">'+
      field('SMILES / '+t('formula','化学式'),'formulaText','CC(=O)Oc1ccccc1C(=O)O','text','maxlength="256" autocomplete="off" spellcheck="false"')+
      select(t('Notation','入力形式'),'formulaMode',{auto:t('Auto','自動'),formula:t('Formula','分子式'),smiles:'SMILES'})+
      button('Parse',t('Draw','描画'),'btn')+
      '<div id="formulaCandidates">'+select(t('Isomer','異性体'),'formulaIsomer',{})+'</div>'+
      '<div class="skFiles">'+btn('Import',t('Open…','開く…'))+btn('Current',t('From 3D','3Dから'))+
      '<input id="formulaFile" type="file" accept=".mol,.json,.sdf" hidden></div></div>'+
      '<div class="skTop"><div id="formulaElements">'+Formula.elements.map(el=>'<button data-formula-element="'+el+'">'+el+'</button>').join('')+'</div>'+
      '<div class="skActions">'+btn('Undo','↶')+btn('Redo','↷')+btn('Clear',t('Clear','消去'))+btn('Layout',t('Clean up','自動整形'))+btn('Fit',t('Fit','全体'))+'</div></div>'+
      '<div class="formulaPanes"><div id="formulaTools" class="formulaTools">'+tools.map(([k,label])=>'<button type="button" data-formula-tool="'+k+'" aria-label="'+label+'" title="'+label+'">'+icon(k)+'</button>').join('')+'</div>'+
      '<div class="formulaStage"><svg id="formulaCanvas" viewBox="0 0 '+W+' '+H+'" tabindex="0" role="application" aria-label="'+t('Editable chemical structure','構造式の編集')+'"></svg>'+
      '<div class="skViewport">'+btn('Minus','−')+btn('Zoom','100%')+btn('Plus','+')+'</div></div>'+
      '<aside class="skAside"><div class="formulaPreview"><canvas id="formulaPreview"></canvas><span>3D</span></div>'+
      '<strong id="formulaComposition"></strong>'+
      '<div class="skSetting">'+select(t('Drawing style','表記'),'formulaStyle',{skeleton:t('Skeletal','骨格式'),color:t('Element colors','元素色'),explicit:t('Show carbons','炭素を表示')})+
      '<label><input type="checkbox" id="formulaHydrogen" checked>'+t('Complete H','水素を補完')+'</label>'+
      '<label><input type="checkbox" id="formulaNumbers">'+t('Atom numbers','原子番号')+'</label></div>'+
      '<div class="skNote" hidden id="formulaNoteBox">'+field(t('Label / mass number','文字・質量数'),'formulaNote','')+'</div>'+
      '<div id="formulaExamples">'+['C₂H₆O','C₆H₆','CH₃COOH','CC(=O)N'].map(x=>'<button data-example="'+x+'">'+x+'</button>').join('')+'</div></aside></div>'+
      '<div class="skInfo"><span id="formulaHint"></span><span id="formulaWarning" role="status"></span></div>'+
      '<div class="formulaFooter">'+btn('Save',t('Save drawing','作図を保存'))+btn('MOL','MOL')+btn('Smiles','SMILES')+btn('SVG','SVG')+btn('PNG','PNG')+btn('Copy',t('Copy image','画像をコピー'))+btn('XYZ','XYZ')+
      button('Apply',t('Open in 3D','3D で開く'),'btn primary')+'</div></div>',true);
    panel.classList.add('formulaPanel');
    const svg=$('#formulaCanvas'),warning=$('#formulaWarning'),source=$('#formulaText'),isomer=$('#formulaIsomer');
    const preview=Renderer.create($('#formulaPreview'),null,()=>{},()=>{});
    clearPlayback=()=>{preview.dispose();panel.classList.remove('formulaPanel')};
    let graph={atoms:[],links:[],notes:[]},result=null,tool='1',element='C',chosen=-1,drag=null,zoom=1,cx=W/2,cy=H/2;
    const history=[],future=[];
    const $f=k=>document.getElementById('formula'+k);
    const drawing=()=>({color:$f('Style').value==='color',explicit:$f('Style').value==='explicit',numbers:$f('Numbers').checked,hydrogen:$f('Hydrogen').checked});
    const sketchKey='aether:drawing-v1';
    function viewport(){
      svg.setAttribute('viewBox',[cx-W/zoom/2,cy-H/zoom/2,W/zoom,H/zoom].join(' '));
      $f('Zoom').textContent=Math.round(zoom*100)+'%';
    }
    function frame(){
      const [a,b,w,h]=Drawing.bbox(graph);cx=a+w/2;cy=b+h/2;zoom=Math.min(1.5,W/w,H/h);viewport();
    }
    function fail(e){
      warning.classList.add('error');warning.textContent=message(e.message);
      result=null;$f('Apply').disabled=$f('XYZ').disabled=true;
      $f('Composition').textContent='—';$f('Preview').style.visibility='hidden';
    }
    function fit(m){
      const xs=m.atoms.map(a=>a.x),ys=m.atoms.map(a=>a.y);
      if(!xs.length)return m;
      const a=Math.min(...xs),b=Math.max(...xs),c=Math.min(...ys),d=Math.max(...ys);
      const scale=Math.min(80/Drawing.baseLength(m),(W-120)/(b-a||1),(H-96)/(d-c||1));
      for(const p of m.atoms){p.x=W/2+(p.x-(a+b)/2)*scale;p.y=H/2+(p.y-(c+d)/2)*scale}
      return m;
    }
    function remember(){
      history.push(structuredClone(graph));if(history.length>100)history.shift();future.length=0;
    }
    function changed(){
      graph={atoms:graph.atoms,links:graph.links,notes:graph.notes||[],name:'Sketch',sourceType:'sketch'};
      source.value='';$f('Candidates').hidden=true;render();
    }
    function setGraph(next){
      graph=next;chosen=-1;graph.notes??=[];
      isomer.innerHTML=(graph.candidates||[]).map((c,i)=>opt(i,c.name)).join('');
      $f('Candidates').hidden=!(graph.candidates?.length>1);isomer.value=graph.isomer||0;
      cx=W/2;cy=H/2;zoom=1;viewport();render();
    }
    function parse(i=0,keep=true){
      try{const next=fit(Formula.parse({text:source.value,mode:$f('Mode').value,isomer:i}));if(keep)remember();setGraph(next)}
      catch(e){fail(e)}
    }
    function draw(){
      svg.innerHTML=Drawing.art(graph,{...drawing(),interactive:true,chosen})+'<line id="formulaGhost" stroke="#205edb" stroke-width="2" pointer-events="none" visibility="hidden"/>';
    }
    function render(){
      draw();toolbar();
      const empty=!graph.atoms.length;
      $f('Undo').disabled=!history.length;$f('Redo').disabled=!future.length;$f('Layout').disabled=empty;
      $f('MOL').disabled=empty;$f('SVG').disabled=$f('PNG').disabled=$f('Copy').disabled=empty&&!graph.notes.length;
      try{sessionStorage.setItem(sketchKey,JSON.stringify({graph,text:source.value,mode:$f('Mode').value}))}catch{}
      warning.textContent='';warning.classList.remove('error');
      try{
        if(empty)throw Error(t('Start with a bond or a ring.','結合または環から描き始めてください。'));
        if(graph.links.some(b=>b[3]))throw Error(t('Stereo bonds preserved in MOL and drawing. 3D stereochemistry unavailable.','立体結合は MOL と作図に保持します。立体指定を含む3D変換は未対応です。'));
        result=Formula.to3D(graph,{addHydrogens:$f('Hydrogen').checked});
        preview.load(result,false);$f('Preview').style.visibility='visible';
        $f('Composition').textContent=Molecule.formula(result.atoms)+'  ·  '+result.atoms.length+t(' atoms',' 原子')+(result.charge?'  ·  q = '+result.charge:'');
        warning.textContent=result.multiplicity!==1?'Spin '+result.multiplicity+' · '+t('Verify before computing','計算前に確認'):'';
        $f('Apply').disabled=$f('XYZ').disabled=false;
      }catch(e){fail(e)}
    }
    function toolbar(){
      for(const b of $$('#formulaTools button'))b.setAttribute('aria-pressed',String(b.dataset.formulaTool===tool));
      for(const b of $$('#formulaElements button'))b.setAttribute('aria-pressed',String(b.dataset.formulaElement===element));
      $f('NoteBox').hidden=!['T','¹³C'].includes(tool);
      $f('Hint').textContent=tool==='Ph'||tool.startsWith('r')?t('Click the page, a vertex or a bond to add a ring.','空白・頂点・結合のクリックで環を追加。'):
        tool==='T'||tool==='¹³C'?t('Enter the value at right and click to place.','右欄に入力し、配置位置をクリック。'):
        tool==='move'?t('Drag an atom or a label. Shift-drag moves a fragment.','原子・文字をドラッグ。Shift で分子全体の移動。'):
        t('Drag to draw   ·   Alt for free angles   ·   Space to pan','ドラッグで作図　 Alt で角度を自由に　 Space で移動');
    }
    const chooseTool=k=>{chosen=-1;tool=k;toolbar();draw();if(['T','¹³C'].includes(k)){if(k==='¹³C')$f('Note').value='13';$f('Note').select()}};
    $f('Tools').onclick=e=>{const b=e.target.closest('[data-formula-tool]');if(b)chooseTool(b.dataset.formulaTool)};
    $f('Elements').onclick=e=>{
      if(!e.target.dataset.formulaElement)return;
      element=e.target.dataset.formulaElement;
      if(!['1','2','3','up','down','either','atom'].includes(tool))tool='atom';
      toolbar();
    };
    let space=false;
    const point=e=>{const {x,y}=new DOMPoint(e.clientX,e.clientY).matrixTransform(svg.getScreenCTM().inverse());return {x,y}};
    function nearest(p){
      let d=Math.min(18/Math.sqrt(zoom),Drawing.baseLength(graph)*.36),id=-1;
      graph.atoms.forEach((a,i)=>{const r=Math.hypot(p.x-a.x,p.y-a.y);if(r<d){d=r;id=i}});return id;
    }
    function removeNode(i){Builder.remove(graph,[i]);chosen=-1}
    function connect(i,j){
      Builder.bond(graph,i,j,Number(tool)||1);
      if(['up','down','either'].includes(tool))graph.links.at(-1).push(tool);
    }
    function snap(a,p,free){
      const target=nearest(p);if(target>=0)return graph.atoms[target];
      if(free||['arrow','equilibrium'].includes(tool))return p;
      const angle=Math.round(Math.atan2(p.y-a.y,p.x-a.x)*6/Math.PI)*Math.PI/6,r=Drawing.baseLength(graph);
      return {x:a.x+Math.cos(angle)*r,y:a.y+Math.sin(angle)*r};
    }
    svg.onpointerdown=e=>{
      if((e.button!==0&&e.button!==1)||drag)return;
      e.preventDefault();svg.focus({preventScroll:true});
      const p=point(e),node=nearest(p),link=e.target.closest('[data-link]'),note=e.target.closest('[data-note]');
      const edge=link?+link.dataset.link:-1;
      if(space||e.button===1){drag={id:e.pointerId,pan:true,p};svg.setPointerCapture(e.pointerId);return}
      if(tool==='erase'){
        if(node<0&&!link&&!note)return;
        remember();
        if(note)graph.notes.splice(+note.dataset.note,1);else if(node>=0)removeNode(node);else graph.links.splice(edge,1);
        changed();return;
      }
      if(['T','plus'].includes(tool)){
        const text=$f('Note').value.trim().slice(0,160);
        if(tool==='T'&&!text)return $f('Note').focus();
        remember();graph.notes.push({...p,x2:p.x,y2:p.y,kind:tool==='T'?'text':'plus',text});changed();return;
      }
      if(['atom','+','−','¹³C'].includes(tool)){
        if(node<0)return;
        remember();const a=graph.atoms[node];
        if(tool==='atom')a.el=element;
        else if(tool==='¹³C'){
          const n=Number($f('Note').value);if(Number.isInteger(n)&&n>=0&&n<400)a.isotope=n;
        }else a.charge=Math.min(3,Math.max(-3,(a.charge||0)+(tool==='+'?1:-1)));
        chosen=node;changed();return;
      }
      if(tool==='Ph'||tool.startsWith('r')){
        if(graph.atoms.length>504)return;
        try{
          const g=Drawing.ring(structuredClone(graph),tool==='Ph'?6:+tool.slice(1),tool==='Ph',p,node,node<0?edge:-1);
          Drawing.checked(g);remember();graph=g;chosen=-1;changed();
        }catch(err){notify(err.message)}
        return;
      }
      if(tool==='move'&&node<0&&!note)return;
      if(node<0&&link&&!['move','arrow','equilibrium'].includes(tool)){
        remember();const [a,b,,s]=graph.links[edge];if(s&&s===tool)connect(b,a);else connect(a,b);
        chosen=-1;changed();return;
      }
      const ids=new Set(node<0?[]:[node]);
      if(e.shiftKey&&tool==='move')for(const i of ids)for(const [a,b] of graph.links)if(i===a||i===b)ids.add(i===a?b:a);
      drag={p,node,id:e.pointerId,ids,note:note?+note.dataset.note:-1,before:structuredClone(graph)};
      svg.setPointerCapture(e.pointerId);
    };
    function move(p){
      const dx=p.x-drag.p.x,dy=p.y-drag.p.y,old=drag.before;
      if(drag.note>=0){const a=old.notes[drag.note];graph.notes[drag.note]={...a,x:a.x+dx,y:a.y+dy,x2:a.x2+dx,y2:a.y2+dy}}
      else for(const i of drag.ids){graph.atoms[i].x=old.atoms[i].x+dx;graph.atoms[i].y=old.atoms[i].y+dy}
      draw();
    }
    svg.onpointermove=e=>{
      if(drag?.id!==e.pointerId)return;
      const p=point(e);
      if(drag.pan){cx+=drag.p.x-p.x;cy+=drag.p.y-p.y;viewport();return}
      if(tool==='move'){move(p);return}
      const a=drag.node>=0?graph.atoms[drag.node]:drag.p,b=snap(a,p,e.altKey);
      for(const [k,v] of Object.entries({x1:a.x,y1:a.y,x2:b.x,y2:b.y,visibility:'visible'}))$f('Ghost').setAttribute(k,v);
    };
    svg.onpointercancel=()=>{if(drag?.before)graph=drag.before;drag=null;draw()};
    svg.onpointerup=e=>{
      if(drag?.id!==e.pointerId)return;
      if(drag.pan){drag=null;return}
      const {node,p,before}=drag,q=point(e);
      if(tool==='move'){
        move(q);history.push(before);future.length=0;drag=null;chosen=node;changed();return;
      }
      drag=null;
      const moved=Math.hypot(p.x-q.x,p.y-q.y)>8/zoom,target=nearest(q);
      if(['arrow','equilibrium'].includes(tool)){
        remember();graph.notes.push({...p,x2:moved?q.x:p.x+95,y2:moved?q.y:p.y,kind:tool,text:''});changed();return;
      }
      if(!moved&&node>=0&&(chosen===node||chosen<0)){chosen=chosen===node?-1:node;draw();return}
      if(moved&&node>=0&&node===target||graph.atoms.length>=511){draw();return}
      remember();
      const push=p=>graph.atoms.push({el:element,x:p.x,y:p.y})-1;
      let i=node<0?push(p):node;
      if(moved){
        const pos=snap(graph.atoms[i],q,e.altKey),near=nearest(pos),j=target>=0?target:near>=0?near:push(pos);
        if(i!==j)connect(i,j);chosen=j;
      }else{
        if(chosen>=0&&chosen!==i)connect(chosen,i);
        chosen=i;
      }
      changed();
    };
    function undo(from,to){
      if(!from.length)return;
      to.push(structuredClone(graph));setGraph(from.pop());
    }
    $f('Undo').onclick=()=>undo(history,future);$f('Redo').onclick=()=>undo(future,history);
    svg.onpaste=e=>{
      const s=e.clipboardData?.getData('text/plain')?.trimEnd();
      if(!s||s.length>1048576)return;
      e.preventDefault();
      try{
        if(s.includes('V2000')){const g=fit(Drawing.readMol(s));remember();source.value='';setGraph(g)}
        else if(s.length<=256){source.value=s;$f('Mode').value='auto';parse()}
      }catch(err){notify(message(err.message))}
    };
    svg.onkeydown=e=>{
      if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==='c'){e.preventDefault();png(true);return}
      if(['Backspace','Delete'].includes(e.key)&&chosen>=0){e.preventDefault();remember();removeNode(chosen);changed();return}
      if(e.ctrlKey||e.metaKey){if(e.key.toLowerCase()==='z'){e.preventDefault();e.shiftKey?undo(future,history):undo(history,future)}return}
      if(e.key==='Escape'){e.preventDefault();chosen=-1;draw();return}
      if(e.key===' '){e.preventDefault();space=true;return}
      const key=e.key.toUpperCase();
      if(['1','2','3','A','V','E'].includes(key))chooseTool(({V:'move',E:'erase',A:'atom'})[key]||key);
      else if(Formula.elements.includes(key)){
        element=key;if(chosen>=0){remember();graph.atoms[chosen].el=element;changed()}toolbar();
      }
    };
    svg.onkeyup=e=>{if(e.key===' ')space=false};svg.onblur=()=>{space=false};
    const zoomBy=f=>{zoom=Math.max(.18,Math.min(6,zoom*f));viewport()};
    svg.addEventListener('wheel',e=>{e.preventDefault();zoomBy(e.deltaY<0?1.12:1/1.12)},{passive:false});
    $f('Minus').onclick=()=>zoomBy(.8);$f('Plus').onclick=()=>zoomBy(1.25);$f('Fit').onclick=frame;
    $f('Zoom').onclick=()=>{zoom=1;cx=W/2;cy=H/2;viewport()};
    $f('Clear').onclick=()=>{remember();setGraph({atoms:[],links:[]});source.value='';element='C';chooseTool('1')};
    $f('Layout').onclick=()=>{
      try{const clean=fit(Formula.layout(graph));remember();setGraph(clean)}catch(e){notify(message(e.message))}
    };
    $f('Import').onclick=()=>$f('File').click();
    $f('File').onchange=async()=>{
      const f=$f('File').files[0];$f('File').value='';if(!f)return;
      try{
        if(f.size>1024*1024)throw Error('1 MiB limit');
        const text=await f.text(),g=/\.json$/i.test(f.name)?Drawing.checked(JSON.parse(text).graph):fit(Drawing.readMol(text));
        remember();source.value='';setGraph({atoms:g.atoms,links:g.links,notes:g.notes||[],name:'Sketch'});frame();
      }catch(e){notify(message(e.message))}
    };
    $f('Save').onclick=()=>download('structure.aether-draw.json',JSON.stringify({format:'aether.draw.v1',graph},null,2),'application/json');
    $f('SVG').onclick=()=>download('structure.svg',Drawing.svg(graph,drawing()),'image/svg+xml');
    $f('Smiles').onclick=()=>{try{const s=Drawing.smiles(graph);source.value=s;$f('Mode').value='smiles';source.select();download('structure.smi',s+'\n')}catch(e){notify(e.message)}};
    $f('MOL').onclick=()=>{try{download('structure.mol',Drawing.mol(graph),'chemical/x-mdl-molfile')}catch(e){notify(e.message)}};
    const png=async copy=>{
      const url=URL.createObjectURL(new Blob([Drawing.svg(graph,drawing())],{type:'image/svg+xml'}));
      try{
        const img=new Image();img.src=url;await img.decode();const c=document.createElement('canvas'),scale=4096/Math.max(img.width,img.height);
        c.width=Math.max(1,Math.round(img.width*scale));c.height=Math.max(1,Math.round(img.height*scale));
        c.getContext('2d').drawImage(img,0,0,c.width,c.height);
        const blob=await new Promise(resolve=>c.toBlob(resolve));
        if(copy){await navigator.clipboard.write([new ClipboardItem({'image/png':blob})]);notify(t('Copied','コピーしました'))}
        else download('structure.png',blob);
      }catch(e){notify(e.message)}finally{URL.revokeObjectURL(url)}
    };
    $f('PNG').onclick=()=>png(false);$f('Copy').onclick=()=>png(true);
    $f('Style').onchange=$f('Numbers').onchange=draw;
    $f('Undo').title='Undo · Ctrl Z';$f('Redo').title='Redo · Ctrl Shift Z';
    $('#formulaCurrent').onclick=()=>{
      try{
        const m=Builder.prepare(state.m);
        if(state.m.charge)throw Error(t('Assign the formal charges manually in a new drawing.','荷電分子は新規作図で各原子の形式電荷を入力してください。'));
        if(m.atoms.some(a=>a.el!=='H'))Builder.remove(m,m.atoms.flatMap((a,i)=>a.el==='H'?[i]:[]));
        const next=fit(Formula.layout({name:m.name,atoms:m.atoms,links:m.links}));
        remember();source.value='';setGraph(next);
      }catch(e){notify(message(e.message))}
    };
    $('#formulaParse').onclick=()=>parse();
    source.oninput=$('#formulaMode').onchange=()=>{
      $('#formulaCandidates').hidden=true;
      fail(Error(t('Select Draw or press Enter to use the new expression.','描画ボタンまたは Enter キーで新しい式を反映します。')));
      warning.classList.remove('error');
    };
    source.onkeydown=e=>{if(e.key==='Enter'){e.preventDefault();parse()}};
    isomer.onchange=()=>parse(+isomer.value);
    $('#formulaHydrogen').onchange=render;
    $('#formulaExamples').onclick=e=>{
      if(!e.target.dataset.example)return;
      source.value=e.target.dataset.example;$('#formulaMode').value='auto';parse();
    };
    $('#formulaXYZ').onclick=()=>{if(result)download(result.name+'.xyz',result.xyz)};
    $('#formulaApply').onclick=()=>{
      if(!result)return;
      const {name,atoms,links,charge,multiplicity}=result;
      close();openMolecule({name,atoms,links,charge,multiplicity},{method:multiplicity===1?'rhf':'uhf',run:false});
    };
    try{
      const last=JSON.parse(sessionStorage.getItem(sketchKey));
      if(!last)throw Error();
      source.value=last.text;$f('Mode').value=last.mode;setGraph(Drawing.checked(last.graph));
    }catch{toolbar();parse(0,false)}
  };
})();
