;(()=>{
'use strict';
const t=(a,b)=>globalThis.interfaceLanguage==='ja'?b:a,$b=k=>document.getElementById('bg'+k);
const crystals={C:['C','C',3.567],Si:['Si','Si',5.431],Ge:['Ge','Ge',5.658],SiC:['Si','C',4.36],BN:['B','N',3.615],GaAs:['Ga','As',5.653],LiH:['Li','H',4.08,1],NaCl:['Na','Cl',5.64,1],MgO:['Mg','O',4.21,1]};
function combo(label,id,value,items){
 return field(label,id,value,'text','list="'+id+'List" autocomplete="off"')+'<datalist id="'+id+'List">'+items.map(n=>'<option value="'+esc(n)+'"></option>').join('')+'</datalist>';
}
function preset(el){
  const [a,b,size,salt]=crystals[el],u=size/2;
  return {kind:'bands',atoms:[{el:a,x:0,y:0,z:0},salt?{el:b,x:u,y:0,z:0}:{el:b,x:u/2,y:u/2,z:u/2}],cell:[[0,u,u],[u,0,u],[u,u,0]],basis:'gth-szv',pseudo:'gth-pade',xc:'lda,vwn',mesh:[2,2,2],
   path:[{label:'L',k:[.5,.5,.5]},{label:'Γ',k:[0,0,0]},{label:'X',k:[.5,0,.5]}],pathSteps:4,pdos:true,precision:1e-5,cores:2,memoryMB:1024,maxCycles:40,maxSeconds:600};
}
const btn=(k,label,cls='')=>'<button class="btn '+cls+'" id="bg'+k+'">'+label+'</button>';
const save=(name,r)=>download(name+'.json',JSON.stringify(r,null,2),'application/json');
function fermi(canvas,tri){
  let a=.62,b=.42,drag;
  const g=canvas.getContext('2d'),size=tri.reduce((s,z)=>Math.max(s,...z.map(p=>Math.hypot(...p))),.01);
  function paint(){
    const ca=Math.cos(a),sa=Math.sin(a),cb=Math.cos(b),sb=Math.sin(b);
    const mats=tri.map(t=>t.map(([x,y,z])=>{const h=z*ca-x*sa;return [x*ca+z*sa,y*cb-h*sb,y*sb+h*cb]}));
    const sum=t=>t[0][2]+t[1][2]+t[2][2];mats.sort((x,y)=>sum(x)-sum(y));
    g.fillStyle='#f0f3f7';g.fillRect(0,0,900,640);
    for(const t of mats){
      const [m,n,o]=t,v=n.map((x,i)=>x-m[i]),w=o.map((x,i)=>x-m[i]);
      const r=v.map((_,i)=>v[(i+1)%3]*w[(i+2)%3]-w[(i+1)%3]*v[(i+2)%3]);
      const intensity=Math.abs((r[0]*.36+r[1]*.45+r[2]*.8)/(Math.hypot(...r)||1));
      g.fillStyle='hsl('+(211-28*intensity)+' 68% '+(29+41*intensity)+'%)';g.strokeStyle=g.fillStyle;g.beginPath();
      for(const [x,y] of t)g.lineTo(450+x/size*295,320-y/size*295);g.closePath();g.fill();g.stroke();
    }
  }
  canvas.onpointerdown=e=>{drag=[e.clientX,e.clientY,a,b];canvas.setPointerCapture(e.pointerId)};
  canvas.onpointermove=e=>{if(drag){a=drag[2]+(e.clientX-drag[0])*.012;b=drag[3]+(e.clientY-drag[1])*.012;paint()}};
  canvas.onlostpointercapture=canvas.onpointerup=canvas.onpointercancel=()=>{drag=null};paint();
}
function results(r){
  const box=$b('Result'),job=r.settings,tools=CrystalAnalysis;
  tools.grid(r);
  const energy=v=>Number(v).toFixed(4)+' eV',xy=k=>'['+k.map(v=>Number(v.toFixed(4))).join(', ')+']';
  const type=r.metallic?t('Overlap or unresolved gap','バンド重なり・分解能以下'):r.indirect?t('Indirect','間接'):t('Direct','直接');
  const mass=Math.abs(r.meshGapEV-r.gapEV)<1e-5?tools.masses({...r,...meshEdges(r)},job.cell):null;
  const axis=x=>x.axisMassMe?x.axisMassMe.map(a=>a?.toFixed(3)??'—').join(' / '):x.status;
  box.innerHTML='<h3>'+type+' · '+energy(r.gapEV)+'</h3><p>'+esc(r.xc)+' · '+esc(r.basis)+' · '+r.mesh.join(' × ')+'</p>'+
    '<p>VBM '+xy(r.vbmK)+'<br>CBM '+xy(r.cbmK)+'</p><p>'+t('Direct','直接')+' '+energy(r.directGapEV)+' · '+t('SCF mesh only','SCF格子のみ')+' '+energy(r.meshGapEV)+'</p>'+
    select(t('Plot','表示'),'bgPlot',{bands:t('Bands','バンド図'),dos:'DOS / PDOS',fs:t('Fermi surface · 3D','フェルミ面 · 3D')})+
    '<div id="bgGraph"></div><div class="qsBar">'+btn('JSON','JSON')+btn('CSV','CSV')+btn('SVG','SVG')+btn('PNG','PNG')+(r.mesh.every(x=>x>=3)?btn('Transport',t('Transport…','輸送…')):'')+'</div>'+
    '<p>'+t('Mesh effective masses · x / y / z in mₑ','格子上の有効質量 · x / y / z、単位 mₑ')+'<br>'+(mass?'e⁻ '+axis(mass.electron)+'<br>h⁺ '+axis(mass.hole):t('Need a gapped system, mesh extrema and at least 3 samples per axis.','ギャップのある系でバンド端を含む各軸3点以上の格子が必要です。'))+'</p>'+
    '<p>'+t('Sampled Kohn–Sham edges. Check path and mesh convergence. Optical selection rules are not evaluated.','標本点の Kohn–Sham バンド端です。経路と格子を収束させてください。光学選択則は未評価です。')+'</p>'+
    r.warnings.map(x=>'<p>'+esc(x)+'</p>').join('');
  const graph=$b('Graph'),ef=r.fermiEV;
  if($b('Transport'))$b('Transport').onclick=()=>actions.crystalStudy(r);
  $b('JSON').onclick=()=>save('aether-bands',{...r,meshMasses:mass});
  function render(){
    const kind=$b('Plot').value;
    graph.replaceChildren();let svg='',csv=[];
    $b('PNG').hidden=true;
    $b('SVG').hidden=$b('CSV').hidden=kind==='fs';
    if(kind==='fs'){
      const tri=tools.surface(r,job.cell);
      if(!tri.length){graph.textContent=t('No mesh crossings at the estimated Fermi energy.','推定フェルミ準位を横切る面が格子上にありません。');return}
      graph.innerHTML='<canvas width="900" height="640" style="width:100%;touch-action:none"></canvas><p>'+t('Drag to rotate. Linear tetrahedra on the reciprocal cell, nominal filling.','ドラッグで回転。逆格子セルを線形四面体補間した公称占有数での面です。')+'</p>';
      fermi(graph.firstChild,tri);
      $b('PNG').hidden=false;
      $b('PNG').onclick=()=>graph.firstChild.toBlob(blob=>{if(blob)download('fermi.png',blob)});
      return;
    }
    const display=(target,options)=>{
      svg=AetherPlot.svg(options);
      target.innerHTML=svg.replace('<svg ','<svg style="width:100%;height:auto" ');
      $b('PNG').hidden=false;
      $b('PNG').onclick=()=>AetherPlot.downloadPNG(svg,kind+'.png').catch(e=>notify(e.message));
    };
    if(kind==='dos'){
      const d=tools.dos(r),n=d.values[0].length-2;
      const inputs=job.atoms.slice(0,n).map((a,i)=>[i+2,a.el+' #'+(i+1)]);
      graph.innerHTML=select(t('Projection','射影'),'bgSite',Object.fromEntries(inputs.length?inputs:[[0,'DOS']]))+'<div id="bgDOS"></div><p>DOS · '+t('blue','青')+'　PDOS · '+t('pink','桃')+'　σ = 0.12 eV</p>';
      function update(){
        const z=+$b('Site').value,v=d.values.filter(a=>Math.abs(a[0]-ef)<=15);
        const lines=[[v.map(a=>[a[0]-ef,a[1]]),'#175be3']];if(z)lines.push([v.map(a=>[a[0]-ef,a[z]]),'#cf247d']);
        display($b('DOS'),{xLabel:'E − E_F (eV)',yLabel:'Density of states (states eV⁻¹)',xRange:[-15,15],guideX:0,
          series:lines.map(([points,color],i)=>AetherPlot.pairs(points,{color,label:i?'PDOS · '+inputs[z-2][1]:'DOS'}))});
      }
      $b('Site').onchange=update;update();
      csv=[['energy_eV','DOS',...inputs.map(x=>x[1])],...d.values];
    }else{
      const path=r.path.length?r.path:r.points;
      const x=path.map((p,i)=>p.distance??i),lines=path[0].energiesEV.map((_,i)=>[path.map((p,j)=>[x[j],p.energiesEV[i]-ef]),i<r.edgeIndex?'#1957c2':'#cf247d']);
      csv=[['kx','ky','kz','distance',...lines.map((_,i)=>'E'+(i+1)+'_eV')],...path.map((p,i)=>[...p.k,p.distance??'',...p.energiesEV])];
      if(r.path.length>1&&x.at(-1)>0){
        display(graph,{xLabel:'Wave vector',yLabel:'E − E_F (eV)',xRange:[0,x.at(-1)],yRange:[-12,12],guideY:0,
          xTicks:path.flatMap((p,i)=>p.label?[[x[i],p.label]]:[]),series:lines.map(([points,color])=>AetherPlot.pairs(points,{color}))});
      }else graph.textContent=t('Enter a reciprocal path to draw bands. The mesh remains available in CSV.','逆格子経路を指定するとバンド図を描けます。格子値は CSV で保存できます。');
      $b('SVG').hidden=!svg;
    }
    $b('CSV').onclick=()=>download(kind+'.csv',csv.map(a=>a.join(',')).join('\r\n'),'text/csv');
    $b('SVG').onclick=()=>download(kind+'.svg',svg,'image/svg+xml');
  }
  $b('Plot').onchange=render;render();
}
function meshEdges(r){
  const i=r.edgeIndex,points=r.points;
  const top=points.reduce((a,b)=>a.energiesEV[i-1]>b.energiesEV[i-1]?a:b);
  const bottom=points.reduce((a,b)=>a.energiesEV[i]<b.energiesEV[i]?a:b);
  return {vbmK:top.k,cbmK:bottom.k};
}
actions.bandGap=(_event,saved)=>{
  show(t('Crystal band gap','結晶バンドギャップ'),'',`<section class="qSpec" translate="no"><fieldset id="bgControls">
    ${combo(t('Crystal · formula, name or custom cell','結晶 · 組成式・名前・任意のセル'),'bgCrystal','C',[...Object.keys(crystals),'current','custom'])}
    <div class="qsPair">${combo('XC · LibXC','bgXC','lda,vwn',['lda,vwn','pbe','pbesol','blyp','pbe0','b3lyp','hse06','scan','r2scan','0.5*PBE+0.5*BLYP'])}${combo(t('Basis','基底'),'bgBasis','gth-szv',['gth-szv','gth-dzv','gth-dzvp','gth-tzvp','gth-tzv2p','gth-qzv2p','gth-qzv3p','gth-aug-dzvp','gth-dzvp-molopt','gth-tzv2p-molopt','gth-cc-dzvp'])}</div>
    <div class="qsPair">${combo(t('Pseudopotential','擬ポテンシャル'),'bgPseudo','gth-pade',['gth-pade','gth-pbe','gth-pbesol','gth-blyp','gth-bp','gth-hcth120','gth-hcth407','gth-olyp','gth-lda'])}${select(t('Coordinates','座標形式'),'bgCoords',{cart:t('Cartesian · Å','直交座標 · Å'),frac:t('Fractional','分率座標')})}</div>
    <small>${t('A formula is a starting point. Check lattice and sites. For any structure, name it here and enter its cell below.','組成式は初期値です。格子とサイトを確認してください。任意の名前とセルも入力できます。')}</small>
    <div class="qsPair">${field('k mesh','bgMesh','2 2 2')}${field(t('Path steps','経路の分割数'),'bgSteps',4,'number','min="1" max="95"')}</div>
    <label>${t('Cell + atoms (Å) · fractional k path','セルと原子 (Å) · 逆格子分率経路')}<textarea id="bgCell" rows="8" spellcheck="false" style="width:100%;font:13px monospace"></textarea></label>
    <label data-file-drop>${t('Open or drop a JSON / CIF file','JSON・CIF を選択またはドロップ')}<input type="file" id="bgFile" accept=".json,.cif"></label>
    <small>${t('CIF here requires the full unit cell in P1. Use the Kit to expand symmetry. JSON accepts jobs or saved results.','CIF は全原子が明示された P1 セル用です。対称展開は Kit で行ってください。入力や結果の JSON も開けます。')}</small>
    <div class="qsBar">${btn('Run',t('Run locally','ローカル実行'),'primary')}${btn('Save',t('Save input','入力保存'))}</div>
  </fieldset><div><p id="bgStatus" role="status"></p><div class="qsResult" id="bgResult"></div></div></section>`,true);
  const status=$b('Status'),body=$b('Result'),controls=$b('Controls');
  const ready=!!globalThis.studyAPI?.ready();
  function note(){status.textContent=ready?'':t('Pair Desktop to run PySCF. You can view saved results here.','PySCF の実行には Desktop と接続してください。保存済み結果はここで開けます。')}
  let needsCell=false;
  function apply(spec){
    needsCell=false;
    const {mesh,xc,basis,pathSteps,crystalName,...extra}=spec;
    if(crystalName)$b('Crystal').value=crystalName;
    $b('Mesh').value=mesh.join(' ');$b('XC').value=xc;$b('Basis').value=basis;$b('Steps').value=pathSteps;
    $b('Coords').value='cart';$b('Pseudo').value=extra.pseudo;
    $b('Cell').value=JSON.stringify(extra,null,2);body.replaceChildren();note();
  }
  function spec(template=false){
    if(needsCell&&!template)throw Error(t('Review and edit the unit cell before using this name.','この名称で使うセルと原子を入力してください。'));
    const job=JSON.parse($b('Cell').value),xc=$b('XC').value;
    if(job.kind!=='bands'||(!template&&!job.atoms?.length)||!xc||!$b('Basis').value)throw Error('Check band input');
    if($b('Coords').value==='frac')job.atoms=convert(job,false);
    return {...job,crystalName:$b('Crystal').value.trim().slice(0,80),xc:xc.trim().toLowerCase(),mesh:$b('Mesh').value.trim().split(/[ ,×x]+/).map(Number),basis:$b('Basis').value.trim().toLowerCase(),pathSteps:$b('Steps').valueAsNumber};
  }
  function load(m){
    if(!Array.isArray(m?.cell)||!m.cell.every(Array.isArray))throw Error('3D cell required');
    if(m.warnings?.some(w=>/部分占有|代替位置/.test(w)))throw Error(t('Resolve partial occupancies and alternate positions before running.','部分占有と代替位置を解消してから実行してください。'));
    apply({...preset('C'),xc:$b('XC').value||'lda,vwn',basis:$b('Basis').value||'gth-szv',pseudo:$b('Pseudo').value||'gth-pade',cell:m.cell,atoms:m.atoms.map(({el,x,y,z})=>({el,x,y,z})),path:[]});
  }
  function convert(job,toFractional){
    const c=job.cell;
    if(c?.length!==3||c.some(r=>r.length!==3||!r.every(Number.isFinite)))throw Error('Check cell');
    const cross=([x,y,z],[a,b,d])=>[y*d-z*b,z*a-x*d,x*b-y*a],dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
    const cof=c.map((_,i)=>cross(c[(i+1)%3],c[(i+2)%3])),vol=dot(c[0],cof[0]);
    if(!(vol>1e-8))throw Error('Check cell volume');
    return job.atoms.map(({el,x,y,z})=>{
     if(![x,y,z].every(Number.isFinite))throw Error('Check x, y, z');
     const coord=i=>toFractional?dot(cof[i],[x,y,z])/vol:dot(c.map(a=>a[i]),[x,y,z]);
     return {el,x:coord(0),y:coord(1),z:coord(2)};
    });
  }
  $b('Coords').onchange=e=>{
   try{const j=JSON.parse($b('Cell').value);j.atoms=convert(j,e.target.value==='frac');$b('Cell').value=JSON.stringify(j,null,2)}
   catch(error){e.target.value=e.target.value==='frac'?'cart':'frac';status.textContent=error.message}
  };
  $b('Crystal').onchange=e=>{
    try{
     const val=e.target.value.trim(),id=Object.keys(crystals).find(k=>k.toLowerCase()===val.toLowerCase())||({diamond:'C',silicon:'Si',ダイヤモンド:'C',シリコン:'Si'})[val.toLowerCase()];
     if(val==='current')load(state.m);
     else if(id){
       const prior=spec(true),q=preset(id);
       apply({...prior,crystalName:id,cell:q.cell,atoms:q.atoms,path:q.path});
     }else{
       needsCell=true;
       status.textContent=t('Custom crystal. Enter the lattice and atom positions, or import a CIF.','独自結晶です。格子と原子を入力するか CIF を開いてください。');
     }
    }catch(error){status.textContent=error.message}
  };
  function setPseudo(pseudo){try{const v=JSON.parse($b('Cell').value);v.pseudo=pseudo.trim().toLowerCase();$b('Cell').value=JSON.stringify(v,null,2);$b('Pseudo').value=v.pseudo}catch(e){status.textContent=e.message}}
  $b('Pseudo').onchange=e=>setPseudo(e.target.value);
  $b('Cell').oninput=e=>{needsCell=false;try{$b('Pseudo').value=JSON.parse(e.target.value).pseudo||''}catch{}};
  $b('XC').onchange=()=>{
   const p={'lda,vwn':'gth-pade',pbe:'gth-pbe',hse06:'gth-pbe',pbesol:'gth-pbesol',blyp:'gth-blyp'}[$b('XC').value.trim().toLowerCase()];
   if(p&&$b('Pseudo').value!==p){setPseudo(p);status.textContent=t('Suggested potential applied. Review before running.','推奨する擬ポテンシャルを反映しました。実行前に確認してください。')+' '+p}
  };
  $b('File').onchange=async e=>{
    try{
      const f=e.target.files[0];if(!f)return;body.replaceChildren();controls.disabled=true;if(f.size>8000000)throw Error('Limit 8 MB');
      const text=await f.text();$b('Crystal').value='custom';
      if(/\.cif$/i.test(f.name)){
        if(!/_(?:symmetry_Int_Tables_number|space_group_IT_number)\s+1(?=\s|$)/i.test(text)||/_(?:space_group_symop_operation_xyz|symmetry_equiv_pos_as_xyz)/i.test(text))throw Error('Use Kit · crystal.py to expand or verify symmetry first');
        const records=Structures.read(text,'cell.cif');if(records.length!==1)throw Error('Select one structure');load(records[0]);
      }else{
        const parsed=JSON.parse(text),r=[parsed,parsed?.result,parsed?.output].find(x=>x?.format==='aether.bands.v1')||parsed;
        if(r.format==='aether.bands.v1'){
          for(const k of ['gapEV','directGapEV','fermiEV','meshGapEV'])if(!Number.isFinite(r[k]))throw Error('Invalid band energy');
          if(!Array.isArray(r.path)||!Array.isArray(r.points)||!r.points.length||!Array.isArray(r.settings?.atoms)||!r.settings.atoms.length||r.settings.atoms.some(a=>!/^[A-Z][a-z]?$/.test(a.el)))throw Error('Check band file');
          if(!r.converged||r.settings?.kind!=='bands'||!Number.isInteger(r.edgeIndex)||r.edgeIndex<1||r.edgeIndex>=r.points[0]?.energiesEV?.length||
             !r.settings.atoms.every(a=>/^[A-Z][a-z]?$/.test(a.el))||!Array.isArray(r.warnings)||!r.path.every(q=>Array.isArray(q.k)&&q.k.length===3&&q.k.every(Number.isFinite)&&Number.isFinite(q.distance)&&Array.isArray(q.energiesEV)&&q.energiesEV.length===r.points[0].energiesEV.length&&q.energiesEV.every(Number.isFinite)))throw Error('Incomplete or invalid band data');
          apply(r.settings);results(r);body.studyResult=r;status.textContent=t('Imported result','読込結果');
          $b('File').dispatchEvent(new Event('bands-loaded'));
        }else {
          if(!Array.isArray(r.cell)||!Array.isArray(r.atoms)||r.kind&&r.kind!=='bands')throw Error('Specify a band calculation with cell and atoms');
          apply({...preset('C'),path:[],...r});
        }
      }
    }catch(e){status.textContent=e.message}
    controls.disabled=false;e.target.value='';
  };
  $b('Run').disabled=!ready;
  $b('Save').onclick=()=>{try{save('bands-input',spec())}catch(e){status.textContent=e.message}};
  $b('Run').onclick=async()=>{
    try{
      const job=spec();
      TaskDesk.submit({title:t('Crystal band gap','結晶バンドギャップ'),level:job.xc+' / '+job.basis,name:job.crystalName,
        compute:()=>studyAPI.call('quantumStudy',{job}),present:r=>actions.bandGap(null,{job,r}),
        configure:()=>actions.bandGap(null,{job})});
    }catch(e){status.textContent=e.message}finally{controls.disabled=false}
  };
  controls.oninput=e=>{if(e.target!==$b('File')){delete body.studyResult;body.replaceChildren();note()}};
  apply(saved?.job||preset('C'));
  if(saved?.r){
    results(saved.r);
    body.studyResult=saved.r;
  }
};
})();
