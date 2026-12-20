// Only relevant editing controls are presented for the selection.
;(()=>{
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const act=(id,text)=>'<button class="btn" id="'+id+'" type="button">'+text+'</button>';
const group=(name,body,open=false)=>'<details class="labFold" '+(open?'open':'')+'><summary>'+name+'</summary>'+body+'</details>';
function on(id,fn){
  const el=$('#'+id);if(el)el.onclick=async()=>{try{await fn()}catch(err){notify(err.message)}};
}
const number=(name,id,v)=>field(name,id,v,'number','step="any"');
const parse=id=>$('#'+id).valueAsNumber;
actions.precision=()=>{
  const m=state.m,s=view.selected,a=m.atoms,i=s[0]??0,center=a[i];
  const names=Object.fromEntries(a.map((p,j)=>[j,p.el+(j+1)+(p.mass?' · '+p.mass+' u':'')]));
  const choices=Object.fromEntries([...new Set(a.map(p=>p.el))].map(x=>[x,x]));
  const plus=Object.fromEntries(Molecule.elements.slice(1).map(x=>[x,x]));
  const iso={H:{D:2.01410177812,T:3.01604928},C:{'¹³C':13.00335483507},N:{'¹⁵N':15.0001089},O:{'¹⁸O':17.99915961},S:{'³⁴S':33.967867},Cl:{'³⁷Cl':36.965903}};
  const count=s.length?s.map(j=>names[j]).join(' · '):t('No selection','未選択');
  show(t('Precision edit','精密編集'),'',bar(named()+act('prExit',t('Back to 3D','3D に戻る')))+
    '<p id="prCount">'+esc(count)+'</p>'+
    group(t('Molecular symmetry','分子の対称性'),
      '<div id="prReport" aria-live="polite"></div>'+
      '<div class="split">'+number(t('Tolerance · Å','許容差 · Å'),'prDetectTol',.005)+
      '<div id="prClasses"></div></div>'+
      bar(act('prDetect',t('Analyze','解析'))+act('prEquivalent',t('Select in 3D','3D で選択'))+act('prDownload','JSON'))+
      '<p>'+t('Uses the displayed atoms and their isotope labels. Leaves coordinates and calculation settings unchanged.',
          '表示中の原子と同位体を区別して調べます。座標や計算条件は変わりません。')+
      (m.cell?t(' This is a finite cluster, without lattice translations.',' 周期的な繰り返しは含みません。'):'')+'</p>',true)+
    group(t('Selection','原子の選択'),'<div class="split">'+select(t('Element','元素'),'prEl',{'':'All',...choices})+
      select(t('Reference atom','基準原子'),'prAnchor',names)+number(t('Within Å','距離以内 Å'),'prDistance','')+
      number(t('Coordination number','隣接原子数'),'prDegree','')+'</div>'+
      '<label class="row"><input id="prBonded" type="checkbox">'+t('Direct neighbors only','直接結合のみ')+'</label>'+
      bar(act('prSelect',t('Select','選択'))+act('prFilter',t('Filter current selection','現在の選択を絞る'))),!s.length)+
    (s.length?group(t('Isotope · atomic mass','同位体・原子質量'),bar(Object.entries(iso[center.el]||{}).map(([name,v],j)=>act('prIso'+j,name)).join(''))+
      number(t('Mass for all selected atoms (u)','選択中の原子の質量（u）'),'prMass',center.mass??'')+bar(act('prSet',t('Set mass','質量を変更'))+act('prNatural',t('Reset','標準に戻す'))+act('prFreq',t('Vibrations','振動解析'))),true):'')+
    group(t('Point group · align axes first','点群・分子軸を合わせて使用'),'<div class="split">'+select('Point group','prGroup',Precision.groups)+select('Principal axis / plane normal','prAxis',{0:'X',1:'Y',2:'Z'})+number('Tolerance · Å','prTol',.15)+select('Move atom','prAtom',names)+'</div>'+
      '<div class="lab3">'+['X','Y','Z'].map(k=>number('Δ'+k+' · Å','pr'+k,0)).join('')+'</div>'+
      bar(act('prCheck',t('Check orbit','対称操作を確認'))+act('prProject',t('Symmetrize','対称化'))+act('prMove',t('Move symmetry partners','対称性を保って移動')))+'<p id="prStatus"></p>')+
    group(t('Geometry & chirality','配置・立体化学'),bar(act('prMirror',t('Mirror molecule','鏡像を生成'))+(s.length===1?act('prInvert',t('Invert tetrahedral center','四面体中心を反転')):''))+
      (s.length>1?bar(select(t('Element','元素'),'prNew',plus)+act('prCenter',t('Place at centroid','幾何中心に追加'))):'')+
      (s.length?bar(btn('savePart',t('Save fragment','部品に保存'))):''))+
    (m.cell&&s.length===1?group('Generate symmetry orbit · fractional coordinates',select('Space group','prSpace',{P1:'P1','P-1':'P−1',P212121:'P2₁2₁2₁'})+
      '<div class="lab3">'+[0,1,2].map(k=>number('xyz'[k],'prFrac'+k,.1)).join('')+'</div>'+act('prCell','Replace site with orbit')):''),false);
  $('#prGroup').value='C2v';$('#prAxis').value='2';$('#prAnchor').value=$('#prAtom').value=i;
  if($('#prNew'))$('#prNew').value='Fe';
  const apply=fn=>{mutate(fn);actions.precision()};
  on('prExit',()=>{close();switchTool('buildMode')});
  let detected;
  const reset=()=>{
    detected=null;
    $('#prReport').textContent='';$('#prClasses').textContent='';
    $('#prEquivalent').disabled=$('#prDownload').disabled=true;
  };
  function detect(){
    reset();
    try{
      const report=Precision.analyze(a,{tol:parse('prDetectTol')});
      const classes=report.equivalent;
      $('#prReport').innerHTML='<b>'+esc(report.group)+'</b> · '+
        t('Rotational symmetry number ','回転対称数 ')+report.sigma+
        ' · '+classes.length+t(' sets',' 組')+
        (report.axis?'<p>'+t(report.group==='Cs'?'Plane normal':'Axis',report.group==='Cs'?'鏡面の法線':'軸の向き')+
          ' ('+report.axis.map(v=>num(v,4)).join(', ')+')</p>':'')+
        '<p>'+t('Largest mismatch','最大のずれ')+' '+num(report.worst,6)+' Å</p>';
      $('#prClasses').innerHTML=select(t('Equivalent atoms','等価な原子'),'prClass',
        Object.fromEntries(classes.map((ids,k)=>[k,ids.slice(0,8).map(j=>names[j]).join(' · ')+(ids.length>8?' … ('+ids.length+')':'')])));
      const first=classes.findIndex(ids=>s.length?ids.includes(i):ids.length>1);
      $('#prClass').value=Math.max(0,first);
      detected=report;
      $('#prEquivalent').disabled=$('#prDownload').disabled=false;
    }catch(error){$('#prReport').textContent=error.message}
  }
  $('#prDetectTol').oninput=reset;
  on('prDetect',detect);
  on('prEquivalent',()=>{view.selected=[...detected.equivalent[+$('#prClass').value]];close();switchTool('buildMode')});
  on('prDownload',()=>download('symmetry.json',JSON.stringify({format:'aether.molecular-symmetry.v1',
    units:'angstrom',atomIndexBase:0,atoms:a,...detected},null,2)));
  if(a.length<=1024)detect();else reset();
  for(const flag of [false,true])on(flag?'prFilter':'prSelect',()=>{
    const ids=Precision.query(m,{element:$('#prEl').value,anchor:parseInt($('#prAnchor').value),distance:$('#prDistance').value?parse('prDistance'):Infinity,degree:$('#prDegree').value?parse('prDegree'):-1,bonded:$('#prBonded').checked,ids:flag?s:null});
    if(!ids.length)throw Error('No matching atoms.');
    view.selected=ids;switchTool('buildMode');actions.precision();
  });
  Object.values(iso[center.el]||{}).forEach((v,j)=>on('prIso'+j,()=>{$('#prMass').value=v}));
  on('prSet',()=>apply(b=>{
    const x=parse('prMass');
    if(!(x>=1&&x<=320)||s.some(j=>a[j].el!==center.el)||x<Molecule.elements.indexOf(center.el)-.1)throw Error('Check mass and select one element at a time.');
    s.forEach(j=>b.atoms[j].mass=x);return s;
  }));
  on('prNatural',()=>apply(b=>{s.forEach(j=>delete b.atoms[j].mass);return s}));
  on('prFreq',()=>actions.frequencies());
  function projected(move){
    return Precision.project(a,{group:$('#prGroup').value,axis:+$('#prAxis').value,tol:parse('prTol'),target:+$('#prAtom').value,move:move?['X','Y','Z'].map(k=>parse('pr'+k)):[0,0,0]});
  }
  on('prCheck',()=>{const p=projected(true);$('#prStatus').textContent=p.order+' operations · max deviation '+num(p.worst,5)+' Å · '+p.orbit.map(j=>names[j]).join(' / ')});
  for(const move of [false,true])on(move?'prMove':'prProject',()=>apply(b=>{const p=projected(move);b.atoms=p.atoms;return p.orbit}));
  on('prMirror',()=>apply(b=>{const x=Precision.centroid(a)[0];b.atoms.forEach(p=>p.x=2*x-p.x);return s}));
  on('prInvert',()=>apply(b=>{Precision.invert(b,i);return s}));
  on('prCenter',()=>apply(b=>{const [x,y,z]=Precision.centroid(a,s);return [b.atoms.push({el:$('#prNew').value,x,y,z})-1]}));
  on('prCell',()=>apply(b=>{const orbit=Precision.crystal(b,i,[0,1,2].map(j=>parse('prFrac'+j)),$('#prSpace').value);b.atoms[i]=orbit.shift();b.atoms.push(...orbit);b.links=Molecule.bonds(b.atoms);return [i]}));
};
actions.volumes=()=>{
  let g;
  show(t('Volume analysis','体積データの解析'),'',named()+group(t('Difference density','差電子密度'),
    '<div class="split"><label>A<input id="cA" type="file" accept=".cube,.cub"></label><label>B<input id="cB" type="file" accept=".cube,.cub"></label></div>'+
    bar(select('Operation','cOp',{sub:'A − B',add:'A + B'})+act('cRun',t('Calculate','計算')))+
    '<p>'+t('Use aligned grids in the same units. Atom list comes from A.','同じ原点・格子・単位のファイルを選択。原子リストは A を使用。')+'</p>',true)+
    group(t('Cavity preview','空孔のプレビュー'),'<div class="split">'+number('Solvent probe · Å','cProbe',1.4)+number('van der Waals scale','cScale',1)+'</div>'+
      '<p>'+t('Union of expanded atomic spheres. Geometric estimate only.','原子球の和による幾何学的な近似です。')+'</p>'+act('cPreview','Generate surface'))+
    '<div id="cResult" hidden><p id="cInfo"></p>'+number('Isovalue','cIso',.001)+bar(act('cSave','Save Cube')+act('cShow','View in 3D'))+'</div>');
  function update(msg,x){$('#cInfo').textContent=msg;$('#cIso').value=x;$('#cResult').hidden=false}
  on('cRun',async()=>{
    $('#cResult').hidden=true;
    const files=[$('#cA').files[0],$('#cB').files[0]];
    if(files.some(f=>!f||f.size>64*1024*1024))throw Error('Select two Cube files up to 64 MiB each.');
    const [a,b]=await Promise.all(files.map(async f=>Fields.read(await f.text())));
    g=Precision.combine(a,b,$('#cOp').value==='sub'?-1:1);
    update('Integral = '+num(g.integral,6)+' · ∫ |field| = '+num(g.absolute,6)+' · Max |field| = '+num(g.peak,6),Math.min(.001,g.peak*.1)||.001);
  });
  on('cPreview',()=>{g=Precision.cavity(state.m.atoms,parse('cProbe'),parse('cScale'));update('Approx. volume '+num(g.volume,2)+' Å³',.5)});
  on('cSave',()=>download(g.kind+'.cube',Fields.write(g)));
  on('cShow',()=>{
    const v=parse('cIso');
    if(!(v>0)||g.peak!==undefined&&v>=g.peak)throw Error('No surface. Check field and isovalue.');
    if(g.kind!=='SAS')openMolecule({name:g.kind,charge:0,multiplicity:1,atoms:g.atoms},{run:false});
    studio.cube=g;studio.cubeIso=v;close();displayField('cube',v);
  });
};
})();
