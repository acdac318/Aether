// Link annotations to immutable snapshots. Edits never change the numerical evidence.
;(()=>{
'use strict';
const P=AetherProfile,t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:globalThis.localLabel(en);
const units=Object.keys(P.units),options=(v)=>units.map(k=>'<option '+(k===v?'selected':'')+'>'+k+'</option>').join('');
const measured=value=>'<span class="energyRoll" dir="ltr" translate="no">'+number(value)+'</span>';
const pick='<select id="recordUnit" aria-label="Energy unit">'+options(store.units)+'</select>';
const bar=body=>'<div class="labRow">'+body+'</div>';
const number=n=>Number.isFinite(n)?Number(n.toPrecision(12)).toString():'—';
const root=body=>'<div class="labRoot">'+body+'</div>';
const uid=()=>Array.from(crypto.getRandomValues(new Uint32Array(4)),x=>x.toString(16).padStart(8,'0')).join('');
const recentFiles=[];
const requireValue=(b)=>{if(!b)throw Error(t('Invalid research record','研究記録の内容が不正です。'))};
const text=(v,n)=>{requireValue(typeof v==='string'&&v.length<=n);return v};
const freezeJob=r=>{
  const m=r.m;
  return {id:r.id||uid(),time:r.time,label:String(r.label||r.method||''),molecule:P.specimen({name:m.name||'Molecule',atoms:m.atoms,charge:m.charge||0,multiplicity:m.multiplicity||1}),
    basis:m.basisSet||'sto-3g',method:r.method,energy:r.energy,converged:r.converged===true,
    tuning:m.tuning?SCFTuning.checked(m.tuning):undefined,frozenCore:!!m.frozenCore,
    external:!!r.remote||!!m.cell||!!r.custom,environment:r.environment};
};
function valid(data){
  requireValue(Array.isArray(data));
  const seen=new Set();
  return data.map(row=>{
    requireValue(typeof row.id==='string'&&/^[a-f0-9]{32}$/.test(row.id)&&!seen.has(row.id)&&Number.isFinite(row.energy)&&
      Number.isSafeInteger(row.time)&&Array.isArray(row.figures));
    seen.add(row.id);
    const environment=row.environment;
    if(environment)requireValue(typeof environment.profile==='string'&&Array.isArray(environment.packages));
    return {id:row.id,time:row.time,label:text(row.label,256),method:text(row.method,100),molecule:P.specimen(row.molecule),
      basis:text(row.basis,160),frozenCore:row.frozenCore===true,external:row.external===true,
      tuning:row.tuning?SCFTuning.checked(row.tuning):undefined,energy:row.energy,converged:row.converged===true,
      environment:environment?{profile:text(environment.profile,100),packages:environment.packages.map(r=>({id:text(r.id,96),version:text(r.version,96),sha256:text(r.sha256,64)}))}:undefined,
      title:text(row.title,120),note:text(row.note,8192),figures:row.figures.map(s=>text(s,256))};
  });
}
function rememberFile(file){
  if(!/\.(png|svg|webp|pdf|jpe?g|gif|mp4|webm)$/i.test(file)||recentFiles.includes(file))return;
  recentFiles.unshift(file);recentFiles.length=Math.min(recentFiles.length,24);
}
const existing=()=>store.researchLinks||[];
const fields=['label','method','basis','energy','time','converged','environment','tuning'];
// Fixed archive paths and generated structure IDs. Exclude free text, names, notes,
// filenames, private attachments and permissions from the supplementary material.
async function supportingInfo(rows){
  const zip=FrameExport.archive(),list=[],text=x=>JSON.stringify(x,null,2)+'\n';
  const sha=async s=>Array.from(new Uint8Array(await crypto.subtle.digest('SHA-256',new TextEncoder().encode(s))),b=>b.toString(16).padStart(2,'0')).join('');
  const source=rows[0],reference=source.energy;
  const settings=SCFTuning.checked(source.tuning||{});
  requireValue(P.validMethod(source.method)&&P.validBasis(source.basis));
  const csv=['structure,energy_Ha,relative_Ha,relative_eV,relative_kJ_mol,relative_kcal_mol'];
  const tex=['\\documentclass{article}','\\usepackage{longtable}','\\begin{document}',
    '\\section*{Supporting information}',
    'Aether local single points, '+source.method.toUpperCase()+' / '+source.basis.toUpperCase()+'. Charge '+source.molecule.charge+
    ', multiplicity '+source.molecule.multiplicity+', frozen core '+(source.frozenCore?'on':'off')+'.',
    'SCF thresholds in Hartree and density matrix elements were '+settings.energyTolerance+' and '+settings.densityTolerance+
    '. Relative energies use the lowest electronic energy in the table. No thermal or zero-point correction was added.',
    'The reported convergence is numerical. Check the electronic state and convergence with respect to basis size separately.',
    '\\begin{longtable}{lrr}','ID & $E$ (Ha) & $\\Delta E$ (kJ/mol) \\\\ \\hline\\endhead'];
  for(const [i,r] of rows.entries()){
    const id='S'+String(i+1).padStart(3,'0'),molecule=P.specimen({...r.molecule,name:id});
    const profile=P.parse({format:P.profile,name:id,packages:[],
      calculation:{method:r.method,basis:r.basis,frozenCore:r.frozenCore,tuning:settings},
      view:{appearance:'system',style:'ball',finish:'satin',background:'theme',color:'#ffffff',accent:'#175cfa',labels:false}});
    const bundle={format:P.bundle,profile,manifests:[],molecule,referenceHa:r.energy,
      steps:['Check the input geometry in angstrom, charge, multiplicity, method, basis and SCF settings.',
        'Choose Recalculate & check energy. Compare with the archived total energy in Hartree.']};
    const raw=text(bundle),entry='inputs/'+id+'.aetherbundle',delta=P.convert(r.energy-reference);
    zip.add(entry,raw);
    zip.add('structures/'+id+'.xyz',[molecule.atoms.length,id+' (angstrom)',...molecule.atoms.map(a=>[a.el,a.x,a.y,a.z].join(' '))].join('\n')+'\n');
    csv.push([id,r.energy,delta.Ha,delta.eV,delta['kJ/mol'],delta['kcal/mol']].join(','));
    tex.push(id+' & '+r.energy.toFixed(12)+' & '+delta['kJ/mol'].toFixed(6)+' \\\\');
    list.push({id,entry,sha256:await sha(raw),timeMs:r.time,converged:r.converged,energyHa:r.energy,
      activePackages:r.environment?.packages?.filter(p=>/^[\w.-]+$/.test(p.id)&&/^[\w.+-]+$/.test(p.version)&&(!p.sha256||/^[a-f0-9]{64}$/.test(p.sha256)))
        .map(({id,version,sha256})=>({id,version,sha256}))||[]});
  }
  zip.add('Aether.bib',Manuscript.bib);
  zip.add('Aether.ris',Manuscript.ris);
  zip.add('CITATION.cff',Manuscript.cff);
  zip.add('supporting_information.tex',tex.concat('\\end{longtable}','Calculations used Aether~\\cite{'+Manuscript.keys.join(',')+'}.','\\bibliographystyle{plain}\\bibliography{Aether}','\\end{document}').join('\n'));
  zip.add('energies.csv',csv.join('\r\n'));
  zip.add('provenance.json',text({format:'aether.supporting.v1',workerSha256AtExport:await sha($('#compute').textContent),entries:list}));
  zip.add('README.txt',[
    'Aether | local electronic energies | Supporting information',
    'Scope: converged, compatible records shown in the relative energy table at export. Other jobs and private notes are excluded.',
    'The structures and calculation settings are included. XYZ coordinates are given in angstrom. Isotope labels, when present, are in the bundle.',
    'Extract inputs/*.aetherbundle. Drop each file into Aether and choose Recalculate & check energy. Save JSON for the new results.',
    'The local worker uses the saved numeric controls. Active packages are recorded for context and are not runtime dependencies of the copied controls.',
    'SHA-256 in provenance.json covers each input. The worker fingerprint is for the exporting application only.',
    'Delta E = E minus the minimum tabulated value. Multipliers per Ha: '+JSON.stringify(P.units)
  ].join('\r\n'));
  return zip.finish('application/zip');
}
function showRecords(focus){
  const saved=existing();
  const history=(store.history||[]).filter(x=>x.m?.atoms?.length&&Number.isFinite(x.energy)).map(r=>{
    try{return freezeJob(r)}catch{return null}
  }).filter(x=>x&&!saved.some(r=>r.time===x.time&&r.energy===x.energy));
  const all=[...saved,...history];
  const option=(r,i)=>opt(i,(i<saved.length?'● ':'')+(r.title||r.molecule.name)+' · '+r.label+' · '+new Date(r.time).toLocaleString());
  const toolbar=btn('convertEnergy',t('Convert units','単位換算'))+btn('versions',t('Notes & attachments','メモと添付'))+btn('saveAs',t('Save As…','別名保存…'));
  const title=t('Research records','研究記録と図の関連');
  if(!all.length)return show(title,'',root(bar(toolbar)+'<p>'+t('Run a calculation first. You can then link figures and notes to its structure and settings.','計算を一度実行すると、構造や条件に図とメモを関連付けられます。')+'</p>'+btn('calculation',t('Calculation','計算条件'))));
  show(title,'',root(bar(toolbar)+'<label>'+t('Saved records and recent calculations','保存済みの研究記録と最近の計算')+'<select id="recordChoice" translate="no">'+all.map(option).join('')+'</select></label>'+
    '<div id="recordCard"></div><div class="labRow"><strong>'+t('Relative energy','相対エネルギー')+'</strong>'+pick+'<button class="btn" id="recordCSV">CSV</button><button class="btn" id="recordSI">'+t('Supporting information','補足資料')+' · ZIP</button></div>'+
    '<div id="recordCompare"></div><p class="labHelp">'+t('Only converged local calculations with matching composition, charge, spin, method, basis, frozen core and SCF settings are compared. The lowest energy is zero. The records in a private project file follow the notes sharing option.','組成、電荷、多重度、手法、基底、凍結内殻、SCF 設定の一致した収束済みのローカル計算を比較します。最小値をゼロとします。別名保存でメモの共有を選ぶと研究記録も同梱されます。')+'</p>'),true);
  const which=$('#recordChoice'),unit=$('#recordUnit');
  unit.value=store.units;EnergyView.picker(unit);which.selectedIndex=Math.max(0,all.findIndex(r=>r.id===focus));
  const get=()=>all[which.selectedIndex];
  function compare(){
    const group=r=>JSON.stringify([r.molecule.atoms.map(a=>a.el+':'+(a.mass||'')).sort(),r.molecule.charge,r.molecule.multiplicity,r.method,r.basis,r.frozenCore,SCFTuning.checked(r.tuning||{})]);
    const source=get(),rows=source.external?[]:all.filter(x=>x.converged&&!x.external&&group(x)===group(source)).sort((a,b)=>a.energy-b.energy);
    const span=rows.length?rows.at(-1).energy-rows[0].energy:0,u=unit.value;
    $('#recordCompare').innerHTML=rows.length?'<div class="labScroll"><table><thead><tr><th>'+t('Structure','構造')+'</th><th class="labNum">E / Ha</th><th class="labNum">ΔE / '+esc(u)+'</th></tr></thead><tbody>'+
      rows.map(r=>'<tr><td><button type="button" class="link" data-showrecord="'+all.indexOf(r)+'" translate="no">'+esc(r.title||r.molecule.name)+'</button></td><td class="labNum">'+number(r.energy)+'</td><td class="labNum">'+measured((r.energy-rows[0].energy)*P.units[u])+'<span class="labBar" style="width:'+100*(r.energy-rows[0].energy)/(span||1)+'%"></span></td></tr>').join('')+'</tbody></table></div>':
      '<p>'+t('No matching, verified results.','比較できる収束済みの結果がありません。')+'</p>';
    for(const el of $$('[data-showrecord]'))el.onclick=()=>{which.selectedIndex=Number(el.dataset.showrecord);render()};
    const exportBtn=$('#recordCSV'),si=$('#recordSI');
    exportBtn.disabled=!rows.length;si.disabled=!rows.length||!P.validMethod(source.method)||!P.validBasis(source.basis);
    si.title=t('Export the displayed structures and calculation settings','表にある構造と計算条件を書き出します');
    si.onclick=async()=>{
      if(!confirm(si.title+' · '+rows.length))return;
      si.disabled=true;
      try{download('Aether-SI.zip',await supportingInfo(rows))}
      catch(error){notify(error.message)}finally{si.disabled=false}
    };
    exportBtn.onclick=()=>{
      const quoted=s=>'"'+String(s).replace(/^[\s]*[=+@-]/,"'$&").replaceAll('"','""')+'"';
      download('Aether-energies.csv',['structure,method,energy_Ha,relative_'+u+',job_time_ms',...rows.map(r=>[quoted(r.title||r.molecule.name),quoted(r.label),r.energy,(r.energy-rows[0].energy)*P.units[u],r.time].join(','))].join('\r\n'),'text/csv');
    };
  }
  function render(){
    const r=get(),m=r.molecule;
    const label=(s,i,v)=>'<label>'+s+'<input maxlength="120" id="'+i+'" value="'+esc(v)+'"></label>';
    $('#recordCard').innerHTML='<div class="labCard">'+bar('<strong translate="no">'+esc(m.name)+'</strong><span>'+m.atoms.length+' '+t('atoms','原子')+' · Q = '+m.charge+' · M = '+m.multiplicity+'</span>')+
      bar('<span class="labTag">'+esc(r.label)+'</span><b>'+number(r.energy)+' Ha</b>'+(!r.converged?'<span class="labTag warn">'+t('Convergence unknown','収束未確認')+'</span>':''))+
      '<details><summary>'+t('Inputs & provenance','入力と来歴')+'</summary><pre translate="no">'+esc(JSON.stringify({...Object.fromEntries(fields.map(k=>[k,r[k]])),molecule:m},null,2))+'</pre></details>'+
      label(t('Record title','記録名'),'recordTitle',r.title||m.name)+
      '<label>'+t('Figure filenames · one per line','図のファイル名 · 1 行に 1 件')+'<textarea id="recordFigures" rows="2" maxlength="8192" translate="no">'+esc((r.figures||[]).join('\n'))+'</textarea></label>'+
      (recentFiles.length?'<select id="recordFile">'+opt('',t('Link a recent export','最近の書き出しを関連付ける'))+recentFiles.map(f=>opt(f,f)).join('')+'</select>':'')+
      '<label>'+t('Research notes','研究メモ')+'<textarea id="recordNote" rows="3" maxlength="8192" translate="no">'+esc(r.note||'')+'</textarea></label>'+
      bar('<button id="recordSave" class="btn primary">'+t('Save links','関連を保存')+'</button><button class="btn" id="recordOpen">'+t('Open structure','構造を開く')+'</button>'+
        (existing().some(x=>x.id===r.id)?'<button class="btn" id="recordDrop">'+t('Remove record','記録を削除')+'</button>':''))+'</div>';
    if($('#recordFile'))$('#recordFile').onchange=e=>{
      const f=$('#recordFigures');f.value=[...new Set([...f.value.split('\n'),e.target.value].filter(Boolean))].join('\n');e.target.value='';
    };
    $('#recordSave').onclick=()=>{
      try{
        const note=$('#recordNote').value,title=$('#recordTitle').value.trim()||m.name,figures=$('#recordFigures').value.split('\n').map(s=>s.trim()).filter(Boolean);
        store.researchLinks=valid([{...r,title,note,figures},...existing().filter(x=>x.id!==r.id)]);
        save();showRecords(r.id);
      }catch(e){notify(e.message)}
    };
    if($('#recordDrop'))$('#recordDrop').onclick=()=>{
      if(confirm(t('Remove this record and its annotations?','研究記録とメモを削除しますか？'))){
        store.researchLinks=saved.filter(x=>x.id!==r.id);save();showRecords();
      }
    };
    $('#recordOpen').onclick=()=>{
      if(state.busy)return notify(t('Wait for the active job.','計算の終了を待ってください。'));
      close();
      const local=!r.external&&P.validMethod(r.method)&&P.validBasis(r.basis);
      openMolecule({...m,...(local?{basisSet:r.basis,tuning:r.tuning,frozenCore:r.frozenCore}:{})},{run:false,method:local?r.method:'rhf'});
      if(!local)notify(t('Geometry only. Review the method before calculating.','構造のみ開きました。計算前に手法を確認してください。'));
    };
    compare();
  }
  which.onchange=render;
  unit.onchange=()=>rollTable($('#recordCompare'),compare);
  render();
}
function rollTable(box,render){
  const previous=Array.from(box.querySelectorAll('.energyRoll'),el=>el.textContent);
  const scroll=box.querySelector('.labScroll');
  const x=scroll?.scrollLeft,y=scroll?.scrollTop;
  render();
  if(scroll)box.querySelector('.labScroll')?.scrollTo(x,y);
  // Animate just the visible cells of a large series and never modify exported data.
  const rect=box.closest('dialog').getBoundingClientRect();
  const cells=Array.from(box.querySelectorAll('.energyRoll'));
  const visible=cells.map(el=>el.getBoundingClientRect()).map(r=>r.bottom>rect.top&&r.top<rect.bottom);
  cells.forEach((el,i)=>{if(visible[i]&&previous[i]!=null)EnergyView.roll(el,previous[i])});
}
actions.projectLinks=()=>showRecords();
actions.convertEnergy=()=>{
  show(t('Energy converter','エネルギー単位換算'),'',root('<div class="labURL"><input type="number" step="any" id="recordEnergy" aria-label="Energy" value="'+esc(state.result?.energy??1)+'"><select id="recordFrom" aria-label="Energy unit">'+options('Ha')+'</select></div><div id="recordConversions" aria-live="polite"></div>'+btn('projectLinks',t('Research records','研究記録と図の関連'))));
  function update(){
    const box=$('#recordConversions');
    try{box.innerHTML='<table>'+Object.entries(P.convert($('#recordEnergy').valueAsNumber,$('#recordFrom').value)).map(([u,v])=>'<tr><th>'+u+'</th><td class="labNum">'+measured(v)+'</td></tr>').join('')+'</table>'}
    catch{box.textContent=t('Enter a finite energy.','エネルギーを入力してください。')}
  }
  EnergyView.picker($('#recordFrom'));
  $('#recordFrom').onchange=()=>rollTable($('#recordConversions'),update);
  $('#recordEnergy').oninput=update;update();
};
globalThis.AetherRecords=Object.freeze({valid,rememberFile});
})();
