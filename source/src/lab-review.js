// Contextual research actions and local analysis. Import is always explicit.
;(()=>{
'use strict';
const t=(a,b)=>globalThis.interfaceLanguage==='ja'?b:a;
const button=(id,text,main=false)=>'<button type="button" class="btn '+(main?'primary':'')+'" id="'+id+'">'+text+'</button>';
const numIn=(id,label,v)=>field(label,id,v,'number','step="any"');
const fold=(label,body,open=false)=>'<details class="labFold" '+(open?'open':'')+'><summary>'+label+'</summary>'+body+'</details>';
const table=(h,rows)=>'<table class="labTable"><thead><tr>'+h.map(x=>'<th>'+esc(x)+'</th>').join('')+'</tr></thead><tbody>'+rows.map(row=>'<tr>'+row.map(x=>'<td>'+esc(x)+'</td>').join('')+'</tr>').join('')+'</tbody></table>';
function bind(id,fn){const e=$('#'+id);if(e)e.onclick=async()=>{try{await fn()}catch(x){notify(x.message)}}}
function showCheck(m,r){
  show(t('Check results','計算結果の確認'),'',named()+select(t('Expected structure','想定する構造'),'labTarget',{min:t('Minimum','極小点'),ts:t('First-order saddle','一次鞍点')})+
    '<div id="labChecks"></div><p>'+t('Missing properties remain unverified. A frequency count alone cannot identify a reaction.','未報告の物性は未確認と表示します。虚振動の数だけで反応は特定できません。')+'</p>'+
    bar(btn('frequencies',t('Check modes','振動を確認'))+btn('pathways',t('Reaction path','反応経路'))+button('labSave','JSON')));
  let checks;
  function draw(){
    checks=LabData.audit(m,r,$('#labTarget').value);
    const labels={ok:t('Pass','適合'),review:t('Review','要確認'),unknown:t('Unknown','未確認')};
    $('#labChecks').innerHTML='<table class="labTable">'+checks.map(c=>'<tr><td>'+esc(c.item)+'</td><td>'+esc(c.value)+'</td><td data-pass="'+c.level+'">'+labels[c.level]+'</td></tr>').join('')+'</table>';
  }
  $('#labTarget').onchange=draw;draw();
  bind('labSave',()=>download('checks.json',JSON.stringify({name:m.name,method:r?.method,checks},null,2)));
}
const modes=()=>globalThis.lastModes?.key===JSON.stringify([state.m.atoms,state.m.charge,state.m.multiplicity||1])?lastModes.r:null;
actions.modeAudit=()=>showCheck(modes()||state.m,modes()||state.result);
actions.auditResult=()=>{
  const m=state.m,s=m.source;
  let r=state.result;
  if(!r&&s)try{r=Formats.parse(sourceText(),s.filename)}catch{}
  showCheck(m,r);
};
function openSpectra(initial='',vib=null){
  const key={IR:['ν / cm⁻¹','Intensity'],Raman:['ν / cm⁻¹','Activity'],UV:['λ / nm','Oscillator strength'],NMR:['Atom','Element','σ / ppm'],J:['Atom','Atom','J / Hz'],g:['g₁','g₂','g₃','g iso']};
  show(t('Spectra & thermochemistry','スペクトルと熱化学'),'','<div id="labReview"><div class="labCol"><div id="labPlot"></div><div id="labTables"></div></div><div class="labCol">'+
    '<label>ORCA / Gaussian<input type="file" id="labLog" accept=".out,.log,.txt"></label>'+select('Signal','labKind',{IR:'IR',Raman:'Raman',UV:'UV–Vis',NMR:'NMR'})+
    '<div id="labNmr" hidden>'+field('Element','labElement','H')+numIn('labShield','Reference σ / ppm','')+'</div>'+
    numIn('labTemp','T / K',298.15)+numIn('labWidth','FWHM',20)+button('labMix',t('Plot spectrum','描画'),true)+
    bar(button('labCSV','CSV')+button('labXLS','Excel')+button('labSVG','SVG')+button('labPNG','PNG'))+
    '<div class="labAside" id="labMeta"></div></div></div>'+
    fold(t('Conformer mixture','配座のスペクトル合成'),numIn('labEnergy','E / Ha · current conformer','')+'<label>ID, E / Ha, peak, intensity, statistical weight (optional)<textarea id="labLines" rows="5" spellcheck="false"></textarea></label>'+
      '<p>'+t('Use one energy per conformer, a common method and consistent peak units. For equilibrium populations use comparable free energies.','配座ごとに同じエネルギーを入力し、手法と単位を統一してください。平衡分布の場合は比較可能な自由エネルギーを使用します。')+'</p>'+
      bar(button('labAdd',t('Append current signal','信号を追加'))+button('labCombine',t('Boltzmann average','ボルツマン平均'))),!initial&&!vib)+
    fold(t('Low-frequency entropy','低振動数のエントロピー'),'<label>Vibrational modes / cm⁻¹<textarea id="labFreq" rows="2"></textarea></label>'+numIn('labCut','Entropy cutoff / cm⁻¹',100)+bar(button('labQH','Harmonic → frequency floor'))+'<p id="labS"></p>')+
    fold(t('Hindered rotation','内部回転'),'<label>Angle / °, V / kJ mol⁻¹<textarea id="labRotor" rows="4"></textarea></label><div class="split">'+numIn('labI','I / u Å²',1)+numIn('labSigma','σ',1)+'</div>'+bar(button('labRot','Classical 1D rotor'))+'<p id="labRotResult"></p>'),true);
  const el=k=>$('#lab'+k),val=k=>el(k).valueAsNumber;
  const mixtures={};let data={},combined,svg='',kind='';
  function display(d,e,complete){
    data=d;el('Energy').value=Number.isFinite(e)?e:'';combined=null;el('Plot').innerHTML='';
    el('Tables').innerHTML='<p>'+esc(Number.isFinite(e)?num(e,10)+' Ha · ':'')+esc(complete?t('Normal termination','正常終了'):t('Check source and convergence','出典と収束を確認'))+'</p>'+
      Object.entries(d).filter(([,v])=>v.length).map(([k,a])=>'<h3>'+esc(k)+'</h3>'+table(key[k]||['Atom','Element','q / e'],k==='g'?[a]:a)).join('');
    el('Freq').value=(vib?.frequencies||d.IR?.map(a=>a[0])||[]).join(', ');
    const choice=d[kind]?.length?kind:['IR','Raman','UV','NMR'].find(k=>d[k]?.length);
    if(choice){el('Kind').value=choice;setKind();if(choice!=='NMR')plot(false)}
  }
  function parse(text){const r=LabData.parse(text);display(r.data,r.E,r.complete)}
  function setKind(){if(kind)mixtures[kind]=el('Lines').value;kind=el('Kind').value;el('Nmr').hidden=kind!=='NMR';el('Width').value=kind==='NMR'?.05:kind==='UV'?8:20;combined=null;el('Plot').innerHTML='';el('Meta').textContent='';el('Lines').value=mixtures[kind]||''}
  function signal(){
    const a=data[kind]||[];
    if(!a.length)throw Error('No '+kind+' data. Import output or use the conformer table.');
    if(kind!=='NMR')return a;
    const ref=val('Shield');
    if(!Number.isFinite(ref))throw Error('Supply a reference shielding for the selected element.');
    const b=a.filter(r=>r[1]===el('Element').value.trim()).map(r=>[ref-r[2],1]);
    if(!b.length)throw Error('No NMR data for this element.');return b;
  }
  function plot(mix){
    const input=mix?el('Lines').value:signal().map(([x,y])=>[1,0,x,y].join(',')).join('\n');
    combined=LabData.combine(input,val('Temp'),val('Width'));
    const a=combined.values,lo=a[0][0],hi=a.at(-1)[0],max=Math.max(...a.map(x=>x[1]),1e-15),min=Math.min(...a.map(x=>x[1]),0);
    const reverse=['IR','NMR'].includes(kind),path=a.map(([x,y],i)=>(i?'L':'M')+(49+580*(reverse?(hi-x):(x-lo))/(hi-lo)).toFixed(2)+' '+(225-180*(y-min)/(max-min)).toFixed(2)).join('');
    const unit=kind==='UV'?'nm':kind==='NMR'?'ppm':'cm⁻¹';
    svg='<svg xmlns="http://www.w3.org/2000/svg" width="680" height="275" viewBox="0 0 680 275" style="font:14px Arial;fill:#263954"><rect width="680" height="275" fill="white"/><text x="46" y="25" font-weight="bold">'+kind+' / '+unit+'</text><path stroke="#A3B0BC" fill="none" d="M49 42V225H629"/><path fill="none" stroke="#1649AB" stroke-width="2" d="'+path+'"/>'+
      Array.from({length:6},(_,j)=>'<text text-anchor="middle" x="'+(49+j*116)+'" y="250">'+num(reverse?hi-(hi-lo)*j/5:lo+(hi-lo)*j/5,2)+'</text>').join('')+'</svg>';
    el('Plot').innerHTML=svg;
    el('Meta').textContent='Weights · '+combined.weights.map(([k,p])=>k+' = '+num(100*p,2)+'%').join(' / ');
    if(vib&&kind==='IR'&&!mix)el('Plot').firstChild.onclick=e=>{
      const b=e.currentTarget.getBoundingClientRect(),x=((e.clientX-b.left)/b.width*680-49)/580;
      const f=hi-(hi-lo)*x;
      const i=vib.modes.reduce((j,m,k)=>Math.abs(m.frequency-f)<Math.abs(vib.modes[j].frequency-f)?k:j,0);
      globalThis.presentVibration(vib);$('#dynMode').value=i;$('#dynMode').onchange();
    };
  }
  el('Kind').onchange=setKind;setKind();
  el('Log').onchange=async()=>{try{const f=el('Log').files[0];if(f){if(f.size>64*1024**2)throw Error('Up to 64 MiB.');vib=null;parse(await f.text())}}catch(e){notify(e.message)}};
  bind('labMix',()=>plot(false));bind('labCombine',()=>plot(true));
  bind('labAdd',()=>{
    const energy=val('Energy');if(!Number.isFinite(energy))throw Error('Enter a conformer energy in Ha.');
    const text=el('Lines').value.trim(),ids=new Set(text.split('\n').map(x=>x.split(',')[0].trim()));
    let id=1;while(ids.has(String(id)))id++;
    el('Lines').value=(text?text+'\n':'')+signal().map(([x,y])=>[id,energy,x,y].join(', ')).join('\n')+'\n';
  });
  bind('labQH',()=>{const a=LabData.entropy(el('Freq').value.trim().split(/[\s,]+/).map(Number),val('Temp'),val('Cut'));el('S').textContent='S vib = '+num(a.harmonic,3)+' → '+num(a.corrected,3)+' J mol⁻¹ K⁻¹ · ΔG = '+num(a.deltaG,4)+' kJ/mol'});
  bind('labRot',()=>{const a=LabData.rotor(el('Rotor').value,val('Temp'),val('I'),val('Sigma'));el('RotResult').textContent='q = '+num(a.q,4)+' · S = '+num(a.S,3)+' J mol⁻¹ K⁻¹ · F = '+num(a.F,4)+' kJ/mol'});
  for(const k of ['CSV','SVG','PNG','XLS'])bind('lab'+k,()=>{
    if(!combined){
      const a=Object.entries(data).filter(([,v])=>v.length).flatMap(([key,v])=>(key==='g'?[v]:v).map(x=>[key,...x,...Array(4-x.length).fill(null)]));
      if(!a.length||k==='SVG'||k==='PNG')throw Error('Plot a spectrum first.');
      const h=['Property','Index or x','Element or y','Value','Isotropic'];
      if(k==='XLS')download('properties.xlsx',EnergyBook.table({name:'Aether properties',headers:h,rows:a}));else download('properties.csv',[h,...a].map(x=>x.join(',')).join('\r\n'));return;
    }
    const headers=[kind==='UV'?'λ / nm':kind==='NMR'?'δ / ppm':'ν / cm⁻¹','Intensity'];
    if(k==='SVG'||k==='PNG'){
      const xLabel={NMR:'Chemical shift, δ (ppm)',UV:'Wavelength (nm)',IR:'Wavenumber (cm⁻¹)',Raman:'Raman shift (cm⁻¹)'}[kind];
      const chart=AetherPlot.svg({xLabel,yLabel:'Intensity (arb. units)',reverseX:['IR','NMR'].includes(kind),zeroY:true,series:[AetherPlot.pairs(combined.values)]});
      if(k==='PNG')return AetherPlot.downloadPNG(chart,kind+'.png').catch(e=>notify(e.message));
      download(kind+'.svg',chart,'image/svg+xml');
    }
    if(k==='CSV')download(kind+'.csv',[headers,...combined.values].map(v=>v.join(',')).join('\r\n'),'text/csv');
    if(k==='XLS')download(kind+'.xlsx',EnergyBook.profile({name:kind,headers,rows:combined.values,xCol:0,yCol:1,unit:'Intensity'}));
  });
  if(initial)parse(initial);else if(vib)display({IR:vib.modes.filter(x=>x.frequency>0&&Number.isFinite(x.intensity)).map(x=>[x.frequency,x.intensity])},vib.energy,vib.converged);
}
globalThis.openSpectra=openSpectra;
actions.specLab=()=>openSpectra(sourceText()||'',modes());
actions.modeEnsemble=()=>openSpectra('',modes());
actions.nextStudy=()=>{
  const {m,result:r}=state,items=[],light=m.atoms.every(a=>Molecule.elements.indexOf(a.el)<=18),s=view.selected;
  const choose=(k,label,sub)=>items.push(choice(k,'',label,esc(sub)));
  if(s.length)choose('precision',t('Edit selection','選択を編集'),s.map(i=>m.atoms[i].el+(i+1)).join(' · '));
  if(r)choose('auditResult',t('Check results','結果の検証'),(r.method||level())+' · '+num(r.energy,8)+' Ha');
  if(r?.orbitals?.length)choose('orbitalDiagram',t('Orbital diagram','軌道エネルギー図'),'Excel · SVG · PNG');
  if(modes()||m.source)choose('specLab',t('Analyze spectra','分光解析'),'NMR · Raman · IR · UV–Vis');
  if(m.atoms.length>=2&&light){
    choose('pathways',t('Explore a reaction','反応を探索'),'NEB · TS · IRC');
    choose('pes',t('Scan distances','距離をスキャン'),'PES · 1D / 2D');
    if(m.atoms.length>=4)choose('conformers',t('Conformers','配座を探索'),'Torsion scan');
  }
  choose('jobs',t('Research calculations','研究計算'),'PySCF · ORCA · Psi4');
  choose('recipes',t('Specialist methods','専門計算'),'Generate inputs');
  show(t('Next calculation','次の計算'),'',named()+(store.lastForm?'<p>'+t('Last settings','直近の条件')+' · '+esc(store.lastForm)+'</p>'+btn('conditions',t('Resume settings','条件を開く')):'')+'<div class="list">'+items.join('')+'</div>');
};
})();
