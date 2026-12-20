;(()=>{
'use strict';
const t=(a,b)=>globalThis.interfaceLanguage==='ja'?b:a;
const el=k=>document.getElementById('mat'+k), E=v=>esc(String(v));
const fmt=(x,n=4)=>Number.isFinite(x)?Number(x.toFixed(n)).toString():'—';
const clay=['#2459bd','#ca457e','#07867d','#a16816','#7d57c6','#485261'];
const button=(k,title,main=false)=>'<button type="button" class="btn '+(main?'primary':'')+'" id="mat'+k+'">'+E(title)+'</button>';
const toJSON=(name,v)=>download(name+'.json',JSON.stringify(v,null,2),'application/json');
const toCSV=rows=>rows.map(row=>row.map(x=>typeof x==='number'?x:'"'+String(x??'').replace(/^[\s]*[=+\-@]/,v=>"'"+v).replaceAll('"','""')+'"').join(',')).join('\r\n');
function plot({x,xLabel,yLabel,series,gapMark}){
 if(!Array.isArray(x)||!x.length||!x.every(Number.isFinite)||!series?.length||series.length>80)throw Error('Missing chart data');
 const all=series.flatMap(a=>a.values);
 if(!series.every(a=>a.values.length>0&&a.values.length<=x.length)||!all.every(Number.isFinite))throw Error('Incomplete series');
 let x0=Infinity,x1=-Infinity,lo=Infinity,hi=-Infinity;
 for(const v of x){x0=Math.min(x0,v);x1=Math.max(x1,v)}
 for(const v of all){lo=Math.min(lo,v);hi=Math.max(hi,v)}
 const pad=hi===lo?Math.max(.5,Math.abs(hi)*.04):.07*(hi-lo);
 lo-=pad;hi+=pad;
 if(x1===x0){x0-=.5;x1+=.5}
 const X=v=>+(85+(v-x0)*448/(x1-x0)).toFixed(2),Y=v=>+(256-(v-lo)*195/(hi-lo)).toFixed(2);
 let svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 560 312"><rect width="560" height="312" rx="8" fill="#fff"/><g fill="#28374d" font-family="Arial,sans-serif" font-size="12">';
 svg+='<text x="14" y="21">'+E(yLabel)+'</text><text x="295" y="302" text-anchor="middle">'+E(xLabel)+'</text>';
 for(let i=0;i<5;i++){
  const z=lo+(hi-lo)*i/4,k=x0+(x1-x0)*i/4;
  const tick=gapMark&&i===0?'Γ':gapMark&&i===4?'X':+k.toPrecision(4);
  svg+='<path stroke="#e1e6ee" d="M85 '+Y(z)+'H533"/><text x="76" y="'+(Y(z)+4)+'" text-anchor="end">'+(+z.toPrecision(5))+'</text><text x="'+X(k)+'" y="275" text-anchor="middle">'+tick+'</text>';
 }
 series.forEach(({label,values},i)=>{
  const ink=series.length===1?'#191919':clay[i%clay.length];
  if(i<5&&series.length<=5)svg+='<text x="'+(80+i*94)+'" y="43" fill="'+ink+'">● '+E(String(label).slice(0,12))+'</text>';
  svg+='<polyline stroke="'+ink+'" fill="none" stroke-width="1.85" points="'+values.map((z,j)=>X(x[j])+','+Y(z)).join(' ')+'"/>';
  if(x.length<16)svg+=values.map((z,j)=>'<circle cx="'+X(x[j])+'" cy="'+Y(z)+'" r="3.5" fill="'+ink+'"/>').join('');
 });
 if(gapMark){
  const x=X(gapMark.x),y=Y(gapMark.ev),base=Y(0),toLeft=x>375;
  svg+='<path stroke="#445165" stroke-dasharray="4 3" fill="none" d="M85 '+base+'H'+x+'V'+y+'"/>'+
    '<circle cx="'+x+'" cy="'+y+'" r="5.6" fill="none" stroke="'+clay[1]+'" stroke-width="1.5"/>'+
    '<text text-anchor="'+(toLeft?'end':'start')+'" x="'+(x+(toLeft?-11:11))+'" y="'+((base+y)/2+4)+'" font-weight="bold">KS  '+fmt(gapMark.ev,4)+' eV</text>';
 }
 return svg+'</g></svg>';
}
function exportPlot(a){
  if(a.bars){
    const {labels,states,withJump}=a.bars,x=states.map((_,i)=>i),ks=states.map(s=>s.ksEV);
    const series=[{x,y:ks,label:'KS gap',type:'bars'}];
    if(withJump)series.push({x,y:states.map(s=>s.gapEV),base:ks,label:'Exchange discontinuity Δx',type:'bars',color:'#00796a'});
    return AetherPlot.svg({xTicks:x.map(i=>[i,labels[i]]),xRange:[-.5,x.length-.5],yLabel:'Band gap (eV)',series});
  }
  if(a.changes)return AetherPlot.svg({xTicks:[[0,'KS'],[1,'Δx'],[2,'Total']],xRange:[-.5,2.5],guideY:0,yLabel:'LiD − LiH (meV)',
    series:a.changes.map((v,i)=>({x:[i],y:[v],type:'bars'}))});
  if(a.map)return AetherPlot.svg({xLabel:'k₁ (grid index)',yLabel:'k₂ (grid index)',xRange:[-.5,a.map.length-.5],yRange:[-.5,a.map.length-.5],
    width:1050,height:900,map:{values:a.map,label:'Ω(k)',diverging:true}});
  return AetherPlot.svg({...a,markers:a.x.length<16,legend:a.series.length<=8,
    xTicks:a.xLabel==='Γ → X'?[[0,'Γ'],[1,'X']]:undefined,
    series:a.series.map(({values,label})=>({x:a.x.slice(0,values.length),y:values,label}))});
}
function berry(a){
 if(!Array.isArray(a)||!a.length||a.length>80||!a.every(v=>v.length===a.length&&v.every(Number.isFinite)))throw Error('Invalid curvature map');
 const max=Math.max(1e-14,...a.flat().map(Math.abs)),d=245/a.length;
 let svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 560 310"><rect width="560" height="310" rx="8" fill="white"/><g font-family="Arial,sans-serif" font-size="13" fill="#213550"><text x="40" y="30">Ω(k)</text><text x="115" y="155">k₂</text><text x="270" y="294">k₁</text>';
 a.forEach((v,i)=>v.forEach((z,j)=>{
  svg+='<rect x="'+(152+i*d)+'" y="'+(21+(a.length-1-j)*d)+'" width="'+(d+.3)+'" height="'+(d+.3)+'" fill="'+(z>=0?'#d42664':'#134db4')+'" opacity="'+(.045+.95*Math.sqrt(Math.abs(z)/max))+'"><title>'+E(z)+'</title></rect>';
 }));
 return svg+'<text x="421" y="110" fill="#d42664">+ '+fmt(max)+'</text><text x="421" y="150">0</text><text x="421" y="190" fill="#134db4">− '+fmt(max)+'</text><text x="420" y="237">√|Ω|</text></g></svg>';
}
const gapExamples=()=>({diamond:packageResources.gapDiamond,LiH:packageResources.gapLiH,...packageResources.gapSolids});
const gapMethods=['GLLB-SC','PBE','PBEsol','LDA','PBE+Δx','PBEsol+Δx'];
const gapBases=['szv','dzvp','tzvp','tzv2p','qzv2p','qzv3p'].map(b=>'gth-'+b);
const gapPseudos=['gth-pbe','gth-pade'];
function gapRequest(q){
 const carbon=['diamond','Si'].includes(q.crystal);
 if(q.kind!=='gapResponse'||!Object.hasOwn(gapExamples(),q.crystal))throw Error(t('Select a crystal.','結晶を選択してください。'));
 // These are the solver defaults for a partial JSON request. The recorded LiH example uses FFT 52.
 const defaults={kind:'gapResponse',crystal:q.crystal,lattice:gapExamples()[q.crystal].request.lattice,method:'GLLB-SC',basis:'gth-dzvp',pseudo:'gth-pbe',
  mesh:4,fft:carbon?40:q.crystal==='LiH'?48:64,isotopes:q.crystal==='LiH',edgeSteps:carbon?12:0,toleranceHa:1e-8,maxCycles:80,cores:1,memoryMB:2048,maxSeconds:600};
 if(Object.keys(q).some(k=>!Object.hasOwn(defaults,k)))throw Error(t('Unknown gap option.','未対応のギャップ計算条件があります。'));
 const v={...defaults,...q};
 if(!gapMethods.includes(v.method)||!gapBases.includes(v.basis)||!gapPseudos.includes(v.pseudo))throw Error(t('Check the method, basis and pseudopotential.','手法・基底・擬ポテンシャルを確認してください。'));
 for(const [k,min,max,step] of [['mesh',2,14,2],['fft',24,88,4],['edgeSteps',0,80,1],['maxCycles',3,250,1],['cores',1,16,1],
  ['memoryMB',256,8192,1],['maxSeconds',1,Number.MAX_SAFE_INTEGER,1],['lattice',3,6.5],['toleranceHa',1e-11,1e-6]]){
  if(!Number.isFinite(v[k])||v[k]<min||v[k]>max||(step&&v[k]%step!==0))
    throw Error((labels[k]?t(...labels[k]):k)+' · '+min+'–'+max+(step?t(' in steps of ','、刻み ')+step:''));
 }
 if(typeof v.isotopes!=='boolean'||(q.crystal!=='LiH'&&v.isotopes)||(!carbon&&v.edgeSteps!==0))
  throw Error(t('Use H/D only with LiH and Γ–X only with diamond or Si.','H/D は LiH、Γ–X はダイヤモンドと Si 専用です。'));
 return v;
}
function gapBars({labels,states,withJump}){
 const top=Math.max(...states.map(s=>s.gapEV)),width=v=>384*v/top;
 const h=states.length===1?138:250;
 let svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 560 '+h+'" role="img"><title>'+t('Gap components','ギャップの内訳')+'</title>'+
 '<rect width="560" height="'+h+'" rx="8" fill="#fff"/><g fill="#28374d" font-family="Arial,sans-serif" font-size="13">'+
 '<circle cx="23" cy="24" r="5" fill="'+clay[0]+'"/><text x="35" y="29">'+t('KS gap','KS ギャップ')+'</text>'+
 (withJump?'<circle cx="160" cy="24" r="5" fill="'+clay[2]+'"/><text x="172" y="29">'+t('Exchange discontinuity Δx','交換の不連続性 Δx')+'</text>':'')+
 '<text x="540" y="29" text-anchor="end">eV</text>';
 states.forEach((s,i)=>{
  const y=52+i*56;
  svg+='<text x="16" y="'+(y+20)+'">'+E(labels[i])+'</text>';
  for(const [v,x,color] of [[s.ksEV,75,clay[0]],[s.discontinuityEV,75+width(s.ksEV),clay[2]]]){
   if(v<=0)continue;
   svg+='<rect x="'+x+'" y="'+y+'" width="'+width(v)+'" height="31" fill="'+color+'"><title>'+fmt(v,7)+' eV</title></rect>';
   if(width(v)>62)svg+='<text x="'+(x+width(v)/2)+'" y="'+(y+20)+'" text-anchor="middle" fill="#fff">'+fmt(v,4)+'</text>';
  }
  svg+='<text x="540" y="'+(y+20)+'" font-weight="bold" text-anchor="end">'+fmt(s.gapEV,5)+'</text>';
 });
 return svg+'<text x="75" y="'+(h-18)+'">0</text><path d="M75 '+(h-37)+'h384" stroke="#c3ccda"/><text x="459" y="'+(h-18)+'" text-anchor="end">'+fmt(top,5)+'</text></g></svg>';
}
function isotopeBars(values){
 const top=Math.max(1e-8,...values.map(Math.abs)),scale=154/top;
 const labels=['KS','Δx',t('Total','合計')];
 let svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 560 220" role="img"><title>LiD − LiH</title>'+
  '<rect width="560" height="220" rx="8" fill="#fff"/><g fill="#28374d" font-family="Arial,sans-serif" font-size="13">'+
  '<text x="18" y="26">LiD − LiH (meV)</text><path d="M260 34 V190" stroke="#99a6ba"/><text x="260" y="204" text-anchor="middle">0</text>';
 values.forEach((v,i)=>{
  const y=43+i*50;
  svg+='<text x="18" y="'+(y+19)+'">'+labels[i]+'</text><rect x="'+(260+Math.min(0,v*scale))+'" y="'+y+'" width="'+Math.abs(v*scale)+'" height="29" fill="'+[clay[0],clay[2],'#26364f'][i]+'"/>'+
   '<text x="541" y="'+(y+19)+'" text-anchor="end">'+(v>0?'+':'')+fmt(v,4)+'</text>';
 });
 return svg+'</g></svg>';
}
function gapWarning(w){
 if(w==='Sampled electronic gap. No finite-temperature, exciton or full electron–phonon corrections.')
  return t(w,'標本点の電子ギャップです。温度・励起子・完全な電子フォノン補正は含みません。');
 if(w==='H/D uses a localized, mean-field nuclear orbital. Li remains fixed.')
  return t(w,'H / D は局在した核軌道の平均場近似です。Li は固定しています。');
 return w;
}
function render(r,request,source,sample){
 const series=sample?.meshSeries;
 const chart={},add=(name,xLabel,yLabel,x,series)=>chart[name]={xLabel,yLabel,x,series:Object.entries(series).map(([label,values])=>({label,values}))};
 let headline='',sub='',columns=[],rows=[];
 if(r.kind==='gapResponse'){
  const p=gapRequest(request),carbon=p.crystal==='diamond',withJump=p.method==='GLLB-SC'||p.method.endsWith('+Δx');
  if(r.format!=='aether.gap-response.v1'||!r.converged||JSON.stringify(gapRequest(r.settings))!==JSON.stringify(p))
   throw Error(t('Result does not match the input.','結果と入力条件が一致しません。'));
  const ids=p.isotopes?['clamped','H','D']:['clamped'],states=ids.map(id=>r.states[id]);
  const labels=[t('Fixed','固定核'),'LiH','LiD'];
  const delta=p.isotopes?1000*(states[2].gapEV-states[1].gapEV):null;
  if(states.some(s=>![s.ksEV,s.discontinuityEV,s.gapEV,s.residualHa].every(Number.isFinite)||s.ksEV<=0||s.discontinuityEV<0||
   ![s.vbmK,s.cbmK].every(k=>Array.isArray(k)&&k.length===3&&k.every(Number.isFinite))||s.residualHa<0||
   Math.abs(s.gapEV-s.ksEV-s.discontinuityEV)>1e-8||s.residualHa>p.toleranceHa||(!withJump&&s.discontinuityEV!==0))||
   (p.isotopes&&(!Number.isFinite(r.deltaGapMeV)||Math.abs(delta-r.deltaGapMeV)>1e-6)))
    throw Error(t('Inconsistent energies or SCF residual.','エネルギーまたは SCF 残差が整合しません。'));
  headline=p.isotopes?'LiD − LiH   '+(delta>0?'+':'')+fmt(delta,3)+' meV':(carbon?t('Diamond','ダイヤモンド'):p.crystal)+'   '+fmt(states[0].gapEV,6)+' eV';
  sub=p.method+' · '+p.basis.toUpperCase()+' · '+r.symmetryK+' / '+r.fullK+' k · '+fmt(r.elapsedSeconds,2)+' s · '+
   t('SCF converged. Physical accuracy unverified.','SCF 収束。物性値の精度は未確定です。');
  if(p.method.endsWith('+Δx'))sub+=' '+t('One-shot exchange estimate on semilocal orbitals.','半局所軌道から交換の寄与を一度だけ推定した試験値です。');
  columns=[t('Nuclei','核'),'KS (eV)','Δx (eV)',t('Gap (eV)','ギャップ (eV)'),'SCF'];
  rows=states.map((s,i)=>[labels[i],s.ksEV,s.discontinuityEV,s.gapEV,s.iterations]);
  if(p.edgeSteps){
   if(r.path?.length!==p.edgeSteps+1||r.path.some((row,i)=>row.length!==3||!row.every(Number.isFinite)||Math.abs(row[0]-i/p.edgeSteps)>1e-8))
    throw Error(t('Incomplete Γ–X line scan.','Γ–X の走査が不完全です。'));
   const key=t('Γ → X · KS bands','Γ → X · KS バンド');
   add(key,'Γ → X','KS · E − VBM (eV)',r.path.map(row=>row[0]),
    {[t('Valence','価電子帯')]:r.path.map(row=>row[1]),[t('Conduction','伝導帯')]:r.path.map(row=>row[2])});
   const [q,,ev]=r.path.reduce((a,b)=>a[2]<b[2]?a:b);
   if(Math.abs(ev-states[0].ksEV)<1e-5&&Math.abs(r.path[0][1])<1e-5)chart[key].gapMark={x:q,ev};
  }
  const csv=[['Crystal','State','KS (eV)','Exchange discontinuity (eV)','Gap (eV)','D minus H (meV)','RMS per axis (Å)','SCF cycles','SCF residual (Ha)',
    'VBM k1','VBM k2','VBM k3','CBM k1','CBM k2','CBM k3','Method','Basis','Pseudo','Lattice (Å)','k mesh','FFT','Physical convergence','Source'],
    ...states.map((s,i)=>[p.crystal,ids[i],s.ksEV,s.discontinuityEV,s.gapEV,ids[i]==='D'?delta:null,s.rmsAxisAngstrom,s.iterations,s.residualHa,
      ...s.vbmK,...s.cbmK,p.method,p.basis,p.pseudo,p.lattice,p.mesh,p.fft,r.physicalConvergence,source])];
  chart[t('Gap components','ギャップの内訳')]={bars:{labels,states,withJump},csv};
  if(p.isotopes){
   const changes=[1000*(states[2].ksEV-states[1].ksEV),1000*(states[2].discontinuityEV-states[1].discontinuityEV),delta];
   chart[t('Isotope shift · LiD − LiH','同位体差 · LiD − LiH')]={changes,
    csv:[['LiD minus LiH','KS (meV)','Exchange discontinuity (meV)','Total (meV)','Method','Basis','Lattice (Å)','k mesh','FFT','Source'],
      ['D minus H',...changes,p.method,p.basis,p.lattice,p.mesh,p.fft,source]]};
  }
 }else if(r.kind==='salmon'){
  const measured=r.status==='parsed'||r.status==='failed',v=r.results||{};
  headline=measured?t('SALMON · imported results','SALMON · 読み込み結果'):t('SALMON · input ready','SALMON · 外部計算用の入力');
  sub=measured?[(v.converged===true?t('Converged','収束'):v.converged===false?t('Not converged','未収束'):t('SCF status unknown','収束情報なし')),Number.isFinite(v.totalEnergyEV)?fmt(v.totalEnergyEV,8)+' eV':'',Number.isFinite(v.gapEV)?'KS '+fmt(v.gapEV,5)+' eV':''].filter(Boolean).join(' · '):
   t('Prepared only. Supply the pseudopotentials and run SALMON separately.','入力を作成しました。擬ポテンシャルを用意し、外部の SALMON で実行します。')+' '+r.requiredFiles.join(', ');
  if(r.runId)sub+=' · '+r.runId;
  if(r.status==='failed')headline=t('SALMON · failed','SALMON · 実行失敗');
  if(r.dc){
   sub+=' · '+r.dc.ranks+' MPI · '+(r.dc.solver?'DC-LCFO / '+r.dc.solver:'DC-DFT');
   if(v.dc)sub+=' · '+t('DC residual','DC 残差')+' '+Number(v.dc.residual).toExponential(3)+
    (Number.isFinite(v.dc.refinementDeltaEV)?' · ΔE '+Number(v.dc.refinementDeltaEV).toPrecision(5)+' eV':'');
  }
  columns=r.table.columns;rows=r.table.rows.slice(0,40);
  if(r.table.rows.length>rows.length)sub+=t(' · First 40 rows shown',' · 先頭40行を表示');
  for(const p of r.plots){
   if(!Array.isArray(p.x)||!p.x.every(Number.isFinite)||!Array.isArray(p.series)||
      !p.series.every(z=>Array.isArray(z.values)&&z.values.length===p.x.length&&z.values.every(Number.isFinite)))
      throw Error(t('Check the SALMON data columns.','SALMON のデータ列を確認してください。'));
   const clean=s=>String(s).replace(/\[none\]$/i,'').replace(/\[([^\]]+)\]$/, ' ($1)');
   const axes=p.series.map(z=>String(z.label).match(/_([xyz])(?=[)\[/])/)?.[1]);
   const vector=axes.every(Boolean)&&new Set(axes).size===axes.length;
   const title=vector?String(p.title).replace(/_[xyz](?=[)/]|$)/,'')+' · '+axes.join(', '):String(p.title);
   chart[title]={title,xLabel:clean(p.xLabel),yLabel:clean(p.yLabel),x:p.x,
     series:p.series.map(({label,values},i)=>({label:vector?axes[i]:clean(label),values})),
     csv:[[p.xLabel,...p.series.map(z=>z.label)],...p.x.map((x,j)=>[x,...p.series.map(z=>z.values[j])])]};
  }
 }else if(r.kind==='localNEO'){
  const q=new Set(r.quantumIndices),n=r.clusterCount;
  headline=r.converged?'D − H   '+fmt(r.deltaEnergyMeV,4)+' meV':r.atomCount.toLocaleString()+' → '+n+' · '+r.quantumCount+' H';
  sub=(r.embedding?t('Embedded region · polarization residual','外部場と分極 · 残差')+' '+Math.max(...Object.values(r.controls).map(x=>x.polarizationResidual)).toExponential(2):t('Isolated region · no embedding','切り出し領域のみ・環境の埋め込みなし'))+' · '+n+' / '+r.atomCount+' · '+r.quantumCount+' H'+(r.converged?' · '+r.basis+' · H '+fmt(r.hEnergyHa,8)+' Ha · D '+fmt(r.dEnergyHa,8)+' Ha':'');
  columns=[t('Site','サイト'),t('Atom','元素'),t('Nucleus','核'),'x (Å)','y (Å)','z (Å)','r (Å)'];
  rows=r.clusterAtoms.map(({el,x,y,z},i)=>[r.clusterIndices[i],el,q.has(r.clusterIndices[i])?'H / D':'—',x,y,z,Math.hypot(x-r.centerA[0],y-r.centerA[1],z-r.centerA[2])]);
  const radii=rows.map(a=>[a.at(-1),q.has(a[0])]).sort((a,b)=>a[0]-b[0]);let nq=0;
  add(t('Region size','中心からの範囲'),'r (Å)',t('Sites','サイト数'),radii.map(a=>a[0]),{[t('All','全原子')]:radii.map((_,i)=>i+1),[t('Quantum H','量子水素')]:radii.map(a=>nq+=Number(a[1]))});
 }else if(r.kind==='periodicNEO'){
  const names=['clamped','H','D'],v=names.map(k=>r[k]);
  headline='D − H   '+fmt(r.deltaGapMeV,3)+' meV';
  sub=[r.settings.angular?'NEO · s'+Object.keys(r.settings.angular).join(''):'NEO · s',r.settings.epc!=='none'&&r.settings.epc,r.mesh.join(' × '),r.acceleration?.predictions?'GPU → FP64':null].filter(Boolean).join('   /   ');
  if(r.acceleration?.electronicSolver)sub+=' · '+[r.acceleration.electronicSolver,r.acceleration.pairMode,r.acceleration.estimatedPeakMiB+' MiB'].join(' / ');
  if(r.acceleration?.solverStats?.finalChecks){
   const f=r.acceleration.solverStats;
   sub+=' · '+t('Accepted','採用')+' '+f.accepted+' · '+t('Fallbacks','通常解法へ復帰')+' '+f.fallbacks+' · '+t('Full checks','全行列で検証')+' '+f.finalChecks+' · ΔP '+Number(f.finalProjectorError).toExponential(2);
  }
  if(r.geometry)sub+=' · '+r.geometry.isotope+' · '+(r.geometry.converged?t('Geometry converged','構造収束済み'):t('Geometry unresolved','構造未収束'));
  sub+=' · '+t('Sampled KS gap. Check mesh and basis.','標本点の KS ギャップ。k 点と基底の収束確認が必要です。');
  columns=['State','Gap (eV)','Energy (Ha)','RMS (Å)','SCF'];
  rows=v.map((q,i)=>[names[i],q.gapEV,q.energyHa,q.sites.map(x=>fmt(x.rmsA,6)).join(' / '),q.trace.length]);

  if(r.comparison&&r.preview){
   add(t('Basis and k mesh','基底と k 点格子'),'N  (N × N × N)','D − H (meV)',[4,8,12],r.comparison);
   sub+=' · '+t('At 8³ the independent plane-wave check gave +74.267 meV. The low-temperature optical estimate is +103 meV. Physical accuracy remains unresolved.',
     '8³ の独立平面波計算は +74.267 meV。低温の光学測定に基づく推定は +103 meV。物理精度は未確定です。');
  }
  if(r.geometry){
    const steps=r.geometry.evaluations;
    add(t('Optimization','最適化'),t('Energy evaluation','評価回数'),'max |∇E| (Ha/bohr)',steps.map((v,i)=>i+1),{[r.geometry.isotope]:steps.map(x=>x.maxGradientHaBohr)});
  }
  if(r.settings.angular){
    add(t('Angular populations','角運動量別の寄与'),'ℓ    (0 s · 1 p · 2 d · 3 f)','Population',[0,1,2,3],Object.fromEntries(['H','D'].flatMap(k=>r[k].sites.map(n=>[k+' #'+n.atom,['s','p','d','f'].map(s=>n.angularPopulation[s]??0)]))));
  }else add(t('Nuclear density','核密度'),t('Radius (Å)','中心からの距離 (Å)'),'4πr²ρ(r)  (Å⁻¹)',Array.from({length:151},(_,i)=>i/300),Object.fromEntries(['H','D'].flatMap(k=>r[k].sites.map(n=>[k+' #'+n.atom,Array.from({length:151},(_,i)=>{
   const a=i/300/.529177210903;
   const phi=n.coefficients.reduce((s,c,j)=>{const z=r.settings.exponents[j];return s+c*(2*z/Math.PI)**.75*Math.exp(-z*a*a)},0);
   return 4*Math.PI*a*a*phi*phi/.529177210903;
  })]))));
  if(v.every(m=>m.gradientHaBohr)){
    add(t('Energy gradient','エネルギー勾配'),t('Atom number','原子番号'),'|∇E| (Ha/bohr)',v[0].gradientHaBohr.map((a,i)=>i+1),Object.fromEntries(v.map((q,i)=>[names[i],q.gradientHaBohr.map(g=>Math.hypot(...g))])));
  }
  const n=Math.max(...v.map(q=>q.trace.length));
  add('SCF',t('Iteration','反復'),'log₁₀ residual (Ha)',Array.from({length:n},(_,i)=>i+1),Object.fromEntries(v.map((q,i)=>[names[i],q.trace.map(it=>Math.log10(Math.max(1e-16,it.residualHa)))])));
  if(series){
   sub+=' · '+(r.settings.symmetry==='rocksalt'?t('Mesh unresolved · band edge moves.','格子未収束。バンド端が移動します。'):t('Mesh not converged. The sign changes.','格子未収束。符号が反転します。'));
   add(t('Mesh test','k点収束'),'N  (N × N × N)','D − H (meV)',series.map(a=>a[0]),{'ΔEg':series.map(a=>a[1])});
   if(sample.basisSeries){
    const data=sample.basisSeries;
    add(t('Basis test','基底比較'),'N  (N × N × N)','D − H (meV)',data.map(a=>a[0]),{'SZV':data.map(a=>a[1]),'DZVP':data.map(a=>a[2]),'DZVP · 9s':data.map(a=>a[3])});
    sub+=' · '+t('Basis unresolved.','基底未収束。');
   }
   add(t('Band edges','ギャップ比較'),'N  (N × N × N)','Eg (eV)',series.map(a=>a[0]),{Clamped:series.map(a=>a[2]),H:series.map(a=>a[3]),D:series.map(a=>a[4])});
  }
 }else if(r.kind==='vibronic'){
  headline=r.zeroPointShiftMeV==null?t('Gap correction withheld','ギャップ補正を保留'):'ΔZP   '+fmt(r.zeroPointShiftMeV,2)+' meV';
  sub=r.calculations+' SCF · '+r.supercellAtoms+' atoms · '+fmt(r.staticGapEV)+' eV';
  columns=['T (K)','Gap (eV)','Δ (meV)','Isotope Δ (meV)'];
  rows=(r.curve||[]).map((q,i)=>[q.temperatureK,q.gapEV,q.shiftMeV,r.isotope?.curve?.[i]?.shiftMeV]);
  if(rows.length)add('ΔEg','T (K)','ΔEg (meV)',rows.map(a=>a[0]),{Base:rows.map(a=>a[2]),...(rows.every(a=>Number.isFinite(a[3]))?{Isotope:rows.map(a=>a[3])}:{})});
  if(r.modes?.length&&r.modes.every(q=>Number.isFinite(q.frequencyTHz)))add('Phonons','Mode','ν (THz)',r.modes.map((_,i)=>i+1),{Base:r.modes.map(q=>q.frequencyTHz),...(r.isotope?.modes?.length===r.modes.length?{Isotope:r.isotope.modes.map(q=>q.frequencyTHz)}:{})});
  if(r.modes?.length&&r.modes.every(q=>Number.isFinite(q.gapCouplingMeV)&&Number.isFinite(q.zeroPointShiftMeV))){
    const m=r.modes.map(q=>q.index);
    add(t('Electron–phonon coupling','電子フォノン結合'),'Mode','g (meV)',m,{Gap:r.modes.map(q=>q.gapCouplingMeV)});
    add(t('Zero-point contributions','モード別零点補正'),'Mode','ΔEg (meV)',m,{Base:r.modes.map(q=>q.zeroPointShiftMeV)});
  }
 }else if(r.kind==='opticalBulk'){
  headline=t('Lowest exciton','最低励起')+'   '+fmt(r.lowestExcitonEV)+' eV';
  sub=t('First bright state','最初の明状態')+'  '+fmt(r.brightExcitonEV)+' eV · '+r.nTransitions+' transitions';
  columns=['Root','Energy (eV)','f','Transition'];rows=r.states.map(q=>[q.root,q.energyEV,q.oscillatorStrength,q.leadingLabel]);
  const f=r.spectrum;
  add(t('Absorption','光吸収'),'E (eV)','α (cm⁻¹)',f.energyEV,{BSE:f.absorptionCm,Independent:f.independentAbsorptionCm});
  add(t('Dielectric','誘電関数'),'E (eV)','ε',f.energyEV,{'ε₁':f.epsilon1,'ε₂':f.epsilon2});
 }else if(r.kind==='symmetricScan'){
  headline=r.summary;sub=r.engine;
  const x=r.rows.map(v=>v.distanceA);
  add(t('Energy','エネルギー'),'H–H (Å)','Ha',x,{RHF:r.rows.map(v=>v.energyHa)});
  add(t('Stability','安定性'),'H–H (Å)','Ha',x,{Internal:r.rows.map(v=>v.internalCurvatureHa),External:r.rows.map(v=>v.externalCurvatureHa)});
  columns=['Å','E (Ha)','dE/dR (Ha/Å)','Gap (Ha)','Stable · R','Stable · U'];
  rows=r.rows.map(v=>[v.distanceA,v.energyHa,v.gradientHaPerA,v.gapHa,v.internalStable,v.externalStable]);
 }else if(r.kind==='overlapCI'){
  headline='Overlap-CI · '+fmt(r.energyHa,9)+' Ha';
  sub=r.boundary+' · '+r.basis+' · '+r.groups.length+t(' blocks',' ブロック')+' · '+
    (Number.isFinite(r.errorHa)?t('Difference from FCI','FCI との差')+' '+fmt(r.errorHa*1000,6)+' mHa':t('Full CI not checked','全系 FCI との照合なし'));
  columns=[t('Blocks','ブロック'),t('Electrons','電子数'),t('Orbitals','軌道数'),t('Determinants','行列式数'),t('Weight','係数'),'ΔE (Ha)'];
  rows=r.terms.map(v=>[v.blocks.join(' + '),v.electrons,v.orbitals,v.determinants,v.coefficient,v.coefficient*v.correlationHa]);
  if(rows.length>1)add('ΔE',t('Term','項'),'mHa',rows.map((_,i)=>i+1),{'ΔE':rows.map(a=>1000*a[5])});
 }else if(r.kind==='quantumConformers'){
  const ranks=r.rankings,accepted=r.candidates.filter(a=>a.status==='retained'),trial=r.trialPath;
  const resolved=['same leader','candidate inversion'].includes(r.rankingStatus);
  headline=resolved?(r.rankingStatus==='same leader'?t('Same lowest candidate','H と D で最下位エネルギーの候補が一致'):t('Possible change in lowest candidate','H と D で安定順が変わる候補'))+
    ' · H #'+ranks.H[0].id+' / D #'+ranks.D[0].id:t('H/D order unresolved','H/D の順位は未確定');
  sub=t('Generated → unique → retained','生成 → 重複除去後 → 評価済み')+' · '+r.sampling.samples+' → '+r.sampling.unique+' → '+accepted.length+' · '+r.xc+' / '+r.basis;
  const rel=(id,key)=>{const x=ranks[key].find(a=>a.id===id);return x?x.relativeHa*2625.499639:null};
  columns=['#','DFT (kJ/mol)','RHF (kJ/mol)','H (kJ/mol)','D (kJ/mol)',t('Status','判定')];
  rows=r.candidates.map(v=>[v.id,...['dftHa','rhfHa','H','D'].map(k=>rel(v.id,k)),v.reason||v.status]);
  if(accepted.length>1)add(t('Relative energy','相対エネルギー'),t('Candidate','候補番号'),'kJ/mol',accepted.map(a=>a.id),
    Object.fromEntries(['H','D'].map(k=>[k,accepted.map(a=>rel(a.id,k))])));
  if(trial?.energiesHa?.length>1){
   const e=trial.energiesHa;
   add(t('Trial path','試行経路'),t('Path fraction','経路に沿った割合'),'kJ/mol',e.map((_,i)=>i/(e.length-1)),{DFT:e.map(v=>(v-e[0])*2625.499639)});
   if(trial.H.transmission!=null)sub+=' · WKB T(H) '+trial.H.transmission.toExponential(3)+' / T(D) '+trial.D.transmission.toExponential(3);
   if(trial.H.ratePerSecond!=null)sub+=' · k(H) '+trial.H.ratePerSecond.toExponential(3)+' / k(D) '+trial.D.ratePerSecond.toExponential(3)+' s⁻¹';
  }
 }else if(r.kind==='gfn2Xtb'){
  headline='GFN2-xTB · '+fmt(r.energyHa,10)+' Ha';
  sub=r.evaluations+t(' evaluations',' 回の評価')+' · '+r.restartCount+t(' restarts',' 回の状態再利用')+
    ' · '+r.restartChecks.length+t(' cold checks',' 回の初期化照合')+' · max |g| '+r.maxGradientHaBohr.toExponential(3)+' Ha/bohr';
  const label=({atom,axis})=>request.atoms[atom].el+(atom+1)+axis;
  if(r.hessianHaBohr2){
   const names=r.coordinates.map(label);
   columns=['Ha / bohr²',...names]; rows=r.hessianHaBohr2.map((v,i)=>[names[i],...v]);
   sub+=' · max |H−Hᵀ| '+r.rawAsymmetryHaBohr2.toExponential(2)+' Ha/bohr²';
   add(t('Curvature','曲率'),t('Coordinate','座標'),'Ha / bohr²',rows.map((_,i)=>i+1),{'Hᵢᵢ':rows.map((v,i)=>v[i+1])});
  }else if(r.points){
   columns=[t('Coordinate','座標'),'δ / bohr','E / Ha','ΔE / µHa'];
   rows=r.points.map(p=>[label(p.coordinate),p.offsetBohr,p.energyHa,(p.energyHa-r.energyHa)*1e6]);
   add(t('Displacements','変位'),t('Point','計算点'),'ΔE / µHa',rows.map((_,i)=>i+1),{'ΔE':rows.map(v=>v[3])});
  }else{
   columns=[t('Atom','原子'),'q / e','gx','gy','gz','|g| / Ha bohr⁻¹'];
   rows=r.gradientHaBohr.map((v,i)=>[request.atoms[i].el+(i+1),r.chargesE[i],...v,Math.hypot(...v)]);
   add(t('Gradient','勾配'),t('Atom','原子'),'Ha / bohr',rows.map((_,i)=>i+1),{'|g|':rows.map(v=>v[5])});
  }
 }else if(r.kind==='mp2Derivatives'){
  headline=r.summary;
  sub=r.engine+' · '+request.molecule.basis+' · '+t('Change with step size','変位幅による差')+' '+Number(r.convergence.maxChangeHaBohr2).toExponential(3)+' Ha/bohr² · '+
    (r.converged?t('Numerical check passed','数値検査に合格'):t('Unresolved','未収束'));
  const names=r.coordinates.map(({atom,axis})=>request.molecule.atoms[atom].el+(atom+1)+axis);
  columns=['Ha / bohr²',...names];rows=r.hessianHaBohr2.map((row,i)=>[names[i],...row]);
  if(rows.length>1)add(t('Diagonal curvature','対角成分'),t('Coordinate index','座標番号'),'Ha / bohr²',rows.map((_,i)=>i+1),{'Hᵢᵢ':r.hessianHaBohr2.map((v,i)=>v[i])});
 }else if(r.kind==='tunnelDynamics'){
  headline=r.summary;
  if(r.challenge){
   const next=r.challenge.nextMeasurement;
   headline=t('Held-out tests','検証用の測定')+' · '+r.challenge.models.map(m=>m.model+' '+(m.verdict==='unresolved'?t('unresolved','未判定'):m.mismatchIds.length+'/'+r.challenge.heldOutObservedIds.length)).join(' · ')+t(' mismatches',' 件で不一致');
   if(next)headline+='\n'+t('Test next','次の測定候補')+' · '+next.id+' '+(next.direction==='forward'?'A → B':'B → A')+' · '+t('predicted separation','予測区間の間隔')+' '+fmt(next.minGapPerS)+' s⁻¹';
  }
  sub=t('Held-out mismatches','検証用データとの不一致')+' · '+(r.validation.holdoutMismatchIds.join(', ')||'—')+' · '+r.validation.observationSource;
  columns=[t('Condition','条件'),t('Regime','状態'),t('Splitting (Hz)','分裂 (Hz)'),'A → B (s⁻¹)','B → A (s⁻¹)',t('Comparison','判定'),t('True events','実際の遷移数'),t('Detected','検出数')];
  rows=r.cases.map(c=>[c.id,c.regime,c.scaledSplittingHz,c.forwardPerS,c.reversePerS,c.comparison?.status,c.stm?.trueCountsAB_BA?.join(' / '),c.stm?.detectedCountsAB_BA?.join(' / ')]);
  const measured=r.cases.filter(c=>c.comparison?.forward&&c.comparison?.reverse);
  if(measured.length>1){
   const values=measured.flatMap(c=>[c.comparison.forward,c.comparison.reverse]);
   add(t('Directional rates','方向別の速度'),t('Pairs A → B, B → A in table order','表の順に A → B、B → A の2点ずつ'),'k (s⁻¹)',values.map((_,i)=>i+1),
    {[t('Base model','基本模型')]:values.map(v=>v.predictedPerS),[t('Input data','入力値')]:values.map(v=>v.measuredPerS)});
  }
  for(const c of r.cases){
   const trace=c.stm?.preview;
   if(trace?.length>1){
    add('STM · '+c.id,'t (s)','I (pA)',trace.map(v=>v[0]),{'I':trace.map(v=>v[2])});
    add(t('Detector · ','検出 · ')+c.id,'t (s)',t('State B','状態 B'),trace.map(v=>v[0]),{[t('Simulated','模擬状態')]:trace.map(v=>v[1]),[t('Detected','検出状態')]:trace.map(v=>v[3])});
   }
   if(c.coherent?.timeS?.length>1)add('P(B) · '+c.id,'t (s)','P(B)',c.coherent.timeS,{'P(B)':c.coherent.probabilityB});
  }
 }else if(['instanton','instantonSampling','isotopeSweep','transferRoutes','crystalSymmetry','materialResponse','phaseDiagram','hubbardRing','porous','iceRules','atomPimd','dmrg','targetGrid','solidProperties','latticeResponse','abinitioSOC','mlpSearch','wannierEph','observableStudy','nuclearPath'].includes(r.kind)){
  headline=r.summary;sub=request.model||request.task||r.engine||r.kind;
  if(r.kind==='atomPimd'&&r.statistics?.electronic){
   const s=r.statistics.electronic;
   sub+=' · '+s.method+' / '+s.basis+' · '+s.scfCalls+' SCF · '+s.warmStarts+t(' warm starts',' 回の密度再利用');
   if(s.coldChecks)sub+=' · '+s.coldChecks+t(' cold checks',' 回の再検算')+' · max |ΔF| '+Number(s.maxAuditForceEVPerA).toExponential(2)+' eV/Å';
  }
  if(r.kind==='dmrg'){
   if(r.details?.orbitalMethod){
    sub+=' · '+r.details.orbitalMethod;
    if(Number.isFinite(r.details.nevpt2EnergyHa))headline+='   ·   + NEVPT2  '+r.details.nevpt2EnergyHa.toFixed(9)+' Ha';
   }
   sub+=r.converged?t(' · Sweep checks passed',' · スイープ収束条件を満たす'):t(' · Unresolved',' · 未収束');
   sub+=r.errorHa==null?t(' · No exact check',' · 厳密解との照合なし'):t(' · Error vs exact ',' · 厳密解との差 ')+Math.abs(r.errorHa).toExponential(2)+' Ha';
  }
  if(r.kind==='targetGrid'){
   sub=t('Tolerance ','許容差 ')+request.toleranceEV+' eV';
   if(r.validation)sub+=t(' · Max reference residual ',' · 参照点の最大誤差 ')+r.validation.maxProbeErrorEV.toExponential(2)+' eV'+t(' · Basis unresolved',' · 基底未収束');
   else if(r.lowerEV!=null)sub+=t(' · Grid interval width ',' · 格子内の区間幅 ')+Math.max(0,r.upperEV-r.lowerEV).toExponential(2)+' eV';
   if(r.audit)sub+=t(' · Full grid error ',' · 全点との差 ')+r.audit.absoluteErrorEV.toExponential(2)+' eV';
   if(r.bestDistanceA!=null)sub+=t(' · Best sampled length ',' · 最小点の距離 ')+fmt(r.bestDistanceA,6)+' Å';
   sub+=' · '+r.engine;
  }
  if(r.kind==='observableStudy'){
   const last=r.history.at(-1),ev=r.evidence;
   sub=last.points+' / '+r.availableGridPoints+' '+t('grid points · ','格子点 · ')+(r.error==null?t('full reference unavailable','全点の参照値なし'):t('error vs full grid ','全点との差 ')+fmt(r.error,9));
   if(r.error!=null&&r.gridAudit?.length===2){
    const worst=Math.max(...r.gridAudit.map(a=>a.maxErrorKJMol??0));
    const failed=worst>r.settings.energyToleranceKJMol||r.error>r.settings.populationTolerance;
    sub+=' · '+t('Max energy error ','最大エネルギー誤差 ')+fmt(worst,5)+' kJ/mol · '+(failed?t('Outside tolerance','許容差超過'):t('Grid checks passed','格子内の許容差を満たす'));
   }
   if(r.settings.replay)sub+=' · '+t('Archived energies. Check the grid spacing.','保存したエネルギーでの検証。格子間隔も確認してください。');
   if(ev?.observables?.changes?.population)sub+=' · '+t('estimated ΔP at half gradient ','勾配半減時の ΔP 推定 ')+fmt(ev.observables.changes.population.halfChange,6);
  }
  ({columns,rows}=r.table);
  if(r.berryCurvature)chart['Ω(k)']={map:r.berryCurvature};
  if(r.kind==='targetGrid'&&request.task==='minimum'&&Array.isArray(r.selected)){
   const pairs=r.selected.map((n,i)=>[request.startA+n*(request.endA-request.startA)/(request.count-1),r.selectedEV[i]]).sort((a,b)=>a[0]-b[0]);
   add(t('Sampled energies','選択点のエネルギー'),t('Distance (Å)','距離 (Å)'),'E (eV)',pairs.map(p=>p[0]),{[t('Selected points','選択点')]:pairs.map(p=>p[1])});
  }
  if(r.chart)chart[request.diamondAO?'Γ → X':r.kind==='targetGrid'?t('Convergence interval','収束区間'):r.chart.yLabel]=r.chart;
  if(['instanton','instantonSampling','transferRoutes','isotopeSweep'].includes(r.kind)){
   sub+=' · '+(r.converged?t('Numerical checks passed','数値検査に合格'):t('Unresolved','未収束'))+t(' · Model only, rate unknown',' · 模型計算、反応速度は未確定');
   if(r.kind==='instanton')headline=t('Fixed endpoints','固定端点')+' · '+r.labels.length+t(' coordinates',' 座標')+' · '+request.durationFs+' fs';
   if(r.kind==='instantonSampling')headline=t('Predicted SD','予測標準偏差')+' · '+fmt(r.priorStd,5)+' → '+fmt(r.posteriorStd,5);
   if(r.kind==='isotopeSweep')headline=r.patterns+t(' arrangements',' 配置')+' · '+r.solves+t(' path solves',' 回の経路計算');
   if(r.kind==='transferRoutes'){
    const bestOrder=iso=>r[iso]?.routes.find(p=>p.id===r[iso].bestRoute)?.crossingGroups?.map(g=>g.join(' + ')).join(' → ');
    if(r.comparison?.possibleOrderChange!=null)
      headline=t('Lowest action found','見つかった最小作用の経路')+' · H  '+bestOrder('H')+'   /   D  '+bestOrder('D');
   }
   for(const iso of ['H','D']){
    if(!r[iso])continue;
    for(const path of r[iso].routes||[r[iso]]){
     const title=iso+(path.id?' · '+path.id:'');
     add(title+t(' · Displacements',' · 変位'),t('Imaginary time (fs)','虚時間 (fs)'),'Δx (Å)',r.imaginaryTimeFs,
      Object.fromEntries(r.labels.map((label,j)=>[label,path.pathA.map(point=>point[j]-path.pathA[0][j])])));
    }
   }
  }
  if(r.kind==='dmrg'&&r.sweeps?.length){
   add(t('Discarded weight','切り捨て重み'),t('Sweep','スイープ'),t('Weight','重み'),rows.map(p=>p[0]),{[t('Maximum','最大')]:rows.map(p=>p[4])});
  }
  if(r.kind==='observableStudy'){
   add(t('Learning curve','学習の推移'),t('Grid points','格子点'),'ΔΔP',r.history.map(h=>h.points),{'ΔΔP':r.history.map(h=>h.contrast),...(r.referenceContrast!=null?{'Full grid':r.history.map(()=>r.referenceContrast)}:{})});
   add(t('Estimated uncertainty','推定不確かさ'),t('Grid points','格子点'),'σ (linearized)',r.history.map(h=>h.points),{'σ':r.history.map(h=>h.linearizedSD)});
  }
  if(r.kind==='latticeResponse'){
   sub+=' · '+t('Exploratory · convergence unresolved','試験計算・物性値は未確定');
   if(r.curve?.length){
    add('Fan / Debye–Waller','T (K)','ΔE (meV)',r.curve.map(v=>v.temperatureK),{Fan:r.curve.map(v=>v.fanAtNewEdgesMeV),DW:r.curve.map(v=>v.dwAtNewEdgesMeV)});
    for(const k of ['electrons','holes']){
     const data=r.curve.filter(v=>Number.isFinite(v[k]?.transport?.mobilityCm2Vs[0][0])&&Number.isFinite(v[k]?.halfWidthTransport?.mobilityCm2Vs[0][0]));
     if(!data.length)continue;
     const sensitive=data.some(v=>v[k].broadeningCheck==='sensitive');
     if(sensitive)sub+=' · '+k+t(' sensitive to width',' は幅に敏感');
     add((k==='electrons'?t('Electrons','電子'):t('Holes','正孔'))+' · μₓₓ','T (K)','μₓₓ (cm²/Vs)',data.map(v=>v.temperatureK),{'η':data.map(v=>v[k].transport.mobilityCm2Vs[0][0]),'η / 2':data.map(v=>v[k].halfWidthTransport.mobilityCm2Vs[0][0])});
    }
   }
  }
  if(r.task==='transport'&&rows.every(a=>a.slice(7,9).every(Number.isFinite)))add(t('Mobility','移動度'),'T (K)','μ (cm²/Vs)',rows.map(a=>a[0]),{Electrons:rows.map(a=>a[7]),Holes:rows.map(a=>a[8])});
 }else throw Error('Unsupported result');
 const keys=Object.keys(chart),container=el('Results');
 if(sample?.basisSeries)keys.unshift(...keys.splice(keys.indexOf(t('Mesh test','k点収束')),1));
 container.innerHTML='<small>'+E(source)+'</small><h3>'+E(headline).replaceAll('\n','<br>')+'</h3><p>'+E(sub)+'</p>'+
   (keys.length>1?select(t('Plot','表示'),'matPlot',Object.fromEntries(keys.map((k,i)=>[i,E(k)]))):'')+
   '<div id="matGraph"></div><div class="qsBar">'+button('Result','JSON')+button('CSV','CSV')+button('SVG','SVG')+button('PNG','PNG')+(r.phononInput?button('FC',t('Force constants','力定数')):'')+'</div>'+
   (rows.length?'<div class="qsScroll"><table><thead><tr>'+columns.map(c=>'<th>'+E(c)+'</th>').join('')+'</tr></thead><tbody>'+rows.map(a=>'<tr>'+a.map(v=>'<td>'+E(typeof v==='number'?+v.toPrecision(7):v??'—')+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>':'')+
   (r.warnings||[]).map(w=>'<p>'+E(r.kind==='gapResponse'?gapWarning(w):w)+'</p>').join('');
 if(['instanton','instantonSampling','transferRoutes','isotopeSweep','tunnelDynamics','mp2Derivatives','gfn2Xtb','overlapCI','quantumConformers'].includes(r.kind)&&rows.length&&keys.length){
  el('CSV').insertAdjacentHTML('afterend',button('TableCSV',t('Table CSV','表の CSV')));
  el('TableCSV').onclick=()=>download(request.kind+'-table.csv',toCSV([columns,...rows]),'text/csv');
  globalThis.AetherIsotopeLab?.addResultButton(container,r,source);
 }
 if(r.kind==='gapResponse'){
  const box=document.createElement('details'),ref=packageResources.gapBenchmark;
  const isHD=r.settings.isotopes,k=r.settings.crystal;
  const facts=isHD?[['LiH',r.states.H.gapEV],['LiD',r.states.D.gapEV],['D-H',r.deltaGapMeV]]:[[k,r.states.clamped.gapEV]];
  const keys=[t('Material','材料'),t('Calculated','計算値'),t('Experiment','実験値'),t('Difference','差')];
  box.id='matGapCheck';
  box.innerHTML='<summary>'+t('Compare with experiment','実験値と比べる')+'</summary><p>'+
   t('The gap is the energy an electron needs to reach the next band. The difference below is calculated minus measured.','電子が上のエネルギー帯に移るのに必要なエネルギーがギャップです。差は計算値から実験値を引いた数です。')+
   '</p><div class="qsScroll"><table><thead><tr>'+keys.map(s=>'<th>'+s+'</th>').join('')+'</tr></thead><tbody>'+
   facts.map(([key,v])=>{
    const d=key==='D-H',u=d?' meV':' eV',exp=d?ref[key].measuredMeV:ref[key].measuredEV;
    return '<tr><th>'+E(key)+u+'</th><td>'+fmt(v,4)+'</td><td>'+fmt(exp,4)+'</td><td>'+fmt(v-exp,4)+'</td></tr>';
   }).join('')+'</tbody></table></div><p>'+
   t('Guide only. Temperature, lattice and nuclear motion differ. The measurements do not enter the calculation.','温度・格子の大きさ・原子核の動きが実験と異なるので目安です。実験値は計算に使いません。')+
   (isHD?t(' The model uses a common lattice. The 2 K reference is the fundamental gap, not the exciton peak.',' ここでは両方に同じ格子を使います。実験は2 Kでの基本ギャップです。'):'')+'</p>';
  const a=document.createElement('a');
  a.href=({diamond:'https://doi.org/10.1016/j.diamond.2022.109638',LiH:'https://ufn.ru/ufn97/ufn97_6/ufn976a.pdf#page=12',Si:'https://www.ioffe.ru/SVA/NSM/Semicond/Si/bandstr.html'})[k]||'https://www.rsc.org/suppdata/d1/cp/d1cp05425b/d1cp05425b1.pdf#page=2';
  a.textContent=t('Experimental reference','実験値の出典');a.rel='noopener noreferrer';a.target='_blank';
  box.append(a);container.append(box);
 }
 if(r.kind==='observableStudy'){
  const ev=r.evidence,tools=document.createElement('details');
  tools.innerHTML='<summary>'+t('Next points, controls & circuits','次の計算点・反証・量子回路')+'</summary>';
  function line(text){const p=document.createElement('p');p.textContent=text;tools.append(p)}
  if(r.settings?.kernelScales?.length>1)for(const [i,x] of (r.history.at(-1)?.kernelFits||[]).entries())
   line('AB'[i]+' · '+t('Kernel weights','カーネル別の重み')+' · '+x.weights.map((w,k)=>r.settings.kernelScales[k]+'× '+(100*w).toFixed(1)+'%').join(' / '));
  if(ev?.resources?.waves)line('CPU · '+ev.resources.waves.map(w=>w.jobs+' × '+w.coresPerJob).join(' → '));
  if(ev?.qmRegions?.smallest)line(t('Smallest screened QM region · ','検査済みの最小 QM 領域 · ')+ev.qmRegions.smallest);
  for(const q of r.nextBatch)line('AB'[q.surface]+'  '+q.pointA.join(' / ')+' Å · '+q.branch+' · '+q.costCPUHours+' CPU h');
  for(const q of r.experimentalDesign)line(q.name+' · '+fmt(q.informationPerCPUHour,4)+' nat / CPU h');
  r.surfaces.forEach((s,i)=>s.isotopes.forEach(({encoding:z},k)=>{
   if(!z.qasm)return;
   const b=document.createElement('button');b.type='button';b.className='btn';
   b.textContent='AB'[i]+' · '+request.massesU[k]+' u · QASM';
   b.onclick=()=>download('population-'+i+'-'+k+'.qasm',z.qasm,'text/plain');
   tools.append(b);
  }));
  container.insertBefore(tools,container.querySelector('.qsScroll')?.nextSibling||null);
 }
 const name=request.task||request.kind;
 const draw=()=>{
  const a=chart[keys[+(el('Plot')?.value||0)]],svg=!a?'':r.kind==='salmon'?exportPlot(a):a.bars?gapBars(a.bars):a.changes?isotopeBars(a.changes):a.map?berry(a.map):plot(a);
  el('Graph').innerHTML=svg;el('SVG').hidden=el('PNG').hidden=!svg;
  if(r.kind==='salmon'&&svg)el('Graph').querySelector('svg').style.cssText='display:block;width:100%;height:auto';
  el('SVG').onclick=()=>download(name+'.svg',exportPlot(a),'image/svg+xml');
  el('PNG').onclick=()=>AetherPlot.downloadPNG(exportPlot(a),name+'.png').catch(e=>notify(e.message));
  const data=!a?[columns,...rows]:a.csv?a.csv:a.map?[['i','j','Omega'],...a.map.flatMap((v,i)=>v.map((q,j)=>[i,j,q]))]:[[a.xLabel,...a.series.map(q=>q.label+' / '+a.yLabel)],...a.x.map((x,j)=>[x,...a.series.map(q=>q.values[j])])];
  el('CSV').onclick=()=>download(name+'.csv',toCSV(data),'text/csv');
  el('CSV').hidden=data.length<2;
 };
 if(el('Plot'))el('Plot').onchange=draw;
 draw();
 el('Result').onclick=()=>toJSON(name+'-study',{format:'aether.material-study.v1',source,request,result:r});
 if(r.kind==='salmon'&&r.files&&Object.keys(r.files).length){
  const archive=FrameExport.archive(),head=document.createElement('div');
  head.className='qsBar';
  for(const [name,text] of Object.entries(r.files)){
   if(!['dc.inp','gs.inp','rt.inp','raw.inp'].includes(name)||typeof text!=='string')throw Error('Invalid SALMON export');
   archive.add(name,text);
   const item=document.createElement('button');item.type='button';item.className='btn';item.textContent=name;
   item.onclick=()=>download(name,text,'text/plain');head.append(item);
   const view=document.createElement('details');
   view.innerHTML='<summary>'+E(name)+'</summary><pre style="max-height:35vh;overflow:auto">'+E(text)+'</pre>';
   container.append(view);
  }
  archive.add('request.json',JSON.stringify(request,null,2));
  if(r.dc)archive.add('DC.txt',[r.dc.ranks+' MPI ranks per stage',...r.warnings].join('\n'));
  archive.add('pseudopotentials.txt',r.requiredFiles.join('\n')+'\n');
  head.insertAdjacentHTML('beforeend',button('Deck','SALMON · ZIP',true));container.prepend(head);
  el('Deck').onclick=()=>download('salmon.zip',archive.finish('application/zip'));
 }
 if(r.kind==='porous'&&r.external){
  const files=r.external;
  const ratio=r.henrySelectivity?.['D2/H2'];
  if(Number.isFinite(ratio))container.insertAdjacentHTML('beforeend','<p>Henry · D₂/H₂ '+E(ratio.toPrecision(5))+'</p>');
  const exportFile=(title,fn)=>{
   const node=document.createElement('button');node.type='button';node.textContent=title;node.onclick=fn;container.appendChild(node);
  };
  exportFile('CIF',()=>download('framework.cif',files.cif,'chemical/x-cif'));
  exportFile('Zeo++',()=>toJSON('zeo-commands',files.zeo));
  exportFile('RASPA3',()=>toJSON('raspa-inputs',files.raspa));
 }
 if(r.kind==='iceRules'){
  const node=document.createElement('button');node.type='button';node.textContent=t('Save cell and atom positions','格子と座標を保存');
  node.onclick=()=>toJSON('ice-cell',{cell:r.cell,atoms:r.atoms,sites:r.sites});container.appendChild(node);
 }
 if(el('FC'))el('FC').onclick=()=>toJSON('phonons',r.phononInput);
}
function transportJob(j){
 if(!j.converged||!j.mesh?.every(n=>n>=3))throw Error(t('Use a converged mesh of at least 3 × 3 × 3.','各軸 3 点以上の収束済みメッシュが必要です。'));
 return {kind:'solidProperties',task:'transport',bands:j,tauFs:10,chemicalPotentialEV:j.fermiEV,temperaturesK:[100,200,300,400,500]};
}
const pathJobs={
 'gfn2-xtb':['GFN2-xTB · Gradients & displacements','GFN2-xTB · 勾配と微小変位'],
 'quantum-conformers':['Conformer search · H / D','配座探索 · H / D'],
 'overlap-ci':['Overlap-CI · Molecule','Overlap-CI · 分子'],
 'overlap-ci-gamma':['Overlap-CI · Crystal Γ','Overlap-CI · 結晶 Γ'],
 instanton:['Tunnelling · Instanton','トンネル経路 · インスタントン'],
 'instanton-sampling':['Select next energy points','次のエネルギー計算点'],
 'transfer-routes':['Competing transfer paths','移動経路の探索'],
 'isotope-sweep':['H/D arrangements','H/D 全配置'],
 'tunnel-dynamics':['Dissipation & STM','散逸と STM 信号'],
 'mp2-derivatives':['MP2 gradients & Hessian','MP2 勾配とヘッセ行列']
};
const paths={
 'gfn2-xtb':['charge','multiplicity','accuracy','stepBohr','maxCycles','memoryMB','maxSeconds'],
 'quantum-conformers':['sites','samples','refine','images','gridLevel','maxSteps','seed','cores','memoryMB','maxSeconds'],
 'overlap-ci':['cores','memoryMB','maxSeconds'],
 'overlap-ci-gamma':['neighborA','precision','cores','memoryMB','maxSeconds'],
 instanton:['durationFs','beadCounts','actionTolerance','maxSeconds'],
 'instanton-sampling':['batchSize','gp.lengthScaleA','gp.amplitudeEV','surface.beadCounts'],
 'isotope-sweep':['surface.durationFs','surface.beadCounts','maxSeconds','memoryMB'],
 'transfer-routes':['surface.durationFs','surface.beadCounts','offsetSpanFs','maxSeconds'],
 'tunnel-dynamics':['stm.bandwidthHz','stm.sampleHz','stm.durationS','thresholdSigma'],
 'mp2-derivatives':['stepBohr','toleranceHaBohr2','threads'],
 porous:['temperatureK','probeA','pressuresBar','samples','gcmcMoves','cutoffA','seed'],
 'ice-rules':['a','oh','seed'], 'crystal-symmetry':['mesh','shift','toleranceA'], 'material-response':[], 'phase-diagram':[], 'hubbard-ring':['sites','uOverT'], 'symmetric-scan':['distancesA'],
 'gap-response':['lattice','mesh','fft','edgeSteps','toleranceHa'],
 'atom-pimd':['temperatureK','beads','replicas','steps','dtFs','seed'],
 dmrg:['activeOrbitals','activeElectrons','sites','exchange','hopping','repulsion','electrons','bondDimensions','sweeps','toleranceHa'],
 'target-minimum':['bond','startA','endA','count','curvatureEVPerA2','toleranceEV','maxPoints'],
 'target-gap':['mesh','occupied','gapEV','hoppingEV','toleranceEV','maxPoints'],
 'nuclear-path':['massesU','temperatureK','beads','replicas','steps','dtFs','potentialEV','seed'],
 'observable-study':['massesU','temperatureK','populationTolerance','energyToleranceKJMol','budgetCPUHours','batchSize','maxRounds'],
 'wannier-eph':['kMesh','qMesh','temperatureK','direction','broadeningEV','spanEV','points'],
 'mlp-search':['structure.repeat','memoryMB','maxSeconds','starts','jitterA','maxSteps','stopForceEVPerA','seed'],
 'soc-crystal':['mesh','gridLevel','precision','toleranceHa'],
 'lattice-dfpt':['mesh','cutoffHa','massesU','temperaturesK','broadeningEV'],
 salmon:['cellA','grid','kgrid','nstates','nscf','threshold','temperatureK','steps','dtFs','polarization','nenergy','deEV','durationFs','photonEV','intensityWcm2'],
 'local-neo':['center','quantumRadiusA','clusterRadiusA','bands.repeat','cores','memoryMB','maxSeconds'],
 'periodic-neo':['cores','memoryMB','maxSeconds','maxCycles','epcResponse','epcMassDamping','sites','bands.mesh','toleranceHa','exponents'],
 'vibronic':['temperaturesK','massesU','isotopeMassesU','stepA','repeat','bands.mesh'],
 'optical-bulk':['bands.mesh','polarization','widthEV','energyRangeEV','samples'],
 'solid-transport':['temperaturesK','tauFs','chemicalPotentialEV','mesh','bandGapEV'],
 'solid-topology':['grid','massEV','hoppingEV','planeKz','occupied'],
 'solid-magnetism':['socEV','stonerEV','temperatureK','electrons','grid','fieldT'],
 'solid-defects':['gapEV','vbmEV','fermiEV','hostEV']
};
const labels={
 charge:['Charge','電荷'],multiplicity:['Multiplicity','多重度'],accuracy:['SCC accuracy · smaller is tighter','SCC 精度 · 小さいほど厳密'],
 refine:['Candidates for DFT','DFT で最適化する数'],images:['Path points','経路の点数'],neighborA:['Block cutoff · Å','ブロック距離 · Å'],
 batchSize:['Points to select','選択点数'],'gp.lengthScaleA':['Correlation length · Å','相関距離 · Å'],'gp.amplitudeEV':['Prior SD · eV','事前標準偏差 · eV'],
 beadCounts:['Path grid sizes','経路の分割点数'],actionTolerance:['Tolerance · S/ħ','許容差 · S/ħ'],
 'surface.durationFs':['Imaginary time · fs','虚時間 · fs'],'surface.beadCounts':['Path grid sizes','経路の分割点数'],
 offsetSpanFs:['Starting time spread · fs','初期経路の時間差 · fs'],
 'stm.bandwidthHz':['Detector bandwidth · Hz','検出帯域幅 · Hz'],'stm.sampleHz':['Sampling · Hz','標本化周波数 · Hz'],
 'stm.durationS':['Trace length · s','記録時間 · 秒'],thresholdSigma:['Mismatch threshold · σ','不一致の基準 · σ'],
 stepBohr:['Displacement · bohr','変位幅 · bohr'],toleranceHaBohr2:['Tolerance · Ha/bohr²','許容差 · Ha/bohr²'],threads:['CPU threads','CPU スレッド'],
 cellA:['Box · Å','セル · Å'],kgrid:['k mesh','k 点格子'],nstates:['States','状態数'],nscf:['SCF cycles','SCF 反復上限'],threshold:['SCF tolerance','SCF 許容差'],nenergy:['Energy samples','エネルギー点数'],deEV:['Spacing · eV','間隔 · eV'],durationFs:['Pulse length · fs','パルス長 · fs'],photonEV:['Photon · eV','光子 · eV'],intensityWcm2:['Intensity · W/cm²','強度 · W/cm²'],
 'structure.repeat':['Repeats · a b c','繰り返し · a b c'],'bands.repeat':['Repeats · a b c','繰り返し · a b c'],
 center:['Centre · site (from 1) or xyz in Å','中心 · 原子番号（1から）または座標 Å'],
 quantumRadiusA:['Quantum H radius · Å','量子水素の半径 · Å'],clusterRadiusA:['Region radius · Å','切り出す半径 · Å'],
 cores:['CPU threads','CPU スレッド'],memoryMB:['Memory · MiB','メモリ · MiB'],maxSeconds:['Time budget · s','制限時間 · 秒'],maxCycles:['SCF cycles','SCF 反復上限'],
 uOverT:['Repulsion U/t · 0.5–40','反発の強さ U/t · 0.5〜40'],
 shift:['Half-mesh shift · 0 or 1','半格子ずらす軸 · 0 または 1'],toleranceA:['Site tolerance · Å','位置の許容差 · Å'],distancesA:['H–H separations · Å','水素どうしの距離 · Å'],a:['Cubic spacing · Å','立方格子換算 · Å'],oh:['O–H · Å','O–H · Å'],probeA:['Probe radius · Å','プローブ半径 · Å'],
 pressuresBar:['Pressures · bar','圧力 · bar'],samples:['Probe samples','試す位置の数'],gcmcMoves:['GCMC moves','GCMC 試行回数'],cutoffA:['Cutoff · Å','相互作用の範囲 · Å'], lattice:['Lattice · Å','格子定数 · Å'],fft:['FFT · per axis','FFT · 各軸'],edgeSteps:['Γ–X intervals','Γ–X 分割数'],
 bond:['Atom pair · from 1','固定 → 移動原子 · 1 始まり'],startA:['From · Å','開始 · Å'],endA:['To · Å','終了 · Å'],count:['Grid size','格子点数'],
 curvatureEVPerA2:['Max |E″| · eV/Å²','曲率の絶対値上限 · eV/Å²'],toleranceEV:['Tolerance · eV','許容差 · eV'],maxPoints:['Sample limit','選択点数の上限'],
 activeOrbitals:['Active orbitals','活性軌道数'],activeElectrons:['Active electrons','活性電子数'],bondDimensions:['Bond dimensions','ボンド次元の列'],
 sweeps:['Sweeps per dimension','各次元のスイープ数'],exchange:['Exchange J','交換相互作用 J'],hopping:['Hopping t','ホッピング t'],repulsion:['Repulsion U','斥力 U'],
 epcResponse:['EPC response','EPC 応答'],epcMassDamping:['Mass damping','質量依存係数'],
 beads:['Beads','ビーズ数'],replicas:['Replicas','独立系列'],steps:['Steps','ステップ数'],dtFs:['Step · fs','刻み · fs'],potentialEV:['c₀ … c₄ · eV, Å','係数 c₀ … c₄ · eV, Å'],seed:['Seed','乱数シード'],
 populationTolerance:['Population error','存在確率の許容差'],energyToleranceKJMol:['Error · kJ/mol','許容差 · kJ/mol'],budgetCPUHours:['Budget · CPU h','上限 · CPU 時間'],batchSize:['Points per round','1 回の点数'],maxRounds:['Rounds','反復数'],
 kMesh:['k mesh','k 点格子'],qMesh:['q mesh','q 点格子'],direction:['LO direction','LO 方向'],spanEV:['Span · eV','範囲 · eV'],points:['Samples','点数'],
 starts:['Starts','初期構造数'],jitterA:['Jitter · Å','初期変位 · Å'],maxSteps:['Steps','反復上限'],stopForceEVPerA:['Force · eV/Å','力 · eV/Å'],
 gridLevel:['Grid level','積分格子'],precision:['Precision','精度'],cutoffHa:['Cutoff · Ha','カットオフ · Ha'],broadeningEV:['Width η · eV','幅 η · eV'],
 sites:['H sites · from 1','H の原子番号 · 1始まり'],'bands.mesh':['k mesh','k 点格子'],toleranceHa:['SCF · Ha','SCF · Ha'],exponents:['Nuclear s exponents','核 s 基底の指数'],
 stepA:['Step · Å','変位 · Å'],temperaturesK:['Temperatures · K','温度 · K'],massesU:['Masses · u','質量 · u'],isotopeMassesU:['Isotope masses · u','同位体質量 · u'],
 repeat:['Supercell','スーパーセル'],polarization:['Polarization','偏光方向'],widthEV:['Half width · eV','半値半幅 · eV'],energyRangeEV:['Range · eV','範囲 · eV'],samples:['Samples','点数'],
 tauFs:['Relaxation · fs','緩和時間 · fs'],chemicalPotentialEV:['μ · eV','化学ポテンシャル · eV'],mesh:['k mesh','k 点格子'],bandGapEV:['Gap · eV','ギャップ · eV'],
 massEV:['Mass · eV','質量項 · eV'],hoppingEV:['Hopping · eV','ホッピング · eV'],grid:['Grid','格子'],planeKz:['kz','kz'],occupied:['Occupied','占有数'],
 socEV:['SOC · eV','SOC · eV'],stonerEV:['Stoner · eV','Stoner · eV'],temperatureK:['Temperature · K','温度 · K'],electrons:['Electrons','電子数'],fieldT:['Field · T','磁場 · T'],
 gapEV:['Gap · eV','ギャップ · eV'],vbmEV:['VBM · eV','VBM · eV'],fermiEV:['EF − VBM · eV','EF − VBM · eV'],hostEV:['Host · eV','母結晶 · eV']
};
function identify(q){
 if(q.kind==='overlapCI')return q.cell?'overlap-ci-gamma':'overlap-ci';
 if(q.kind==='gapResponse')return 'gap-response';
 if(q.kind==='targetGrid'&&['gap','minimum'].includes(q.task))return 'target-'+q.task;
 const id=q.kind==='solidProperties'?'solid-'+q.task:Object.keys(materialExamples).find(i=>materialExamples[i].kind===q.kind);
 if(!Object.hasOwn(paths,id))throw Error('Unknown materials job');
 return id;
}
actions.atomPimd=()=>actions.crystalStudy('atom-pimd');
actions.gfn2Xtb=()=>actions.crystalStudy('gfn2-xtb');
actions.dmrgStudy=()=>actions.crystalStudy('dmrg');
actions.targetGrid=()=>actions.crystalStudy('target-minimum');
actions.observableStudy=()=>actions.crystalStudy('observable-study');
actions.crystalStudy=(initial,saved)=>{
 const names={
 ...Object.fromEntries(Object.entries(pathJobs).map(([k,pair])=>[k,t(...pair)])),
 'crystal-symmetry':t('Crystal symmetry · k points','結晶対称性 · k 点'),
 'material-response':t('Elasticity, transport & superconductivity','弾性・伝導・超伝導'),
 'phase-diagram':t('Stable phases & battery voltage','安定相と電池電圧'),
 'hubbard-ring':t('Hubbard ring · strong correlations','ハバード環 · 強相関電子'),
 'symmetric-scan':t('H₂ · symmetry & stability','水素分子 · 対称性と安定性'),
 porous:t('MOF & COF · pores and adsorption','MOF・COF · 細孔と吸着'),
 'ice-rules':t('Ice · proton arrangements','氷 · 水素の並び'),
 'gap-response':t('Band gap · cubic crystals','バンドギャップ · 立方晶'),
 'atom-pimd':t('Multi-atom · periodic PIMD','多原子・周期系 PIMD'),
 dmrg:t('DMRG · active space & chains','DMRG · 活性空間と格子模型'),
 'target-minimum':t('Adaptive grid · energy minimum','精度指定 · 最小エネルギー'),
 'target-gap':t('Adaptive grid · indirect gap','精度指定 · 間接ギャップ'),
 'observable-study':t('Research goal · ΔΔP','研究目的 · ΔΔP'),
 'nuclear-path':t('Anharmonic nuclei · PIMD','非調和核 · PIMD'),
 'wannier-eph':t('Wannier · polar coupling','Wannier · 極性相互作用'),
 'mlp-search':t('ML potential · structure search','ML ポテンシャル · 構造探索'),
 salmon:t('SALMON · DFT & light response','SALMON · DFT と光応答'),
 'local-neo':t('Local NEO · region & H / D','局所 NEO · 領域選択と H / D'),
 'periodic-neo':t('Periodic NEO · H / D','周期 NEO · H / D'),'lattice-dfpt':t('DFPT · AHC & scattering','DFPT · AHC と散乱'),'soc-crystal':t('Spin–orbit · X2C1e','スピン軌道 · X2C1e'),vibronic:t('Phonons & temperature','フォノンと温度補正'),'optical-bulk':t('Absorption · BSE','光吸収 · BSE'),
 'solid-transport':t('Mobility & conductivity','移動度・伝導率'),'solid-defects':t('Defect formation','欠陥形成'),'solid-topology':t('Berry curvature · Chern','Berry 曲率・Chern 数'),'solid-magnetism':t('Magnetism · SOC','磁性・スピン軌道相互作用')};
 const ready=!!globalThis.studyAPI?.ready();
 const info={
 'quantum-conformers':t('Relax candidates with DFT. Compare their relative energies with light and heavy hydrogen at the same geometries. Test the two lowest DFT candidates on a trial path.','候補の形を DFT で整え、同じ形で軽い水素と重水素の安定順を比べます。DFT で低い2候補を結ぶ経路も試算します。'),
 'overlap-ci':t('Compare overlapping groups with full CI on small systems. Set groups and edges in the input to test the partition.','重なりのある部分系の合計を小さな分子の全系 CI と照合します。全入力条件の groups と edges で分割を変更できます。'),
 'overlap-ci-gamma':t('Use a neutral cell at Γ. Check the pair approximation with full CI before changing the cell.','中性の結晶を Γ 点で計算します。分割による誤差を全系 CI と照合してください。'),
 instanton:t('Trace the lowest action found between fixed endpoints. Compare how H and D move in imaginary time. A rate also needs a physical model and prefactor.','固定した両端を結ぶ経路を探し、H と D の動きの違いを虚時間に沿って比べます。作用だけから反応速度は決まりません。'),
 'instanton-sampling':t('Rank the supplied geometries by the predicted reduction in H/D uncertainty per unit cost. This plan uses a Gaussian process. Run the selected calculations separately.','H と D の差の不確かさを、費用あたりで最も減らせそうな候補点を選びます。ガウス過程による見積もりです。選んだ点の計算は別途必要です。'),
 'transfer-routes':t('Start the transfers together or in different orders. Compare the distinct paths that remain after relaxation. Other paths may exist.','同時に動く経路と、順番を変えて動く経路から出発します。最適化後も異なる経路を比べます。未発見の経路が残る可能性があります。'),
 'isotope-sweep':t('Compare every H/D arrangement. The two lines show the smallest and largest actions at each D count. The example models four pairs of sites.','H を D に置き換える位置を全通り調べます。2本の線は同じ D 数での作用の最小値と最大値です。例は4組の水素ペアの模型です。'),
 'tunnel-dynamics':t('Test a two-state model on held-out rates. The synthetic current trace shows how limited detector bandwidth can hide a transition.','検証用に取り分けた速度と二状態模型の予測を比べます。模擬電流のグラフで、測定の帯域幅によって見落とす変化を調べられます。'),
 'gfn2-xtb':t('Requires libxtb. Compute an isolated molecule or differentiate analytic gradients at paired displacements. Select atoms before importing the molecule to restrict the displaced coordinates.','libxtb を使います。孤立分子の勾配や、少しずつ原子を動かしたときの変化を求めます。分子を取り込む前に原子を選ぶと、その原子だけを動かせます。'),
 'mp2-derivatives':t('Use two displacement sizes to differentiate analytical RHF-MP2 gradients. Select atoms in the workspace for a partial Hessian.','RHF-MP2 の解析勾配を2種類の変位幅で差分します。ワークスペースで原子を選ぶと、その原子だけのヘッセ行列を計算できます。'),
 'crystal-symmetry':t('Group equivalent atoms and k points. Time reversal requires a compatible electronic state.','対称性で等価な原子と k 点をまとめます。時間反転を使う場合は電子状態の対称性も確認してください。'),
 'material-response':t('Use the model data to explore the calculation, then replace the input with your measurements or simulations.','模型の値で手順を試してから、実測値や計算結果を入力してください。'),
 'phase-diagram':t('Compare energies and compositions supplied in the input. The example uses model data.','入力した組成とエネルギーから、安定な組み合わせと電圧を比べます。例は模型の値です。'),
 'hubbard-ring':t('How often do two electrons share a site? Enter several U/t values, separated by spaces. Higher values mean stronger repulsion. The ring has one electron per site on average.','電子が同じ場所に2個いる確率を調べます。反発の強さ U/t をスペースで区切って入力してください。輪の各位置に電子が平均1個ある模型です。'),
 'symmetric-scan':t('Change the distance between two hydrogen atoms. A negative curvature indicates that this restricted solution can lower its energy.','水素原子の間隔を変えて調べます。安定性の曲線がゼロより下なら、別の電子配置でエネルギーが下がる可能性があります。'),
 porous:t('Try a synthetic pore. Change the gas pressure, then compare how many molecules fit. A rigid framework and simplified gas sites limit the prediction.','模型の穴で圧力を変えて、入る分子の量を比べます。骨格を固定し、気体の形を簡略化した計算です。'),
 'ice-rules':t('Build an oxygen lattice and assign two nearby hydrogens to each oxygen. This step generates coordinates only.','酸素の近くに水素が2つずつ来るように配置します。ここでは構造だけを作ります。'), 'gap-response':t('Compare the band gap with and without the GLLB-SC exchange correction.','バンドギャップと、GLLB-SC の交換補正による変化を調べます。'),
 'atom-pimd':t('Sample a 32-atom Ar crystal. Compare more beads and check the worst local forces. The short run only demonstrates the workflow.','Ar 結晶32原子の短時間の例です。ビーズ数を増やし、局所の力とエネルギーの変化を確認します。'),
 dmrg:t('Optimize a matrix product state. Increase the bond dimension and check the energy against exact diagonalization for small spaces.','行列積状態を最適化します。ボンド次元を上げ、小さな系では厳密対角化と比較できます。'),
 'target-minimum':t('Find the lowest energy on a rigid bond scan. Only the second atom moves. The interval assumes the curvature limit holds. Audit to check all points.','2 番目に指定した原子だけを動かし、格子上の最低エネルギーを探します。区間は曲率上限が妥当な場合の推定です。全点検算で確認できます。'),
 'target-gap':t('Bound the signed gap on a finite mesh. Use the two-band model or import a Wannier90 hr.dat. Test mesh convergence separately.','2 バンド模型または Wannier90 の hr.dat を使い、指定格子内でギャップの範囲を求めます。格子密度の収束は別途確認してください。'),
 'observable-study':t('Which side is the proton on? Compare two environments and isotope masses. The example uses simulated surfaces.','プロトンはどちら側にいるか。2 つの環境で、質量を変えたときの存在確率の差を調べます。例は合成データです。'),
 'nuclear-path':t('Compare a ring polymer against a direct 1D quantum solution. Edit the well with five polynomial coefficients.','二重井戸での核の広がりを 1 次元の直接解と比較します。ポテンシャルは 5 つの係数で変更できます。'),
 'wannier-eph':t('Interpolate bands and phonon coupling. The sample uses a synthetic polar crystal.','バンドと電子フォノン相互作用を補間します。例は仮想的な極性結晶です。'),
 'mlp-search':t('Fit a radial model to energies and forces. The example uses synthetic pair data.','エネルギーと力から原子間ポテンシャルを学習します。例は合成データです。'),
 'lattice-dfpt':t('Linear response, temperature shifts and carrier scattering. Use a multi-point grid for transport.','線形応答・温度補正・キャリア散乱。輸送には複数の k 点が必要です。'),
 'soc-crystal':t('All-electron, one-electron X2C. Compare scalar and spinor bands.','全電子・一電子 X2C。スカラーとスピノルのバンドを比較します。'),
 salmon:t('Prepare an input or plot output files. Local execution needs a SALMON profile on Desktop.','入力を作成するか、出力ファイルを開いて作図します。直接実行には Desktop の SALMON プロファイルが必要です。'),
 'local-neo':t('Pick a centre to extract nearby H atoms and their waters. Check the region before running isolated NEO-HF. No embedding.','中心と半径を指定し、周囲の水分子と量子化する水素を確認します。計算は切り出した領域の NEO-HF です。外側の電場は含みません。'),
 'periodic-neo':t('LiH · Solve for electrons and localized quantum nuclei in the same periodic cell.','LiH · 同じ周期セルで電子と局在した量子核を自己無撞着に計算します。'),
 vibronic:t('H₂ · Forces, phonons and gap shifts from finite displacements. Several SCF runs.','H₂ · 複数回の変位計算から力定数とギャップ補正を求めます。'),
 'optical-bulk':t('H₂ · Vertical singlet absorption with a static BSE kernel.','H₂ · 静的 BSE による一重項の垂直吸収です。'),
 'solid-transport':t('Constant relaxation time. Import a full band mesh or start from a two-band model.','緩和時間一定の近似。バンド結果を読み込むか、2 バンド模型を使います。'),
 'solid-defects':t('Example oxygen vacancy. Supply chemical potentials, energy alignment and charge corrections.','酸素空孔の例。化学ポテンシャル・整列補正・電荷補正を入力します。'),
 'solid-topology':t('2D slice of a gapped model. Import a Wannier90 hr.dat or use the QWZ model.','ギャップのある系の 2D 断面。Wannier90 hr.dat または QWZ 模型を使います。'),
 'solid-magnetism':t('Single p-shell Stoner model with spin–orbit coupling.','単一 p 殻の Stoner 模型とスピン軌道相互作用。')
 };
 const controls=select(t('Property','物性'),'matKind',names)+
   '<p id="matIntro"></p><div id="matFields" class="qsPair"></div>'+
   '<details><summary>'+t('Complete input','全入力条件')+'</summary><textarea rows="11" spellcheck="false" id="matRaw" style="width:100%;margin-top:10px;font:13px monospace"></textarea><p>'+t('Edit JSON, then apply. Positions in Å.','JSON を編集後に反映します。座標の単位は Å です。')+'</p>'+button('Apply',t('Apply','反映'))+'</details>'+
   '<details><summary>'+t('Import & history','読み込み・履歴')+'</summary><p>'+t('Open a job, a saved study, a P1 cell (NEO), bands for transport, or hr.dat for topology.','入力・結果・P1 結晶（NEO）・バンド（輸送）・hr.dat（トポロジー）を読み込みます。')+'</p><input type="file" id="matFile" accept=".json,.cif,.dat"><div id="matHistory"></div></details>'+
   '<div class="qsBar">'+button('Go',t('Run locally','ローカル実行'),true)+button('Save',t('Save input','入力保存'))+button('Reset',t('Example','計算例'))+'</div>';
 show(initial==='atom-pimd'?'PIMD':initial==='dmrg'?'DMRG':initial?.startsWith?.('target-')?t('Adaptive grid','必要な計算点の選択'):initial==='observable-study'?t('Research goal','研究目的'):initial==='nuclear-path'?t('Anharmonic nuclei','非調和核'):t('Crystal properties','結晶の物性'),'',`<section class="qSpec materials" translate="no"><fieldset id="matControls">${controls}</fieldset><div style="min-width:0"><p role="status" id="matStatus"></p><div id="matResults" class="qsResult"></div></div></section>`,true);
 const raw=el('Raw'),box=el('Results'),status=el('Status'),controlsEl=el('Controls'),kind=el('Kind');
 let request,dirty=false;
 const note=()=>{status.textContent=ready?'':t('View examples and files here. Pair Desktop to calculate.','計算例とファイルを閲覧できます。再計算には Desktop と接続してください。')};
 const clear=()=>{box.replaceChildren();box.hidden=true;note()};
 function display(result,src){
  box.hidden=false;render(result,request,src,src===demo?Object.values(materialGallery).find(g=>g.result===result):null);
  if(ready&&request.kind==='salmon'&&result.status==='prepared'&&!request.input&&!request.outputs){
   const details=document.createElement('details');
   details.innerHTML='<summary>'+t('Local SALMON · configured worker','ローカル SALMON で実行')+'</summary><p>'+
    t('Requires a local executable and approved pseudopotentials in AETHER_SALMON_PROFILE. Memory is a reservation, not a hard limit.','AETHER_SALMON_PROFILE に登録した本体と擬ポテンシャルが必要です。メモリは予約値です。')+'</p>'+
    field('CPU','matSalCpu',result.dc?.ranks||1,'number')+field('MiB','matSalMem',1024,'number')+field(t('Seconds','秒'),'matSalTime',720,'number')+
    button('SalRun',t('Run SALMON locally','SALMON をローカルで実行'));
   box.append(details);
   el('SalRun').onclick=()=>runStudy({cores:el('SalCpu').valueAsNumber,memoryMB:el('SalMem').valueAsNumber,maxSeconds:el('SalTime').valueAsNumber,runSalmon:true});
  }
 }
 function salmonForm(){
  const data=el('Fields'),q=request;
  const rawMode='input' in q||'outputs' in q;
  el('Go').textContent=q.outputs?t('Read results','結果を解析'):t('Prepare input','入力を作成');
  data.insertAdjacentHTML('afterbegin','<div class="qsBar">'+button('SalFiles',t('Open .inp / outputs…','入力・出力ファイルを開く…'))+'<input id="matSalInput" hidden type="file" multiple></div>');
  el('SalFiles').onclick=()=>el('SalInput').click();
  el('SalInput').onchange=async e=>{
   try{
    const files=[...e.target.files];
    if(!files.length)return;
    if(files.reduce((n,f)=>n+f.size,0)>7500000)throw Error(t('For larger files use bridge/salmon.py.','大きなファイルは bridge/salmon.py で解析してください。'));
    const spec={kind:'salmon'},outputs=Object.create(null);
    for(const f of files){
     if(/\.inp$/i.test(f.name)){
      if(spec.input)throw Error(t('Select one input at a time.','入力は1個ずつ選択してください。'));
      spec.input=await f.text();
     }else{
      if(Object.hasOwn(outputs,f.name))throw Error('Duplicate file');
      outputs[f.name]=await f.text();
     }
    }
    if(Object.keys(outputs).length)spec.outputs=outputs;
    load(spec);
   }catch(error){status.textContent=error.message}
  };
  if(rawMode)return;
  data.insertAdjacentHTML('afterbegin',select(t('Calculation','計算の種類'),'matSalTask',{dft:t('Ground state','基底状態'),tddft_response:t('Absorption · real time','光吸収 · 実時間'),tddft_pulse:t('Pulsed field','パルス光')})+
   button('SalCurrent',t('Use active structure','開いている構造を使う'))+
   button('SalSi',t('Load Si₁₆ · DC-LCFO','Si₁₆ · DC-LCFO を用意')));
  el('SalSi').onclick=()=>{
   if(dirty)return;
   const sites=[[0,0,0],[.25,.25,.25],[.5,0,.5],[0,.5,.5],[.5,.5,0],[.75,.25,.75],[.25,.75,.75],[.75,.75,.25]];
   load({kind:'salmon',task:'tddft_response',name:'Si',periodic:true,coordinates:'fractional',
    atoms:[0,1].flatMap(i=>sites.map(([x,y,z])=>['Si',(x+i+.001)/2,y+.001,z+.001])),
    cellA:[10.86,5.43,5.43],grid:[24,12,12],kgrid:[1,1,1],pseudos:{Si:{file:'Si_rps.dat',valence:4,lloc:2}},
    nstates:34,nscf:300,threshold:1e-7,steps:32,dtFs:.002,nenergy:80,deEV:.01,polarization:[0,0,1],
    dc:{fragments:[2,1,1],buffer:[6,0,0],fragmentStates:48,temperatureK:300,lcfo:true,solver:'lapack',lambdaCut:1e-7,energyCutEV:100,refine:true}});
  };
  if(q.periodic){
   const dc=q.dc,mode=dc?(dc.refine?'refine':dc.lcfo===false?'density':'lcfo'):'none';
   const choices={none:t('Conventional','通常計算'),density:'DC-DFT',lcfo:'DC-DFT → DC-LCFO',refine:t('DC-LCFO → refine','DC-LCFO → 全系で再収束')};
   const controls=document.createElement('details');controls.open=!!dc;
   controls.innerHTML='<summary>'+t('Divide & conquer · Γ','分割統治 · Γ')+'</summary>'+
    select(t('Ground-state route','基底状態の計算経路'),'matSalMode',choices);
   data.append(controls);
   el('SalMode').value=mode;
   el('SalMode').onchange=()=>{
    if(dirty)return;
    const m=el('SalMode').value,copy=structuredClone(q);
    if(m==='none'){
     if(copy.dc?.temperatureK!=null)copy.temperatureK=copy.dc.temperatureK;
     delete copy.dc;
    }
    else {
     const v=copy.dc??={fragments:[2,1,1],buffer:[1,1,1],fragmentStates:q.nstates||32,temperatureK:q.temperatureK??300};
     delete copy.temperatureK;
     v.lcfo=m!=='density';v.refine=m==='refine';
     if(v.lcfo){v.solver??='lapack';v.lambdaCut??=1e-7;v.energyCutEV??=100}
     else for(const k of ['solver','lambdaCut','energyCutEV','degree','chunk','maxCycles','residualTolerance'])delete v[k];
    }
    load(copy);
   };
   if(dc){
    const labels={fragments:t('Fragments · x y z','分割数 · x y z'),buffer:t('Buffer · grid points','緩衝域 · 格子点数'),
     fragmentStates:t('States per fragment','断片あたりの状態数'),temperatureK:t('Occupation temperature · K','電子温度 · K'),
     lambdaCut:t('Overlap cutoff','重なりの閾値'),energyCutEV:t('Energy cutoff · eV','エネルギー上限 · eV'),
     degree:t('Filter degree','フィルター次数'),chunk:t('Vectors per chunk · 0 auto','処理幅 · 0 で自動'),
     maxCycles:t('CheFSI cycles','CheFSI 反復上限'),residualTolerance:t('CheFSI tolerance','CheFSI 残差閾値')};
    controls.insertAdjacentHTML('beforeend','<p>'+t('One MPI rank per fragment. Check the density residual and repeat with a wider buffer. Light response requires refinement.','各断片に MPI を1ランク使います。密度残差を確認し、緩衝域を広げても結果が安定するか調べます。光応答には全系の再収束が必要です。')+'</p>'+
     Object.keys(labels).filter(k=>dc[k]!=null).map(k=>field(labels[k],'matSalDC'+k,Array.isArray(dc[k])?dc[k].join(' '):dc[k],'text')).join(''));
    if(dc.lcfo!==false){
     controls.insertAdjacentHTML('beforeend',select(t('LCFO diagonalization','LCFO 対角化'),'matSalSolver',{lapack:'LAPACK',chefsi:'CheFSI · ScaLAPACK',eigenexa:'EigenExa'}));
     el('SalSolver').value=dc.solver||'lapack';
     el('SalSolver').onchange=()=>{
      if(dirty)return;
      dc.solver=el('SalSolver').value;
      if(dc.solver==='chefsi')Object.assign(dc,{degree:60,chunk:0,maxCycles:200,residualTolerance:1e-7});
      else for(const k of ['degree','chunk','maxCycles','residualTolerance'])delete dc[k];
      load(q);
     };
    }
   }
  }
  el('SalTask').value=q.task;
  el('SalTask').onchange=e=>{
   const task=e.target.value,copy={...q,task};
   for(const k of ['steps','dtFs','polarization','nenergy','deEV','durationFs','photonEV','intensityWcm2'])delete copy[k];
   if(task!=='dft')Object.assign(copy,{steps:q.steps??5000,dtFs:q.dtFs??.00125,polarization:q.polarization??[0,0,1]});
   if(task==='tddft_response')Object.assign(copy,{nenergy:3000,deEV:.01});
   if(task==='tddft_pulse')Object.assign(copy,{durationFs:Math.min(6,copy.steps*copy.dtFs),photonEV:3.1,intensityWcm2:5e13});
   load(copy);
  };
  el('SalCurrent').onclick=()=>{
   const m=state.m,axes=['x','y','z'];
   if(!m?.atoms?.length||m.charge||m.multiplicity>1){status.textContent=t('Use a neutral singlet or a raw input.','中性一重項を使うか、入力ファイルを直接開いてください。');return}
   if(m.cell&&(!Array.isArray(m.cell)||m.cell.length!==3||!m.cell.every((row,i)=>Array.isArray(row)&&row.length===3&&row.every((v,k)=>Number.isFinite(v)&&(i===k?v>0:Math.abs(v)<1e-10))))){
    status.textContent=t('Use a raw input for non-orthogonal cells.','斜交セルは入力ファイルを直接開いてください。');return;
   }
   const periodic=!!m.cell,cellA=periodic?m.cell.map((v,i)=>v[i]):q.cellA;
   const shift=axes.map(k=>m.atoms.reduce((s,a)=>s+a[k],0)/m.atoms.length);
   const atoms=m.atoms.map(a=>[a.el,...axes.map((k,i)=>periodic?a[k]-Math.floor(a[k]/cellA[i])*cellA[i]:a[k]-shift[i])]);
   const pseudos=Object.fromEntries([...new Set(atoms.map(a=>a[0]))].map(s=>[s,q.pseudos[s]||{file:'',lloc:null,valence:null}]));
   const count=atoms.reduce((s,[key])=>s+pseudos[key].valence,0);
   const next={...q,name:'Aether',periodic,coordinates:'cartesian',atoms,pseudos,cellA,kgrid:[1,1,1],nstates:Math.max(q.nstates||0,Math.ceil(count/2)+4)};
   if(!periodic){delete next.dc;delete next.temperatureK}
   load(next);
   status.textContent=t('Review coordinates, states and pseudopotentials under Complete input.','全入力条件で座標・状態数・元素ごとの擬ポテンシャルを確認してください。');
   raw.closest('details').open=true;
  };
 }
 function refreshFields(){
  const target=k=>k.includes('.')?request[k.split('.')[0]]:request;
  const key=k=>k.split('.').at(-1);
  const gap=request.kind==='gapResponse',carbon=gap&&['diamond','Si'].includes(request.crystal);
  const fields=paths[kind.value].filter(k=>target(k)?.[key(k)]!=null&&(!k.startsWith('epc')||request.epc==='aether-epc-x')&&(k!=='edgeSteps'||carbon));
  el('Fields').innerHTML=fields.map((k,i)=>{
   const v=target(k)[key(k)];
   const title=request.kind==='instanton'&&k==='durationFs'?t('Imaginary time · fs','虚時間 · fs'):request.kind==='hubbardRing'&&k==='sites'?t('Sites · 6, 10, 14, …, 98','サイト数 · 6、10、14 … 98'):request.kind==='dmrg'&&k==='sites'?t('Sites','サイト数'):request.kind==='dmrg'&&k==='toleranceHa'?t('Energy tolerance · Ha','エネルギー許容差 · Ha'):t(...labels[k]);
   return field(title,'matF'+i,Array.isArray(v)?v.join(' '):v,'text','autocomplete="off"');
  }).join('')+(request.quasiparticles?select('BSE','matQP',{gw:'G₀W₀',ks:'KS'}):'');
  if(['instanton','transferRoutes','instantonSampling'].includes(request.kind)){
   const model=request.surface||request;
   const choices=model.coordinates.flatMap((c,i)=>c.massU>=.99&&c.massU<=1.02?
    ['<label><input type="checkbox" data-transfer-index="'+i+'" '+(c.deuterate?'checked':'')+'>'+E(c.label)+'</label>']:[]);
   if(choices.length){
    el('Fields').insertAdjacentHTML('beforeend','<div style="grid-column:1/-1">'+t('Replace H with D at','D に置き換える位置')+
     '<div class="qsAtoms">'+choices.join('')+'</div></div>');
    for(const check of el('Fields').querySelectorAll('[data-transfer-index]')){
     check.oninput=e=>{
      e.stopPropagation();
      if(dirty||el('Save').disabled){check.checked=!check.checked;return}
      const q=structuredClone(request);
      (q.surface||q).coordinates[Number(check.dataset.transferIndex)].deuterate=check.checked;
      load(q);
     };
    }
   }
  }
  if(request.kind==='quantumConformers'||request.kind==='overlapCI'&&!request.cell){
   el('Fields').insertAdjacentHTML('beforeend',button('ThisMolecule',t('Use current molecule','現在の分子を使う'))+
    '<small>'+E(request.atoms.length+t(' atoms',' 原子'))+'</small>');
   el('ThisMolecule').onclick=()=>{
    if(dirty||el('Save').disabled)return;
    const m=state.m;
    if(!m?.atoms?.length||m.cell||m.charge||Molecule.electrons(m)%2||(m.multiplicity||1)!==1){
     status.textContent=t('Choose a neutral singlet.','中性の一重項を選んでください。');return;
    }
    const q=structuredClone(request);
    q.atoms=m.atoms.map(({el,x,y,z})=>({el,x,y,z}));q.charge=0;
    for(const key of ['groups','edges','blockElectrons','bonds'])delete q[key];
    if(q.kind==='quantumConformers'){
     q.sites=q.atoms.flatMap((a,i)=>a.el==='H'&&(!view.selected.length||view.selected.includes(i))?[i+1]:[]);
     if(!q.sites.length){status.textContent=t('Select hydrogen sites.','対象とする水素を選んでください。');return}
    }else q.verifyFull=false;
    load(q);status.textContent=m.name;
   };
  }
  if(request.kind==='gfn2Xtb'){
   const count=request.coordinates?.length??3*request.atoms.length;
   el('Fields').insertAdjacentHTML('afterbegin',select(t('Calculation','計算内容'),'matXTask',{
    gradient:t('Analytic gradient','解析勾配'),batch:t('Displacement series','微小変位の一括計算'),hessian:t('Hessian from gradients','勾配からヘッセ行列')})+
    select(t('Electronic state','電子状態'),'matXReuse',{sample:t('Reuse · check first pair','再利用・最初の2点を照合'),all:t('Reuse · check every point','再利用・全点を照合'),none:t('Reuse · no check','再利用・照合なし'),off:t('Start fresh at every point','毎回初期化')})+
    button('XCurrent',t('Use current molecule','現在の分子を使う'))+'<small>'+E(request.atoms.length+t(' atoms',' 原子')+
    (request.task==='gradient'?'':' · ± '+count+t(' coordinates',' 座標')))+'</small>');
   const task=el('XTask'),reuse=el('XReuse');
   task.value=request.task??'gradient';
   reuse.value=request.reuse===false?'off':request.verify??'sample';
   reuse.disabled=task.value==='gradient';
   for(const menu of [task,reuse])menu.onchange=()=>{
    if(dirty||el('Save').disabled)return;
    const q={...request,task:task.value,reuse:reuse.value!=='off',verify:reuse.value==='off'?'none':reuse.value};
    if(q.task==='gradient')delete q.coordinates;
    load(q);
   };
   el('XCurrent').onclick=()=>{
    if(dirty||el('Save').disabled)return;
    const m=state.m;
    if(!m?.atoms?.length||m.cell){status.textContent=t('Choose an isolated molecule.','孤立分子を選んでください。');return}
    const q={...request,charge:m.charge??0,multiplicity:m.multiplicity??1,atoms:m.atoms.map(({el,x,y,z})=>({el,x,y,z}))};
    delete q.coordinates;
    if(task.value!=='gradient'&&view.selected.length)q.coordinates=[...view.selected].flatMap(atom=>['x','y','z'].map(axis=>({atom,axis})));
    load(q);status.textContent=m.name;
   };
  }
  if(request.kind==='mp2Derivatives'){
   el('Fields').insertAdjacentHTML('beforeend',button('MP2Current',t('Use current molecule','現在の分子を使う'))+
    '<small>'+E(request.molecule.basis+' · '+(request.coordinates?.length??3*request.molecule.atoms.length)+t(' coordinates',' 座標'))+'</small>');
   el('MP2Current').onclick=()=>{
    if(dirty||el('Save').disabled)return;
    const m=state.m;
    if(!m?.atoms?.length||m.cell||Molecule.electrons(m)%2||(m.multiplicity||1)!==1){
     status.textContent=t('Choose an isolated closed-shell singlet.','孤立した閉殻一重項の分子を選んでください。');return;
    }
    const q=structuredClone(request);
    q.molecule={basis:q.molecule.basis,charge:m.charge??0,atoms:m.atoms.map(({el,x,y,z})=>({el,x,y,z}))};
    const atoms=view.selected.length?[...view.selected]:m.atoms.map((_,i)=>i);
    q.coordinates=atoms.flatMap(atom=>['x','y','z'].map(axis=>({atom,axis})));
    load(q);
    status.textContent=m.name+' · '+(1+4*q.coordinates.length)+t(' gradient evaluations. Review the basis and coordinates under Complete input.',' 回の勾配評価。全入力条件で基底と座標を確認してください。');
   };
  }
  if(request.kind==='materialResponse'){
   el('Fields').insertAdjacentHTML('afterbegin',select(t('Analysis','解析'),'matResponse',{elastic:t('Elastic moduli','弾性率'),ionic:t('Ion conduction','イオン伝導'),thermal:t('Thermal conductivity','熱伝導率'),superconducting:t('Superconducting Tc','超伝導転移温度')}));
   el('Response').value=request.task;
   el('Response').onchange=e=>{if(!dirty)load({...request,task:e.target.value})};
  }
  if(request.kind==='crystalSymmetry'){
   el('Fields').insertAdjacentHTML('afterbegin',select(t('Time reversal','時間反転'),'matTimeRev',{true:t('Use','使う'),false:t('Off','使わない')}));
   el('TimeRev').value=String(request.timeReversal??false);
   el('TimeRev').onchange=e=>{if(!dirty)load({...request,timeReversal:e.target.value==='true'})};
  }
  if(request.kind==='iceRules'&&!request.gro){
   const data=el('Fields');
   data.insertAdjacentHTML('afterbegin',select(t('Stacking','氷の種類'),'matIcePhase',{Ic:'Ic',Ih:'Ih',Isd:'Isd',XI:'XI'})+
    (request.phase==='Ic'?select(t('Hydrogen pattern','水素の並び'),'matIceIndex',{0:'1',1:'2',2:'3',3:'4'}):''));
   el('IcePhase').value=request.phase;
   el('IcePhase').onchange=e=>{if(!dirty)load({...materialExamples['ice-rules'],a:request.a,oh:request.oh,seed:request.seed,phase:e.target.value,index:0})};
   if(el('IceIndex')){
    el('IceIndex').value=String(request.index??0);
    el('IceIndex').onchange=e=>{if(!dirty)load({...request,index:+e.target.value})};
   }
  }
  if(gap){
   const data=el('Fields'),options=items=>Object.fromEntries(items.map(k=>[k,k.startsWith('gth-')?k.toUpperCase():k]));
   data.insertAdjacentHTML('afterbegin',
    select(t('Crystal','結晶'),'matGapCrystal',{diamond:t('Diamond','ダイヤモンド'),LiH:'LiH / LiD',Si:t('Silicon','シリコン'),LiF:'LiF',MgO:'MgO',NaCl:'NaCl'})+
    select(t('Method','手法'),'matGapMethod',options(gapMethods))+
    select(t('Orbital basis','電子基底'),'matGapBasis',options(gapBases))+
    select(t('Pseudopotential','擬ポテンシャル'),'matGapPseudo',options(gapPseudos)));
   if(request.crystal==='LiH')data.insertAdjacentHTML('beforeend',select(t('Nuclei','核'),'matGapIsotopes',{true:t('Fixed + H / D','固定核と H / D'),false:t('Fixed only','固定核のみ')}));
   el('GapCrystal').value=request.crystal;
   el('GapCrystal').onchange=e=>{
    if(dirty){e.target.value=request.crystal;return}
    const g=gapExamples()[e.target.value];
    load(g.request,g.result,demo);
   };
   for(const [k,id] of [['method','GapMethod'],['basis','GapBasis'],['pseudo','GapPseudo'],['isotopes','GapIsotopes']]){
    const node=el(id);if(!node)continue;
    node.value=String(request[k]);
    node.oninput=()=>{if(!dirty)request[k]=k==='isotopes'?node.value==='true':node.value};
   }
  }
  if(request.kind==='atomPimd'){
   const electronic=request.potential?.type==='pyscf';
   const data=el('Fields');
   data.insertAdjacentHTML('beforeend',button('PimdForce',electronic?t('Ar · periodic example','Ar · 周期系の例'):t('H₂O · ab initio PIMD','H₂O · 第一原理 PIMD')));
   el('PimdForce').onclick=()=>{
    if(dirty)return;
    if(electronic)return example();
    const r=packageResources.pimdWater;
    load(r.settings,r,demo);
   };
   if(electronic){
    const spec=request.potential;
    const bases=['sto-3g','3-21g','6-31g','6-31g*','def2-svp','def2-tzvp','cc-pvdz'];
    data.insertAdjacentHTML('beforeend',
     select(t('Method','手法'),'matMethod',{RHF:'RHF',PBE:'PBE',PBE0:'PBE0',B3LYP:'B3LYP'})+
     select(t('Basis','基底'),'matBasis',Object.fromEntries(bases.map(b=>[b,b.toUpperCase()])))+
     select(t('Initial density','初期電子密度'),'matReuse',{true:t('Reuse by bead','ビーズ別に再利用'),false:t('Independent','毎回再計算')})+
     button('UseMolecule',t('Use current molecule','現在の分子を使う')));
    el('Method').value=spec.method;el('Basis').value=spec.basis;el('Reuse').value=String(spec.reuseDensity??true);
    el('Method').oninput=()=>{if(!dirty){
     spec.method=el('Method').value;
     if(spec.method==='RHF')delete spec.gridLevel;
     else spec.gridLevel??=2;
    }};
    el('Basis').oninput=()=>{if(!dirty)spec.basis=el('Basis').value};
    el('Reuse').oninput=()=>{if(!dirty)spec.reuseDensity=el('Reuse').value==='true'};
    el('UseMolecule').onclick=()=>{
     if(dirty||el('Save').disabled)return;
     const m=state.m;
     const masses={H:1.007825,He:4.002603,Li:7.016004,Be:9.012183,B:11.009305,C:12,N:14.003074,O:15.994915,F:18.998403,Ne:19.99244,Na:22.989769,Mg:23.985042,Al:26.981539,Si:27.976927,P:30.973762,S:31.972071,Cl:34.968853,Ar:39.962383};
     if(!m?.atoms?.length||m.cell||m.atoms.length>32||m.atoms.some(a=>!Object.hasOwn(masses,a.el))||Molecule.electrons(m)%2||(m.multiplicity||1)!==1){
      status.textContent=t('Choose an isolated singlet with up to 32 atoms from H to Ar.','H から Ar の 32 原子以下の孤立一重項を選んでください。');return;
     }
     const q={...request,potential:{...spec,charge:m.charge??0},atoms:m.atoms.map(({el,x,y,z,mass})=>({el,x,y,z,massU:mass??masses[el]}))};
     if(q.atoms.length>1)q.probe=view.selected.length===2?[...view.selected]:[0,1];
     else{delete q.probe;q.safety={...q.safety};delete q.safety.minContactA}
     load(q);
     status.textContent=m.name+' · '+t('Check isotope masses, probe and safety thresholds under complete input.','全入力条件で同位体質量・原子対・停止条件を確認してください。');
    };
   }
  }
  if(request.kind==='observableStudy'){
   const label=t('Selection policy','計算点の選択');
   el('Fields').insertAdjacentHTML('beforeend',select(label,'matPolicy',{single:t('Independent scores','個別に採点'),batch:t('Conditional batch','重複を抑えた一括選択'),mix:t('Adaptive kernels + batch','複数モデルで一括選択'),custom:t('From JSON','JSON の設定')}));
   const sel=el('Policy'),initial=structuredClone(request);
   sel.value=(request.kernelScales||[1]).join(',')==='1'?(request.diverseBatch?'batch':'single'):'custom';
   sel.oninput=()=>{
    if(dirty)return;
    if(sel.value==='custom'){request.kernelScales=initial.kernelScales;request.diverseBatch=initial.diverseBatch}
    else{request.kernelScales=sel.value==='mix'?[.5,1,2]:[1];request.diverseBatch=sel.value!=='single'}
   };
  }
  if(request.kind==='targetGrid'||request.kind==='dmrg'){
   const dmrg=request.kind==='dmrg',data=el('Fields');
   const flag=dmrg?'exactCheck':'audit';
   data.insertAdjacentHTML('beforeend',select(dmrg?t('Reference','参照計算'):t('Verification','検算'),'matAudit',
    {false:t('Skip','なし'),true:dmrg?t('Exact diagonalization','厳密対角化'):t('All points · extra cost','全点検算 · 追加計算あり')}));
   el('Audit').value=String(request[flag]??dmrg);
   el('Audit').oninput=()=>{if(!dirty)request[flag]=el('Audit').value==='true'};
   if(request.task==='gap'){
    data.insertAdjacentHTML('beforeend',button('DiamondGrid',t('Diamond · checked AO model','ダイヤモンド · 検算付き AO モデル')));
    el('DiamondGrid').onclick=()=>{
      if(dirty)return;
      const q=packageResources.diamondStudy;
      load(q,{...packageResources.diamondPreview,settings:q},demo);
    };
   }
   if(Array.isArray(request.atoms)){
    const bases=['sto-3g','3-21g','6-31g','cc-pvdz','def2-svp'];
    data.insertAdjacentHTML('beforeend',field(t('Basis','基底'),'matBasis',request.basis,'text','list="matMolecularBasis"')+
     '<datalist id="matMolecularBasis">'+bases.map(b=>'<option>'+b+'</option>').join('')+'</datalist>'+
     (dmrg?'':select(t('Method','手法'),'matMethod',{RHF:'RHF',PBE:'PBE',PBE0:'PBE0',B3LYP:'B3LYP'}))+
     button('UseMolecule',t('Use current molecule','現在の分子を使う')));
    el('Basis').oninput=()=>{if(!dirty)request.basis=el('Basis').value.trim()};
    if(dmrg){
     data.insertAdjacentHTML('beforeend',select(t('Active orbitals · up to 6 for relaxation','活性軌道 · 最適化は最大6軌道'),'matOrbitalMethod',
       {RHF:t('Keep RHF orbitals','RHF 軌道を固定'),'DMRG-SCF':'DMRG-SCF','DMRG-SCF+NEVPT2':'DMRG-SCF + NEVPT2'}));
     el('OrbitalMethod').value=request.orbitalMethod||'RHF';
     el('OrbitalMethod').oninput=()=>{if(!dirty)request.orbitalMethod=el('OrbitalMethod').value};
    }
    if(!dmrg){el('Method').value=request.method;el('Method').oninput=()=>{if(!dirty)request.method=el('Method').value}}
    el('UseMolecule').onclick=()=>{
     if(dirty||el('Save').disabled)return;
     const m=state.m;
     if(!m?.atoms?.length||Molecule.electrons(m)%2||(m.multiplicity||1)!==1){status.textContent=t('Choose a closed-shell singlet.','閉殻一重項の分子を選んでください。');return}
     const q={...request,charge:m.charge??0,atoms:m.atoms.map(({el,x,y,z})=>({el,x,y,z}))};
     if(!dmrg&&view.selected.length===2)q.bond=view.selected.map(i=>i+1);
     load(q);
     status.textContent=m.name+' · '+(dmrg?t('Review the active space and basis.','活性空間と基底を確認してください。'):t('Check the atom pair, range and curvature limit.','原子番号・範囲・曲率の上限を確認してください。'));
    };
   }
  }
  if(request.kind==='periodicNEO'&&['fragment','dc'].includes(request.electronicSolver)){
   const data=el('Fields');
   for(const [key,label,val] of [['fragmentSize',t('Core orbitals','中心軌道数'),24],['fragmentBuffer',t('Buffer orbitals','周辺軌道数'),8],['fragmentExtra',t('Extra states','追加状態数'),1],['fragmentTolerance',t('Residual · Ha','残差 · Ha'),1e-11]]){
    if(request.electronicSolver==='dc'&&key==='fragmentExtra')continue;
    const id='Frag'+key;data.insertAdjacentHTML('beforeend',field(label,'mat'+id,request[key]??val,'number','step="any"'));
    el(id).oninput=()=>{if(!dirty)request[key]=el(id).valueAsNumber};
   }
  }
  if(request.kind==='localNEO'){
   el('Fields').insertAdjacentHTML('beforeend',button('UseSite',t('Use the selected crystal site','結晶で選択した原子を中心にする')));
   el('UseSite').onclick=()=>{
    if(dirty){status.textContent=t('Apply the edited JSON first.','先に編集内容を反映してください。');return}
    const m=state.m;
    if(!Array.isArray(m?.cell)||m.cell.length!==3||!m.cell.every(row=>Array.isArray(row)&&row.length===3&&row.every(Number.isFinite))||view.selected.length!==1||!m.atoms[view.selected[0]]){
     status.textContent=t('Select one atom in a periodic cell first.','セルを持つ結晶で原子を1個選んでください。');return;
    }
    const bands={cell:m.cell,atoms:m.atoms.map(({el,x,y,z})=>({el,x,y,z})),repeat:[1,1,1]};
    load({...request,bands,center:view.selected[0]+1,action:'select'});
   };
  }
  const neo=request.kind==='periodicNEO';
  if(neo){
   el('Fields').insertAdjacentHTML('beforeend',button('LiHChecks',t('LiH / LiD · basis test','LiH / LiD · 基底検証')));
   el('LiHChecks').onclick=()=>{
    if(dirty)return;
    const {request:q,result:r}=packageResources.lihStudy;
    load(q,r,demo);
    el('Intro').textContent=t('LiH / LiD · 8³ · TZV2P. The chart compares four bases at fixed lattice constant 4.08 Å.',
      'LiH / LiD · 8³ · TZV2P。格子定数を 4.08 Å に固定し、4種類の基底を比較します。');
   };
  }
  const options=request.kind==='overlapCI'?[
   ['localBasis',t('Basis','電子基底'),{},request.cell?'gth-szv':'sto-3g'],
   ['verifyFull',t('Full FCI check','全系 FCI 照合'),{true:t('Run','実行'),false:t('Skip','省略')},false]
  ]:request.kind==='quantumConformers'?[
   ['localBasis',t('Basis','電子基底'),{},'sto-3g'],
   ['xc','XC',{'lda,vwn':'LDA / VWN',pbe:'PBE',pbe0:'PBE0',b3lyp:'B3LYP'},'lda,vwn'],
   ['localBatches',t('Quadrature','積分'),{true:t('Local batches · LDA','局所バッチ · LDA'),false:t('Standard','標準')},false]
  ]:request.kind==='localNEO'?[
   ['action',t('Task','操作'),{select:t('Inspect region','領域を確認'),calculate:t('NEO-HF · H / D','NEO-HF · H / D')},'select'],
   ['wholeWaters',t('Complete waters','水分子を丸ごと含める'),{true:t('Yes','はい'),false:t('No','いいえ')},true],
   ['localBasis',t('Electronic basis','電子基底'),{},'sto-3g']
  ]:request.kind==='mlpSearch'?[
   ['foldRepeats',t('Identical repeats · one free start','完全な繰り返し · 拘束なしの1初期構造'),{false:t('Full cell','全体'),true:t('Fold repeats','並進対称性で圧縮')},false],
   ['compact',t('Output','出力'),{false:t('All atoms','全原子'),true:t('Repeating unit only','反復単位のみ')},false]
  ]:neo?[
   ['electronicSolver',t('Electronic states','電子固有値解法'),{auto:t('Automatic','自動'),full:t('Full','全固有値'),subset:t('Selected states','部分固有値'),iterative:t('Iterative','反復法'),dc:t('Self-consistent fragments','自己無撞着な領域分割'),fragment:t('Fragment orbitals','領域分割と軌道再構成'),chebyshev:t('Chebyshev filter','チェビシェフフィルター')},'auto'],
   ['pairMode',t('Nuclear pairs','量子核ペア'),{auto:t('Automatic','自動'),sparse:t('Sparse','疎形式'),dense:t('Dense','密形式')},'auto'],
   ['radialMode',t('Radial fields','動径場'),{auto:t('Automatic','自動'),stream:t('Stream','逐次処理'),dense:t('Dense','密形式')},'auto'],
   ['epc','EPC',{none:t('None','なし'),'epc17-2':'epc17-2','epc17-1':'epc17-1','aether-epc-x':'Aether EPC-X · β'},'none'],
   ['epcGrid',t('EPC quadrature','EPC 積分'),{standard:t('Standard','標準'),fine:t('Fine','精密')},'standard'],
   ['gradient',t('Derivatives','微分'),{false:t('Energy','エネルギー'),true:t('Analytic gradient','解析勾配')},false],
   ['symmetry',t('Symmetry','対称性'),{'time-reversal':t('Time reversal','時間反転'),rocksalt:t('Cubic · rocksalt','立方晶 · 岩塩型')},'time-reversal'],
   ['device',t('Density','密度'),{cpu:'CPU · FP64',opencl:'OpenCL → FP64'},'cpu'],
   ['basis',t('Electronic basis','電子基底'),{},'gth-szv']
  ]:[];
  const extra=request.kind==='dmrg'?{'dmrg':'H₄ · CAS(4,4)','dmrg-hubbard':'Hubbard · 6','dmrg-spin':'Heisenberg · 12'}:neo?{'periodic-rocksalt':'LiH · 4³ → 16³','periodic-epc':'H₂ · EPC + spdf','periodic-epcx':'H₂ · EPC-X','periodic-opt':t('H₂ · Optimize','H₂ · 構造最適化')}:request.kind==='observableStudy'?{'observable-fhf':'FHF⁻ · 28 / 80','observable-dft':'PBE · 40 / 80','observable-conditional':'PBE · 28 / 80','observable-dft-challenge':'BLYP · 28 / 80', 'observable-study':t('q, R · model','q, R · 模型')}:request.kind==='latticeResponse'?{'lattice-scattering':t('LiH · Scattering','LiH · 散乱')}:{};
  el('Fields').insertAdjacentHTML('beforeend',options.map(([k,label,choices])=>k==='localBasis'?field(label,'matOptlocalBasis','sto-3g','text'):k==='basis'?field(label,'matOptbasis','gth-szv','text','list="matBasisList"')+'<datalist id="matBasisList"><option>gth-szv</option><option>gth-dzvp</option><option>gth-tzvp</option><option>gth-tzv2p</option><option>gth-dzvp-molopt</option></datalist>':select(label,'matOpt'+k,choices)).join('')+Object.entries(extra).map(([k,label])=>button(k,label)).join(''));
  for(const [k,,,v] of options){
   const data=k==='basis'?request.bands:request;
   const node=el('Opt'+k);
   const prop=k==='localBasis'?'basis':k;
   node.value=String(data[prop]??v);
   node.oninput=()=>{if(!dirty){data[prop]=typeof v==='boolean'?node.value==='true':node.value;if(k==='epc'&&node.value!=='aether-epc-x'){delete data.epcResponse;delete data.epcMassDamping}}};
   if(k==='gradient'&&request.optimization){node.value='true';node.disabled=true}
  }
  for(const k of Object.keys(extra))el(k).onclick=()=>{const g=materialGallery[k];load(g.request,g.result,demo)};
  function change(){
   clear();
   try{
    if(dirty)throw Error(t('Apply JSON edits first.','先に JSON を反映してください。'));
    const vals=fields.map((k,i)=>{
     const text=el('F'+i).value.trim(),v=k==='center'||Array.isArray(target(k)[key(k)])?text.split(/[,\s×]+/).map(Number):[Number(text)];
     if(!text||v.some(x=>!Number.isFinite(x)))throw Error(t('Check numeric fields.','数値を確認してください。'));
     if(k==='center'){
      if(![1,3].includes(v.length))throw Error(t('Choose a site or enter x y z.','原子番号または x y z を入力してください。'));
      return v.length===1?v[0]:v;
     }
     return Array.isArray(target(k)[key(k)])?v:v[0];
    });
    fields.forEach((k,i)=>{if(!k.startsWith('epc')||request.epc==='aether-epc-x')target(k)[key(k)]=vals[i]});
    if(request.kind==='salmon'&&request.dc){
     for(const k of Object.keys(request.dc)){
      const input=el('SalDC'+k);
      if(!input)continue;
      const text=input.value.trim(),values=text.split(/[,\s×]+/).map(Number),triple=['buffer','fragments'].includes(k);
      if(!text||values.length!==(triple?3:1)||values.some(v=>!Number.isFinite(v)))throw Error(t('Check the DC settings.','分割統治の設定を確認してください。'));
      request.dc[k]=triple?values:values[0];
     }
    }
    if(request.kind==='hubbardRing'){
     if(request.sites<6||request.sites>98||request.sites%4!==2)throw Error(t('Choose 6, 10, 14, …, 98 sites.','サイト数は 6、10、14 … 98 のいずれかです。'));
     if(!Array.isArray(request.uOverT)||request.uOverT.length>256||request.uOverT.some(x=>x<.5||x>40))throw Error(t('Enter 1–256 values of U/t from 0.5 to 40.','U/t は 0.5〜40 の数を 1〜256 個指定してください。'));
    }
    if(request.kind==='periodicNEO'&&request.electronicSolver==='dc')delete request.fragmentExtra;
    if(request.kind==='periodicNEO' && !['fragment','dc'].includes(request.electronicSolver)){
     for(const name of ['fragmentSize','fragmentBuffer','fragmentExtra','fragmentTolerance'])delete request[name];
    }
    if(request.kind==='quantumConformers'&&request.xc!=='lda,vwn'){
     request.localBatches=false;el('OptlocalBatches').value='false';
    }
    if(gap)gapRequest(request);
    if(request.epc==='aether-epc-x'){request.epcResponse??=.08;request.epcMassDamping??=.35}
    if(el('QP')){
      request.quasiparticles=el('QP').value;
      if(request.quasiparticles==='gw'){request.nw??=24;delete request.scissorEV}
      else delete request.nw;
    }
    raw.value=JSON.stringify(request,null,2);el('Go').disabled=!ready;el('Save').disabled=false;
   }catch(e){status.textContent=e.message;el('Go').disabled=el('Save').disabled=true}
  }
  if(el('QP'))el('QP').value=request.quasiparticles;
  if(request.kind==='salmon')salmonForm();
  else el('Go').textContent=t('Run locally','ローカル実行');
  const lines=el('Fields').querySelectorAll('input');
  for(const node of lines)node.autocomplete='off';
  el('Fields').oninput=e=>{if(e.target.id!=='matGapCrystal')change()};
  if(el('OptelectronicSolver'))el('OptelectronicSolver').onchange=()=>{if(!dirty&&!el('Save').disabled)refreshFields()};
  if(el('Optepc'))el('Optepc').onchange=()=>{if(!dirty&&!el('Save').disabled)refreshFields()};
 }
 function load(q,r,src){
  clear();const id=identify(q);
  if(q.kind==='gapResponse')q=gapRequest(q);
  document.getElementById('panelTitle').textContent=Object.hasOwn(pathJobs,id)?names[id]:q.kind==='atomPimd'?'PIMD':q.kind==='dmrg'?'DMRG':q.kind==='targetGrid'?t('Adaptive grid','必要な計算点の選択'):q.kind==='observableStudy'?t('Research goal','研究目的'):q.kind==='nuclearPath'?t('Anharmonic nuclei','非調和核'):t('Crystal properties','結晶の物性');
  if(!r&&q.kind==='mlpSearch')q={memoryMB:1024,maxSeconds:120,...q};
  request=structuredClone(q);kind.value=id;dirty=false;raw.value=JSON.stringify(q,null,2);
  el('Intro').textContent=src===demo?info[id]:info[id].replace(/^(LiH|H₂) · /,'');
  if(q.kind==='atomPimd'&&q.potential?.type==='pyscf')el('Intro').textContent=t('PySCF computes forces for each bead. This short run tests the workflow. Check masses and sample much longer for averages.','各ビーズの力を PySCF で計算します。短時間の動作例です。平均値を調べるには質量を確認し、長く計算してください。');
  if(q.kind==='gapResponse')el('Intro').textContent=q.crystal==='diamond'?
   t('Locate the conduction minimum along Γ–X. The band plot shows KS energies before the exchange correction.','Γ–X 上で伝導帯の谷を探します。バンド図は交換補正前の KS エネルギーです。'):
   t('Compare the same crystal with fixed nuclei, hydrogen and deuterium. The lattice stays fixed.','結晶の大きさを固定し、固定核・水素・重水素のギャップを比べます。');
  if(q.bands?.atoms&&q.kind!=='solidProperties'){
   const counts=new Map();
   for(const a of q.bands.atoms)counts.set(a.el,(counts.get(a.el)||0)+1);
   const name=Array.from(counts,([el,n])=>el+(n>1?n:'' )).join('');
   el('Intro').textContent=name+' · '+info[id].replace(/^(LiH|H₂) · /,'');
  }
  if(q.diamondAO)el('Intro').textContent=t('Diamond · 9³ AO interpolation, checked at 66 points. The small basis limits accuracy. Use equal grid dimensions.','ダイヤモンド · 9³ の原子軌道補間を66点で検算。最小基底の誤差が残ります。格子は3軸を同じ数にします。');
  if(q.kind==='observableStudy'&&q.question)el('Intro').textContent=q.synthetic?t('Does the isotope change localization? Synthetic two-dimensional surfaces.','同位体置換でプロトンの位置は変わるか。2次元の合成曲面で調べます。'):q.question;
  if(q.symmetry==='rocksalt'&&src===demo)el('Intro').textContent=t('LiH · Six-rank mesh study. Run locally evaluates the displayed grid on one process.','LiH · 6 プロセスでの収束検査。ローカル実行は指定格子だけを 1 プロセスで計算します。');
  el('Go').disabled=!ready;el('Save').disabled=false;
  refreshFields();
  if(r)display(r,src);
 }
 const demo=t('Saved example · exploratory','保存済みの計算例 · 試験条件');
 function example(){
  const id=kind.value,g=id==='gap-response'?gapExamples()[request?.kind==='gapResponse'?request.crystal:'diamond']:materialGallery[id];
  if(['gfn2-xtb','quantum-conformers','overlap-ci','overlap-ci-gamma','salmon','local-neo','crystal-symmetry','material-response','porous','ice-rules','phase-diagram','hubbard-ring','symmetric-scan'].includes(id))return load(materialExamples[id]);
  // Use exactly the stored inputs for the sample. Desktop time limits are separate.
  load(g.request,g.result,demo);
 }
 raw.oninput=()=>{clear();dirty=true;el('Go').disabled=el('Save').disabled=true;status.textContent=t('Apply the edited JSON to continue.','編集した JSON を反映してください。')};
 el('Apply').onclick=()=>{try{load(JSON.parse(raw.value))}catch(e){status.textContent=e.message}};
 el('Reset').onclick=kind.onchange=example;
 el('Save').onclick=()=>toJSON(kind.value,request);
 el('File').onchange=async e=>{
  const f=e.target.files[0];if(!f)return;
  try{
   if(f.size>8000000)throw Error('Use files under 8 MB');
   const text=await f.text();
   if(/\.dat$/i.test(f.name)){
     if(kind.value==='target-gap'){
      const q={...request,hrText:text};delete q.diamondAO;delete q.gapEV;delete q.hoppingEV;
      load(q);status.textContent=t('Review mesh and occupied bands.','格子と占有バンド数を確認してください。');return;
     }
     load({kind:'solidProperties',task:'topology',model:'wannier90',grid:24,occupied:1,planeKz:0,hrText:text});
     status.textContent=t('Check occupied bands and kz.','占有バンド数と kz を確認してください。');
   }else if(/\.cif$/i.test(f.name)){
     if(!/_(?:symmetry_Int_Tables_number|space_group_IT_number)\s+1(?=\s|$)/i.test(text)||/_(?:space_group_symop_operation_xyz|symmetry_equiv_pos_as_xyz)/i.test(text))throw Error('Expand symmetry to explicit P1 first');
     const c=Structures.read(text,'cell.cif');
     if(c.length!==1||!c[0].cell||c[0].warnings?.some(w=>/部分占有|代替位置/.test(w)))throw Error('Specify one explicit P1 cell with full occupations');
     if(kind.value==='porous'||kind.value==='crystal-symmetry'){
      const q=structuredClone(request);
      q.cell=c[0].cell;q.atoms=c[0].atoms.map(({el,x,y,z})=>({el,x,y,z}));
      load(q);status.textContent=kind.value==='crystal-symmetry'?t('Check the k mesh.','k 点メッシュを確認してください。'):t('Review element types, probe radius and cutoff.','元素、プローブ半径、相互作用の範囲を確認してください。');return;
     }
     if(kind.value==='local-neo'){
      const input=structuredClone(materialExamples['local-neo']);
      input.bands={cell:c[0].cell,atoms:c[0].atoms.map(({el,x,y,z})=>({el,x,y,z})),repeat:[1,1,1]};
      input.center=Math.max(1,input.bands.atoms.findIndex(a=>a.el==='H')+1);
      load(input);return;
     }
     const q=structuredClone(materialExamples['periodic-neo']);
     q.bands.cell=c[0].cell;q.bands.atoms=c[0].atoms.map(({el,x,y,z})=>({el,x,y,z}));q.sites=q.bands.atoms.flatMap((a,i)=>a.el==='H'?[i+1]:[]);
     if(!q.sites.length)throw Error('No H sites for periodic NEO');
     load(q);status.textContent=t('Check H sites and cell under complete input.','全入力条件から H とセルを確認してください。');
   }else{
    const j=JSON.parse(text);
    if(j.format==='aether.salmon.v1'&&j.kind==='salmon'){
      load({kind:'salmon',outputs:{}},j,t('Imported · unverified','読み込み · 未検証'));
      el('Go').disabled=el('Save').disabled=true;
      el('Intro').textContent=t('Viewing an imported result. Open the original files to analyse again.','保存した結果を表示しています。再解析には元の出力ファイルを開いてください。');
    }else if(j.format==='aether.bands.v1'){
      load(transportJob(j));
      status.textContent=t('Review τ and chemical potential.','緩和時間と化学ポテンシャルを確認してください。');
    }else if(j.format==='aether.material-study.v1'&&j.request.kind===j.result.kind)load(j.request,j.result,t('Imported · unverified','読み込み · 未検証'));
    else load(j);
   }
  }catch(err){clear();status.textContent=err.message}finally{e.target.value=''}
 };
 async function history(){
  if(!ready)return;
  try{
   const data=await studyAPI.call('quantumReports',{summary:true});
   if(!box.isConnected)return;
   const items=data.filter(x=>x.job?.kind==='crystalStudy'&&!['quantumObservation','methodComparison','comparisonBenchmark'].includes(x.job.request?.kind)).reverse();
   if(items.length){
    el('History').innerHTML=select(t('Project runs','プロジェクト内の計算'),'matPast',{'-':t('Select a result','結果を選択'),...Object.fromEntries(items.map((x,i)=>[i,E(names[identify(x.job.request)]+' · '+new Date(x.at).toLocaleString())]))});
    el('Past').value='-';el('Past').onchange=async e=>{
     const select=e.target,index=select.value,row=items[index];if(!row)return;
     try{
      const x=row.result?row:(await studyAPI.call('quantumReports',{offset:row.offset,limit:1}))[0];
      if(!select.isConnected||select.value!==index)return;
      if(!x||x.digest!==row.digest)throw Error(t('Result changed. Refresh the project history.','計算履歴を更新してください。'));
      load(x.job.request,x.result,t('Project result','プロジェクトの結果'));
     }catch(err){alert(err.message)}
    };
   }
  }catch(e){console.warn(e)}
 }
 el('Go').onclick=()=>runStudy();
 async function runStudy(options=null){
  const q=request,b=['overlapCI','quantumConformers','instanton','instantonSampling','transferRoutes','isotopeSweep','gfn2Xtb','mp2Derivatives','tunnelDynamics','porous','atomPimd','dmrg','targetGrid','gapResponse','periodicNEO','localNEO','mlpSearch','abinitioSOC','latticeResponse','observableStudy','nuclearPath'].includes(q.kind)?q:q.bands||{};
  const job={kind:'crystalStudy',request:q,cores:b.cores??b.threads??b.surface?.cores??1,memoryMB:b.memoryMB??b.surface?.memoryMB??1024,maxSeconds:q.maxSeconds??b.maxSeconds??b.surface?.maxSeconds??720};
  try{
   if(dirty)throw Error('Apply JSON first');
   if(options&&q.kind==='salmon'&&!q.input&&!q.outputs)Object.assign(job,options);
   if(['periodicNEO','mlpSearch','localNEO','salmon'].includes(q.kind)){
    if(new TextEncoder().encode(JSON.stringify(job)).length>=8000000)throw Error(t('Use the Python API for large files.','大きな入力ファイルは Python API を使用してください。'));
   }else if(JSON.stringify(job).length>=128000)throw Error(t('Use ae.crystal_study for inputs ≥128 kB.','128 kB 以上は ae.crystal_study を使用してください。'));
   const src=q.kind==='salmon'?t('External engine · SALMON','外部エンジン · SALMON'):t('Local calculation','ローカル計算');
   TaskDesk.submit({title:names[kind.value]||q.kind,name:q.crystalName||q.kind,level:job.cores+' CPU · '+job.memoryMB+' MiB',
    compute:()=>studyAPI.call('quantumStudy',{job}),present:r=>actions.crystalStudy(null,{q,r,src}),
    configure:()=>actions.crystalStudy(null,{q})});
  }catch(e){status.textContent=e.message}finally{controlsEl.disabled=false}
 };
 if(saved?.q){load(saved.q,saved.r,saved.src)}else if(initial?.format==='aether.bands.v1'){
  load(transportJob(initial));
  status.textContent=t('Review τ and chemical potential.','緩和時間と化学ポテンシャルを確認してください。');
 }else{
  kind.value=Object.hasOwn(paths,initial)?initial:'periodic-neo';example();
 }
 history();
};
})();

