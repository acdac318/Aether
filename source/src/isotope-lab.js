// The isotope workspace uses one-based atom numbers in files and zero-based indices in the editor.
;(()=>{
'use strict';
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const check=(ok,en,ja)=>{if(!ok)throw Error(t(en,ja))};
const finite=Number.isFinite, fmt=(x,n=5)=>finite(x)?String(+x.toPrecision(n)):'—';
const D=2.01410177812;
const isD=a=>a?.el==='H'&&Math.abs(a.mass-D)<.02;
function editMasses(ids,deuterated){
  check(!state.busy,'Wait for the active calculation to finish.','計算の終了後に編集してください。');
  const atoms=state.m.atoms;
  check(Array.isArray(ids)&&ids.every(i=>Number.isInteger(i)&&i>=0&&i<atoms.length),'Invalid atom selection.','原子の選択を確認してください。');
  const sites=[...new Set(ids)].filter(i=>atoms[i].el==='H');
  check(sites.length,'Select at least one hydrogen.','水素を選択してください。');
  const changed=sites.filter(i=>deuterated.has(i)?atoms[i].mass!==D:isD(atoms[i]));
  if(changed.length)mutate(m=>{
    for(const i of changed){
      if(deuterated.has(i))m.atoms[i].mass=D;
      else delete m.atoms[i].mass;
    }
    return sites;
  });
  return changed.length;
}
function deuterateSelected(ids=view.selected){return editMasses(ids,new Set(ids))}

// Retain only symmetries of the parent that preserve the set of variable sites.
// A pattern's representative is a permutation of the WHOLE string, not a count.
function molecularAtlas(atoms,sites,tolerance=.005){
  const n=sites.length;
  check(n&&n<=16&&n===new Set(sites).size&&sites.every(i=>atoms[i]?.el==='H'),
    'Choose 1–16 hydrogen sites.','水素を1〜16か所選択してください。');
  const index=new Map(sites.map((id,i)=>[id,i]));
  const labels=atoms.map((a,i)=>index.has(i)?'variable H':MolecularSymmetry.label(a));
  const report=MolecularSymmetry.analyze(atoms,{labels,tol:tolerance});
  const maps=[...new Map(report.operations.map(op=>{
    const permutation=sites.map(i=>index.get(op.map[i]));
    return [permutation.join(','),permutation];
  })).values()];
  const rows=[],representatives=new Map(),bits=Array.from({length:n},(_,i)=>1<<i);
  const pattern=mask=>bits.map(b=>mask&b?'D':'H').join('');
  for(let mask=0;mask<2**n;mask++){
    if(!representatives.has(mask)){
      for(const map of maps){
        let permuted=0;
        for(let i=0;i<n;i++)if(mask&bits[i])permuted|=bits[map[i]];
        representatives.set(permuted,mask);
      }
    }
    rows.push({pattern:pattern(mask),rep:pattern(representatives.get(mask))});
  }
  return {labels:sites.map(i=>'#'+(i+1)),rows,group:report.group,worst:report.worst,tolerance};
}
function sweepAtlas(result){
  const {table,siteLabels:labels}=result;
  check(result.kind==='isotopeSweep'&&Array.isArray(labels)&&labels.length&&labels.length<=20&&
    labels.every(x=>typeof x==='string'&&x.length<=64)&&new Set(labels).size===labels.length&&
    Array.isArray(table?.rows)&&table.rows.length===2**labels.length,
    'Choose a complete isotopeSweep result.','全配置の isotopeSweep 計算結果を指定してください。');
  const valid=p=>typeof p==='string'&&/^[HD]+$/.test(p)&&p.length===labels.length;
  const seen=new Set();
  const rows=table.rows.map(([pattern,,,,,,resolved,rep],i)=>{
    const metrics=table.rows[i].slice(3,6);
    check(valid(pattern)&&valid(rep)&&!seen.has(pattern)&&typeof resolved==='boolean'&&metrics.every(v=>v==null||finite(v)),
      'Invalid or repeated H/D pattern.','H/D配置の重複や値を確認してください。');
    seen.add(pattern);
    return {pattern,rep,metrics:resolved?metrics:[]};
  });
  return {labels,rows,metrics:['S / ħ','ΔS / ħ',t('Nonadditive · S / ħ','非加算項 · S / ħ')]};
}

// Small, strict RFC 4180 reader. Units are part of the column names.
function csvRows(text){
  text=text.replace(/^\ufeff/,'').replace(/\r\n?/g,'\n');
  check(text.length<=2**20,'Use CSV up to 1 MiB.','CSVは1 MiB以内にしてください。');
  const rows=[]; let row=[],value='',quoted=false,closed=false;
  for(let i=0;i<=text.length;i++){
    const c=text[i]??'\n';
    if(quoted){
      if(c!=='"')value+=c;
      else if(text[i+1]==='"'){value+='"';i++}
      else{quoted=false;closed=true}
    }else if(c===','||c==='\n'){
      row.push(value.trim());closed=false;value='';
      if(c==='\n'){if(row.some(Boolean))rows.push(row);row=[]}
    }else if(c==='"'&&!value&&!closed)quoted=true;
    else{
      check(!closed&&c!=='"','Check CSV quotation marks.','CSVの引用符を確認してください。');
      value+=c;
    }
  }
  check(!quoted&&rows.length>=2&&rows.every(r=>r.length===rows[0].length)&&new Set(rows[0]).size===rows[0].length,
    'Use one header and consistent CSV columns.','CSVの見出し・列数・引用符を確認してください。');
  return rows;
}
const asCSV=rows=>rows.map(row=>row.map(x=>finite(x)?String(x):'"'+String(x??'').replace(/^[=+\-@ \t\r\n]/,"'$&").replaceAll('"','""')+'"').join(',')).join('\r\n');
const decimal=s=>/^[+-]?(?:\d+\.?\d*|\.\d+)(?:[Ee][+-]?\d+)?$/.test(s)?Number(s):NaN;
const rateColumns=['temperature_K','isotope','k_exp_s-1','sigma_s-1','hypothesis','k_theory_s-1','condition','note'];
function parseRates(text){
  const [header,...rows]=csvRows(text);
  const keys=header.map(k=>k.toLowerCase().replace(/[\s_()⁻^-]/g,'').replace(/¹/g,'1'));
  const idx=[['temperaturek','tk','temperature'],['isotope','pattern'],['kexps1','kexp','ratepers','rate','kobs','ratepersecond'],
    ['sigmas1','sigma'],['hypothesis','model'],['ktheorys1','ktheory','predictedpers','kcalc'],['condition','id'],['note','unresolved']].map(a=>keys.findIndex(k=>a.includes(k)));
  check(rows.length<=5000&&idx.slice(0,3).every(i=>i>=0),
    'Required columns are temperature_K, isotope, k_exp_s-1 (up to 5,000 rows).','temperature_K, isotope, k_exp_s-1 が必要です（5,000行まで）。');
  return rows.map((row,i)=>{
    const [temp,label,obs,unc,model,pred,condition,note]=idx.map(j=>row[j]||'');
    const T=decimal(temp),isotope=label.toUpperCase(),k=decimal(obs),sigma=unc?decimal(unc):null,theory=pred?decimal(pred):null;
    check([T,k,...(unc?[sigma]:[]),...(pred?[theory]:[])].every(x=>finite(x)&&x>0)&&/^[HD]{1,64}$/.test(isotope)&&model.length<=100&&condition.length<=150&&note.length<=500,
      'Check temperature, positive rates, uncertainty and H/D at row '+(i+2)+'.','温度・速度・不確かさは正の数、同位体はH/Dで入力してください（'+(i+2)+'行）。');
    return {T,isotope,k,sigma,model:model||'CSV',theory,condition,note};
  });
}
// Repeated rows for different hypotheses describe the same observation. Do not
// silently pool replicates or compare models on disjoint coverage.
function compareRates(rows,{pcet=null,factor=2}={}){
  check(finite(factor)&&factor>1,'Choose an agreement factor above one.','許容倍率は1より大きくしてください。');
  const observations=new Map(),models=new Map();
  function add(name,id,data){
    if(!models.has(name))models.set(name,new Map());
    const map=models.get(name);
    check(!map.has(id),'Duplicate measurement. Use condition to identify replicates.','重複した測定点には異なる condition を指定してください。');
    map.set(id,data);
  }
  for(const r of rows){
    const id=JSON.stringify([r.condition,r.T,r.isotope]),old=observations.get(id);
    check(!old||old.k===r.k&&old.sigma===r.sigma,
      'Conflicting measurements. Use condition for independent replicates.','実測値が一致しません。独立な測定には別の condition を指定してください。');
    if(old&&r.theory==null&&!r.note&&r.model==='CSV')throw Error(t('Repeated observation. Specify condition.','測定点が重複しています。condition を指定してください。'));
    observations.set(id,r);
    if(r.theory!=null||r.model!=='CSV'||r.note)add(r.model,id,r);
  }
  if(pcet){
    const cache=new Map();
    check(!models.has('Aether PCET')&&new Set(rows.map(x=>x.T)).size<=300,
      'Use at most 300 temperatures and reserve the name Aether PCET.','温度は300種類までです。Aether PCET は予約名です。');
    for(const [id,{T,isotope}] of observations){
      let theory=null,note='';
      if(isotope.length!==1)note=t('PCET accepts H or D only.','PCETの対象はHまたはDの1サイトです。');
      else try{
        if(!cache.has(T))cache.set(T,AetherPCET.calculate({...pcet,temperature:T}));
        const r=cache.get(T);
        if(!r.converged)note=t('Increase levels.','準位数を増やしてください。');
        else theory=r[isotope].ratePerSecond;
      }catch(e){note=e.message}
      add('Aether PCET',id,{theory,note});
    }
  }
  check(observations.size*models.size<=50000,'Reduce the number of hypotheses or measurements.','仮説または測定点の数を減らしてください。');
  const reports=[];
  for(const [model,predictions] of models){
    let squared=0,matched=0,within=0,uncertain=0;
    const details=[];
    for(const [id,{T,isotope,k,sigma,condition}] of observations){
      const {theory=null,note=''}=predictions.get(id)||{};
      const logRatio=theory?Math.log10(theory)-Math.log10(k):null;
      const ok=theory!=null&&(sigma!=null?Math.abs(theory-k)<=sigma:Math.abs(logRatio)<=Math.log10(factor)+1e-12);
      if(theory){matched++;squared+=logRatio**2;if(ok)within++;if(!sigma)uncertain++}
      details.push({T,isotope,condition,k,sigma,theory,logRatio,ok,note});
    }
    reports.push({model,matched,within,uncertain,missing:observations.size-matched,
      rmse:matched?Math.sqrt(squared/matched):null,details});
  }
  return {reports,total:observations.size};
}


// The same reduced coordinates, potential and initial paths as bridge/instanton.py.
// Distinguish a synchronous starting guess from the optimized crossing order.
function surfaceModel(surface){
  const {coordinates:c,couplings=[]}=surface;
  const valid=ok=>check(ok,'Check the instanton surface and coordinate order.','インスタントン曲面と座標の順序を確認してください。');
  valid(Array.isArray(c)&&c.length>=2&&c.length<=256&&Array.isArray(couplings));
  const transfer=[],modes=[],labels=c.map(a=>a.label),center=[],span=[];
  valid(new Set(labels).size===c.length);
  c.forEach((a,i)=>{
    valid(typeof a.label==='string'&&a.label.length<=64&&[a.startA,a.endA,a.massU].every(finite)&&a.massU>0);
    center[i]=(a.startA+a.endA)/2;span[i]=(a.endA-a.startA)/2;
    if(a.barrierEV!=null){valid(finite(a.barrierEV)&&a.barrierEV>0&&Math.abs(span[i])>=.0005);transfer.push(i)}
    else{valid(finite(a.forceEVPerA2)&&a.forceEVPerA2>0);modes.push(i)}
  });
  valid(transfer.length&&couplings.length<=transfer.length**2);
  const index=name=>{const i=labels.indexOf(name);valid(transfer.includes(i));return i};
  const pairs=couplings.map(p=>{valid(finite(p.strengthEV)&&p.strengthEV>0);return [index(p.a),index(p.b),p.strengthEV]});
  const shifts=c.map(a=>Object.entries(a.shiftsA||{}).map(([k,v])=>{valid(finite(v));return [index(k),v]}));
  function centers(x,q){
    const mean=transfer.reduce((sum,i)=>sum+x[i],0)/transfer.length;
    for(const j of modes){
      let r=center[j]+span[j]*mean;
      for(const [i,v] of shifts[j])r+=v*(1-x[i]**2);
      q[j]=r;
    }
    return q;
  }
  function seed(offsets,masses,times){
    const duration=times.at(-1);
    const profiles=transfer.map(i=>{
      const w=Math.abs(span[i])*Math.sqrt(masses[i]*103.64269653/(2*c[i].barrierEV));
      const shift=Object.hasOwn(offsets,labels[i])?offsets[labels[i]]:0;
      const f=u=>Math.tanh((u-duration/2-shift)/w);
      const a=f(0),b=f(duration);valid(finite(b-a)&&b>a);
      return u=>2*(f(u)-a)/(b-a)-1;
    });
    return times.map(u=>{
      const q=[],x=[];
      transfer.forEach((i,j)=>{x[i]=profiles[j](u);q[i]=center[i]+span[i]*x[i]});
      return centers(x,q);
    });
  }
  function evaluate(q){
    const x=[],g=new Array(c.length).fill(0);
    let energy=0;
    for(const i of transfer){
      const y=x[i]=(q[i]-center[i])/span[i];
      energy+=c[i].barrierEV*(1-y*y)**2;g[i]=4*c[i].barrierEV*y*(y*y-1);
    }
    for(const [i,j,k] of pairs){
      const d=x[i]-x[j];energy+=.5*k*d*d;g[i]+=k*d;g[j]-=k*d;
    }
    const ref=centers(x,[]);
    let drift=0;
    for(const j of modes){
      const d=q[j]-ref[j];g[j]=c[j].forceEVPerA2*d;energy+=.5*d*g[j];
      drift+=g[j]*span[j]/transfer.length;
      for(const [i,v] of shifts[j])g[i]+=2*x[i]*v*g[j];
    }
    for(const i of transfer)g[i]=(g[i]-drift)/span[i];
    return {energy,g};
  }
  return {labels,transfer,c,seed,evaluate,pairs};
}
const delta=(x,y)=>x.map((v,j)=>v-y[j]);
const interpolate=(a,b,u)=>a.map((v,j)=>v+(b[j]-v)*u);
function arc(path){
  let sum=0;
  return path.map((v,i)=>i?(sum+=Math.hypot(...delta(v,path[i-1]))):0);
}
function resample(path,n){
  const length=arc(path);
  let k=1;
  return Array.from({length:n},(_,i)=>{
    if(i===0||i===n-1)return path[i?path.length-1:0].slice();
    const s=length.at(-1)*i/(n-1);
    while(k<length.length-1&&length[k]<=s)k++;
    return interpolate(path[k-1],path[k],(s-length[k-1])/(length[k]-length[k-1]));
  });
}
// Short, bounded string relaxation in the unweighted Å metric. The residual
// quantifies stationarity on this grid only. Never hide non-convergence.
function relaxString(model,path,{n=49,steps=650,tolerance=.002}={}){
  let images=resample(path,n),residual=Infinity,iterations=0;
  const step=.12/Math.max(1,...model.c.map(a=>a.forceEVPerA2??(32*a.barrierEV/(a.endA-a.startA)**2)));
  for(;iterations<=steps;iterations++){
    residual=0;
    const gradients=images.map((q,i)=>{
      if(!i||i===images.length-1)return;
      const {g}=model.evaluate(q),tangent=delta(images[i+1],images[i-1]);
      const len2=tangent.reduce((s,v)=>s+v*v,0);
      const normal=g.reduce((s,v,j)=>s+v*tangent[j],0)/len2;
      const perp=g.map((v,j)=>v-normal*tangent[j]);
      residual=Math.max(residual,Math.hypot(...perp));
      return perp;
    });
    check(finite(residual),'The MEP iteration is unstable. Import an MEP CSV.','MEPの反復が不安定です。CSVを読み込んでください。');
    if(residual<tolerance||iterations===steps)break;
    const dt=Math.min(step,.012/residual);
    images=resample(images.map((q,i)=>gradients[i]?q.map((v,j)=>v-dt*gradients[i][j]):q),n);
  }
  return {pathA:images,residual,iterations,tolerance,converged:residual<tolerance};
}
function readMEP(text,model){
  const [header,...rows]=csvRows(text);
  check(model.labels.length===header.length&&model.labels.every((s,i)=>s===header[i])&&rows.length>=3&&rows.length<=10000,
    'Check MEP header, label order and image count (3–10,000).','MEPの列名・順序・点数（3〜10,000）を確認してください。');
  const pathA=rows.map(row=>row.map(decimal));
  check(pathA.every(q=>q.every(finite))&&model.c.every((a,i)=>Math.abs(a.startA-pathA[0][i])<1e-4&&Math.abs(a.endA-pathA.at(-1)[i])<1e-4),
    'Expected finite coordinates in Å and matching endpoints.','Å単位の座標と始点・終点の一致を確認してください。');
  return {pathA,imported:true};
}
function extractPaths(result){
  const surface=result.settings?.surface??result.settings;
  const times=result.imaginaryTimeFs;
  check(['transferRoutes','instanton'].includes(result.kind)&&surface&&Array.isArray(times)&&times.length>=2&&times.length<=20000&&
    times.every((x,i)=>finite(x)&&(i?x>times[i-1]:x===0)),
    'Choose an instanton or transferRoutes result.','instanton または transferRoutes の結果を指定してください。');
  const model=surfaceModel(surface),{labels,c}=model;
  const paths=[];
  check(labels.every((v,i)=>v===result.labels?.[i]),'Coordinate order mismatch.','座標の順序が一致しません。');
  for(const iso of ['H','D']){
    const r=result[iso];
    if(!r)continue;
    const routes=r.routes??[r];
    for(const [i,route] of routes.entries()){
      const {pathA,massesU,synchronicity:s}=route;
      check(Array.isArray(pathA)&&pathA.length===times.length&&pathA.every(q=>q.length===labels.length&&q.every(finite))&&
        massesU?.length===labels.length&&massesU.every(x=>finite(x)&&x>0)&&
        c.every((a,j)=>Math.abs(pathA[0][j]-a.startA)<1e-6&&Math.abs(pathA.at(-1)[j]-a.endA)<1e-6),
        'Check path dimensions, masses and endpoints.','経路の次元、質量、始点・終点を確認してください。');
      const groups=route.crossingGroups?.map(g=>g.join('+')).join(' → ');
      paths.push({label:iso+' · '+t('Route','経路')+' '+(i+1)+(groups?' · '+groups:''),pathA,iso,
        action:route.actionOverHbar,spread:s?.spreadFs,converged:route.converged===true,
        ambiguous:!!route.ambiguousTiming||Object.values(s?.recrossings||{}).some(v=>v>0)});
    }
    // Draw the analytical initial guess on the display grid. There may be
    // no synchronous optimized stationary path among the returned solutions.
    const starts=result.starts?.map(x=>x.offsetsFs)??surface.seedOffsetsFs??[];
    if(routes.length&&model.transfer.length>1){
      for(const offsets of starts.slice(0,12)){
        const shift=model.transfer.map(i=>Object.hasOwn(offsets,labels[i])?offsets[labels[i]]:0);
        const order=model.transfer.slice().sort((a,b)=>(offsets[labels[a]]??0)-(offsets[labels[b]]??0)).map(i=>labels[i]);
        const label=new Set(shift).size===1?t('Concerted seed','協奏的な初期仮説'):t('Sequential seed','逐次的な初期仮説')+' · '+order.join(' → ');
        const name=iso+' · '+label;
        if(!paths.some(p=>p.label===name))paths.push({label:name,iso,pathA:model.seed(offsets,routes[0].massesU,times),seed:true});
      }
    }
  }
  check(paths.some(x=>!x.seed),'No optimized path was returned.','最適化した経路がありません。');
  return {model,times,paths};
}
function densityPairs(result){
  const neo=result?.neo,items=neo?.H?.nuclei;
  check(Array.isArray(items)&&items.length>0&&Array.isArray(neo.D?.nuclei)&&items.length===neo.D.nuclei.length,
    'Choose a paired ISOTOPE result with NEO-HF profiles.','NEO-HFの核密度を含む ISOTOPE 計算結果を指定してください。');
  return items.map(H=>{
    const D=neo.D.nuclei.find(x=>x.atom===H.atom);
    check(Number.isInteger(H.atom)&&H.atom>0&&H.isotope==='H'&&D?.isotope==='D'&&[H,D].every(x=>{
      const p=x.profile;return finite(p?.halfWidthA)&&p.halfWidthA>0&&p.densityBohr3?.length===3&&
        p.densityBohr3.every(a=>Array.isArray(a)&&a.length>1&&a.length<=10000&&a.every(finite));
    }),'Check H/D profiles and atom numbers.','核密度の分布とH/Dの原子番号を確認してください。');
    return {atom:H.atom,H,D};
  });
}


// DOM helpers. Editable and imported labels are always rendered as text.
const get=k=>document.getElementById('iso'+k);
const button=(k,text)=>'<button class="btn" type="button" id="iso'+k+'">'+esc(text)+'</button>';
const choice=(k,title,labels)=>select(esc(title),'iso'+k,Object.fromEntries(labels.map((s,i)=>[i,s])));
const fileInput=(k,title,ext='json')=>'<label>'+esc(title)+'<input id="iso'+k+'" type="file" accept=".'+ext+'"></label>';
const csvDownload=(name,rows)=>download(name+'.csv',asCSV(rows),'text/csv;charset=utf-8');
const jsonDownload=(name,data)=>download(name+'.json',JSON.stringify(data,null,2),'application/json');
const svg=(options,id)=>AetherPlot.svg(options).replaceAll('plot-clip','iso-clip-'+id);
const controls=()=>get('LabControls'),pane=()=>get('Result');
const status=s=>{get('Status').textContent=s};
function guard(fn){
  return (...args)=>{try{status('');fn(...args)}catch(error){status(error.message)}};
}
function readFile(id,fn,json=true){
  const input=get(id),output=get('Status');
  input.onchange=async()=>{
    const file=input.files[0];if(!file)return;
    input.value='';
    try{
      check(file.size<=(json?32:1)*1024**2,'File too large. JSON ≤32 MiB, CSV ≤1 MiB.','ファイルの上限はJSON 32 MiB、CSV 1 MiBです。');
      const raw=(await file.text()).replace(/^\ufeff/,'');
      if(!input.isConnected)return;
      output.textContent='';
      const data=json?JSON.parse(raw):raw;fn(json?(data.result??data):data,file.name);
    }catch(e){if(output.isConnected)output.textContent=e.message}
  };
}
function molecularPicker(mol,ids,changed){
  const buttons=[...get('HD').querySelectorAll('[data-iso-h]')];
  const sites=()=>buttons.filter(b=>b.checked).map(b=>+b.dataset.isoH-1);
  const original=state.m;
  let viewer;
  function update(){
    const selected=sites(),marked=new Set(selected);
    get('DCount').textContent='D × '+marked.size;
    if(!viewer)return;
    viewer.state.atomColors=mol.atoms.map((a,i)=>marked.has(i)?'#29a8ba':null);
    viewer.state.atoms.forEach((a,i)=>{
      if(marked.has(i))a.mass=D;
      else if(isD(a))delete a.mass;
    });
    viewer.update();
  }
  function set(pattern,sites){
    const dict=new Map(sites.map((i,j)=>[i,pattern[j]==='D']));
    buttons.forEach(b=>{const i=+b.dataset.isoH-1;if(dict.has(i))b.checked=dict.get(i)});
    update();
  }
  function draw(){
    if(!viewer&&ids.length){
      viewer=Renderer.create(get('Picker'),null,i=>{
        const b=buttons.find(node=>+node.dataset.isoH===i+1);
        if(b&&!get('Controls').disabled)b.click();
      });
      viewer.load(Builder.prepare(mol),false);
      viewer.state.labels=mol.atoms.length<=60;
    }
    update();
  }
  get('AllD').onclick=()=>{if(!get('Controls').disabled){buttons.forEach(b=>b.checked=true);changed()}};
  get('AllH').onclick=()=>{if(!get('Controls').disabled){buttons.forEach(b=>b.checked=false);changed()}};
  get('WriteD').onclick=guard(()=>{
    if(get('Controls').disabled)return;
    check(state.m===original,'Reopen this study after switching molecules.','分子を切り替えた後は画面を開き直してください。');
    const count=editMasses(ids.map(i=>i-1),new Set(sites()));
    if(count){panel.close();notify(t('Changed hydrogen masses','水素の質量を変更しました')+' · '+count)}
    else status(t('Already applied.','すでに反映されています。'));
  });
  return {sites,set,draw,dispose:()=>viewer?.dispose()};
}
function pickerHTML(){
  return '<canvas id="isoPicker" aria-label="'+t('Rotate and click H to toggle D','ドラッグで回転・水素をクリックしてDを切り替え')+'"></canvas>'+
    '<div class="qsBar">'+button('AllD',t('All D','全てD'))+button('AllH',t('Clear D','Dを解除'))+
    '<strong id="isoDCount"></strong>'+button('WriteD',t('Apply masses','分子に反映'))+'</div>'+
    '<p>'+t('Click H in the preview to switch H/D. Drag to rotate. Apply updates the molecule and clears current results. You can undo the edit.',
    'プレビューの水素をクリックしてH/Dを切り替え、ドラッグで回転できます。「分子に反映」で質量を変更し、現在の結果を消去します。編集は元に戻せます。')+'</p>';
}
function thumbnail(mol,ids){
  if(!mol||mol.atoms.length>160)return ()=>''; // use site strips for large molecules
  const m=Renderer.rotate(...(mol.angle||[.28,.34,.1]));
  const points=mol.atoms.map(({x,y,z},i)=>({i,p:[0,3,6].map(k=>m[k]*x+m[k+1]*y+m[k+2]*z)}));
  const ranges=[0,1].map(j=>{const a=points.map(v=>v.p[j]);return [Math.min(...a),Math.max(...a)]});
  const z=Math.min(...ranges.map(([a,b],i)=>(i?49:105)/Math.max(b-a,.6)));
  const coords=points.map(({p})=>ranges.map(([a,b],i)=>((i?34:60)+(i?-z:z)*(p[i]-(a+b)/2)).toFixed(2)));
  const lines=(mol.links||Molecule.bonds(mol.atoms)).map(([a,b])=>'<path d="M'+coords[a]+' L'+coords[b]+'" stroke="#a0adbf" stroke-width="2"/>').join('');
  points.sort((a,b)=>a.p[2]-b.p[2]);
  return pattern=>'<svg viewBox="0 0 120 68" aria-hidden="true">'+lines+points.map(({i})=>{
    const [x,y]=coords[i],id=ids.indexOf(i),a=mol.atoms[i],d=id>=0?pattern[id]==='D':isD(a);
    const color=d?'#087e95':Molecule.color(a.el);
    return '<circle cx="'+x+'" cy="'+y+'" r="'+(a.el==='H'?6:8)+'" stroke="#8a98aa" fill="'+esc(color)+'"/>'+
      (id>=0?'<text x="'+x+'" y="'+(+y+3)+'" text-anchor="middle" font-size="8" fill="'+(d?'white':'#17243e')+'">'+pattern[id]+'</text>':'');
  }).join('')+'</svg>';
}
function atlasPanel(data,session){
  const {mol,hd,picker,update}=session;
  const sources=[mol.name,t('Bundled sweep · model','同梱の全配置モデル')];
  if(data.sweep)sources.push(data.sweep.name);
  controls().innerHTML=choice('AtlasSource',t('Site set','対象'),sources)+fileInput('SweepFile',t('Import isotopeSweep JSON','全配置の結果を読込 · JSON'))+
    '<div id="isoAtlasOptions"></div><p id="isoAtlasInfo"></p><div class="qsBar">'+button('AtlasCSV',t('Export all · CSV','全配置 · CSV'))+'</div>';
  const source=get('AtlasSource');
  source.value=data.sweep?'2':hd.length?'0':'1';
  readFile('SweepFile',(result,name)=>{sweepAtlas(result);data.sweep={result,name};atlasPanel(data,session)});
  function load(){
    const local=source.value==='0';
    pane().innerHTML='';get('AtlasInfo').textContent='';get('AtlasOptions').innerHTML='';get('AtlasCSV').disabled=true;
    const sites=hd.length>16?picker.sites():hd.map(i=>i-1);
    if(local&&(!sites.length||sites.length>16)){
      pane().innerHTML='<p>'+t('Open a molecule with H. For more than 16 sites, select 1–16 sites in H/D substitution first.','水素を含む分子を開いてください。16サイトを超える場合は、H/D置換で先に1〜16サイトを選択してください。')+'</p>';
      return;
    }
    const atlas=local?molecularAtlas(mol.atoms,sites):sweepAtlas(source.value==='1'?materialGallery['isotope-sweep'].result:data.sweep.result);
    const {labels,rows}=atlas;
    if(local){
      atlas.metrics=['ΔZPE / Ha','ΔE NEO-HF / Ha'];
      const context=data.paired;
      for(const r of rows){
        const key=sites.filter((s,j)=>r.pattern[j]==='D').map(i=>i+1).join(',');
        r.metrics=context.get(key)??[];
      }
    }
    const reps=new Map();
    rows.forEach(row=>{row.n=row.pattern.split('D').length-1;if(!reps.has(row.rep))reps.set(row.rep,reps.size+1);row.group=reps.get(row.rep)});
    const drawMolecule=thumbnail(local?mol:null,sites),n=labels.length;
    get('AtlasInfo').textContent=labels.join(' · ')+' / '+rows.length+' → '+reps.size+' '+t('classes','組')+' · '+(local?
      atlas.group+' · '+t('finite geometry, tolerance','有限構造、許容差')+' '+atlas.tolerance+' Å · '+t('largest mismatch','最大ずれ')+' '+fmt(atlas.worst)+' Å. '+
      t('Heat map uses paired calculations from this panel with identical settings. Missing values stay blank.','同じ条件でこの画面から計算した結果を表示します。未計算の配置は空欄です。'):
      t('Supplied permutation classes. Action alone does not determine a rate.','入力された対称操作による等価配置です。作用だけでは速度は決まりません。'));
    get('AtlasOptions').innerHTML=choice('Metric',t('Heat map','ヒートマップ'),atlas.metrics)+
      choice('DFilter',t('Number of D sites','Dの数'),[t('All','すべて'),...Array.from({length:n+1},(_,i)=>i)])+
      '<label><input id="isoUnique" type="checkbox">'+t('Representatives only','代表配置のみ')+'</label>';
    get('AtlasCSV').disabled=false;
    get('AtlasCSV').onclick=()=>csvDownload('isotope-atlas',[['pattern','sites','class','representative',...atlas.metrics],...rows.map(r=>[r.pattern,labels.join('|'),r.group,r.rep,...atlas.metrics.map((_,i)=>r.metrics[i])])]);
    const lookup=new Map(rows.map(r=>[r.pattern,r]));
    const nx=2**Math.ceil(n/2),ny=2**Math.floor(n/2);
    const binary=(i,d)=>d?i.toString(2).padStart(d,'0').replaceAll('0','H').replaceAll('1','D'):'';
    const cell=(x,y)=>lookup.get(binary(y,Math.floor(n/2))+binary(x,Math.ceil(n/2)));
    let page=0,selected=rows[0];
    pane().innerHTML='<div class="isoHeat"><canvas id="isoMap" aria-label="'+t('Computed results by H/D pattern','配置別の計算結果')+'"></canvas><div><p id="isoScale"></p><p id="isoFocus"></p>'+
      (local?button('ChoosePattern',t('Use in H/D study','H/D置換で使う')):'')+'</div></div>'+
      '<div class="qsBar">'+button('PrevPage','‹')+'<span id="isoPage"></span>'+button('NextPage','›')+'</div><div id="isoTiles"></div>';
    const canvas=get('Map'),ctx=canvas.getContext('2d');
    const focus=r=>{
      selected=r;
      get('Focus').textContent=r.pattern+' · #'+r.group+' ('+r.rep+') · '+atlas.metrics[+get('Metric').value]+' = '+fmt(r.metrics[+get('Metric').value],8);
      for(const b of get('Tiles').children)b.setAttribute('aria-pressed',b.dataset.pattern===r.pattern);
    };
    if(local)get('ChoosePattern').onclick=()=>{picker.set(selected.pattern,sites);get('Mode').value='molecule';update()};
    function tiles(){
      const k=+get('DFilter').value,repsOnly=get('Unique').checked;
      const list=rows.filter(r=>(!k||r.n===k-1)&&(!repsOnly||r.pattern===r.rep));
      const size=24;
      page=Math.max(0,Math.min(page,Math.ceil(list.length/size)-1));
      get('PrevPage').disabled=!page;get('NextPage').disabled=(page+1)*size>=list.length;
      get('Page').textContent=(page*size+1)+'–'+Math.min(list.length,(page+1)*size)+' / '+list.length;
      get('Tiles').innerHTML=list.slice(page*size,(page+1)*size).map(r=>{
        const letters=[...r.pattern].map(v=>'<i class="isoLetter'+v+'">'+v+'</i>').join('');
        const value=fmt(r.metrics[+get('Metric').value]);
        return '<button type="button" data-pattern="'+r.pattern+'" title="'+r.pattern+'" style="--group:hsl('+Math.round(r.group*137.508%360)+' 52% 40%)">'+
         drawMolecule(r.pattern)+'<span class="isoStrip">'+letters+'</span><small>#'+r.group+' · '+value+'</small></button>';
      }).join('');
      focus(selected);
    }
    function heat(){
      const metric=+get('Metric').value;
      let lo=Infinity,hi=-Infinity;
      for(const r of rows){const v=r.metrics[metric];if(finite(v)){lo=Math.min(lo,v);hi=Math.max(hi,v)}}
      canvas.hidden=!finite(lo);
      get('Scale').textContent=!finite(lo)?t('No results yet for this quantity.','この量の計算結果はまだありません。'):
        atlas.metrics[metric]+' · '+fmt(lo)+' → '+fmt(hi)+' · '+t('Rows then columns, H = 0, D = 1. Gray = unavailable.','行→列の順でH=0、D=1。灰色は未確定です。');
      if(finite(lo)){
        const size=Math.max(1,Math.floor(256/nx));
        canvas.width=nx*size;canvas.height=ny*size;
        for(let y=0;y<ny;y++)for(let x=0;x<nx;x++){
          const v=cell(x,y).metrics[metric],u=lo===hi?.5:(v-lo)/(hi-lo);
          ctx.fillStyle=finite(v)?'hsl('+(198+38*u)+' 65% '+(91-61*u)+'%)':'#d1d4d9';
          ctx.fillRect(x*size,y*size,size,size);
        }
      }
      tiles();
    }
    canvas.onclick=e=>{
      const r=canvas.getBoundingClientRect();
      const x=Math.floor((e.clientX-r.left)*nx/r.width),y=Math.floor((e.clientY-r.top)*ny/r.height);
      if(x<0||x>=nx||y<0||y>=ny)return;
      selected=cell(x,y);get('DFilter').value='0';get('Unique').checked=false;
      page=Math.floor(rows.indexOf(selected)/24);tiles();
    };
    get('Tiles').onclick=e=>{const b=e.target.closest('[data-pattern]');if(b)focus(lookup.get(b.dataset.pattern))};
    get('PrevPage').onclick=()=>{page--;tiles()};get('NextPage').onclick=()=>{page++;tiles()};
    get('Metric').onchange=heat;
    get('DFilter').onchange=get('Unique').onchange=()=>{page=0;tiles()};
    heat();
  }
  source.onchange=guard(load);guard(load)();
}


function pathsPanel(data,session){
  const names=[t('Transfer routes · example','移動経路の例'),t('Instanton · example','インスタントンの例')];
  if(data.route)names.push(data.route.name);
  controls().innerHTML=choice('PathSource',t('Model','モデル'),names)+fileInput('PathFile',t('Import calculated paths · JSON','計算経路の読込 · JSON'))+'<div id="isoRouteOptions"></div>';
  get('PathSource').value=data.route?'2':'0';
  readFile('PathFile',(result,name)=>{extractPaths(result);data.route={result,name};pathsPanel(data,session)});
  function load(){
    session.stop?.();
    const source=+get('PathSource').value;
    const result=source===2?data.route.result:materialGallery[source?'instanton':'transfer-routes'].result;
    const {model,times,paths}=extractPaths(result);
    const options=paths.map(p=>p.label),solved=paths.filter(p=>!p.seed);
    get('RouteOptions').innerHTML=choice('TraceA','A',options)+choice('TraceB','B',options)+
      choice('PathAxis',t('Displacement against','移動量の横軸'),[t('Imaginary time · fs','虚時間 · fs'),t('Arc length · Å','経路長 · Å')])+
      '<details open><summary>'+t('Minimum energy path','最小エネルギー経路')+'</summary>'+
      choice('Optimized',t('Instanton to overlay','重ねるインスタントン'),solved.map(p=>p.label))+
      '<div class="qsPair">'+choice('PathX','X / Å',model.labels)+choice('PathY','Y / Å',model.labels)+'</div>'+
      '<div class="qsBar">'+button('Relax',t('Estimate MEP','MEPを近似'))+button('MEPCSV','MEP · CSV')+'</div>'+
      fileInput('MEPFile',t('Load MEP coordinates · Å','MEP座標の読込 · Å'),'csv')+
      '<p>'+t('CSV header in model order. Check that both paths describe the same surface.','モデル順のCSV見出しです。両経路が同じ曲面上にあることを確認してください。')+
      '<br><code>'+esc(model.labels.join(','))+'</code></p></details>';
    get('PathX').value=model.transfer[0];get('PathY').value=model.transfer[1]??(model.transfer[0]===0?1:0);
    const seed=paths.findIndex(p=>p.seed);
    get('TraceA').value=seed>=0?seed:0;
    get('TraceB').value=seed>=0&&paths[seed+1]?.seed?seed+1:paths.length>1?1:0;
    pane().innerHTML='<h3>'+t('Proton transfer · Δq / Å','プロトン移動 · Δq / Å')+'</h3>'+
      '<p class="isoNote">'+(source<2?t('Synthetic surface. ','合成曲面の例です。'):'')+
      t('Seeds illustrate hypotheses before optimization. The animation uses imaginary time, not a measured delay.','初期仮説は最適化前の配置です。アニメーションの虚時間は実測の遅延時間とは異なります。')+'</p>'+
      '<div id="isoTraces" class="isoPair isoTraces" dir="ltr"></div><div class="qsBar">'+button('Play',t('Play','再生'))+
      '<input id="isoScrub" type="range" min="0" max="'+(times.length-1)+'" step="1" aria-label="τ / fs"><output id="isoTime"></output></div>'+
      '<div id="isoDisplacement"></div><div class="qsBar">'+button('TraceCSV','Δq · CSV')+button('TraceSVG','Δq · SVG')+'</div>'+
      '<h3>'+t('Minimum energy path and instanton','最小エネルギー経路とインスタントン')+'</h3><p id="isoResidual"></p>'+
      '<div id="isoOverlay"></div><div class="qsBar">'+button('OverlaySVG',t('Overlay · SVG','重ね合わせ · SVG'))+'</div>'+
      '<p class="isoNote">'+t('Midpoint crossing order is evidence for this model only. Resolution, other seeds and the surface remain uncertainties. Action alone gives no rate.',
       '中点の通過順はこのモデル内の根拠です。離散化、初期経路、曲面の妥当性には不確かさが残ります。作用だけでは速度を求められません。')+'</p>';
    const play=get('Play'),range=get('Scrub'),time=get('Time');
    let frame,playing=false,series=[],markers=[],mep=null;
    function stop(){
      cancelAnimationFrame(frame);playing=false;play.textContent=t('Play','再生');
    }
    session.stop=stop;
    function seek(){
      const index=+range.value;
      time.textContent='τ '+fmt(times[index])+' fs';
      for(const {path,start,end,dot,output,j} of markers){
        const value=path[index][j]-start;
        dot.style.left=Math.max(0,Math.min(100,10+80*value/(end-start)))+'%';
        output.textContent=value.toFixed(3);
      }
      for(const p of series){
        const {X,Y}=p.viewport;
        p.dot.setAttribute('cx',X(p.x[index]));p.dot.setAttribute('cy',Y(p.y[index]));
      }
    }
    function renderTraces(){
      stop();markers=[];series=[];
      const chosen=[paths[+get('TraceA').value],paths[+get('TraceB').value]],byArc=+get('PathAxis').value;
      const labels=model.transfer.map(j=>model.labels[j]);
      const rows=[['series','path','tau_fs','arc_length_A',...labels.map(x=>'delta_'+x+'_A')]];
      const curves=[];
      get('Traces').innerHTML=chosen.map((route,i)=>{
        const path=route.pathA,s=arc(path),key='AB'[i];
        for(const j of model.transfer){
          const color=['#1c4e92','#ad3542','#037565','#7c50a3','#a5590e','#3e5f70'][j%6];
          const y=path.map(q=>q[j]-path[0][j]);
          curves.push({x:byArc?s:times,y,color,label:key+' · '+model.labels[j],dash:!!i});
        }
        path.forEach((q,z)=>rows.push([key,route.label,times[z],s[z],...model.transfer.map(j=>q[j]-path[0][j])]));
        const info=route.seed?t('Initial guess','最適化前'):
          'S/ħ '+fmt(route.action)+' · Δτ½ '+fmt(route.spread)+' fs · '+
          (!route.converged||route.ambiguous?t('Unresolved','未確定'):t('Numerical convergence','数値収束'));
        return '<figure class="isoTrace"><figcaption>'+key+' · '+esc(route.label)+'</figcaption><p class="isoNote">'+esc(info)+'</p>'+
         labels.map(s=>'<div><strong title="'+esc(s)+'">'+esc(s)+'</strong><span><i></i></span><output></output></div>').join('')+'</figure>';
      }).join('');
      get('Traces').querySelectorAll('figure').forEach((el,i)=>{
        el.querySelectorAll('div').forEach((line,k)=>{
          const j=model.transfer[k];
          markers.push({path:chosen[i].pathA,j,start:model.c[j].startA,end:model.c[j].endA,dot:line.querySelector('i'),output:line.querySelector('output')});
        });
      });
      const xLabel=byArc?'s / Å':'τ / fs',viewport={};
      const plot=svg({xLabel,yLabel:'Δq / Å',width:1020,height:580+Math.min(curves.length,18)*15,
        series:curves,legend:curves.length<=20,viewport},'trace');
      const chart=get('Displacement');
      chart.innerHTML=plot;
      const root=chart.querySelector('svg');
      for(const curve of curves){
        const dot=document.createElementNS('http://www.w3.org/2000/svg','circle');
        dot.setAttribute('r',7);dot.setAttribute('fill',curve.color);dot.setAttribute('stroke','white');root.append(dot);
        series.push({...curve,dot,viewport});
      }
      get('TraceCSV').onclick=()=>csvDownload('proton-motion',rows);
      get('TraceSVG').onclick=()=>download('proton-motion.svg',plot,'image/svg+xml');
      seek();
    }
    range.value=Math.floor(times.length/2);range.oninput=()=>{stop();seek()};
    play.onclick=()=>{
      if(playing){stop();return}
      playing=true;play.textContent=t('Pause','停止');
      const begin=performance.now()-times[+range.value]*7000/times.at(-1);
      function animate(now){
        if(!playing||!range.isConnected||!panel.open){stop();return}
        const u=((now-begin)%7000)/7000*times.at(-1);
        let lo=0,hi=times.length-1;
        while(lo<hi){const mid=(lo+hi)>>1;if(times[mid]<u)lo=mid+1;else hi=mid}
        range.value=lo;seek();frame=requestAnimationFrame(animate);
      }
      frame=requestAnimationFrame(animate);
    };
    for(const k of ['TraceA','TraceB','PathAxis'])get(k).onchange=guard(renderTraces);
    function overlay(){
      const route=solved[+get('Optimized').value],x=+get('PathX').value,y=+get('PathY').value;
      get('Overlay').innerHTML='';get('OverlaySVG').disabled=true;
      check(x!==y,'Choose different axes.','異なる軸を選んでください。');
      const xy=(path,label,dash)=>({label,dash,x:path.map(q=>q[x]),y:path.map(q=>q[y])});
      const traces=[xy(route.pathA,route.label,false)];
      if(mep)traces.push(xy(mep.pathA,mep.imported?'MEP · CSV':mep.converged?'MEP ≈':t('String · unresolved','未収束の経路'),true));
      const plot=svg({series:traces,xLabel:model.labels[x]+' / Å',yLabel:model.labels[y]+' / Å'},'overlay');
      get('Overlay').innerHTML=plot;get('OverlaySVG').disabled=false;
      get('OverlaySVG').onclick=()=>download('path-overlay.svg',plot,'image/svg+xml');
      get('MEPCSV').disabled=!mep;
      get('MEPCSV').onclick=()=>csvDownload('mep',[model.labels,...mep.pathA]);
      get('Residual').textContent=(route.converged?'':t('Instanton not converged. ','インスタントン未収束。'))+
        (!mep?t('Estimate a local MEP or import CSV.','MEPを近似するか、CSVを読み込んでください。'):
        mep.imported?t('Imported MEP, stationarity not verified.','読込経路の停留条件は未検証です。')+' '+mep.name:
        (mep.converged?t('Local MEP estimate','局所MEPの近似'):t('Unresolved string','経路未収束'))+' · '+mep.pathA.length+' '+t('images','点')+
        ' · max |∇⊥V| = '+fmt(mep.residual)+' eV/Å · '+t('threshold','閾値')+' '+mep.tolerance);
    }
    function estimate(){
      mep=null;
      if(model.c.length<=16)mep=relaxString(model,solved[+get('Optimized').value].pathA);
      overlay();
    }
    get('PathX').onchange=get('PathY').onchange=guard(overlay);
    get('Optimized').onchange=guard(()=>mep?.imported?overlay():estimate());
    get('Relax').onclick=guard(estimate);
    if(model.c.length>16)get('Relax').disabled=true;
    readFile('MEPFile',(text,name)=>{mep={...readMEP(text,model),name};overlay()},false);
    renderTraces();guard(estimate)();
  }
  get('PathSource').onchange=guard(load);guard(load)();
}


function densityView(target,result){
  const pairs=densityPairs(result);
  target.innerHTML='<h3>'+t('Nuclear density','核密度')+' · NEO-HF</h3><div class="qsBar">'+
    choice('DensitySite',t('Site','原子番号'),pairs.map(p=>'#'+p.atom))+
    choice('DensityAxis',t('Axis','軸'),['X','Y','Z'])+'</div><div class="isoPair" id="isoProfiles" dir="ltr"></div>'+
    '<p class="isoNote">'+t('Cuts through each nuclear centroid. Both panels share the same scale.','各核の重心を通る断面を共通の縮尺で表示します。')+'</p>'+
    '<div class="qsBar">'+button('DensityCSV','ρ · CSV')+button('DensityH','H · SVG')+button('DensityD','D · SVG')+'</div>';
  function draw(){
    const p=pairs[+get('DensitySite').value],axis=+get('DensityAxis').value;
    const hi=Math.max(...p.H.profile.densityBohr3[axis],...p.D.profile.densityBohr3[axis]);
    const width=Math.max(p.H.profile.halfWidthA,p.D.profile.halfWidthA);
    const rows=[['atom','isotope','axis','offset_A','density_bohr-3']];
    get('Profiles').innerHTML=['H','D'].map(iso=>{
      const a=p[iso],h=a.profile.halfWidthA,y=a.profile.densityBohr3[axis],x=y.map((_,i)=>-h+2*h*i/(y.length-1));
      x.forEach((s,i)=>rows.push([p.atom,iso,'XYZ'[axis],s,y[i]]));
      const plot=svg({xLabel:'Δ'+'xyz'[axis]+' / Å',yLabel:'ρ / a₀⁻³',title:iso+p.atom,legend:false,
        xRange:[-width,width],yRange:[0,hi*1.05||1],series:[{x,y}]},'profile'+iso);
      get('Density'+iso).onclick=()=>download('density-'+iso+p.atom+'.svg',plot,'image/svg+xml');
      return '<figure>'+plot+'<figcaption>'+iso+p.atom+' · RMS '+fmt(a.rmsA,4)+' Å · ∫ρ '+fmt(a.normalization)+'</figcaption></figure>';
    }).join('');
    get('DensityCSV').onclick=()=>csvDownload('nuclear-profiles',rows);
  }
  get('DensitySite').onchange=get('DensityAxis').onchange=guard(draw);draw();
}
function densityPanel(data,session){
  controls().innerHTML=fileInput('DensityFile',t('Paired ISOTOPE results · JSON','H/Dの計算結果 · JSON'))+
    '<p id="isoDensityOrigin"></p>'+button('GoNEO',t('Set up H/D and NEO-HF','H/D・NEO-HF計算を設定'));
  get('GoNEO').onclick=()=>{get('NEO').checked=true;get('Mode').value='molecule';session.update()};
  function display(result,name){
    densityPairs(result);
    data.density={result,name};
    get('DensityOrigin').textContent=name+' · '+(result.basis||'NEO-HF');
    densityView(pane(),result);
  }
  readFile('DensityFile',display);
  if(data.density)display(data.density.result,data.density.name);
  else pane().textContent=t('Run a paired H/D calculation with NEO-HF selected or open a saved ISOTOPE result.','NEO-HFを有効にしてH/D置換を計算するか、保存したISOTOPE結果を読み込んでください。');
}
const table=(headers,rows,wrap=false)=>'<div class="qsScroll"><table><thead><tr>'+headers.map(x=>'<th>'+esc(x)+'</th>').join('')+
  '</tr></thead><tbody>'+rows.map(row=>'<tr>'+row.map((x,i)=>'<td'+(wrap&&i===row.length-1?' class="isoIssues"':'')+'>'+esc(x)+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';
function ratesPanel(data,session){
  controls().innerHTML=fileInput('RatesFile',t('Measured rates · CSV','実測速度 · CSV'),'csv')+
    '<label>'+t('Paste or edit CSV','CSVの貼り付け・編集')+'<textarea id="isoRatesText" translate="no" spellcheck="false" dir="ltr"></textarea></label>'+
    '<p class="isoNote">'+t('Required first three columns. Use K and s⁻¹. Give each repeat a condition. Add theory, a hypothesis name, uncertainty and notes as available.',
    '最初の3列が必須です。単位は K と s⁻¹ です。反復測定は condition で区別できます。理論値・仮説名・不確かさ・メモは任意です。')+'</p>'+
    '<label><input type="checkbox" id="isoRatePCET">'+t('Include current PCET model for H or D','現在のPCETモデルを追加（H、D）')+'</label>'+
    field(t('Tolerance factor without σ','σ未入力時の許容倍率'),'isoFactor',data.factor,'number','min="1.000001" step="any"')+
    '<div class="qsBar">'+button('CompareRates',t('Compare','比較'))+button('Template',t('CSV header','CSVひな形'))+'</div>';
  const box=get('RatesText'),use=get('RatePCET'),factor=get('Factor');
  box.value=data.text;use.checked=data.pcet;
  function reset(){
    pane().textContent=t('Import measured rate constants and model predictions. The CSV stays on this device. No rates are inferred from the instanton action.',
      '実測速度とモデル予測を読み込みます。CSVはこの端末内で処理します。インスタントン作用から速度を推定することはありません。');
    data.text=box.value;data.pcet=use.checked;data.factor=factor.value;
  }
  function compare(){
    reset();
    const rows=parseRates(box.value),settings={pcet:use.checked?session.parameters():null,factor:factor.valueAsNumber};
    const {reports,total}=compareRates(rows,settings),name=t('Hypothesis','仮説');
    const columns=[name,t('Within tolerance','範囲内'),t('Predicted','予測あり'),'RMSE log₁₀',t('Open issues','未解決点')];
    const hints=r=>{
      const a=[];
      if(r.missing)a.push(t('Missing','予測なし')+' '+r.missing);
      if(r.matched>r.within)a.push(t('Outside','範囲外')+' '+(r.matched-r.within));
      if(r.uncertain)a.push(t('Without σ','σなし')+' '+r.uncertain);
      const notes=[...new Set(r.details.map(p=>p.note).filter(Boolean))];
      if(notes.length)a.push(notes.slice(0,3).join(' · ')+(notes.length>3?' …':''));
      return a.join(' / ')||'—';
    };
    pane().innerHTML='<h3>Bell–Limbach · '+t('Experiment and theory','実験と理論')+'</h3><p>'+total+' '+t('measurements','測定点')+' · '+
      t('Within ±σ, or within a factor of ','±σ 内、σなしは許容倍率 ')+settings.factor+t('. RMSE uses available predictions only. Check coverage before comparing.',' 以内。RMSEの対象は予測がある点だけです。比較時に対象範囲を確認してください。')+'</p>'+
      (reports.length?table(columns,reports.map(r=>[r.model,r.within+'/'+total,r.matched+'/'+total,fmt(r.rmse),hints(r)]),true)+
        choice('Hypothesis',name,reports.map(r=>r.model)):
        '<p>'+t('Enter k_theory_s-1 or enable PCET to compare predictions.','k_theory_s-1 を追加するか、PCETを有効にしてください。')+'</p>')+
      (settings.pcet?'<details><summary>'+t('PCET inputs · illustrative until calibrated','PCET入力 · 未検証なら例示値')+'</summary><p>'+
        esc(Object.entries(settings.pcet).filter(([k])=>k!=='temperature').map(([k,v])=>k+' = '+v).join(' · '))+'</p></details>':'')+
      '<div id="isoRatePlot"></div><div id="isoRateRows"></div><div class="qsBar">'+button('RateCSV','CSV')+button('RateJSON','JSON')+button('RateSVG','SVG')+'</div>'+
      '<p class="isoNote">'+t('Agreement is descriptive. These data alone cannot establish a mechanism.','一致度は記述的な指標です。これだけで反応機構は特定できません。')+'</p>';
    function draw(){
      const r=reports[+get('Hypothesis')?.value],points=r?.details??rows;
      const groups=new Map();
      for(const p of points){
        const k=JSON.stringify([p.condition,p.isotope]);
        if(!groups.has(k))groups.set(k,[]);
        groups.get(k).push(p);
      }
      const curves=[];
      for(const list of groups.values()){
        const label=list[0].isotope+' '+list[0].condition;
        list.sort((a,b)=>b.T-a.T);
        const color=['#1f5398','#b63443','#00796a','#7650a1','#b06409','#406275'][curves.length/2%6];
        for(const key of ['k','theory']){
          const values=list.map(p=>p[key]?Math.log10(p[key]):null);
          curves.push({x:list.map(p=>1000/p.T),y:values,label:label+(key==='k'?t(' observed',' 実測'):t(' theory',' 理論')),
            type:key==='k'?'points':'line',color,dash:key==='theory'});
        }
      }
      const tooMany=groups.size>6;
      let plot='';
      if(!tooMany)plot=svg({series:curves.filter(a=>a.y.some(finite)),xLabel:'1000 K / T',yLabel:'log₁₀ (k / s⁻¹)',height:860,markers:true},'rates');
      get('RatePlot').innerHTML=tooMany?'<p>'+t('Limit to six isotope/condition series for a readable graph. All rows are in the table.','グラフは同位体・条件の組み合わせ6種類まで表示できます。表には全件を収録しています。')+'</p>':plot;
      get('RateSVG').hidden=!plot;get('RateSVG').onclick=()=>download('isotope-rates.svg',plot,'image/svg+xml');
      const names=['T / K','H/D',t('Condition','条件'),t('Observed / s⁻¹','実測 / s⁻¹'),'σ / s⁻¹',t('Theory / s⁻¹','理論 / s⁻¹'),'log₁₀(kₜₕ/kₑₓₚ)',t('Notes','メモ')];
      get('RateRows').innerHTML=table(names,points.map(p=>[p.T,p.isotope,p.condition,fmt(p.k),fmt(p.sigma),fmt(p.theory),fmt(p.logRatio),
        (p.theory!=null?(p.ok?'✓ ':'△ '):'— ')+p.note]),true);
    }
    if(get('Hypothesis'))get('Hypothesis').onchange=guard(draw);
    get('RateJSON').onclick=()=>jsonDownload('isotope-rates',{format:'aether.isotope-comparison.v1',csv:box.value,settings,reports});
    get('RateCSV').onclick=()=>csvDownload('isotope-rates',[[...rateColumns,'log10_theory_over_exp','within_tolerance'],
      ...(reports.length?reports:[{model:'',details:rows}]).flatMap(r=>r.details.map(p=>[p.T,p.isotope,p.k,p.sigma,r.model,p.theory,p.condition,p.note,p.logRatio,p.theory?p.ok:'']))]);
    draw();
  }
  get('Template').onclick=()=>csvDownload('isotope-rates-template',[rateColumns]);
  get('CompareRates').onclick=guard(compare);
  box.oninput=use.onchange=factor.oninput=reset;
  readFile('RatesFile',text=>{box.value=text;compare()},false);
  if(box.value&&box.value!==rateColumns.join(',')+'\n')guard(compare)();else reset();
}
const labModes={atlas:atlasPanel,paths:pathsPanel,density:densityPanel,experiments:ratesPanel};
function create({mol,hd,update,parameters,origin}){
  const data={paired:new Map(),text:rateColumns.join(',')+'\n',factor:2,pcet:false};
  if(origin?.result?.kind==='isotopeSweep')data.sweep=origin;
  else if(origin?.result)data.route=origin;
  const picker=molecularPicker(mol,hd,update);
  const session={mol,hd,update,parameters,picker};
  const section=get('Result');
  const observer=new MutationObserver(()=>{if(!section.isConnected)dispose()});
  const dispose=()=>{
    observer.disconnect();session.stop?.();picker.dispose();panel.removeEventListener('close',dispose);
  };
  observer.observe(panel,{childList:true});panel.addEventListener('close',dispose);
  function showLab(mode){
    session.stop?.();session.stop=null;
    controls().innerHTML='';
    const active=Object.hasOwn(labModes,mode);
    controls().hidden=!active;
    if(active)guard(()=>labModes[mode](data,session))();
    if(mode==='molecule'||mode==='neoScan')picker.draw();
    return active;
  }
  function remember(job,result){
    const settings=JSON.stringify({...job,sites:null});
    if(settings!==data.settings){data.paired.clear();data.settings=settings}
    data.paired.set(job.sites.join(','),[result.harmonic.deltaZpeHa,result.neo?.deltaEnergyHa]);
    if(result.neo){
      data.density={result,name:job.name};
      const box=document.createElement('section');pane().append(box);densityView(box,result);
    }
  }
  return {showLab,remember};
}
function addResultButton(container,result,name){
  const mode=({isotopeSweep:'atlas',instanton:'paths',transferRoutes:'paths'})[result.kind];
  if(!mode)return;
  const b=document.createElement('button');
  b.className='btn';b.type='button';
  b.textContent=mode==='atlas'?t('H/D heat map','H/D ヒートマップ'):t('Compare paths · MEP','経路比較 · MEP');
  b.onclick=()=>actions.isotopeStudy({mode,result,name});
  container.querySelector('.qsBar')?.append(b);
}
globalThis.AetherIsotopeLab=Object.freeze({isD,deuterateSelected,molecularAtlas,sweepAtlas,parseRates,compareRates,
  surfaceModel,extractPaths,relaxString,readMEP,densityPairs,create,pickerHTML,addResultButton});
})();

