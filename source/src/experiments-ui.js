// Experiments and structures remain local to this tab. Only explicit Desktop jobs call the private worker.
;(()=>{
'use strict';
const E=Experiments,t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
let library={obs:[],models:[],references:[],prefs:{}},importFiles;
const checks=(v,msg)=>{if(!v)throw Error(msg)};
const short=(v,p=3)=>Number.isFinite(v)?v.toFixed(p):'—';
const numeric=(label,id,value='',extra='')=>field(label,'xp'+id,value,'number','step="any" '+extra);
const dropdown=(label,id,items)=>select(label,'xp'+id,items);
const button=(id,text,main=false)=>'<button id="xp'+id+'" class="btn '+(main?'primary':'')+'">'+text+'</button>';
const two=(a,b)=>'<div class="xpDuo">'+a+b+'</div>';
const get=id=>$('#xp'+id),val=id=>get(id).value;
const kinds={auto:t('Detect type','自動検出'),NMR:'NMR · ppm',IR:'FT-IR · cm⁻¹',MS:'MS · m/z',FID:'FID · s, I, Q',IFG:'Interferogram · cm',
  '1H':'¹H NMR · ppm','13C':'¹³C NMR · ppm',RAMAN:'Raman · cm⁻¹',UVVIS:'UV-Vis · nm',FL:'Fluorescence · nm',XRD:'XRD · ° 2θ',
  COSY:'COSY',HSQC:'HSQC',HMBC:'HMBC',NOESY:'NOESY',XPS:'XPS · eV',XAS:'XAS · eV',EXAFS:'EXAFS · k, χ'};
const xyz=m=>({name:m.name||'Candidate',charge:m.charge||0,multiplicity:m.multiplicity||1,
  atoms:m.atoms.map(({el,x,y,z,mass})=>({el,x,y,z,...(mass?{mass}:{})})),...(m.links?{links:m.links}:{})});
function screen(_event,saved){
  const data=saved?structuredClone(saved):library;
  const {obs,models,references,prefs}=data;
  let active=data.active||0,chosen=data.chosen||null,point=null;
  const desktop=globalThis.ExperimentalTheory?.ready?.();
  const measured=t('Measured','実測'),predicted=t('Prediction','予測');
  const details='<details id="xpSettings"><summary>'+t('Raw input & processing','生データ・信号処理')+'</summary><div class="xpBox">'+
    two(numeric('MHz','MHz'),numeric(t('Carrier · ppm','中心 · ppm'),'Carrier'))+
    two(numeric('LB · Hz','LB',0),numeric('Phase · °','Phase',0))+
    two(dropdown('FID','Complex',{abs:'Magnitude',real:'Phased real'}),dropdown(t('Rotation','回転方向'),'Reverse',{pos:'+ Hz',neg:'− Hz'}))+
    two(dropdown(t('Baseline','ベースライン'),'Baseline',{none:'None',line:'Endpoint line'}),numeric('mzML scan','Scan',1))+
    two(numeric(t('Peak cutoff · %','検出下限 · %'),'Threshold',3),numeric('EXAFS · kⁿ','Power',2))+
    '<p>'+t('Set before import. FID uses seconds, I, Q. Interferogram uses OPD in cm, sample and optional background. For Bruker select fid + acqus, 1r + procs or 2rr + procs + proc2s together. Choose 2D type before import.','読み込み前に設定します。FID は秒・I・Q、干渉波形は光路差 cm・試料・任意の背景です。Bruker は fid と acqus、1r と procs、または 2rr と procs と proc2s をまとめて選択します。2D は種類も選択します。')+'</p></div></details>';
  const setup='<div class="xpBox">'+two(dropdown(t('Signal','種類'),'Kind',kinds),dropdown(t('Input','入力形式'),'Type',{auto:t('Automatic','自動'),curve:'Profile',sticks:'Peak list',percent:'IR · %T'}))+
    '<button class="xpDrop" id="xpDrop"><b>'+t('Drop spectra or browse','スペクトルをドロップ・選択')+'</b><small>CSV · JCAMP-DX · mzML · MGF · MSP<br>Bruker · FID · theory JSON · XYZ</small></button>'+
    '<input type="file" id="xpFile" multiple hidden>'+details+
    '<details><summary>'+t('Paste values or add reference','数値の貼り付け・比較データ')+'</summary><div class="xpBox">'+
    '<textarea id="xpValues" rows="4" style="min-height:72px;height:96px" placeholder="ppm, intensity&#10;F2 ppm, F1 ppm, intensity"></textarea>'+
    two(button('Paste',measured),button('Ref',t('Reference','参照')))+button('RefFile',t('Load reference trace','参照スペクトルを開く'))+
    '<input type="file" multiple id="xpRefs" hidden></div></details></div>';
  const structures='<div class="xpBox"><h3>'+t('Structure candidates','構造候補')+'</h3>'+
    '<div id="xpMass">'+dropdown(t('Precursor ion','前駆イオン'),'Ion',{H:'[M + H]⁺',minusH:'[M − H]⁻',Na:'[M + Na]⁺',M:'M⁺•'})+
    two(numeric('m/z','Precursor'),numeric('± ppm','Tolerance',5))+dropdown(t('Elements','元素'),'Elements',{main:'CHNO',s:'CHNOS',x:'CHNOS + Cl, Br'})+
    button('Find',t('Find formulas','組成候補を検索'))+'<div class="xpList" id="xpFormulas"></div></div>'+
    field(t('Formula or SMILES','分子式・SMILES'),'xpFormula','','text','placeholder="C2H6O"')+
    two(button('Build',t('Generate','候補生成'),true),button('Current',t('Current model','現在の構造')))+
    '<p>'+t('Generated isomers are starting geometries. Review charge, spin and connectivity.','構造候補は初期配置です。電荷・スピン・結合を確認してください。')+'</p>'+
    '<div class="xpList" id="xpCandidates"></div>'+
    two(button('Open',t('Open model','構造を開く')),button('Remove',t('Remove','候補を削除')))+'</div>';
  const settings='<div class="xpBox"><h3>'+t('Electronic structure','電子状態')+'</h3>'+
    dropdown(t('Calculation','計算'),'Engine',{web:'Web · RHF/STO-3G',...(desktop?{desktop:'Desktop · PySCF'}:{})})+
    '<div id="xpDesktop" hidden>'+two(dropdown('Method','Method',{rhf:'RHF',pbe0:'PBE0',b3lyp:'B3LYP'}),dropdown('Basis','Basis',
      Object.fromEntries(['sto-3g','3-21g','6-31g','6-31g*','6-31g**','def2-svp','cc-pvdz','def2-tzvp'].map(v=>[v,v]))))+'</div>'+
    dropdown(t('Property','物性'),'Property',{IR:t('Optimize + IR','構造最適化 + IR'),SP:t('Single point','一点エネルギー'),NMR:'NMR · GIAO'})+
    two(button('One',t('Selected','選択した候補')),button('All',t('All models','全候補'),true))+button('Stop',t('Stop after job','停止'))+
    '<p>'+t('Web IR uses finite differences for up to 12 atoms. NMR requires Desktop or imported shielding data.','Web の IR は12原子までの数値微分です。NMR には Desktop または遮蔽定数の読み込みが必要です。')+'</p></div>';
  const fit='<details id="xpFit"><summary>'+t('Reference, uncertainty & scaling','基準・不確かさ・補正')+'</summary><div class="xpBox">'+
    two(numeric('IR σ · cm⁻¹','IR',20),numeric('IR ×','Scale',1))+
    two(numeric('¹H σ · ppm','H',.2),numeric('¹³C σ · ppm','C',2))+
    two(numeric('¹H σref · ppm','RefH'),numeric('¹³C σref · ppm','RefC'))+
    two(dropdown('NMR','Nucleus',{H:'¹H',C:'¹³C'}),numeric('Merge · ppm','Merge',.01))+
    (desktop?button('TMS',t('Calculate TMS reference','TMS 基準を計算')):'')+
    two(numeric('MS σ · ppm','MS',5),numeric('X-ray σ','Other',.5))+
    numeric('NOESY · Å','Radius',5)+
    '<p>'+t('Set the combined experimental and model σ in axis units (MS in ppm). Values are editable assumptions. NMR needs a reference calculated at the same level.','実験と理論の合成標準偏差を設定します。MS の単位は ppm です。初期値は仮定です。NMR の基準は同じ計算条件で決めてください。')+'</p></div></details>';
  const fusion='<section class="xpBox xpFusion"><div class="xpLegend"><h3>'+t('Combined evidence','全測定の総合評価')+'</h3><span id="xpChannels"></span></div>'+
    '<p>'+t('Compare the same sample across measurements. Attach a peak list to a candidate when a calculation is unavailable.','同一試料の測定を組み合わせます。予測できない測定には候補ごとの参照ピークを登録できます。')+'</p>'+
    '<div class="xpInline">'+button('Screen',t('Predict & compare','予測して総合比較'),true)+button('Joint',t('Compare all','全測定を比較'))+button('SaveJoint',t('Export evidence','総合結果を保存'))+'</div>'+
    '<details><summary>'+t('Screening options','スクリーニング条件')+'</summary>'+
      '<p>'+t('Predict & compare uses up to eight candidates or the formula field. New structures undergo a six-point RHF torsion screen if eligible, then selected measurements guide IR and CIS calculations. The lowest sampled conformer is a starting guess. Choose Desktop for RHF NMR and relaxed TDA emission. Raman and XRD need supplied predictions.','「予測して総合比較」は最大8候補または分子式欄を使用します。新規構造は回転可能な場合に RHF で6点を探索し、最低エネルギーの試行構造から測定に応じて IR・CIS を計算します。RHF NMR と TDA 緩和発光には Desktop を選びます。Raman・XRD は参照が必要です。')+'</p>'+
      two(numeric(t('Scan weight','測定の重み'),'Weight',1),numeric(t('Scan offset','測定の軸補正'),'Shift',0))+
      '<p>'+t('Weight and offset apply to the active scan. Set weight to zero to exclude it. Other settings are shared by channel. Only compare XRD at the same wavelength.','重みと補正は選択中の測定に適用し、重み0で除外します。他の設定は測定種ごとに共通です。XRD は同じ波長で比較してください。')+'</p>'+
      two(numeric('Raman σ · cm⁻¹','RAMAN',15),numeric('UV-Vis σ · nm','UVVIS',10))+
      two(numeric('Fluorescence σ · nm','FL',15),numeric('XRD σ · ° 2θ','XRD',.2))+
      '<p>'+t('Select a reference and choose its matching candidate. The reference takes priority over predictions for that channel.','参照を選択し、対応する構造候補に登録します。その測定種は計算値より登録した参照を優先します。')+'</p>'+
      '<div class="xpInline"><select id="xpAttachTo" aria-label="Candidate for reference"></select>'+button('Attach',t('Attach reference','参照を登録'))+button('Detach',t('Clear reference','登録を解除'))+'</div></details>'+
    '<div id="xpJointResult" hidden><p role="status" id="xpJointState"></p><div id="xpJointRows" class="xpList"></div><p id="xpJointDetail"></p>'+
      '<div id="xpJointConflicts" class="xpList"></div><p id="xpNextTest"></p>'+
      '<p>'+t('Only scans with predictions for every candidate count. Replicates share a channel. The range varies σ by ±25%. Scores are not probabilities. Check missing evidence, model quality and alternative assignments.','全候補に予測がある測定のみを集計し、同じ測定種の反復は平均します。幅は σ を ±25% 変えた感度であり、確率ではありません。未評価の測定・モデルの妥当性・帰属の別解も確認してください。')+'</p></div></section>';
  const main='<div class="xpMain">'+fusion+'<div class="xpBox"><div class="xpLegend"><div class="xpInline"><b class="xpTag">'+measured+'</b><b class="xpTag">'+predicted+'</b></div>'+
    button('Export',t('Export analysis','解析を書き出す'))+'</div><div class="xpInline"><select style="flex:1" id="xpObserved" aria-label="Experimental signal"></select>'+button('Discard',t('Remove scan','測定を削除'))+'</div>'+
    '<div class="xpInline" id="xpFigure"><select id="xpLayers" aria-label="Figure traces"><option value="signal">'+t('Spectrum only','スペクトルのみ')+'</option><option value="both">'+t('With reference','参照との比較')+'</option></select>'+button('SVG','SVG')+button('PNG','PNG')+'</div>'+
    '<canvas id="xpPlot" aria-label="Spectrum overlay"></canvas><div class="xpLegend"><p id="xpCaption"></p>'+button('ClearZoom',t('Reset range','範囲を戻す'))+'</div>'+
    '<div id="xpScore" class="xpMetric"></div>'+fit+'<p id="xpStatus" role="status"></p></div>'+
    '<div class="xpLower"><div class="xpBox"><h3>'+t('Peak assignment','ピーク帰属')+'</h3><canvas id="xpMol" aria-label="Linked atoms or vibration"></canvas><div id="xpAssignment" class="xpMetric"></div>'+
    button('Animate',t('Play / pause mode','振動を再生・停止'))+'</div>'+
    '<div class="xpBox"><h3>'+t('Peak list & residuals','ピークと残差')+'</h3><div id="xpHits" class="xpList"></div>'+
    '<p id="xpCaution"></p>'+button('Mix',t('Fit reference mixture','参照混合比を推定'))+'<p id="xpMixture"></p></div></div>'+
    '<details class="xpHelp"><summary>'+t('How to interpret these results','結果の読み方')+'</summary><p>'+
    t('The position score matches peaks once within 3σ. Its range varies σ by ±25%, not a probability. Multiple alternatives within 2σ indicate ambiguity. Two-dimensional matches use F2=H, F1=C for HSQC/HMBC and H/H for COSY/NOESY. Mass groups constrain composition but cannot distinguish isomers. Reference mixtures use normalized traces and do not give concentrations.',
      '位置スコアは3σ以内のピークを1対1で比較し、σを±25%変化させた幅を示します。確率ではありません。2σ内に別候補があれば曖昧です。2D は HSQC/HMBC が F2＝H・F1＝C、COSY/NOESY が H/H です。質量だけで異性体を区別できません。混合比は規格化信号の寄与で、濃度ではありません。')+'</p></details></div>';
  show(t('Experimental spectra','実験スペクトル'),'', '<div class="xp"><div class="xpSide">'+setup+structures+settings+'</div>'+main+'</div>',true);
  const root=$('.xp'),observe=()=>obs[active];
  let chart,ref,analysis,peaks=[],animation=0,worker=null,stopFn=null,stopping=false,running=false,range=null;
  const report=(message,error=false)=>{if(root.isConnected){get('Status').textContent=message;get('Status').dataset.fail=!!error}};
  const handler=fn=>async e=>{try{await fn(e)}catch(e){report(e.message,true)}};
  const on=(id,fn,event='click')=>get(id)?.addEventListener(event,handler(fn));
  const settingsOf=()=>({basis:val('Basis'),method:val('Method')});
  const parseOptions=filename=>({filename,kind:['1H','13C'].includes(val('Kind'))?'NMR':val('Kind'),
    element:val('Kind')==='1H'?'H':val('Kind')==='13C'?'C':undefined,threshold:+val('Threshold')/100,baseline:val('Baseline'),
    sticks:val('Type')==='auto'?undefined:val('Type')==='sticks',percentT:val('Type')==='percent',
    carrier:val('Carrier')===''?undefined:+val('Carrier'),mhz:val('MHz')===''?undefined:+val('MHz'),
    scan:+val('Scan'),power:+val('Power'),phase:+val('Phase'),lb:+val('LB'),reverse:val('Reverse')==='neg',absorption:val('Complex')==='real'});
  const fitOptions=(s=observe())=>({scale:+val('Scale'),sigma:+val(s?.kind==='NMR'?s.element||'H':E.pairs.includes(s?.kind)?'H':E.widths[s?.kind]?s.kind:'Other'),
    sigma2:+val(['HSQC','HMBC'].includes(s?.kind)?'C':'H'),shift:s?.shift??0,weight:s?.weight??1,element:s?.element||'H',adduct:val('Ion'),radius:+val('Radius'),
    references:{H:val('RefH')!==''?+val('RefH'):null,C:val('RefC')!==''?+val('RefC'):null},merge:+val('Merge')});
  const modelOf=()=>models.includes(chosen)?chosen:null;
  let joint=null,failures=[];
  const keyName=key=>E.labelMap[key]||key;
  const scanName=s=>keyName(E.channel(s))+' · '+s.name;
  const jointOptions=()=>({scans:obs.map(fitOptions),shared:{...fitOptions(),shift:0,weight:1,ppm:+val('Tolerance'),sulfur:val('Elements')!=='main',halogens:val('Elements')==='x'},
    channels:Object.fromEntries(Object.keys(E.widths).map(key=>[key,fitOptions(key==='13C'?{kind:'NMR',element:'C'}:key==='1H'?{kind:'NMR',element:'H'}:{kind:key})]))});
  if(desktop)get('Engine').value='desktop';
  for(const item of root.querySelectorAll('input:not([type=file]),select'))if(Object.hasOwn(prefs,item.id)&&item.id!=='xpObserved')item.value=prefs[item.id];
  const listButton=(name,tail,fn,selected=false)=>{
    const b=document.createElement('button');b.setAttribute('aria-pressed',String(selected));
    b.innerHTML='<b>'+esc(name)+'</b><span>'+esc(tail)+'</span>';b.onclick=handler(fn);return b;
  };
  const painter=Renderer.create(get('Mol'),null,i=>{
    if(!Number.isInteger(i))return;
    const row=analysis?.assignments.find(x=>x.q.atoms?.includes(i+1));
    if(row){point=row.p;selectPeak()}
    else {painter.state.selected=[i];painter.update();get('Assignment').textContent='#'+(i+1)+' · '+modelOf().atoms[i].el}
  },()=>{});
  const stop=()=>{cancelAnimationFrame(animation);animation=0};
  clearPlayback=()=>{stop();Object.assign(data,{active,chosen});painter.dispose();watch.disconnect()};
  function snapshot(){
    const copy=structuredClone({obs,models,references,prefs,active,chosen});
    for(const item of root.querySelectorAll('input:not([type=file]),select'))if(item.id)copy.prefs[item.id]=item.value;
    return copy;
  }
  function study(title,level,compute,local){
    const copy=snapshot();
    TaskDesk.submit({title,level,compute:async progress=>{
      const outcome=await compute(copy,progress);
      return {...copy,...outcome};
    },stop:local?()=>{stopping=true;stopFn?.()}:undefined,present:result=>screen(null,result)});
  }
  const watch=new ResizeObserver(()=>draw());watch.observe(get('Plot'));
  function selectPeak(){
    stop();draw();
    const m=modelOf(),pair=analysis?.assignments.find(x=>x.p===point),q=pair?.q;
    get('Animate').hidden=true;
    const target=get('Assignment');
    get('Mol').hidden=!m;
    if(m){
      painter.load({atoms:m.atoms,links:m.links},false);
      painter.state.labels=m.atoms.length<=36;
      painter.state.selected=(q?.atoms||[]).map(i=>i-1);painter.update();
    }
    if(!point){target.textContent=t('Click a measured peak.','実測ピークをクリックしてください。');return}
    if(observe().kind==='MS')get('Precursor').value=short(point.x,7);
    const coord=short(point.x,observe().kind==='MS'?6:3)+(point.x2!=null?' × '+short(point.x2):'')+' '+observe().unit;
    if(!q){target.textContent=coord+' · '+t('Unassigned','未帰属');return}
    const atoms=ids=>ids?.map(id=>m?.atoms[id-1]?.el+id).join(', ')||'';
    const describe=v=>v.mode!=null?'Mode '+(v.mode+1):v.order!=null?'M+'+v.order:atoms(v.atoms)||short(v.x);
    const pieces=[coord,'→ '+describe(q),'|z| '+short(pair.z,2)];
    if(q.distance!=null)pieces.push(short(q.distance,2)+' Å'+(finiteBonds(q.bonds)?' · '+q.bonds+' bonds':''));
    if(pair.alternatives.length)pieces.push(t('Alternatives','別候補')+' · '+pair.alternatives.slice(0,8).map(describe).join(' / '));
    if(point.area!=null)pieces.push('∫ '+short(point.area,4)+' a.u.');
    target.textContent=pieces.join('  ');
    const d=m?.modes?.[q.mode]?.displacements;
    if(d){
      const max=Math.max(...m.atoms.map((a,i)=>Math.hypot(...d.slice(i*3,i*3+3))));
      if(!max)return;
      get('Animate').hidden=false;
      const tick=time=>{
        const amp=Math.sin(time*.004)*.18/max;
        painter.state.atoms=m.atoms.map((a,i)=>({...a,x:a.x+amp*d[3*i],y:a.y+amp*d[3*i+1],z:a.z+amp*d[3*i+2]}));
        painter.draw(true);animation=requestAnimationFrame(tick);
      };
      get('Animate').onclick=()=>animation?stop():tick(performance.now());
      if(!matchMedia('(prefers-reduced-motion: reduce)').matches)tick(performance.now());
    }
  }
  const finiteBonds=Number.isFinite;

  function draw(){
    if(!root.isConnected)return;
    const cv=get('Plot'),w=cv.clientWidth||550,h=cv.clientHeight||245,dpr=Math.min(2,devicePixelRatio||1);
    cv.width=w*dpr;cv.height=h*dpr;
    const ctx=cv.getContext('2d');ctx.scale(dpr,dpr);
    ctx.fillStyle='#667991';ctx.font='12px system-ui';ctx.textAlign='center';
    const s=observe();
    get('Figure').hidden=!s;
    get('Layers').disabled=!ref;
    if(!ref)get('Layers').value='signal';
    if(!s){
      ctx.fillText(t('Drop a measured spectrum to begin','実測データを読み込んで開始'),w/2,h/2-6);
      ctx.fillText('NMR   ·   FT-IR   ·   MS   ·   X-ray',w/2,h/2+18);
      chart=null;return;
    }
    const rev=s.pairs||['IR','NMR','XPS'].includes(s.kind);
    let min=Infinity,max=-Infinity,bottom=Infinity,top=-Infinity;
    const extend=v=>{min=Math.min(min,v);max=Math.max(max,v)};
    if(s.pairs){
      for(const p of [...s.peaks,...(ref?.peaks||[])]){extend(p.x);bottom=Math.min(bottom,p.x2);top=Math.max(top,p.x2)}
    }else{
      for(const x of s.x)extend(x);
      for(const p of ref?.peaks||[])extend(p.x);
    }
    const pad=(max-min)*.035||1;min-=pad;max+=pad;
    if(range)[min,max]=range;
    if(s.pairs){const off=(top-bottom)*.06||1;bottom-=off;top+=off}
    const l=s.pairs?56:34,r=w-18,u=18,v=h-39;
    const fx=x=>l+(r-l)*(rev?max-x:x-min)/(max-min);
    const fy=y=>u+(v-u)*(y-bottom)/(top-bottom);
    const toValue=x=>rev?max-(x-l)/(r-l)*(max-min):min+(x-l)/(r-l)*(max-min);
    chart={fx,fy,toValue};
    const nt=Math.max(2,Math.floor((r-l)/92));
    for(let i=0;i<=nt;i++){
      const x=l+i*(r-l)/nt;
      ctx.fillStyle='#ebeff5';ctx.fillRect(x,u,1,v-u);
      ctx.fillStyle='#65758b';ctx.fillText(+toValue(x).toFixed(max-min<.05?5:max-min<25?2:1),x,v+15);
    }
    ctx.fillText((s.pairs?'F2 / ':'')+s.unit,(l+r)/2,h-4);
    if(s.pairs)for(let i=0;i<=4;i++){
      const y=u+(v-u)*i/4;
      ctx.fillStyle='#ebeff5';ctx.fillRect(l,y,r-l,1);
      ctx.fillStyle='#65758b';ctx.fillText(+(bottom+(top-bottom)*i/4).toFixed(2),25,y+3);
    }
    if(s.pairs)ctx.fillText('F1',25,10);
    ctx.save();ctx.beginPath();ctx.rect(l-5,u-10,r-l+10,v-u+14);ctx.clip();
    if(s.pairs){
      for(const [i,items] of [[0,s.peaks],[1,ref?.peaks||[]]]){
        const amp=items.reduce((a,b)=>Math.max(a,Math.abs(b.y||0)),0);
        for(const p of items){
          const x=fx(p.x),y=fy(p.x2);
          if(i){ctx.strokeStyle='#dc7026';ctx.lineWidth=1.6;ctx.strokeRect(x-4.5,y-4.5,9,9)}
          else{
            ctx.fillStyle=p.y<0?'#774fbd':'#2255c5';ctx.beginPath();
            ctx.arc(x,y,2+3*Math.sqrt(Math.abs(p.y)/(amp||1)),0,2*Math.PI);ctx.fill();
          }
        }
      }
    }else{
      const center=ref?u+(v-u)*.58:v,calcHeight=v-center;
      ctx.fillStyle='#cad6e3';ctx.fillRect(l,center,r-l,1);
      let low=0,high=0;
      s.y.forEach((y,i)=>{if(s.x[i]>=min&&s.x[i]<=max){low=Math.min(low,y);high=Math.max(high,y)}});
      const scale=(center-u)/((high-low)||1),py=y=>center-(y-low)*scale;
      ctx.strokeStyle='#2255c5';ctx.lineWidth=1.6;ctx.beginPath();
      for(let i=0;i<s.x.length;i++){
        const x=fx(s.x[i]);if(x<l-2||x>r+2)continue;
        if(s.sticks)ctx.moveTo(x,py(0));ctx.lineTo(x,py(s.y[i]));
      }
      ctx.stroke();
      if(ref){
        const peak=ref.peaks.reduce((a,p)=>Math.max(a,p.y??0),0)||1;
        ctx.strokeStyle='#d57530';ctx.lineWidth=2;ctx.beginPath();
        for(const p of ref.peaks){const x=fx(p.x);ctx.moveTo(x,center);ctx.lineTo(x,center+calcHeight*((p.y??peak)/peak))}
        ctx.stroke();
      }
    }
    if(point){
      ctx.strokeStyle='#0e284a';ctx.lineWidth=1.2;ctx.setLineDash([4,3]);
      const x=fx(point.x);
      ctx.beginPath();ctx.moveTo(x,u);ctx.lineTo(x,v);ctx.stroke();
      if(s.pairs){ctx.beginPath();ctx.moveTo(l,fy(point.x2));ctx.lineTo(r,fy(point.x2));ctx.stroke()}
    }
    ctx.restore();
  }
  let down=null;
  on('Plot',e=>{down=e.offsetX},'pointerdown');
  on('Plot',e=>{
    const s=observe();if(!chart||!s?.peaks.length)return;
    if(down!=null&&Math.abs(e.offsetX-down)>18){
      range=[chart.toValue(down),chart.toValue(e.offsetX)].sort((a,b)=>a-b);draw();return;
    }
    let min=Infinity;
    for(const p of s.peaks){
      const dist=Math.hypot(chart.fx(p.x)-e.offsetX,s.pairs?chart.fy(p.x2)-e.offsetY:0);
      if(dist<min){min=dist;point=p}
    }
    selectPeak();
  },'pointerup');
  function spectrumFigure(){
    const s=observe(),compare=get('Layers').value==='both'&&!!ref;
    checks(s,t('Select a spectrum.','測定を選択してください。'));
    const reverseX=s.pairs||['IR','NMR','XPS'].includes(s.kind),xRange=range||undefined;
    if(s.pairs){
      const cross=(peaks,label)=>({x:peaks.map(p=>p.x),y:peaks.map(p=>p.x2),label,type:'points'});
      return AetherPlot.svg({xRange,reverseX,reverseY:true,width:1050,height:950,xLabel:'F₂ · δ (ppm)',yLabel:'F₁ · δ (ppm)',
        series:[cross(s.peaks,compare?'Measured':''),...(compare?[cross(ref.peaks,'Reference')]:[])]});
    }
    const names={IR:'Wavenumber (cm⁻¹)',NMR:(s.element==='C'?'¹³C':'¹H')+' chemical shift, δ (ppm)',MS:'m/z',
      RAMAN:'Raman shift (cm⁻¹)',UVVIS:'Wavelength (nm)',FL:'Wavelength (nm)',XRS:'Energy (eV)',XRD:'2θ (°)',XPS:'Binding energy (eV)',
      XAS:'Photon energy (eV)',EXAFS:'k (Å⁻¹)',R:'R (Å)'};
    const normalize=compare||s.kind==='MS',normalized=y=>{
      const peak=y.reduce((a,v)=>Math.max(a,Math.abs(v)),0)||1;
      return y.map(v=>v/peak*100);
    };
    const series=[{x:s.x,y:normalize?normalized(s.y):s.y,label:compare?'Measured':'',type:s.sticks?'sticks':'line'}];
    if(compare)series.push({x:ref.peaks.map(p=>p.x),y:normalized(ref.peaks.map(p=>p.y??1)).map(v=>-v),label:'Reference (mirrored)',type:'sticks'});
    return AetherPlot.svg({xRange,reverseX,zeroY:true,guideY:compare?0:undefined,xLabel:names[s.kind]||s.unit,
      yLabel:normalize?'Relative intensity (%)':'Signal (arb. units)',series});
  }
  on('SVG',()=>download(observe().kind+'.svg',spectrumFigure(),'image/svg+xml'));
  on('PNG',()=>AetherPlot.downloadPNG(spectrumFigure(),observe().kind+'.png'));
  on('ClearZoom',()=>{range=null;draw()});
  function recalc(keepJoint=false){
    if(!root.isConnected)return;
    if(!keepJoint)joint=null;
    get('JointResult').hidden=!joint;
    get('Channels').textContent=obs.map(x=>keyName(E.channel(x))).join(' · ');
    get('Screen').disabled=running||!obs.length;
    get('Joint').disabled=running||!obs.length||!models.length;
    get('SaveJoint').disabled=running||!joint;
    const target=get('AttachTo'),was=target.value;
    target.innerHTML=models.map((x,i)=>opt(i,x.name)).join('');
    target.value=modelOf()?String(models.indexOf(chosen)):models[+was]?String(+was):'0';
    get('Attach').disabled=running||!references.includes(chosen)||!models.length;
    get('Detach').disabled=running||!observe()||!models.length;
    const s=observe(),table=get('Candidates');
    get('Observed').innerHTML=obs.map((x,i)=>opt(i,scanName(x))).join('')||opt('',t('No measurement yet','未読み込み'));
    get('Observed').value=s?active:'';
    get('Mass').hidden=s?.kind!=='MS';
    get('Desktop').hidden=val('Engine')!=='desktop';
    get('Mix').hidden=!s||s.pairs||references.filter(x=>E.channel(x)===E.channel(s)).length<2;
    get('Mixture').textContent='';
    get('Open').disabled=get('Remove').disabled=!chosen||running;
    get('Stop').hidden=!running;
    get('Caption').textContent=s?[s.processing,s.peaks.length+' '+t('peaks','ピーク'),
      s.edge!=null?'max slope '+short(s.edge)+' eV':'',s.resolution?'Δ ≈ '+short(s.resolution,5)+' '+s.unit:'',
      t('Drag to zoom','ドラッグで拡大')].filter(Boolean).join(' · '):'';
    table.replaceChildren();ref=null;analysis=null;
    const ranking=[];
    let warning='';
    for(const item of [...models,...references]){
      if(!models.includes(item)&&s&&E.channel(item)!==E.channel(s))continue;
      let sim=null,fit=null,message='';
      if(s)try{
        const opts=fitOptions();
        sim=models.includes(item)?E.theory(item,s.kind,opts):item;
        fit=E.match(s,sim,opts);
      }catch(error){message=error.message}
      if(chosen===item){ref=sim;analysis=fit;warning=message||sim?.warning||''}
      ranking.push({item,fit,message});
    }
    for(const {item,fit,message} of ranking.sort((a,b)=>(b.fit?.score??-1)-(a.fit?.score??-1))){
      const line=listButton(item.name,(fit?short(fit.score,1)+' / 100':models.includes(item)?'3D':'Ref'),()=>{
        chosen=item;recalc(true);
      },chosen===item);
      line.title=message||item.name;table.append(line);
    }
    const score=[];
    if(analysis){
      const {score:value,sensitivity,assignments,observed,predicted:theoretical,rmse,ambiguous,cosine}=analysis;
      score.push(t('Position score ','位置スコア ')+short(value,1)+' / 100 · '+t('σ sensitivity ','σ 感度 ')+sensitivity.map(x=>short(x,1)).join('–'));
      score.push(assignments.length+' '+t('matched','一致')+' / '+observed+' '+t('observed','実測')+' / '+theoretical+' '+t('predicted','予測'));
      if(rmse!=null)score.push((s.pairs?'F2 ':'')+'RMSE '+short(rmse,4)+' '+(s.kind==='MS'?'ppm':s.unit));
      if(ambiguous)score.push(ambiguous+' '+t('ambiguous','曖昧'));
      if(cosine!=null&&['IR','MS'].includes(s.kind))score.push('I cosine '+short(cosine));
      if(s.peaks.length!==observed||ref.peaks.length!==theoretical)score.push(t('Strongest peaks only','強いピークのみ'));
    }else score.push(t('Load a measurement and select a structure or reference.','実測データと候補構造または比較スペクトルを選択します。'));
    if(chosen){
      const energy=chosen.energyHa??chosen.energy;
      if(Number.isFinite(energy))score.push('E = '+short(energy,8)+' Ha');
      if(ref?.method)score.push(ref.method);
    }
    get('Score').textContent=score.join('   ·   ');
    // Keep the full-precision peak comparison available to the workspace guide.
    const worst=s?.kind==='IR'&&analysis?.assignments.reduce((a,b)=>
      !a||Math.abs(a.error)<Math.abs(b.error)?b:a,null);
    Object.assign(get('Score').dataset,{matched:analysis?.assignments.length||0,observed:analysis?.observed||0,
      largestOffset:worst?Math.abs(worst.error):'',peak:worst?worst.p.x:''});
    get('Caution').textContent=[warning,...(chosen?.warnings||[]).filter(x=>typeof x==='string').slice(0,2)].filter(Boolean).join(' ');
    const list=get('Hits');list.replaceChildren();
    peaks=s?[...s.peaks].sort((a,b)=>Math.abs(b.y)-Math.abs(a.y)).slice(0,256):[];
    for(const p of peaks){
      const hit=analysis?.assignments.find(x=>x.p===p);
      const label=short(p.x,s.kind==='MS'?6:3)+(s.pairs?' × '+short(p.x2):'');
      const b=listButton(label,hit?'Δ '+short(hit.error,4)+(hit.alternatives.length?' ?':''):'—',()=>{
        point=p;selectPeak();for(const node of list.children)node.setAttribute('aria-pressed',String(node===b));
      },point===p);
      list.append(b);
    }
    selectPeak();
  }
  function addModel(m){
    checks(models.length<24,'At most 24 candidate structures.');
    E.validateModel(m);
    models.push(m);chosen=m;
  }
  function addSignal(s,compare=false){
    if(compare){
      checks(references.length<12,'At most 12 reference traces.');
      references.push(s);chosen=s;
    }else{
      checks(obs.length<12,'At most 12 scans.');
      obs.push(s);active=obs.length-1;focusScan();
    }
  }
  function focusScan(){
    const s=observe();
    point=null;range=null;
    if(!s)return;
    get('Weight').value=String(s.weight??1);
    get('Shift').value=String(s.shift??0);
    if(s.kind==='NMR')get('Nucleus').value=s.element||'H';
    if(s.kind==='MS'){
      get('Precursor').value=s.precursor??'';
      get('Property').value='SP';
    }else if(s.kind==='NMR'||s.pairs){get('Fit').open=true;get('Property').value='NMR'}
    else if(s.kind==='IR')get('Property').value='IR';
  }
  async function ingest(files,compare=false){
    checks(!running,'Finish the current job first.');
    checks(files.length<=24&&files.every(f=>f.size>0&&f.size<=64*1024**2),'Select up to 24 nonempty files ≤ 64 MiB each.');
    const named=name=>files.find(x=>x.name.toLowerCase()===name);
    const special=['fid','1r','2rr'].filter(named);
    try{
      if(special.length){
        const name=special[0],buffer=await named(name).arrayBuffer(),options=parseOptions(name);
        checks(special.length===1&&files.length===(name==='2rr'?3:2),'Choose files from one Bruker acquisition or processing directory.');
        if(name==='fid'){
          checks(named('acqus'),'Also select acqus.');
          addSignal(E.bruker(await named('acqus').text(),buffer,options),compare);
        }else{
          checks(named('procs')&&(name==='1r'||named('proc2s')),'Also select procs and, for 2rr, proc2s.');
          addSignal(E.pdata(buffer,await named('procs').text(),name==='2rr'?await named('proc2s').text():null,options),compare);
        }
      }else for(const f of files){
        const text=await f.text(),options=parseOptions(f.name);
        if(/\.mzml$/i.test(f.name))addSignal(await E.mzml(text,options),compare);
        else if(/\.xyz$/i.test(f.name)){
          const m=Molecule.parseXYZ(text);addModel({...xyz(m),name:f.name});
        }else if(/\.json$/i.test(f.name)){
          const m=JSON.parse(text);
          if(m?.format==='aether.response.result.v1'||m?.format==='aether.cis.v1'||m?.format==='aether.quantum-study.v1'){
            const kind=m.format==='aether.response.result.v1'?'RAMAN':val('Kind')==='FL'?'FL':'UVVIS';
            const data=E.peakSource(m,kind);
            const r=E.signal(kind,data.peaks.map(p=>[p.x,p.y]),{filename:f.name,sticks:true,threshold:0});
            addSignal(r,true);continue;
          }
          checks(m?.format==='aether.candidate.v1'||m?.format==='aether.spectra.v1'||m?.format==='aether.external.v1'||Array.isArray(m?.modes),'Choose a spectrum result with atoms and modes or shieldings.');
          const data=m.format==='aether.external.v1'?External.readResult(m):m;
          addModel({...xyz(data),name:data.name||f.name,method:String(data.method||'Imported'),energyHa:data.energyHa??data.energy,
            spectra:data.spectra,modes:data.modes,shieldings:data.shieldings,stationary:data.stationary,warnings:Array.isArray(data.warnings)?data.warnings:[]});
        }else if(/\.(?:log|out)$/i.test(f.name)){
          const log=LabData.parse(text),fmt=Formats.parse(text,f.name);
          checks(log.complete&&log.data.IR.length+log.data.NMR.length>0,'Use a completed log with IR or shielding output.');
          addModel({...xyz(fmt),name:f.name,method:fmt.method,energyHa:fmt.energy,
            modes:log.data.IR.map(([frequency,intensity])=>({frequency,intensity})),
            shieldings:log.data.NMR.map(([atom,el,sigma])=>({atom,el,sigma}))});
        }else addSignal(E.parse(text,options),compare);
      }
      report(t('Loaded locally.','端末に読み込みました。'));
    }finally{recalc()}
  }
  importFiles=handler(files=>ingest(Array.from(files)));
  on('Drop',()=>get('File').click());
  on('RefFile',()=>get('Refs').click());
  for(const id of ['File','Refs'])on(id,async e=>{
    const files=Array.from(e.target.files);e.target.value='';if(files.length)await ingest(files,id==='Refs');
  },'change');
  root.addEventListener('dragover',e=>{e.preventDefault();e.stopPropagation();get('Drop').classList.add('over')});
  root.addEventListener('dragleave',()=>get('Drop').classList.remove('over'));
  root.addEventListener('drop',e=>{e.preventDefault();e.stopPropagation();get('Drop').classList.remove('over');importFiles(e.dataTransfer.files)});
  on('Paste',()=>{addSignal(E.parse(val('Values'),parseOptions('Trace '+(obs.length+1))));recalc()});
  on('Ref',()=>{addSignal(E.parse(val('Values'),parseOptions('Reference '+(references.length+1))),true);recalc()});
  on('Observed',()=>{active=+val('Observed');focusScan();recalc(true)},'change');
  on('Discard',()=>{obs.splice(active,1);active=0;focusScan();recalc()});
  root.addEventListener('change',e=>{
    const item=e.target;
    if(item.id&&item.type!=='file'&&item.id!=='xpObserved')prefs[item.id]=item.value;
    const s=observe();
    if(item.id==='xpNucleus'&&s?.kind==='NMR')s.element=item.value;
    if(item.id==='xpWeight'&&s)s.weight=+item.value;
    if(item.id==='xpShift'&&s)s.shift=+item.value;
    if(['xpIon','xpEngine'].includes(item.id)||item.closest('#xpFit')||item.closest('.xpFusion')&&item.id!=='xpAttachTo')recalc();
  });
  function generate(text){
    const candidates=E.structures(text);
    checks(models.length+candidates.length<=24,'Remove candidates before adding more.');
    for(const item of candidates)addModel({...xyz(item),warnings:['Initial guess · verify charge, connectivity and spin.']});
    chosen=models.at(-candidates.length);
    recalc();report(candidates.length+' '+t('starting geometries added.','件の初期構造を追加しました。'));
  }
  on('Build',()=>generate(val('Formula')));
  on('Find',()=>{
    const hits=E.formulaCandidates(+val('Precursor'),{adduct:val('Ion'),ppm:+val('Tolerance'),sulfur:val('Elements')!=='main',halogens:val('Elements')==='x'});
    const list=get('Formulas');list.replaceChildren();
    for(const hit of hits)list.append(listButton(hit.formula,short(hit.ppm,2)+' ppm',()=>{
      get('Formula').value=hit.formula;
      const candidates=E.structures(hit.formula);
      checks(candidates.every(x=>x.formula===hit.formula),'No matching local isomer template. Enter a SMILES proposal.');
      generate(hit.formula);
    }));
    report(hits.length+' '+t('formula hypotheses · check monoisotopic ion and adduct.','件の組成候補。単同位体イオンと付加種を確認してください。'));
  });
  on('Current',()=>{
    const m=xyz(state.m);
    const last=globalThis.lastModes;
    const r=state.result?.modes?.length?state.result:last?.key===JSON.stringify([state.m.atoms,state.m.charge,state.m.multiplicity||1])?last.r:state.result;
    if(r?.modes?.length&&r.atoms?.length===m.atoms.length&&r.atoms.every((a,i)=>a.el===m.atoms[i].el)){
      m.atoms=r.atoms;m.modes=r.modes;m.stationary=r.stationary;
    }
    addModel({...m,method:r?.method,energyHa:r?.energy});recalc();
  });
  on('Remove',()=>{
    if(!chosen)return;
    const items=models.includes(chosen)?models:references;
    items.splice(items.indexOf(chosen),1);chosen=models[0]||references[0]||null;recalc();
  });
  on('Open',()=>{if(modelOf()){const m=xyz(chosen);close();openMolecule(m,{run:false})}});

  function webRun(m,kind,screening=false,update=()=>{}){
    checks(kind!=='NMR','Choose Desktop GIAO or import calculated shielding tensors as aether.spectra.v1.');
    checks(kind!=='IR'||m.atoms.length<=12,'Web finite-difference IR is limited to 12 atoms.');
    checks(m.multiplicity===1,'Use a singlet model for this RHF calculation.');
    if(kind==='IR'&&!screening){
      const cores=navigator.hardwareConcurrency||2;
      const lanes=cores>=4&&TaskDesk.count()<=1&&(navigator.deviceMemory??4)>=4?Math.min(4,Math.floor(cores/2)):1;
      return new Promise((resolve,reject)=>{
        const job=vibrationWorker(lanes);
        const end=()=>{job.terminate();stopFn=null};
        stopFn=()=>{end();reject(Error('Calculation stopped.'))};
        job.onerror=e=>{end();reject(Error(e.message||'IR worker error'))};
        job.onmessage=({data})=>{
          if(data.progress){update(data.progress);return}
          end();
          if(data.error)return reject(Error(data.error));
          const r=data.result;
          resolve({energyHa:r.energy,atoms:r.atoms||m.atoms,method:'RHF / STO-3G',stationary:r.stationary,converged:r.converged,modes:r.modes,warnings:r.warnings});
        };
        try{job.postMessage({...m,task:'optfreq',method:'rhf',basisSet:'sto-3g'})}catch(e){end();reject(e)}
      });
    }
    const source=$('#compute').textContent+
      (screening?'\n;globalThis.onmessage=({data:m})=>{try{postMessage({result:('+E.localPrediction.toString()+')(m,"'+kind+'")})}catch(e){postMessage({error:e.message})}};':
      '\n;globalThis.onmessage=({data:m})=>{try{const r=Chem.run(m);postMessage({result:{energyHa:r.energy,atoms:r.atoms||m.atoms,method:"RHF / STO-3G",stationary:r.stationary,converged:r.converged,modes:r.modes,warnings:r.warnings}})}catch(e){postMessage({error:e.message})}};');
    const url=URL.createObjectURL(new Blob([source],{type:'text/javascript'}));
    return new Promise((resolve,reject)=>{
      worker=new Worker(url);
      const end=()=>{worker.terminate();URL.revokeObjectURL(url);stopFn=null;worker=null};
      stopFn=()=>{end();reject(Error('Calculation stopped.'))};
      worker.onerror=e=>{end();reject(Error(e.message||'Worker error'))};
      worker.onmessage=({data})=>{
        if(data.step){report(m.name+' · '+data.step.stage+' · '+data.step.evaluations);return}
        end();if(data.error)reject(Error(data.error));else resolve(data.result);
      };
      worker.postMessage({...m,task:kind==='IR'?'optfreq':'sp',method:'rhf',basisSet:'sto-3g'});
    });
  }
  async function calculate(all){
    checks(!running,'A job is already running.');
    const set=all?models.slice():[modelOf()].filter(Boolean);
    checks(set.length>0&&set.length<=8,'Choose a model or up to eight candidates.');
    const kind=val('Property'),engine=val('Engine'),settings=settingsOf();
    checks(engine!=='desktop'||kind!=='SP','Choose Web for the single-point calculation.');
    checks(kind!=='NMR'||engine==='desktop'&&settings.method==='rhf','Select Desktop RHF for GIAO shielding or import a shielding file.');
    const indices=set.map(m=>models.indexOf(m));
    study(t('Spectra','スペクトル')+' · '+kind,engine,async(copy,progress)=>{
      const failed=[];
      for(const [i,index] of indices.entries()){
        if(stopping)break;
        const m=copy.models[index];
        progress((i+1)+' / '+indices.length+' · '+m.name+' · '+kind,i,indices.length);
        try{
          const res=engine==='web'?await webRun(xyz(m),kind,false,p=>progress(m.name+' · '+p.stage+(p.evaluations?' · '+p.evaluations:''),p.done??i,p.total??indices.length,p.series?.at(-1)??p)):await ExperimentalTheory.run(xyz(m),kind,{...settings,optimize:kind==='IR'});
          checks(res?.atoms?.length===m.atoms.length&&res.atoms.every((a,j)=>a.el===m.atoms[j].el),'Calculation changed atom identities.');
          checks(res.converged!==false,'Geometry or electronic calculation did not converge.');
          checks(kind!=='IR'||res.modes?.length,'Missing IR modes.');
          checks(kind!=='NMR'||res.shieldings?.length,'Missing shielding data.');
          const unchanged=res.atoms.every((a,j)=>Molecule.distance(a,m.atoms[j])<1e-6);
          const output={...m,spectra:unchanged?m.spectra:undefined,atoms:res.atoms,method:res.method,energyHa:res.energyHa??res.energy,
            irMethod:res.modes?res.method:(unchanged?m.irMethod||m.method:undefined),
            nmrMethod:res.shieldings?res.method:(unchanged?m.nmrMethod||m.method:undefined),
            modes:res.modes??(unchanged?m.modes:undefined),shieldings:res.shieldings??(unchanged?m.shieldings:undefined),
            stationary:res.stationary??(unchanged?m.stationary:undefined),warnings:res.warnings||[]};
          E.validateModel(output);Object.assign(m,output);copy.chosen=m;
        }catch(e){failed.push(m.name+' · '+e.message)}
      }
      if(failed.length===indices.length)throw Error(failed.join(' / '));
      return {message:failed.join(' / ')||t('Calculated locally.','端末で計算しました。'),warnings:failed,converged:!failed.length};
    },engine==='web');
  }
  function showJoint(row){
    const {status,rows,missing,gap,worstGap,reversals,next}=joint;
    row??=rows[0];
    chosen=models[row.index];recalc(true);
    const verdict={
      insufficient:t('No common evidence','共通の予測なし'),
      'single-candidate':t('Only one candidate','候補は1件のみ'),
      incomplete:t('Missing predictions · provisional order','予測が不足 · 暫定順位'),
      'poor-fit':t('No strong match','十分な一致なし'),
      indistinguishable:t('Indistinguishable','判別不能'),
      sensitive:t('Rank sensitive to assumptions','条件により判別が不安定'),
      separated:t('Leading candidate within this set','この候補集合で優勢')
    };
    get('JointState').textContent=[verdict[status],joint.channels.map(keyName).join(' / '),
      gap!=null?t('gap ','差 ')+short(gap,1)+' · '+t('conservative gap ','保守的な差 ')+short(worstGap,1):'',
      reversals.length?t('Reverses without ','除外時に逆転 ')+reversals.map(keyName).join(', '):'',
      missing.length?missing.length+t(' missing',' 件不足'):''].filter(Boolean).join(' · ');
    const table=get('JointRows');table.replaceChildren();
    for(const r of rows){
      table.append(listButton(r.name,r.score==null?'—':short(r.score,1)+' / 100   ['+r.sensitivity.map(x=>short(x,1)).join('–')+']',()=>showJoint(r),r===row));
    }
    get('JointDetail').textContent=row.scans.filter(x=>joint.scans[x.i].weight).map(x=>keyName(x.key)+' '+(x.missing||short(x.score,1)+(joint.scans[x.i].included?'':' *'))).join(' · ')+
      (missing.length?t('   * omitted from aggregate','   * 総合評価から除外'):'')+'   '+t('Conflicting peaks ','矛盾するピーク ')+row.conflicts.length;
    const list=get('JointConflicts');list.replaceChildren();
    for(const hit of row.conflicts.slice(0,24)){
      list.append(listButton(scanName(obs[hit.i])+' · '+short(hit.x,hit.key==='MS'?6:3)+(hit.x2!=null?' × '+short(hit.x2):''),
        hit.z!=null?short(hit.z,1)+' σ':t('Unassigned','未帰属'),()=>{
          active=hit.i;focusScan();chosen=models[row.index];recalc(true);
          point=observe().peaks.find(p=>p.x===hit.x&&p.x2===hit.x2);selectPeak();
          get('Plot').scrollIntoView({block:'center'});
        }));
    }
    const best=next[0];
    get('NextTest').textContent=best?t('Next for the leading pair · ','上位2件の判別には ')+keyName(best.key)+' · '+(best.contrast==null?
      best.reason:t('prediction contrast ','予測の差 ')+short(best.contrast,1)+' / 100   '+
      best.positions.map((ps,i)=>rows[i].name+' '+ps.map(p=>short(p.x,2)+(p.x2!=null?' × '+short(p.x2,2):'')).join(', ')).join('  /  ')+' '+best.unit):
      t('No supported next test separates the leading pair with current predictions.','現状の予測では、上位2件を区別できる次の測定を提案できません。');
  }
  on('Attach',()=>{
    const m=models[+val('AttachTo')],r=chosen;
    checks(m&&references.includes(r),'Select a reference trace first.');
    const key=E.channel(r);
    checks(!m.spectra?.[key],'Clear the existing reference before replacing it.');
    const spectra={...m.spectra,[key]:{unit:r.unit,peaks:r.peaks.map(({x,x2,y})=>({x,x2,y})),method:'Reference · '+r.name}};
    E.validateModel({...m,spectra});m.spectra=spectra;chosen=m;recalc();report(keyName(key)+' · '+m.name);
  });
  on('Detach',()=>{
    const m=models[+val('AttachTo')],key=E.channel(observe());
    checks(m?.spectra?.[key],'No attached reference for this candidate and active scan.');
    delete m.spectra[key];chosen=m;recalc();report(t('Reference removed.','参照を解除しました。'));
  });
  on('Joint',()=>{
    joint=E.fuse(obs,models,jointOptions());failures=[];showJoint();report('');
  });
  on('SaveJoint',()=>{
    checks(joint,'Compare the scans before exporting.');
    download('combined-evidence.json',JSON.stringify({format:'aether.evidence.v1',signals:obs,models,options:jointOptions(),analysis:joint,failures},null,2),'application/json');
    report(t('Includes measured traces, candidate geometries and reference data.','実測・候補構造・参照データを含みます。'));
  });
  on('Screen',async()=>{
    checks(!running,'A job is already running.');
    const native=val('Engine')==='desktop',settings=settingsOf(),options=jointOptions();
    const predict=async(m,task)=>{
      if(native&&task==='FL'){
        return studyAPI.call('quantumStudy',{job:{...xyz(m),links:undefined,kind:'TDA',...settings,track:true,root:1,roots:3,
          steps:15,cores:1,memoryMB:1024,maxSeconds:600}});
      }
      if(native&&(task==='NMR'||task==='IR')){
        checks(task!=='NMR'||settings.method==='rhf','Choose Desktop RHF for NMR.');
        return ExperimentalTheory.run(xyz(m),task,{...settings,optimize:task==='IR'});
      }
      return webRun(xyz(m),task,true);
    };
    const formula=val('Formula').trim(),mz=observe()?.kind==='MS'?+val('Precursor'):undefined;
    study(t('Spectrum screening','スペクトル照合'),native?'Desktop':'Web',async(copy,progress)=>{
      const result=await E.screen({signals:copy.obs,models:copy.models,formula,mz,options,predict,cancelled:()=>stopping,
        progress:({i,count,task,name})=>progress((i+1)+' / '+count+' · '+name+' · '+task,i,count)});
      const warnings=result.failures.map(f=>f.name+' · '+f.task+' · '+f.reason);
      return {models:result.models,joint:result.analysis,failures:result.failures,
        message:warnings.join(' / ')||t('Screening complete.','総合比較が完了しました。'),warnings,converged:!warnings.length};
    },!native);
  });
  on('One',()=>calculate(false));on('All',()=>calculate(true));
  on('Stop',()=>{stopping=true;stopFn?.();report(t('No further jobs will start.','次の計算を停止しました。'))});
  on('TMS',async()=>{
    checks(!running&&val('Engine')==='desktop'&&val('Method')==='rhf','Choose Desktop RHF first.');
    const settings=settingsOf();
    study('TMS · NMR',settings.basis,async copy=>{
      const result=await ExperimentalTheory.reference(settings);
      checks(Number.isFinite(result.H)&&Number.isFinite(result.C),'Check reference values and basis.');
      for(const k of ['H','C'])copy.prefs['xpRef'+k]=String(result[k]);
      return {message:'TMS · '+result.method+(result.optimized?' · optimized':'')};
    },false);
  });
  on('Mix',()=>{
    const s=observe(),set=references.filter(x=>E.channel(x)===E.channel(s));
    const m=E.mixture(s,set,fitOptions());
    get('Mixture').textContent=set.map((x,i)=>x.name+' '+short(100*m.weights[i],1)+'%').join(' · ')+
      ' · relative residual '+short(m.relativeResidual)+(m.similarity>.98?' · indistinguishable profiles':'')+' · signal contributions only';
  });
  on('Export',()=>{
    const s=observe();
    const data={format:'aether.comparison.v1',signal:s,settings:fitOptions(),candidate:chosen,reference:ref,
      analysis,limitations:'Screening score only. Sensitivity to assumed widths is not a probability or confidence interval.'};
    download('spectrum-comparison.json',JSON.stringify(data,null,2),'application/json');
    if(modelOf())report(t('Comparison includes the candidate structure and the measured trace.','候補構造と実測データを含みます。'));
  });
  if(saved){
    library=data;
    joint=data.joint;failures=data.failures||[];
    if(joint)showJoint();else recalc();
    report(data.message,!!data.warnings?.length);
  }else recalc();
}
// Menu callbacks receive (button, MouseEvent). The second screen argument
// is reserved for restoring a saved calculation from the task list.
actions.experiments=()=>screen();
globalThis.openExperimentFiles=files=>{if(!$('.xp')||!panel.open)screen();return importFiles(Array.from(files))};
})();
