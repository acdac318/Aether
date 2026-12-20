// First-order saddle and double-ended IRC review. Cartesian coordinates in Å.
;(function setupReactionCheck(){
  'use strict';
  const finite=Number.isFinite;
  function check(ok,reason){if(!ok)throw Error(reason)}
  const flat=a=>a.flatMap(p=>[p.x,p.y,p.z]);
  const delta=(a,b)=>a.map((v,i)=>v-b[i]);
  const norm=v=>Math.hypot(...v);
  const unit=v=>{const n=norm(v);check(n>1e-9,'A nonzero vector is required.');return v.map(x=>x/n)};
  const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0);
  function mapped(a,b){
    Pathways.geometry(a);Pathways.geometry(b,a);
    check(a.length>=2&&a.length<=64,'Use 2–64 atoms.');
    return Pathways.align(a,b);
  }
  function direction({atoms,displacements,reactant,product,amplitude=.1}){
    const left=mapped(atoms,reactant),right=mapped(atoms,product);
    check(finite(amplitude)&&amplitude>0&&amplitude<=.5,'Use a displacement of 0–0.5 Å.');
    check(Array.isArray(displacements)&&displacements.length===atoms.length*3&&displacements.every(finite),'Expected a Cartesian displacement vector.');
    const raw=unit(displacements);
    const moved=(d,s)=>atoms.map((a,i)=>({el:a.el,x:a.x+s*d[i*3],y:a.y+s*d[i*3+1],z:a.z+s*d[i*3+2]}));
    // Remove infinitesimal translations and rotations with a symmetric fit.
    const clean=unit(delta(flat(mapped(atoms,moved(raw,1e-4))),flat(mapped(atoms,moved(raw,-1e-4)))));
    const diff=delta(flat(right),flat(left));
    check(norm(diff)>1e-5,'References are indistinguishable under a proper rotation. Check atom mapping.');
    const signed=dot(clean,unit(diff));
    const v=clean.map(x=>x*(signed<0?-1:1));
    const scale=amplitude/Math.max(...atoms.map((_,i)=>norm(v.slice(i*3,i*3+3))));
    const minus=moved(v,-scale),plus=moved(v,scale);
    const dist=(a,i,j)=>Math.hypot(a[i].x-a[j].x,a[i].y-a[j].y,a[i].z-a[j].z);
    const pairs=[];
    for(let i=0;i<atoms.length;i++)for(let j=i+1;j<atoms.length;j++){
      const change=dist(plus,i,j)-dist(minus,i,j);
      const target=dist(right,i,j)-dist(left,i,j);
      pairs.push({pair:[i+1,j+1],change,target,sameDirection:Math.abs(change)<1e-5||Math.abs(target)<1e-5?null:change*target>0});
    }
    pairs.sort((a,b)=>Math.abs(b.change)-Math.abs(a.change));
    return {overlap:Math.min(1,Math.abs(signed)),flipped:signed<0,amplitude,minus,plus,pairs,
      contributions:atoms.map((a,i)=>({atom:i+1,el:a.el,fraction:norm(v.slice(i*3,i*3+3))**2})).sort((a,b)=>b.fraction-a.fraction)};
  }
  function match({reactant,product,start,end,tolerance=.15}){
    check(finite(tolerance)&&tolerance>=.001&&tolerance<=1,'Use an endpoint RMSD tolerance of 0.001–1 Å.');
    mapped(reactant,product);mapped(reactant,start);mapped(reactant,end);
    const refs=[reactant,product];
    const rmsd=[start,end].map(e=>refs.map(ref=>Pathways.rmsd(ref,e)));
    const direct=[rmsd[0][0],rmsd[1][1]],reverse=[rmsd[0][1],rmsd[1][0]];
    const valid=a=>Math.max(...a)<=tolerance;
    const ambiguous=valid(direct)&&valid(reverse);
    const assignment=ambiguous?'ambiguous':valid(direct)?'direct':valid(reverse)?'reverse':'mismatch';
    return {rmsd,tolerance,assignment,matches:valid(direct)!==valid(reverse)};
  }
  function compute(input,emit=()=>{}){
    const {atoms,charge=0,multiplicity=1,method='rhf',basisSet='sto-3g',steps=40,step=.055,maxSteps=24}=input;
    match({...input,start:atoms,end:atoms});
    check(Pathways.rmsd(input.reactant,input.product)>1e-5,'Use distinct mapped endpoints.');
    const spec={charge,multiplicity,method,basisSet};
    const irc=Pathways.run({...spec,atoms,task:'irc',steps,step,maxSteps},emit);
    if(!irc.tsVerified||irc.focus<1||irc.focus>=irc.frames.length-1)throw Error('A verified first-order saddle and two downhill IRC branches are required.');
    const compact=v=>({atoms:v.atoms,energy:v.energy,frequencies:v.frequencies,slope:v.slope,stationary:v.stationary,converged:v.converged});
    const vib=Dynamics.run({...spec,atoms:irc.ts.atoms,task:'freq'},p=>emit({stage:'TS · ν',evaluations:p.evaluations}));
    const minima=[irc.frames[0],irc.frames.at(-1)].map((f,i)=>compact(Dynamics.run({...spec,atoms:f.atoms,task:'optfreq',maxSteps:60},
      p=>emit({stage:'End '+(i+1)+' · opt + ν',evaluations:p.evaluations}))));
    return {irc,ts:{...compact(vib),displacements:vib.modes[0].displacements},minima};
  }
  function analyze(input,data){
    const {reactant,product,tolerance=.15}=input;
    const {irc,ts,minima}=data;
    const first=irc.frames[0],last=irc.frames.at(-1);
    const mode=direction({reactant,product,atoms:ts.atoms,displacements:ts.displacements});
    const raw=match({reactant,product,start:first.atoms,end:last.atoms,tolerance});
    const relaxed=match({reactant,product,start:minima[0].atoms,end:minima[1].atoms,tolerance});
    const downhill=irc.frames.every((f,i,a)=>finite(f.energy)&&(i===0||(f.energy-a[i-1].energy)*(i<=irc.focus?1:-1)>0));
    const saddle=irc.tsVerified===true&&ts.stationary===true&&ts.frequencies[0]<-10&&ts.frequencies.slice(1).every(f=>f>10);
    const minimum=minima.map((m,i)=>m.converged===true&&m.stationary===true&&!!m.frequencies?.length&&m.frequencies.every(f=>f>10)&&
      m.energy<ts.energy&&m.energy<=[first,last][i].energy+1e-7);
    const checks={saddle,downhill,stationaryBranches:irc.converged===true,minimumA:minimum[0],minimumB:minimum[1],
      matched:relaxed.matches,consistent:raw.matches&&raw.assignment===relaxed.assignment};
    return {format:'aether.reaction-check.v1',input,checks,supported:Object.values(checks).every(Boolean),mode,raw,relaxed,...data};
  }
  function example(){
    const nh=(h,r=.940558)=>[{el:'N',x:0,y:0,z:h},...[0,2,4].map(i=>({el:'H',x:r*Math.cos(i*Math.PI/3),y:r*Math.sin(i*Math.PI/3),z:0}))];
    return {atoms:nh(0,.974),reactant:nh(.425977),product:nh(-.425977),method:'rhf',basisSet:'sto-3g',charge:0,multiplicity:1};
  }
  globalThis.ReactionCheck=Object.freeze({direction,match,compute,analyze,example,run:(p,emit)=>analyze(p,compute(p,emit))});
  if(typeof document==='undefined')return;
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const node=k=>document.getElementById('rxCheck'+k);
  const btn=(k,text,cls='btn')=>'<button type="button" id="rxCheck'+k+'" class="'+cls+'">'+text+'</button>';
  const area=(k,label)=>'<label>'+label+'<textarea style="min-height:82px;width:100%;font:12px/1.4 monospace" spellcheck="false" id="rxCheck'+k+'"></textarea></label>';
  const num=(k,title,value)=>field(title,'rxCheck'+k,value,'number','step="any"');
  function render(r){
    const flags=Object.entries(r.checks).map(([k,v])=>(v?'✓ ':'× ')+k);
    const table=m=>[m.assignment,...m.rmsd.map((v,i)=>'AB'[i]+'    '+v.map(n=>n.toFixed(5)).join('    '))];
    const p=r.mode.pairs.filter(v=>Math.abs(v.change)>.00001).slice(0,8);
    node('Output').textContent=[
      r.supported?t('Both branches support the assigned connection.','両方向の計算が指定した接続を支持します。'):
        t('Connection unresolved. Review failed checks before interpretation.','接続は未確認です。不合格の項目を確認してください。'),
      ...flags,'',t('TS frequencies','TS 振動数')+'   '+r.ts.frequencies.map(f=>f.toFixed(1)).join(' ')+' cm⁻¹',
      t('Mode vs product − reactant · |cos θ|','虚振動と生成物−反応物 · |cos θ|')+'   '+r.mode.overlap.toFixed(4),
      t('Largest squared displacements','変位の二乗の寄与')+'   '+r.mode.contributions.slice(0,5).map(v=>v.el+v.atom+' '+(v.fraction*100).toFixed(1)+'%').join('   '),
      t('Pair     Δmode     Δtarget  (Å)','原子対     振動差     目標差  (Å)'),
      ...(p.length?p.map(v=>v.pair.join('–')+'     '+v.change.toFixed(4)+'    '+v.target.toFixed(4)+'   '+(v.sameDirection==null?'·':v.sameDirection?'✓':'×')):
        [t('No first-order distance changes. Inspect the XYZ displacements.','距離の一次変化はほぼゼロです。変位 XYZ も確認してください。')]),
      '',t('Endpoints · RMSD to reactant / product (Å)','終点 · 反応物 / 生成物からの RMSD (Å)'),
      'IRC · '+r.irc.branches.map(b=>b.status).join(' / '),...table(r.raw),'Opt + ν',...table(r.relaxed),
      ...r.minima.map((m,i)=>'AB'[i]+'  '+m.energy.toFixed(9)+' Ha   νmin '+(m.frequencies?.length?Math.min(...m.frequencies).toFixed(1)+' cm⁻¹':'—'))
    ].join('\n');
    node('Files').hidden=false;
    node('Output').scrollIntoView({block:'nearest'});
  }
  actions.reactionCheck=cache=>{
    show(t('Check reaction connection','反応経路の接続確認'),'',[
      '<p>'+t('Refine the saddle, follow both IRC branches and optimize each end with frequencies. Use the same atom order in all XYZ structures.',
        '鞍点の精密化、両方向の IRC、両終点の最適化と振動計算を行います。全 XYZ の原子順を揃えてください。')+'</p>',
      '<div id="rxCheckConfig">'+bar(btn('Demo',t('Use NH₃ inversion','NH₃ 反転を入力'))+btn('Current',t('Current structure as TS','現在の構造を TS に')))+
      area('TS','TS · XYZ Å')+'<div class="split">'+area('R',t('Reactant · XYZ','反応物 · XYZ'))+area('P',t('Product · XYZ','生成物 · XYZ'))+
      select(t('Method','手法'),'rxCheckMethod',{rhf:'RHF',uhf:'UHF',mp2:'MP2','scs-mp2':'SCS-MP2'})+
      select(t('Basis','基底'),'rxCheckBasis',{'sto-3g':'STO-3G','3-21g':'3-21G','6-31g':'6-31G'})+
      num('Charge',t('Charge','電荷'),state.m.charge??0)+num('Spin',t('Multiplicity','多重度'),state.m.multiplicity??1)+
      num('Steps',t('IRC steps per branch','片側ステップ数'),40)+num('Tolerance','RMSD · Å',.15)+'</div></div>',
      '<p>'+t('The sign of an eigenvector is arbitrary. A curved path can have low overlap. Check mapped atoms, especially equivalent atoms.',
        '固有ベクトルの符号は任意です。曲がった経路では重なりが小さくなります。特に等価原子の対応を確認してください。')+'</p>',
      btn('Run',t('Check locally','ローカル検証'),'btn primary'),
      '<pre style="overflow:auto;white-space:pre-wrap" id="rxCheckOutput" role="status"></pre>',
      '<div id="rxCheckFiles" hidden>'+bar(btn('JSON','JSON')+btn('Mode','± mode XYZ')+btn('Path','IRC XYZ'))+'</div>'
    ].join(''),true);
    let worker=null,result=null;
    const put=(k,atoms)=>{node(k).value=Molecule.toXYZ({atoms,name:'Aether'})};
    const read=k=>Molecule.parseXYZ(node(k).value).atoms;
    const stop=()=>{
      worker?.terminate();worker=null;
      if(!node('Run'))return;
      node('Run').textContent=t('Check locally','ローカル検証');node('Config').inert=false;
    };
    const clear=()=>{result=null;node('Files').hidden=true;node('Output').textContent=''};
    node('Config').oninput=clear;
    node('Demo').onclick=()=>{
      clear();const e=example();
      put('TS',e.atoms);put('R',e.reactant);put('P',e.product);
      node('Charge').value=0;node('Spin').value=1;node('Method').value='rhf';node('Basis').value='sto-3g';
    };
    node('Current').onclick=()=>{clear();put('TS',state.m.atoms)};
    node('Run').onclick=()=>{
      if(worker){stop();clear();return}
      clear();
      const output=node('Output');
      const fail=e=>{stop();output.textContent=e.message||String(e)};
      try{
        const spec={atoms:read('TS'),reactant:read('R'),product:read('P'),charge:node('Charge').valueAsNumber,multiplicity:node('Spin').valueAsNumber,
          method:node('Method').value,basisSet:node('Basis').value,steps:node('Steps').valueAsNumber,tolerance:node('Tolerance').valueAsNumber};
        const source=document.getElementById('compute').textContent+'\n;('+setupReactionCheck.toString()+')();'+
          '\nself.onmessage=({data})=>{try{const result=ReactionCheck.run(data,p=>postMessage({p}));postMessage({result})}catch(e){postMessage({error:e.message})}}';
        const restore=TaskDesk.options('rxCheck');
        TaskDesk.launch({title:t('Reaction verification','反応経路の検証'),level:spec.method+' / '+spec.basisSet,
          source,input:spec,receive:(w,data,report,done)=>data.p?report(data.p):done(data.result,data.error),
          progress:p=>p.stage+' · '+(p.evaluations??p.iteration??''),
          configure:()=>{actions.reactionCheck();restore()},present:result=>actions.reactionCheck({result,restore})});
      }catch(e){fail(e)}
    };
    node('JSON').onclick=()=>download('reaction-check.json',JSON.stringify(result),'application/json');
    node('Path').onclick=()=>download('irc.xyz',Pathways.xyz(result.irc));
    node('Mode').onclick=()=>download('imaginary-mode.xyz',Pathways.xyz({task:'mode',frames:[result.mode.minus,result.ts.atoms,result.mode.plus].map(atoms=>({atoms}))}));
    panel.addEventListener('close',()=>{worker?.terminate();worker=null},{once:true});
    put('TS',state.m.atoms);globalThis.restoreConditions?.('reactionCheck');
    if(cache?.result){cache.restore();result=cache.result;render(result)}
  };
})();
