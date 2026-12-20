// Explicit, one-at-a-time local PySCF jobs. The browser never launches a solver on import.
;(()=>{
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const titles={high:'High',middle:'Middle',low:'Low',all:'All'};
  const id=k=>'layer'+k,node=k=>document.getElementById(id(k));
  const click=(k,s,primary=false)=>'<button type="button" id="'+id(k)+'" class="btn'+(primary?' primary':'')+'">'+s+'</button>';
  const input=(k,label,value,number=false)=>'<label>'+label+'<input id="'+id(k)+'" value="'+esc(String(value))+'"'+
    (number?' type="number" step="any"':'')+' autocomplete="off"></label>';
  const area=(k,title,value,rows=2)=>'<label>'+title+'<textarea spellcheck="false" rows="'+rows+'" id="'+id(k)+'">'+esc(value)+'</textarea></label>';
  const pick=(k,title,choices,selected)=>'<label>'+title+'<select id="'+id(k)+'">'+Object.entries(choices).map(([v,label])=>
    '<option value="'+esc(v)+'"'+(v===selected?' selected':'')+'>'+esc(label)+'</option>').join('')+'</select></label>';
  const json=(k,value)=>download('aether-layers-'+k+'.json',JSON.stringify(value,null,2),'application/json');
  function parse(k){
    try{return JSON.parse(node(k).value)}catch{throw Error(k+' · '+t('Check JSON syntax.','JSON の書式を確認してください。'))}
  }
  const number=k=>node(k).valueAsNumber;
  const val=k=>node(k).value;
  const indices=k=>val(k).trim().split(/[,\s]+/).filter(Boolean).map(Number);
  let saved,serial=0;
  const initial=()=>{
    const {atoms,charge,multiplicity=1}=state.m;
    const system=()=>({charge:0,multiplicity:1});
    return {atoms:atoms.map(({el,x,y,z})=>({el,x,y,z})),assignment:atoms.map(()=> 'low'),
      bonds:[],links:[],states:{all:{charge,multiplicity},high:system()},
      levels:{low:{method:'rhf',basis:'sto-3g'},high:{method:'pbe0',basis:'6-31g'}},cores:1,memoryMB:1024};
  };
  function open(setup=initial(),resume=false){
    const token=++serial;
    const atoms=setup.atoms,methods=Layers.methods(),api=globalThis.layerJobAPI;
    const active=()=>token===serial&&node('Report')&&panel.open;
    const error=e=>{
      if(!active())return;
      node('Error').hidden=!e;
      node('Error').textContent=e?String(e.message||e):'';
    };
    const attempt=fn=>async()=>{try{error();await fn()}catch(e){error(e)}};
    const list=k=>setup.assignment.flatMap((v,i)=>v===k?[i+1]:[]).join(', ');
    function level(k,s){
      const def=setup.levels[k]||{method:'pbe',basis:'sto-3g'};
      const state=setup.states[s]||{charge:0,multiplicity:1};
      return '<div id="'+id(k+'Level')+'"><h3>'+titles[k]+' · '+({all:t('Entire system','全系'),middle:t('High + middle model','高＋中領域モデル'),high:t('High model','高領域モデル')})[s]+'</h3>'+
        '<div class="split">'+pick(k+'Method',t('Method','手法'),k==='low'?{...methods,mm:t('MM · mechanical','MM · 力学的埋め込み')}:methods,def.method)+
        pick(k+'Basis',t('Basis','基底'),PySCFOptions.bases,def.basis||'sto-3g')+
        input(s+'Charge',t('Charge after capping','キャップ後の電荷'),state.charge,true)+
        input(s+'Spin',t('Multiplicity','多重度'),state.multiplicity,true)+
        input(k+'Grid',t('DFT grid level','DFT 格子レベル'),def.grid??3,true)+
        pick(k+'ECP','ECP',{none:t('None','なし'),def2:'def2',crenbl:'CRENBL'},def.ecp||'none')+'</div></div>';
    }
    show(t('Layered energies','多層エネルギー計算'),'',[
      '<p>'+t('Two or three layers at one geometry. Assign the atoms, check every boundary and review each signed term before running it.',
        '固定構造で 2 層または 3 層を計算します。原子の領域、境界、各項の符号を確認してから、1 件ずつ実行します。')+'</p>',
      bar(click('Current',t('Current molecule','現在の分子'))+click('Ethane',t('Ethane · 2 layers','エタン · 2 層'))+
        click('Propane',t('Propane · 3 layers','プロパン · 3 層'))+click('MM','QM/MM · demo')),
      bar(click('Import',t('Open plan','計画を開く'))+(saved?click('Resume',t('Resume last plan','前の計画を再開')):'')+
        '<input type="file" id="layerFile" accept=".json" hidden>'),
      '<div class="note" id="layerDemo" '+(setup.levels.low.method==='mm'?'':'hidden')+'>'+
        t('Mechanical embedding. The demo uses illustrative stretch and bend parameters with no torsions or nonbonded interactions. Supply validated parameters for research.',
          '力学的埋め込みです。デモ力場は結合と角度のみの例です。ねじれ項と非結合相互作用は含みません。研究用途では検証済みのパラメータを設定してください。')+'</div>',
      '<section id="layerForm">',
      '<h3>'+t('Region assignment','領域の指定')+' · '+atoms.length+' '+t('atoms','原子')+'</h3>',
      '<div id="layerSketch"></div>',
      '<div class="split">'+input('High',t('High · atom numbers','高領域 · 原子番号'),list('high'))+
        input('Middle',t('Middle · optional','中領域 · 任意'),list('middle'))+'</div>',
      '<p class="small">'+t('Enter 1-based numbers separated by commas. All remaining atoms are low. Keep hydrogens with their bonded heavy atom.',
        '入力順が 1 からの番号をカンマ区切りで入力します。残りは低領域です。水素を結合先の重原子と同じ領域に含めてください。')+'</p>',
      bar(click('Suggest',t('Suggest bonds by distance','距離から結合を仮設定'))+click('MakeLinks',t('List boundary links','境界を列挙'))),
      area('Bonds',t('Reviewed bonds · [[i,j],…]','結合を確認 · [[i,j],…]'),JSON.stringify(setup.bonds)),
      input('Distance',t('Proposed H cap length · Å','H キャップ長の初期値 · Å'),1.09,true),
      area('Links',t('H links · [inner,outer,length Å]','H リンク · [内側,外側,距離 Å]'),JSON.stringify(setup.links)),
      '<p class="small">'+t('Only listed bonds are cut. Use single heavy-atom bonds. Review topology manually. Empty bond lists represent disconnected fragments.',
        '指定された結合だけを切ります。重原子間の単結合を選び、トポロジーを確認してください。結合なしは独立した断片として扱います。')+'</p>',
      level('high','high'),level('middle','middle'),level('low','all'),
      '<div id="layerMMFields">'+area('Fields',t('Explicit MM fields · all and high or middle','MM 力場 · all および high または middle'),
        JSON.stringify(setup.forceFields||{}),4)+'<p>docs/layers.md · charges, sigma, epsilon, bonds, angles</p></div>',
      '<div class="split">'+input('Cores','CPU',setup.cores,true)+input('Memory','RAM · MB',setup.memoryMB,true)+'</div>',
      '<label style="display:flex;flex-direction:row"><input type="checkbox" id="layerConfirmed" '+(resume?'checked':'')+'>'+
        t('I checked the partition, bonds, caps, charges and spins.','領域・結合・キャップ・電荷・多重度を確認しました。')+'</label>',
      '</section>',
      bar(click('Plan',t('Build and review terms','計算項を確認'),true)),
      '<div id="layerError" role="alert" class="note error" hidden></div>',
      '<div id="layerReport" aria-live="polite"></div>'
    ].join(''),true);
    let record=resume?saved:null, timer;
    function assignment(){
      const a=atoms.map(()=>'low');
      for(const k of ['High','Middle'])for(const i of indices(k)){
        if(!Number.isInteger(i)||i<1||i>a.length||a[i-1]!=='low')throw Error(t('Check atom numbers and duplicate assignments.','原子番号と重複を確認してください。'));
        a[i-1]=k.toLowerCase();
      }
      return a;
    }
    function sketch(){
      const mm=val('lowMethod')==='mm';
      node('middleLevel').hidden=!val('Middle').trim();
      node('MMFields').hidden=node('Demo').hidden=!mm;
      for(const k of ['Basis','Grid','ECP'])node('low'+k).disabled=mm;
      const xyz=atoms.map(a=>[a.x+.38*a.z,a.y-.27*a.z]);
      const minimum=i=>Math.min(...xyz.map(p=>p[i])),span=i=>Math.max(...xyz.map(p=>p[i]))-minimum(i);
      const scale=Math.min(390/Math.max(1,span(0)),160/Math.max(1,span(1)));
      const pos=xyz.map(([x,y])=>[215+scale*(x-minimum(0)-span(0)/2),96-scale*(y-minimum(1)-span(1)/2)]);
      const a=assignment();
      const color={high:'#bf4821',middle:'#6954ba',low:'#007c7b'};
      const size=atoms.length>18?9:13;
      const bonds=parse('Bonds');
      const edges=Array.isArray(bonds)?bonds.slice(0,4096).flatMap(p=>{
        if(!Array.isArray(p)||p.length!==2||p.some(i=>!Number.isInteger(i)||!pos[i-1]))return [];
        const [[x,y],[u,v]]=p.map(i=>pos[i-1]);
        return ['<line x1="'+x+'" y1="'+y+'" x2="'+u+'" y2="'+v+'" stroke="#8999ac" stroke-width="2"'+
          (a[p[0]-1]!==a[p[1]-1]?' stroke-dasharray="4 3"':'')+'/>'];
      }):[];
      node('Sketch').innerHTML='<svg viewBox="0 0 430 194" style="width:100%;max-height:230px" role="img" aria-label="Layer map">'+edges.join('')+
        pos.map(([x,y],i)=>'<g transform="translate('+x+' '+y+')"><title>'+titles[a[i]]+' '+(i+1)+' '+esc(atoms[i].el)+'</title>'+
          '<circle r="'+size+'" fill="'+color[a[i]]+'"/><text y="3.1" fill="white" text-anchor="middle" font-size="'+(size===13?10:8)+'">'+(i+1)+(size===13?esc(atoms[i].el):'')+'</text></g>').join('')+
        '</svg>'+bar(['high','middle','low'].map(k=>'<span class="chip" style="color:white;background:'+color[k]+'">'+titles[k]+' · '+a.filter(v=>v===k).length+'</span>').join(''));
    }
    function collect(){
      const a=assignment(),states={},levels={};
      for(const k of new Set(a)){
        const s=k==='low'?'all':k;
        states[s]={charge:number(s+'Charge'),multiplicity:number(s+'Spin')};
        const method=val(k+'Method');
        levels[k]=method==='mm'?{method}:{method,basis:val(k+'Basis'),grid:number(k+'Grid'),ecp:val(k+'ECP')};
      }
      return {atoms,assignment:a,bonds:parse('Bonds'),links:parse('Links'),levels,states,cores:number('Cores'),memoryMB:number('Memory'),
        ...(levels.low?.method==='mm'?{forceFields:parse('Fields')}:{})};
    }
    function reset(){
      clearTimeout(timer);
      record=null;
      node('Confirmed').checked=false;
      node('Report').replaceChildren();
      error();
      try{sketch()}catch(e){error(e)}
    }
    node('Form').oninput=e=>{if(e.target!==node('Confirmed'))reset()};
    node('Current').onclick=()=>open();
    node('Ethane').onclick=()=>open(Layers.example());
    node('Propane').onclick=()=>open(Layers.example(true));
    node('MM').onclick=()=>open(Layers.example(false,true));
    if(node('Resume'))node('Resume').onclick=()=>open(saved.plan.input,true);
    node('Import').onclick=()=>node('File').click();
    node('File').onchange=attempt(async()=>{
      const file=node('File').files[0];node('File').value='';
      if(!file)return;
      if(file.size>2097152)throw Error('Max 2 MiB');
      const data=JSON.parse(await file.text());
      const p=Layers.plan(data.input||data);
      if(active())open(p.input);
    });
    node('Suggest').onclick=attempt(()=>{
      node('Bonds').value=JSON.stringify(Molecule.bonds(atoms).map(([i,j])=>[i+1,j+1]));
      node('Links').value='[]';reset();
    });
    node('MakeLinks').onclick=attempt(()=>{
      const d=number('Distance');
      if(!(d>=.35&&d<=3))throw Error('0.35–3.00 Å');
      node('Links').value=JSON.stringify(Layers.boundaries(assignment(),parse('Bonds')).map(p=>[...p,d]));reset();
    });
    node('Plan').onclick=attempt(()=>{
      if(!node('Confirmed').checked)throw Error(t('Review and confirm the model first.','モデルを確認してチェックしてください。'));
      const p=Layers.plan(collect());
      saved=record={plan:p,results:{},jobs:{},errors:{}};
      render();
    });
    function render(){
      if(!active()||!record)return;
      const {plan:p,results,jobs,errors}=record;
      const ready=api?.ready(),done=p.terms.every(t=>t.mm||results[t.key]);
      const available=!Object.keys(jobs).length&&!record.starting;
      const answer=done?Layers.combine(p.input,results):null;
      node('Report').innerHTML=[
        '<h3>'+t('Signed energy terms','エネルギーの合成')+'</h3>',
        answer?'<div class="note" id="layerTotal"><b>'+answer.energy.toFixed(10)+' Ha</b> · '+t('Subtractive single point','差し引き方式の一点計算')+'</div>':'',
        bar(click('Save',t('Save plan','計画を保存'))+(done?click('SaveResult',t('Save results','結果を保存')):'')),
        !ready?'<p>'+t('Open this plan in the local Research app to run PySCF. You can also import individual Aether result JSON files.',
          'ローカルの Research 版でこの計画を開くと PySCF を実行できます。Aether 結果 JSON の個別読込も可能です。')+'</p>':'',
        ...Object.entries(p.regions).map(([k,r])=>'<details><summary>'+titles[k]+' · '+r.atoms.length+' '+t('atoms','原子')+' · q '+r.charge+' · M '+r.multiplicity+
          '</summary><p>'+r.caps.map(c=>'H #'+c.index+' · '+c.from+' → '+c.to+' · '+c.distance+' Å').join('<br>')+'</p><pre style="overflow:auto">'+
          esc(Molecule.toXYZ({name:k,atoms:r.atoms}))+'</pre></details>'),
        ...p.terms.map((term,i)=>{
          const r=term.mm||results[term.key];
          const title=term.mm?'MM':PySCFOptions.methods[term.spec.method]+' / '+PySCFOptions.bases[term.spec.basis];
          return '<div class="note" data-layer="'+i+'"><b>'+(term.sign===1?'+':'−')+' '+titles[term.region]+' · '+esc(title)+'</b>'+
            (r?'<div class="mono">'+r.energy.toFixed(10)+' Ha</div>':jobs[term.key]?'<p>#'+jobs[term.key]+' · '+t('In queue','キュー登録済み')+'</p>':
              '<div>'+bar((ready&&available?click('Run'+i,t('Run this term','この項を実行'),true):'')+
                click('Spec'+i,'JSON')+click('Read'+i,t('Load result','結果を読込'))+
                '<input id="layerInput'+i+'" type="file" hidden accept=".json">')+'</div>')+
              (errors[term.key]?'<p role="alert">'+esc(errors[term.key])+'</p>':'')+'</div>';
        })
      ].join('');
      node('Save').onclick=()=>json('plan',p.input);
      if(done)node('SaveResult').onclick=()=>json('results',{...answer,results});
      for(const [i,term] of p.terms.entries()){
        if(!node('Spec'+i))continue;
        const {spec,key}=term;
        node('Spec'+i).onclick=()=>json(key,{...spec,format:'aether.pyscf.v1'});
        node('Read'+i).onclick=()=>node('Input'+i).click();
        node('Input'+i).onchange=attempt(async()=>{
          const f=node('Input'+i).files[0];if(!f)return;
          if(f.size>8388608)throw Error('Max 8 MiB');
          results[key]=Layers.verify(term,JSON.parse(await f.text()));
          delete errors[key];render();
        });
        if(node('Run'+i))node('Run'+i).onclick=attempt(async()=>{
          if(!record||record.starting||Object.keys(jobs).length)return;
          if(!node('Confirmed').checked)throw Error(t('Confirm the setup.','条件を確認してください。'));
          const here=record;
          here.starting=true;render();
          try{
            const {jobs:list}=await api.submit(spec);
            const id=list.at(-1)?.id;
            if(!Number.isSafeInteger(id))throw Error('No job ID returned.');
            jobs[key]=id;delete errors[key];if(active()&&record===here)TaskDesk.queued(node('Run'+i));
          }finally{here.starting=false;if(active()&&record===here){render();watch()}}
        });
      }
    }
    async function watch(){
      clearTimeout(timer);
      const here=record;
      if(!here||!active()||!Object.keys(here.jobs).length)return;
      try{
        const {jobs}=await api.list();
        if(!active()||record!==here)return;
        for(const [key,id] of Object.entries(here.jobs)){
          const job=jobs.find(j=>j.id===id);
          if(!job||['failed','stopped'].includes(job.status)){
            here.errors[key]=job?.error||t('Job ended. Check Job center.','ジョブ管理を確認してください。');
            delete here.jobs[key];
          }else if(job.status==='done'){
            const {result}=await api.result(id);
            delete here.jobs[key];
            here.results[key]=Layers.verify(here.plan.terms.find(t=>t.key===key),result);
          }
        }
        if(!active()||record!==here)return;
        if(Object.keys(here.jobs).length)timer=setTimeout(watch,1000);
        else render();
      }catch(e){if(active()&&record===here){error(e);render()}}
    }
    sketch();
    if(resume){render();watch()}
  }
  actions.layers=()=>open();
})();
