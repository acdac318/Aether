// Typed and allowlisted settings shared by native export and local execution.
// There is intentionally no escape hatch for arbitrary route or Link 0 lines.
;(()=>{
  'use strict';
  function check(ok,msg){if(!ok)throw Error(msg)}
  const groups=['C1','Cs','Ci','C2','C2v','C2h','D2','D2h','C3','C3v','D3','D3h','D3d','C4','C4v','D4','D4h','Td','Oh'];
  const common={
    maxCycles:[1,2000],optCycles:[1,1000],optLevel:['Tight','VeryTight'],hessian:['CalcFC']
  };
  const sets={
    gaussian:{...common,symmetry:['NoSymm','None','Loose','Tight','Follow'],pointGroup:groups,
      axis:['X','Y','Z'],scf:['XQC','YQC','QC'],convergence:['8','9','10'],
      grid:['FineGrid','UltraFine','SuperFineGrid'],direct:['Direct','InCore'],accuracy:['10','12','14'],
      guess:['Huckel','Mix'],population:['Full','Regular','Minimal']},
    orca:{...common,symmetry:['UseSym','Off'],symThreshold:['0.0001','0.001','0.01'],
      relaxSym:['True','False'],scf:['TRAH','SlowConv','VerySlowConv','SOSCF','KDIIS'],
      convergence:['NormalSCF','TightSCF','VeryTightSCF'],grid:['DefGrid1','DefGrid2','DefGrid3'],
      guess:['HCore','Hueckel','PAtom'],population:['NormalPrint','LargePrint']}
  };
  const resourceFields={cores:[1,1024],memoryMB:[256,16777216]};
  const optimized=task=>task==='opt'||task==='optfreq';
  const dft=method=>method==='pbe0'||method==='b3lyp';
  function active(key,values,context){
    if(['optCycles','optLevel','hessian','relaxSym'].includes(key)&&!optimized(context.task))return false;
    if(key==='grid'&&!dft(context.method))return false;
    if(['pointGroup','axis'].includes(key)&&['NoSymm','None'].includes(values.symmetry))return false;
    if(key==='axis'&&!values.pointGroup)return false;
    if(['symThreshold','relaxSym'].includes(key)&&values.symmetry!=='UseSym')return false;
    return true;
  }
  function validate(context,values={},job=false){
    const rules=sets[context.engine];
    check(Object.hasOwn(sets,context.engine),'Select ORCA or Gaussian.');
    check(values&&typeof values==='object'&&!Array.isArray(values),'Invalid advanced options.');
    const clean={};
    for(const [key,value] of Object.entries(values)){
      const range=Object.hasOwn(rules,key)?rules[key]:!job&&Object.hasOwn(resourceFields,key)?resourceFields[key]:null;
      check(range,'Unknown advanced option.');
      const number=typeof range[0]==='number';
      check(number?Number.isInteger(value)&&value>=range[0]&&value<=range[1]:range.includes(value),
        'Invalid '+key+' option. Use '+(number?range.join('–'):range.join(', '))+'.');
      check(active(key,values,context),'Incompatible '+key+' setting for this method, symmetry or task.');
      clean[key]=value;
    }
    const a=clean;
    check(a.symmetry!=='Follow'||optimized(context.task),'Symmetry Follow requires geometry optimization.');
    check(a.guess!=='Mix'||context.method==='uhf','Guess=Mix is available for UHF reference calculations.');
    check(a.direct!=='InCore'||!a.scf,'Use a default SCF solver with InCore.');
    check(!a.cores&&!a.memoryMB||a.cores&&a.memoryMB&&a.memoryMB>=a.cores*256,
      'Specify both cores and total memory, with at least 256 MB per core.');
    return a;
  }
  function decorate(raw,context,values,recovered=false){
    const a=validate(context,values);
    if(!Object.keys(a).length&&!recovered)return raw;
    const orca=context.engine==='orca',prefix=[],route=[],opt=[],scf=[];
    if(a.cores){
      if(orca){
        prefix.push('%maxcore '+Math.floor(a.memoryMB/a.cores));
        if(a.cores>1)prefix.push('%pal\n  nprocs '+a.cores+'\nend');
      }else prefix.push('%Mem='+a.memoryMB+'MB','%NProcShared='+a.cores);
    }
    const firstBreak=raw.indexOf('\n');
    let header=raw.slice(0,firstBreak);
    const add=(...words)=>route.push(...words.filter(Boolean));
    const maxCycles=recovered?Math.max(a.maxCycles||0,orca?300:256):a.maxCycles;
    if(orca){
      if(a.symmetry){
        const sym=['UseSymmetry '+(a.symmetry==='UseSym'?'true':'false')];
        if(a.symThreshold)sym.push('SymThresh '+a.symThreshold);
        if(a.relaxSym)sym.push('SymRelaxOpt '+a.relaxSym);
        prefix.push('%symmetry\n  '+sym.join('\n  ')+'\nend');
      }
      add(recovered?'TRAH':a.scf,a.convergence,a.grid,a.population);
      if(maxCycles)scf.push('MaxIter '+maxCycles);
      if(a.guess)scf.push('Guess '+a.guess);
      if(scf.length)prefix.push('%scf\n  '+scf.join('\n  ')+'\nend');
      if(a.optLevel)header=header.replace(/\bOpt\b/,a.optLevel+'Opt');
      if(a.optCycles)opt.push('MaxIter '+a.optCycles);
      if(a.hessian)opt.push('Calc_Hess true');
      if(opt.length)prefix.push('%geom\n  '+opt.join('\n  ')+'\nend');
    }else{
      if(a.optLevel)opt.push(a.optLevel);
      if(a.hessian)opt.push('CalcFC');
      if(a.optCycles)opt.push('MaxCycles='+a.optCycles);
      if(opt.length)header=header.replace(/\bOpt\b/,'Opt=('+opt.join(',')+')');
      if(a.symmetry==='NoSymm')add('NoSymm');
      else{
        const sym=[a.symmetry,a.pointGroup&&'PG='+a.pointGroup,a.axis&&'Axis='+a.axis].filter(Boolean);
        if(sym.length)add('Symmetry=('+sym.join(',')+')');
      }
      if(recovered||a.scf)scf.push(recovered?'XQC':a.scf);
      if(maxCycles)scf.push('MaxCycle='+maxCycles);
      if(a.convergence)scf.push('Conver='+a.convergence);
      if(a.direct)scf.push(a.direct);
      if(scf.length)add('SCF=('+scf.join(',')+')');
      const ints=[a.grid&&'Grid='+a.grid,a.accuracy&&'Acc2E='+a.accuracy].filter(Boolean);
      if(ints.length)add('Integral=('+ints.join(',')+')');
      if(a.guess)add('Guess='+a.guess);
      if(a.population)add('Pop='+a.population);
    }
    if(route.length)header+=' '+route.join(' ');
    return [...prefix,header].join('\n')+raw.slice(firstBreak);
  }

  const descriptions={
    symmetry:['Symmetry','対称性'],pointGroup:['Restrict point group','点群を制限'],axis:['Subgroup axis','部分群の軸'],
    symThreshold:['SymThresh','対称性の許容値'],relaxSym:['Relax symmetry in Opt','最適化時の対称性緩和'],
    scf:['SCF solver','SCF 解法'],convergence:['SCF convergence','SCF 収束条件'],maxCycles:['SCF cycle limit','SCF 反復上限'],
    guess:['Initial guess','初期軌道'],grid:['DFT integration grid','DFT 積分格子'],direct:['Integral storage','積分の保持方式'],
    accuracy:['Integral accuracy','積分精度'],population:['Output detail','出力の詳細度'],hessian:['Initial Hessian','初期ヘッセ行列'],
    optLevel:['Optimization convergence','最適化の収束'],optCycles:['Optimization steps','最適化ステップ上限'],
    cores:['CPU cores','コア数'],memoryMB:['Total memory (MB)','合計メモリ（MB）']
  };
  const names={Off:'UseSymmetry false',UseSym:'UseSymmetry true',CalcFC:'Calculate · CalcFC',NoSymm:'NoSymm',None:'Symmetry=None'};
  const tr=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const byId=id=>document.getElementById(id);
  const controllers=new WeakMap();
  function mount(prefix,change){
    const job=prefix==='jobs';
    const anchor=byId(job?'jobsPlan':'nativeOpts');
    const eng=byId(job?'jobsEngine':'engine'),method=byId(job?'jobsMethod':'externalMethod'),task=byId(job?'jobsTask':'task');
    const details=document.createElement('details');
    details.id=prefix+'Advanced';
    details.style.cssText='padding:10px 0;border-top:1px solid var(--line);border-bottom:1px solid var(--line)';
    details.innerHTML='<summary style="cursor:pointer;font-weight:600">'+tr('Advanced · Symmetry, SCF and grids','詳細設定・対称性・SCF・積分格子')+'</summary>';
    const controls=[];
    for(const [engine,rules] of Object.entries(sets)){
      const fields=document.createElement('div');
      fields.className='split';fields.style.marginTop='12px';
      for(const [key,allowed] of Object.entries({...rules,...(job?{}:resourceFields)})){
        const numeric=typeof allowed[0]==='number';
        const label=document.createElement('label');
        label.textContent=tr(...descriptions[key]);
        const el=document.createElement(numeric?'input':'select');
        el.id=prefix+'Adv'+engine+key;
        if(numeric){
          el.type='number';el.step='1';el.min=allowed[0];el.max=allowed[1];
          el.placeholder=tr('Default','既定値');
        }else{
          el.add(new Option(tr('Engine default','エンジンの既定値'),''));
          for(const s of allowed){
            const text=key==='convergence'&&engine==='gaussian'?'Conver='+s:
              key==='accuracy'?'Acc2E='+s:engine==='orca'&&key==='hessian'?'Calc_Hess true':names[s]||s;
            el.add(new Option(text,s));
          }
        }
        label.append(el);fields.append(label);controls.push({el,key,numeric,engine,label,fields});
      }
      details.append(fields);
    }
    const note=document.createElement('p');
    note.textContent=tr('Blank fields use engine defaults. Grids apply to DFT. Verify the detected point group in the output.',
      '空欄はエンジンの既定値を使用します。積分格子は DFT 用です。計算後に出力の点群を確認してください。');
    const reset=document.createElement('button');
    reset.className='chip';reset.type='button';reset.textContent=tr('Reset advanced options','詳細設定をリセット');
    details.append(note,reset);anchor.after(details);
    function refresh(){
      const engine=eng.value==='com'?'gaussian':eng.value;
      const context={engine,method:method.value,task:task.value};
      details.hidden=engine==='pyscf';
      details.style.display=details.hidden?'none':'';
      const values={};
      for(const {el,key,numeric,engine:owner,label,fields} of controls){
        fields.hidden=owner!==engine;
        fields.style.display=fields.hidden?'none':'';
        const on=owner===engine&&active(key,values,context);
        label.hidden=!on;label.style.display=on?'':'none';
        el.disabled=!on;
        if(!numeric){
          for(const opt of el.options){
            opt.disabled=(opt.value==='Follow'&&!optimized(context.task))||(opt.value==='Mix'&&context.method!=='uhf');
          }
          if(el.selectedOptions[0]?.disabled)el.value='';
        }
        if(on&&el.value!=='')values[key]=numeric?el.valueAsNumber:el.value;
      }
      return values;
    }
    const update=()=>{refresh();change?.()};
    details.addEventListener('change',update);
    for(const node of [eng,method,task])node.addEventListener('change',refresh);
    reset.addEventListener('click',()=>{
      for(const {el} of controls)el.value='';
      update();globalThis.captureConditions?.();
    });
    controllers.set(details,refresh);
    refresh();
  }
  function read(prefix){
    const box=byId(prefix+'Advanced');
    return controllers.get(box)?.()||{};
  }
  globalThis.NativeOptions=Object.freeze({validate,decorate,mount,read});
})();
