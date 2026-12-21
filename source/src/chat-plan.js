'use strict';
// A declarative, local-only experiment. No code, URLs, filenames, native engines or paid services.
;(()=>{
  if(!globalThis.AetherSCFRules&&typeof require==='function')require('./scf-rules.js');
  if(!globalThis.AetherCitation&&typeof require==='function')require('./aether-citation.js');
  const format='aether.plan.v1';
  const check=(v,m)=>{if(!v)throw Error(m)};
  const strict=(o,keys)=>{
    check(o&&typeof o==='object'&&!Array.isArray(o),'Expected a JSON object.');
    for(const k of Object.keys(o))check(keys.includes(k),'Unknown setting · '+k.slice(0,60));
  };
  const supported={
    sp:['method','basisSet','frozenCore','tuning'],
    scan:['method','basisSet','frozenCore','tuning','pair','start','end','points'],
    opt:['method','basisSet','frozenCore','maxSteps'],
    optfreq:['method','basisSet','frozenCore','maxSteps'],
    freq:['method','basisSet','frozenCore'],
    sqd:['basisSet','shots','seed','repeats','occupied','virtual'],
    vqe:['shots','seed','steps'],
    photo:['basisSet','spin','roots'],
    md:['field','steps','dt','seed','temperature'],
    bomd:['method','basisSet','steps','dt','seed','temperature']
  };
  const example={format,sample:'Hydrogen',steps:[
    {task:'scan',pair:[1,2],start:.5,end:1.55,points:8},
    {task:'sp',method:'rhf'},{task:'sp',method:'mp2'},{task:'vqe'},{task:'sqd',shots:4096,seed:123}
  ]};
  function parse(text){
    check(typeof text==='string'&&text.length<=65536,'Use a plan of at most 64 KiB.');
    const clean=text.trim().replace(/^\x60{3}(?:json)?\s*([\s\S]*?)\s*\x60{3}$/i,'$1');
    try{return JSON.parse(clean)}catch{throw Error('Paste just the JSON plan, including both braces.')}
  }
  function prepare(input,current){
    strict(input,['format','sample','xyz','charge','multiplicity','steps']);
    check(input.format===format,'Expected aether.plan.v1');
    check(!(input.sample!=null&&input.xyz!=null),'Use sample or xyz, not both.');
    check(input.xyz===undefined||typeof input.xyz==='string','Use XYZ text for the geometry.');
    const explicit=input.sample!=null||input.xyz!=null;
    const m=input.sample!=null?Molecule.library.find(x=>x.name===input.sample):input.xyz!=null?Molecule.parseXYZ(input.xyz):current;
    check(m&&m.atoms?.length<=64,'Use a bundled sample or a structure of 1–64 atoms.');
    const charge=input.charge??(explicit?0:m.charge||0),multiplicity=input.multiplicity??(explicit?1:m.multiplicity||1);
    check(Number.isInteger(charge)&&Math.abs(charge)<=64&&Number.isInteger(multiplicity)&&multiplicity>=1&&multiplicity<=64,'Check charge and multiplicity.');
    const n=Molecule.electrons({atoms:m.atoms,charge});
    check(n>=1&&n>=multiplicity-1&&!( (n-multiplicity+1)%2),'Check electron count and spin.');
    check(Array.isArray(input.steps)&&input.steps.length>=1&&input.steps.length<=24,'Use 1–24 steps.');
    const steps=input.steps.map((s,i)=>{
      const task=s?.task;
      check(typeof task==='string'&&Object.hasOwn(supported,task),'Unknown task in step '+(i+1));
      const keys=supported[task];strict(s,['task',...keys]);
      const step={task};
      const has=k=>keys.includes(k);
      function choice(k,d,options){
        if(!has(k))return;
        const v=s[k]??d;check(options.includes(v),'Check '+k+' in step '+(i+1));step[k]=v;
      }
      function range(k,d,lo,hi,integer=true){
        if(!has(k))return;
        const v=s[k]??d;
        check((integer?Number.isInteger(v):Number.isFinite(v))&&v>=lo&&v<=hi,'Check '+k+' in step '+(i+1));step[k]=v;
      }
      choice('basisSet','sto-3g',['sto-3g','3-21g','6-31g']);
      choice('method',multiplicity===1?'rhf':'uhf',multiplicity===1?['rhf','uhf','mp2','scs-mp2',...(has('tuning')?['lda']:[])]:['uhf']);
      choice('frozenCore',false,[true,false]);
      if(step.frozenCore)check(step.method.endsWith('mp2'),'Use frozenCore with MP2 only.');
      if(has('tuning'))step.tuning=SCFTuning.checked(s.tuning??(!explicit&&m.tuning||{}));
      if(task==='scan'){
        check(Array.isArray(s.pair)&&s.pair.length===2&&s.pair[0]!==s.pair[1]&&s.pair.every(k=>Number.isInteger(k)&&k>=1&&k<=m.atoms.length),'Use two different atom indices, starting at 1.');
        step.pair=s.pair;
        range('start',null,.15,10,false);range('end',null,.15,10,false);range('points',9,2,41);
        check(step.start!==step.end,'Scan endpoints must differ.');
      }
      if(task==='vqe')check(!charge&&m.atoms.length===2&&m.atoms.every(x=>x.el==='H'),'VQE needs neutral H₂.');
      if(task==='vqe'&&!input.steps.slice(0,i).some(x=>['opt','optfreq'].includes(x.task))){
        const d=Molecule.distance(...m.atoms);check(d>=.3&&d<=5,'Use H₂ at 0.3–5 Å.');
      }
      if(['opt','freq','optfreq'].includes(task))check(m.atoms.length>=2,'Select at least two atoms.');
      if(step.basisSet){
        const ao=m.atoms.reduce((v,a)=>{const z=Molecule.elements.indexOf(a.el),minimal=step.basisSet==='sto-3g';return v+(z<=2?(minimal?1:2):z<=10?(minimal?5:9):(minimal?9:13))},0);
        const limit=globalThis.AetherSCFRules?.basisLimit(step.method,task)??(task==='sqd'||step.method==='lda'?24:64);
        check(ao<=limit,'Step '+(i+1)+' needs '+ao+' basis functions. Limit · '+limit);
        check((n+multiplicity-1)/2<=ao,'Not enough basis functions for this many electrons.');
        if(task==='sqd')check(ao>n/2&&(s.occupied||0)+(s.virtual||0)<=6,'SQD requires a virtual orbital and at most six active orbitals.');
      }
      if(['vqe','photo','sqd'].includes(task))check(multiplicity===1,'Select a closed-shell singlet.');
      if(['opt','optfreq','freq','bomd'].includes(task))check(m.atoms.length<=12,'This workflow limits numerical derivatives to 12 atoms.');
      range('maxSteps',40,1,100);
      if(task!=='vqe'||s.shots!==undefined){
        range('shots',4096,2,100000);range('seed',123,0,2147483647);
        range('steps',task==='vqe'?20:task==='md'?500:10,1,task==='md'?20000:100);
      }else check(s.seed==null&&s.steps==null,'Set shots for a finite-shot VQE.');
      range('repeats',4,1,16);range('occupied',0,0,5);range('virtual',0,0,5);
      choice('spin','singlet',['singlet','triplet','both']);range('roots',3,1,50);
      choice('field','network',['network','water','argon']);range('dt',.2,.001,1,false);range('temperature',298.15,0,3000,false);
      return step;
    });
    const xyz=Molecule.toXYZ({name:Molecule.formula(m.atoms),atoms:m.atoms});
    return {format,xyz,charge,multiplicity,steps};
  }
  function run(input,emit=()=>{},keepOrbitals){
    const plan=prepare(input),{charge,multiplicity}=plan;
    const molecule=Molecule.parseXYZ(plan.xyz),rows=[],started=new Date().toISOString();
    let atoms=molecule.atoms;
    const single=Chem.singlePoints();
    for(const [index,s] of plan.steps.entries()){
      const task=s.task,step=index+1,start=performance.now(),row={step,task,inputAtoms:atoms,ok:true};
      const send=detail=>emit({step,total:plan.steps.length,task,detail});
      send('');
      try{
        const args={...s,atoms,charge,multiplicity};
        if(task==='sp'){
          const r=single(args,p=>send('SCF '+p.iteration));
          keepOrbitals?.(step,r);
          Object.assign(row,{energyHa:r.energy,iterations:r.iterations,converged:r.converged,dipoleDebye:r.dipoleDebye,diagnostics:r.diagnostics,scfHa:r.energies});
        }else if(task==='scan'){
          const [i,j]=s.pair.map(k=>k-1),d=Molecule.distance(atoms[i],atoms[j]);
          row.points=[];
          for(let k=0;k<s.points;k++){
            const distance=s.start+(s.end-s.start)*k/(s.points-1);
            const moved=atoms.map(a=>({...a}));
            for(const q of ['x','y','z'])moved[j][q]=atoms[i][q]+(atoms[j][q]-atoms[i][q])*distance/d;
            send((k+1)+' / '+s.points);
            const r=Chem.run({...args,atoms:moved});
            row.points.push({distance,energyHa:r.energy,iterations:r.iterations});
          }
        }else if(['opt','optfreq','freq'].includes(task)){
          const r=Dynamics.run(args,p=>send(String(p.evaluations||'')));
          Object.assign(row,{converged:r.converged,energyHa:r.energy,finalAtoms:r.atoms,frequenciesCm:r.frequencies,thermo:r.thermo,stationary:r.stationary,warnings:r.warnings});
          // Retain the three local H₂O mode vectors with the report for the water lesson.
          if(r.modes?.length===3 && r.atoms.map(a=>a.el).sort().join(',')==='H,H,O')
            row.waterModes=r.modes.map(({frequency,intensity,displacements})=>({frequency,intensity,displacements:Array.from(displacements)}));
          check(r.converged!==false,'Geometry optimization failed to converge. Subsequent steps were skipped.');
          if(task!=='freq')atoms=r.atoms;
        }else if(task==='sqd'){
          const r=SQD.run(args);
          Object.assign(row,{energyHa:r.energy,exactHa:r.exactEnergy,meanHa:r.meanEnergy,sdHa:r.standardDeviation,space:r.space,settings:r.settings,batches:r.runs.map(x=>({energyHa:x.energy,dimension:x.dimension,counts:x.counts}))});
        }else if(task==='vqe'){
          const distance=Molecule.distance(...atoms);
          const r=s.shots?SQD.shotVQE({...s,distance}):Quantum.run(distance);
          Object.assign(row,{distance,energyHa:r.energy,exactHa:r.exactEnergy,theta:r.theta,standardErrorHa:r.standardError,totalShots:r.totalShots,counts:r.counts,history:r.history||r.energies});
        }else if(task==='photo'){
          const r=Excited.run({...args,task:'vertical'});
          Object.assign(row,{groundHa:r.groundEnergy,warnings:r.warnings,states:r.states.map(({label,energyEV,wavelengthNm,oscillatorStrength})=>({label,energyEV,wavelengthNm,oscillatorStrength}))});
        }else{
          const r=MD.run({...args,mode:task,thermostat:'nve',stride:Math.max(1,Math.ceil(s.steps/300)),forceField:task==='md'?MD.field(atoms,s.field):null},p=>send(p.step+' / '+s.steps));
          Object.assign(row,{averageK:r.averageTemperature,driftKJmol:r.maxEnergyError,finalAtoms:r.frames.at(-1).atoms,series:r.frames.map(({time,total,temperature})=>({time,total,temperature}))});
        }
      }catch(e){row.ok=false;row.error=String(e.message).slice(0,600)}
      row.elapsedMs=Math.round(performance.now()-start);
      rows.push(row);
      if(!row.ok)break;
    }
    return {format:'aether.study.v1',software:'Aether '+globalThis.AetherCitation.version,started,formula:molecule.name,plan,rows,complete:rows.length===plan.steps.length&&rows.every(r=>r.ok)};
  }
  function title(s){
    const detail=[s.task==='photo'?'CIS':s.task.toUpperCase(),s.method?.toUpperCase(),s.basisSet?.toUpperCase(),s.frozenCore?'FC':'',s.shots?s.shots+' shots':'',s.field];
    if(s.task==='scan')detail.push('r('+s.pair.join(',')+') · '+s.start+'–'+s.end+' Å × '+s.points);
    if(s.task==='vqe')detail.push('H₂ / STO-3G');
    if(s.task==='md'||s.task==='bomd')detail.push(s.steps+' × '+s.dt+' fs');
    return detail.filter(Boolean).join(' · ');
  }
  function results(r){
    const list=[];
    if(!r.ok)return [['error',r.error,'']];
    if(r.energyHa!=null)list.push(['energy',r.energyHa,'Ha']);
    if(r.dipoleDebye!=null)list.push(['dipole',r.dipoleDebye,'D']);
    if(r.standardErrorHa!=null)list.push(['standard error',r.standardErrorHa,'Ha']);
    if(r.exactHa!=null)list.push(['exact in model',r.exactHa,'Ha']);
    if(r.sdHa!=null)list.push(['batch SD',r.sdHa,'Ha']);
    for(const [i,f] of (r.frequenciesCm||[]).entries())list.push(['mode '+(i+1),f,'cm⁻¹']);
    for(const x of r.states||[])list.push([x.label,x.energyEV,'eV'],[x.label+' oscillator strength',x.oscillatorStrength,'1']);
    if(r.points)for(const p of r.points)list.push([p.distance.toFixed(5)+' Å',p.energyHa,'Ha']);
    if(r.averageK!=null)list.push(['mean temperature',r.averageK,'K'],['max energy error',r.driftKJmol,'kJ mol⁻¹']);
    return list;
  }
  globalThis.Research=Object.freeze({format,example,parse,prepare,run,title,results});
})();
