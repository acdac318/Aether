'use strict';
// Declarative plans are self-contained. Never resolve a link against saved user data.
;(()=>{
  const samples={H2:'Hydrogen',H2O:'Water',NH3:'Ammonia',N2:'Nitrogen',CH4:'Methane',C2H4:'Ethylene',HF:'Hydrogen fluoride',CH2O:'Formaldehyde',CO2:'Carbon dioxide',CH3OH:'Methanol',CH3CH2OH:'Ethanol',C6H6:'Benzene'};
  const check=(v,msg)=>{if(!v)throw Error(msg)};
  const publicBase='https://acdac318.github.io/Aether/Aether.html';
  function explicit(input){
    check(input?.xyz||input?.sample,'Specify explicit XYZ coordinates in Å or a sample.');
    check(Number.isInteger(input.charge)&&Number.isInteger(input.multiplicity),'Specify charge and multiplicity.');
    const plan=Research.prepare(input);
    check(Molecule.parseXYZ(plan.xyz).atoms.every(a=>Molecule.elements.indexOf(a.el)>=0&&Molecule.elements.indexOf(a.el)<=18),'Use elements H through Ar for browser plan links.');
    check(!plan.steps.some(s=>s.tuning?.iterationRules),'Custom iteration rules require a local plan file.');
    return plan;
  }
  function link(input,base=publicBase){
    const plan=explicit(input);
    const data=encodeURIComponent(JSON.stringify(input)).replace(/[!'()*]/g,c=>'%'+c.charCodeAt(0).toString(16));
    check(data.length<=60000,'Use a plan file for long URLs.');
    return base+'#run=plan/'+data;
  }
  function parse(input){
    if(typeof input==='string'&&input.startsWith('plan/')){
      const plan=explicit(Research.parse(input.slice(5)));
      const atoms=Molecule.parseXYZ(plan.xyz).atoms;
      const auto=atoms.length<=12&&plan.steps.length===1&&plan.steps[0].task==='sp'&&plan.steps[0].tuning.maxIterations<=100;
      return {type:'local',plan,source:Molecule.formula(atoms)+' · XYZ · Å',auto,code:'plan'};
    }
    check(typeof input==='string'&&input.length<=420&&/^[a-zA-Z0-9._~:/-]+$/.test(input),'Invalid run link.');
    const [target,...parts]=input.split('/');
    check(parts.length&&parts.length<=12&&parts.every(Boolean),'Use 1–12 local steps.');
    if(['bulk','slab','interface'].includes(target)){
      check(parts.length===(target==='interface'?2:1)&&parts.every(k=>Object.hasOwn(Materials.presets,k)),'Unknown material preset.');
      return {type:'materials',options:{mode:target,preset:parts[0],...(parts[1]?{film:parts[1]}:{})}};
    }
    if(target==='protein'&&parts.join('/')==='demo')return {type:'protein'};
    let m,source;
    if(Object.hasOwn(samples,target)){
      m=Molecule.library.find(x=>x.name===samples[target]);
      source=m.name+' · bundled geometry';
    }else{
      const syntax=/^([A-Za-z0-9]{1,48})(?:~(\d+))?$/.exec(target);
      check(syntax,'Specify a molecular formula or sample code.');
      const text=syntax[1],isomer=Number(syntax[2]||0);
      m=Formula.build({text,isomer});
      check(m.candidates.length<=1||syntax[2]!==undefined,'Specify the isomer, for example C2H6O~0 or C2H6O~1.');
      source=m.name+' · approximate starting geometry · '+target;
    }
    check(m&&m.atoms.length<=24,'Link calculations support up to 24 atoms.');
    const steps=[];
    for(const word of parts){
      const [key,...a]=word.toLowerCase().split(':');
      if(['rhf','mp2','scs-mp2','uhf','rohf','lda'].includes(key)){
        check(a.length<=1,'Use method or method:basis.');
        steps.push({task:'sp',method:key,...(a.length?{basisSet:a[0]}:{})});
      }else if(key==='scan'){
        check(a.length===5&&a.every(x=>/^\d*\.?\d+$/.test(x)),'Use scan:i:j:start:end:points');
        steps.push({task:'scan',pair:[+a[0],+a[1]],start:+a[2],end:+a[3],points:+a[4]});
      }else if(key==='curve'){
        check(target==='H2'&&!a.length&&parts.length===1,'Use H2/curve for the benchmark.');
        steps.push({task:'scan',pair:[1,2],start:.5,end:1.55,points:22},{task:'sp',method:'rhf'},{task:'sp',method:'mp2'},{task:'vqe'},{task:'vqe',shots:4096,seed:123,steps:20},{task:'sqd',shots:4096,repeats:4,seed:123});
      }else if(key==='vqe'||key==='sqd'){
        check(a.length<=1&&(!a.length||/^\d+$/.test(a[0])),'Use an integer shot count.');
        steps.push({task:key,...(a.length?{shots:+a[0]}:{})});
      }else if(['opt','optfreq','freq','photo','md','bomd'].includes(key)){
        check(!a.length,'Unknown parameter.');
        steps.push({task:key,...(key==='md'?{field:target==='H2O'?'water':'network'}:{})});
      }else throw Error('Unsupported local step · '+key);
    }
    const plan=Research.prepare({format:Research.format,xyz:Molecule.toXYZ({name:m.name,atoms:m.atoms}),charge:m.charge||0,multiplicity:m.multiplicity||1,steps});
    let budget=0;
    for(const s of plan.steps){
      const ao=m.atoms.reduce((sum,p)=>{const z=Molecule.elements.indexOf(p.el),min=s.basisSet==='sto-3g';return sum+(z<=2?(min?1:2):z<=10?(min?5:9):(min?9:13))},0);
      const n=m.atoms.length;
      const weight={opt:n*40,optfreq:n*n*24,freq:n*n*18,scan:s.points,md:1,bomd:n*60,sqd:30,vqe:1,photo:4};
      budget+=(weight[s.task]||1)*Math.max(1,(ao/12)**3);
    }
    return {type:'local',plan,source,auto:budget<=900,code:input};
  }
  const base='http://127.0.0.1:4318/';
  const prompt=url=>[
    'For exact coordinates or custom conditions use '+url+'#run=plan/ followed by encodeURIComponent(JSON.stringify(plan)). Example plan: '+JSON.stringify({format:Research.format,xyz:'O 0 0 0\nH .757 0 .586\nH -.757 0 .586',charge:0,multiplicity:1,steps:[{task:'sp',method:'rhf',basisSet:'3-21g',tuning:{maxIterations:90}}]})+'. Use actual XYZ in angstrom, no secrets. Never substitute a sample for requested coordinates. For private data use a local plan file. Otherwise use the short form below.',
    'Answer my next calculation request with ONE Markdown link [Run in Aether]('+url+'#run=H2/curve). Replace H2/curve with the appropriate path below. No code, JSON, extra text or invented numbers. For unsupported requests explain what is missing instead.',
    'Use molecule/step/step with no spaces. Examples: H2/curve (22-point RHF curve + RHF, MP2, ideal and finite-shot VQE, SQD); H2O/optfreq/mp2; CH2O/photo; H2/scan:1:2:0.5:1.5:11; H2/vqe:4096/sqd:4096; C2H6O~1/rhf; H2O/md.',
    'Samples: '+Object.keys(samples).join(', ')+'. Other supported condensed formulas yield approximate geometry. Choose an explicit isomer when ambiguous, e.g. C2H6O~0 ethanol, C2H6O~1 dimethyl ether. Use plan/ for custom coordinates. No external jobs.',
    'Steps: rhf, uhf, rohf, mp2, scs-mp2, lda, rhf:3-21g, mp2:6-31g, opt, freq, optfreq, photo, md, bomd, sqd, vqe (H2 only), scan:i:j:start:end:points (1-based atoms, Å). Use small molecules. Only geometry optimizations change later coordinates.',
    'For materials use bulk/CsPbI3, slab/SrTiO3, interface/SrTiO3/LaAlO3 or similar supported presets for geometric modeling. Protein structure example: protein/demo. Do not promise electronic energies for those.',
    'My request: '
  ].join('\n');
  globalThis.QuickRun=Object.freeze({parse,prompt,base,samples,link,publicBase});
})();
