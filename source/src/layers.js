// Finite molecular systems. All public atom and bond numbers start at 1.
// Topology and link distances are explicit inputs, never inferred by plan().
;(()=>{
  'use strict';
  const check=(x,msg)=>{if(!x)throw Error(msg)};
  const arr=Array.isArray,finite=Number.isFinite,int=Number.isInteger;
  const keys=(obj,allowed)=>check(obj&&typeof obj==='object'&&!arr(obj)&&
    Object.keys(obj).every(k=>allowed.includes(k)),'Unexpected field in layer setup.');
  const edge=(a,b)=>Math.min(a,b)+'-'+Math.max(a,b);
  const canonical=x=>arr(x)?'['+x.map(canonical).join(',')+']':x&&typeof x==='object'?
    '{'+Object.keys(x).sort().map(k=>JSON.stringify(k)+':'+canonical(x[k])).join(',')+'}':JSON.stringify(x);
  const levelNames=['low','middle','high'];
  const methods=()=>Object.fromEntries(Object.entries(PySCFOptions.methods).filter(([m])=>
    !PySCFOptions.correlated.includes(m)&&m!=='ghf'));
  function boundaries(assignment,bonds){
    check(arr(assignment)&&assignment.length>1&&assignment.length<=512&&assignment.every(a=>levelNames.includes(a)),
      'Assign each atom to high, middle or low.');
    check(assignment.includes('high')&&assignment.includes('low'),'High and low regions must both contain atoms.');
    const rank=i=>levelNames.indexOf(assignment[i-1]), seen=new Set(),cuts=[];
    check(arr(bonds)&&bonds.length<=4096,'Specify all bonds as an array.');
    for(const p of bonds){
      check(arr(p)&&p.length===2&&p.every(i=>int(i)&&i>0&&i<=assignment.length)&&p[0]!==p[1],
        'Expected a pair of distinct 1-based atom numbers for each bond.');
      const [a,b]=p,key=edge(a,b);
      check(!seen.has(key),'Duplicate bond '+key);
      seen.add(key);
      if(rank(a)!==rank(b))cuts.push(rank(a)>rank(b)?[a,b]:[b,a]);
    }
    return cuts;
  }
  function region(input,id,links){
    const state=input.states[id];
    keys(state,['charge','multiplicity']);
    check(int(state.multiplicity)&&int(state.charge),'Specify charge and multiplicity for '+id+'.');
    const ids=input.assignment.flatMap((v,i)=>id==='all'||v==='high'||id==='middle'&&v==='middle'?[i+1]:[]);
    const atoms=ids.map(i=>input.atoms[i-1]);
    const local=i=>ids.indexOf(i)+1;
    const bonds=input.bonds.filter(([a,b])=>local(a)&&local(b)).map(([a,b])=>[local(a),local(b)]);
    const caps=[];
    for(const [a,b,d] of links){
      if(!local(a)||local(b))continue;
      const p=input.atoms[a-1],q=input.atoms[b-1];
      check(p.el!=='H'&&q.el!=='H','Keep each hydrogen with its bonded heavy atom.');
      const length=Math.hypot(q.x-p.x,q.y-p.y,q.z-p.z);
      check(finite(d)&&d>=.35&&d<length&&d<=3,'Set the H cap distance in Å shorter than cut bond '+a+'–'+b+'.');
      const h={el:'H'};
      for(const k of ['x','y','z'])h[k]=p[k]+(q[k]-p[k])*d/length;
      check(atoms.every(m=>Math.hypot(m.x-h.x,m.y-h.y,m.z-h.z)>=.35),'A hydrogen cap overlaps another atom.');
      atoms.push(h);
      caps.push({index:atoms.length,from:a,to:b,distance:d});
      bonds.push([local(a),atoms.length]);
    }
    const m=External.request({format:'aether.project.v1',name:'Layer '+id,...state,atoms});
    check(m.electrons>0,'Each region must contain electrons.');
    return {atoms:m.atoms,charge:m.charge,multiplicity:m.multiplicity,ids,bonds,caps};
  }
  function mechanical(model,field){
    keys(field,['charges','sigma','epsilon','bonds','angles']);
    const {atoms,bonds}=model;
    check(arr(field.bonds)&&arr(field.angles)&&arr(field.charges)&&field.charges.length===atoms.length&&
      field.charges.every(finite)&&Math.abs(field.charges.reduce((s,q)=>s+q,0)-model.charge)<1e-4,
      'MM charges must sum to the charge of the corresponding capped or full model.');
    const topology=new Set(bonds.map(([a,b])=>edge(a,b)));
    check(field.bonds.length===bonds.length,'Supply MM parameters for every model bond.');
    const seen=new Set();
    const terms=(rows,n)=>rows.map(p=>{
      check(arr(p)&&p.length===n+2&&p.every(finite)&&p.slice(0,n).every(i=>int(i)&&i>0&&i<=atoms.length)&&
        p[n+1]>0,'Check MM term indices and force constants.');
      const [a,b,c]=p,key=n===2?edge(a,b):b+':'+edge(a,c);
      check(topology.has(edge(a,b))&&(n===2||topology.has(edge(b,c)))&&!seen.has(key),'MM topology differs from model or contains duplicate terms.');
      seen.add(key);
      return [...p.slice(0,n).map(i=>i-1),...p.slice(n)];
    });
    const ff={...field,bonds:terms(field.bonds,2),angles:terms(field.angles,3)};
    check(ff.bonds.length||ff.charges.some(x=>x!==0)||ff.epsilon?.some(x=>x>0),'Empty MM potential.');
    const {potential,meta}=MD.evaluate({mode:'md',atoms,forceField:ff});
    check(finite(potential),'Non-finite MM energy.');
    return {energy:potential/MD.EH,kJmol:potential,componentsKJmol:meta};
  }
  function plan(data){
    keys(data,['format','atoms','assignment','bonds','links','states','levels','cores','memoryMB','forceFields']);
    check(!data.format||data.format==='aether.layers.v1','Unknown layer format.');
    const input=structuredClone(data);
    input.format='aether.layers.v1';
    check(arr(input.atoms)&&arr(input.assignment)&&input.atoms.length===input.assignment.length,'One layer per atom is required.');
    const cuts=boundaries(input.assignment,input.bonds);
    const middle=input.assignment.includes('middle'),ids=middle?['all','middle','high']:['all','high'];
    keys(input.states,ids);keys(input.levels,middle?levelNames:['low','high']);
    const {atoms}=External.request({format:'aether.project.v1',name:'Layer system',...input.states.all,atoms:input.atoms});
    input.atoms=atoms;
    check(arr(input.links)&&input.links.length===cuts.length&&input.links.every(l=>arr(l)&&l.length===3&&l.every(finite)),
      'Specify [inner, outer, H distance in Å] for every boundary bond.');
    const links=cuts.map(([a,b])=>{
      const link=input.links.find(([i,j])=>a===i&&b===j);
      check(link,'Missing or reversed H link '+a+' → '+b);
      return link;
    });
    const regions=Object.fromEntries(ids.map(k=>[k,region(input,k,links)]));
    const terms=[];
    const {cores=1,memoryMB=1024}=input;
    input.cores=cores;input.memoryMB=memoryMB;
    const mm=input.levels.low?.method==='mm';
    if(mm)keys(input.forceFields,['all',middle?'middle':'high']);
    else check(!input.forceFields,'Remove unused force fields.');
    function add(id,level,sign){
      const model=regions[id],setting=input.levels[level],key=id+'.'+level;
      const term={key,region:id,level,sign};
      if(mm&&level==='low'){
        keys(setting,['method']);
        term.mm=mechanical(model,input.forceFields[id]);
      }else{
        keys(setting,['method','basis','grid','ecp']);
        check(Object.hasOwn(methods(),setting.method),'Select an HF or DFT method for '+level+'.');
        const {charge,multiplicity,atoms}=model;
        const {format,...spec}=PySCFOptions.calculation({format:'aether.pyscf.v1',name:'Layer '+key,
          engine:'pyscf',method:setting.method,basis:setting.basis,task:'sp',cores,memoryMB,
          charge,multiplicity,atoms,pyscf:{grid:setting.grid??3,ecp:setting.ecp??'none'}});
        term.spec=spec;
      }
      terms.push(term);
    }
    add('all','low',1);
    if(middle){add('middle','middle',1);add('middle','low',-1)}
    add('high','high',1);add('high',middle?'middle':'low',-1);
    return {format:'aether.layers.plan.v1',input,regions,terms};
  }
  function verify(term,raw){
    check(term?.spec,'Choose a PySCF layer term.');
    const result=External.readResult(raw);
    check(result.calculation&&result.converged===true&&raw.converged===true&&result.task==='sp'&&result.electronicSettings,
      'A converged PySCF result with a complete calculation record is required.');
    const {name,format,...job}=result.calculation;
    const {name:expected,...spec}=term.spec;
    check(canonical(job)===canonical(spec),'Wrong model, method, resources or settings for '+term.key);
    check(result.atoms.length===job.atoms.length&&job.atoms.every((p,i)=>p.el===result.atoms[i].el&&
      ['x','y','z'].every(k=>Math.abs(p[k]-result.atoms[i][k])<1e-7)),'Layer geometry changed.');
    const settings=result.electronicSettings;
    const ref=job.method==='rhf'?'RHF':job.method==='uhf'?'UHF':job.method==='rohf'?'ROHF':job.multiplicity===1?'RKS':'UKS';
    check(settings.basis===job.basis&&settings.reference===ref&&settings.integrals==='conventional'&&
      settings.xc===(ref.endsWith('KS')?job.method.toUpperCase():null),'Electronic settings differ from the plan.');
    return result;
  }
  function combine(input,results){
    const p=plan(input);
    keys(results,p.terms.filter(t=>t.spec).map(t=>t.key));
    const terms=p.terms.map(term=>{
      const result=term.mm||verify(term,results[term.key]);
      return {...term,energy:result.energy,contribution:term.sign*result.energy};
    });
    const energy=terms.reduce((a,t)=>a+t.contribution,0);
    check(finite(energy),'Non-finite layer energy.');
    return {...p,format:'aether.layers.result.v1',energyUnit:'Ha',energy,terms};
  }
  // A small alkane with tetrahedral C–H directions for a reproducible setup.
  function example(three=false,mm=false){
    const atoms=[],assignment=[],bonds=[],links=[];
    const add=(el,x,y,z,layer)=>{atoms.push({el,x,y,z});assignment.push(layer);return atoms.length};
    const layer=three?'middle':'low';
    add('C',0,0,0,'high');add('C',1.54,0,0,layer);
    const cos=1/3,sin=Math.sqrt(8/9);
    bonds.push([1,2]);links.push([1,2,1.09]);
    if(three){
      add('C',1.54*(1+cos),1.54*sin,0,'low');
      bonds.push([2,3]);links.push([2,3,1.09]);
    }
    function hydrogen(i,x,y,z){
      const p=atoms[i-1];
      bonds.push([i,add('H',p.x+x*1.09,p.y+y*1.09,p.z+z*1.09,assignment[i-1])]);
    }
    for(let k=0;k<3;k++){
      const angle=k*Math.PI*2/3,y=sin*Math.cos(angle),z=sin*Math.sin(angle);
      hydrogen(1,-cos,-y,z);
      if(!three||k>0)hydrogen(2,cos,y,z);
      if(three)hydrogen(3,cos*cos-sin*y,sin*cos+cos*y,z);
    }
    const state={charge:0,multiplicity:1};
    const input={atoms,assignment,bonds,links,states:{all:state,high:state},levels:{
      low:{method:'rhf',basis:'sto-3g'},high:{method:'pbe0',basis:'6-31g'}},cores:1,memoryMB:1024};
    if(three){input.states.middle=state;input.levels.middle={method:'pbe',basis:'sto-3g'}}
    if(mm){
      const models=plan(input).regions;
      input.levels.low={method:'mm'};
      input.forceFields={};
      for(const key of ['all',three?'middle':'high']){
        const {atoms,bonds}=models[key],ff={charges:atoms.map(()=>0),epsilon:atoms.map(()=>0),sigma:atoms.map(()=>0),
          angles:[],bonds:bonds.map(([a,b])=>[a,b,atoms[b-1].el==='H'?1.10:1.52,3000])};
        for(let i=1;i<=atoms.length;i++){
          const neighbors=bonds.flatMap(([a,b])=>a===i?[b]:b===i?[a]:[]);
          for(const a of neighbors)for(const b of neighbors)if(a<b)ff.angles.push([a,i,b,109.47,300]);
        }
        input.forceFields[key]=ff;
      }
    }
    return input;
  }
  globalThis.Layers=Object.freeze({plan,combine,verify,example,boundaries,methods});
})();
