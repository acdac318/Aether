// Offline routing and conservative capacity checks. Never contact a site.
;(()=>{
  'use strict';
  const valid=(x,msg)=>{if(!x)throw Error(msg)};
  const fmt='aether.dispatch.v1',elements=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const basisCount={'sto-3g':[1,5,9],'6-31g':[2,9,13],'cc-pvdz':[5,14,18]};
  const engines=['nwchem','pyscf','gpu4pyscf','qpu'],methods=['rhf','pbe0','b3lyp'];
  const adapters=['stdlib','qiskit','pennylane','cirq','ibm'];
  const schedulers=['slurm','pbs','lsf'];
  const defaults=Object.freeze({cores:32,gpus:1,nodes:2,memoryGiB:64,diskGiB:16,minutes:120,cost:0,shots:65536});
  function number(v,name,lo=0,hi=1e8,int=false){
    valid(Number.isFinite(v)&&(!int||Number.isSafeInteger(v))&&v>=lo&&v<=hi,'Invalid '+name+' ('+lo+'–'+hi+')');
    return v;
  }
  const integer=(v,name,lo=1,hi=65536)=>number(v,name,lo,hi,true);
  function plain(o,keys,label){
    valid(o&&typeof o==='object'&&!Array.isArray(o)&&Object.getPrototypeOf(o)===Object.prototype&&
      Object.keys(o).every(k=>keys.includes(k)),'Unexpected field in '+label);
  }
  const label=(s,what)=>{
    valid(typeof s==='string'&&/^[a-zA-Z0-9][a-zA-Z0-9_.-]{0,47}$/.test(s),'Invalid '+what);
    return s;
  };
  function limitSpec(raw={}){
    plain(raw,Object.keys(defaults),'limits');
    const caps={...defaults,...raw};
    for(const k of ['cores','nodes','memoryGiB','diskGiB','minutes'])integer(caps[k],k,1,k==='minutes'?1440:1048576);
    integer(caps.gpus,'gpus',0,128);integer(caps.shots,'shots',0,1e7);number(caps.cost,'cost');
    return caps;
  }
  function molecule(m,basis){
    valid(m&&Array.isArray(m.atoms)&&m.atoms.length>=1&&m.atoms.length<=256,'1–256 atoms');
    const charge=integer(m.charge===undefined?0:m.charge,'charge',-256,256);
    let electrons=-charge,ao=0;
    const atoms=[];
    for(const {el,x,y,z} of m.atoms){
      const n=elements.indexOf(el);
      valid(n>0&&[x,y,z].every(v=>Number.isFinite(v)&&Math.abs(v)<=10000),'H–Ar · finite Cartesian coordinates in Å');
      valid(atoms.every(a=>Math.hypot(x-a.x,y-a.y,z-a.z)>=.1),'Atoms closer than 0.1 Å');
      atoms.push({el,x,y,z});electrons+=n;ao+=basisCount[basis][n<=2?0:n<=10?1:2];
    }
    valid(electrons>0&&electrons<=2*ao&&electrons%2===0&&(m.multiplicity===undefined||m.multiplicity===1),'Closed-shell singlet required');
    return {atoms,charge,ao,electrons};
  }
  function site(raw){
    plain(raw,['name','scheduler','nodes','coresPerNode','memoryGiB','diskGiB','gpusPerNode','freeCores','freeGPUs','waitMinutes',
      'cpuPrice','gpuPrice','queue','cpuUsage','gpuUsage','referenceSeconds','billingMinutes','fixedCost','tools','observedAt','gpuMemoryGiB'],'site');
    valid(schedulers.includes(raw.scheduler),'Use slurm, pbs or lsf');
    const s={name:label(raw.name,'site'),scheduler:raw.scheduler,nodes:integer(raw.nodes,'nodes',1,512),
      coresPerNode:integer(raw.coresPerNode,'coresPerNode',1,1024),memoryGiB:number(raw.memoryGiB,'memoryGiB',.1,1e6),
      diskGiB:number(raw.diskGiB,'diskGiB',0,1e8),gpusPerNode:integer(raw.gpusPerNode??0,'gpusPerNode',0,128),
      queue:raw.queue===undefined||raw.queue===''?'':label(raw.queue,'queue')};
    s.freeCores=integer(raw.freeCores,'freeCores',0,s.nodes*s.coresPerNode);
    s.freeGPUs=integer(raw.freeGPUs??0,'freeGPUs',0,s.nodes*s.gpusPerNode);
    s.waitMinutes=number(raw.waitMinutes,'waitMinutes',0,1e6);
    for(const k of ['cpuPrice','gpuPrice'])s[k]=raw[k]==null?null:number(raw[k],k);
    for(const k of ['cpuUsage','gpuUsage'])s[k]=number(raw[k]??0,k,0,100);
    s.gpuMemoryGiB=number(raw.gpuMemoryGiB??0,'gpuMemoryGiB',0,1024);
    s.billingMinutes=integer(raw.billingMinutes??1,'billingMinutes',1,1440);
    s.fixedCost=number(raw.fixedCost??0,'fixedCost');
    if(raw.referenceSeconds!==undefined)s.referenceSeconds=number(raw.referenceSeconds,'referenceSeconds',.001,1e7);
    if(raw.tools!==undefined){
      plain(raw.tools,['python','nwchem','mpirun','pyscf','gpu4pyscf','cupy','scheduler','rsync'],'tools');
      valid(Object.values(raw.tools).every(x=>typeof x==='boolean'),'Invalid tool inventory');
      s.tools={...raw.tools};
    }
    if(raw.observedAt!==undefined)s.observedAt=number(raw.observedAt,'observedAt',1,1e11);
    return s;
  }
  function recommend(s,p){
    const {limits:l,engine,method,ao,electrons,nodes}=p,gpus=engine==='gpu4pyscf'?1:0;
    const reasons=[],warnings=[];
    const block=(condition,msg)=>{if(condition)reasons.push(msg)};
    block(nodes>s.nodes||nodes>l.nodes,'Node limit');
    block(nodes>1&&engine!=='nwchem','Only NWChem MPI splits one calculation across nodes');
    block(gpus>l.gpus||gpus>s.gpusPerNode||gpus>s.freeGPUs||gpus&&s.gpuUsage>=95,'GPU unavailable or at limit');
    if(!s.tools)warnings.push('Environment not probed');
    else for(const k of ['python','scheduler',...(engine==='nwchem'?['nwchem',...(s.scheduler==='slurm'?[]:['mpirun'])]:
      ['pyscf',...(gpus?['gpu4pyscf','cupy']:[])])])block(s.tools[k]!==true,'Missing '+k);
    if(s.observedAt&&Math.abs(Date.now()/1000-s.observedAt)>3600)warnings.push('Snapshot older than one hour or clock mismatch');
    const avail=Math.min(s.freeCores,Math.floor(s.coresPerNode*s.nodes*(100-s.cpuUsage)/100),l.cores,s.coresPerNode*nodes);
    const maxPerNode=Math.floor(avail/nodes);
    block(maxPerNode<1,'Not enough idle CPUs for the requested nodes');
    const target=Math.max(1,Math.min(128,2**Math.ceil(Math.log2(Math.max(1,ao/20)))));
    const perNode=Math.max(1,Math.min(maxPerNode,Math.ceil(target/nodes),gpus?4:128));
    const cores=nodes*perNode,mpi=engine==='nwchem',ranks=mpi?cores:1;
    const rankMemoryGiB=Math.max(1,Math.ceil(.55+8*(70*ao**2+Math.min(ao**4/8,ao**3*6)/ranks)/2**30));
    const memoryPerNode=rankMemoryGiB*(mpi?perNode:1),memoryGiB=memoryPerNode*nodes;
    const diskGiB=Math.max(1,Math.ceil(.25+8*ao**3*7/2**30));
    const deviceGiB=gpus?Math.ceil(1.5+8*(45*ao**2+ao**3*4)/2**30):0;
    block(memoryPerNode>s.memoryGiB||memoryGiB>l.memoryGiB,'Host RAM estimate exceeds limit');
    block(diskGiB>s.diskGiB||diskGiB>l.diskGiB,'Scratch estimate exceeds limit');
    block(deviceGiB>s.gpuMemoryGiB,'GPU memory unknown or insufficient');
    const reference=s.referenceSeconds??60;
    if(!s.referenceSeconds)warnings.push('Uncalibrated reference: 60 seconds at 100 AO, RHF, 1 CPU');
    const scale=(method==='rhf'?1:2.4)*(ao/100)**3.5*Math.max(.5,Math.min(2,electrons/ao));
    const seconds=5+reference*scale*(.12+.88/cores)+(nodes-1)*4;
    const minutes=Math.max(2,Math.ceil(seconds*3/60));
    const chargedMinutes=Math.ceil(minutes/s.billingMinutes)*s.billingMinutes;
    const priceKnown=s.cpuPrice!==null&&(!gpus||s.gpuPrice!==null);
    const reservedCost=priceKnown?s.fixedCost+(s.cpuPrice*cores+(s.gpuPrice??0)*gpus)*chargedMinutes/60:null;
    block(!priceKnown,'Unknown CPU/GPU rate');
    block(reservedCost!==null&&reservedCost>l.cost,'Cost ceiling exceeded');
    block(minutes+s.waitMinutes>l.minutes,'Queue wait plus reservation exceeds time limit');
    return {site:s,nodes,cores,perNode,ranks,gpus,memoryPerNode,rankMemoryGiB,memoryGiB,diskGiB,deviceGiB,
      minutes,seconds,chargedMinutes,reservedCost,expectedFinishMinutes:s.waitMinutes+seconds/60,
      accepted:reasons.length===0,reasons,warnings};
  }
  function plan(m,o={}){
    plain(o,['method','basis','engine','nodes','sites','limits','shots','steps','adapter','seed','priority'],'options');
    const {engine='nwchem',basis='sto-3g',method='rhf',nodes=1,sites=[],priority='time'}=o;
    valid(engines.includes(engine)&&Object.hasOwn(basisCount,basis)&&methods.includes(method)&&['time','cost'].includes(priority),'Unsupported engine, method, priority or basis');
    const p={format:fmt,engine,method,basis,...molecule(m,basis),nodes:integer(nodes,'nodes',1,512),limits:limitSpec(o.limits),priority};
    if(engine==='qpu'){
      const {shots=1024,steps=4,adapter='stdlib',seed=42}=o;
      valid(method==='rhf'&&basis==='sto-3g'&&nodes===1&&p.atoms.length===2&&p.atoms.every(a=>a.el==='H')&&p.charge===0,
        'Use neutral H₂ · STO-3G · one qubit');
      valid(adapters.includes(adapter),'Unknown quantum adapter');
      integer(shots,'shots',2,8192);integer(steps,'steps',0,30);integer(seed,'seed',0,2147483647);
      const [a,b]=p.atoms,distance=Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);
      const model=Quantum.run(distance),totalShots=(2+4*steps)*shots;
      const reasons=[];
      if(totalShots>p.limits.shots)reasons.push('Total shot limit exceeded');
      if(adapter==='ibm'&&steps>0)reasons.push('Hardware handoff allows only one X/Z pair · set steps to 0');
      const estimates={shots,steps,totalShots,distance,seed,adapter,theta:model.theta,hamiltonian:model.hamiltonian,
        exactEnergy:model.exactEnergy,hardware:adapter==='ibm'};
      return {...p,sites:[],selected:null,estimates,reasons,accepted:!reasons.length};
    }
    valid(Array.isArray(sites)&&sites.length<=64,'Supply up to 64 sites');
    const rows=sites.map(x=>recommend(site(x),p));
    valid(new Set(rows.map(x=>x.site.name)).size===rows.length,'Site names must be unique');
    const order=priority==='cost'?['reservedCost','expectedFinishMinutes']:['expectedFinishMinutes','reservedCost'];
    const selected=rows.filter(r=>r.accepted).sort((a,b)=>a[order[0]]-b[order[0]]||a[order[1]]-b[order[1]]||a.site.name.localeCompare(b.site.name))[0]||null;
    return {...p,sites:rows,selected,estimates:selected,reasons:selected?[]:rows.length?rows.flatMap(r=>r.reasons.map(x=>r.site.name+': '+x)):['Add at least one site'],accepted:!!selected};
  }
  function nwchem(p){
    const s=p.selected;
    return ['start aether','echo','memory total '+Math.floor(640*s.rankMemoryGiB)+' mb','charge '+p.charge,
      'geometry units angstrom noautoz noautosym nocenter',
      ...p.atoms.map(({el,x,y,z})=>'  '+[el,x,y,z].join(' ')),'end','basis spherical','  * library '+p.basis,'end',
      ...(p.method==='rhf'?['scf','  rhf','  singlet','  thresh 1e-8','  maxiter 100','end','task scf energy']:
        ['dft','  xc '+p.method,'  iterations 100','  convergence energy 1e-8','end','task dft energy']),''].join('\n');
  }
  function scheduler(p){
    const {site:s,minutes,nodes,perNode,ranks,cores,memoryPerNode,gpus}=p.selected;
    const mpi=p.engine==='nwchem',clock=[Math.floor(minutes/60),minutes%60].map(x=>('0'+x).slice(-2)).join(':');
    const queue=(a)=>s.queue?[a+s.queue]:[];
    const flags=s.scheduler==='slurm'?[
      '#SBATCH --job-name=aether','#SBATCH --output=dispatch-staging.log','#SBATCH --nodes='+nodes,'#SBATCH --ntasks='+ranks,
      '#SBATCH --ntasks-per-node='+(mpi?perNode:1),'#SBATCH --cpus-per-task='+(mpi?1:cores),
      '#SBATCH --mem='+memoryPerNode+'G','#SBATCH --time='+clock+':00',
      ...(gpus?['#SBATCH --gpus-per-task=1']:[]),...queue('#SBATCH --partition=')]:
      s.scheduler==='pbs'?['#PBS -N aether','#PBS -o dispatch-staging.log','#PBS -j oe','#PBS -l select='+nodes+':ncpus='+perNode+':mpiprocs='+(mpi?perNode:1)+
        ':ompthreads='+(mpi?1:cores)+':mem='+memoryPerNode+'gb'+(gpus?':ngpus=1':''),
        '#PBS -l place=scatter','#PBS -l walltime='+clock+':00',...queue('#PBS -q ')]:
      ['#BSUB -J aether','#BSUB -o dispatch-staging.log','#BSUB -n '+cores,'#BSUB -W '+clock,
        '#BSUB -R "span[ptile='+perNode+'] rusage[mem='+Math.ceil(memoryPerNode*1024/perNode)+']"',
        ...(gpus?['#BSUB -gpu "num=1"']:[]),...queue('#BSUB -q ')];
    return ['#!/bin/sh',...flags,'','set -eu','umask 077',...(s.scheduler==='pbs'?['cd "$PBS_O_WORKDIR"']:[]),
      'export OMP_NUM_THREADS='+(mpi?1:cores),'export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1',
      'exec python3 -I -B dispatch.py run --confirm',''].join('\n');
  }
  function fixedFiles(){
    const files=typeof dispatchFiles!=='undefined'?dispatchFiles:globalThis.dispatchFiles;
    valid(files,'Missing packaged helper files');
    return files;
  }
  function result(input){
    const r=typeof input==='string'?JSON.parse(input):input;
    valid(r&&Number.isFinite(r.energy)&&Math.abs(r.energy)<1e8&&r.energyUnit==='Ha','Invalid result or energy unit');
    if(r.format==='aether.quantum-result.v1'){
      valid(adapters.includes(r.adapter)&&r.simulation===(r.adapter!=='ibm')&&Number.isFinite(r.theta),'Unexpected quantum adapter');
      const model=Quantum.run(r.distance),measure=Quantum.fromCounts(model,r.counts);
      const used=measure.shots.x+measure.shots.z;
      valid(measure.shots.x===measure.shots.z&&measure.shots.x<=8192&&
        Math.abs(measure.energy-r.energy)<1e-9&&Math.abs(measure.standardError-r.standardError)<1e-9,'Energy and measurements disagree');
      const steps=r.history?.length??0;
      valid(Number.isInteger(steps)&&steps>=0&&steps<=30&&r.totalShots===(1+2*steps)*used&&
        (r.simulation||steps===0),'Invalid shot budget');
      return {adapter:r.adapter,simulation:r.simulation,energy:r.energy,standardError:measure.standardError,
        shots:r.totalShots,distance:r.distance,exactEnergy:model.exactEnergy,theta:r.theta};
    }
    valid(r.format==='aether.dispatch-result.v1'&&engines.slice(0,3).includes(r.engine)&&methods.includes(r.method)&&
      Object.hasOwn(basisCount,r.basis)&&Array.isArray(r.resources)&&r.resources.length>0&&r.resources.length<=65536&&
      r.resources.every((w,i)=>w.rank===i&&w.exit===0&&Number.isFinite(w.seconds)&&w.seconds>=0&&
        Number.isSafeInteger(w.peakBytes)&&w.peakBytes>=0),'Invalid dispatch report');
    return {site:label(r.site,'site'),engine:r.engine,method:r.method,basis:r.basis,energy:r.energy,
      ranks:r.resources.length,seconds:r.resources.reduce((s,w)=>Math.max(s,w.seconds),0),
      peakGiBPerRank:r.resources.reduce((s,w)=>Math.max(s,w.peakBytes),0)/2**30};
  }
  function script(m,o={}){
    const p=plan(m,o);
    valid(p.accepted,p.reasons.join(' · '));valid(p.engine!=='qpu','Use bundle for the quantum adapter');
    return scheduler(p);
  }
  function bundle(m,o={}){
    const p=plan(m,o);
    valid(p.accepted,p.reasons.join(' · '));
    const files=fixedFiles();
    const base={...p};delete base.sites;delete base.estimates;delete base.reasons;
    if(p.engine==='qpu'){
      valid(typeof files['quantum_adapter.py']==='string','Missing quantum adapter');
      const q=Quantum.run(p.estimates.distance);
      return {'quantum_adapter.py':files['quantum_adapter.py'],'quantum.json':JSON.stringify({format:p.format,limits:p.limits,...p.estimates},null,2),
        'x.qasm':q.qasm.x,'z.qasm':q.qasm.z,'README.txt':'One-qubit H2 VQE · local simulator by default\npython3 -I -B quantum_adapter.py\nSet steps=0 to measure the exported ideal angle. The IBM template requires separate authorization, verified Open Plan and explicit limits. No credentials included.\n'};
    }
    valid(typeof files['dispatch.py']==='string','Missing dispatcher');
    return {'dispatch.py':files['dispatch.py'],'job.json':JSON.stringify(base,null,2),'submit.sh':scheduler(p),
      ...(p.engine==='nwchem'?{'job.nw':nwchem(p)}:{}),
      'README.txt':'Review resources, site pricing, modules and account. One new private shared directory per calculation.\n'+
        'Check the plan locally: python3 -I -B dispatch.py check\n'+
        'Only after authorization, submit through the site: '+({slurm:'sbatch submit.sh',pbs:'qsub submit.sh',lsf:'bsub < submit.sh'})[p.selected.site.scheduler]+
        '\nProgress: python3 -I -B dispatch.py progress\nNo automatic submission or transfer.\n'};
  }
  globalThis.Dispatch=Object.freeze({plan,bundle,script,site,result,defaults,engines,adapters,schedulers});
})();
