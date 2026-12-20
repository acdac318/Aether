;(()=>{
  'use strict';
  const ready=()=>!!globalThis.studyAPI?.ready();
  async function run(molecule,kind,options={}){
    if(!ready())throw Error('Connect the local Aether desktop session to run PySCF.');
    const {method='rhf',basis='sto-3g',optimize=kind==='IR',cores=1,memoryMB=512,maxSeconds=600}=options;
    const {name='',charge=0,multiplicity=1,atoms}=molecule;
    return studyAPI.call('theorySpectrum',{job:{name,kind,method,basis,charge,multiplicity,optimize,
      cores,memoryMB,maxSeconds,atoms:atoms.map(({el,x,y,z})=>({el,x,y,z}))}});
  }
  async function reference(options={}){
    // Si(CH3)4. Stagger each methyl group about its tetrahedral Si-C axis before relaxation.
    const atoms=[{el:'Si',x:0,y:0,z:0}];
    for(const a of [1,-1])for(const b of [1,-1]){
      const u=[a,b,a*b].map(x=>x/Math.sqrt(3)),v=[b/Math.sqrt(2),-a/Math.sqrt(2),0];
      const w=[-u[2]*v[1],u[2]*v[0],u[0]*v[1]-u[1]*v[0]];
      const c=u.map(x=>1.87*x);
      atoms.push({el:'C',x:c[0],y:c[1],z:c[2]});
      for(let j=0;j<3;j++){
        const angle=2*j*Math.PI/3+Math.PI/6;
        const [x,y,z]=u.map((t,i)=>c[i]+1.09*(t+Math.sqrt(8)*(v[i]*Math.cos(angle)+w[i]*Math.sin(angle)))/3);
        atoms.push({el:'H',x,y,z});
      }
    }
    const result=await run({name:'TMS',atoms},'NMR',{...options,optimize:true});
    const mean=el=>{const group=result.shieldings.filter(s=>s.el===el);return group.reduce((a,b)=>a+b.sigma,0)/group.length};
    return {H:mean('H'),C:mean('C'),method:result.method,optimized:result.optimized};
  }
  globalThis.ExperimentalTheory=Object.freeze({ready,run,reference});
  function intercept(e,list){
    const files=Array.from(list||[]);
    if(!files.some(f=>/\.(?:jdx|dx|jcamp|mgf|msp|mzml|fid)$|^(?:fid|acqus|1r|2rr|procs|proc2s)$/i.test(f.name)))return;
    e.stopImmediatePropagation();e.preventDefault();
    document.body.classList.remove('dropping');
    if(e.type==='change')e.target.value='';
    Promise.resolve().then(()=>globalThis.openExperimentFiles(files)).catch(err=>notify(err.message));
  }
  window.addEventListener('drop',e=>intercept(e,e.dataTransfer?.files),true);
  window.addEventListener('change',e=>{if(e.target.id==='file')intercept(e,e.target.files)},true);
})();
