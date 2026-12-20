// Numerical scans used by kernel regression and numerical regression tests.
;(()=>{
'use strict';
const seq=(n,fn)=>Array.from({length:n},(_,i)=>fn(i));
// One private instance of the application's normal compute worker. No custom
// code, external jobs, cached energies or messages to the workspace worker.
// The same scan loop works on file://, offline and on the desktop.
// The caller owns the task; the renderer only reads this worker's snapshot.
// Transfer inputs for the chosen system, never a set of predicted outputs.
globalThis.tutorialScan=async function({key,parameter,pcet,kernel,nitrogen,signal,progress=()=>{}}){
  const numerical=['neo','isotope','pcet','diamond','interface','protein','kernel','nitrogen'].includes(key);
  if(!numerical&&!['curve','emission','barrier','spectra'].includes(key))return;
  signal?.throwIfAborted();
  const worker=new Worker(workerURL);
  let count=0;
  const run=request=>new Promise((resolve,reject)=>{
    if(signal?.aborted)return reject(signal.reason);
    const abort=()=>reject(signal.reason);
    signal?.addEventListener('abort',abort,{once:true});
    worker.onmessage=({data})=>{
      if(data.progress){
        const {done,total,detail}=data.progress;
        if(request.lesson)progress(done,total,detail);
        return;
      }
      signal?.removeEventListener('abort',abort);
      if(data.error)return reject(Error(data.error));
      const r=data.result;
      if(!r||r.converged===false||r.complete===false)return reject(Error(r?.rows?.find(x=>!x.ok)?.error||'SCF did not converge.'));
      resolve(r);
    };
    worker.onerror=e=>{
      signal?.removeEventListener('abort',abort);
      reject(Error(e.message||'Calculation worker failed.'));
    };
    worker.postMessage(request);
  });
  const energy=async(atoms,total)=>{
    const job=await run({scan:{atoms,method:'rhf',basisSet:'sto-3g',charge:0,multiplicity:1}});
    if(!Number.isFinite(job.energy)||!job.converged)throw Error('Invalid energy');
    count++;
    if(count%10===0||count===total)progress(count,total);
    return job.energy;
  };
  const study=(sample,step)=>run({research:{format:Research.format,...sample,steps:[step]}});
  try{
    if(numerical){
      let data;
      if(key==='nitrogen')data={...nitrogen,points:packageResources.nitrogen.points,sha:packageResources.nitrogenAer[0].sourceSHA256};
      if(key==='diamond')data=packageResources.lessonMatrices.diamond;
      if(key==='protein')data=ca;
      if(key==='kernel'){
        const molecule=kernel?.molecule||'LiH';
        data={[molecule]:packageResources.kernelPES[molecule]};
      }
      if(key==='neo'||key==='isotope'){
        const {bohr,molecular}=packageResources.lessonMatrices,id=Math.round(parameter*100);
        data={bohr,molecular:{[id]:molecular[id]}};
      }
      return await run({lesson:{key,parameter,pcet,kernel,data}});
    }
    if(key==='curve'){
      const angle=104.5*Math.PI/180,energyHa=[];
      // Exchanging identical H labels gives the other half of the 41×41 map.
      for(let i=0;i<41;i++)for(let j=0;j<=i;j++){
        const r=(80+i)/100,s=(80+j)/100;
        const atoms=[{el:'O',x:0,y:0,z:0},{el:'H',x:r,y:0,z:0},{el:'H',x:s*Math.cos(angle),y:s*Math.sin(angle),z:0}];
        energyHa.push(await energy(atoms,861));
      }
      return {energyHa,count};
    }
    if(key==='barrier'){
      // Three hydrogens fixed on a circle in the xz plane. Reflection through
      // that plane preserves the energy of the isolated molecule.
      const base=seq(3,i=>({el:'H',x:parameter*Math.sin(i*2*Math.PI/3),y:0,z:parameter*Math.cos(i*2*Math.PI/3)}));
      const half=[];
      for(let k=0;k<=30;k++)
        half.push(await energy([{el:'N',x:0,y:k/50,z:0},...base],31));
      return {count,energyHa:seq(61,i=>half[Math.abs(i-30)])};
    }
    if(key==='emission'){
      const atoms=structuredClone(Molecule.library.find(m=>m.name==='Formaldehyde').atoms);
      atoms[2].z=parameter;
      const points=[];
      for(let k=0;k<21;k++){
        const distance=(110+k*2)/100;
        atoms[1].x=distance;
        const [row]=(await study({xyz:Molecule.toXYZ({name:'CH2O',atoms})},{task:'photo',roots:2,spin:'singlet',basisSet:'sto-3g'})).rows;
        const [s1,s2]=row.states;
        if(!(s1?.energyEV>0&&s2?.energyEV>s1.energyEV&&Number.isFinite(s1.oscillatorStrength)&&Number.isFinite(row.groundHa)))
          throw Error('CIS roots could not be separated.');
        points.push({distance,groundHa:row.groundHa,...s1,nextGapEV:s2.energyEV-s1.energyEV});
        progress(++count,21);
      }
      return {count,points};
    }
    // Generate the three reference bands now, independently of the practice
    // readings. Refuse non-stationary or incomplete results.
    const [water]=(await study({sample:'Water'},{task:'optfreq',method:'rhf',basisSet:'sto-3g'})).rows;
    if(!water.converged||!water.stationary||water.frequenciesCm?.length!==3||!water.frequenciesCm.every(v=>Number.isFinite(v)&&v>0))
      throw Error('The water calculation did not give three positive frequencies.');
    return {count:1,peaks:water.frequenciesCm.slice().sort((a,b)=>a-b)};
  }finally{worker.terminate()}
};
const ca=[[16.967,12.784,4.338],[13.856,11.469,6.066],[13.66,10.707,9.787],[10.646,8.991,11.408],[9.448,9.034,15.012],[8.673,5.314,15.279],[8.912,2.083,13.258],[5.145,2.209,12.453],[5.598,5.767,11.082],[8.496,4.609,8.837],[6.5,1.584,7.565],[3.545,3.935,6.751],[5.929,6.358,5.055],[7.331,3.607,2.791],[3.782,2.599,1.742],[2.89,6.285,1.126],[5.895,6.489,-1.213],[4.933,3.431,-3.326],[2.792,5.376,-5.797],[5.366,8.191,-6.018],[3.767,10.609,-3.513],[6.143,13.513,-2.696],[8.114,13.103,0.5],[6.614,16.317,1.913],[3.074,14.894,1.756],[4.18,11.549,3.187],[5.879,13.502,6.026],[2.691,15.221,7.194],[0.715,12.045,6.657],[2.986,9.994,8.95],[4.769,12.336,11.36],[8.14,11.694,9.635],[10.28,14.76,8.823],[12.552,15.877,6.036],[15.93,17.454,6.941],[18.635,18.861,4.738],[21.452,16.969,6.513],[22.019,13.242,7.02],[21.936,12.911,10.809],[18.504,12.312,12.298],[17.924,13.421,15.877],[17.334,10.956,18.691],[13.564,11.573,18.836],[13.257,10.745,15.081],[15.445,7.667,15.246],[13.512,5.395,12.878]];
})();
