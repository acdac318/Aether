'use strict';
const singlePoint=Chem.singlePoints();
let pesScan=null;
function solve(m){
  const custom=m.custom;
  const r=custom?.type==='pairs'?{energy:0,energies:[],charges:[],orbitals:[],converged:true}:singlePoint(m,data=>postMessage({progress:data}));
  if(custom){
    r.baseEnergy=r.energy;r.correction=Methods.evaluate(custom,m.atoms);
    r.energy+=r.correction;
  }
  return r;
}
// A bounded pool only for independent finite-difference geometries. No
// orbital vectors, grids or integrals are returned across worker boundaries.
async function vibrationalJob(args,pool=[]){
  let evaluation,series=[],sent=-Infinity,stage,at=-Infinity;
  const send=()=>{
    if(series.length)postMessage({progress:{stage:'scf',evaluation,series}});
    sent=performance.now();
  };
  const scf=(p,i,complete)=>{
    if(i!==evaluation){evaluation=i;series=[]}
    series.push(p);
    if(complete!==false&&(performance.now()-sent>=80||complete&&stage!=='freq'))send();
  };
  const emit=p=>{
    if(stage!==p.stage||performance.now()-at>=60||p.stage==='opt'||p.done===p.total){
      stage=p.stage;at=performance.now();
      postMessage({progress:{...p,workers:pool.length||1}});
    }
  };
  async function sample(next,complete){
    const values=[];
    let i=0;
    await Promise.all(pool.map(async w=>{
      for(let input;(input=next());){
        const index=i++;
        const value=await new Promise((resolve,reject)=>{
          w.onmessageerror=()=>reject(Error('IR worker message failed'));
          w.onmessage=({data})=>data.error?reject(Error(data.error)):resolve(data.sample);
          w.postMessage({irPoint:input});
        });
        complete(index,value);
        values[index]={energy:value.energy,dipole:value.dipole};
      }
    }));
    return values;
  }
  try{
    const result=await Dynamics.run(args,emit,scf,pool.length?sample:null);
    send();postMessage({result});
  }catch(e){postMessage({error:e.message})}
  finally{for(const port of pool)port.close()}
}
globalThis.onmessage=({data})=>{
  try{
    if(data.orbitalPNG){
      const {atoms,basis,orbital}=data.orbitalPNG;
      const {pixels,settings}=renderOrbitalRGBA(atoms,{basis,converged:true,orbitals:[orbital]});
      postMessage({pixels,width:settings.width,height:settings.height},[pixels.buffer]);return;
    }
    if(data.methodComparison){
      return AetherMethods.calculate(data.methodComparison,progress=>postMessage({progress}))
        .then(result=>postMessage({result})).catch(e=>postMessage({error:e.message}));
    }
    if(data.observation){
      const {job,setup}=data.observation;
      if(setup==='cis'){
        const {atoms,charge,multiplicity}=job.sample;
        if(multiplicity!==1)throw Error('CIS preparation needs a closed-shell singlet.');
        const calc=Excited.run({atoms,charge,basisSet:'sto-3g',spin:'singlet',roots:job.model.states.length,requireConvergence:true});
        if(calc.states.length!==job.model.states.length)throw Error('Not enough CIS roots.');
        job.model.states=calc.states.map((r,j)=>({...job.model.states[j],energyEV:r.energyEV,strength:r.oscillatorStrength,dipole:r.transitionDipole}));
        job.model.source+=' | Excitation energies, strengths and dipoles from Aether singlet CIS/STO-3G';
      }
      const output=AetherObservation.calculate(job,progress=>postMessage({progress}));
      return postMessage({result:{input:job,output}});
    }
    if(data.movieScan)return AetherMovieScan.compute(data.movieScan);
    if(data.pcet){
      const result=AetherPCET.study(data.pcet,(done,total)=>postMessage({progress:{done,total}}));
      postMessage({result});
      return;
    }
    if(data.lesson)return AetherLessonPhysics.receive(data.lesson);
    if(data.neoHD){
      globalThis.interfaceLanguage=data.language;
      return postMessage({result:BrowserNEO.solveIsotopes(data.neoHD,progress=>postMessage({progress}))});
    }
    if(data.neoHF){
      globalThis.interfaceLanguage=data.language;
      return postMessage({result:BrowserNEO.solve(data.neoHF,progress=>postMessage({progress}))});
    }
    if(data.vibration)return vibrationalJob(data.vibration,data.ports);
    if(data.irPort){
      const port=data.irPort;
      port.onmessage=({data})=>{
        try{
          const {energy,dipole,energies,iterations}=Chem.run(data.irPoint);
          port.postMessage({sample:{energy,dipole,energies,iterations}});
        }catch(e){port.postMessage({error:e.message})}
      };
      return;
    }
    if(data.pathways){
      const result=Pathways.run(data.pathways,progress=>postMessage({progress}));
      postMessage({result});return;
    }
    if(data.pes3D){
      const {id,index,center,kind,iso,quality,mo,reference}=data.pes3D;
      try{
        const p=pesScan?.points[index];
        if(!p||p.error||!['density','mo','esp','difference'].includes(kind)||!Number.isFinite(iso)||iso<=0)throw Error('Invalid surface point.');
        const g={kind:kind==='mo'?'orbital':kind,quality,atoms:p.atoms,basis:p.basis,orbitals:p.orbitals};
        if(kind==='mo')g.coefficients=p.orbitals[mo.number-1].coefficients.map(c=>c*mo.sign);
        const grid=kind==='difference'?PES.differenceGrid(p,pesScan.points[reference],quality):Fields.grid(g);
        if(kind==='difference'&&!grid.field.some(v=>Math.abs(v)>=iso)){
          postMessage({pes3D:true,id,mesh:null});return;
        }
        const mesh=Fields.isoSurface(grid,center,iso,kind==='esp'?Chem.makePotentialEvaluator(g):null);
        postMessage({pes3D:true,id,mesh},[mesh.points.buffer,...(mesh.potential?[mesh.potential.buffer]:[])]);
      }catch(e){postMessage({pes3D:true,id,error:e.message})}
      return;
    }
    if(data.restorePES){pesScan=data.restorePES;return}
    if(data.pes){
      if(data.pes.scan)pesScan=data.pes.scan;
      const progress=p=>postMessage({progress:p});
      if(data.pes.input)pesScan=PES.run(data.pes.input,progress);
      if(!pesScan)throw Error('Run the scan first.');
      const result=PES.report(pesScan,data.pes.field,progress);
      postMessage({result:data.pes.retain?{result,scan:pesScan}:result},result.points.filter(p=>p.field).map(p=>p.field.buffer));
    }
    else if(data.research){
      const images={};
      const result=Research.run(data.research,progress=>postMessage({progress}),(step,r)=>{
        if(data.keepOrbitals&&r.converged&&r.orbitals?.length&&r.basis)
          images[step]={basis:r.basis,orbitals:r.orbitals};
      });
      postMessage({result,images});
    }
    else if(data.activeSqd){
      postMessage({result:SQD.activeRun(data.activeSqd,progress=>postMessage({progress}))});
    }
    else if(data.sqd||data.shotVQE){
      const report=progress=>postMessage({progress});
      const result=data.sqd?SQD.run(data.sqd,report):SQD.shotVQE(data.shotVQE,report);
      postMessage({result});
    }
    else if(data.scan){
      const scf=progress=>postMessage({progress});
      const r=data.scan.relax?Dynamics.run(data.scan,undefined,scf):Chem.run(data.scan,scf);
      postMessage({result:{atoms:r.atoms,energy:r.energy,converged:r.converged}});
    }
    else if(data.grid){
      const g=data.grid,grid=g.cube||Fields.grid(g);
      if(g.onlyGrid){postMessage({grid},[grid.field.buffer]);return}
      const mesh=Fields.isoSurface(grid,g.center,g.iso,g.kind==='esp'?Chem.makePotentialEvaluator(g):null);
      postMessage({mesh,grid},[mesh.points.buffer,grid.field.buffer,...(mesh.potential?[mesh.potential.buffer]:[])]);
    }
    else postMessage({result:solve(data)});
  }catch(e){postMessage({error:e.message})}
};
