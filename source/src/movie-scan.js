// Rigid bond scans for Movie studio. Only the meshes, never the SCF state
// or 3D grids, cross the worker boundary. Distances in Å, energies in Ha.
;(()=>{
  'use strict';
  const coordinates=['x','y','z'];
  const check=(ok,message)=>{if(!ok)throw Error(message)};
  // For a structure-only view, the HOMO may be a lone pair unrelated to the
  // selected bond. Pick the occupied MO with the largest positive Mulliken
  // overlap population on that atom pair. Fall back to the HOMO if none.
  function defaultOrbital({basis,orbitals},bond){
    const [left,right]=bond.map(atom=>basis.flatMap((b,i)=>b.atom===atom?[i]:[]));
    const A=left.map(i=>basis[i]),B=right.map(i=>basis[i]);
    let best=-1,homo=-1,largest=1e-8;
    for(const [i,o] of orbitals.entries()){
      if(!(o.occupation>0))continue;
      if(homo===-1||o.energy>orbitals[homo].energy)homo=i;
      const ca=left.map(k=>o.coefficients[k]),cb=right.map(k=>o.coefficients[k]);
      const population=2*o.occupation*PES.moOverlap(A,ca,B,cb);
      if(population>largest){best=i;largest=population}
    }
    return best===-1?homo:best;
  }
  function orbital(result,mo,previous){
    const {basis,orbitals}=result;
    check(Number.isInteger(mo)&&orbitals[mo],'Choose an orbital in the selected basis.');
    let overlap=1;
    if(previous){
      // Track the chosen spin and occupied/virtual subspace across level
      // crossings. A match above 1/sqrt(2) is necessarily the largest.
      const score=o=>o.spin===previous.spin&&o.occupation===previous.occupation
        ? PES.moOverlap(previous.basis,previous.coefficients,basis,o.coefficients):0;
      overlap=score(orbitals[mo]);
      if(Math.abs(overlap)<Math.SQRT1_2){
        for(const [i,o] of orbitals.entries()){
          const value=score(o);
          if(Math.abs(value)>Math.abs(overlap)){mo=i;overlap=value}
        }
      }
      check(Math.abs(overlap)>.5,'Ambiguous orbital correspondence. Narrow the scan or add more points.');
    }
    const {coefficients,energy,occupation,spin}=orbitals[mo];
    check(Number.isFinite(energy)&&coefficients.length===basis.length&&coefficients.every(Number.isFinite),'Invalid orbital coefficients.');
    const phase=overlap<0?-1:1;
    return {basis,coefficients:phase<0?coefficients.map(v=>-v):coefficients,
      phase,overlap:Math.abs(overlap),mo,energy,occupation,spin};
  }
  function compute(input,send=(message,transfer=[])=>postMessage(message,transfer)){
    const {molecule:m,bond,min,max,count=9,substeps=1,iso=.05,quality='normal'}=input;
    check(Number.isFinite(iso)&&iso>0,'Choose a positive isovalue.');
    check(Number.isInteger(substeps)&&substeps>=1&&substeps<=16,'Choose 1–16 frames per interval.');
    const plan=PES.prepare({...m,method:m.method??(m.multiplicity>1?'uhf':'rhf'),
      relax:false,axes:[{pair:bond,lo:min,hi:max,steps:count}]});
    const {settings,axes:[axis]}=plan;
    const center=input.center??coordinates.map(k=>plan.atoms.reduce((s,a)=>s+a[k],0)/plan.atoms.length);
    check(center?.length===3&&center.every(Number.isFinite),'Invalid camera center.');
    const level=(settings.method==='lda'?'LDA-X':settings.method.toUpperCase())+' / '+settings.basisSet.toUpperCase()+
      (settings.method.endsWith('mp2')?(settings.frozenCore?' · FC':'')+' · RHF orbitals':'');
    // The extrema bound every intermediate geometry of a rigid scan. Sharing
    // one Cartesian grid eliminates resampling and changes in grid spacing.
    const bounds=PES.point(plan,0).atoms.concat(PES.point(plan,count-1).atoms);
    let bytes=0,done=0,mixed;
    function frame(slot,atoms,distance,grid,data){
      const mesh=Fields.isoSurface(grid,center,iso);
      bytes+=mesh.points.byteLength;
      check(bytes<=256*1024*1024,'Movie surfaces exceed 256 MiB. Lower the surface quality or frame count.');
      send({slot,movieFrame:{kind:'orbital',mode:'orbital',level,mesh,atoms,distance,iso,...data}},[mesh.points.buffer]);
    }
    function sample(index,prev){
      const {atoms,distances:[distance]}=PES.point(plan,index);
      const slot=index*substeps;
      try{
        const args={...settings,atoms,pointCharges:m.pointCharges,maxIterations:m.maxIterations};
        let r;
        if(prev?.restart){
          try{r=Chem.run({...args,restart:prev.restart})}
          catch(error){if(!/SCF/i.test(error.message))throw error}
        }
        if(!r?.converged)r=Chem.run(args);
        check(r.converged&&Number.isFinite(r.energy),'SCF did not converge.');
        const selected=orbital(r,prev?.mo??input.mo??defaultOrbital(r,bond),prev);
        const {basis,coefficients,mo,energy,phase,overlap,spin}=selected;
        const grid=Fields.grid({atoms:bounds,kind:'orbital',basis,coefficients,quality});
        frame(slot,atoms,distance,grid,{mo,spin,phase,overlap,energy,totalEnergy:r.energy,interpolated:false});
        if(prev&&substeps>1){
          // Interpolate signed amplitudes before extracting a surface. Never
          // label in-between frames with calculated energies.
          mixed??={...grid,field:new Float32Array(grid.field.length)};
          for(let k=1;k<substeps;k++){
            const t=k/substeps,lerp=(a,b)=>a+(b-a)*t;
            const geometry=atoms.map((a,i)=>{
              const p={el:a.el};
              for(const key of coordinates)p[key]=lerp(prev.atoms[i][key],a[key]);
              return p;
            });
            for(let j=0;j<mixed.field.length;j++)mixed.field[j]=lerp(prev.grid.field[j],grid.field[j]);
            frame(prev.slot+Math.sign(slot-prev.slot)*k,geometry,lerp(prev.distance,distance),mixed,
              {mo:t<.5?prev.mo:mo,spin,energy:null,totalEnergy:null,interpolated:true});
          }
        }
        send({progress:{done:++done,total:count,distance}});
        return {...selected,grid,slot,atoms,distance,restart:r.restart};
      }catch(error){throw Error(distance.toFixed(5)+' Å · '+error.message)}
    }
    // Anchor the orbital at the closest sampled geometry to the one the
    // user selected, then propagate the restart density in both directions.
    const start=axis.values.reduce((i,x,j)=>Math.abs(x-axis.d)<Math.abs(axis.values[i]-axis.d)?j:i,0);
    const anchor=sample(start);
    for(const step of [-1,1]){
      let prev=anchor;
      for(let i=start+step;i>=0&&i<count;i+=step)prev=sample(i,prev);
    }
    send({movieDone:true});
  }
  function run(input,{signal,onProgress}={}){
    return new Promise((resolve,reject)=>{
      const stopped=()=>new DOMException('Stopped','AbortError');
      if(signal?.aborted)return reject(stopped());
      const w=new Worker(workerURL),frames=[];
      const finish=error=>{
        signal?.removeEventListener('abort',cancel);
        w.terminate();
        error?reject(error):resolve(frames);
      };
      const cancel=()=>finish(stopped());
      signal?.addEventListener('abort',cancel,{once:true});
      w.onmessage=({data})=>{
        try{
          if(data.error)finish(Error(data.error));
          else if(data.movieFrame)frames[data.slot]=data.movieFrame;
          else if(data.progress)onProgress?.(data.progress);
          else if(data.movieDone)finish();
        }catch(error){finish(error)}
      };
      w.onerror=e=>finish(Error(e.message||'Orbital scan failed.'));
      w.onmessageerror=()=>finish(Error('Could not read orbital surfaces.'));
      try{w.postMessage({movieScan:input})}catch(error){finish(error)}
    });
  }
  globalThis.AetherMovieScan=Object.freeze({compute,run});
})();
