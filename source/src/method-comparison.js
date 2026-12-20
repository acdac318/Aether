// Shared-integral closed-shell comparisons in the workspace worker.
;(()=>{
  const seconds=()=>performance.now()/1000;
  const sumBits=w=>{let n=0;while(w){n++;w&=w-1}return n};
  const indices=n=>Array.from({length:n},(_,i)=>i);
  async function identity(info,...arrays){
    const header=new TextEncoder().encode(JSON.stringify(info));
    const data=new Uint8Array(header.length+arrays.reduce((n,a)=>n+a.byteLength,0));
    data.set(header);
    let at=header.length;
    for(const a of arrays){data.set(new Uint8Array(a.buffer,a.byteOffset,a.byteLength),at);at+=a.byteLength}
    const hash=await crypto.subtle.digest('SHA-256',data);
    return Array.from(new Uint8Array(hash),x=>x.toString(16).padStart(2,'0')).join('');
  }

  // In M_S = 0, S² = S- S+. Complete spin configurations before projecting.
  // The maximum absolute row sum bounds the spectral radius of H - H_00 I.
  // Hence the triplet penalty exceeds the entire unpenalized spectral width.
  function singlet({H,d,m,dets}){
    const out=H.slice(),raised=new Map();
    let radius=0;
    for(let i=0;i<d;i++){
      let row=0;
      for(let j=0;j<d;j++)row+=Math.abs(H[i*d+j]-(i===j?H[0]:0));
      radius=Math.max(radius,row);
      for(let p=0;p<m;p++){
        const a=1<<p,b=a<<m,w=dets[i];
        if(!(w&b)||(w&a))continue;
        const key=w^a^b;
        if(!raised.has(key))raised.set(key,[]);
        raised.get(key).push([i,sumBits(w&(b-2*a))%2?-1:1]);
      }
    }
    for(const list of raised.values())for(const [i,s] of list)for(const [j,t] of list)
      out[i*d+j]+=(1+radius)*s*t;
    return out;
  }

  // S+ preserves the spatial occupations. Within each occupation pattern
  // its kernel is exactly the singlet sector for M_S = 0. No determinant,
  // configuration or nonzero matrix element is dropped by energy threshold.
  const occupation=(w,m)=>(w&((1<<m)-1))+(w>>m)+((w&(w>>m)&((1<<m)-1))<<(m+1));
  const sectorBases=new Map();
  function spinBasis({m,dets}){
    // Key by the exact ordered mask basis. This contains no molecular data.
    const sector=m+'|'+dets.join(',');
    if(sectorBases.has(sector))return sectorBases.get(sector);
    const patterns=new Map();
    for(let i=0;i<dets.length;i++){
      const pattern=occupation(dets[i],m);
      if(!patterns.has(pattern))patterns.set(pattern,[]);
      patterns.get(pattern).push(i);
    }
    const cols=[];
    for(const group of patterns.values()){
      const n=group.length;
      if(n===1){cols.push([group[0],1]);continue}
      const raising=new Map(),basis=[];
      group.forEach((id,j)=>{
        const w=dets[id];
        for(let k=0;k<m;k++){
          const a=1<<k,b=a<<m;
          if((w&a)||!(w&b))continue;
          const key=w^a^b;
          if(!raising.has(key))raising.set(key,new Float64Array(n));
          raising.get(key)[j]=sumBits(w&(b-2*a))%2?-1:1;
        }
      });
      // Reorthogonalize each of the small blocks (at most 20 by 20).
      function append(v){
        for(let pass=0;pass<2;pass++)for(const u of basis){
          let dot=0;
          for(let j=0;j<n;j++)dot+=u[j]*v[j];
          for(let j=0;j<n;j++)v[j]-=u[j]*dot;
        }
        const norm=Math.hypot(...v);
        if(norm<1e-12)return false;
        for(let j=0;j<n;j++)v[j]/=norm;
        basis.push(v);return true;
      }
      for(const row of raising.values())append(row);
      const rank=basis.length;
      for(let j=0;j<n&&basis.length<n;j++){
        const v=new Float64Array(n);v[j]=1;
        if(!append(v))continue;
        const col=[];
        for(let i=0;i<n;i++)if(v[i]!==0)col.push(group[i],v[i]);
        cols.push(col);
      }
      if(basis.length!==n||rank!==raising.size)throw Error('Incomplete spin block');
    }
    sectorBases.set(sector,cols);
    return cols;
  }
  function singletSolver(model){
    const {H,d}=model;
    let penalty;
    if(d>=64&&globalThis.AetherRustCI){
      const cols=spinBasis(model);
      return {dimension:cols.length,lowest(ids){
        const selected=ids&&new Set(ids);
        const block=selected?cols.filter(c=>selected.has(c[0])):cols;
        const value=AetherRustCI.singlet(H,d,block);
        return value??SQD.comparison.lowest(penalty??=singlet(model),d,ids??indices(d));
      }};
    }
    penalty=singlet(model);
    return {dimension:d,lowest:ids=>SQD.comparison.lowest(penalty,d,ids??indices(d))};
  }
  // Real pair-transfer gates in the seniority-zero subspace. The variational
  // objective only reads matrix elements. No exact CI vector enters the circuit.
  function pairedVQE({H,d,m,dets},o,limit){
    const mask=(1<<m)-1, ids=indices(d).filter(i=>(dets[i]&mask)===(dets[i]>>m));
    const words=ids.map(i=>dets[i]&mask),gates=[];
    for(let i=0;i<o;i++)for(let a=o;a<m;a++){
      const pairs=[];
      words.forEach((w,k)=>{if((w>>i&1)&&!(w>>a&1))pairs.push([k,words.indexOf(w^(1<<i)^(1<<a))])});
      gates.push({i,a,pairs,angle:0});
    }
    const psi=new Float64Array(words.length);
    // Remove the common energy before resolving sub-microhartree changes.
    const pairs=ids.map(i=>Float64Array.from(ids,j=>H[i*d+j]-(i===j?H[0]:0)));
    let evaluations=0;
    function evaluate(){
      evaluations++;
      psi.fill(0);psi[0]=1;
      for(const {pairs,angle} of gates){
        const c=Math.cos(angle),s=Math.sin(angle);
        for(const [i,j] of pairs){
          const u=psi[i],v=psi[j];
          psi[i]=c*u-s*v;psi[j]=s*u+c*v;
        }
      }
      let e=0;
      for(let i=0;i<ids.length;i++)for(let j=0;j<ids.length;j++)e+=psi[i]*psi[j]*pairs[i][j];
      return e;
    }
    let energyHa=evaluate(),iterations=0,converged=false;
    // With just two paired states, E(t)=a+b cos(2t)+c sin(2t).
    // Three settings fix the minimum. The fourth checks the selected angle.
    if(gates.length===1){
      const gate=gates[0];
      gate.angle=Math.PI/2;
      const e2=evaluate();
      gate.angle=Math.PI/4;
      const c=evaluate()-(energyHa+e2)/2;
      gate.angle=0.5*Math.atan2(-c,(e2-energyHa)/2);
      energyHa=evaluate();iterations=1;converged=true;
    }
    const step=Math.PI/8;
    while(!converged&&iterations<limit){
      const previous=energyHa;iterations++;
      for(const gate of gates){
        // For one parameter with all others fixed, the state is a linear
        // combination of 1, cos(t) and sin(t). Five circuit evaluations
        // determine the objective exactly, including the second harmonic.
        const old=gate.angle;
        const at=t=>{gate.angle=t;return evaluate()};
        const e0=at(0),ep=at(Math.PI),el=at(-Math.PI/2),er=at(Math.PI/2);
        const a=(e0+ep+el+er)/4,b=(e0-ep)/2,c=(er-el)/2,f=(e0+ep-el-er)/4;
        const g=at(Math.PI/4)-a-(b+c)*Math.SQRT1_2;
        let best=old,value=energyHa;
        const test=t=>{
          const x=Math.cos(t),y=Math.sin(t),e=a+b*x+c*y+f*(x*x-y*y)+2*g*x*y;
          if(e<value){value=e;best=t}
          return e;
        };
        for(let i=-8;i<8;i++)test(i*step);
        let l=best-step,h=best+step;
        for(let k=0;k<40;k++){
          const left=(2*l+h)/3,right=(2*h+l)/3;
          if(test(left)<test(right))h=right;else l=left;
        }
        // Verify the accepted angle against the original quadratic form.
        const actual=at(best);
        if(actual<energyHa)energyHa=actual;else gate.angle=old;
      }
      if(previous-energyHa<1e-10){converged=true;break}
    }
    return {energyHa:energyHa+H[0],iterations,converged,evaluations,circuit:{type:'ideal pair rotations',qubits:2*m,
      gates:gates.map(({i,a,angle})=>({i,a,angle}))}};
  }

  function sampled(model,penalty,shots,seed){
    const {dets,d,m}=model,api=SQD.comparison;
    const {cdf,rotations}=api.ansatz(model,1.5),rng=api.generator(seed);
    const counts={},groups=new Set();
    const group=w=>occupation(w,m);
    groups.add(group(dets[0]));
    const histogram=new Uint32Array(d);
    for(let k=0;k<shots;k++){
      const x=rng();
      let l=0,h=d-1;
      while(l<h){const mid=(l+h)>>1;if(cdf[mid]>x)h=mid;else l=mid+1}
      histogram[l]++;
    }
    for(let i=0;i<d;i++)if(histogram[i]){
      const w=dets[i];
      counts[w.toString(2).padStart(2*m,'0')]=histogram[i];
      groups.add(group(w));
    }
    const ids=indices(d).filter(i=>groups.has(group(dets[i])));
    return {energyHa:penalty.lowest(ids),converged:true,selected:ids.length,shots,seed,counts,
      circuit:{type:'local determinant sampling',qubits:2*m,rotations}};
  }

  async function calculate(q,progress=()=>{}){
    const start=seconds(),{atoms,charge=0,multiplicity=1,basis='sto-3g',shots=4096,seed=27,
      maxIterations=100,toleranceMilliHa=1,activeSweep=[],methods=['RHF','MP2','CASCI','VQE','SQD']}=q;
    if(new Set(methods).size!==methods.length||q.backend||q.hardwareSubmission||q.orbitalIndices||q.vqeLayers>1||q.activeWindowEV!=null||
       !Array.isArray(methods)||!methods.length||methods.some(m=>!['RHF','MP2','CASCI','VQE','SQD'].includes(m)))
      throw Error('Use the research engine for these settings.');
    if(!Number.isSafeInteger(shots)||shots<1||shots>1e7||!Number.isInteger(maxIterations)||maxIterations<1||
       maxIterations>1000||!Number.isFinite(toleranceMilliHa)||toleranceMilliHa<=0)throw Error('Check shots, iterations and tolerance.');
    const spaceFor=p=>{
      const occupied=p.activeElectrons/2,virtual=p.activeOrbitals-occupied;
      if(!(occupied>=1&&virtual>=1)||p.orbitalIndices)throw Error('Choose a complete pair and at least one virtual orbital.');
      return SQD.activeSpace({atoms,charge,multiplicity,basisSet:basis,occupied,virtual});
    };
    const space=spaceFor(q),extra=activeSweep.map(spaceFor);
    progress({done:0,total:3});
    const mf=Chem.run({atoms,charge,basisSet:basis,method:'rhf',includeIntegrals:true});
    const {core,eri,nuclearEnergy}=mf.integrals;
    const fullHamiltonianId=await identity([basis,charge,multiplicity,nuclearEnergy,mf.nAlpha,core.length],core,eri);
    const prep=seconds()-start,rows=[],warnings=[],reference={};
    function record(method,scope,ref,id,sharedSeconds,fn){
      const t=seconds();let data,reason=null;
      try{
        data=fn();
        if(!Number.isFinite(data.energyHa))throw Error('Nonfinite energy');
        if(!data.converged)reason='Solver stopping criterion not met';
      }catch(e){reason=e.message;data={energyHa:null,converged:false}}
      const elapsed=method==='RHF'?prep:seconds()-t;
      if(reason)warnings.push(method+' · '+reason);
      const deltaMilliHa=data.converged&&Number.isFinite(ref)?1000*(data.energyHa-ref):null;
      const row={...data,method,scope,reason,status:!reason?'ok':data.energyHa===null?'failed':'unconverged',
        referenceMethod:scope==='active'?'CASCI':'RHF',hamiltonianId:id,deltaMilliHa,sharedSeconds,
        seconds:elapsed,standaloneSeconds:elapsed+sharedSeconds};
      if(scope==='active'&&deltaMilliHa!=null)row.withinActiveTolerance=Math.abs(deltaMilliHa)<=toleranceMilliHa;
      rows.push(row);return row;
    }
    record('RHF','full',mf.energy,fullHamiltonianId,0,()=>({energyHa:mf.energy,converged:true,iterations:mf.iterations}));
    if(methods.includes('MP2'))record('MP2','full',mf.energy,fullHamiltonianId,prep,()=>({energyHa:Chem.mp2FromReference(mf),converged:true}));
    progress({done:1,total:3});
    const api=SQD.comparison,t=seconds(),model=api.hamiltonian(mf,space),penalty=singletSolver(model);
    const hamiltonianId=await identity([fullHamiltonianId,space],model.H);
    const shared=prep+seconds()-t;
    const exact=record('CASCI','active',null,hamiltonianId,shared,()=>({
      energyHa:penalty.lowest(),diagonalizedDimension:penalty.dimension,converged:true}));
    if(exact.converged){exact.deltaMilliHa=0;exact.withinActiveTolerance=true}
    reference.active={method:'CASCI',energyHa:exact.energyHa,hamiltonianId};
    reference.full={method:'RHF',energyHa:mf.energy,hamiltonianId:fullHamiltonianId};
    if(methods.includes('VQE'))record('VQE','active',exact.energyHa,hamiltonianId,shared,
      ()=>pairedVQE(model,space.occupied,maxIterations));
    if(methods.includes('SQD'))record('SQD','active',exact.energyHa,hamiltonianId,shared,()=>sampled(model,penalty,shots,seed));
    progress({done:2,total:3});
    const points=[];
    let nested=true;
    for(const x of [space,...extra]){
      const prev=points.at(-1),timer=seconds();
      const cut=[x.frozen,x.frozen+x.orbitals].filter(k=>k>0&&k<mf.orbitals.length&&
        Math.abs(mf.orbitals[k].energy-mf.orbitals[k-1].energy)<1e-6);
      if(cut.length)warnings.push('CAS('+x.electrons+','+x.orbitals+') splits degenerate orbitals. Include the whole group to remove orientation dependence.');
      if(prev&&(x.occupied<prev.occupied||x.virtual<prev.virtual||x.orbitals===prev.activeOrbitals))nested=false;
      const next=prev?api.hamiltonian(mf,x):null;
      const energyHa=prev?singletSolver(next).lowest():exact.energyHa;
      const deltaMilliHa=prev?.converged&&Number.isFinite(energyHa)?(energyHa-prev.energyHa)*1000:null;
      points.push({...x,degenerateCuts:cut,activeElectrons:x.electrons,activeOrbitals:x.orbitals,energyHa,deltaMilliHa,
        converged:Number.isFinite(energyHa),seconds:prev?seconds()-timer:exact.seconds});
      if(!x.frozen&&!x.excludedVirtual&&Number.isFinite(energyHa)){
        reference.fullCI={energyHa,fullHamiltonianId,method:'FCI',converged:true};
        for(const row of rows)if(row.converged)row.deltaFullCIMilliHa=1000*(row.energyHa-energyHa);
      }
    }
    const last=points.at(-1).deltaMilliHa;
    const split=points.some(p=>p.degenerateCuts.length);
    const sweep={points,nested,lastDeltaMilliHa:last,withinTolerance:split||!nested||last==null?null:Math.abs(last)<=toleranceMilliHa,
      twoStepPlateau:points.length<3||!nested||split?null:points.slice(-2).every(p=>p.deltaMilliHa!=null&&Math.abs(p.deltaMilliHa)<=toleranceMilliHa)};
    return {format:'aether.method-comparison.v1',kind:'methodComparison',fullHamiltonianId,hamiltonianId,rows:methods.map(m=>rows.find(r=>r.method===m)),
      activeSpace:space,activeSweep:sweep,reference,warnings,converged:rows.every(r=>r.converged)&&points.every(r=>r.converged),
      physicalAccuracy:'unverified',hardwareSubmission:false,matrixBackend:model.backend,engine:'Aether browser · ideal local simulation',settings:q,seconds:seconds()-start};
  }
  globalThis.AetherMethods=Object.freeze({calculate});
})();
