/* Sample-based quantum diagonalization (SQD), local ideal-circuit simulation.
 * Algorithmic background: https://arxiv.org/abs/2405.05068
 * This small implementation uses number-conserving fermionic rotations,
 * direct bitstring selection and exact active-space benchmarks. No network.
 */
'use strict';
;(()=>{
  function requireValue(ok,message){if(!ok)throw Error(message)}
  const integer=(n,lo,hi)=>Number.isInteger(n)&&n>=lo&&n<=hi;
  const range=(n,fn)=>Array.from({length:n},(_,i)=>fn(i));
  const size=bits=>{let n=0;while(bits){n++;bits&=bits-1}return n};
  function generator(seed){
    requireValue(integer(seed,0,2147483647),'Enter a seed between 0 and 2147483647.');
    // Mulberry32. Separate seeded calls reproduce every individual shot.
    return ()=>{
      seed=(seed+0x6d2b79f5)|0;
      let z=Math.imul(seed^(seed>>>15),1|seed);
      z^=z+Math.imul(z^(z>>>7),61|z);
      return ((z^(z>>>14))>>>0)/4294967296;
    };
  }
  function activeSpace(input){
    const {atoms,charge=0,multiplicity=1,basisSet='sto-3g',occupied=0,virtual=0}=input;
    requireValue(Array.isArray(atoms)&&atoms.length&&atoms.length<=24,'SQD requires 1 to 24 atoms.');
    requireValue(['sto-3g','3-21g','6-31g'].includes(basisSet),'Choose STO-3G, 3-21G or 6-31G.');
    const z=atoms.map(a=>globalThis.Chem?Chem.atomicNumbers[a?.el]:Molecule.elements.indexOf(a?.el));
    requireValue(z.every(n=>integer(n,1,18)),'SQD supports elements H through Ar.');
    const minimal=basisSet==='sto-3g';
    const n=globalThis.Chem?Chem.countBasis(atoms,basisSet):z.reduce((sum,v)=>sum+(v<=2?(minimal?1:2):v<=10?(minimal?5:9):(minimal?9:13)),0);
    requireValue(n<=24,'SQD supports up to 24 atomic basis functions. Choose a smaller basis or molecule.');
    const pairs=(z.reduce((a,b)=>a+b,0)-charge)/2;
    requireValue(Number.isInteger(charge)&&multiplicity===1&&integer(pairs,1,n-1),
      'SQD requires a closed-shell singlet with at least one virtual orbital.');
    requireValue(integer(occupied,0,Math.min(5,pairs))&&integer(virtual,0,Math.min(5,n-pairs))&&occupied+virtual<=6,
      'Select up to six active orbitals, including occupied and virtual orbitals. Use 0 for automatic selection.');
    const o=occupied||Math.min(pairs,6-(virtual||Math.min(3,n-pairs)));
    const v=virtual||Math.min(n-pairs,6-o);
    const m=o+v;
    const combinations=range(1<<m,i=>i).filter(i=>size(i)===o).length;
    return {basisFunctions:n,occupied:o,virtual:v,orbitals:m,electrons:2*o,qubits:2*m,
      frozen:pairs-o,excludedVirtual:n-pairs-v,dimension:combinations**2};
  }
  // Closed-shell frozen-core reduction and AO -> active MO transformation.
  function integrals(r,s){
    const {basisFunctions:n,orbitals:m,frozen}=s;
    const {core,eri,nuclearEnergy}=r.integrals;
    const P=new Float64Array(n*n),F=core.slice();
    let constant=nuclearEnergy;
    for(let k=0;k<frozen;k++) {
      const c=r.orbitals[k].coefficients;
      for(let i=0;i<n;i++)for(let j=0;j<n;j++) P[i*n+j]+=2*c[i]*c[j];
    }
    if(frozen)for(let i=0;i<n;i++)for(let j=0;j<n;j++){
      for(let k=0;k<n;k++)for(let l=0;l<n;l++)
        F[i*n+j]+=P[k*n+l]*(eri[((i*n+j)*n+k)*n+l]-.5*eri[((i*n+k)*n+j)*n+l]);
      constant+=.5*P[i*n+j]*(core[i*n+j]+F[i*n+j]);
    }
    const active=r.orbitals.slice(frozen,frozen+m);
    function contract(input){
      const stride=input.length/n,out=new Float64Array(stride*m);
      for(let i=0;i<n;i++)for(let k=0;k<stride;k++){
        const v=input[i*stride+k];
        if(!v)continue;
        for(let a=0;a<m;a++)out[k*m+a]+=v*active[a].coefficients[i];
      }
      return out;
    }
    const h=contract(contract(F)),g=contract(contract(contract(contract(eri))));
    return {h,g,constant,eps:active.map(o=>o.energy)};
  }
  const phase=(bits,bit)=>size(bits&(bit-1))%2?-1:1;
  function hamiltonian(r,s){
    const {h,g,constant,eps}=integrals(r,s);
    const {orbitals:m,occupied:o,dimension:d}=s;
    const masks=range(1<<m,i=>i).filter(i=>size(i)===o);
    const dets=masks.flatMap(beta=>masks.map(alpha=>(beta<<m)|alpha));
    const index=new Int32Array(1<<(2*m)).fill(-1);
    dets.forEach((word,i)=>index[word]=i);
    const H=new Float64Array(d*d);
    const accelerated=d>=16&&globalThis.AetherRustCI?.matrix(m,d,h,g,constant,dets,index,H);
    if(!accelerated)for(let col=0;col<d;col++){
      const word=dets[col];
      H[col*d+col]=constant;
      // Spin orbital order: alpha low bits, beta high bits. Apply each
      // second-quantized term right to left, including fermion parity.
      for(let q=0;q<2*m;q++){
        const bq=1<<q;
        if(!(word&bq))continue;
        const w1=word^bq,s1=phase(word,bq),sigma=q<m?0:m;
        for(let p=0;p<m;p++) {
          const bp=1<<(p+sigma);
          if(!(w1&bp)) H[index[w1|bp]*d+col]+=s1*phase(w1,bp)*h[p*m+q%m];
        }
        for(let a=0;a<2*m;a++) {
          const ba=1<<a;
          if(!(w1&ba)) continue;
          const w2=w1^ba,s2=s1*phase(w1,ba),tau=a<m?0:m;
          for(let b=0;b<m;b++) {
            const bb=1<<(b+tau);
            if(w2&bb)continue;
            const w3=w2|bb,s3=.5*s2*phase(w2,bb);
            for(let p=0;p<m;p++){
              const bp=1<<(p+sigma);
              if(w3&bp)continue;
              H[index[w3|bp]*d+col]+=s3*phase(w3,bp)*g[((p*m+q%m)*m+b)*m+a%m];
            }
          }
        }
      }
    }
    requireValue(Math.abs(H[0]-r.energy)<1e-7,'Active-space reference does not reproduce the RHF energy.');
    return {H,index,dets,eps,d,m,backend:accelerated?'rust-wasm-fp64':'js-fp64'};
  }
  // First-order product of exp(theta (T - T†)). Each excitation rotates
  // every compatible pair of determinants in the fixed N_alpha,N_beta sector.
  function ansatz({H,index,dets,eps,d,m},scale){
    const psi=new Float64Array(d);psi[0]=1;
    const reference=dets[0],rotations=[];
    for(const rank of [2,1]){
      const start=psi.slice();
      for(let idx=1;idx<d;idx++){
        const holes=reference&~dets[idx],parts=dets[idx]&~reference;
        if(size(holes)!==rank)continue;
        const ops=[];
        let gap=0;
        for(const mask of [holes,parts])for(let i=0;i<2*m;i++)if(mask&(1<<i)){
          gap+=(mask===holes?1:-1)*eps[i%m];
          ops.push(1<<i);
        }
        function parity(word){
          let sign=1;
          for(const bit of ops){sign*=phase(word,bit);word^=bit}
          return sign;
        }
        let coupling=H[idx*d];
        // Singles vanish at an RHF stationary point. Estimate their first
        // response to the doubles-prepared state from the residual.
        if(rank===1){
          coupling=0;
          for(let j=0;j<d;j++)coupling+=H[idx*d+j]*start[j];
        }
        if(Math.abs(coupling)<1e-10)continue;
        requireValue(gap < -1e-8,'The RHF orbital gap is too small for perturbative state preparation.');
        const angle=Math.atan(scale*parity(reference)*coupling/gap),c=Math.cos(angle),s=Math.sin(angle);
        for(let i=0;i<d;i++){
          const x=dets[i];
          if((x&holes)!==holes||(x&parts))continue;
          const j=index[(x^holes)|parts],a=psi[i],b=psi[j],t=s*parity(x);
          psi[i]=c*a-t*b;psi[j]=t*a+c*b;
        }
        rotations.push({rank,holes,particles:parts,angle});
      }
    }
    let sum=0;
    const cdf=psi.map(x=>sum+=x*x);
    requireValue(Math.abs(sum-1)<1e-10,'State preparation did not preserve normalization.');
    cdf[d-1]=1;
    return {cdf,rotations,psi};
  }
  // Lowest eigenvalue only. Householder tridiagonalization followed by
  // Sturm bisection avoids forming all CI eigenvectors for every batch.
  function lowest(H,dim,ids){
    const n=ids.length;
    if(n===1)return H[ids[0]*dim+ids[0]];
    if(n>=16&&globalThis.AetherRustCI){
      const e=AetherRustCI.lowest(H,dim,ids);
      if(e!==null)return e;
    }
    const a=new Float64Array(n*n),v=new Float64Array(n),w=new Float64Array(n);
    for(let i=0;i<n;i++)for(let j=0;j<n;j++)a[i*n+j]=H[ids[i]*dim+ids[j]];
    for(let k=0;k<n-2;k++){
      let norm=0;
      for(let i=k+1;i<n;i++){v[i]=a[i*n+k];norm+=v[i]*v[i]}
      if(norm<1e-30)continue;
      const beta=v[k+1]>=0?-Math.sqrt(norm):Math.sqrt(norm);
      const scale=1/Math.sqrt(2*(norm-beta*v[k+1]));
      v[k+1]-=beta;
      for(let i=k+1;i<n;i++)v[i]*=scale;
      let alpha=0;
      for(let i=k+1;i<n;i++){
        let t=0;
        for(let j=k+1;j<n;j++)t+=a[i*n+j]*v[j];
        w[i]=2*t;
        alpha+=v[i]*w[i];
      }
      for(let i=k+1;i<n;i++)w[i]-=alpha*v[i];
      for(let i=k+1;i<n;i++)for(let j=k+1;j<n;j++)a[i*n+j]-=v[i]*w[j]+w[i]*v[j];
      a[(k+1)*n+k]=beta;
    }
    let lo=Infinity,hi=Infinity;
    for(let i=0;i<n;i++){
      const left=i?Math.abs(a[i*n+i-1]):0,right=i+1<n?Math.abs(a[(i+1)*n+i]):0;
      lo=Math.min(lo,a[i*n+i]-left-right);
      hi=Math.min(hi,a[i*n+i]);
    }
    for(let k=0;k<80&&hi-lo>1e-13;k++){
      const x=(lo+hi)/2;
      let pivot=a[0]-x;
      for(let i=1;i<n&&pivot>0;i++)pivot=a[i*n+i]-x-a[i*n+i-1]**2/pivot;
      if(pivot<=0)hi=x;else lo=x;
    }
    return hi;
  }
  function run(input,progress){
    const {atoms,charge=0,basisSet='sto-3g',shots=4096,repeats=4,seed=123,maxDeterminants=100,amplitudeScale=2.5}=input;
    const space=activeSpace(input),random=generator(seed);
    requireValue(integer(shots,1,100000)&&integer(repeats,1,16)&&integer(maxDeterminants,1,400),
      'Use 1–100000 shots, 1–16 repeats and 1–400 determinants.');
    requireValue(Number.isFinite(amplitudeScale)&&amplitudeScale>=.1&&amplitudeScale<=10,'Use an amplitude scale of 0.1–10.');
    progress?.({stage:'rhf',done:0,total:repeats});
    const mf=Chem.run({atoms,charge,basisSet,method:'rhf',includeIntegrals:true});
    const model=hamiltonian(mf,space),{d,H,dets}=model;
    const {cdf,rotations,psi}=ansatz(model,amplitudeScale);
    const bitstring=i=>dets[i].toString(2).padStart(space.qubits,'0');
    const cache=new Map(),runs=[];
    const circuit=globalThis.NitrogenCircuit?.prepare(Array.from(psi,x=>x*x),true);
    const twoQubitGates=circuit?.gates.filter(g=>g[0]==='cx').length;
    const request=input.hardware&&Quantum.job('SQD',shots,[atoms.map(a=>[a.el,a.x,a.y,a.z]),charge,basisSet,space.occupied,space.virtual]);
    if(input.hardware){
      requireValue(mf.converged,'RHF did not converge.');
      const code=NitrogenCircuit.qasm({circuit,cfg:{ansatz:'SQD'}},{space,labels:range(d,bitstring)});
      for(let i=0;i<repeats;i++)Quantum.addCircuit(request,'batch-'+(i+1),code,circuit.qubits);
      if(input.hardware==='prepare')return request;
    }
    function solve(ids){
      const key=ids.join(',');
      if(!cache.has(key))cache.set(key,lowest(H,d,ids));
      return cache.get(key);
    }
    for(let repeat=0;repeat<repeats;repeat++){
      const histogram=new Uint32Array(d);
      const rejected=input.hardware?Quantum.measured(request,input.hardware,repeat,circuit.map,histogram).rejected:0;
      if(!input.hardware)for(let k=0;k<shots;k++){
        const u=random();
        let lo=0,hi=d-1;
        while(lo<hi){const mid=(lo+hi)>>>1;if(u<cdf[mid])hi=mid;else lo=mid+1}
        histogram[lo]++;
      }
      const observed=range(d,i=>i).filter(i=>histogram[i]).sort((a,b)=>histogram[b]-histogram[a]||a-b);
      const ids=[0,...observed.filter(i=>i!==0).slice(0,maxDeterminants-1)].sort((a,b)=>a-b);
      runs.push({shots:shots-rejected,rejected,distinct:observed.length,dimension:ids.length,energy:solve(ids),
        counts:Object.fromEntries(observed.map(i=>[bitstring(i),histogram[i]])),
        selected:ids.map(bitstring)});
      progress?.({stage:'sqd',done:repeat+1,total:repeats});
    }
    const exactEnergy=solve(range(d,i=>i));
    const energy=Math.min(...runs.map(x=>x.energy));
    requireValue(Number.isFinite(energy)&&Number.isFinite(exactEnergy)&&energy>=exactEnergy-1e-8&&energy<=mf.energy+1e-8,
      'The sampled energy is outside the variational bounds.');
    const meanEnergy=runs.reduce((t,r)=>t+r.energy,0)/repeats;
    const standardDeviation=repeats>1?Math.sqrt(runs.reduce((t,r)=>t+(r.energy-meanEnergy)**2,0)/(repeats-1)):null;
    const probabilities=Object.fromEntries(range(d,i=>i).filter(i=>psi[i]**2>1e-16).map(i=>[bitstring(i),psi[i]**2]));
    return {format:'aether.sqd.v1',twoQubitGates,measurements:input.hardware,energyUnit:'Ha',energy,exactEnergy,hfEnergy:mf.energy,
      meanEnergy,standardDeviation,error:energy-exactEnergy,space,atoms,charge,basisSet,runs,
      settings:{shots,repeats,seed,maxDeterminants,amplitudeScale,occupied:input.occupied||0,virtual:input.virtual||0},
      preparation:{type:'fermionic doubles and residual singles',reference:bitstring(0),rotations,probabilities}};
  }
  function shotVQE({hardware,distance=.74,shots=4096,seed=123,steps=20}={},progress){
    const random=generator(seed);
    requireValue(integer(shots,2,100000)&&integer(steps,1,100),'Use 2–100000 shots and 1–100 updates.');
    requireValue(Number.isFinite(distance)&&distance>=.3&&distance<=5,'Use an H₂ bond length of 0.30–5 Å.');
    const benchmark=Quantum.run(distance),h=benchmark.hamiltonian;
    const rate=.75/(Math.abs(h.x)+Math.abs(h.z));
    function measure(theta){
      function counts(mean){
        const p=(1+mean)/2;
        let zero=0;
        for(let k=0;k<shots;k++)if(random()<p)zero++;
        return {0:zero,1:shots-zero};
      }
      const observations={x:counts(Math.sin(theta)),z:counts(Math.cos(theta))};
      return {...Quantum.fromCounts(benchmark,observations),counts:observations};
    }
    let theta=0;
    const history=[];
    for(let i=0;i<steps;i++){
      const plus=measure(theta+Math.PI/2),minus=measure(theta-Math.PI/2);
      const gradient=(plus.energy-minus.energy)/2;
      history.push({theta,gradient,plus:plus.energy,minus:minus.energy,energy:(measure(theta)).energy});
      theta-=rate*gradient/Math.sqrt(1+i*.1);
      progress?.({stage:'vqe',done:i+1,total:steps});
    }
    let last;
    if(hardware){
      const request=Quantum.job('VQE',shots,[distance,steps,seed]);
      for(const axis of ['X','Z'])Quantum.addCircuit(request,axis,Quantum.circuit(distance,theta,axis),1);
      if(hardware==='prepare')return request;
      const counts={x:Quantum.measured(request,hardware,0).counts,z:Quantum.measured(request,hardware,1).counts};
      last={...Quantum.fromCounts(benchmark,counts),counts};
    }else last=measure(theta);
    return {format:'aether.vqe.shots.v1',twoQubitGates:0,measurements:hardware,distance,shots,seed,steps,theta,history,energyUnit:'Ha',
      energy:last.energy,standardError:last.standardError,exactEnergy:benchmark.exactEnergy,hfEnergy:benchmark.hfEnergy,
      idealAtTheta:h.i+h.x*Math.sin(theta)+h.z*Math.cos(theta),totalShots:shots*(6*steps+2),counts:last.counts};
  }
  // Build each Hamiltonian from the actual coordinates, never from an
  // archived PES. The exact-sector energy is evaluated after selection.
  function activeRun(input,progress){
    const space=activeSpace(input);
    const {atoms,charge=0,basisSet='sto-3g',shots=4096,seed=123,batch=4,steps=5,initial=4,
      design={},tex=ENExpression.standard,scan=null}=input;
    requireValue(integer(shots,1,100000),'Use 1–100000 measurements.');
    requireValue(integer(seed,0,2147483647),'Use a seed between 0 and 2147483647.');
    const score=ENExpression.parse(tex).score;
    const {fixed=0,moving=1,from,to}=scan||{},points=scan?scan.points:1;
    const length=(a,b)=>Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z);
    if(scan)requireValue(integer(points,2,200)&&[from,to].every(x=>Number.isFinite(x)&&x>=.3&&x<=10)&&from<to&&
      fixed!==moving&&[fixed,moving].every(i=>integer(i,0,atoms.length-1))&&length(atoms[fixed],atoms[moving])>1e-6,
      'Select two different atoms and 2–200 points with 0.3 ≤ start < end ≤ 10 Å.');
    const request=input.hardware&&Quantum.job('AS-SQD',shots,[atoms.map(a=>[a.el,a.x,a.y,a.z]),charge,basisSet,scan&&[fixed,moving,from,to,points]]);
    const reference=scan?length(atoms[fixed],atoms[moving]):0;
    const rows=[];
    for(let point=0;point<points;point++){
      const r=scan?from+(to-from)*point/(points-1):atoms.length>=2?length(atoms[0],atoms[1]):0;
      const xyz=atoms.map(atom=>({...atom}));
      if(scan)for(const c of ['x','y','z'])xyz[moving][c]=atoms[fixed][c]+(atoms[moving][c]-atoms[fixed][c])*r/reference;
      progress?.({stage:'RHF',done:point,total:points});
      const mf=Chem.run({atoms:xyz,charge,basisSet,method:'rhf',includeIntegrals:true});
      requireValue(mf.converged,'Unconverged RHF at point '+(point+1));
      const {d,H,dets}=hamiltonian(mf,space);
      const labels=dets.map(x=>x.toString(2).padStart(space.qubits,'0'));
      const problem={space,H,dets,labels,r};
      const plan=NitrogenCircuit.compile(problem,design);
      const random=generator((seed+point*1009)&0x7fffffff),counts=new Uint32Array(d);
      let rejected=0;
      if(request){
        Quantum.addCircuit(request,'point-'+(point+1),NitrogenCircuit.qasm(plan,problem),plan.circuit.qubits);
        if(input.hardware==='prepare')continue;
        rejected=Quantum.measured(request,input.hardware,point,plan.circuit.map,counts,points).rejected;
      }
      let sum=0;
      const cdf=plan.simulated.map(p=>sum+=p);
      requireValue(Math.abs(sum-1)<1e-10,'Circuit normalization failed.');
      if(!request)for(let j=0;j<shots;j++){
        let a=0,b=d-1;
        const u=random();
        while(a<b){const i=(a+b)>>>1;if(u<cdf[i])b=i;else a=i+1}
        counts[a]++;
      }
      const {history,initialBits}=ActiveSQD.molecular({H,labels,counts,seed,batch,steps,initial,score,r});
      const baseline=tex===ENExpression.standard?history:ActiveSQD.molecular({H,labels,counts,seed,batch,steps,initial,
        score:ENExpression.parse(ENExpression.standard).score,r}).history;
      const last=history.at(-1),exactEnergy=lowest(H,d,range(d,i=>i));
      requireValue(last.energy>=exactEnergy-1e-8&&last.energy<=history[0].energy+1e-8,'AS-SQD variational check failed.');
      rows.push({r,atoms:xyz,energy:last.energy,standard:baseline.at(-1).energy,plain:history[0].energy,hf:mf.energy,exactEnergy,error:last.energy-exactEnergy,
        iterations:mf.iterations,history,initialBits,retained:plan.kept,rawGates:plan.raw,gates:plan.circuit.gates.length,
        rejected,rawTwoQubitGates:plan.rawTwoQubitGates,twoQubitGates:plan.twoQubitGates,samplingQubits:plan.circuit.qubits,preparationError:plan.error,qasm:NitrogenCircuit.qasm(plan,problem),
        counts:Object.fromEntries(labels.flatMap((label,i)=>counts[i]?[[label,counts[i]]]:[]))});
      progress?.({stage:'AS-SQD',done:point+1,total:points,energy:last.energy});
    }
    if(input.hardware==='prepare')return request;
    return {format:'aether.molecular-as-sqd.v1',unit:'Ha',basisSet,space,rows,settings:input,backend:request?'External measurement counts':'Aether statevector',
      standardError:rows.reduce((s,row)=>s+Math.abs(row.standard-row.exactEnergy),0)/rows.length,
      meanError:rows.reduce((s,row)=>s+Math.abs(row.error),0)/rows.length};
  }
  globalThis.SQD=Object.freeze({run,activeSpace,shotVQE,activeRun,comparison:Object.freeze({hamiltonian,lowest,ansatz,generator})});
})();
