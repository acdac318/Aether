// Molecular derivatives in Å and Hartree. See docs/dynamics.md.
;(() => {
  'use strict';
  const {sqrt,hypot,abs,exp,log,PI,max,min} = Math;
  const mass = {H:1.008,He:4.0026,Li:6.94,Be:9.0122,B:10.81,C:12.011,N:14.007,
    O:15.999,F:18.998,Ne:20.180,Na:22.990,Mg:24.305,Al:26.982,Si:28.085,P:30.974,S:32.06,Cl:35.45,Ar:39.95};
  const h=6.62607015e-34, k=1.380649e-23, c=299792458, NA=6.02214076e23;
  const u=1.66053906892e-27, Eh=4.359744722206e-18, R=NA*k;
  const wave=sqrt(Eh/(1e-20*u))/(2*PI*c*100);
  const range=(n,f)=>Array.from({length:n},(_,i)=>f(i));
  const zero=n=>range(n,()=>0);
  const identity=n=>range(n,i=>range(n,j=>+(j===i)));
  const dot=(a,b)=>a.reduce((sum,x,i)=>sum+x*b[i],0);
  const add=(a,b,t=1)=>a.map((v,i)=>v+t*b[i]);
  const times=(a,t)=>a.map(x=>x*t);
  const cross=([a,b,c],[x,y,z])=>[b*z-c*y,c*x-a*z,a*y-b*x];
  const unit=v=>times(v,1/hypot(...v));
  const compact=atoms=>atoms.flatMap(a=>[a.x,a.y,a.z]);
  const massOf=a=>{
    if(a.mass===undefined)return mass[a.el];
    if(!Number.isFinite(a.mass)||a.mass<1||a.mass>320)throw Error('Check isotope mass in u.');
    return a.mass;
  };
  const unpack=(atoms,v)=>atoms.map(({el,mass},i)=>({el,...(mass===undefined?{}:{mass}),x:v[3*i],y:v[3*i+1],z:v[3*i+2]}));
  const maxNorm=v=>max(...v.map(abs));
  function check(ok,msg) { if(!ok) throw Error(msg); }

  // Symmetric cyclic Jacobi diagonalization with orthonormal eigenvectors.
  function eigen(a) {
    const n=a.length, b=a.map(row=>row.slice()), v=identity(n);
    for(let sweep=0;sweep<100;sweep++) {
      let settled=true;
      for(let p=0;p<n;p++)for(let q=p+1;q<n;q++) {
        const off=b[p][q];
        if(abs(off)<1e-13)continue;
        settled=false;
        const tau=(b[q][q]-b[p][p])/(2*off);
        const t=(tau<0?-1:1)/(abs(tau)+hypot(1,tau)), cs=1/sqrt(1+t*t), sn=t*cs;
        b[p][p]-=t*off; b[q][q]+=t*off; b[p][q]=b[q][p]=0;
        for(let j=0;j<n;j++) {
          if(j!==p && j!==q){
            const x=b[p][j],y=b[q][j];
            b[j][p]=b[p][j]=cs*x-sn*y;
            b[j][q]=b[q][j]=sn*x+cs*y;
          }
          const x=v[p][j],y=v[q][j];
          v[p][j]=cs*x-sn*y; v[q][j]=sn*x+cs*y;
        }
      }
      if(settled)return v.map((vector,i)=>({vector,value:b[i][i]})).sort((x,y)=>x.value-y.value);
    }
    throw Error('行列の対角化が収束しませんでした。');
  }

  function centered(x,masses) {
    const total=masses.reduce((a,b)=>a+b,0);
    const center=range(3,k=>masses.reduce((sum,m,i)=>sum+x[3*i+k]*m,0)/total);
    return masses.map((_,i)=>add(x.slice(3*i,3*i+3),center,-1));
  }
  function inertia(r,masses) {
    const tensor=range(3,i=>range(3,j=>r.reduce((s,a,k)=>s+masses[k]*((i===j?dot(a,a):0)-a[i]*a[j]),0)));
    return eigen(tensor);
  }

  // Complement of the translation and rotation vectors. Masses equal to 1
  // yield ordinary Cartesian search directions for geometry optimization.
  function subspace(x,masses,constraints) {
    const positions=centered(x,masses), roots=masses.map(sqrt), axes=inertia(positions,masses);
    const rows=[];
    function insert(vec) {
      for(let pass=0;pass<2;pass++) for(const row of rows) vec=add(vec,row,-dot(row,vec));
      if(hypot(...vec)>1e-8)rows.push(unit(vec));
    }
    if(constraints){
      for(const i of constraints.fixed)for(let j=0;j<3;j++)insert(range(x.length,k=>+(k===3*i+j)));
      for(const {i,j} of constraints.distances){
        const v=range(3,d=>x[3*i+d]-x[3*j+d]);
        insert(range(x.length,k=>v[k%3]*(Math.floor(k/3)===i?1:Math.floor(k/3)===j?-1:0)));
      }
    }
    if(!constraints?.fixed.length){
    for(const e of identity(3))insert(roots.flatMap(m=>times(e,m)));
    for(const axis of axes)if(axis.value>1e-10*axes[2].value)
      insert(positions.flatMap((r,i)=>times(cross(axis.vector,r),roots[i])));
    }
    const rigid=rows.length;
    for(const v of identity(x.length))if(rows.length<x.length)insert(v);
    check(rows.length===x.length,'内部自由度を決定できません。構造を確認してください。');
    return rows.slice(rigid).map(q=>q.map((a,i)=>a/roots[Math.floor(i/3)]));
  }

  // Count proper rotations preserving both nuclear labels and positions.
  function symmetryNumber(r,atoms,linear) {
    // Keep the historical center of mass, isotope convention and tolerance.
    // If the approximate operations are inconsistent, request an explicit
    // symmetry number rather than using a non-group to adjust entropy.
    if(!globalThis.MolecularSymmetry&&typeof require==='function')require('./molecular-symmetry.js');
    if(globalThis.MolecularSymmetry&&!linear){
      const report=MolecularSymmetry.analyze(r.map(([x,y,z])=>({x,y,z})),
        {origin:[0,0,0],labels:atoms.map(a=>a.el+'|'+massOf(a)),tol:.002,exact:true});
      if(report.linear)throw Error('Near-linear molecule. Please supply the rotational symmetry number.');
      return report.sigma;
    }
    const match=probes=>probes.every((v,i)=>r.some((p,j)=>atoms[j].el===atoms[i].el && massOf(atoms[j])===massOf(atoms[i]) && hypot(...add(v,p,-1))<.002));
    if(linear)return match(r.map(v=>times(v,-1))) ? 2 : 1;
    const farthest=f=>r.reduce((i,p,j)=>f(p)>f(r[i])?j:i,0);
    const a=farthest(p=>dot(p,p)),b=farthest(p=>hypot(...cross(r[a],p)));
    function frame(i,j) {
      const e=unit(r[i]), n=unit(cross(r[i],r[j]));
      return [e,cross(n,e),n];
    }
    const ref=frame(a,b), coords=r.map(p=>ref.map(v=>dot(p,v)));
    let order=0;
    for(let i=0;i<r.length;i++)for(let j=0;j<r.length;j++) {
      if(i===j||atoms[i].el!==atoms[a].el||atoms[j].el!==atoms[b].el||hypot(...cross(r[i],r[j]))<1e-7)continue;
      const test=frame(i,j);
      if(match(coords.map(p=>range(3,k=>p.reduce((sum,v,u)=>sum+v*test[u][k],0)))))order++;
    }
    return max(1,order);
  }

  function thermochemistry({atoms,energy,frequencies,multiplicity=1,temperature=298.15,pressure=101325,symmetry=0}) {
    check(Number.isFinite(temperature)&&temperature>0 && Number.isFinite(pressure)&&pressure>0,
      '温度と圧力には正の数値を入力してください。');
    check(Number.isSafeInteger(symmetry)&&symmetry>=0,'回転対称数は正の整数か自動判定の 0 を指定してください。');
    const weights=atoms.map(massOf),positions=centered(compact(atoms),weights);
    const moments=inertia(positions,weights).map(m=>m.value);
    const linear=moments[0]<=moments[2]*1e-10,rot=linear?2:3;
    check(atoms.length>=2 && frequencies.length===3*atoms.length-rot-3 && frequencies.every(v=>Number.isFinite(v)&&v>0),
      '正の振動数が全モードについて必要です。');
    const sigma=symmetry || symmetryNumber(positions,atoms,linear);
    const temp=temperature, massKg=weights.reduce((a,b)=>a+b,0)*u;
    const qt=(2*PI*massKg*k*temp/(h*h))**1.5*k*temp/pressure;
    const q=moments.map(I=>8*PI**2*I*u*1e-20*k*temp/(h*h));
    const qr=(linear?sqrt(q[1]*q[2]):sqrt(PI*q[0]*q[1]*q[2]))/sigma;
    let zpe=0, thermal=0, entropy=R*(log(qt)+2.5+log(qr)+rot/2+log(multiplicity)), cp=R*(2.5+rot/2);
    for(const freq of frequencies) {
      const quantum=h*c*100*freq, x=quantum/(k*temp), a=exp(-x), b=-Math.expm1(-x);
      zpe+=quantum/(2*Eh);
      thermal+=quantum/Eh*a/b;
      entropy+=R*(x*a/b-log(b));
      cp+=R*x*x*a/(b*b);
    }
    const internal=energy+zpe+thermal+(1.5+rot/2)*k*temp/Eh;
    const enthalpy=internal+k*temp/Eh, gibbs=enthalpy-temp*entropy/(NA*Eh);
    check([internal,entropy,enthalpy,gibbs,cp].every(Number.isFinite),'指定条件で熱力学量を求められません。');
    return {temperature,pressure,symmetry:sigma,linear,zpe,internal,enthalpy,entropy,gibbs,cp};
  }

  function spectrum(modes,{fwhm=20,step=2,limit}={}) {
    const peaks=modes.filter(m=>m.frequency>0 && m.intensity>0);
    const end=limit??max(4000,Math.ceil((max(0,...modes.map(m=>m.frequency))+3*fwhm)/500)*500);
    check(fwhm>0 && Number.isFinite(fwhm) && step>0 && end>0 && end/step<1e6,'スペクトルの幅と範囲を確認してください。');
    const a=4*log(2)/(fwhm*fwhm), height=sqrt(a/PI);
    // Outside this interval exp(-x) is already zero in binary64. Keep the
    // same summation order per sample, including every subnormal value.
    const count=Math.floor(end/step)+1,values=new Float64Array(count);
    const radius=sqrt(750/a);
    for(const m of peaks){
      const scale=m.intensity*height,center=m.frequency;
      const bounded=Number.isFinite(scale)&&Number.isFinite(center)&&Number.isFinite(radius)&&Number.isFinite(step);
      const from=bounded?max(0,Math.floor((center-radius)/step)-1):0;
      const to=bounded?min(count,Math.ceil((center+radius)/step)+2):count;
      for(let i=from;i<to;i++)values[i]+=scale*exp(-a*(i*step-center)**2);
    }
    return range(count,i=>({frequency:i*step,intensity:values[i]}));
  }

  // BFGS in Cartesian space with projected numerical gradients and
  // backtracking. Never accept a point for which the SCF failed.
  // Project finite steps back onto the prescribed-distance manifold.
  function project(x, constraints){
    if(!constraints)return x;
    const {fixed,distances}=constraints;
    for(let iter=0;iter<100;iter++){
      let residual=0;
      for(const {i,j,value} of distances){
        const v=range(3,d=>x[3*i+d]-x[3*j+d]),r=hypot(...v),a=+!fixed.includes(i),b=+!fixed.includes(j);
        check(r>1e-8&&a+b>0,'固定原子と距離の拘束を確認してください。');
        const corr=(value/r-1)/(a+b);
        for(let d=0;d<3;d++){x[3*i+d]+=a*corr*v[d];x[3*j+d]-=b*corr*v[d]}
        residual=max(residual,abs(r-value));
      }
      if(residual<1e-10)return x;
    }
    throw Error('指定した距離を同時に満たせません。');
  }
  function* optimize(x, evaluate, trajectory, emit, maxSteps,constraints) {
    const n=x.length, unitMass=range(n/3,()=>1), h=.0002;
    x=project(x,constraints);
    let B=identity(n), previous=null, current=evaluate(x);
    for(let i=0;i<=maxSteps;i++) {
      const basis=subspace(x,unitMass,constraints);
      let g=zero(n);
      const values=yield {x,basis,h};
      let sample=0;
      for(const v of basis) {
        const slope=(values[sample++].energy-values[sample++].energy)/(2*h);
        g=add(g,v,slope);
      }
      const gradient=maxNorm(g);
      trajectory.push({x,energy:current.energy,gradient});
      emit({stage:'opt',iteration:i,maxSteps,gradient,energy:current.energy});
      if(gradient<1e-5)return {x,current,converged:true};
      if(i===maxSteps)break;
      if(previous) {
        const s=add(x,previous.x,-1), y=add(g,previous.g,-1), sy=dot(s,y);
        if(sy>1e-12) {
          const by=B.map(row=>dot(row,y)), scale=(1+dot(y,by)/sy)/sy;
          B=B.map((row,j)=>row.map((v,k)=>v+scale*s[j]*s[k]-(s[j]*by[k]+s[k]*by[j])/sy));
        } else B=identity(n);
      }
      const raw=B.map(row=>-dot(row,g));
      const d=basis.reduce((s,v)=>add(s,v,dot(v,raw)),zero(n));
      let accepted=false;
      for(let step=min(1,.16/maxNorm(d));step>=1e-7;step/=2) {
        const candidate=project(add(x,d,step),constraints);
        let value;
        try { value=evaluate(candidate); } catch { continue; }
        if(value.energy<=current.energy+1e-4*step*dot(d,g)) {
          previous={x,g}; x=candidate; current=value; accepted=true; break;
        }
      }
      if(!accepted)break;
    }
    return {x,current,converged:false};
  }

  // The order of these displacements is shared by the direct and parallel
  // samplers. Each worker calculates an independent SCF with unchanged inputs.
  function* displacements(x,basis,step){
    for(let i=0;i<basis.length;i++){
      const shift=t=>add(x,basis[i],step[i]*t);
      for(const k of [-2,-1,1,2])yield shift(k);
      for(let j=0;j<i;j++)for(const u of [1,-1])for(const v of [1,-1])
        yield add(shift(u),basis[j],step[j]*v);
    }
  }
  function vibrations(x,current,basis,step,sample) {
    const n=basis.length,H=range(n,()=>zero(n)),D=[];
    let slope=0;
    for(let i=0;i<n;i++) {
      const hi=step[i];
      const a=sample(),b=sample(),c=sample(),d=sample();
      const first=f=>(f(a)-8*f(b)+8*f(c)-f(d))/(12*hi);
      slope=max(slope,abs(first(p=>p.energy)));
      D.push(range(3,j=>first(p=>p.dipole[j])));
      H[i][i]=(-a.energy+16*b.energy-30*current.energy+16*c.energy-d.energy)/(12*hi*hi);
      for(let j=0;j<i;j++) {
        const hj=step[j];
        H[i][j]=H[j][i]=(sample().energy-sample().energy-sample().energy+sample().energy)/(4*hi*hj);
      }
    }
    return {...normalModes(H,D,basis,x.length),slope};
  }
  function normalModes(H,D,basis,size){
    const modes=eigen(H).map(({value,vector})=>{
      const frequency=Math.sign(value)*sqrt(abs(value))*wave;
      const dm=vector.reduce((s,x,i)=>add(s,D[i],x),zero(3));
      const displacements=vector.reduce((s,x,i)=>add(s,basis[i],x),zero(size));
      const intensity=42.2561*dot(dm,dm);
      return {frequency,dipoleDerivative:dm,intensity: intensity<1e-10?0:intensity, reducedMass:1/dot(displacements,displacements),displacements};
    });
    return {modes,hessian:H,directions:basis};
  }

  // Only use identical local Hamiltonians. In particular, the two LDA
  // solvers have different quadratures and the analytic MP2 is all-electron.
  class DerivativeFailure extends Error {}
  // Energy cannot distinguish degenerate UHF roots. In the same AO basis,
  // half the squared distance between two spin projectors is the sum of
  // sin² of the occupied-space angles, independent of orbital phases.
  function spinProjectorDistance(reference,r){
    const n=r.n;
    check(r.na===reference.nAlpha&&r.nb===reference.nBeta&&r.overlap?.length===n*n&&
          r.density?.length===2,'Unverified UHF occupations.');
    let largest=0;
    for(let s=0;s<2;s++){
      const p=reference.restart.matrices[s],q=r.density[s];
      check(q?.length===n*n&&p.length===n*n,'Incompatible UHF density.');
      const ds=Chem.neo.matmul(q.map((x,i)=>x-p[i]),r.overlap);
      let d=0;
      for(let i=0;i<n;i++)for(let j=0;j<n;j++)d+=ds[i*n+j]*ds[j*n+i];
      largest=max(largest,.5*abs(d));
    }
    return largest;
  }
  function analytic(input){
    const {method='rhf',basisSet='sto-3g',charge=0,multiplicity=1,frozenCore=false}=input;
    const core=globalThis.AetherCore;
    if(!core||input.analyticGradients===false||input.tuning||input.custom||input.pointCharges?.length||input.quantum?.length||
       !['rhf','uhf','mp2','scs-mp2'].includes(method)||!Chem.basisSets.includes(basisSet)||
       !Number.isSafeInteger(charge)||!Number.isSafeInteger(multiplicity)||multiplicity<1||
       !core.supports(method,basisSet,frozenCore))return null;
    return (atoms,orbitals)=>{
      try{
        const n=Chem.countBasis(atoms,basisSet);
        const electrons=atoms.reduce((s,a)=>s+Chem.atomicNumbers[a.el],0)-charge;
        check(n<=Chem.maxBasis&&electrons>0&&(!method.includes('mp2')||electrons<2*n),'Unsupported electron count or basis.');
        const spec={atoms,method,basisSet,charge,multiplicity,frozenCore};
        // Preserve the reference open-shell state search. A different
        // converged root must never be spliced into the force trajectory.
        const ref=method==='uhf'?Chem.uhfGradientReference({...spec,restart:orbitals}):null;
        const r=core.point({...spec,screening:1e-14,gradient:true,gradientCutoff:1e-12,tolerance:1e-10,energyTolerance:1e-12,
          ...(ref?{restart:ref.restart}:{orbitals})});
        check(r.converged&&Number.isFinite(r.energy)&&r.gradient?.length===atoms.length*3&&
              r.gradient.every(Number.isFinite)&&r.dipole?.length===3&&r.dipole.every(Number.isFinite)&&
              (!ref||(ref.converged&&abs(ref.energy-r.energy)<1e-9)),'Unverified analytic gradient.');
        if(ref){
          ref.projectorDistanceSquared=spinProjectorDistance(ref,r);
          check(ref.projectorDistanceSquared<1e-9,'The UHF occupied space changed during the force calculation.');
        }
        return {...r,reference:ref};
      }catch(error){throw new DerivativeFailure(error.message)}
    };
  }

  function run(input,onProgress=()=>{},onSCF,pool) {
    const {atoms,charge=0,multiplicity=1,method='rhf',basisSet='sto-3g',frozenCore=false,
           task='optfreq',temperature=298.15,pressure=101325,symmetry=0,maxSteps=40,fixed=[],distances=[]}=input;
    check(['optfreq','opt','freq'].includes(task),'計算の種類を確認してください。');
    check(Array.isArray(atoms)&&atoms.length>=2 && atoms.every(a=>Object.hasOwn(mass,a?.el)),
      '2 原子以上で、対応する元素の構造を指定してください。');
    check(Number.isInteger(maxSteps)&&maxSteps>=1&&maxSteps<=200,'最適化の上限は 1〜200 回です。');
    const valid=i=>Number.isInteger(i)&&i>=0&&i<atoms.length;
    check(Array.isArray(fixed)&&fixed.every(valid)&&Array.isArray(distances)&&distances.every(v=>v&&valid(v.i)&&valid(v.j)&&v.i!==v.j&&Number.isFinite(v.value)&&v.value>=.15&&v.value<=100),'拘束の原子番号か距離が無効です。');
    const constraints=fixed.length||distances.length?{fixed,distances}:null;
    check(!constraints||task==='opt','拘束付き計算には構造最適化を指定してください。');
    const warnings=[], history=[];
    let evaluations=0,scfCycles=0,geometryTrials=0;
    const evaluate=x=>{
      const r=Chem.run({atoms:unpack(atoms,x),charge,multiplicity,method,basisSet,frozenCore},onSCF&&((p)=>onSCF(p,evaluations+1)));
      scfCycles+=r.iterations;
      evaluations++;
      return {energy:r.energy,dipole:r.dipole};
    };
    const emit=p=>onProgress({...p,evaluations});
    const start=compact(atoms);
    // Run both signs of each projected gradient component independently.
    // BFGS, line search and reductions still run in the original order.
    function parallel(points,after){
      const spec={charge,multiplicity,method,basisSet,frozenCore},start=evaluations;
      return pool(()=>{
        const p=points.next();
        return p.done?null:{...spec,atoms:unpack(atoms,p.value)};
      },(i,r)=>{
        evaluations++;scfCycles+=r.iterations;
        if(onSCF)r.energies.forEach((energy,j)=>onSCF({iteration:j+1,energy},start+i+1,j+1===r.iterations));
        after?.();
      });
    }
    const point=analytic(input);
    if(point&&(task==='freq'||globalThis.InternalOpt)){
      const derivative=(x,orbitals)=>{
        const r=point(unpack(atoms,x),orbitals);
        for(const p of [r.reference,r])if(p){
          evaluations++;scfCycles+=p.diagnostics?.totalCycles??p.iterations;
          onSCF?.({iteration:p.iterations,energy:p.energy},evaluations,true);
        }
        return r;
      };
      try{
        if(task==='freq')return finishGeometry({x:start,current:derivative(start),converged:null},derivative);
        const B=AetherCore.BOHR,initial=project(start.slice(),constraints);
        let seed;
        const r=InternalOpt.minimise({
          symbols:atoms.map(a=>a.el),x:initial.map(v=>v/B),gmax:1e-5*B,maxSteps,fixed,distances,
          solve:y=>{
            geometryTrials++;
            const p=derivative(Array.from(y,v=>v*B),seed);
            return {...p,gradient:Float64Array.from(p.gradient,v=>v*B)};
          },
          accept:(y,state,i)=>{
            // UHF must keep the occupied state across steps. Give the
            // reference stability search only the accepted spin densities.
            seed=state.reference?.restart??state.orbitals;
            const gradient=maxNorm(state.gradient)/B;
            history.push({x:Array.from(y,v=>v*B),energy:state.energy,gradient});
            emit({stage:'opt',iteration:i,maxSteps,gradient,energy:state.energy});
          }
        });
        const x=Array.from(r.x,v=>v*B);
        // InternalOpt works in bohr. Recheck in the requested Cartesian
        // tangent space, including any fixed centres and distances.
        const g=Array.from(r.gradient,v=>v/B);
        const tangent=subspace(x,atoms.map(()=>1),constraints);
        const residual=maxNorm(tangent.reduce((s,v)=>add(s,v,dot(g,v)),zero(x.length)));
        check(r.converged&&residual<1e-5&&fixed.every(i=>[0,1,2].every(d=>abs(x[3*i+d]-start[3*i+d])<1e-10))&&
          distances.every(({i,j,value})=>abs(hypot(...[0,1,2].map(d=>x[3*i+d]-x[3*j+d]))-value)<1e-7),
          'Unverified constrained minimum.');
        history.at(-1).gradient=residual;
        return finishGeometry({x,current:{...r,gradient:g},converged:true},derivative);
      }catch(error){
        // Restart from the original structure. Never mix a partial Hessian,
        // accepted steps or MP2 dipoles from different implementations.
        history.length=0;
        warnings.push('Using numerical derivatives from the original geometry. '+error.message);
      }
    }
    if(task==='freq')return finishGeometry({x:start,current:evaluate(start),converged:null});
    const solver=optimize(start,evaluate,history,emit,maxSteps,constraints);
    function advance(values){
      for(;;){
        const step=solver.next(values);
        if(step.done)return finishGeometry(step.value);
        const {x,basis,h}=step.value;
        function* pairs(){for(const v of basis){yield add(x,v,h);yield add(x,v,-h)}}
        if(pool&&basis.length)return parallel(pairs()).then(batch=>{
          check(batch.length===basis.length*2,'Incomplete numerical gradient');
          return advance(batch);
        });
        values=Array.from(pairs(),evaluate);
      }
    }
    return advance();
    function finishGeometry({x,current,converged},derivative){
      const result={atoms:unpack(atoms,x),energy:current.energy,converged,trajectory:history.map(({x,...v})=>({...v,atoms:unpack(atoms,x)})),
        method,basisSet,frozenCore,charge,multiplicity,task,constraints,modes:[],frequencies:[],thermo:null,warnings};
      result.derivatives=derivative?'aether-core-analytic':'chem-energy-differences';
      if(derivative&&task!=='freq'){
        result.optimization={coordinates:'internal',evaluations:geometryTrials,
          accepted:history.length-1,rejected:geometryTrials-history.length};
      }
      if(derivative&&current.reference){
        const ref=current.reference;
        const spin=(multiplicity-1)/2,excess=ref.spinSquared-spin*(spin+1);
        result.electronicState={spinSquared:ref.spinSquared,spinExcess:excess,
          projectorDistanceSquared:ref.projectorDistanceSquared,
          stability:ref.stateSearch?.status??'unchecked',referenceEnergyHa:ref.energy};
        if(excess>.05)warnings.push('Check spin contamination before interpreting this UHF structure.');
        if(ref.stateSearch?.status==='unstable')warnings.push('The UHF stability test found a lower electronic direction.');
      }
      if(converged===false) warnings.push('構造最適化が収束しませんでした。最終試行点を表示します。振動・熱化学は計算していません。');
      function finish(vib){
        result.evaluations=evaluations;
        result.scfCycles=scfCycles;
        if(!vib)return result;
        Object.assign(result,vib);
        result.frequencies=vib.modes.map(m=>m.frequency);
        const imaginary=result.frequencies.filter(v=>v<=0).length;
        result.stationary=vib.slope<5e-4;
        if(!result.stationary)warnings.push('勾配が残っています。振動・IR は参考値です。構造を最適化してください。');
        if(imaginary)warnings.push('虚振動またはゼロ振動が '+imaginary+' 件あります。極小構造の熱化学は表示しません。');
        if(result.stationary && !imaginary){
          result.thermo=thermochemistry({...result,temperature,pressure,symmetry});
          if(min(...result.frequencies)<100)warnings.push('100 cm⁻¹ 未満の振動は調和近似でエントロピーの誤差が大きくなり得ます。');
        }
        if(method.includes('mp2')&&!derivative)warnings.push('IR 強度は RHF 参照双極子による近似です。');
        return result;
      }
      if(task==='opt'||converged===false)return finish();
      const basis=subspace(x,atoms.map(massOf)),step=basis.map(d=>.0015/maxNorm(d));
      if(derivative){
        // Retain fourth-order central differences for dipoles and apply
        // the same stencil to gradients. Each displacement starts at x.
        const D=[],rows=basis.map((v,i)=>{
          const h=step[i],p=[-2,-1,1,2].map(k=>derivative(add(x,v,k*h),current.reference?.restart??current.orbitals));
          const diff=key=>p[0][key].map((a,j)=>(a-8*p[1][key][j]+8*p[2][key][j]-p[3][key][j])/(12*h));
          emit({stage:'freq',done:4*(i+1),total:4*basis.length});
          D.push(diff('dipole'));
          return diff('gradient');
        });
        const H=basis.map((u,i)=>basis.map((v,j)=>(dot(rows[i],v)+dot(rows[j],u))/2));
        const slope=max(0,...basis.map(v=>abs(dot(v,current.gradient))));
        return finish({...normalModes(H,D,basis,x.length),slope});
      }
      const total=2*basis.length*(basis.length+1);
      let done=0;
      const tick=()=>emit({stage:'freq',done:++done,total});
      const points=displacements(x,basis,step);
      if(pool&&total){
        return parallel(points,tick).then(values=>{
          check(done===total&&values.length===total,'Incomplete IR sample set');
          let i=0;
          return finish(vibrations(x,current,basis,step,()=>values[i++]));
        });
      }
      return finish(vibrations(x,current,basis,step,()=>{
        const res=evaluate(points.next().value);
        tick();return res;
      }));
    }
  }
  globalThis.Dynamics=Object.freeze({run,spectrum,thermochemistry,eigen,analytic,DerivativeFailure});
})();
