// Distances Å, time fs, masses u, energies kJ/mol. UI indices are converted to
// zero-based before entering this module. Pure JS, no DOM or network.
;(() => {
  'use strict';
  const R=.00831446261815324,EH=2625.499639,COULOMB=1389.35457644,UNIT=1e4;
  const symbols=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const masses=[0,1.008,4.002602,6.94,9.0121831,10.81,12.011,14.007,15.999,18.998403,20.1797,22.989769,24.305,26.981538,28.085,30.973762,32.06,35.45,39.95];
  const radii=[0,.32,.28,1.28,.96,.84,.76,.71,.66,.57,.58,1.66,1.41,1.21,1.11,1.07,1.05,1.02,1.06];
  const {exp,sqrt,hypot,round,abs,max,min,PI}=Math;
  const range=(n,f)=>Array.from({length:n},(_,i)=>f(i));
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  const finite=Number.isFinite,integer=Number.isSafeInteger;
  const dist=(a,b)=>hypot(a.x-b.x,a.y-b.y,a.z-b.z);
  const vec=(v,i)=>[v[3*i],v[3*i+1],v[3*i+2]];
  const xyz=(v,i,el)=>({el,x:v[i*3],y:v[3*i+1],z:v[3*i+2]});
  const ids=(a,n)=>Array.isArray(a)&&a.every(i=>integer(i)&&i>=0&&i<n)&&new Set(a).size===a.length;
  const vectors=(a,n)=>Array.isArray(a)&&a.length===n&&a.every(v=>v?.length===3&&v.every(finite));
  const defaults={mode:'md',dt:.25,steps:100,stride:1,seed:12345,temperature:298.15,thermostat:'nve',
    tau:50,box:0,removeCOM:true,method:'rhf',charge:0,multiplicity:1,basisSet:'sto-3g',frozenCore:false,
    qm:[],frozen:[],forceField:null,springs:[],anchors:[],motor:null};
  // Rotating targets are prescribed in the lab frame. The discrete protocol
  // work uses the change of the moving potential at the midpoint position.
  function restraints(s,x,f){
    const {springs,anchors,motor}=s,n=x.length/3;
    const triple=a=>Array.isArray(a)&&a.length===3&&a.every(finite);
    const stiffness=k=>finite(k)&&k>0;
    check(Array.isArray(springs)&&springs.length<=4096&&springs.every(v=>Array.isArray(v)&&v.length===4&&
      ids(v.slice(0,2),n)&&finite(v[2])&&v[2]>0&&stiffness(v[3])),'ばねの原子番号、自然長、力定数を確認してください。');
    check(Array.isArray(anchors)&&anchors.length<=4096&&anchors.every(v=>Array.isArray(v)&&v.length===5&&
      ids([v[0]],n)&&triple(v.slice(1,4))&&stiffness(v[4])),'アンカーの原子番号、座標、力定数を確認してください。');
    if(!springs.length&&!anchors.length&&!motor)return null;
    check(!s.box,'ばね・アンカー・回転駆動は周期境界に対応していません。');
    let axis,previous=null;
    if(motor){
      check(ids(motor.atoms,n)&&motor.atoms.length&&motor.atoms.every(i=>!s.frozen.includes(i))&&
        triple(motor.origin)&&triple(motor.axis)&&hypot(...motor.axis)>1e-10&&stiffness(motor.k)&&
        finite(motor.speed)&&abs(motor.speed*s.dt/1000)<180,'回転軸、速度、力定数、可動原子を確認してください。');
      const len=hypot(...motor.axis);
      axis=motor.axis.map(v=>v/len);
      const reference=motor.reference??motor.atoms.map(i=>vec(x,i));
      check(vectors(reference,motor.atoms.length),'回転駆動の基準座標が不正です。');
      s.motor={...motor,reference};
    }
    return (result,step)=>{
      let spring=0,anchor=0,drive=0,work=0;
      for(const [a,b,r0,k] of springs){
        const i=3*a,j=3*b,r=hypot(x[i]-x[j],x[i+1]-x[j+1],x[i+2]-x[j+2]);
        check(r>1e-7,'ばねの両端が一致しています。');
        for(let t=0;t<3;t++){
          const h=k*(r-r0)*(x[j+t]-x[i+t])/r;
          f[i+t]+=h;f[j+t]-=h;
        }
        spring+=.5*k*(r-r0)**2;
      }
      for(const a of anchors)for(let t=0;t<3;t++){
        const i=3*a[0]+t,delta=x[i]-a[1+t];
        anchor+=.5*a[4]*delta*delta;
        f[i]-=a[4]*delta;
      }
      if(motor){
        const theta=motor.speed*step*s.dt*PI/180000,c=Math.cos(theta),b=Math.sin(theta);
        const next=[];
        for(let j=0;j<motor.atoms.length;j++){
          const r=s.motor.reference[j].map((v,t)=>v-motor.origin[t]);
          const dot=r[0]*axis[0]+r[1]*axis[1]+r[2]*axis[2];
          for(let t=0;t<3;t++){
            const u=(t+1)%3,v=(t+2)%3,i=3*motor.atoms[j]+t;
            const target=motor.origin[t]+c*r[t]+b*(axis[u]*r[v]-axis[v]*r[u])+(1-c)*dot*axis[t];
            const delta=x[i]-target;
            f[i]-=motor.k*delta;
            drive+=.5*motor.k*delta*delta;
            if(previous){
              const p=previous[next.length];
              work-=.5*motor.k*(delta+p.delta)*(target-p.target);
            }
            next.push({delta,target});
          }
        }
        previous=next;
      }
      result.meta={...result.meta,spring,anchor,drive};
      result.potential+=spring+anchor+drive;
      return work;
    };
  }
  function run(input,progress=()=>{},forceProvider){
    return withGradient(input,(derivative)=>simulate(input,progress,forceProvider,derivative));
  }
  function withGradient(input,calculate){
    const settings=input.resume?.settings??input,atoms=input.resume?.atoms??input.atoms;
    // The existing free diatomic solver needs only a single pair of
    // displaced energies. Preserve it, classical MD and QM/MM unchanged.
    const point=settings.mode==='bomd'&&atoms?.length>2&&globalThis.Dynamics?.analytic?.(settings);
    if(!point)return calculate(null);
    try{return calculate(point)}
    catch(error){
      if(!(error instanceof Dynamics.DerivativeFailure))throw error;
      // Rebuild the trajectory from the same seed or checkpoint.
      const result=calculate(null);
      result.derivatives='chem-energy-differences';
      result.derivativeFallback=error.message;
      return result;
    }
  }
  function simulate(input,progress,forceProvider,derivative){
    const resume=input.resume;
    if(resume)check(resume.format==='aether.md.restart.v1'&&resume.settings,'MD の再開ファイルを選んでください。');
    const args=resume?{...resume.settings,atoms:resume.atoms,velocities:resume.velocities,steps:input.steps??resume.settings.steps}:input;
    const s=Object.fromEntries(Object.entries(defaults).map(([k,v])=>[k,args[k]??v]));
    const {atoms}=args,n=atoms?.length,d=3*n;
    check(Array.isArray(atoms)&&n>=1&&n<=256&&atoms.every(a=>symbols.indexOf(a?.el)>0&&[a.x,a.y,a.z].every(v=>finite(v)&&abs(v)<1e6)),'H〜Ar、1〜256 原子の座標を指定してください。');
    const {steps,dt,temperature,tau,thermostat,mode,box}=s;
    check(['md','bomd','qmmm','custom'].includes(mode)&&['nve','langevin','berendsen'].includes(thermostat),'計算の種類または温度制御が不正です。');
    check(finite(dt)&&dt>=.0001&&dt<=10&&integer(steps)&&steps>=1&&steps<=1e6&&integer(s.stride)&&s.stride>0,'時間刻みは 0.0001〜10 fs、ステップ数は 1〜100 万、記録間隔は正の整数です。');
    check(finite(temperature)&&temperature>=0&&temperature<=10000&&finite(tau)&&tau>=dt&&integer(s.seed),'温度は 0〜10000 K、緩和時間は時間刻み以上、乱数種は整数にしてください。');
    check(finite(box)&&(box===0||box>=4&&box<=10000&&mode==='md'),'周期境界は非荷電の古典系で、箱の一辺は 4〜10000 Å です。');
    check(ids(s.frozen,n)&&s.frozen.length<n&&ids(s.qm,n),'固定原子または QM 原子の番号を確認してください。');
    if(mode==='bomd')s.qm=range(n,i=>i);
    if(mode==='qmmm')check(s.qm.length>0&&s.qm.length<n,'QM と MM の両方に原子が必要です。');
    if(mode==='md')s.qm=[];
    if(mode==='custom')check(typeof forceProvider==='function','カスタム計算には力を返す関数が必要です。');
    const stride=max(s.stride,Math.ceil(steps/min(5000,Math.floor(180000/n))));
    const frozen=new Set(s.frozen),mobile=range(n,i=>i).filter(i=>!frozen.has(i));
    const removeCOM=s.removeCOM&&!s.frozen.length&&!s.anchors?.length&&!s.motor&&n>1;
    const dof=3*(mobile.length-Number(removeCOM));
    for(const a of atoms)check(a.mass===undefined||(finite(a.mass)&&a.mass>=1&&a.mass<=320),'Check isotope mass (u).');
    const mass=atoms.map(a=>UNIT*(a.mass??masses[symbols.indexOf(a.el)])),totalMass=mass.reduce((a,b)=>a+b,0);
    const thermal=mass.map(m=>sqrt(R*temperature/m));
    let seed=resume?resume.random:s.seed>>>0;
    const offset=resume?resume.step:0;
    if(resume)check(integer(offset)&&offset>=0&&integer(seed)&&seed>=0&&finite(resume.referenceEnergy)&&finite(resume.heat)&&vectors(args.velocities,n),'MD 再開状態に必要な値がありません。');
    // Mulberry32 and Box–Muller. Store the current state, not just the initial seed.
    function uniform(){
      let x=seed=(seed+0x6d2b79f5)>>>0;
      x=Math.imul(x^x>>>15,1|x);x^=x+Math.imul(x^x>>>7,61|x);
      return ((x^x>>>14)>>>0)+.5;
    }
    const gaussian=()=>sqrt(-2*Math.log(uniform()/4294967296))*Math.cos(2*PI*uniform()/4294967296);
    const x=new Float64Array(atoms.flatMap(a=>[a.x,a.y,a.z])),v=new Float64Array(d),f=new Float64Array(d);
    const constrain=restraints(s,x,f);
    let motorWork=resume?.motorWork??0;
    check(finite(motorWork),'回転駆動の仕事が不正です。');
    const geometry=()=>atoms.map((a,i)=>({...a,...xyz(x,i,a.el)}));
    function center(){
      if(!removeCOM)return;
      for(let k=0;k<3;k++){
        let p=0;
        for(let i=0;i<n;i++)p+=mass[i]*v[3*i+k];
        for(let i=k;i<d;i+=3)v[i]-=p/totalMass;
      }
    }
    function kinetic(){
      let k=0;
      for(let i=0;i<d;i+=3)k+=mass[i/3]*(v[i]*v[i]+v[i+1]*v[i+1]+v[i+2]*v[i+2]);
      return k*.5;
    }
    function scale(speed){for(let j=0;j<d;j++)v[j]*=speed}
    if(args.velocities){
      check(vectors(args.velocities,n),'各原子の初速度を Å/fs の 3 成分で指定してください。');
      for(const i of mobile)v.set(args.velocities[i],3*i);
      if(!resume)center();
    } else if(temperature){
      for(const i of mobile)for(let j=3*i;j<3*i+3;j++)v[j]=thermal[i]*gaussian();
      center();
      scale(sqrt(dof*R*temperature/(2*kinetic())));
    }
    const stats={electronicEvaluations:0},start=performance.now();
    const evaluate=mode==='custom'?step=>{
      const p=forceProvider(geometry(),step);
      check(vectors(p?.forces,n),'各原子の力を kJ/mol/Å の 3 成分で返してください。');
      p.forces.forEach((a,i)=>f.set(a,3*i));
      return {potential:p.potential,meta:p.meta};
    }:potential(s,atoms,x,f,stats,derivative);
    const frames=[],decay=exp(-dt/tau),noise=sqrt(1-decay*decay);
    let heat=resume?.heat??0,reference=resume?.referenceEnergy,largest=0,average=0,elapsed=0;
    function kick(){
      for(const i of mobile)for(let j=i*3;j<i*3+3;j++)v[j]+=dt*.5*f[j]/mass[i];
    }
    function drift(h){
      for(const i of mobile)for(let j=i*3;j<i*3+3;j++){
        x[j]+=h*v[j];
        if(box)x[j]-=box*round(x[j]/box);
      }
    }
    for(let i=0;i<=steps;i++){
      const step=i+offset;
      if(i){
        kick();
        if(thermostat==='langevin'){
          drift(.5*dt);
          const old=kinetic();
          for(const a of mobile)for(let j=3*a;j<3*a+3;j++)v[j]=decay*v[j]+noise*thermal[a]*gaussian();
          center();heat+=kinetic()-old;
          drift(.5*dt);
        }else drift(dt);
      }
      f.fill(0);
      const result=evaluate(step);
      if(constrain)motorWork+=constrain(result,step);
      if(i){
        kick();
        if(thermostat==='berendsen'){
          const old=kinetic();
          check(old>0||!temperature,'Berendsen 法は静止状態から昇温できません。Langevin 法を選んでください。');
          if(old>0)scale(sqrt(1+dt/tau*(dof*R*temperature/(2*old)-1)));
          heat+=kinetic()-old;
        }
      }
      const k=kinetic(),temp=2*k/(dof*R),total=result.potential+k;
      check(finite(total)&&temp<=1e8&&abs(total)<1e12,'発散を検出しました。初期構造と力場を確認し、時間刻みを短くしてください。');
      if(reference===undefined)reference=total;
      const error=total-reference-heat-motorWork;
      largest=max(largest,abs(error));average+=(temp-average)/(i+1);
      if(i%stride===0||i===steps){
        frames.push({step,time:dt*step,atoms:geometry(),temperature:temp,kinetic:k,total,heat,motorWork,error,...result});
      }
      if(!i||i===steps||i%max(1,Math.floor(steps/300))===0){
        const ms=performance.now()-start;
        if(!i||i===steps||ms>elapsed+70){
          elapsed=ms;
          progress({step:i,steps,time:step*dt,temperature:temp,total,error,ms,electronicEvaluations:stats.electronicEvaluations});
        }
      }
    }
    const restart={format:'aether.md.restart.v1',settings:s,atoms:geometry(),velocities:range(n,i=>vec(v,i)),
      step:steps+offset,random:seed,heat,motorWork,referenceEnergy:reference};
    return {format:'aether.md.v1',frames,restart,settings:s,dof,stride,referenceEnergy:reference,averageTemperature:average,
      maxEnergyError:largest,elapsedMs:performance.now()-start,...stats};
  }
  // Models are serialized explicitly, including all equilibrium parameters.
  function field(atoms,kind='network',qm=[]) {
    const n=atoms.length,charges=atoms.map(()=>0),sigma=charges.slice(),epsilon=charges.slice();
    const bonds=[],angles=[],q=new Set(qm);
    if(kind==='water'){
      const unused=new Set(range(n,i=>i).filter(i=>atoms[i].el==='H'));
      atoms.forEach(({el},i)=>{
        check(['O','H'].includes(el),'SPC/Fw は水だけの系で使用できます。');
        charges[i]=el==='O'?-.82:.41;
        if(el==='O'){
          sigma[i]=3.1655;epsilon[i]=.6502;
          const near=[...unused].filter(j=>dist(atoms[i],atoms[j])<1.25);
          check(near.length===2&&near.every(j=>q.has(j)===q.has(i)),'各酸素の 1.25 Å 以内に同じ領域の水素が 2 個必要です。');
          near.forEach(j=>unused.delete(j));
          if(!q.has(i)){
            for(const j of near)bonds.push([i,j,1.012,1059.162*4.184]);
            angles.push([near[0],i,near[1],113.24,75.90*4.184]);
          }
        }
      });
      check(!unused.size,'SPC/Fw 水分子に属さない水素があります。');
    } else if(kind==='argon'){
      check(atoms.every(a=>a.el==='Ar'),'この LJ モデルはアルゴン専用です。');
      sigma.fill(3.405);epsilon.fill(119.8*R);
    } else if(kind==='network'){
      const neighbors=atoms.map(()=>[]),seen=new Set();
      for(let i=0;i<n;i++)for(let j=0;j<i;j++){
        const r=dist(atoms[i],atoms[j]);
        if(r>1.23*(radii[symbols.indexOf(atoms[i].el)]+radii[symbols.indexOf(atoms[j].el)]))continue;
        check(q.has(i)===q.has(j),'QM/MM 境界で共有結合を分断できません。分子ごとに区切ってください。');
        if(q.has(i))continue;
        bonds.push([j,i,r,atoms[i].el==='H'||atoms[j].el==='H'?3600:2400]);
        neighbors[i].push(j);neighbors[j].push(i);seen.add(i*n+j);
      }
      for(const a of neighbors)for(const i of a)for(const j of a)if(i>j&&!seen.has(i*n+j)){
        seen.add(i*n+j);bonds.push([j,i,dist(atoms[i],atoms[j]),320]);
      }
    } else check(kind==='none','力場を確認してください。');
    return {charges,sigma,epsilon,bonds,angles};
  }

  function classical(s,atoms,x,f) {
    const n=atoms.length,q=new Set(s.qm),L=s.box;
    const {charges,sigma,epsilon,bonds=[],angles=[]}=s.forceField;
    for(const a of [charges,sigma,epsilon])check(Array.isArray(a)&&a.length===n&&
      a.every(v=>finite(v)&&abs(v)<1e5&&(a===charges||v>=0)),'力場の charges、sigma、epsilon は原子数と同じ長さの数値配列です。');
    if(s.mode==='qmmm')check(charges.some((v,i)=>!q.has(i)&&v!==0),'MM 領域に点電荷を設定してください。');
    if(L)check(!bonds.length&&!angles.length&&charges.every(v=>v===0),'周期境界は結合・角度・電荷のない LJ 系に対応します。');
    const excluded=new Set(),key=(i,j)=>max(i,j)*n+min(i,j);
    for(const group of [bonds,angles]){
      check(Array.isArray(group)&&group.length<50000,'力場の結合と角度を配列で指定してください。');
      const length=group===bonds?2:3;
      for(const a of group){
        check(Array.isArray(a)&&a.length===length+2&&ids(a.slice(0,length),n)&&
          a.slice(0,length).every(i=>!q.has(i))&&a.every(finite)&&a[length]>0&&
          (length===2||a[length]<180)&&a[length+1]>=0,'結合・角度の番号、平衡値、力定数を確認してください。QM 原子は含められません。');
        for(let i=0;i<length;i++)for(let j=0;j<i;j++)excluded.add(key(a[i],a[j]));
      }
    }
    // Precompute mixing coefficients and force-/potential-shifted cutoff.
    const pairs=[],cut=L/2;
    for(let i=0;i<n;i++)for(let j=0;j<i;j++){
      if(q.has(i)&&q.has(j)||excluded.has(key(i,j)))continue;
      const c=q.has(i)||q.has(j)?0:COULOMB*charges[i]*charges[j];
      const e=4*sqrt(epsilon[i]*epsilon[j]),a=((sigma[i]+sigma[j])*.5)**6;
      if(!c&&(!e||!a))continue;
      const b=L?a/cut**6:0;
      pairs.push([3*i,3*j,c,e,a,e*b*(b-1),L?6*e*b*(2*b-1)/cut:0]);
    }
    return ()=>{
      let bonded=0,lj=0,electrostatic=0;
      for(const [a,b,r0,k] of bonds){
        const i=3*a,j=3*b,dx=x[i]-x[j],dy=x[i+1]-x[j+1],dz=x[i+2]-x[j+2];
        const r=sqrt(dx*dx+dy*dy+dz*dz);
        check(r>.05,'結合長が短すぎます。');
        const scalar=-k*(r-r0)/r;
        bonded+=.5*k*(r-r0)**2;
        f[i]+=scalar*dx;f[j]-=scalar*dx;f[i+1]+=scalar*dy;f[j+1]-=scalar*dy;f[i+2]+=scalar*dz;f[j+2]-=scalar*dz;
      }
      for(const [a,b,c,theta,k] of angles){
        const i=3*a,j=3*b,l=3*c;
        let uu=0,vv=0,uv=0;
        for(let t=0;t<3;t++){
          const u=x[i+t]-x[j+t],v=x[l+t]-x[j+t];
          uu+=u*u;vv+=v*v;uv+=u*v;
        }
        const len=sqrt(uu*vv),cos=uv/len,sin=sqrt(1-cos*cos);
        check(sin>1e-7,'角度が 0 度または 180 度に近く、力を決められません。');
        const diff=Math.acos(cos)-theta*PI/180,scale=k*diff/sin;
        bonded+=.5*k*diff*diff;
        for(let t=0;t<3;t++){
          const u=x[i+t]-x[j+t],v=x[l+t]-x[j+t];
          const fi=scale*(v/len-u*cos/uu),fl=scale*(u/len-v*cos/vv);
          f[i+t]+=fi;f[l+t]+=fl;f[j+t]-=fi+fl;
        }
      }
      for(let z=0;z<pairs.length;z++){
        const p=pairs[z],i=p[0],j=p[1];
        let dx=x[i]-x[j],dy=x[i+1]-x[j+1],dz=x[i+2]-x[j+2];
        if(L){dx-=L*round(dx/L);dy-=L*round(dy/L);dz-=L*round(dz/L)}
        const rr=dx*dx+dy*dy+dz*dz;
        if(L&&rr>=cut*cut)continue;
        check(rr>.01,'非結合原子が近すぎます。');
        const r=sqrt(rr),inv=1/rr,b=p[4]*inv*inv*inv,c=p[2]/r;
        electrostatic+=c;lj+=p[3]*b*(b-1)-p[5]+(r-cut)*p[6];
        const h=(6*p[3]*b*(2*b-1)+c)*inv-p[6]/r;
        f[i]+=h*dx;f[j]-=h*dx;f[i+1]+=h*dy;f[j+1]-=h*dy;f[i+2]+=h*dz;f[j+2]-=h*dz;
      }
      return {bonded,lj,electrostatic};
    };
  }
  function potential(s,atoms,x,f,stats,derivative){
    const qm=s.qm,q=new Set(qm),mm=range(atoms.length,i=>i).filter(i=>!q.has(i));
    if(!s.forceField)s.forceField=field(atoms,s.mode==='bomd'?'none':'network',s.qm);
    const mechanical=classical(s,atoms,x,f);
    if(s.mode==='md')return ()=>{
      const meta=mechanical();
      return {potential:meta.bonded+meta.lj+meta.electrostatic,meta};
    };
    check(['rhf','uhf','mp2','scs-mp2'].includes(s.method),'電子状態は RHF、UHF、MP2、SCS-MP2 から選んでください。');
    const {charge,multiplicity,method,basisSet,frozenCore}=s;
    const frozen=new Set(s.frozen);
    let restart;
    function solve(){
      const pointCharges=mm.map(i=>({x:x[3*i],y:x[3*i+1],z:x[3*i+2],q:s.forceField.charges[i]}));
      const input={atoms:qm.map(i=>xyz(x,i,atoms[i].el)),charge,multiplicity,method,basisSet,frozenCore,pointCharges,restart};
      stats.electronicEvaluations++;
      const r=Chem.run(input);
      check(finite(r.energy)&&(!mm.length||finite(r.embeddingEnergy)),'QM エネルギーまたは点電荷相互作用が得られません。');
      return r;
    }
    return ()=>{
      if(derivative){
        const r=derivative(qm.map(i=>xyz(x,i,atoms[i].el)));
        stats.electronicEvaluations+=r.reference?2:1;
        stats.derivatives='aether-core-analytic';
        qm.forEach((i,k)=>{
          if(!frozen.has(i))for(let a=0;a<3;a++)f[3*i+a]=-EH*r.gradient[3*k+a];
        });
        const meta=mechanical();
        meta.quantum=r.energy*EH;
        meta.embedding=0;
        return {potential:meta.bonded+meta.lj+meta.electrostatic+meta.quantum,meta};
      }
      const base=solve();
      restart=base.restart;
      const h=.0002;
      const analytic=mm.length&&['rhf','uhf'].includes(method)&&vectors(base.pointChargeGradients,mm.length);
      if(analytic)mm.forEach((i,k)=>{for(let a=0;a<3;a++)f[3*i+a]=-EH*base.pointChargeGradients[k][a]});
      // A translationally invariant finite cluster has zero total force.
      // Eliminate one QM center when every atom is mobile.
      const omitted=frozen.size?-1:qm[0];
      if(qm.length===2&&!mm.length&&!frozen.size){
        // For a free diatomic only the bond length changes the energy.
        const i=3*qm[0],j=3*qm[1],orig=vec(x,qm[1]);
        const len=hypot(...orig.map((v,k)=>v-x[i+k]));
        const axis=orig.map((v,k)=>(v-x[i+k])/len);
        for(let k=0;k<3;k++)x[j+k]=orig[k]+h*axis[k];
        const plus=solve().energy;
        for(let k=0;k<3;k++)x[j+k]=orig[k]-h*axis[k];
        const minus=solve().energy;
        x.set(orig,j);
        for(let k=0;k<3;k++)f[j+k]=-EH*(plus-minus)/(2*h)*axis[k];
      } else {
        for(let i=0;i<atoms.length;i++){
          if(i===omitted||frozen.has(i)||(analytic&&!q.has(i)))continue;
          for(let k=3*i;k<3*i+3;k++){
            const value=x[k];
            x[k]=value+h;const plus=solve().energy;
            x[k]=value-h;const minus=solve().energy;
            x[k]=value;
            f[k]=-EH*(plus-minus)/(2*h);
          }
        }
      }
      if(omitted>=0)for(let k=0;k<3;k++){
        let force=0;
        for(let i=k;i<f.length;i+=3)force+=f[i];
        f[3*omitted+k]=-force;
      }
      const meta=mechanical();
      meta.quantum=base.energy*EH;
      meta.embedding=mm.length?base.embeddingEnergy*EH:0; // already in quantum
      return {potential:meta.bonded+meta.lj+meta.electrostatic+meta.quantum,meta};
    };
  }
  function evaluate(input) {
    return withGradient(input,derivative=>single(input,derivative));
  }
  function single(input,derivative) {
    const {atoms}=input,s={...defaults,...input,frozen:[]};
    if(s.mode==='bomd')s.qm=range(atoms.length,i=>i);
    const x=new Float64Array(atoms.flatMap(a=>[a.x,a.y,a.z])),f=new Float64Array(x.length);
    const stats={electronicEvaluations:0};
    const constrain=restraints(s,x,f);
    const result=potential(s,atoms,x,f,stats,derivative)();
    if(constrain)constrain(result,input.step??0);
    return {...result,...stats,forces:range(atoms.length,i=>vec(f,i))};
  }
  globalThis.MD=Object.freeze({run,field,evaluate,R,EH});
})();
