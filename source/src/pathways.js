// Small-system reaction paths. Coordinates Å, energy Ha, derivatives in Ha/Å.
;(() => {
  'use strict';
  const {hypot,sqrt,cos,sin,abs,min,max,PI}=Math,DEG=180/PI,KJ=2625.49963948;
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  const mass={H:1.008,He:4.0026,Li:6.94,Be:9.0122,B:10.81,C:12.011,N:14.007,O:15.999,F:18.998,
    Ne:20.180,Na:22.990,Mg:24.305,Al:26.982,Si:28.085,P:30.974,S:32.06,Cl:35.45,Ar:39.95};
  const wave=sqrt(4.359744722206e-18/(1e-20*1.66053906892e-27))/(2*PI*29979245800);
  const seq=(n,f)=>Array.from({length:n},(_,i)=>f(i));
  const zero=n=>Array(n).fill(0),eye=n=>seq(n,i=>seq(n,j=>+(i===j)));
  const dot=(a,b)=>a.reduce((s,v,i)=>s+v*b[i],0),add=(a,b,k=1)=>a.map((v,i)=>v+b[i]*k);
  const sub=(a,b)=>add(a,b,-1),mul=(x,k)=>x.map(v=>v*k);
  const cross=([a,b,c],[d,e,f])=>[b*f-c*e,c*d-a*f,a*e-b*d];
  const norm=x=>hypot(...x),inf=x=>max(0,...x.map(abs));
  function unit(v){const d=norm(v);check(d>1e-12,'Degenerate direction. Check atom order and coordinates.');return mul(v,1/d)}
  const limit=(v,d)=>mul(v,min(1,d/(inf(v)||1)));
  const flat=atoms=>atoms.flatMap(a=>[a.x,a.y,a.z]),vec=(x,i)=>x.slice(3*i,3*i+3);
  const unpack=(atoms,x)=>atoms.map(({el},i)=>({el,x:x[3*i],y:x[3*i+1],z:x[3*i+2]}));
  const center=x=>seq(3,k=>x.reduce((s,v,j)=>s+(j%3===k?v:0),0)*3/x.length);
  const finite=Number.isFinite;
  const integer=(x,a,b)=>Number.isSafeInteger(x)&&x>=a&&x<=b;
  const clipped=(v,a,b)=>max(a,min(b,v));
  const wrap=x=>x-360*Math.floor((x+180)/360);
  const reject=(v,rows)=>rows.reduce((u,b)=>add(u,b,-dot(u,b)),v);
  function basis(x,rows=[]){
    const orth=[];
    function insert(u){
      u=reject(reject(u,orth),orth);
      if(norm(u)>1e-8)orth.push(unit(u));
    }
    rows.forEach(insert);
    const start=orth.length;
    for(const v of eye(x.length))if(orth.length<x.length)insert(v);
    return orth.slice(start);
  }
  function rigid(x){
    const c=center(x),axes=eye(3);
    return [...axes.map(e=>x.map((_,i)=>e[i%3])),...axes.map(e=>seq(x.length/3,i=>cross(e,sub(vec(x,i),c))).flat())];
  }
  function geometry(atoms,other){
    check(Array.isArray(atoms)&&atoms.length>=1&&atoms.length<=256&&atoms.every(a=>Object.hasOwn(mass,a?.el)&&
      [a.x,a.y,a.z].every(v=>finite(v)&&abs(v)<=10000)),'Use finite Cartesian coordinates for H–Ar.');
    if(other)check(atoms.length===other.length&&atoms.every((a,i)=>a.el===other[i].el),
      'Reactant, product and guess must have the same atom count, elements and order.');
    return unpack(atoms,flat(atoms));
  }
  // Proper quaternion least-squares alignment. Reflections are never allowed.
  function align(fixed,moving){
    geometry(fixed);geometry(moving,fixed);
    const a=flat(fixed),b=flat(moving),ca=center(a),cb=center(b);
    const p=a.map((v,i)=>v-ca[i%3]),q=b.map((v,i)=>v-cb[i%3]);
    const S=seq(3,i=>seq(3,j=>seq(fixed.length,k=>q[k*3+i]*p[k*3+j]).reduce((u,v)=>u+v,0)));
    const [[xx,xy,xz],[yx,yy,yz],[zx,zy,zz]]=S;
    const K=[xx+yy+zz,yz-zy,zx-xz,xy-yx,
      yz-zy,xx-yy-zz,xy+yx,zx+xz,
      zx-xz,xy+yx,-xx+yy-zz,yz+zy,
      xy-yx,zx+xz,yz+zy,-xx-yy+zz];
    const {vectors}=Chem.eigen(K);
    const [w,...z]=seq(4,i=>vectors[4*i+3]);
    return unpack(fixed,seq(moving.length,i=>{
      const v=vec(q,i),t=mul(cross(z,v),2);
      return add(ca,add(add(v,t,w),cross(z,t)));
    }).flat());
  }
  const rmsd=(a,b)=>norm(sub(flat(a),flat(align(a,b))))/sqrt(a.length);
  function settings(input){
    const {method='rhf',basisSet='sto-3g',charge=0,multiplicity=1,frozenCore=false}=input;
    check(['rhf','uhf','mp2','scs-mp2'].includes(method)&&['sto-3g','3-21g','6-31g'].includes(basisSet),'Choose RHF, UHF, MP2 or SCS-MP2 and a local basis.');
    check(integer(charge,-512,512)&&integer(multiplicity,1,256)&&(method==='uhf'||multiplicity===1),'Check charge and multiplicity. Use UHF for open shells.');
    return {method,basisSet,charge,multiplicity,frozenCore:!!frozenCore};
  }
  function context(input,emit,analytic){
    const atoms=geometry(input.atoms),opts=settings(input),n=Chem.countBasis(atoms,opts.basisSet);
    check(atoms.length<=24&&n<=48,'Use at most 24 atoms and 48 basis functions in numerical searches.');
    const start=flat(atoms),maxSteps=input.maxSteps??24,tol=input.tolerance??.0001;
    check(integer(maxSteps,1,160)&&finite(tol)&&tol>=1e-6&&tol<=.005,'Set 1–160 iterations and a gradient threshold of 10⁻⁶ to 0.005.');
    let count=0;
    let last;
    const point=x=>{
      if(!last||!x.every((v,i)=>v===last.x[i])){
        const r=analytic(unpack(atoms,x));
        count+=r.reference?2:1;
        last={x:x.slice(),r};
      }
      return last.r;
    };
    const energy=(x,multiplicity=opts.multiplicity)=>{
      if(analytic)return point(x).energy;
      const singletRHF=input.task==='mecp'&&input.restrictSinglet===true&&multiplicity===1;
      const r=Chem.run({...opts,method:singletRHF?'rhf':opts.method,atoms:unpack(atoms,x),multiplicity,tuning:input.task==='opt'?input.tuning:undefined});
      count++;check(r.converged&&finite(r.energy),'Unconverged SCF.');return r.energy;
    };
    const gradient=(x,rows=rigid(x),mult=opts.multiplicity)=>{
      const h=.0002;
      let g=zero(x.length);
      // Rotation/translation rows are not orthonormal. Project onto the
      // same orthonormal tangent space as the numerical slopes.
      if(analytic){
        const full=point(x).gradient;
        return basis(x,rows).reduce((v,e)=>add(v,e,dot(full,e)),g);
      }
      for(const e of basis(x,rows)){
        const deriv=(energy(add(x,e,h),mult)-energy(add(x,e,-h),mult))/(2*h);
        g=add(g,e,deriv);
      }
      return g;
    };
    const progress=(stage,iteration,total,extra={})=>emit({stage,iteration,total,evaluations:count,...extra});
    const frame=(x,energy,extra={})=>({atoms:unpack(atoms,x),energy,...extra});
    return {atoms,opts,analytic:!!analytic,start,maxSteps,tol,energy,gradient,progress,frame,get evaluations(){return count},addCount:n=>{count+=n}};
  }

  // Internal coordinates are parsed with a closed linear grammar. No code evaluation.
  function coordinate(source,n){
    const text=String(source).replace(/\s/g,'').toUpperCase(),terms=[];
    check(text.length&&text.length<=500,'Give a coordinate such as D(1,2) or D(1,2)-D(2,3).');
    let pos=0;
    while(pos<text.length){
      const m=text.slice(pos).match(/^([+-]?)(?:(\d*\.?\d+)\*)?([DAT])\((\d+(?:,\d+){1,3})\)/);
      check(m&&(!pos||m[1])&&terms.length<12,'Use D(i,j), A(i,j,k), T(i,j,k,l) and signed coefficients.');
      const ids=m[4].split(',').map(k=>Number(k)-1),coefficient=(m[1]==='-'?-1:1)*Number(m[2]||1);
      check(ids.length===({D:2,A:3,T:4})[m[3]]&&new Set(ids).size===ids.length&&ids.every(i=>integer(i,0,n-1))&&
        abs(coefficient)>=1e-6&&abs(coefficient)<=1000,'Check atom numbers and coordinate coefficients.');
      terms.push({ids,coefficient,kind:m[3]});pos+=m[0].length;
    }
    const periodic=terms.length===1&&terms[0].kind==='T'?terms[0].coefficient:0;
    const value=x=>terms.reduce((sum,{ids,coefficient,kind})=>{
      const [a,b,c,d]=ids.map(i=>vec(x,i));
      let v;
      if(kind==='D')v=norm(sub(a,b));
      if(kind==='A')v=Math.acos(clipped(dot(unit(sub(a,b)),unit(sub(c,b))),-1,1))*DEG;
      if(kind==='T'){
        const axis=unit(sub(c,b)),u=unit(reject(sub(a,b),[axis])),w=unit(reject(sub(d,c),[axis]));
        v=Math.atan2(dot(cross(axis,u),w),dot(u,w))*DEG;
      }
      return sum+v*coefficient;
    },0);
    const diff=(a,b)=>periodic?wrap((a-b)/periodic)*periodic:a-b;
    return {text,value,diff,terms};
  }
  function constraints(input,atoms){
    const x=flat(atoms),rules=[];
    const lines=String(input||'').split(/[\n;]/).map(l=>l.trim()).filter(Boolean);
    check(lines.length<=32,'Use at most 32 constraint lines.');
    for(const line of lines){
      if(/^FIX\s+/i.test(line)){
        const ids=line.replace(/^FIX\s+/i,'').split(/[,\s]+/).map(Number);
        check(ids.length<=atoms.length&&ids.every(i=>integer(i,1,atoms.length)),'Check FIX atom numbers.');
        for(const i of ids)for(let k=0;k<3;k++){
          const j=(i-1)*3+k;
          rules.push({value:z=>z[j],target:x[j],diff:(a,b)=>a-b,fixed:true});
        }
      }else{
        const parts=line.split('=');
        check(parts.length===2&&parts[1].trim()&&finite(+parts[1])&&abs(+parts[1])<=100000,'Add a numeric target after =.');
        const c=coordinate(parts[0],atoms.length),target=+parts[1];
        if(c.terms.length===1){
          const first=c.terms[0],v=target/first.coefficient;
          if(first.kind==='D')check(v>=.15&&v<=50,'Use 0.15–50 Å for distances.');
          if(first.kind==='A')check(v>.01&&v<179.99,'Choose a non-linear angle between 0° and 180°.');
        }
        rules.push({...c,target});
      }
    }
    return rules;
  }
  function linearize(x,rules){
    const rows=[],h=1e-5;
    let shift=zero(x.length),error=0;
    for(const rule of rules){
      const residual=rule.diff(rule.target,rule.value(x));error=max(error,abs(residual));
      const g=seq(x.length,j=>{
        const a=x.slice(),b=x.slice();a[j]+=h;b[j]-=h;
        return rule.diff(rule.value(a),rule.value(b))/(2*h);
      });
      const r=reject(g,rows),len=norm(r);
      check(len>1e-8,'Dependent or singular constraints. Remove redundant conditions or change the starting structure.');
      const u=mul(r,1/len);
      shift=add(shift,u,(residual-dot(g,shift))/len);rows.push(u);
    }
    return {shift,rows,error};
  }
  function project(x,rules){
    if(!rules.length)return x;
    for(let step=0;step<125;step++){
      const {shift,error}=linearize(x,rules);
      if(error<1e-7)return x;
      x=add(x,limit(shift,.12));
    }
    throw Error('Constraint projection failed. Check the targets and initial structure.');
  }
  function minimize(ctx,start,rules=[],record=true){
    let x=project(start,rules),energy=ctx.energy(x),B=eye(x.length),old=null;
    const frames=[],fixed=rules.some(rule=>rule.fixed);
    for(let step=0;step<=ctx.maxSteps;step++){
      const {rows,error}=linearize(x,rules);
      const tangent=basis(x,fixed?rows:rows.concat(rigid(x)));
      const g=ctx.gradient(x,fixed?rows:rows.concat(rigid(x))),gradient=inf(g);
      frames.push(ctx.frame(x,energy,{gradient,residual:error,coordinate:step}));
      if(record)ctx.progress('opt',step,ctx.maxSteps,{gradient,energy});
      if(gradient<=ctx.tol||step===ctx.maxSteps)break;
      if(old){
        const s=sub(x,old.x),y=sub(g,old.g),sy=dot(s,y);
        if(sy>1e-11){
          const by=B.map(row=>dot(row,y)),a=(1+dot(y,by)/sy)/sy;
          B=B.map((row,i)=>row.map((z,j)=>z+a*s[i]*s[j]-(s[i]*by[j]+s[j]*by[i])/sy));
        }else B=eye(x.length);
      }
      const raw=B.map(row=>-dot(row,g));
      const d=limit(tangent.reduce((v,u)=>add(v,u,dot(u,raw)),zero(x.length)),.12);
      let ok=false;
      for(let t=1;t>=1e-5;t*=.5){
        let y,e;
        try{y=project(add(x,d,t),rules);e=ctx.energy(y)}catch(error){
          if(ctx.analytic&&error instanceof Dynamics.DerivativeFailure)throw error;
          continue;
        }
        if(e<=energy+t*.0001*dot(g,d)){old={x,g};x=y;energy=e;ok=true;break}
      }
      if(!ok)break;
    }
    return {frames,x,converged:frames.at(-1).gradient<=ctx.tol,result:frames.at(-1)};
  }
  function relaxed(ctx,input){
    const fixed=constraints(input.constraints,ctx.atoms);
    if(input.task==='opt')return minimize(ctx,ctx.start,fixed);
    const {expression='D(1,2)',lo,hi,points=7}=input;
    check(finite(lo)&&finite(hi)&&lo!==hi&&integer(points,2,61),'Use distinct start and end values and 2–61 points.');
    coordinate(expression,ctx.atoms.length);
    const frames=[];
    let x=ctx.start;
    for(let i=0;i<points;i++){
      const target=lo+(hi-lo)*i/(points-1),rules=fixed.concat(constraints(expression+'='+target,ctx.atoms));
      const p=minimize(ctx,x,rules,false);
      x=p.x;
      frames.push({...p.result,coordinate:target,converged:p.converged,steps:p.frames.length-1});
      ctx.progress('scan',i+1,points,{energy:p.result.energy});
    }
    return {frames,converged:frames.every(f=>f.converged),expression};
  }
  function curvature(ctx,x){
    const vib=Dynamics.run({...ctx.opts,atoms:unpack(ctx.atoms,x),task:'freq',analyticGradients:false});
    ctx.addCount(vib.evaluations);
    const weights=ctx.atoms.flatMap(a=>Array(3).fill(mass[a.el]));
    let gradient=zero(x.length);
    const modes=vib.modes.map(m=>{
      const d=m.displacements,h=.00025/inf(d);
      const slope=(ctx.energy(add(x,d,h))-ctx.energy(add(x,d,-h)))/(2*h);
      gradient=add(gradient,d.map((v,i)=>v*weights[i]),slope);
      const k=Math.sign(m.frequency)*(m.frequency/wave)**2;
      return {...m,slope,k};
    });
    return {energy:vib.energy,modes,frequencies:vib.frequencies,gradient:inf(gradient),
      order:modes.filter(m=>m.frequency<0).length};
  }
  function saddle(ctx,start,options={},seed){
    check(ctx.atoms.length>=2&&ctx.atoms.length<=10,'Use 2–10 atoms for numerical saddle searches.');
    const radius=options.trust??.09;
    check(finite(radius)&&radius>=.005&&radius<=.3,'Choose a trust radius of 0.005–0.3 Å.');
    let x=start,follow=seed,analysis,converged=false,previous=Infinity,trust=radius;
    const frames=[];
    for(let i=0;i<=ctx.maxSteps;i++){
      analysis=curvature(ctx,x);
      const {energy,modes,gradient,frequencies,order}=analysis;
      const ordinal=options.mode??1;
      check(integer(ordinal,1,modes.length),'Choose an available vibrational mode.');
      const overlaps=follow?modes.map(m=>abs(dot(unit(m.displacements),unit(follow)))):[];
      const target=follow?overlaps.indexOf(max(...overlaps)):ordinal-1;
      follow=modes[target].displacements;
      frames.push(ctx.frame(x,energy,{gradient,order,coordinate:i,frequency:frequencies[target]}));
      ctx.progress('saddle',i,ctx.maxSteps,{gradient,order});
      if(gradient<=ctx.tol){
        converged=order===1&&frequencies[0]<-10&&frequencies.slice(1).every(f=>f>10);
        break;
      }
      if(i===ctx.maxSteps)break;
      if(gradient>previous*1.15)trust=max(.005,trust*.5);
      else trust=min(radius,trust*1.2);
      previous=gradient;
      // Follow one curvature uphill and all other modes downhill. Limit the
      // Newton step in shallow directions independently of the sign of k.
      const step=modes.reduce((v,m,j)=>{
        const d=m.slope/max(.006,abs(m.k));
        return add(v,m.displacements,(j===target?1:-1)*d);
      },zero(x.length));
      x=add(x,limit(step,trust));
    }
    const {frequencies,order,gradient}=analysis;
    return {x,frames,converged,frequencies,order,gradient,ts:frames.at(-1),mode:analysis.modes[0].displacements};
  }
  function irc(ctx,input){
    const ts=saddle(ctx,ctx.start,input);
    if(!ts.converged)return {...ts,failedTS:true};
    const steps=input.steps??18,h=input.step??.055;
    check(integer(steps,1,150)&&finite(h)&&h>=.005&&h<=.25,'Use 1–150 steps per branch, 0.005–0.25 √u Å.');
    const roots=ctx.atoms.flatMap(a=>Array(3).fill(sqrt(mass[a.el])));
    const weight=x=>x.map((v,i)=>v*roots[i]),physical=x=>x.map((v,i)=>v/roots[i]);
    const tangent=q=>physical(ctx.gradient(physical(q)));
    function branch(sign){
      const frames=[];
      let q=weight(ts.x),energy=ts.ts.energy,length=0,status='step-limit',local=h;
      for(let step=1;step<=steps;step++){
        const g=step===1?null:tangent(q);
        if(g&&inf(g)<ctx.tol){status='stationary';break}
        let accepted=false;
        for(let stepLength=local;stepLength>h/1024;stepLength*=.5){
          let next,trial;
          try{
            if(!g)next=add(q,unit(weight(ts.mode)),sign*stepLength);
            else{
              const mid=add(q,unit(g),-stepLength*.5);
              const gm=tangent(mid);
              if(dot(g,gm)<=0)continue;
              next=add(q,unit(gm),-stepLength);
            }
            trial=ctx.energy(physical(next));
          }catch{continue}
          if(trial<energy-1e-12){
            q=next;length+=stepLength;energy=trial;local=min(h,1.4*stepLength);
            frames.push(ctx.frame(physical(q),energy,{coordinate:sign*length,branch:sign}));
            accepted=true;break;
          }
        }
        if(!accepted){status='step-floor';break}
        ctx.progress(sign>0?'forward':'reverse',step,steps,{energy});
      }
      const gradient=inf(tangent(q));
      if(gradient<ctx.tol)status='stationary';
      return {frames,gradient,status};
    }
    const a=branch(-1),b=branch(1);
    const frames=[...a.frames.reverse(),{...ts.ts,coordinate:0,branch:0},...b.frames];
    return {frames,ts:ts.ts,focus:a.frames.length,frequencies:ts.frequencies,order:1,tsVerified:true,
      branches:[a,b].map(({status,gradient})=>({status,gradient})),
      converged:a.frames.length>0&&b.frames.length>0&&a.status==='stationary'&&b.status==='stationary'};
  }
  function interpolate(atoms,product,guess,n=7,alignFrames=true){
    geometry(atoms);geometry(product,atoms);if(guess)geometry(guess,atoms);
    check(integer(n,3,21),'Use 3–21 path images.');
    const a=flat(atoms),b=flat(alignFrames?align(atoms,product):product);
    const mid=guess?flat(alignFrames?align(atoms,guess):guess):null;
    check(norm(sub(a,b))>1e-5,'The aligned endpoints coincide. Check the atom mapping.');
    return seq(n,i=>{
      const s=i/(n-1),p=add(a,sub(b,a),s);
      return mid?add(p,sub(mid,mul(add(a,b),.5)),4*s*(1-s)):p;
    });
  }
  function tangent(images,energies,i){
    const down=sub(images[i],images[i-1]),up=sub(images[i+1],images[i]);
    const e0=energies[i-1],e=energies[i],e1=energies[i+1];
    if(e1>e&&e>e0)return unit(up);
    if(e1<e&&e<e0)return unit(down);
    const maxE=max(abs(e-e0),abs(e-e1)),minE=min(abs(e-e0),abs(e-e1));
    if(maxE<1e-12)return unit(add(up,down));
    return unit(add(mul(up,e1>e0?maxE:minE),mul(down,e1>e0?minE:maxE)));
  }
  function neb(ctx,input){
    const {images=7,product,guess,spring=.25,bandSteps=20,bandTolerance=.0015,alignFrames=true}=input;
    check(integer(bandSteps,0,120)&&finite(spring)&&spring>0&&spring<=5&&finite(bandTolerance)&&bandTolerance>=1e-5&&bandTolerance<=.1,
      'Check the band iteration limit, spring and force threshold.');
    let path=interpolate(ctx.atoms,product,guess,images,alignFrames);
    const v=path.map(p=>zero(p.length)),history=[];
    let energies=[],peak=0,residual=Infinity,bandConverged=false;
    const length=images-1;
    for(let step=0;step<=bandSteps;step++){
      energies=path.map((x,i)=>step&&(i===0||i===length)?energies[i]:ctx.energy(x));
      peak=1;
      for(let i=2;i<length;i++)if(energies[i]>energies[peak])peak=i;
      if(!bandSteps)break;
      const forces=path.map((x,i)=>{
        if(i===0||i===length)return zero(x.length);
        const tau=tangent(path,energies,i),g=ctx.gradient(x),parallel=dot(g,tau);
        const tension=spring*(norm(sub(path[i+1],x))-norm(sub(x,path[i-1])));
        const climbing=step>=min(2,bandSteps)&&i===peak;
        return add(mul(g,-1),tau,climbing?2*parallel:parallel+tension);
      });
      residual=max(...forces.map(inf));history.push({step,residual,peak:energies[peak]});
      ctx.progress('band',step,bandSteps,{residual});
      if(step>=min(2,bandSteps)&&residual<=bandTolerance){bandConverged=true;break}
      if(step===bandSteps)break;
      path=path.map((x,i)=>{
        if(i===0||i===length)return x;
        const f=forces[i],damping=dot(f,v[i])>0?.52:0;
        v[i]=limit(add(mul(v[i],damping),f,.20),.08);
        return add(x,v[i]);
      });
    }
    let arc=0;
    const frames=path.map((x,i)=>{
      if(i)arc+=norm(sub(x,path[i-1]));
      return ctx.frame(x,energies[i],{coordinate:arc,image:i+1});
    });
    const out={frames,focus:peak,history,bandConverged,residual:finite(residual)?residual:null,converged:bandConverged,
      barrier:(energies[peak]-energies[0])*KJ,reverseBarrier:(energies[peak]-energies[length])*KJ};
    if(input.refine!==false){
      const found=saddle(ctx,path[peak],input,tangent(path,energies,peak));
      out.refinement=found.frames;out.ts=found.ts;out.tsVerified=found.converged;out.order=found.order;out.frequencies=found.frequencies;
      out.converged=bandConverged&&found.converged;
      if(found.converged){
        out.tsBarrier=(found.ts.energy-energies[0])*KJ;
        out.reverseTSBarrier=(found.ts.energy-energies[length])*KJ;
      }
    }
    return out;
  }
  function crossing(ctx,input){
    check(ctx.opts.method==='uhf','Use UHF to compare spin surfaces.');
    const a=ctx.opts.multiplicity,b=input.secondSpin;
    check(integer(b,1,256)&&b!==a&&abs(a-b)%2===0,'Choose different spin multiplicities of the same parity.');
    const frames=[],gapTol=input.gapTolerance??1e-5;
    check(finite(gapTol)&&gapTol>1e-9&&gapTol<=.01,'Check the energy-gap threshold.');
    let x=ctx.start,converged=false;
    for(let i=0;i<=ctx.maxSteps;i++){
      const ea=ctx.energy(x,a),eb=ctx.energy(x,b),gap=ea-eb;
      const ga=ctx.gradient(x,rigid(x),a),gb=ctx.gradient(x,rigid(x),b);
      const normal=sub(ga,gb),length=norm(normal);
      check(length>1e-8,'The spin surfaces have nearly parallel gradients. Choose another geometry.');
      const u=unit(normal),grad=mul(add(ga,gb),.5),tangent=reject(grad,[u]);
      const gradient=inf(tangent);
      frames.push(ctx.frame(x,(ea+eb)/2,{energyA:ea,energyB:eb,gap,coordinate:i,gradient}));
      ctx.progress('crossing',i,ctx.maxSteps,{gradient,gap});
      if(abs(gap)<=gapTol&&gradient<=ctx.tol){converged=true;break}
      if(i===ctx.maxSteps)break;
      const d=limit(add(mul(tangent,-.35),u,-gap/length),.10),penalty=2+abs(dot(grad,u))/length;
      let accepted=false;
      for(let scale=1;scale>=1e-5;scale*=.5){
        const y=add(x,d,scale);
        try{
          const e=ctx.energy(y,a),f=ctx.energy(y,b);
          if((e+f)/2+penalty*abs(e-f)<(ea+eb)/2+penalty*abs(gap)){x=y;accepted=true;break}
        }catch{continue}
      }
      if(!accepted)break;
    }
    const referenceMethods=[a,b].map(m=>input.restrictSinglet===true&&m===1?'rhf':'uhf');
    const spinSquared=[a,b].map((multiplicity,i)=>referenceMethods[i]==='rhf'?0:Chem.run({...ctx.opts,atoms:unpack(ctx.atoms,x),multiplicity}).spinSquared);
    const contaminated=spinSquared.some((v,i)=>abs(v-([a,b][i]**2-1)/4)>.1);
    return {frames,converged,spinSquared,multiplicities:[a,b],referenceMethods,contaminated};
  }
  function finish(out,task,opts){
    const es=out.frames.map(p=>p.energy).filter(finite);
    if(es.length){
      out.minimum=min(...es);
      for(const p of out.frames)p.delta=finite(p.energy)?(p.energy-out.minimum)*KJ:null;
    }
    out.focus??=out.frames.length-1;out.task=task;out.settings=opts;
    delete out.x;delete out.result;
    return out;
  }
  function run(input,emit=()=>{}){
    const task=input.task;
    if(['conformers','solvate','interactions'].includes(task))return Ensemble.run(input,emit);
    // Keep spin crossings and all saddle searches on their original
    // energy and state-selection route. Never splice two energy surfaces.
    const analytic=['opt','scan'].includes(task)&&globalThis.Dynamics?.analytic?.(input);
    const ctx=context(input,emit,analytic);let out;
    if(task==='ts'){out=saddle(ctx,ctx.start,input);out.tsVerified=out.converged}
    else if(task==='neb')out=neb(ctx,input);
    else if(task==='irc')out=irc(ctx,input);
    else if(task==='opt'||task==='scan'){
      try{
        out=relaxed(ctx,input);
        if(analytic)out.derivatives='aether-core-analytic';
      }catch(error){
        if(!analytic||!(error instanceof Dynamics.DerivativeFailure))throw error;
        const fallback=context(input,emit);
        out=relaxed(fallback,input);
        ctx.addCount(fallback.evaluations);
        out.derivatives='chem-energy-differences';
        out.derivativeFallback=error.message;
      }
    }
    else if(task==='mecp')out=crossing(ctx,input);
    else throw Error('Unknown search task.');
    out.evaluations=ctx.evaluations;
    return finish(out,task,ctx.opts);
  }
  function csv(r){
    const cols={coordinate:'coordinate',energy:'energy_Ha',delta:'relative_kJ_mol',gradient:'gradient',frequency:'mode_cm-1',
      order:'negative_modes',residual:'constraint_residual',converged:'converged',steps:'steps',population:'population',
      energyA:'state_A_Ha',energyB:'state_B_Ha',gap:'gap_Ha',interaction:'interaction_kJ_mol',angle:'angle_deg',count:'solvent_count',clearance:'minimum_contact_angstrom'};
    const keys=Object.keys(cols).filter(k=>r.frames.some(p=>p[k]!=null));
    return [['frame',...keys.map(k=>cols[k])].join(','),...r.frames.map((p,i)=>[i+1,...keys.map(k=>p[k]??'')].join(','))].join('\r\n')+'\r\n';
  }
  function xyz(r){
    return r.frames.map((p,i)=>[p.atoms.length,'Aether '+r.task+' '+(i+1)+(finite(p.energy)?' '+p.energy.toFixed(12)+' Ha':''),
      ...p.atoms.map(a=>[a.el,...[a.x,a.y,a.z].map(x=>x.toFixed(10))].join(' '))].join('\n')).join('\n')+'\n';
  }
  globalThis.Pathways=Object.freeze({run,align,rmsd,geometry,coordinate,constraints,project,minimize,context,finish,interpolate,csv,xyz});
})();
