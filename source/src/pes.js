// Rigid scans at independent internuclear distances. Geometry in Å, energies in Ha.
;(() => {
  'use strict';
  const keys=['x','y','z'];
  const v=a=>[a.x,a.y,a.z],sub=(a,b)=>a.map((x,i)=>x-b[i]),plus=(a,b,s=1)=>a.map((x,i)=>x+b[i]*s);
  const dot=(a,b)=>a.reduce((n,x,i)=>n+x*b[i],0),unit=a=>a.map(x=>x/Math.hypot(...a));
  const cross=(a,b)=>a.map((_,i)=>a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3]);
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  const int=(k,min,max)=>Number.isInteger(k)&&k>=min&&k<=max;
  const distance=(a,b)=>Math.hypot(...sub(v(a),v(b)));
  const KJ=2625.4996394799;
  function prepare(input){
    const {atoms,axes,method='rhf',basisSet='sto-3g',charge=0,multiplicity=1,frozenCore=false,tuning}=input;
    check(Array.isArray(atoms)&&int(atoms.length,2,64)&&atoms.every(a=>a&&Molecule.elements.indexOf(a.el)>0&&Molecule.elements.indexOf(a.el)<=18&&
      v(a).every(x=>Number.isFinite(x)&&Math.abs(x)<=10000)),'Use a structure with 2–64 atoms (H–Ar).');
    check(Array.isArray(axes)&&int(axes.length,1,2),'Choose one or two distance axes.');
    check(['rhf','uhf','mp2','scs-mp2','lda'].includes(method)&&['sto-3g','3-21g','6-31g'].includes(basisSet),'Check the built-in method and basis.');
    check(int(charge,-512,512)&&int(multiplicity,1,256)&&(multiplicity===1||method==='uhf'),'Check charge and spin. Use UHF for open shells.');
    check(typeof frozenCore==='boolean','Invalid frozen-core option.');
    if(input.relax){
      check(method!=='lda','Relaxed scans support RHF, UHF, MP2 and SCS-MP2.');
      check(atoms.length<=24&&int(input.maxSteps??32,1,160),'For relaxation, use up to 24 atoms and 1–160 steps.');
    }
    const pairs=axes.map(({pair,lo,hi,steps})=>{
      check(Array.isArray(pair)&&pair.length===2&&pair[0]!==pair[1]&&pair.every(i=>int(i,0,atoms.length-1)),'Choose two different atoms per axis.');
      check(Number.isFinite(lo)&&Number.isFinite(hi)&&lo>=.15&&hi<=30&&hi>lo&&int(steps,2,axes.length===2?21:81),
        'Use 0.15 ≤ start < end ≤ 30 Å and 2–81 points (2–21 per axis for 2D).');
      return [...pair];
    });
    const nx=axes[0].steps,ny=axes[1]?.steps||1;
    check(nx*ny<=225,'Choose at most 225 geometries.');
    if(pairs.length===2){
      const common=pairs[0].filter(i=>pairs[1].includes(i));
      check(common.length<2,'Choose different pairs for X and Y.');
      if(common.length)for(const p of pairs)if(p[1]===common[0])p.reverse();
    }
    // Include both requested edges before finding connected fragments. Each shift
    // moves either both endpoints of the other edge, or neither of them.
    const supplied=input.links??Molecule.bonds(atoms);
    check(Array.isArray(supplied)&&supplied.length<=4096&&supplied.every(p=>Array.isArray(p)&&p.length>=2&&p.slice(0,2).every(i=>int(i,0,atoms.length-1))),'Invalid bond graph.');
    const edges=[...supplied,...pairs],settings={method,basisSet,charge,multiplicity,frozenCore,tuning};
    const dims=pairs.map(([a,b],k)=>{
      const d=distance(atoms[a],atoms[b]);check(d>.1,'Scan atoms must have distinct coordinates.');
      const direction=unit(sub(v(atoms[b]),v(atoms[a])));
      const seen=new Set([b]);
      for(const i of seen)for(const [p,q] of edges){
        if((p===a&&q===b)||(q===a&&p===b))continue;
        if(i===p)seen.add(q);if(i===q)seen.add(p);
      }
      const ring=seen.has(a),move=ring?[b]:[...seen];
      const {lo,hi,steps}=axes[k];
      return {pair:[a,b],label:[a,b].map(i=>atoms[i].el+(i+1)).join('–'),d,direction,move,ring,
        values:Array.from({length:steps},(_,i)=>lo+(hi-lo)*i/(steps-1))};
    });
    const order=[];
    for(let j=0;j<ny;j++)for(let i=0;i<nx;i++)order.push(j*nx+(j%2?nx-1-i:i));
    return {atoms:atoms.map(({el,x,y,z})=>({el,x,y,z})),settings,axes:dims,nx,ny,order,links:supplied.map(([a,b])=>[a,b])};
  }
  function point(plan,index){
    check(int(index,0,plan.nx*plan.ny-1),'Invalid scan point.');
    const atoms=plan.atoms.map(a=>({...a})),distances=[];
    for(const [k,axis] of plan.axes.entries()){
      const value=axis.values[k?Math.floor(index/plan.nx):index%plan.nx];distances.push(value);
      for(const i of axis.move)for(let n=0;n<3;n++)atoms[i][keys[n]]+=(value-axis.d)*axis.direction[n];
    }
    for(const [k,{pair:[a,b]}] of plan.axes.entries())
      check(Math.abs(distance(atoms[a],atoms[b])-distances[k])<1e-8,'The two distances could not be set independently.');
    return {index,distances,atoms};
  }
  function run(input,progress=()=>{}){
    const plan=prepare(input),points=Array(plan.order.length);
    const n=Chem.countBasis(plan.atoms,plan.settings.basisSet);
    check(n<=48,'Select a smaller basis or molecule for this local scan (≤48 basis functions).');
    let min=Infinity,max=-Infinity,best=-1;
    for(const [step,i] of plan.order.entries()){
      const p=points[i]=point(plan,i);
      try{
        if(input.relax){
          const constraints=plan.axes.map(({pair:[a,b]},j)=>'D('+(a+1)+','+(b+1)+')='+p.distances[j]).join('\n');
          const opt=Pathways.run({...plan.settings,task:'opt',atoms:p.atoms,maxSteps:input.maxSteps??32,tolerance:1e-5,constraints});
          const final=opt.frames.at(-1);
          p.atoms=final.atoms;p.gradient=final.gradient;p.steps=opt.frames.length-1;
          check(opt.converged,'Constrained relaxation did not converge.');
        }
        const r=Chem.run({...plan.settings,atoms:p.atoms});
        check(r.converged&&Number.isFinite(r.energy),'SCF did not converge.');
        p.energy=r.energy;p.basis=r.basis;p.orbitals=r.orbitals;
        if(p.energy<min){min=p.energy;best=i}
        max=Math.max(max,p.energy);
      }catch(e){p.error=e.message;p.energy=null}
      progress({phase:'energy',step:step+1,total:points.length,energy:p.energy});
    }
    check(best>=0,points[0].error||'No converged points.');
    for(const p of points)p.delta=Number.isFinite(p.energy)?(p.energy-min)*KJ:null;
    return {...plan,points,min,max,best,relaxed:!!input.relax};
  }
  function plane(scan,angle=0){
    check(Number.isFinite(angle)&&Math.abs(angle)<=180,'Slice angle must be between −180° and 180°.');
    const origin=v(scan.atoms[scan.axes[0].pair[0]]),u=scan.axes[0].direction;
    const perpendicular=a=>plus(a,u,-dot(a,u));
    let axis=scan.axes[1]?perpendicular(scan.axes[1].direction):[0,0,0];
    if(Math.hypot(...axis)<1e-6){
      const offsets=scan.atoms.map(a=>perpendicular(sub(v(a),origin)));
      axis=offsets.sort((a,b)=>dot(b,b)-dot(a,a))[0];
      if(Math.hypot(...axis)<1e-6)axis=perpendicular(Math.abs(u[1])<.9?[0,1,0]:[1,0,0]);
    }
    const w=unit(axis),r=angle*Math.PI/180,side=plus(w.map(x=>x*Math.cos(r)),cross(u,w),Math.sin(r)),normal=cross(u,side);
    const project=a=>{const d=sub(v(a),origin);return [dot(d,u),dot(d,side),dot(d,normal)]};
    let x0=Infinity,x1=-Infinity,y0=Infinity,y1=-Infinity;
    for(const p of scan.points)for(const a of p.atoms){
      const [x,y]=project(a);x0=Math.min(x,x0);x1=Math.max(x,x1);y0=Math.min(y,y0);y1=Math.max(y,y1);
    }
    const span=Math.max(x1-x0,y1-y0)+2.6;
    return {origin,u,side,normal,span,x0:(x0+x1-span)/2,y0:(y0+y1-span)/2,angle};
  }
  function coordinates(pl,x,y){return plus(plus(pl.origin,pl.u,pl.x0+x*pl.span),pl.side,pl.y0+y*pl.span)}
  function project(pl,a){
    const d=sub(v(a),pl.origin);
    return [(dot(d,pl.u)-pl.x0)/pl.span,(dot(d,pl.side)-pl.y0)/pl.span,dot(d,pl.normal)];
  }
  const indexOfMO=(mo,orbital)=>orbital==='homo'?mo.findLastIndex(o=>o.occupation>0):orbital==='lumo'?mo.findIndex(o=>!o.occupation):Number(orbital)-1;
  function autoAngle(scan,orbital){
    const p=scan.points[scan.best],o=p.orbitals[indexOfMO(p.orbitals,orbital)];
    if(!o)return 0;
    let best=-1,angle=0;
    for(const trial of [0,90,45,-45]){
      const pl=plane(scan,trial);
      let sum=0;
      for(let y=0;y<19;y++)for(let x=0;x<19;x++)
        sum+=Math.abs(Chem.evaluate(p.basis,o.coefficients,...coordinates(pl,x/18,y/18)));
      if(sum>best){best=sum;angle=trial}
    }
    return angle;
  }
  // Analytic two-centre overlap <previous MO | current MO>. Each primitive
  // is a normalized s or Cartesian p Gaussian, with centres in bohr.
  function moOverlap(A,ca,B,cb){
    let total=0;
    for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++){
      if(Math.abs(ca[i]*cb[j])<1e-16)continue;
      const a=A[i],b=B[j],d=sub(b.r,a.r),d2=dot(d,d);
      check(a.axis>=-1&&b.axis>=-1,'Phase matching requires S/P orbitals.');
      for(let k=0;k<a.alpha.length;k++)for(let m=0;m<b.alpha.length;m++){
        const x=a.alpha[k],y=b.alpha[m],p=x+y;
        const u=a.axis<0?1:d[a.axis]*y/p,v=b.axis<0?1:-d[b.axis]*x/p;
        const angular=u*v+(a.axis>=0&&a.axis===b.axis?.5/p:0);
        total+=ca[i]*cb[j]*a.w[k]*b.w[m]*angular*(Math.PI/p)**1.5*Math.exp(-x*y*d2/p);
      }
    }
    return total;
  }
  function differenceGrid(p,reference,quality){
    const g=Fields.grid({atoms:p.atoms.concat(reference.atoms),basis:p.basis,orbitals:p.orbitals,quality,kind:'density'});
    const rho0=Chem.makeDensityEvaluator(reference.basis,reference.orbitals);
    const {counts:[nx,ny,nz],origin:[ox,oy,oz],delta:[dx,dy,dz]}=g;
    let k=0;
    if(p===reference)g.field.fill(0);
    else for(let z=0;z<nz;z++)for(let y=0;y<ny;y++)for(let x=0;x<nx;x++){
      g.field[k]-=Math.fround(rho0(ox+x*dx,oy+y*dy,oz+z*dz));k++;
    }
    return {...g,atoms:p.atoms,kind:'difference'};
  }
  function report(scan,request={},progress=()=>{}){
    const {kind='density',orbital='homo',size=96,angle='auto'}=request;
    check(['density','mo','esp','difference'].includes(kind)&&int(size,24,160)&&size*size*scan.points.length<=6000000,'Invalid slice type or resolution.');
    const reference=kind==='difference'?(request.reference??scan.order.find(i=>!scan.points[i].error)):undefined;
    let rho0;
    if(kind==='difference'){
      const ref=scan.points[reference];
      check(int(reference,0,scan.points.length-1)&&ref&&!ref.error,'Choose a converged reference point.');
      rho0=Chem.makeDensityEvaluator(ref.basis,ref.orbitals);
    }
    const pl=plane(scan,angle==='auto'?(kind==='mo'?autoAngle(scan,orbital):0):angle);
    const points=scan.points.map(({basis,orbitals,...p})=>({...p}));
    // Every frame samples the same plane. Keep the reference in binary64
    // until subtraction (at most 200 KiB), never subtract two display grids.
    function sample(evaluate,values,subtract){
      const h=pl.span/(size-1);
      for(let j=0;j<size;j++){
        const [sx,sy,sz]=coordinates(pl,0,1-j/(size-1));
        for(let k=0;k<size;k++){
          const idx=j*size+k;
          const density=evaluate(sx+h*k*pl.u[0],sy+h*k*pl.u[1],sz+h*k*pl.u[2]);
          const value=subtract?density-subtract[idx]:density;
          values[idx]=Number.isFinite(value)?value:NaN;
        }
      }
    }
    let referenceGrid;
    let previous=null;
    for(const [step,i] of scan.order.entries()){
      const p=points[i],raw=scan.points[i];
      if(!p.error){
        let evaluate;
        if(kind==='density'||kind==='difference'){
          if(i!==reference){
            evaluate=Chem.makeDensityEvaluator(raw.basis,raw.orbitals);
            if(rho0&&!referenceGrid){
              referenceGrid=new Float64Array(size*size);
              sample(rho0,referenceGrid);
            }
          }
        }else if(kind==='esp')evaluate=Chem.makePotentialEvaluator(raw);
        else{
          const mo=raw.orbitals;
          const index=indexOfMO(mo,orbital);
          check(int(index,0,mo.length-1),'No such orbital. Choose HOMO or a valid 1-based MO index.');
          const o=mo[index],overlap=previous&&o.spin===previous.spin?
            moOverlap(previous.basis,previous.coefficients,raw.basis,o.coefficients):null;
          const sign=overlap<0?-1:1;
          p.mo={number:index+1,spin:o.spin||'',energy:o.energy,sign,overlap:overlap==null?null:Math.abs(overlap),
            uncertain:step>0&&(overlap==null||Math.abs(overlap)<.6)};
          previous={spin:o.spin,basis:raw.basis,coefficients:o.coefficients.map(c=>c*sign)};
          evaluate=(x,y,z)=>Chem.evaluate(raw.basis,previous.coefficients,x,y,z);
        }
        const values=p.field=new Float32Array(size*size);
        if(evaluate)sample(evaluate,values,referenceGrid);
      }else previous=null;
      progress({phase:'field',step:step+1,total:points.length});
    }
    return {...scan,points,plane:pl,kind,size,orbital,reference};
  }
  function csv(s){
    const pair=i=>s.axes[i]?.pair.map(k=>k+1).join('-')||'';
    const rows=['point,atom_X1,atom_X2,atom_Y1,atom_Y2,r1_A,r2_A,energy_Ha,delta_kJ_mol,converged,method,basis,charge,multiplicity,frozen_core'+(s.relaxed?',relaxed,iterations,projected_gradient_Ha_A':'')];
    const ids=i=>pair(i)?pair(i).split('-'):['',''];
    for(const p of s.points){
      const o=s.settings;
      rows.push([p.index+1,...ids(0),...ids(1),p.distances[0],p.distances[1],p.energy,p.delta,!p.error,o.method,o.basisSet,o.charge,o.multiplicity,o.frozenCore,...(s.relaxed?[true,p.steps,p.gradient]:[])].join(','));
    }
    if(s.kind==='mo'){
      rows[0]+=',MO,spin,phase_sign,absolute_overlap,uncertain';
      for(const [i,p] of s.points.entries()){
        const m=p.mo;
        rows[i+1]+=','+[m?.number,m?.spin,m?.sign,m?.overlap,m?.uncertain].join(',');
      }
    }
    if(s.kind==='difference'){
      rows[0]+=',density_reference_point';
      for(let i=1;i<rows.length;i++)rows[i]+=','+(s.reference+1);
    }
    return rows.join('\r\n')+'\r\n';
  }
  globalThis.PES=Object.freeze({prepare,point,run,report,plane,coordinates,project,csv,moOverlap,differenceGrid});
})();
