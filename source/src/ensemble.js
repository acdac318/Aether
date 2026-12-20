// Seeded small-molecule ensembles. All ranking energies come from Chem.run.
;(() => {
  'use strict';
  const {min,max,hypot,sin,cos,sqrt,PI}=Math;
  const finite=Number.isFinite;
  const check=(ok,message)=>{if(!ok)throw Error(message)};
  const integer=(x,lo,hi)=>Number.isSafeInteger(x)&&x>=lo&&x<=hi;
  const v=a=>[a.x,a.y,a.z],atom=(el,[x,y,z])=>({el,x,y,z}),add=(a,b,k=1)=>a.map((x,i)=>x+k*b[i]);
  const sub=(a,b)=>add(a,b,-1),mul=(a,k)=>a.map(x=>x*k),unit=a=>mul(a,1/hypot(...a));
  const dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0);
  const cross=([a,b,c],[d,e,f])=>[b*f-c*e,c*d-a*f,a*e-b*d];
  const centroid=atoms=>mul(atoms.reduce((s,a)=>add(s,v(a)),[0,0,0]),1/atoms.length);
  const radii={H:1.20,He:1.40,Li:1.82,Be:1.53,B:1.92,C:1.70,N:1.55,O:1.52,F:1.47,Ne:1.54,Na:2.27,Mg:1.73,Al:1.84,Si:2.1,P:1.8,S:1.8,Cl:1.75,Ar:1.88};
  const water=[{el:'O',x:0,y:0,z:0},{el:'H',x:.757,y:.587,z:0},{el:'H',x:-.757,y:.587,z:0}];
  function random(seed){
    let x=seed||0x3e77ac1;
    return ()=>{x^=x<<13;x^=x>>>17;x^=x<<5;return (x>>>0)/4294967296};
  }
  function direction(rand){
    const z=2*rand()-1,theta=2*PI*rand(),r=sqrt(1-z*z);
    return [r*cos(theta),r*sin(theta),z];
  }
  function rotate(atoms,rand){
    const h=rand(),a=2*PI*rand(),b=2*PI*rand();
    const q=[sqrt(1-h)*sin(a),sqrt(1-h)*cos(a),sqrt(h)*sin(b)],w=sqrt(h)*cos(b),c=centroid(atoms);
    return atoms.map(m=>{
      const p=sub(v(m),c),u=mul(cross(q,p),2);
      return atom(m.el,add(add(p,u,w),cross(q,u)));
    });
  }
  function rotors(atoms,links=Molecule.bonds(atoms)){
    check(Array.isArray(links)&&links.every(e=>Array.isArray(e)&&e.length>=2&&e[0]!==e[1]&&e.slice(0,2).every(k=>integer(k,0,atoms.length-1))),'Invalid bond list.');
    const neighbors=atoms.map(()=>[]);
    for(const [i,j] of links){neighbors[i].push(j);neighbors[j].push(i)}
    const out=[];
    for(const [i,j,order] of links){
      if((order!=null&&order!==1)||atoms[i].el==='H'||atoms[j].el==='H'||neighbors[i].length<2||neighbors[j].length<2)continue;
      const seen=new Set([j]);
      for(const a of seen)for(const b of neighbors[a])if(!(a===j&&b===i))seen.add(b);
      if(!seen.has(i))out.push({pair:[i,j],move:[...seen].filter(k=>k!==j)});
    }
    return out;
  }
  function twist(atoms,rotor,angle){
    const [i,j]=rotor.pair,origin=v(atoms[j]),axis=unit(sub(origin,v(atoms[i]))),theta=angle*PI/180;
    return atoms.map((a,k)=>{
      if(!rotor.move.includes(k))return a;
      const r=sub(v(a),origin);
      const rotated=add(add(mul(r,cos(theta)),cross(axis,r),sin(theta)),axis,(1-cos(theta))*dot(axis,r));
      return atom(a.el,add(origin,rotated));
    });
  }
  function conformers(input,emit,rand,n){
    const ctx=Pathways.context(input,emit),{atoms}=ctx;
    const {temperature=298.15,rmsd=.10,refineCount=4}=input;
    check(temperature>=1&&temperature<=5000&&rmsd>=.001&&rmsd<=2&&integer(refineCount,1,20),'Check temperature, RMSD and refinement count.');
    let bonds=rotors(atoms,input.links||Molecule.bonds(atoms));
    if(input.rotor)bonds=bonds.filter(r=>r.pair.every(k=>input.rotor.includes(k)));
    check(bonds.length,'No non-ring rotatable bond. Try H₂O₂ or choose a different bond.');
    const records=[];
    let failed=0,duplicates=0,refined=0;
    for(let i=0;i<n;i++){
      let mol=atoms;
      const angles=bonds.map(()=>i===0?0:bonds.length===1?360*i/n:360*rand());
      for(let j=0;j<bonds.length;j++)mol=twist(mol,bonds[j],angles[j]);
      if(mol.some((a,k)=>mol.slice(0,k).some(b=>Molecule.distance(a,b)<.45)))failed++;
      else if(records.some(p=>Pathways.rmsd(p.atoms,mol)<rmsd))duplicates++;
      else try{
        const energy=ctx.energy(mol.flatMap(v));
        records.push({atoms:mol,energy,angles,angle:angles.length===1?angles[0]:undefined});
      }catch{failed++}
      ctx.progress('torsion',i+1,n);
    }
    let frames=records.sort((a,b)=>a.energy-b.energy);
    if(input.relax){
      const top=frames.slice(0,refineCount);frames=[];
      for(const [i,p] of top.entries()){
        try{
          const opt=Pathways.minimize(ctx,p.atoms.flatMap(v),[],false);refined++;
          if(!opt.converged)failed++;
          else{
            const hit=frames.findIndex(q=>Pathways.rmsd(opt.result.atoms,q.atoms)<rmsd);
            const result={...opt.result,converged:true,angles:p.angles};
            if(hit<0)frames.push(result);
            else{duplicates++;if(result.energy<frames[hit].energy)frames[hit]=result}
          }
        }catch{failed++}
        ctx.progress('refine',i+1,top.length);
      }
      frames.sort((a,b)=>a.energy-b.energy);
    }
    check(frames.length,'No valid conformers. Increase iterations, reduce the basis or inspect the starting geometry.');
    const factors=frames.map(p=>Math.exp(-(p.energy-frames[0].energy)*2625.49963948/(.008314462618*temperature)));
    const sum=factors.reduce((a,b)=>a+b,0);
    frames.forEach((f,i)=>{f.coordinate=i+1;f.population=factors[i]/sum});
    return Pathways.finish({frames,focus:0,failed,duplicates,refined,temperature,rotors:bonds.map(b=>b.pair),
      evaluations:ctx.evaluations,relaxed:!!input.relax},input.task,ctx.opts);
  }
  // Translate a rigid molecule from infinity along a random ray until its
  // first pair reaches the requested scaled van der Waals contact.
  function place(host,guest,origin,rand,scale,jitter){
    const dir=direction(rand),rotated=rotate(guest,rand);
    let d=0;
    for(const a of host)for(const b of rotated){
      const u=sub(add(v(b),origin),v(a)),v0=dot(u,dir);
      const cutoff=scale*(radii[a.el]+radii[b.el]);
      const disc=v0*v0-dot(u,u)+cutoff*cutoff;
      if(disc>=0)d=max(d,sqrt(disc)-v0);
    }
    const offset=add(origin,dir,d+rand()*jitter);
    const members=rotated.map(b=>atom(b.el,add(v(b),offset)));
    let clearance=Infinity,ratio=Infinity;
    for(const a of host)for(const b of members){
      const r=Molecule.distance(a,b);clearance=min(clearance,r);ratio=min(ratio,r/(radii[a.el]+radii[b.el]));
    }
    check(ratio>=scale-1e-8,'Placement failed the collision check.');
    return {members,clearance,distance:norm2(offset,origin)};
  }
  const norm2=(a,b)=>hypot(...sub(a,b));
  function packing(input,emit,rand,n){
    const source=Pathways.geometry(input.atoms),guest=Pathways.geometry(input.guest||water),origin=centroid(source);
    const {contact=.84}=input;
    check(source.length+n*guest.length<=256,'Use at most 256 atoms including solvent.');
    const frames=[];
    let host=source;
    for(let i=0;i<n;i++){
      let best=null;
      for(let j=0;j<32;j++){
        const candidate=place(host,guest,origin,rand,contact,.2);
        if(!best||candidate.distance<best.distance)best=candidate;
      }
      host=host.concat(best.members);
      frames.push({atoms:host,energy:null,count:i+1,coordinate:i+1,clearance:best.clearance});
      emit({stage:'packing',iteration:i+1,total:n});
    }
    return Pathways.finish({frames,hostCount:source.length,solventSize:guest.length},input.task,
      {charge:input.charge??0,multiplicity:input.multiplicity??1});
  }
  function interactions(input,emit,rand,n){
    const host=Pathways.geometry(input.atoms),guest=Pathways.geometry(input.guest||water),origin=centroid(host);
    const {contact=.84,guestCharge=0}=input;
    check(integer(guestCharge,-50,50)&&host.length+guest.length<=24&&(input.multiplicity||1)===1,
      'Use small, closed-shell monomers with at most 24 atoms in total.');
    const a=Pathways.context({...input,atoms:host},emit),b=Pathways.context({...input,atoms:guest,charge:guestCharge},emit);
    const ab=Pathways.context({...input,atoms:host.concat(guest),charge:(input.charge||0)+guestCharge},emit);
    const ea=a.energy(host.flatMap(v)),eb=b.energy(guest.flatMap(v)),frames=[];
    let failed=0;
    for(let i=0;i<n;i++){
      const p=place(host,guest,origin,rand,contact,.45),atoms=host.concat(p.members);
      try{
        const energy=ab.energy(atoms.flatMap(v));
        frames.push({atoms,energy,interaction:(energy-ea-eb)*2625.49963948,clearance:p.clearance});
      }catch{failed++}
      emit({stage:'interaction',iteration:i+1,total:n});
    }
    check(frames.length,'No converged pair geometry. Check charge, basis and distance.');
    frames.sort((a,b)=>a.energy-b.energy).forEach((p,i)=>p.coordinate=i+1);
    return Pathways.finish({frames,failed,focus:0,monomers:[ea,eb],evaluations:ab.evaluations+2},input.task,ab.opts);
  }
  function run(input,emit=()=>{}){
    const {samples=12,seed=41,contact=.84,task}=input;
    check(integer(samples,1,task==='solvate'?48:128)&&integer(seed,0,4294967295)&&finite(contact)&&contact>=.65&&contact<=1.8,
      'Set 1–128 samples (≤48 solvent molecules), an integer seed and a contact factor from 0.65 to 1.8.');
    const rand=random(seed);
    if(task==='conformers')return conformers(input,emit,rand,samples);
    if(task==='solvate')return packing(input,emit,rand,samples);
    if(task==='interactions')return interactions(input,emit,rand,samples);
    throw Error('Unknown ensemble task.');
  }
  globalThis.Ensemble=Object.freeze({run,rotors,twist,water});
})();
