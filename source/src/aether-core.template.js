// One FP64 numerical core for every molecular method in the browser: integrals, J/K, orbital transformation, density
// functionals, self-consistency, response and derivatives of any one- and two-particle density. s to f shells.
// Reads basis-catalog.js. chem.js stays the reference engine and is not modified.
;(() => {
  'use strict';
  const BOHR=Chem.neo.BOHR,DEBYE=2.54174647;
  // exact exchange, Slater, VWN5, VWN-RPA, B88, LYP, PBE exchange, PBE correlation
  const functionals={lda:[0,1,0,0,0,0,0,0],svwn:[0,1,1,0,0,0,0,0],blyp:[0,0,0,0,1,1,0,0],pbe:[0,0,0,0,0,0,1,1],
    pbe0:[.25,0,0,0,0,0,.75,1],b3lyp:[.2,.08,0,.19,.72,.81,0,0]};
  const correlated={mp2:[1,1],'scs-mp2':[1.2,1/3]}; // opposite- and same-spin scales, all electrons
  const mass={H:1836.152673426,D:3670.482967655};
  const pb4d={s:[1.957,8.734,16.010,31.997],p:[9.438,13.795,24.028],d:[10.524,19.016]};
  let ops;
  function wasm(){
    if(ops)return ops;
    // Avoid iterating through hundreds of thousands of boxed characters
    // when each isolated worker first opens the same FP64 module.
    const encoded='%%WASM%%';
    let bytes;
    if(typeof Uint8Array.fromBase64==='function')bytes=Uint8Array.fromBase64(encoded);
    else{
      const raw=atob(encoded);
      bytes=new Uint8Array(raw.length);
      for(let i=0;i<raw.length;i++)bytes[i]=raw.charCodeAt(i);
    }
    return ops=new WebAssembly.Instance(new WebAssembly.Module(bytes),{}).exports;
  }
  // One allocation per call, sizes in doubles
  function call(sizes,body){
    if(!sizes.every(n=>Number.isSafeInteger(n)&&n>=0)||sizes.reduce((s,n)=>s+n,0)>0x0fffffff)
      throw Error('Invalid or excessive WebAssembly buffer size.');
    const w=wasm(),bytes=sizes.reduce((s,n)=>s+n*8,0),base=w.core_alloc(bytes)>>>0;
    if(!base)throw Error('Not enough browser memory for this calculation.');
    try{
      let at=base;
      const ptr=sizes.map(n=>{const p=at;at+=8*n;return p});
      return body(w,ptr,(k,n=sizes[k])=>new Float64Array(w.memory.buffer,ptr[k],n));
    }finally{w.core_release(base,bytes)}
  }
  const gamma=l=>{let g=Math.sqrt(Math.PI);for(let k=0;k<=l;k++)g*=k+.5;return g}; // Gamma(l + 3/2)
  const radial=(l,a)=>Math.sqrt(2*(2*a)**(l+1.5)/gamma(l));
  const letters=(l,m)=>['s','p'+'xyz'[m],'d'+(m-2),'f'+(m-3)][l];
  // Numeric spherical shells {element:[[l,[exponent,c1,...],...],...]} to core records, functions in PySCF order.
  function shells(symbols,catalog,quantum=[]){
    const shell=[],func=[],exps=[],coef=[],label=[],species=[];
    let ao=0;
    const put=(atom,e,list,kind)=>{shell.push(atom,e.length,exps.length,list.length,func.length/4,kind);exps.push(...e);for(const [a,l,m,c] of list){func.push(a,l,m,coef.length);coef.push(...c)}};
    symbols.forEach((el,atom)=>{
      const rows=catalog?.[el];
      if(!Array.isArray(rows)||!rows.length)throw Error('This basis has no functions for '+el+'.');
      const local=[],count=[0,1,2,3];
      for(const [l,...prim] of rows.map((r,i)=>[r,i]).sort((a,b)=>a[0][0]-b[0][0]||a[1]-b[1]).map(r=>r[0])){
        if(!Number.isInteger(l)||l<0||l>3||!prim.length||prim[0].length<2||
           prim.some(p=>p.length!==prim[0].length||p[0]<=0||!p.every(Number.isFinite)))
          throw Error('Use finite s, p, d and f shells with positive exponents.');
        const e=prim.map(p=>p[0]);
        for(let k=1;k<prim[0].length;k++){
          let c=prim.map(p=>p[k]*radial(l,p[0])),n=0;
          for(let i=0;i<e.length;i++)for(let j=0;j<e.length;j++)n+=c[i]*c[j]/radial(l,(e[i]+e[j])/2)**2;
          if(!(n>0&&Number.isFinite(n)))throw Error('Invalid contraction norm.');
          c=c.map(v=>v/Math.sqrt(n));
          // s and p functions with equal exponents share one shell and all of its integrals
          let s=l<2?local.find(s=>!s.l.has(l)&&!s.l.has(2)&&s.e.length===e.length&&s.e.every((v,i)=>v===e[i])):null;
          if(!s){s={l:new Set(),e,f:[]};local.push(s)}
          s.l.add(l);
          const number=++count[l];
          for(let m=0;m<2*l+1;m++){s.f.push([ao++,l,m,c]);label.push({atom,l,m,label:number+letters(l,m)});species.push(0)}
        }
      }
      for(const s of local)put(atom,s.e,s.f,0);
    });
    const electrons=ao;
    // uncontracted nuclear functions, exponents scaled with the square root of the mass
    quantum.forEach(({atom,isotope='H',basis=pb4d},k)=>['s','p','d'].forEach((name,l)=>{for(const x of basis[name]||[]){
      const a=x*Math.sqrt(mass[isotope]/mass.H),list=[];
      for(let m=0;m<2*l+1;m++){list.push([ao++,l,m,[radial(l,a)]]);label.push({atom,l,m,label:letters(l,m),species:k+1});species.push(k+1)}
      put(atom,[a],list,k+1);
    }}));
    return {shell,func,exps,coef,n:ao,electrons,label,species};
  }
  // Spherical atomic densities in STO-3G, orthogonalised on each centre
  function atomic(Z,list){
    const n=list.n,P=new Float64Array(n*n),fn=[];
    for(let k=0;k<list.func.length;k+=4)fn[list.func[k]]={l:list.func[k+1],m:list.func[k+2],at:list.func[k+3]};
    for(let s=0;s<list.shell.length;s+=6)for(let j=0;j<list.shell[s+3];j++)fn[list.func[4*(list.shell[s+4]+j)]].e=list.exps.slice(list.shell[s+2],list.shell[s+2]+list.shell[s+1]);
    const S=(a,b)=>{let v=0;if(fn[a].l!==fn[b].l||fn[a].m!==fn[b].m)return 0;
      fn[a].e.forEach((x,i)=>fn[b].e.forEach((y,j)=>{v+=list.coef[fn[a].at+i]*list.coef[fn[b].at+j]/radial(fn[a].l,(x+y)/2)**2}));return v};
    Z.forEach((z,atom)=>{
      const pop={'1s':Math.min(z,2),'2s':Math.min(2,z-2),'2p':Math.min(6,z-4)/3,'3s':Math.min(2,z-10),'3p':Math.min(6,z-12)/3},done=[];
      list.label.forEach((q,k)=>{
        const w=q.atom===atom?pop[q.label.slice(0,2)]:0;
        if(!(w>0))return;
        const v=new Map([[k,1]]);
        for(const u of done){let p=0;for(const [i,x] of u)for(const [j,y] of v)p+=x*y*S(i,j);if(p)for(const [i,x] of u)v.set(i,(v.get(i)||0)-p*x)}
        let t=0;for(const [i,x] of v)for(const [j,y] of v)t+=x*y*S(i,j);
        for(const [i,x] of v)v.set(i,x/Math.sqrt(t));
        done.push(v);
        for(const [i,x] of v)for(const [j,y] of v)P[i*n+j]+=w*x*y;
      });
    });
    return P;
  }
  const catalogFor=name=>globalThis.BasisCatalog?.[name];
  const methods=['rhf','uhf','cis',...Object.keys(functionals),...Object.keys(correlated)];
  let available;
  function supports(method,basisSet,frozenCore=false){
    if(!methods.includes(method)||(frozenCore&&Object.hasOwn(correlated,method))||!catalogFor(basisSet))return false;
    if(available===undefined){
      try{available=!!wasm().core_run}catch{available=false}
    }
    return available;
  }
  function checkArray(row,size){
    if(row?.length!==size||!row.every(Number.isFinite))throw Error('Expected a finite array of length '+size+'.');
  }

  // A molecule with its shell pairs, screening bounds and stored integrals. Call close() when finished.
  function open({atoms,charge=0,basisSet='sto-3g',catalog=catalogFor(basisSet),pointCharges=[],quantum=[],screening=1e-13}){
    if(!atoms?.length||!Number.isInteger(charge)||!pointCharges.every(a=>Number.isFinite(a.q))||
       !Number.isFinite(screening)||screening<0)throw Error('Check atoms, charge, point charges and screening.');
    if(new Set(quantum.map(q=>q.atom)).size!==quantum.length||quantum.some(q=>
      !Number.isInteger(q.atom)||atoms[q.atom]?.el!=='H'||!Object.hasOwn(mass,q.isotope??'H')||
      (q.basis&&(!q.basis.s?.length||['s','p','d'].some(l=>q.basis[l]?.some(x=>!Number.isFinite(x)||x<=0))))))
      throw Error('Select distinct hydrogen sites, H or D, and positive nuclear exponents.');
    const symbols=atoms.map(a=>a.el),Z=symbols.map(s=>Chem.atomicNumbers[s]),centers=atoms.concat(pointCharges),na=atoms.length,nc=centers.length;
    if(Z.some(z=>!z)||!centers.every(a=>[a.x,a.y,a.z].every(v=>Number.isFinite(v)&&Math.abs(v)<=1e5)))throw Error('Check the elements (H through Ar) and coordinates in Å.');
    for(let i=0;i<na;i++)for(let j=0;j<i;j++)if(Math.hypot(atoms[i].x-atoms[j].x,atoms[i].y-atoms[j].y,atoms[i].z-atoms[j].z)<.1)throw Error('Atoms '+(j+1)+' and '+(i+1)+' must be at least 0.1 Å apart.');
    const list=shells(symbols,catalog,quantum),n=list.n,nn=n*n,ne=list.electrons,electrons=Z.reduce((a,b)=>a+b,0)-charge;
    const xyz=centers.flatMap(a=>[a.x/BOHR,a.y/BOHR,a.z/BOHR]),fixed=[...Z.map((z,i)=>quantum.some(q=>q.atom===i)?0:z),...pointCharges.map(a=>a.q)];
    // hand the records of a shell list to body(pointer to the molecule struct)
    const molecule=(q,cut,body)=>call([3*nc,nc,q.shell.length/2,q.func.length/2,q.exps.length,q.coef.length,8],(w,p,view)=>{
      view(0).set(xyz);view(1).set(fixed);
      new Int32Array(w.memory.buffer,p[2],q.shell.length).set(q.shell);new Int32Array(w.memory.buffer,p[3],q.func.length).set(q.func);
      view(4).set(q.exps);view(5).set(q.coef);
      new Uint32Array(w.memory.buffer,p[6],11).set([nc,na,q.shell.length/6,q.n,...p.slice(0,6),1]);
      new Float64Array(w.memory.buffer,p[6]+48,2).set([cut,cut]);
      return body(p[6],w);
    });
    let handle=molecule(list,screening,(m,w)=>w.core_open(m));
    const alive=()=>{if(!handle)throw Error('This molecule was closed.');return handle};
    const same=(k,q)=>k.every((v,i)=>v===q[i]);
    function guess(){ // electronic density of superposed atoms in this basis
      const only=quantum.length?shells(symbols,catalog):list,mini=shells(symbols,catalogFor('sto-3g')),seed=atomic(Z,mini);
      if(basisSet==='sto-3g'&&same(mini.exps,only.exps))return seed;
      return molecule(only,1e-12,a=>molecule(mini,1e-12,b=>call([mini.n**2,ne*ne],(w,p,view)=>{view(0).set(seed);w.core_project(a,b,p[0],p[1]);return view(1).slice()})));
    }
    const core={n,electrons:ne,label:list.label,atoms,
      close(){if(handle){wasm().core_close(handle);handle=0}},
      get bytes(){return wasm().core_stored(alive())},
      // tolerance > 0: Cholesky vectors. < 0: nothing stored. 0: packed integrals.
      store(tolerance=0){if(!Number.isFinite(tolerance))throw Error('Invalid storage threshold.');
        const r=wasm().core_store(alive(),tolerance);if(r<0)throw Error('The integral compression did not reach its threshold.');return r},
      one(){return call([6*nn],(w,p,view)=>{w.core_one(alive(),p[0]);const o=view(0),m=k=>o.slice(k*nn,(k+1)*nn);return {overlap:m(0),kinetic:m(1),attraction:m(2),dipole:[m(3),m(4),m(5)]}})},
      jk(matrices,{symmetric=false,exchange=true}={}){const k=matrices.length;
        if(!k)throw Error('At least one density is required.');
        matrices.forEach(row=>checkArray(row,nn));
        return call([k*nn,k*nn,k*nn],(w,p,view)=>{matrices.forEach((d,i)=>view(0).set(d,i*nn));
        w.core_jk(alive(),k,p[0],+symmetric+2*exchange,p[1],p[2]);const cut=v=>matrices.map((_,i)=>v.slice(i*nn,(i+1)*nn));return {J:cut(view(1)),K:exchange?cut(view(2)):null}})},
      // (pq|rs) for four blocks of orbitals stored in rows
      transform(...c){const m=c.map(a=>a.length/n),size=m.reduce((a,b)=>a*b,1);
        if(m.length!==4||m.some(k=>!Number.isInteger(k)||k<1||k>n))throw Error('Supply four orbital blocks.');
        c.forEach((row,i)=>checkArray(row,m[i]*n));
        return call([2,m.reduce((a,b)=>a+b,0)*n,size],(w,p,view)=>{
        new Uint32Array(w.memory.buffer,p[0],4).set(m);let at=0;for(const a of c){view(1).set(a,at);at+=a.length}w.core_transform(alive(),p[0],p[1],p[2]);return view(2).slice()})},
      // Derivatives (Ha/bohr) of sum pt dT + pv dV - w dS + 1/2 sum over densities. j and k are [matrix, weight] lists.
      derivative({pt,pv,w:weighted,j=[],k=[],tolerance=1e-10,nuclear=true}){const nj=j.length,nk=k.length;return call([nn,nn,nn,nj+1,nj*nn+1,nk+1,nk*nn+1,3*nc],(w,p,view)=>{
        for(const row of [pt,pv,weighted])checkArray(row,nn);
        for(const [d,x] of [...j,...k]){checkArray(d,nn);if(!Number.isFinite(x))throw Error('Invalid weight.')}
        view(0).set(pt);view(1).set(pv);view(2).set(weighted);j.forEach(([d,x],i)=>{view(3)[i]=x;view(4).set(d,i*nn)});k.forEach(([d,x],i)=>{view(5)[i]=x;view(6).set(d,i*nn)});view(7).fill(0);
        w.core_gradient(alive(),p[0],p[1],p[2],nj,p[3],p[4],nk,p[5],p[6],0,tolerance,p[7]);if(nuclear)w.core_nuclear(alive(),p[7]);return view(7).slice()})},
      guess,run,neo};
    // rhf, uhf, mp2, scs-mp2, cis or a functional: energy, orbitals, properties and optional analytic gradient (Ha/Å)
    function run({method='rhf',multiplicity=1,restart,orbitals,gradient=true,tolerance=1e-8,energyTolerance=1e-10,maxIterations=80,gradientCutoff=1e-10,
        grid=2,startGrid=grid>0?0:-1,roots=6,triplet=false,state=0,compress=false,frozenCore=false}={}){
      const mix=functionals[method],uhf=method==='uhf',scale=correlated[method],cis=method==='cis'?roots:0,spins=uhf?2:1,a=(electrons+multiplicity-1)/2,b=electrons-a;
      if(!methods.includes(method))throw Error('Choose '+methods.join(', ').toUpperCase()+'.');
      if(scale&&frozenCore)throw Error('The analytic MP2 core requires all electrons.');
      if(mix&&(!Number.isInteger(grid)||grid<0||grid>4||!Number.isInteger(startGrid)||startGrid< -1||startGrid>4))
        throw Error('DFT grid levels must be integers from 0 to 4.');
      if(method!=='cis'&&(state!==0||triplet))throw Error('Specify CIS for an excited state.');
      if(orbitals&&restart)throw Error('Supply orbitals or a density restart.');
      if(quantum.length||!Number.isInteger(multiplicity)||multiplicity<1||!Number.isInteger(maxIterations)||maxIterations<1||
         ![tolerance,energyTolerance,gradientCutoff].every(x=>Number.isFinite(x)&&x>0))
        throw Error('Check spin and convergence settings. Use neo() for quantum nuclei.');
      if(method==='cis'&&(!Number.isInteger(cis)||cis<1||cis>a*(n-a)||!Number.isInteger(state)||state<0||state>cis))
        throw Error('Invalid CIS roots or selected state.');
      if(orbitals||restart){
        const rows=orbitals||restart.matrices;
        if(rows?.length!==spins)throw Error('Incompatible SCF restart.');
        rows.forEach(row=>checkArray(row,nn));
      }
      if(!Number.isInteger(a)||b<0||a>n||!uhf&&(electrons%2||multiplicity!==1||electrons<2))throw Error('Check charge, multiplicity and method.');
      // Cholesky seeding is opt-in. The exact Fock checks still apply.
      const pairs=n*(n+1)/2,large=!scale&&!cis&&(compress===true||compress==='auto'&&pairs*(pairs+1)*4*spins>2**27);
      if((large?30*n**3:pairs*(pairs+1)*4*(scale||cis?3:spins))>1.5e9)throw Error('The integrals of '+n+' functions exceed the browser memory limit.');
      if(large)core.store(1e-3);
      return call([spins*nn,21,4+3*nc+spins*(2*nn+n)+6*nn+7+4*cis],(w,p,view)=>{
        if(orbitals)orbitals.forEach((c,k)=>view(0).set(c,k*nn));
        else if(restart)restart.matrices.forEach((d,k)=>view(0).set(d,k*nn));
        else{const d=guess(),g=view(0);if(!uhf)g.set(d);else for(let i=0;i<nn;i++){const v=d[i]/Z.reduce((s,z)=>s+z,0);g[i]=v*a;g[nn+i]=v*b}}
        view(1).set([tolerance,energyTolerance,maxIterations,+gradient,+!!orbitals,gradientCutoff,mix?grid:-1,mix?startGrid:-1,...(mix||Array(8).fill(0)),...(scale||[0,0]),cis,+triplet,state]);
        const code=w.core_run(alive(),spins,a,b,p[0],p[1],p[2]);
        if(code)throw Error(['','SCF did not converge in '+maxIterations+' iterations.','The orbital response did not converge.','The excited states did not converge.'][code]);
        const o=view(2);
        let k=4;
        const take=m=>o.slice(k,k+=m),part=(g,i,j)=>Array.from(g.subarray(i,j),v=>v/BOHR);
        const r={energy:o[0],iterations:o[1],commutator:o[2],exactChecks:o[3],converged:true,n,na:a,nb:b,label:list.label},g=take(3*nc);
        if(gradient){r.gradient=part(g,0,3*na);if(pointCharges.length)r.pointChargeGradients=pointCharges.map((_,i)=>part(g,3*(na+i),3*(na+i+1)))}
        r.density=[];r.orbitals=[];r.levels=[];
        for(let s=0;s<spins;s++){r.density.push(take(nn));r.orbitals.push(take(nn));r.levels.push(take(n))}
        r.overlap=take(nn);r.kinetic=take(nn);r.attraction=take(nn);
        const total=(x,e)=>DEBYE*(atoms.reduce((s,q,i)=>s+Z[i]*q[x]/BOHR,0)-e);
        r.dipole=['x','y','z'].map(x=>{const M=take(nn);let e=0;for(const P of r.density)for(let i=0;i<nn;i++)e+=M[i]*P[i];return total(x,e)});
        const [ref,os,ss,...d]=take(7);
        r.scfEnergy=ref;r.integralBytes=d[3];r.compressed=large;
        if(scale)Object.assign(r,{correlationEnergy:r.energy-ref,oppositeSpinEnergy:os,sameSpinEnergy:ss,referenceDipole:r.dipole,dipole:['x','y','z'].map((x,k)=>total(x,d[k]))}); // relaxed MP2 density
        if(cis)r.states=Array.from({length:cis},()=>{const [energy,...t]=take(4),f=t.reduce((s,v)=>s+v*v,0);return {spin:triplet?'triplet':'singlet',energy,transitionDipole:t,oscillatorStrength:2/3*energy*f}});
        return r;
      });
    }
    // Electrons coupled to quantum H or D nuclei, with the gradient of the basis centres
    function neo({method='neo-hf',multiplicity=1,density=null,gradient=true,tolerance=1e-8,maxIterations=100,gradientCutoff=1e-10}={}){
      if(method!=='neo-hf'||multiplicity!==1||!Number.isInteger(maxIterations)||maxIterations<1||
         ![tolerance,gradientCutoff].every(v=>Number.isFinite(v)&&v>0))
        throw Error('The nuclear core supports closed-shell NEO-HF with positive convergence settings.');
      if(!quantum.length||electrons%2||electrons<2||electrons>2*ne)throw Error('Choose at least one quantum nucleus and a closed electronic shell.');
      if(density)checkArray(density,ne*ne);
      const size=[ne,...quantum.map((_,k)=>list.species.filter(s=>s===k+1).length)];
      return call([quantum.length,ne*ne,4+3*nc+size.reduce((s,m)=>s+2*m*m+m,0)],(w,p,view)=>{
        // Projecting the initial guess can grow Wasm memory and detach existing views.
        const initial=density||guess();
        view(0).set(quantum.map(q=>mass[q.isotope||'H']));view(1).set(initial);
        if(w.core_neo(alive(),electrons/2,quantum.length,p[0],p[1],tolerance,maxIterations,+gradient,gradientCutoff,p[2]))throw Error('NEO-HF did not converge in '+maxIterations+' iterations.');
        const o=view(2);let k=4+3*nc;const take=m=>o.slice(k,k+=m);
        return {energy:o[0],iterations:o[1],commutator:o[2],converged:true,gradient:gradient?Array.from(o.subarray(4,4+3*na),v=>v/BOHR):undefined,
          species:size.map(m=>({n:m,density:take(m*m),orbitals:take(m*m),levels:take(m)}))};
      });
    }
    return core;
  }
  // Open, solve and close: the call used by optimisation, frequencies, reaction paths and dynamics
  function point(input){
    // A spin-scaled atomic guess can lock UHF into a symmetry-restricted
    // stationary point. Use the existing independent stability search for
    // supported cold starts and retain its state diagnostics.
    let reference;
    const basis=input.basisSet??'sto-3g';
    if(input.method==='uhf'&&!input.orbitals&&!input.restart&&!input.catalog&&
       !input.quantum?.length&&!input.pointCharges?.length&&Chem.basisSets.includes(basis)&&
       Chem.countBasis(input.atoms,basis)<=Chem.maxBasis){
      reference=Chem.run({method:'uhf',atoms:input.atoms,basisSet:basis,
        charge:input.charge??0,multiplicity:input.multiplicity??1});
      input={...input,restart:reference.restart};
    }
    const c=open(input);
    try{
      const r=input.quantum?.length?c.neo(input):c.run(input);
      if(reference){
        if(!reference.converged||!(Math.abs(r.energy-reference.energy)<1e-9))
          throw Error('The UHF solution changed electronic states.');
        r.reference={energy:reference.energy,spinSquared:reference.spinSquared,
          iterations:reference.diagnostics.totalCycles,stateSearch:reference.stateSearch};
      }
      return r;
    }finally{c.close()}
  }
  function eigh(matrix,n){
    if(!Number.isInteger(n)||n<1)throw Error('Invalid matrix dimension.');
    checkArray(matrix,n*n);
    return call([n*n,n],(w,p,view)=>{view(0).set(matrix);if(w.core_eigh(n,p[0],p[1]))throw Error('Matrix diagonalization failed.');return {vectors:view(0).slice(),values:view(1).slice()}});
  }
  globalThis.AetherCore=Object.freeze({open,point,eigh,shells,supports,catalogFor,methods:Object.freeze(methods),BOHR});
})();
