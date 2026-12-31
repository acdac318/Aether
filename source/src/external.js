// Shared by the browser and bridge/method.cjs. Only data crosses the boundary.
;(() => {
  'use strict';
  const FORMAT='aether.external.v1', EV_PER_HA=27.211386245981;
  const elements=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn'.split(' ');
  elements.push(...'Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split(' '));
  const finite=Number.isFinite;
  function check(ok,message) { if (!ok) throw Error(message); }
  function label(value,max) {
    check(typeof value==='string' && value.trim() && value.length<=max &&
      !/[\x00-\x1f\x7f\u202a-\u202e\u2066-\u2069]/u.test(value),'分子名・手法名を確認してください。');
    return value.trim();
  }
  function geometry(input) {
    const {atoms,name,charge,multiplicity=1}=input;
    check(Array.isArray(atoms) && atoms.length>=1 && atoms.length<=4096,'Use 1–4096 atoms.');
    check(Number.isInteger(charge) && Math.abs(charge)<=512,'電荷は −512〜512 の整数です。');
    const clean=[],cells=new Map();
    let electrons=-charge;
    for (const a of atoms) {
      check(a && elements.indexOf(a.el)>0,'使用できる元素は H〜Lr です。');
      const {el,x,y,z}=a;
      check([x,y,z].every(v=>finite(v) && Math.abs(v)<=1e4),'原子座標を Å で指定してください。');
      const [i,j,k]=[x,y,z].map(v=>Math.floor(10*v));
      for(let a=i-1;a<=i+1;a++)for(let b=j-1;b<=j+1;b++)for(let c=k-1;c<=k+1;c++){
        const nearby=cells.get(a+','+b+','+c);
        if(nearby)check(nearby.every(n=>Math.hypot(x-n.x,y-n.y,z-n.z)>=0.1),'原子間距離が 0.1 Å 未満です。');
      }
      const cell=i+','+j+','+k;
      if(!cells.has(cell))cells.set(cell,[]);
      cells.get(cell).push({x,y,z});
      clean.push({el,x,y,z});
      electrons+=elements.indexOf(el);
    }
    check(Number.isInteger(multiplicity) && multiplicity>=1 && multiplicity<=1024 &&
      multiplicity<=electrons+1 && (electrons-multiplicity+1)%2===0,'電子数とスピン多重度が一致しません。');
    return {name:label(name,64),atoms:clean,charge,multiplicity,electrons};
  }
  function request(project) {
    check(project?.format==='aether.project.v1','Aether プロジェクト JSON を指定してください。');
    return {format:'aether.method.v1',lengthUnit:'angstrom',...geometry(project)};
  }
  function readResult(obj) {
    check(obj?.format===FORMAT,'Aether 外部計算結果 JSON を指定してください。');
    const m=geometry(obj);
    const core=obj.ecpElectrons??0;
    check(Number.isInteger(core)&&core>=0&&core<=m.electrons&&(!core||['def2','custom','crenbl'].includes(obj.ecp)),'Invalid ECP electron count.');
    if(obj.ecp==='def2')check(core>0&&core===PySCFOptions.profile(m.atoms).core,'Inconsistent def2-ECP core.');
    m.electrons-=core;
    check(m.electrons>=m.multiplicity-1&&(m.electrons-m.multiplicity+1)%2===0,'Inconsistent active spin.');
    const {method,energyUnit,energy,energies=[],charges=[],orbitals=[],dipole,dipoleDebye}=obj;
    check(energyUnit==='Ha'||energyUnit==='eV','energyUnit は Ha または eV を指定してください。');
    check(obj.converged===undefined || obj.converged===true,'未収束の結果は読み込めません。');
    const factor=energyUnit==='Ha'?1:1/EV_PER_HA;
    check(finite(energy) && Array.isArray(energies) && energies.length<=(obj.task?2048:1000) && energies.every(finite),
      'エネルギーと履歴を有限な数値で指定してください。');
    check(Array.isArray(charges) && (!charges.length || (charges.length===m.atoms.length &&
      charges.every(finite) && Math.abs(charges.reduce((a,b)=>a+b,0)-m.charge)<=1e-3)),
      '原子電荷の個数または合計が一致しません。');
    check(Array.isArray(orbitals) && orbitals.length<=16384,'軌道数が上限を超えています。');
    let n=0,spin=0;
    const unrestricted=orbitals.some(o=>o?.spin!==undefined);
    const levels=orbitals.map((o,i)=>{
      check(o && finite(o.energy) && [0,1,2].includes(o.occupation) &&
        (!i || (o.energy>=orbitals[i-1].energy && (unrestricted||obj.electronicSettings?.reference==='ROHF'||o.occupation<=orbitals[i-1].occupation))),
        '軌道はエネルギーの低い順に並べ、占有数は 2、1、0 の順にしてください。');
      n+=o.occupation;
      if(unrestricted){
        check(['alpha','beta'].includes(o.spin)&&o.occupation<=1,'Invalid spin orbital.');
        spin+=o.spin==='alpha'?o.occupation:-o.occupation;
        return {energy:o.energy*factor,occupation:o.occupation,spin:o.spin};
      }
      return {energy:o.energy*factor,occupation:o.occupation};
    });
    if(unrestricted)check(spin===m.multiplicity-1,'Spin occupations disagree with multiplicity.');
    check(!levels.length || n===m.electrons,'軌道占有数の合計が電子数と一致しません。');
    const out={format:FORMAT,...m,method:label(method,obj.task?280:100),converged:true,
      energyUnit:'Ha',energy:energy*factor,energies:energies.map(e=>e*factor),
      charges:[...charges],orbitals:levels};
    if(obj.orcaEvidence!==undefined){
      const e=obj.orcaEvidence;
      check(e&&/^ORCA\b/.test(method)&&(e.version===null||typeof e.version==='string'&&/^\d{1,3}\.\d{1,3}(?:\.\d{1,4})?$/.test(e.version))&&
        [null,'TDA','full'].includes(e.response)&&[e.nRoots,e.iRoot].every(x=>x===null||Number.isInteger(x)&&x>=1&&x<=50)&&
        (e.iRoot===null||e.iRoot<=e.nRoots)&&e.basisMap&&typeof e.basisMap==='object'&&!Array.isArray(e.basisMap),'Invalid ORCA evidence.');
      const basisMap={};
      for(const [k,v] of Object.entries(e.basisMap)){
        check((m.atoms.some(a=>a.el===k)||/^[1-9]\d*$/.test(k)&&Number(k)<=m.atoms.length)&&
          typeof v==='string'&&/^[a-z0-9,()*+.-]{1,64}$/.test(v),'Invalid ORCA assignment.');
        basisMap[k]=v;
      }
      out.orcaEvidence={version:e.version,requested:label(e.requested,4096),echoed:e.echoed===null?null:label(e.echoed,4096),basisMap,
        response:e.response,nRoots:e.nRoots,iRoot:e.iRoot};
    }
    if(obj.ecp!==undefined||core){
      check(['none','def2','custom','crenbl'].includes(obj.ecp),'Invalid effective core potential.');
      Object.assign(out,{ecp:obj.ecp,ecpElectrons:core});
    }
    for(const k of ['x2c','sgx'])if(obj[k]!==undefined){check(typeof obj[k]==='boolean','Invalid Hamiltonian flag.');out[k]=obj[k]}
    if(obj.electronicSettings){
      const {pyscfVersion,basis,xc,reference,integrals,hamiltonian,alpha,beta}=obj.electronicSettings;
      check((reference==='GHF'?alpha===null&&beta===null&&!unrestricted&&levels.every(o=>o.occupation<=1):
        Number.isInteger(alpha)&&Number.isInteger(beta)&&beta>=0&&alpha+beta===m.electrons&&alpha-beta===m.multiplicity-1)&&
        ['RHF','UHF','ROHF','GHF','RKS','UKS'].includes(reference)&&['conventional','DF','DF-J/SGX-K','fitted'].includes(integrals)&&
        (integrals==='DF-J/SGX-K')===!!obj.sgx&&hamiltonian===(core?obj.ecp+'-ECP':obj.x2c?'SFX2C-1e':'nonrelativistic'),'Inconsistent electronic settings.');
      out.electronicSettings={pyscfVersion:label(pyscfVersion,40),basis:label(basis,48),xc:xc===null?null:label(xc,92),reference,integrals,hamiltonian,alpha,beta};
    }
    if (dipole!==undefined || dipoleDebye!==undefined) {
      check(obj.dipoleUnit===undefined || obj.dipoleUnit==='D','双極子の単位は D です。');
      if (dipole!==undefined) {
        check(Array.isArray(dipole) && dipole.length===3 && dipole.every(finite),'双極子は 3 成分の数値配列です。');
        out.dipole=[...dipole];
        out.dipoleDebye=Math.hypot(...dipole);
      }
      if (dipoleDebye!==undefined) {
        check(finite(dipoleDebye) && dipoleDebye>=0 &&
          (!out.dipole || Math.abs(out.dipoleDebye-dipoleDebye)<1e-4),'双極子の大きさを確認してください。');
        if (!out.dipole) out.dipoleDebye=dipoleDebye;
      }
      check(finite(out.dipoleDebye),'双極子の値が上限を超えました。');
      out.dipoleUnit='D';
    }
    if(obj.reuse){
      const {digest,source,created,hit,recordHash}=obj.reuse;
      check(typeof digest==='string'&&/^[a-f0-9]{64}$/.test(digest)&&['local','imported','library'].includes(source)&&typeof hit==='boolean'&&
        (!recordHash||typeof recordHash==='string'&&/^[a-f0-9]{64}$/.test(recordHash))&&
        (Number.isFinite(created)||typeof created==='string'&&created.length<=40&&Number.isFinite(Date.parse(created))),'Invalid reuse provenance.');
      out.reuse={digest,source,created,hit,recordHash};
    }
    if(obj.task!==undefined)details(obj,out,factor);
    return out;
  }
  function sameSpecies(atoms,reference){
    check(atoms.length===reference.length&&atoms.every((a,i)=>a.el===reference[i].el),'Atom identities changed during optimization.');
  }
  function details(obj,out,factor){
    check(['sp','opt','freq','optfreq','tda','tddft'].includes(obj.task),'Invalid calculation task.');
    out.task=obj.task;
    if(obj.propertyOrigins!==undefined){
      check(obj.propertyOrigins&&typeof obj.propertyOrigins==='object'&&!Array.isArray(obj.propertyOrigins)&&Object.keys(obj.propertyOrigins).length<50,'Invalid property origins.');
      out.propertyOrigins=Object.fromEntries(Object.entries(obj.propertyOrigins).map(([k,v])=>{
        check(/^[a-zA-Z][a-zA-Z0-9]{0,40}$/.test(k),'Invalid property key');
        return [k,label(v,140)];
      }));
    }
    if(obj.effectiveSCFTolerance!==undefined){check(finite(obj.effectiveSCFTolerance)&&obj.effectiveSCFTolerance>0,'Invalid SCF tolerance');out.effectiveSCFTolerance=obj.effectiveSCFTolerance}
    if(obj.basisDigest!==undefined){check(/^[0-9a-f]{64}$/.test(obj.basisDigest),'Invalid basis digest');out.basisDigest=obj.basisDigest}
    if(obj.optimizationConverged!==undefined){check(typeof obj.optimizationConverged==='boolean','Invalid optimization flag');out.optimizationConverged=obj.optimizationConverged}
    if(obj.maxGradientHaBohr!==undefined){check(finite(obj.maxGradientHaBohr)&&obj.maxGradientHaBohr>=0,'Invalid gradient');out.maxGradientHaBohr=obj.maxGradientHaBohr}
    if(obj.gradientHaBohr!==undefined){
      const v=obj.gradientHaBohr;
      check(obj.task==='sp'&&Array.isArray(v)&&v.length===out.atoms.length&&v.every(row=>Array.isArray(row)&&row.length===3&&row.every(finite))&&
        Math.abs(Math.max(...v.flat().map(Math.abs))-obj.maxGradientHaBohr)<1e-8,'Invalid analytic gradient.');
      out.gradientHaBohr=v.map(row=>[...row]);
    }
    if(obj.execution!==undefined){
      const {device,requested,nao,packedMB,autoRI,scfCalls,stages,fallback,gpu4pyscf,cudaDevice,poolReservedMiB,riMP2}=obj.execution;
      const pairs=nao*(nao+1)/2;
      check(['cpu','gpu'].includes(device)&&(requested==='auto'||requested===device)&&
        Number.isInteger(nao)&&nao>0&&nao<=16384&&finite(packedMB)&&Math.abs(packedMB-4*pairs*(pairs+1)/1e6)<1e-6&&typeof autoRI==='boolean'&&
        Number.isInteger(scfCalls)&&scfCalls>0&&Array.isArray(stages)&&stages.length&&stages.length<=24&&
        stages.at(-1).converged===true,'Invalid SCF route.');
      out.execution={device,requested,nao,packedMB,autoRI,scfCalls,stages:stages.map(s=>{
        const {name,cycles,seconds,energyHa,converged}=s;
        check(['CDIIS','EDIIS','AH-Newton','Aether SCF','Fitted SCF'].includes(name)&&Number.isInteger(cycles)&&cycles>=0&&
          finite(seconds)&&seconds>=0&&finite(energyHa)&&typeof converged==='boolean','Invalid SCF stage.');
        return {name,cycles,seconds,energyHa,converged};
      })};
      if(stages.at(-1).name==='Aether SCF'||obj.execution.aether!==undefined){
        const q=obj.execution.aether,stats=stages.at(-1);
        check(stats.name==='Aether SCF'&&q?.format==='aether.scf.v1'&&q.converged===true&&q.energyHa===stats.energyHa&&
          q.cycles===stats.cycles&&['auto','verify','search','koopman'].includes(q.mode)&&['tested','unchecked','review'].includes(q.state)&&
          Array.isArray(q.warnings)&&q.warnings.every(x=>typeof x==='string')&&
          Array.isArray(q.trace)&&q.trace.length===Math.min(q.cycles,200)&&q.trace.at(-1)?.verification===true&&
          q.trace.every(s=>Number.isInteger(s.iteration)&&Number.isInteger(s.history)&&finite(s.gradient)&&finite(s.gapHa)&&finite(s.shiftHa)&&
             (s.estimatedCycles===null||Number.isInteger(s.estimatedCycles))&&['initial','small','oscillating','diverging','contracting','stalled','unshifted'].includes(s.phase))&&
          Array.isArray(q.branches)&&q.branches.length===(q.mode==='search'?2:1)&&q.branches.every(b=>typeof b.seed==='string'&&
            typeof b.converged==='boolean'&&finite(b.energyHa)&&(b.overlap==null||finite(b.overlap))),'Invalid Aether SCF report.');
        out.execution.aether=structuredClone(q);
      }
      const fit=obj.execution.fitted,fitted=out.electronicSettings?.integrals==='fitted';
      check(fitted===(fit!==undefined)&&fitted===(stages.at(-1).name==='Fitted SCF'),'Invalid fitted integral route.');
      if(fitted){
        const {fittingFunctions,pairs,tensorMB,storage,nativeKernels,cheapPoints,accuratePoints}=fit;
        check([fittingFunctions,pairs,accuratePoints].every(n=>Number.isInteger(n)&&n>0)&&Number.isInteger(cheapPoints)&&cheapPoints>=0&&finite(tensorMB)&&tensorMB>0&&
          ['float64','float32'].includes(storage)&&typeof nativeKernels==='boolean','Invalid fitted integral report.');
        out.execution.fitted={fittingFunctions,pairs,tensorMB,storage,nativeKernels,cheapPoints,accuratePoints};
      }
      if(riMP2!==undefined){
        check(riMP2===true&&out.electronicSettings?.integrals==='DF','Invalid RI-MP2 route.');
        out.execution.riMP2=true;
      }
      if(device==='gpu'){
        check(Number.isInteger(cudaDevice)&&cudaDevice>=0&&finite(poolReservedMiB)&&poolReservedMiB>=0,'Invalid GPU route.');
        Object.assign(out.execution,{gpu4pyscf:label(gpu4pyscf,64),cudaDevice,poolReservedMiB});
      }else if(requested==='auto')out.execution.fallback=label(fallback,120);
    }
    if(obj.diagnostics!==undefined){
      check(obj.diagnostics&&typeof obj.diagnostics==='object'&&!Array.isArray(obj.diagnostics)&&Object.entries(obj.diagnostics).every(([key,x])=>['maxT1','maxT2','t1','d1','triplesHa','sameSpinHa','oppositeSpinHa','sameSpinScale','oppositeSpinScale'].includes(key)&&finite(x)),'Invalid diagnostics');
      out.diagnostics={...obj.diagnostics};
    }
    for(const key of ['newtonFallback','numericalHessian','soc'])if(obj[key]!==undefined){
      check(typeof obj[key]==='boolean','Invalid '+key);
      out[key]=obj[key];
    }
    if(obj.soc)check(obj.ecp==='crenbl'&&obj.electronicSettings?.reference==='GHF','Invalid SOC reference.');
    for(const key of ['spinPopulations','spinVectors','masses'])if(obj[key]!==undefined){
      const values=obj[key];
      check(Array.isArray(values)&&values.length===out.atoms.length&&values.every(v=>key==='spinVectors'?
        Array.isArray(v)&&v.length===3&&v.every(finite):finite(v)&&(key!=='masses'||v>0)),'Invalid '+key);
      out[key]=values.map(v=>Array.isArray(v)?[...v]:v);
    }
    if(obj.stability!==undefined){
      const {internal,external}=obj.stability||{};
      check(typeof internal==='boolean'&&(external===null||typeof external==='boolean'),'Invalid stability analysis.');
      out.stability={internal,external};
    }
    if(obj.eom!==undefined){
      const {branch,deltaEV}=obj.eom||{};
      check(['eom-ee','eom-ip','eom-ea'].includes(branch)&&Array.isArray(deltaEV)&&deltaEV.length>0&&deltaEV.length<=160&&deltaEV.every(finite),'Invalid EOM roots.');
      out.eom={branch,deltaEV:[...deltaEV]};
      if(branch==='eom-ee'&&out.multiplicity>1){
        const {sector,reference,deltaMs,residualHa}=obj.eom;
        check(sector==='spin-conserving'&&reference==='UCCSD'&&deltaMs===0&&out.electronicSettings?.reference==='UHF'&&
          Array.isArray(residualHa)&&residualHa.length===deltaEV.length&&residualHa.every(x=>finite(x)&&x>=0&&x<=5e-5),
          'Invalid spin-conserving EOM-EE-UCCSD result.');
        Object.assign(out.eom,{sector,reference,deltaMs,residualHa:[...residualHa]});
      }else check(out.multiplicity===1&&obj.eom.reference===undefined,'Unsupported EOM spin branch.');
    }
    if(obj.activeSpace!==undefined){
      const {indices,occupations,electrons,orbitals,energy,spinSquare,correction}=obj.activeSpace||{};
      check(Number.isInteger(orbitals)&&orbitals>=1&&orbitals<=out.orbitals.length&&Number.isInteger(electrons)&&electrons>=1&&electrons<=orbitals*2&&
        Array.isArray(indices)&&indices.length===orbitals&&indices.every(i=>Number.isInteger(i)&&i>0&&i<=out.orbitals.length)&&new Set(indices).size===orbitals&&
        Array.isArray(occupations)&&occupations.length===orbitals&&occupations.every(x=>finite(x)&&x>=-1e-6&&x<=2.000001)&&
        Math.abs(occupations.reduce((a,b)=>a+b,0)-electrons)<1e-5&&[energy,spinSquare,correction].every(finite)&&
        Math.abs((energy+correction)*factor-out.energy)<1e-6,'Invalid active space.');
      out.activeSpace={indices:[...indices],occupations:[...occupations],electrons,orbitals,energy:energy*factor,spinSquare,correction:correction*factor};
      const {stateWeights:w,stateRoots:roots,resources:rc}=obj.activeSpace;
      if(w!==undefined||roots!==undefined){
        check(out.multiplicity===1&&correction===0&&Array.isArray(w)&&w.length>1&&w.every(x=>finite(x)&&x>0&&x<=1)&&
          Math.abs(w.reduce((s,x)=>s+x,0)-1)<1e-10&&Array.isArray(roots)&&roots.length===w.length&&
          roots.every((z,i)=>z&&z.root===i+1&&z.weight===w[i]&&finite(z.energyHa)&&(!i||z.energyHa>=roots[i-1].energyHa-1e-8)&&
            finite(z.spinSquare)&&Math.abs(z.spinSquare)<1e-4&&Array.isArray(z.occupations)&&z.occupations.length===orbitals&&
            z.occupations.every(x=>finite(x)&&x>=-1e-6&&x<=2.000001)&&Math.abs(z.occupations.reduce((a,b)=>a+b,0)-electrons)<1e-5)&&
          Math.abs(roots.reduce((s,z)=>s+z.energyHa*z.weight,0)-energy*factor)<1e-8,'Invalid state-averaged CAS roots.');
        out.activeSpace.stateWeights=w.slice();
        out.activeSpace.stateRoots=roots.map(({root,energyHa,weight,spinSquare,occupations})=>({root,energyHa,weight,spinSquare,occupations:occupations.slice()}));
      }
      if(rc!==undefined){
        check(rc&&['determinants','spinStates','ciVectorBytes','estimatedMB','roots'].every(k=>Number.isSafeInteger(rc[k])&&rc[k]>0)&&
          rc.ciVectorBytes===8*rc.determinants&&rc.roots===(w?.length||1),'Invalid CAS resource report.');
        out.activeSpace.resources=Object.fromEntries(['determinants','spinStates','ciVectorBytes','estimatedMB','roots'].map(k=>[k,rc[k]]));
      }
    }
    if(obj.frozen!==undefined){
      check(Number.isInteger(obj.frozen)&&obj.frozen>=0&&obj.frozen<=256,'Invalid frozen orbital count.');
      out.frozen=obj.frozen;
    }
    if(obj.calculation!==undefined){
      const spec=PySCFOptions.calculation(obj.calculation);
      sameSpecies(out.atoms,spec.atoms);
      check(out.task===spec.task&&out.charge===spec.charge&&out.multiplicity===spec.multiplicity&&spec.pyscf.frozen===(out.frozen??0),'Inconsistent calculation record.');
      check((out.ecp||'none')===spec.pyscf.ecp&&!!out.x2c===spec.pyscf.x2c&&!!out.sgx===spec.pyscf.sgx,'Calculation Hamiltonian mismatch.');
      out.calculation=spec;
    }
    for(const k of ['scfEnergy','correlationEnergy','spinSquare']){
      if(obj[k]===undefined)continue;
      check(finite(obj[k]),'Invalid '+k);
      out[k]=obj[k]*(k==='spinSquare'?1:factor);
    }
    if(obj.trajectory!==undefined){
      check(Array.isArray(obj.trajectory)&&obj.trajectory.length<=1000,'Invalid optimization history.');
      out.trajectory=obj.trajectory.map(frame=>{
        check(finite(frame?.energy),'Invalid optimization energy.');
        const {atoms}=geometry({...out,atoms:frame.atoms});
        sameSpecies(atoms,out.atoms);
        return {energy:frame.energy*factor,atoms};
      });
    }
    if(obj.frequencies!==undefined){
      check(Array.isArray(obj.frequencies)&&obj.frequencies.length<=3*out.atoms.length&&obj.frequencies.every(finite),'Invalid frequencies.');
      out.frequencies=[...obj.frequencies];
    }
    if(obj.modes!==undefined){
      check(Array.isArray(obj.modes)&&obj.modes.length===(out.frequencies?.length||0),'Invalid normal mode count.');
      out.modes=obj.modes.map((mode,i)=>{
        const {frequency,displacements:d,reducedMass}=mode||{};
        check(frequency===out.frequencies[i]&&Array.isArray(d)&&d.length===3*out.atoms.length&&d.every(x=>finite(x)&&Math.abs(x)<1e6)&&d.some(x=>Math.abs(x)>1e-12),'Invalid displacement vector.');
        check(reducedMass==null||(finite(reducedMass)&&reducedMass>0),'Invalid reduced mass.');
        return {frequency,displacements:[...d],reducedMass:reducedMass??null};
      });
    }
    if(obj.numericalHessianAudit!==undefined){
      const {stepBohr,gradientEvaluations,symmetrySavings,maxAsymmetryHaBohr2,maxTranslationDefectHaBohr2}=obj.numericalHessianAudit||{};
      check(out.numericalHessian&&['freq','optfreq'].includes(out.task)&&finite(stepBohr)&&stepBohr>0&&
        Number.isInteger(gradientEvaluations)&&gradientEvaluations>0&&Number.isInteger(symmetrySavings)&&symmetrySavings>=0&&
        gradientEvaluations+symmetrySavings===6*out.atoms.length&&
        [maxAsymmetryHaBohr2,maxTranslationDefectHaBohr2].every(x=>finite(x)&&x>=0),'Invalid numerical Hessian audit.');
      out.numericalHessianAudit={stepBohr,gradientEvaluations,symmetrySavings,maxAsymmetryHaBohr2,maxTranslationDefectHaBohr2};
      if(obj.numericalHessianAudit.gradientIntegrals!==undefined){
        const {enabled,centerBytes,reusedElements,patchedBlocks}=obj.numericalHessianAudit.gradientIntegrals||{};
        check(typeof enabled==='boolean'&&[centerBytes,reusedElements,patchedBlocks].every(x=>Number.isSafeInteger(x)&&x>=0),
          'Invalid gradient integral counters.');
        out.numericalHessianAudit.gradientIntegrals={enabled,centerBytes,reusedElements,patchedBlocks};
      }
    }
    if(obj.execution?.hessianSCF!==undefined){
      const {gradientTolerance,energyTolerance,maxOrbitalGradient,maxAbsDeltaHa,verifiedSolves,predicted,resets}=obj.execution.hessianSCF||{};
      const total=out.numericalHessianAudit?.gradientEvaluations;
      check(total&&finite(gradientTolerance)&&gradientTolerance>=1e-10&&gradientTolerance<=1e-6&&
        finite(energyTolerance)&&energyTolerance>=1e-12&&energyTolerance<=1e-4&&
        finite(maxOrbitalGradient)&&maxOrbitalGradient>=0&&maxOrbitalGradient<gradientTolerance&&
        finite(maxAbsDeltaHa)&&maxAbsDeltaHa>=0&&maxAbsDeltaHa<energyTolerance&&
        verifiedSolves===out.execution.scfCalls&&
        (out.task==='freq'?verifiedSolves===total+1:verifiedSolves>=total+(out.trajectory?.length||1))&&
        Number.isInteger(predicted)&&Number.isInteger(resets)&&resets>=0&&resets<=predicted&&2*predicted<=total,
        'Invalid final Hessian SCF checks.');
      out.execution.hessianSCF={gradientTolerance,energyTolerance,maxOrbitalGradient,maxAbsDeltaHa,verifiedSolves,predicted,resets};
      if(obj.execution.hessianSCF.internalUHF!==undefined){
        const {checked,restarts,minCurvature,initialCurvature,energyLoweringHa}=obj.execution.hessianSCF.internalUHF||{};
        check(checked===verifiedSolves&&finite(minCurvature)&&minCurvature>=-1e-5&&
          ((restarts===0&&initialCurvature===undefined&&energyLoweringHa===undefined)||
           (restarts===1&&finite(initialCurvature)&&initialCurvature< -1e-5&&finite(energyLoweringHa)&&energyLoweringHa>0)),
          'Invalid internal UHF Hessian stability checks.');
        out.execution.hessianSCF.internalUHF={checked,restarts,minCurvature,...(restarts?{initialCurvature,energyLoweringHa}:{})};
      }
    }
    if(obj.massSeries!==undefined){
      const series=obj.massSeries,n=out.atoms.length,ref=out.frequencies;
      const masses=a=>Array.isArray(a)&&a.length===n&&a.every(x=>finite(x)&&x>=.5&&x<=350);
      check(['freq','optfreq'].includes(out.task)&&ref?.length>0&&[3*n-6,3*n-5].includes(ref.length)&&
        masses(out.masses)&&masses(series?.naturalMasses)&&Array.isArray(series.variants)&&
        series.variants.length>0&&series.variants.length<=256&&series.variants.length*n<=65536,'Invalid mass series.');
      const cache=new Map([[JSON.stringify(out.masses),ref]]);
      const sum=f=>f.reduce((a,b)=>a+b,0);
      const variants=series.variants.map(row=>{
        const {masses:m,frequencies:f,imaginaryCount,deltaZpeCm}=row||{};
        check(masses(m)&&Array.isArray(f)&&f.length===ref.length&&f.every(finite)&&
          imaginaryCount===f.filter(x=>x<0).length,'Invalid isotope spectrum.');
        const key=JSON.stringify(m),prev=cache.get(key);
        check(!prev||prev.every((x,i)=>x===f[i]),'Duplicate isotope spectra disagree.');
        cache.set(key,f);
        const positive=out.task==='optfreq'&&ref.every(x=>x>0)&&f.every(x=>x>0);
        check(positive?finite(deltaZpeCm)&&Math.abs(deltaZpeCm-.5*(sum(f)-sum(ref)))<=
          1e-9+Number.EPSILON*f.length*(sum(f)+sum(ref)):deltaZpeCm===null,'Invalid harmonic ZPE difference.');
        return {masses:[...m],frequencies:[...f],imaginaryCount,deltaZpeCm};
      });
      check(cache.size===series.uniqueSpectra,'Incorrect number of isotope spectra.');
      out.massSeries={naturalMasses:[...series.naturalMasses],uniqueSpectra:cache.size,variants};
    }
    if(out.calculation)verifySettings(out,out.calculation);
    if(obj.excitations!==undefined){
      check(Array.isArray(obj.excitations)&&obj.excitations.length<=160,'Invalid excited-state count.');
      out.excitations=obj.excitations.map((e,i)=>{
        const {state,energyEV,wavelengthNM,oscillatorStrength}=e||{};
        check(state===i+1&&finite(energyEV)&&energyEV>0&&finite(wavelengthNM)&&wavelengthNM>0&&finite(oscillatorStrength),'Invalid excited state.');
        const v=e.transitionDipoleAU;
        check(v===undefined||Array.isArray(v)&&v.length===3&&v.every(finite),'Invalid transition moment');
        return {state,energyEV,wavelengthNM,oscillatorStrength,...(v?{transitionDipoleAU:[...v]}:{})};
      });
    }
  }
  function verifySettings(out,spec){
    const o=spec.pyscf;
    const strict=out.execution?.hessianSCF;
    if(o.hessianSCFGradTol||strict)check(strict&&strict.gradientTolerance===o.hessianSCFGradTol&&
      strict.energyTolerance===o.convTol&&(o.hessianPredict||!strict.predicted),'Hessian SCF checks do not match the request.');
    if(o.massSets.length||out.massSeries){
      const s=out.massSeries;
      check(s&&s.variants.length===o.massSets.length&&
        out.masses.every((x,i)=>x===(o.masses[i]||s.naturalMasses[i]))&&
        o.massSets.every((v,j)=>v.every((x,i)=>(x||s.naturalMasses[i])===s.variants[j].masses[i])),
        'Isotope mass series differs from request.');
    }
    if(o.optGradientTol<3e-5)check(out.optimizationConverged&&out.maxGradientHaBohr<=o.optGradientTol,
      'Optimization did not reach the requested gradient tolerance.');
    check(!!out.gradientHaBohr===o.analyticGradient,'Analytic gradient does not match job settings.');
    if(spec.method==='eom-ee'&&spec.multiplicity>1)
      check(out.eom?.deltaEV.length===o.roots,'Incomplete open-shell EOM-EE roots.');
    check((out.execution?.aether?.mode??'off')===(o.aetherSCF??'off'),'Aether SCF strategy differs from request.');
    if(out.execution||o.device!=='cpu'||o.adaptiveSCF||o.autoRI){
      const route=out.execution;
      check(route&&route.requested===o.device&&route.autoRI===o.autoRI,'SCF route does not match job settings.');
      const ri=o.autoRI?route.nao>=80||route.packedMB>.4*spec.memoryMB:o.ri;
      check((o.integrals==='fitted'?['fitted','conventional']:[o.sgx?'DF-J/SGX-K':ri?'DF':'conventional']).includes(out.electronicSettings.integrals),'Unexpected integral algorithm.');
      check(!!route.riMP2===(ri&&['mp2','scs-mp2','sos-mp2'].includes(spec.method)),'Unexpected RI-MP2 algorithm.');
    }
    check((out.ecp||'none')===o.ecp&&(out.ecpElectrons||0)===PySCFOptions.atomSettings(spec.atoms,spec.basis,o)&&
      !!out.soc===o.soc&&!!out.x2c===o.x2c&&!!out.sgx===o.sgx,'Effective Hamiltonian differs from request.');
    check((!!out.activeSpace)===PySCFOptions.casscf.includes(spec.method)&&
      (!out.activeSpace||out.activeSpace.electrons===o.activeElectrons&&out.activeSpace.orbitals===o.activeOrbitals&&
        (!o.activeIndices.length||o.activeIndices.every((id,i)=>out.activeSpace.indices[i]===id))&&
        JSON.stringify(out.activeSpace.stateWeights||[])===JSON.stringify(o.stateWeights||[]))&&
      (out.eom?.branch??null)===(PySCFOptions.eom.includes(spec.method)?spec.method:null),'Unexpected correlation result.');
    check(!!out.stability===(o.stability!=='none')&&(!out.stability||(out.stability.external!==null)===(o.stability==='both'))&&
      !!out.numericalHessian===o.numericalHessian&&o.masses.every((x,i)=>!x||x===out.masses?.[i]),'Calculation analysis mismatch.');
  }
  function fromPySCF(input,reply){
    const m=geometry(input);
    check(input.engine==='pyscf'&&reply?.task===input.task&&reply.converged===true&&reply.energyUnit==='Ha','Missing converged PySCF result.');
    const out=readResult({...reply,format:FORMAT,name:m.name,charge:m.charge,multiplicity:m.multiplicity});
    sameSpecies(out.atoms,m.atoms);
    if(input.memoryMB!==undefined&&input.cores!==undefined){
      const opts=input.recovered?{...input.pyscf,newton:true,adaptiveSCF:false,maxCycle:Math.max(200,input.pyscf?.maxCycle||100)}:input.pyscf;
      out.calculation=PySCFOptions.calculation({...input,format:'aether.pyscf.v1',pyscf:opts});
      verifySettings(out,out.calculation);
    }
    check((out.frozen??0)===(input.pyscf?.frozen??0),'Frozen orbital count differs from the submitted job.');
    if(!['opt','optfreq'].includes(out.task))
      check(out.atoms.every((a,i)=>['x','y','z'].every(k=>Math.abs(a[k]-m.atoms[i][k])<1e-6)),'Unexpected geometry change.');
    return out;
  }
  function fromSolver(input,reply) {
    // The trusted invocation supplies the geometry. Refuse attempts to replace
    // it or to return executable metadata, paths or unrelated data.
    const allowed=['method','energyUnit','energy','energies','converged','charges','orbitals','dipole','dipoleUnit','dipoleDebye'];
    check(reply && typeof reply==='object' && !Array.isArray(reply) &&
      Object.keys(reply).every(k=>allowed.includes(k)),'計算プログラムの出力に未対応の項目があります。');
    return readResult({...reply,...geometry(input),format:FORMAT});
  }
  globalThis.External=Object.freeze({request,readResult,fromSolver,fromPySCF});
})();
