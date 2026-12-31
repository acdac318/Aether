// Shared by the browser form, the local job bridge and the ORCA migration assistant.
;(() => {
  'use strict';
  const methods={'custom-xc':'Custom XC',rhf:'RHF',uhf:'UHF',pbe:'PBE',pbe0:'PBE0',b3lyp:'B3LYP',wb97x:'ωB97X','cam-b3lyp':'CAM-B3LYP',mp2:'MP2',ccsd:'CCSD','ccsd(t)':'CCSD(T)'};
  Object.assign(methods,{rohf:'ROHF',ghf:'GHF · spinors',m06:'M06',m06l:'M06-L','m06-2x':'M06-2X',m06hf:'M06-HF',mn15:'MN15',mn15l:'MN15-L',
    tpss:'TPSS',tpssh:'TPSSh',revtpss:'revTPSS',scan:'SCAN',r2scan:'r²SCAN',blyp:'BLYP',bp86:'BP86',b97:'B97',pbesol:'PBEsol',
    b2plyp:'B2PLYP',casci:'CASCI','scs-mp2':'SCS-MP2','sos-mp2':'SOS-MP2',casscf:'CASSCF',nevpt2:'SC-NEVPT2',rpa:'dRPA @ RHF','eom-ee':'EOM-EE-CCSD · R/U','eom-ip':'EOM-IP-CCSD','eom-ea':'EOM-EA-CCSD'});
  const casscf=['casci','casscf','nevpt2'],eom=['eom-ee','eom-ip','eom-ea'];
  const freezable=['scs-mp2','sos-mp2','mp2','ccsd','ccsd(t)','b2plyp',...eom],correlated=[...freezable,...casscf,'rpa'];
  const bases={'sto-3g':'STO-3G','6-31g':'6-31G','cc-pvdz':'cc-pVDZ','cc-pvtz':'cc-pVTZ','def2-svp':'def2-SVP','def2-tzvp':'def2-TZVP','def2-tzvpp':'def2-TZVPP','def2-qzvp':'def2-QZVP'};
  Object.assign(bases,{'3-21g':'3-21G','aug-cc-pvqz':'aug-cc-pVQZ','def2-qzvpp':'def2-QZVPP','6-31g*':'6-31G*','6-31g**':'6-31G**','6-31+g*':'6-31+G*','6-31++g**':'6-31++G**',
    '6-311g**':'6-311G**','6-311++g**':'6-311++G**','aug-cc-pvdz':'aug-cc-pVDZ','aug-cc-pvtz':'aug-cc-pVTZ',
    'cc-pvqz':'cc-pVQZ','def2-svpd':'def2-SVPD','def2-tzvpd':'def2-TZVPD','def2-tzvppd':'def2-TZVPPD',
    'ano-rcc':'ANO-RCC',crenbl:'CRENBL'});
  const tasks=['sp','opt','freq','optfreq','tda','tddft'];
  const elements=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn'.split(' ');
  elements.push(...'Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split(' '));
  function profile(atoms=[]){
    const zs=atoms.map(a=>elements.indexOf(a.el));
    const core=zs.reduce((n,z)=>n+(z<37?0:z<=54?28:z<=57?46:z>=72&&z<=86?60:0),0);
    return {heavy:zs.some(z=>z>18),unavailable:zs.some(z=>z<1||z>57&&z<72||z>86),core,ecp:core?'def2':'none',total:zs.reduce((a,b)=>a+b,0)};
  }
  const defaults={functional:'',ecp:'none',x2c:false,sgx:false,frozen:0,ri:false,grid:3,roots:5,maxCycle:100,convTol:1e-9,levelShift:0,damping:0,newton:false,solvent:'none',epsilon:78.3553,optSteps:60};
  const limits={frozen:[0,256,true],grid:[0,9,true],roots:[1,160,true],maxCycle:[5,10000,true],convTol:[1e-12,1e-4],levelShift:[0,5],damping:[0,.95],epsilon:[1,200],optSteps:[1,900,true]};
  Object.assign(defaults,{device:'cpu',integrals:'conventional',aetherSCF:'off',adaptiveSCF:false,autoRI:false,analyticGradient:false,
    customBases:{},basisMap:{},ecpMap:{},masses:[],massSets:[],optGradientTol:3e-5,numericalHessian:false,hessianSCFGradTol:0,hessianPredict:false,activeElectrons:2,activeOrbitals:2,activeIndices:[],stateWeights:[],
    stability:'none',guess:'minao',autoNewton:false,diisSpace:8,spinSeed:[],swapAlpha:[],swapBeta:[],soc:false,sameSpin:1/3,oppositeSpin:1.2});
  Object.assign(limits,{sameSpin:[0,3],oppositeSpin:[0,3],activeElectrons:[1,Number.MAX_SAFE_INTEGER,true],activeOrbitals:[1,Number.MAX_SAFE_INTEGER,true],diisSpace:[2,32,true]});
  function atomSettings(atoms,basis,o){
    const library=o.customBases||{};
    if(!library||typeof library!=='object'||Array.isArray(library)||Object.keys(library).length>64||JSON.stringify(library).length>1048576)throw Error('Invalid numeric basis library');
    for(const [name,table] of Object.entries(library)){
      if(!/^custom-[a-z0-9][a-z0-9-]{0,39}$/.test(name)||Array.isArray(table))throw Error('Invalid basis name');
      if(!globalThis.BasisData&&typeof require==='function')require('./basis-data.js');
      BasisData.validate(table);
    }
    const keys=new Set(atoms.flatMap((a,i)=>[a.el,String(i+1)]));
    for(const map of [o.basisMap,o.ecpMap]){
      if(!map||typeof map!=='object'||Array.isArray(map)||![null,Object.prototype].includes(Object.getPrototypeOf(map))||
          Object.keys(map).some(k=>!keys.has(k)))throw Error('Use element symbols or atom numbers starting at 1.');
    }
    if(Object.values(o.basisMap).some(b=>typeof b!=='string'||!Object.hasOwn(bases,b)&&!Object.hasOwn(library,b)))throw Error('Unknown mixed basis.');
    for(const e of Object.values(o.ecpMap)){
      if(!Array.isArray(e)||e.length!==2||!Number.isInteger(e[0])||e[0]%2||e[0]<2||e[0]>102||
        !Array.isArray(e[1])||!e[1].length||e[1].length>7||e[1].some((c,i)=>!Array.isArray(c)||c.length!==2||c[0]!==i-1||
        !Array.isArray(c[1])||c[1].length!==7||!c[1].some(rows=>rows?.length)||
        c[1].some(rows=>!Array.isArray(rows)||rows.length>50||rows.some(p=>!Array.isArray(p)||p.length!==2||
          !p.every(Number.isFinite)||p[0]<1e-9||p[0]>1e10||Math.abs(p[1])>1e10))))throw Error('Invalid numeric ECP. Check channels and radial primitives.');
    }
    let core=0,kind='none';
    for(const [i,a] of atoms.entries()){
      const z=elements.indexOf(a.el),b=o.basisMap[i+1]??o.basisMap[a.el]??basis,custom=o.ecpMap[i+1]??o.ecpMap[a.el];
      if(z<1)throw Error('Unsupported element.');
      if(Object.hasOwn(library,b)&&(!Object.hasOwn(library[b],a.el)||!custom&&z>36))throw Error('Check shells for '+a.el+' and explicit ECP for elements beyond Kr.');
      if(custom){
        if(custom[0]>=z)throw Error('An ECP must leave valence electrons.');
        core+=custom[0];
      }else if(Object.hasOwn(library,b)){continue}
      else if(b==='crenbl'){
        if(z===2)throw Error('No CRENBL He basis. Select a He override.');
        if(z>1)kind='crenbl';
        core+=[[1,0],[12,2],[30,10],[36,18],[48,28],[54,36],[57,46],[71,54],[80,60],[86,68],[103,78]].find(r=>z<=r[0])[1];
      }else if(b.startsWith('def2-')){
        const p=profile([a]);
        if(p.unavailable)throw Error('Select CRENBL or an available ANO-RCC basis for '+a.el+'.');
        if(p.core&&kind==='none')kind='def2';
        core+=p.core;
      }else if(z>18&&b!=='ano-rcc')throw Error('Heavy atoms require def2, CRENBL or ANO-RCC.');
    }
    if(Object.keys(o.ecpMap).length)kind='custom';
    if(kind!==o.ecp)throw Error('Set ECP to '+kind+'.');
    return core;
  }
  function casResources(orbitals,electrons,spin=0,memoryMB=16777216,roots=1,method='casci',nao=orbitals){
    if(![orbitals,electrons,spin,roots,nao].every(Number.isSafeInteger)||orbitals<1||electrons<1||roots<1||
      spin<0||spin>electrons||(electrons-spin)%2||spin+electrons>2*orbitals||!Number.isFinite(memoryMB)||memoryMB<=0||memoryMB>16777216)
      throw Error('Check CAS spin, active electrons, orbitals, roots and memory.');
    if(8*orbitals**4>memoryMB*1e6)throw Error('The active-space integral tensor alone exceeds requested memory.');
    const choose=(n,k)=>{
      if(k<0||k>n)return 0n;
      let v=1n;
      for(let i=1;i<=Math.min(k,n-k);i++)v=v*BigInt(n-i+1)/BigInt(i);
      return v;
    };
    const up=(electrons+spin)/2,down=(electrons-spin)/2,na=choose(orbitals,up),nb=choose(orbitals,down);
    const det=na*nb,states=det-choose(orbitals,up+1)*choose(orbitals,down-1);
    if(BigInt(roots)>states)throw Error('Only '+states+' spin-compatible roots in this CAS.');
    const a=BigInt(orbitals),m=BigInt(nao),r=BigInt(roots);
    const links=16n*(na*BigInt(up*(orbitals-up+1))+nb*BigInt(down*(orbitals-down+1)));
    const words=(36n+10n*r)*det+32n*m*m+4n*m*m*a*a+8n*a**4n+8n*r*r+(method==='nevpt2'?10n*a**6n:0n);
    const mb=((words*8n+links)*5n+3999999n)/4000000n;
    if(mb>BigInt(Math.floor(memoryMB)))throw Error(det+' determinants · estimated '+mb+' MB. Increase memory or reduce the active space.');
    if(na>=2147483648n||nb>=2147483648n)throw Error('PySCF string addresses exceed 32 bits.');
    return {determinants:Number(det),spinStates:Number(states),ciVectorBytes:Number(det)*8,estimatedMB:Number(mb),roots};
  }
  function validate(spec){
    const {method,basis,task,multiplicity=1,pyscf={}}=spec;
    const ja=globalThis.interfaceLanguage==='ja';
    if(typeof method!=='string'||!Object.hasOwn(methods,method)||typeof basis!=='string'||!Object.hasOwn(bases,basis)&&!Object.hasOwn(pyscf?.customBases||{},basis)||!tasks.includes(task))
      throw Error(ja?'手法・基底関数・計算の種類を確認してください。':'Unsupported PySCF method, basis or task.');
    if(!pyscf||typeof pyscf!=='object'||Array.isArray(pyscf)||Object.keys(pyscf).some(k=>!Object.hasOwn(defaults,k)))
      throw Error('Unsupported PySCF setting.');
    const o={...defaults,...pyscf};
    if(method==='custom-xc'){
      if(typeof o.functional!=='string')throw Error('Expected XC formula');
      o.functional=o.functional.trim().toUpperCase();
      if(o.functional.length>92||o.functional.split(',').length>2||o.functional.split(/[+,]/).some(part=>!/^(?:(?:[0-9](?:\.[0-9]{1,10})?|0?\.[0-9]{1,10})\*)?[A-Z][A-Z0-9_]*$/.test(part)))
        throw Error('XC · use LibXC names and coefficients, e.g. 0.25*HF+0.75*GGA_X_PBE,GGA_C_PBE');
    }else if(o.functional!=='')throw Error('Select CUSTOM-XC to apply the XC formula.');
    for(const [k,[min,max,integer]] of Object.entries(limits)){
      if(!(integer?Number.isInteger(o[k]):Number.isFinite(o[k]))||o[k]<min||o[k]>max)
        throw Error(k+' · '+min+'–'+max+(integer?' (integer)':''));
    }
    if(typeof o.ri!=='boolean'||typeof o.newton!=='boolean'||!['none','ddcosmo'].includes(o.solvent))
      throw Error('Invalid density fitting, solvent or Newton option.');
    const corr=correlated.includes(method),cas=casscf.includes(method),excited=['tda','tddft'].includes(task),freq=['freq','optfreq'].includes(task);
    const atoms=spec.atoms||[],p=profile(atoms);
    p.core=atomSettings(atoms,basis,o);
    const openPost=['mp2','scs-mp2','sos-mp2','ccsd','ccsd(t)','eom-ee'].includes(method);
    if(p.core&&(corr&&!openPost||eom.includes(method)||!['sp','opt'].includes(task)))throw Error('Unsupported ECP task or correlation model.');
    if(typeof o.x2c!=='boolean'||typeof o.sgx!=='boolean')throw Error('Invalid SGX or X2C setting.');
    if(o.x2c&&(p.core||corr||task!=='sp'||o.solvent!=='none'))throw Error('SFX2C-1e requires an all-electron HF or DFT vacuum single point.');
    if(o.sgx&&(!['rhf','uhf','pbe0','b3lyp'].includes(method)||task!=='sp'||o.newton||o.ri||o.autoNewton||spec.autoRetry||spec.recovered))
      throw Error('SGX requires RHF, UHF, PBE0 or B3LYP. Disable RI, Newton and retry.');
    if(p.core&&p.total-(spec.charge||0)-p.core<multiplicity-1)throw Error('Insufficient active electrons for this multiplicity.');
    if(spec.atoms?.length===1&&['opt','freq','optfreq'].includes(task))
      throw Error(ja?'この計算には原子が2個以上必要です。':'Optimization and vibrations require at least two atoms.');
    if(!Number.isInteger(multiplicity)||multiplicity<1)throw Error('Invalid spin multiplicity.');
    if(multiplicity!==1&&(corr&&!cas&&!openPost||method==='rhf'))
      throw Error(ja?'この手法には一重項が必要です。':'This PySCF workflow requires a singlet.');
    const electrons=p.total-(spec.charge||0)-p.core,spin=multiplicity-1;
    if(o.frozen&&(!freezable.includes(method)||o.frozen*2>=electrons))throw Error('Leave at least one active electron pair in MP2, CC or B2PLYP.');
    if(openPost&&(electrons-spin)/2<=o.frozen)throw Error('Provide active electrons of both spins.');
    if(corr&&task!=='sp'&&!(task==='opt'&&['mp2','ccsd','casscf'].includes(method)&&!o.ri))throw Error('Correlated optimization requires conventional MP2, CCSD or CASSCF.');
    if(multiplicity>1&&openPost&&o.ri&&method!=='mp2')throw Error('Select conventional integrals for this open-shell method.');
    if(method==='rohf'&&!['sp','opt'].includes(task))throw Error('ROHF supports single points and optimization.');
    if(typeof o.soc!=='boolean'||o.soc&&(method!=='ghf'||o.ecp!=='crenbl'))throw Error('SOC requires GHF and a CRENBL ECP with spin-orbit terms.');
    if(method==='ghf'&&(task!=='sp'||o.solvent!=='none'||o.guess!=='minao'||o.x2c||o.ri||o.autoNewton||o.newton||spec.recovered||
        spec.autoRetry||o.stability!=='none'||o.spinSeed?.length||o.swapAlpha?.length||o.swapBeta?.length))
      throw Error('GHF requires a conventional vacuum single point with MINAO and no Newton.');
    if(excited&&method==='uhf'&&multiplicity===1)throw Error('Use RHF for closed-shell response.');
    if(typeof o.autoNewton!=='boolean'||typeof o.numericalHessian!=='boolean'||o.numericalHessian&&!freq)
      throw Error('Check adaptive SCF and numerical Hessian settings.');
    const strict=o.hessianSCFGradTol;
    if(typeof o.hessianPredict!=='boolean'||!Number.isFinite(strict)||o.hessianPredict&&!strict||
       strict&&(strict<1e-10||strict>1e-6||!o.numericalHessian||!['rhf','uhf'].includes(method)||
         o.solvent!=='none'||o.device!=='cpu'||o.aetherSCF!=='off'||o.newton||o.autoNewton||
         o.adaptiveSCF||o.levelShift||o.damping||o.x2c||o.ri||o.autoRI||o.sgx||spec.autoRetry||spec.recovered))
      throw Error('Use hessianSCFGradTol 1e-10 to 1e-6 with numerical vacuum CPU RHF/UHF and plain CDIIS.');
    if(o.solvent!=='none'&&(corr||excited&&(multiplicity!==1||o.ri)||!excited&&!['sp','opt'].includes(task)&&!(freq&&o.numericalHessian)))
      throw Error('For ddCOSMO use HF/DFT. Frequencies require the numerical Hessian.');
    for(const k of ['spinSeed','masses','activeIndices','stateWeights','swapAlpha','swapBeta'])if(!Array.isArray(o[k]))throw Error('Expected array for '+k);
    if(o.masses.length&&(!freq||o.masses.length!==atoms.length||o.masses.some(x=>!Number.isFinite(x)||x!==0&&(x<.5||x>350))))throw Error('Invalid isotope masses.');
    if(!Array.isArray(o.massSets)||o.massSets.length&&(!freq||atoms.length<2||o.massSets.length>256||
        o.massSets.length*atoms.length>65536||o.massSets.some(row=>!Array.isArray(row)||row.length!==atoms.length||
        row.some(x=>!Number.isFinite(x)||x!==0&&(x<.5||x>350)))))throw Error('Invalid isotope mass series.');
    if(!Number.isFinite(o.optGradientTol)||o.optGradientTol<1e-7||o.optGradientTol>3e-5||
        o.optGradientTol!==3e-5&&!['opt','optfreq'].includes(task))throw Error('Invalid optimization gradient tolerance.');
    if(!['minao','hcore','atom','huckel','sap'].includes(o.guess))throw Error('Unsupported initial guess.');
    if(!['none','internal','both'].includes(o.stability)||o.stability!=='none'&&(!['sp','opt','optfreq'].includes(task)||corr||o.sgx||
        o.solvent!=='none'||o.stability==='both'&&!['rhf','uhf'].includes(method)))throw Error('Stability requires vacuum HF/DFT. External tests require RHF/UHF.');
    const swap=o.swapAlpha.length||o.swapBeta.length;
    if(o.spinSeed.length||swap){
      if(task!=='sp'||corr||['rhf','rohf'].includes(method))throw Error('Use UHF or DFT single point for spin seeds and orbital swaps.');
      if(swap&&(o.newton||o.autoNewton||o.sgx||spec.recovered||spec.autoRetry))throw Error('Disable Newton, SGX and retry for MOM.');
      if(o.spinSeed.length&&(swap||o.spinSeed.length!==atoms.length||o.spinSeed.some(x=>!Number.isFinite(x)||Math.abs(x)>1)))throw Error('One spin bias per atom, from −1 to 1. Disable swaps.');
      for(const [s,n] of [[o.swapAlpha,(electrons+spin)/2],[o.swapBeta,(electrons-spin)/2]]){
        if(s.length&&(s.length!==2||!s.every(Number.isInteger)||s[0]<1||s[0]>n||s[1]<=n||s[1]>16384))throw Error('MO swap requires [occupied,virtual] starting at 1.');
      }
    }
    const {activeElectrons:n,activeOrbitals:a,activeIndices:idx,stateWeights:w}=o;
    if(cas&&(spin>n||n>electrons||(n-spin)%2||n+spin>2*a)||idx.length&&(!cas||idx.length!==a||new Set(idx).size!==a||
      idx.some(x=>!Number.isSafeInteger(x)||x<1)))throw Error('Check active electrons, orbitals, spin and 1-based MO indices.');
    if(w.length&&(method!=='casscf'||spin||w.length<2||!w.every(x=>Number.isFinite(x)&&x>0&&x<=1)||
      Math.abs(w.reduce((s,x)=>s+x,0)-1)>1.e-10))throw Error(ja?'一重項 CASSCF で、合計1になる正の重みを2個以上入力してください。':'Singlet SA-CASSCF requires two or more positive weights summing to one.');
    if(cas)casResources(a,n,spin,spec.memoryMB,w.length||1,method);
    if(o.ri&&(cas||eom.includes(method)||['rpa','b2plyp'].includes(method)))throw Error('Disable RI for this method.');
    const standard=!corr&&!['rohf','ghf'].includes(method);
    if(!['cpu','auto','gpu'].includes(o.device)||[o.autoRI,o.adaptiveSCF,o.analyticGradient].some(v=>typeof v!=='boolean'))
      throw Error('Invalid SCF routing options.');
    if(o.autoRI&&(!(standard||method==='mp2'&&task==='sp')||o.ri||o.sgx||o.x2c||o.solvent!=='none'))
      throw Error('Auto RI requires vacuum HF/DFT or MP2 single point without explicit integral settings.');
    if(!['conventional','fitted'].includes(o.integrals)||o.integrals==='fitted'&&(o.ri||o.sgx||o.autoRI))throw Error('Choose conventional or fitted integrals, without RI or SGX.');
    if(!['off','auto','verify','search','koopman'].includes(o.aetherSCF))throw Error('Unknown Aether SCF mode.');
    if(o.aetherSCF!=='off'){
      if(!(standard||['mp2','scs-mp2','sos-mp2','ccsd','ccsd(t)','eom-ee'].includes(method))||
         !['sp','opt','freq','optfreq','tda','tddft'].includes(task)||o.device!=='cpu'||o.solvent!=='none'||o.levelShift||
         o.damping||o.newton||o.autoNewton||o.adaptiveSCF||o.sgx||o.x2c||swap||spec.recovered||spec.autoRetry)
        throw Error('Aether SCF requires vacuum CPU HF/DFT/MP2/CCSD without manual SCF controls or automatic retry.');
      if(o.aetherSCF==='search'&&(task!=='sp'||o.spinSeed.length||spec.memoryMB<512))throw Error('Aether search requires a single point, 512 MiB and no prescribed spin seed.');
    }
    if(o.adaptiveSCF&&(o.newton||o.autoNewton||o.sgx||swap||method==='ghf'||o.solvent!=='none'))
      throw Error('Adaptive SCF requires vacuum, no MOM, SGX, GHF or other Newton switch.');
    if(o.analyticGradient&&(task!=='sp'||o.x2c||o.sgx||!(standard||method==='rohf'||['mp2','ccsd','casscf'].includes(method)&&!o.ri&&!o.autoRI)))
      throw Error('Analytic gradient requires HF/DFT or conventional MP2/CCSD/CASSCF single point.');
    if(o.device!=='cpu'&&(task!=='sp'||!standard&&method!=='mp2'||o.solvent!=='none'||o.newton||o.autoNewton||
      o.adaptiveSCF||o.sgx||o.x2c||o.spinSeed.length||swap||spec.recovered||spec.autoRetry))
      throw Error('GPU SCF requires vacuum RHF/UHF, DFT or MP2 single point without custom SCF strategies or retry.');
    // Keep an automatic start distinct from an explicit MINAO request.
    // The solver and reuse key both consume this object after validation.
    if(!Object.hasOwn(pyscf,'guess'))delete o.guess;
    return o;
  }
  function calculation(input){
    if(input?.format!=='aether.pyscf.v1')throw Error('Unknown PySCF setup format.');
    const {method,basis,task,cores,memoryMB}=input;
    const {atoms,name,charge,multiplicity}=External.request({...input,format:'aether.project.v1'});
    if(!Number.isInteger(cores)||cores<1||cores>1024||!Number.isInteger(memoryMB)||memoryMB<cores*256||memoryMB>16777216)
      throw Error('Invalid memory or core count.');
    const pyscf=validate({...input,multiplicity,atoms});
    return {format:'aether.pyscf.v1',engine:'pyscf',name,method,basis,task,charge,multiplicity,cores,memoryMB,pyscf,atoms};
  }
  globalThis.PySCFOptions=Object.freeze({methods,bases,tasks,defaults,limits,profile,validate,casResources,calculation,casscf,eom,correlated,freezable,atomSettings,elements});
})();
