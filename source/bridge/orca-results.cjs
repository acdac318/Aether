'use strict';
// Parse evidence, including incomplete optimizations. No path or command handling.
const {createHash} = require('node:crypto');
const {verifyBasis} = require('./orca-basis.cjs');
const hash = data => createHash('sha256').update(data).digest('hex');
const BOHR = 0.529177210903;
const elements = ('_ H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split(' ');
function number(x) {
  if (!/^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[DEde][+-]?\d+)?$/.test(x)) throw Error('Expected an ORCA number');
  const v = Number(x.replace(/[dD]/,'e'));
  if (!Number.isFinite(v)) throw Error('Non-finite ORCA number');
  return v;
}
function maxDelta(a,b) {
  if (!a || !b || a.length!==b.length || !a.length) return null;
  let v=0;
  for (let i=0;i<a.length;i++) {
    if (!Number.isFinite(a[i]) || !Number.isFinite(b[i])) return null;
    v=Math.max(v,Math.abs(a[i]-b[i]));
  }
  return v;
}
const coords = atoms => atoms.flatMap(a=>[a.x,a.y,a.z]);
function parseEngrad(text) {
  const rows=text.split(/\r?\n/).map(v=>v.trim()).filter(s=>s && !s.startsWith('#'));
  const n=number(rows[0]),energy=number(rows[1]);
  if (!Number.isInteger(n)||n<1||rows.length!==2+4*n) throw Error('Incomplete .engrad');
  const gradient=rows.slice(2,2+3*n).map(number);
  const atoms=rows.slice(2+3*n).map(s=>{
    const parts=s.split(/\s+/).map(number);
    if (parts.length!==4 || !Number.isInteger(parts[0]) || !elements[parts[0]] || parts[0]===0)
      throw Error('Invalid atom in .engrad');
    const [z,x,y,w]=parts;
    return {el:elements[z],x:x*BOHR,y:y*BOHR,z:w*BOHR};
  });
  return {atoms,energy,gradient};
}
function parseXYZ(text) {
  const rows=text.trim().split(/\r?\n/);
  if (Number(rows[0])!==rows.length-2) throw Error('Expected one complete XYZ frame');
  return rows.slice(2).map(row=>{
    const fields=row.trim().split(/\s+/);
    if(fields.length!==4)throw Error('Invalid XYZ row');
    const [x,y,z]=fields.slice(1).map(number);
    return {el:fields[0],x,y,z};
  });
}
function printedBasis(log) {
  const basis={};
  for (const match of log.matchAll(/^[ \t]*NewGTO[ \t]+([A-Za-z]+)[ \t]*\r?\n([\s\S]*?)^[ \t]*end[ \t]*;?[ \t]*\r?$/gim)) {
    const lines=match[2].trim().split(/\r?\n/), shells=[];
    for(let i=0;i<lines.length;){
      const s=lines[i++].trim().match(/^([SPDFGHI])\s+(\d+)$/i);
      if(!s||+s[2]<1||+s[2]>lines.length-i) break;
      const primitives=lines.slice(i,i+Number(s[2])).map(line=>line.trim().split(/\s+/).map(number));
      i+=Number(s[2]);
      shells.push({type:s[1].toUpperCase(),primitives});
    }
    basis[match[1]]=shells;
  }
  return basis;
}
function review(deck,log,files={}) {
  if(!deck.safe) throw Error('A validated native input is required');
  // A Windows ORCA build echoes a CRLF deck through a text output stream,
  // producing CR-CR-LF. Normalize the transcript only. The input hash and
  // all on-disk artifacts remain byte-sensitive.
  log=log.replace(/\r+\n/g,'\n');
  const rows=log.split('\n');
  const all=re=>Array.from(log.matchAll(re),m=>m[1]);
  const last=re=>all(re).at(-1)??null;
  const numeric=re=>{const v=last(re);return v===null?null:number(v)};
  const energyHistory=all(/^\s*FINAL SINGLE POINT ENERGY[ \t]+(\S+)/gim).map(number);
  const energy=energyHistory.at(-1)??null;
  const terminated=/^[ \t*]*ORCA TERMINATED NORMALLY[ \t*]*(?:\r?\n[ \t]*TOTAL RUN TIME[^\n]*)?\s*$/i.test(log.slice(log.lastIndexOf('\n',log.lastIndexOf('ORCA TERMINATED NORMALLY'))+1))
    && !/ORCA finished by error termination|aborting the run|ORCA TERMINATED ABNORMALLY/i.test(log);
  const cycles=all(/^[ \t*]*SCF CONVERGED AFTER\s+(\d+)\s+CYCLES?/gim).map(Number);
  const scf=cycles.length>0 && !/^[ \t*]*(?:SCF (?:NOT|HAS NOT|DID NOT) CONVERGE|SCF FAILED|No convergence in SCF|SCF CONVERGENCE (?:NOT ACHIEVED|FAILURE))/im.test(log)
    && !/FINAL SINGLE POINT ENERGY[^\n]*(?:not converged|unconverged)/i.test(log);
  const optimization=/^opt/.test(deck.task);
  const optLimit=/optimization did not converge|optimization (?:has )?reached the maximum|maximum number of optimization (?:steps|cycles) (?:has been )?reached/i.test(log);
  const optimized=optimization?!optLimit && /THE OPTIMIZATION HAS CONVERGED|OPTIMIZATION CONVERGED/i.test(log):null;
  const stabilization=all(/^(?:[ \t*]*)(?:the stability analysis shows|the lowest eigenvalue of the stability matrix of[ \t]+\S+[ \t]+indicates) that the wavefunction is (stable|unstable)/gim).map(v=>v.toLowerCase());
  const lowestStabilityRoot=numeric(/^[ \t]*The lowest eigenvalue of the stability matrix of[ \t]+(\S+)[ \t]+indicates/gim);
  const stabilityBlock=log.split(/^[ \t]*WAVEFUNCTION STABILITY ANALYSIS[^\n]*\n/im);
  const davidson=stabilityBlock.length>1 ? stabilityBlock.at(-1).split(/The lowest eigenvalue/i)[0] : '';
  const solvedRoots=/CONVERGENCE OF RESIDUAL NORM REACHED[\s\S]*DAVIDSON DONE/i.test(davidson)?
    Number(davidson.match(/Number of roots to be determined\s+\.+\s+(\d+)/i)?.[1])||null:null;
  const roots=[];
  const convergence=[], occupations=[], frequencies=[], guesses=[], residuals=[];
  let orb=null, gradient=null, lastFrequencyHeader=-1,convergedAt=-1,frequencyStart=0;
  const guessFile=last(/^[ \t]*Guess MOs are being read from file:[ \t]*(.+?)\s*$/gim);
  const xyz=files.xyz ? parseXYZ(files.xyz) : null;
  for(let i=0;i<rows.length;i++){
    const row=rows[i].trim();
    if (/THE OPTIMIZATION HAS CONVERGED|OPTIMIZATION CONVERGED/i.test(row))convergedAt=i;
    if (/^VIBRATIONAL FREQUENCIES$/i.test(row)) {
      lastFrequencyHeader=i;
      frequencyStart=frequencies.length;
    }
    if (/^The eigenvalues of the stability matrix/i.test(row)) {
      const set=[];
      for(let j=i+1;j<rows.length;j++){
        const m=rows[j].match(/^\s*E\(\s*(\d+)\s*\)\s*=\s*(\S+)\s+Eh/i);
        if(m)set.push(number(m[2]));
        else if(rows[j].trim()) break;
      }
      roots.push(set);
    }
    if (/^CARTESIAN GRADIENT$/i.test(row)) {
      const values=[];
      let first;
      for(let j=i+1;j<rows.length;j++){
        if(/^[\s-]*$/.test(rows[j])&&!values.length)continue;
        const m=rows[j].match(/^\s*(\d+)\s+([A-Za-z]+)\s*:\s*(\S+)\s+(\S+)\s+(\S+)\s*$/);
        if(m && !values.length)first=Number(m[1]);
        if(!m || (first!==0&&first!==1) || Number(m[1])!==first+values.length/3 ||
          m[2].toUpperCase()!==deck.atoms[values.length/3]?.el.toUpperCase())break;
        values.push(...m.slice(3).map(number));
      }
      gradient=values.length===3*deck.atoms.length?values:null;
    }
    if (/^NO\s+OCC\s+E\(Eh\)/i.test(row)) {
      orb=[];occupations.push(orb);continue;
    }
    if (orb) {
      const m=row.match(/^\d+\s+(\S+)\s+(\S+)\s+\S+$/);
      if(m)orb.push([number(m[1]),number(m[2])]);
      else orb=null;
    }
    let m=row.match(/^INITIAL GUESS:\s*(.+)/i);
    if(m)guesses.push(m[1]);
    m=row.match(/^Last (Energy change|Orbital Gradient|RMS-Density change|MAX-Density change)\s+\.+\s+(\S+)\s+Tolerance\s*:\s*(\S+)/i);
    if(m)residuals.push({name:m[1],value:number(m[2]),tolerance:number(m[3])});
    m=row.match(/^(\d+)\s+(.+?)\s+\((TRAH|NR)\s+macro\)/i);
    if(m)convergence.push({cycle:Number(m[1]),algorithm:m[3],values:m[2].trim().split(/\s+/).filter(v=>/^[\d.Ee+-]+$/.test(v)).map(number)});
    m=row.match(/^(\d+):\s+([+\-0-9.eE]+)\s+cm\*\*-1/i);
    if(m)frequencies.push({mode:+m[1],cm:number(m[2]),imaginary:number(m[2])<0 || /imaginary/i.test(row)});
  }
  const basisCount=numeric(/^\s*Number of basis functions\s+\.+\s+(\d+)/gim);
  const electrons=numeric(/^\s*Number of Electrons\s+(?:NEL\s+)?\.+\s+(\d+)/gim);
  const charge=numeric(/^\s*Total Charge\s+(?:Charge\s+)?\.+\s+(-?\d+)/gim);
  const multiplicity=numeric(/^\s*Multiplicity\s+(?:Mult\s+)?\.+\s+(\d+)/gim);
  const s2=numeric(/^\s*Expectation value of <S\*\*2>\s*:\s*(\S+)/gim);
  const geometricCycles=all(/^[ \t*]*GEOMETRY OPTIMIZATION CYCLE\s+(\d+)/gim).map(Number);
  const stabilityRequested=!!deck.blocks.scf?.stabperform;
  const seed=deck.files.find(f=>f.kind==='gbw');
  const seedSHA256=seed && /^[0-9a-f]{64}$/.test(files.verified?.[seed.name]) ? files.verified[seed.name] : null;
  const readSeed=seed ? !!guessFile && guessFile.replace(/["']/g,'').trim()===seed.name
    && guesses.some(v=>/MOREAD/i.test(v)) && /INITIAL GUESS DONE/i.test(log)
    && !!seedSHA256 : null;
  const engrad=files.engrad ? parseEngrad(files.engrad) : null;
  const sameElements=!!engrad&&engrad.atoms.length===deck.atoms.length &&
    deck.atoms.every((a,i)=>a.el.toUpperCase()===engrad.atoms[i].el.toUpperCase());
  const coordinateDeltaA=sameElements?maxDelta(coords(engrad.atoms),coords(deck.atoms)):null;
  const nextDeltaA=sameElements && xyz && xyz.length===deck.atoms.length &&
    xyz.every((a,i)=>a.el.toUpperCase()===deck.atoms[i].el.toUpperCase()) ?
    maxDelta(coords(engrad.atoms),coords(xyz)):null;
  const gradientDelta=maxDelta(gradient,engrad?.gradient);
  const energyDelta=engrad && energy!==null ? Math.abs(engrad.energy-energy):null;
  const filter=lines=>lines.map(x=>x.split('#')[0].trim().replace(/\s+/g,' ')).filter(Boolean);
  const echoed=rows.map(r=>r.match(/^\s*\|\s*\d+>\s?(.*)$/)?.[1]).filter(r=>r!==undefined && !r.includes('****END OF INPUT****'));
  const inputMatched=JSON.stringify(filter(echoed))===JSON.stringify(filter(deck.source.split(/\r?\n/)));
  const rejected=[];
  const need=(ok,reason)=>{if(!ok) rejected.push(reason)};
  need(inputMatched,'input-echo');
  need(terminated,'termination');need(scf,'scf');need(energy!==null,'energy');
  need(charge===deck.charge && multiplicity===deck.multiplicity && electrons===deck.electrons,'electronic-identity');
  need(basisCount>0,'basis-count');
  if(stabilityRequested) {
    need(stabilization.at(-1)==='stable','stability');
    if(deck.blocks.scf.stabnroots)need((roots.at(-1)?.length??solvedRoots)>=deck.blocks.scf.stabnroots,'stability-scope');
  }
  if(seed)need(readSeed,'seed-read');
  if(/^pmodel$/i.test(deck.guess))need(guesses.some(v=>/MODEL POTENTIAL/i.test(v)),'pmodel');
  for(const f of deck.files.filter(f=>f.kind==='hess')){
    need(/^[0-9a-f]{64}$/.test(files.verified?.[f.name]) && rows.some(line=>!line.includes('|') &&
      /\bread(?:ing)?\b/i.test(line) && /hess/i.test(line) && line.includes(f.name)),'hessian-read');
  }
  if(optimization)need(optimized,'optimization');
  const finalModes=frequencies.slice(frequencyStart);
  const finalFrequenciesVerified=terminated && scf && (!optimization || optimized) &&
    lastFrequencyHeader>convergedAt && finalModes.length===3*deck.atoms.length &&
    finalModes.every((mode,i)=>mode.mode===i);
  if(/freq/.test(deck.task))need(finalFrequenciesVerified,'final-frequencies');
  if(/irc/.test(deck.task))need(false,'irc-endpoints-unverified');
  if(deck.task.startsWith('optts'))need(false,'transition-vector-unverified');
  if(/grad/.test(deck.task)){
    need(sameElements && coordinateDeltaA!==null && coordinateDeltaA<=1e-7,'fixed-geometry');
    need(energyDelta!==null&&energyDelta<=1e-6,'engrad-energy');
    need(gradientDelta!==null&&gradientDelta<=1e-5,'engrad-gradient');
  }
  const spin=(deck.multiplicity-1)/2;
  const dropped=numeric(/^\s*Number of eigenvalues below threshold\s+\.+\s+(\d+)/gim);
  const printed=printedBasis(log),basisCheck=verifyBasis(deck,printed,{basisCount,dropped});
  if(basisCheck.verified===false || (basisCheck.explicitAssignments>0 && basisCheck.verified!==true))
    need(false,'basis-table');
  if(dropped>0)need(false,'linear-dependence');
  const elapsed=log.match(/TOTAL RUN TIME:\s*(\d+) days\s*(\d+) hours\s*(\d+) minutes\s*(\d+) seconds\s*(\d+) msec/i);
  return {verified:!rejected.length,rejected,inputMatched,terminated,scf,cycles,convergence,residuals,
    inputSHA256:hash(deck.source),basisCheck,
    version:last(/^\s*Program Version\s+([\d.]+)/gim),energy,energyHistory,charge,electrons,multiplicity,
    basisCount,printedBasis:printed,dropped,stabilityRequested,stability:stabilization.at(-1)??null,
    stabilization,roots,lowestStabilityRoot,solvedRoots,requestedRoots:deck.blocks.scf?.stabnroots??null,
    stabilityScope:roots.length?'printed roots only':'only the lowest eigenvalue when available',
    guesses,readSeed,seedSHA256,s2,spinExcess:s2===null?null:s2-spin*(spin+1),occupations,
    targetStateVerified:null,optimized,optLimit,geometricCycles,
    frequencies,finalFrequenciesVerified,finalModes:finalFrequenciesVerified?finalModes:[],
    evaluated:engrad,proposedXYZ:xyz,coordinateDeltaA,nextDeltaA,gradientDelta,energyDelta,
    units:{energy:'Eh',gradient:'Eh/bohr',geometry:'angstrom'},
    seconds:{elapsed:elapsed?+elapsed[1]*86400+ +elapsed[2]*3600+ +elapsed[3]*60+ +elapsed[4]+ +elapsed[5]*.001:null,
      scf:numeric(/^[ \t]*SCF iterations\s+\.+\s+([\d.]+)\s+sec/gim),
      stability:numeric(/^[ \t]*SCF Stability Analysis\s+\.+\s+([\d.]+)\s+sec/gim),
      gradient:numeric(/^[ \t]*SCF Gradient evaluation\s+\.+\s+([\d.]+)\s+sec/gim)}};
}
function compare(a,b) {
  const diff=(x,y)=>Number.isFinite(x)&&Number.isFinite(y)?Math.abs(x-y):null;
  const delta={energy:diff(a.energy,b.energy),gradient:maxDelta(a.evaluated?.gradient,b.evaluated?.gradient),
    geometry:a.evaluated&&b.evaluated?maxDelta(coords(a.evaluated.atoms),coords(b.evaluated.atoms)):null};
  const checks={energy:delta.energy!==null&&delta.energy<=1e-6,gradient:delta.gradient!==null&&delta.gradient<=1e-5,
    geometry:delta.geometry!==null&&delta.geometry<=1e-7,electrons:a.electrons!=null&&a.electrons===b.electrons,
    basisCount:a.basisCount>0&&a.basisCount===b.basisCount,version:!!a.version&&a.version===b.version,
    stability:a.stability===b.stability&&a.stabilityRequested===b.stabilityRequested,
    seed:!a.seedSHA256&&!b.seedSHA256 ? a.readSeed===null&&b.readSeed===null :
      a.readSeed===true && b.readSeed===true && a.seedSHA256===b.seedSHA256,
    identicalInput:!!a.inputSHA256 && a.inputSHA256===b.inputSHA256,program:a.verified&&b.verified};
  return {delta,checks,numericalAgreement:Object.values(checks).every(Boolean),targetStateVerified:null};
}
module.exports={hash,parseEngrad,parseXYZ,review,compare,maxDelta};
