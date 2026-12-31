'use strict';
const path=require('node:path');
const {once}=require('node:events');
const observationEngines=new Set(['wave','open','pes','instrument','qft','local-quantum','reduced','count-products','ensemble']);
// Node converts delays larger than a signed 32-bit millisecond interval to 1 ms.
function deadline(expire,ms){
  if(!Number.isSafeInteger(ms)||ms<1)throw Error('Invalid local worker deadline');
  const end=performance.now()+ms,chunk=0x7fffffff;
  let timer;
  function arm(left){
    timer=left<=chunk?setTimeout(expire,left):setTimeout(()=>{
      const remaining=Math.ceil(end-performance.now());
      if(remaining>0)arm(remaining);else expire();
    },chunk);
  }
  arm(ms);
  return ()=>clearTimeout(timer);
}
function checkScan(s,r){
  const {fixed,moving,start,stop,points}=s.distance;
  const valid=condition=>{if(!condition)throw Error('Invalid or incomplete NEO-HF scan result')};
  valid(r?.kind==='NEO-SCAN'&&r.format==='aether.neo-scan.v1'&&r.converged===true&&
    Array.isArray(r.points)&&r.points.length===points&&r.physicalConvergence==='unresolved'&&
    r.requestedWorkers===s.workers&&Number.isInteger(r.workers)&&r.workers>0&&r.workers<=s.workers&&
    (r.workers===1?r.startMethod==='serial':['spawn','fork'].includes(r.startMethod))&&
    r.settings?.basis===s.basis&&r.settings.charge===(s.charge??0)&&r.settings.energy_only===true&&
    r.settings.energy_options?.accept===(s.acceptance??'state')&&
    r.execution?.acceptance===(s.acceptance??'state')&&typeof r.sharedFixed==='boolean'&&
    Number.isFinite(r.elapsedSeconds)&&r.elapsedSeconds>=0);
  for(const [i,p] of r.points.entries()){
    const d=start+(stop-start)*i/(points-1);
    valid(p?.index===i&&Number.isFinite(p.distanceAngstrom)&&Math.abs(p.distanceAngstrom-d)<1e-9&&
      p.atoms?.length===s.atoms.length&&p.basis===s.basis&&p.charge===(s.charge??0)&&
      Array.isArray(p.sites)&&p.sites.length===s.sites.length&&p.sites.every((site,j)=>site===s.sites[j])&&
      p.atoms.every((a,j)=>a.el===s.atoms[j].el&&['x','y','z'].every(k=>Number.isFinite(a[k])&&
        (j===moving-1||a[k]===s.atoms[j][k])))&&
      (p.solver==='joint-verified'||p.solver==='full-restart'));
    const a=p.atoms[fixed-1],b=p.atoms[moving-1];
    valid(Math.abs(Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z)-d)<1e-9);
    for(const iso of ['H','D']){
      const e=p.neo?.[iso];
      valid(e?.converged===true&&Number.isFinite(e.energyHa));
      if(p.solver==='joint-verified'){
        const below=(value,limit)=>Number.isFinite(value)&&value>=0&&value<limit;
        valid(e.acceptance===r.execution.acceptance&&below(e.verificationDeltaHa,1e-11)&&
          Number.isFinite(e.occupiedOverlap)&&e.occupiedOverlap>=.98&&
          (e.acceptance==='state'?below(e.jointResidual,1e-8)&&below(e.nuclearResidual,1e-8)&&
            below(e.deltaDensity,1e-8):below(e.jointResidual,1e-5)));
      }
    }
    valid(Number.isFinite(p.neo.deltaEnergyHa)&&Math.abs(p.neo.D.energyHa-p.neo.H.energyHa-p.neo.deltaEnergyHa)<1e-12);
  }
  return r;
}
async function run({s,python,root,localLaunch,controller,spectrum=false,quantum=false}){
  const job={spec:s};
  const aer=quantum&&s.kind==='n2Aer';
  const bands=quantum&&s.kind==='bands';
  const crystal=quantum&&s.kind==='crystalStudy';
  const isotope=quantum&&s.kind==='ISOTOPE';
  const scan=quantum&&s.kind==='NEO-SCAN';
  if(scan){
    // The project budget applies to the entire pool. A worker inherits only its own share.
    if(!Number.isSafeInteger(s.workers)||s.workers<1||s.workers>s.cores||s.workers>s.memoryMB/256||
       !Number.isSafeInteger(s.distance?.points)||s.distance.points<Math.max(2,s.workers))
      throw Error('Each scan worker needs one point, one CPU core and 256 MiB or more');
    if(s.scanId!==undefined&&(typeof s.scanId!=='string'||!/^[-\w]{8,80}$/.test(s.scanId)))
      throw Error('Check the scan ID');
    job.spec={...s,cores:Math.floor(s.cores/s.workers)};
  }
  const comparisons={methodComparison:'aether.method-comparison.v1',comparisonBenchmark:'aether.comparison-benchmark.v1'};
  const comparison=crystal&&Object.hasOwn(comparisons,s.request?.kind);
  if(comparison&&(s.runSalmon!==undefined||s.request.backend||s.request.token||s.request.hardwareSubmission))
    throw Error('Only local comparisons are supported');
  const observation=crystal&&s.request?.kind==='quantumObservation';
  const engine=observation?(s.request.engine===undefined?'reduced':s.request.engine):null;
  if(observation){
    if(!observationEngines.has(engine)||s.runSalmon!==undefined)throw Error('Choose a local Quantum Observation engine');
    const request=s.request.request;
    if(engine==='local-quantum'&&(!request||request.mode!==undefined&&request.mode!=='local'||request.backend!==undefined))
      throw Error('Research sessions allow only local Aer simulations');
  }
  const worker=scan?'neo_scan_job.py':aer?'nitrogen_aer.py':crystal?'materials_study.py':bands?'bands.py':isotope?'isotope_pcet.py':(spectrum||quantum)?'theory.py':'accuracy.py';
  const proc=localLaunch(job,python,['-I','-B','-X','utf8',path.join(__dirname,worker),...(quantum&&worker==='theory.py'?['--quantum']:[])],{cwd:root,stdio:['pipe','pipe','pipe']});
  const chunks=[],errors=[];
  const maxBytes=crystal||bands||scan?Math.min(64*1024**2,s.memoryMB*1024**2/16):2*1024**2;
  let bytes=0;
  const capture=dest=>x=>{if((bytes+=x.length)>maxBytes)job.terminate();else dest.push(x)};
  proc.stdout.on('data',capture(chunks));
  proc.stderr.on('data',capture(errors));
  proc.stdin.on('error',()=>{});
  controller.signal.addEventListener('abort',job.terminate,{once:true});
  let timedOut=false;
  const cancelDeadline=deadline(()=>{timedOut=true;job.terminate()},(s.maxSeconds+(scan?0:6))*1000);
  try{
    proc.stdin.end(JSON.stringify(s));
    const [code]=await once(proc,'close');
    if(scan){
      if(controller.signal.aborted)throw Error('NEO-HF scan cancelled');
      if(timedOut)throw Error('NEO-HF scan exceeded the overall time limit');
      if(bytes>maxBytes)throw Error('Scan report exceeds the local response buffer. Split the distance range.');
      if(code!==0&&!errors.length)throw Error('NEO-HF worker exited with status '+(code??proc.signalCode));
    }
    if(controller.signal.aborted||bytes>maxBytes||code!==0)throw Error((quantum?'Quantum':spectrum?'Spectra':'Accuracy')+' worker failed · '+Buffer.concat(errors).toString().trim().split('\n').at(-1).slice(0,180));
    const r=JSON.parse(Buffer.concat(chunks));
    if(scan)return checkScan(s,r);
    if(aer){
      if(r.format!=='aether.nitrogen-aer.v1'||r.backend!=='Qiskit Aer'||r.seed!==s.seed||r.shots!==s.shots||
         r.qubits!==6||r.measurements?.length!==20||!r.measurements.every(x=>typeof x==='string'&&x.length===s.shots&&/^[A-Za-z0-3]+$/.test(x)))
        throw Error('Invalid Aer measurement set');
      return r;
    }
    if(comparison){
      if(r?.kind!==s.request.kind||r.format!==comparisons[r.kind]||!Array.isArray(r.rows)||!r.rows.length||r.hardwareSubmission)
        throw Error('Invalid comparison study result');
      return r;
    }
    if(observation){
      if(r?.kind!==s.request.kind||r.format!=='aether.observation.v1'||r.observationEngine!==engine||
         r.hardwareSubmission||(['local-quantum','count-products'].includes(engine)&&r.mode!=='local')||
         r.claim!=='experiment-replacement-not-approved'||r.warnings!==undefined&&!Array.isArray(r.warnings))
        throw Error('Invalid Quantum Observation study result');
      return r;
    }
    if(crystal){
      if(r.kind!==s.request.kind||!['aether.overlap-ci.v1','aether.quantum-conformers.v1','aether.instanton-sampling.v1','aether.instanton.v1','aether.transfer-routes.v1','aether.isotope-sweep.v1','aether.gfn2-xtb.v1','aether.mp2-derivatives.v1','aether-tunnel-dynamics-v1','aether.crystal-symmetry.v1','aether.material-response.v1','aether.phase-diagram.v1','aether.hubbard-ring.v1','aether.symmetric-scan.v1','aether.porous.v1','aether.ice-rules.v1','aether.gap-response.v1','aether.salmon.v1','aether.local-neo.v1','aether.periodic-neo.v1','aether.abinitio-soc.v1','aether.lattice-response.v1','aether.atom-pimd.v1','aether.dmrg.v1','aether.target-grid.v1','aether.nuclear-path.v1','aether.wannier-eph.v1','aether.mlp-search.v1','aether.observable-study.v1','aether.vibronic.v1','aether.solid-properties.v1','aether.optical-bulk.v1'].includes(r.format)||!Array.isArray(r.warnings))
        throw Error('Invalid solid-state study result');
      return r;
    }
    if(bands){
      if(r.kind!=='bands'||!r.converged||![r.energyHa,r.gapEV,r.directGapEV].every(Number.isFinite)||!Array.isArray(r.points))throw Error('Invalid periodic result');
      return r;
    }
    if(isotope){
      if(r.format!=='aether.isotope-pcet.v1'||r.kind!==s.kind||!Number.isFinite(r.harmonic?.deltaZpeHa)||r.atoms?.length!==s.atoms.length||s.neo&&!Number.isFinite(r.neo?.deltaEnergyHa))throw Error('Invalid H/D results');
      return r;
    }
    if(quantum){
      if(r.format!=='aether.quantum-study.v1'||r.kind!==s.kind||!Number.isFinite(r.energyHa)||r.atoms?.length!==s.atoms.length)throw Error('Invalid quantum study');
      if(s.neoDftSolver==='semi'||r.neoDftSolver!=null){
        const verified=s.epc==='none'?'joint-verified':'semi-verified';
        if(!r.converged||!['standard-fallback',verified].includes(r.neoDftSolver)||
           (r.neoDftSolver===verified&&(s.neoDftSolver==='standard'||r.trace?.at(-1)?.stage!=='full-verification')))
          throw Error('Missing ground-state verification for NEO-DFT');
      }
      return r;
    }
    if(spectrum){
      if(r.format!=='aether.spectra.v1'||r.kind!==s.kind||!Number.isFinite(r.energyHa)||!Array.isArray(r.modes)||!Array.isArray(r.shieldings)||r.atoms?.length!==s.atoms.length)throw Error('Invalid theoretical spectrum');
      return r;
    }
    if(r.format!=='aether.accuracy-result.v1'||!Array.isArray(r.measurements)||r.converged&&!Number.isFinite(r.energyHa))throw Error('Invalid accuracy report');
    return r;
  }finally{cancelDeadline();controller.signal.removeEventListener('abort',job.terminate)}
}
module.exports={run,deadline};
