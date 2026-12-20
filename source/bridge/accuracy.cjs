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
async function run({s,python,root,localLaunch,controller,spectrum=false,quantum=false}){
  const job={spec:s};
  const aer=quantum&&s.kind==='n2Aer';
  const bands=quantum&&s.kind==='bands';
  const crystal=quantum&&s.kind==='crystalStudy';
  const isotope=quantum&&s.kind==='ISOTOPE';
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
  const proc=localLaunch(job,python,['-I','-B','-X','utf8',path.join(__dirname,aer?'nitrogen_aer.py':crystal?'materials_study.py':bands?'bands.py':isotope?'isotope_pcet.py':(spectrum||quantum)?'theory.py':'accuracy.py'),...(quantum&&!aer&&!crystal&&!isotope&&!bands?['--quantum']:[])],{cwd:root,stdio:['pipe','pipe','pipe']});
  const chunks=[],errors=[];
  const maxBytes=crystal||bands?Math.min(64*1024**2,s.memoryMB*1024**2/16):2*1024**2;
  let bytes=0;
  const capture=dest=>x=>{if((bytes+=x.length)>maxBytes)job.terminate();else dest.push(x)};
  proc.stdout.on('data',capture(chunks));
  proc.stderr.on('data',capture(errors));
  proc.stdin.on('error',()=>{});
  controller.signal.addEventListener('abort',job.terminate,{once:true});
  const cancelDeadline=deadline(job.terminate,(s.maxSeconds+6)*1000);
  try{
    proc.stdin.end(JSON.stringify(s));
    const [code]=await once(proc,'close');
    if(controller.signal.aborted||bytes>maxBytes||code!==0)throw Error((quantum?'Quantum':spectrum?'Spectra':'Accuracy')+' worker failed · '+Buffer.concat(errors).toString().trim().split('\n').at(-1).slice(0,180));
    const r=JSON.parse(Buffer.concat(chunks));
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
      if(s.neoDftSolver==='semi'&&(!r.converged||!['semi-verified','standard-fallback'].includes(r.neoDftSolver)||
         r.neoDftSolver==='semi-verified'&&r.trace?.at(-1)?.stage!=='full-verification'))
        throw Error('Missing ground-state verification for NEO-DFT');
      return r;
    }
    if(spectrum){
      if(r.format!=='aether.spectra.v1'||r.kind!==s.kind||!Number.isFinite(r.energyHa)||!Array.isArray(r.modes)||!Array.isArray(r.shieldings)||r.atoms?.length!==s.atoms.length)throw Error('Invalid theoretical spectrum');
      return r;
    }
    if(r.format!=='aether.accuracy-result.v1'||!Array.isArray(r.measurements)||r.converged&&!Number.isFinite(r.energyHa))throw Error('Invalid accuracy report');
    return r;
  }finally{cancelDeadline()}
}
module.exports={run,deadline};
