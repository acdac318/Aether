// Build-time discovery only. No local study, credentials or installed adapters are enumerated.
import {readFileSync,readdirSync,existsSync} from 'node:fs';
import {homedir} from 'node:os';
import {join} from 'node:path';
import {fileURLToPath} from 'node:url';
import {execFileSync} from 'node:child_process';
import {createHash} from 'node:crypto';
import {interfaces} from './ai-reference.mjs';
import {citation,instruction} from './citations.mjs';
import {decision,neoGuide} from './neo-guide.mjs';
import {installGuide} from './ai-install.mjs';
import {isDeepStrictEqual} from 'node:util';

const cwd=fileURLToPath(new URL('..',import.meta.url));
const raw=file=>readFileSync(join(cwd,file));
const read=file=>raw(file).toString('utf8').replace(/^\uFEFF/,'').replace(/\r\n?/g,'\n').trim();
const hash=file=>createHash('sha256').update(raw(file)).digest('hex');
const parse=file=>JSON.parse(read(file));
const json=o=>JSON.stringify(o,null,2);
const files=dir=>readdirSync(join(cwd,dir)).sort();
const version=citation.version;

function introspect(){
  const win=join(homedir(),'AppData','Local','Python','bin','python.exe');
  const runtime=process.env.AETHER_DOCS_PYTHON||
      (process.platform!=='win32'?'python3':existsSync(win)?win:'python');
  return JSON.parse(execFileSync(runtime,['-I','-B','-X','utf8','tools/ai-introspection.py'],
    {cwd,windowsHide:true,maxBuffer:4*1024*1024,encoding:'utf8'}));
}

// These annotations express scientific judgment. The dispatchers, method
// keys, signature lists, parameter sets and example bodies are read at build time.
const routes={
  crystalSymmetry:'Classify a cell and reduce sampling. Check the symmetry tolerance and site labels.',
  materialResponse:'Infer response from supplied samples. Verify task, strain convention and units.',
  phaseDiagram:'Compare phases and voltages. Use a common energy reference and complete competing phases.',
  hubbardRing:'Solve a half-filled model ring. Check finite size and the reference sector.',
  symmetricScan:'Scan an inversion-symmetric H₂ model. Check state and symmetry before reuse.',
  iceRules:'Generate ice structures. Validate hydrogen bonds and ordering before computing energies.',
  porous:'Estimate pore and adsorption observables. Check probe radii, force field and external input status.',
  gapResponse:'Track the gap along displacements. Check band identity, step size and fitting range.',
  atomPimd:'Sample a ring polymer. Converge bead count, time step, equilibration and the force model.',
  dmrg:'Resolve a finite active-space or lattice model. Vary bond dimension and inspect discarded weight.',
  targetGrid:'Select costly points for a minimum or gap. Hold out independent points and check missed extrema.',
  nuclearPath:'Quantize nuclear motion on a path. Test mass metric, domain and grid sensitivity.',
  wannierEph:'Evaluate displacement response in a Wannier representation. Verify basis alignment.',
  mlpSearch:'Search candidate structures with a potential. Recheck low-energy structures independently.',
  observableStudy:'Allocate calculations against an observable tolerance. Validate held-out errors and state labels.',
  abinitioSOC:'Evaluate spin-orbit effects. Check the Hamiltonian, spin state and basis.',
  latticeResponse:'Study phonons or scattering. Verify sampling, acoustic modes and model assumptions.',
  salmon:'Prepare SALMON input or parse supplied output. This Study route does not launch a SALMON job.',
  localNEO:'Select a local quantum region or calculate an embedded cluster. Test boundary and radius effects.',
  periodicNEO:'Solve periodic electron and quantum-nucleus densities together. Compare clamped, H and D results and vary basis, cell and mesh.',
  vibronic:'Estimate gap changes from vibrations. Check forces, frequencies and displacement sizes.',
  opticalBulk:'Evaluate optical spectra. Converge k points, states and broadening.',
  solidProperties:'Analyze solid-state data. Check task-specific approximations and input provenance.',
  instantonSampling:'Prioritize new energy samples. Verify the surrogate and the action on held-out points.',
  instanton:'Minimize imaginary-time action. Check path, discretization and prefactor assumptions before interpreting a splitting.',
  isotopeSweep:'Enumerate substitutions. Preserve atom mapping and test equivalence claims.',
  transferRoutes:'Compare candidate transfer paths. Search multiple starts before assigning a mechanism.',
  methodComparison:'Run RHF, MP2 and CCSD, then compare singlet CASCI, VQE and SQD on identical active integrals. Check reference scope, convergence, active-space changes and shared preparation time. No device submission. See examples/method-comparison.json.',
  comparisonBenchmark:'Join classical or quantum results to unit- and condition-matched observations. Check coverage, exclusions, uncertainty, time and costs before interpreting any advantage. Example with three diatomics in examples/comparison-benchmark.json.',
  quantumObservation:'Run competing photoreaction channels or explicit coupled wavepackets. Validate model provenance, integration error, detector response and true holdout conditions separately. Use the local simulator for counting. No remote submission through the Study API.',
  mp2Derivatives:'Differentiate relaxed RHF-MP2 gradients. Inspect step sensitivity, asymmetry and the energy check.',
  orca:'Operator-installed ORCA with an explicit local binary. Single points or RHF harmonic frequencies.',
  psi4:'Operator-configured Psi4 interpreter. Single points or RHF frequencies from differences of gradients.',
  isolatedSkill:'Reviewed script in Linux namespaces. Supply a pinned archive and typed voltage inputs or completed ORCA output.',
  gfn2Xtb:'Native libxtb GFN2-xTB molecular energy and analytic gradient. Set task=batch or hessian for paired displacements. Use verify=all to check all restarts. See docs/gfn2-xtb.md.',
  overlapCI:'Estimate pair increments from overlapping atom blocks. Use an explicit partition, check full FCI on small molecules or neutral Gamma cells and vary the graph.',
  quantumConformers:'Generate and deduplicate conformers, refine with DFT and re-rank with paired H/D NEO-HF. Test sensitivity to the proposal pool, sites and basis. Trial WKB rates require an attempt frequency.',
  tunnelDynamics:'Compare environmental rate models. Separate the splitting in Hz from transition rates per second.',
  PCET:'Estimate rates and isotope effects. Document coupling, reorganization energy, driving force and level convergence.',
  ISOTOPE:'Compare harmonic isotope shifts. Verify mode assignments and geometry.',
  bands:'Calculate a sampled band gap. Check k mesh, band edges and gap definition.',
  sqd:'Estimate a selected-space energy by local sampling. Check sector, seed and retained weight.',
  vqe:'Simulate a variational energy. Separate ideal values from finite-shot samples.',
  activeSpace:'Screen active spaces and verify orbital continuity.',
  selectedCI:'Perform selected CI. Tighten thresholds and check stochastic errors.',
  predictiveSCF:'Predict starting densities between structures. Recheck the final state and residual independently.',
  TDA:'Evaluate vertical excitations. Track roots across geometries.',
  DeltaSCF:'Follow a target electronic configuration. Check occupancies and root stability.',
  IR:'Predict harmonic vibrations. Check the stationary point and imaginary frequencies.',
  NMR:'Calculate shielding tensors. Use a consistent chemical shift reference.',
  pyscf:'Run a molecular electronic-structure job. Check method/task compatibility and convergence.'
};
const failures=[
  ['tool not found','Check the server name and tools/list. Start Study for aether_crystal. Enable --project only for paired operations.'],
  ['unknown kind','Match case exactly in METHODS.json. Use spec.kind in aether_run and request.kind inside a paired crystalStudy job.'],
  ['SCF unconverged or state mismatch','Preserve the failed record. Compare charge, multiplicity, occupation, residual, spin and density. Retry as a new job with one declared change.'],
  ['unresolved','Inspect physicalConvergence, accepted records, controlled scan axes and tolerances. Add an independent point. Never turn an unresolved claim into a positive result.'],
  ['resource limit','Read aether_capabilities and aether_estimate. Reserve OS headroom, reduce concurrency first, and do not silently reduce the basis or grid.'],
  ['unknown timing','An estimate may be null. Measure one permitted pilot locally before scaling up.'],
  ['interrupted','Read aether_monitor and confirm the study root, version, ownership and budget. Resume selected ids. Retain the original input and failed attempts.'],
  ['package unavailable','Check packageMethods and packageLimits on the paired server. Verify the exact version and digest. A missing wheel or local approval needs operator review.'],
  ['changed evidence','Use aether_audit and aether_record. Regenerate figures and export a fresh revision after resolving every mismatch.']
].map(([symptom,action])=>({symptom,action}));

function evidence(){
  const ice=parse('docs/periodic-speed-83.json'), r=ice.runs.final;
  const ref=parse('docs/reference-check.json'), src=parse('docs/reference-db.json');
  const iso=read('docs/isotope-benchmark.md');
  const lines=iso.split('\n').filter(s=>/^\| [HD]₂ \|/.test(s));
  if(ref.fileSHA256!==hash('docs/reference-db.json')||ref.success+ref.failed!==src.rows.length||
     lines.length!==2||!r.matchedAllStateFields||!r.stateMatrices.projectors.bitwiseIdentical)
    throw Error('Check benchmark evidence and source labels before publishing the guide.');
  const experiment=lines.map(s=>{
    const [isotope,measured,dz,dzError,tz,tzError]=s.split('|').slice(1,-1).map(x=>x.trim());
    const f=x=>Number(x.replace('−','-'));
    if(![dz,dzError,tz,tzError].every(x=>Number.isFinite(f(x)))||
       Math.abs(f(tz)-parseFloat(measured)-f(tzError))>2e-5)throw Error('Incorrect isotope error '+isotope);
    return {isotope,measured,ccPVDZ:f(dz),ccPVDZError:f(dzError),ccPVTZ:f(tz),ccPVTZError:f(tzError)};
  });
  const documents=files('docs').filter(f=>/^(periodic-speed-\d+|.*(?:benchmark|validation|crosschecks)|reference-check|periodic-lih-study)\.json$/.test(f));
  const derivative=parse('docs/periodic-speed-86.json');
  const mp2=derivative.accepted;
  const rotation=parse('docs/rotation-validation.json');
  const radial=parse('docs/periodic-speed-87.json').radial;
  for(const [path,digest] of Object.entries(rotation.provenance.files)){
    if(/^(examples|tools|bridge)\//.test(path)&&hash(path)!==digest)
      throw Error('Re-run the rotational study and review archived validation for '+path);
  }
  if(hash('bridge/radial_levels.py')!==radial.solverSHA256||
     hash('tools/rotation_bench.py')!==radial.benchmarkSHA256||
     hash('examples/rotation-curve.csv')!==radial.curveSHA256)
    throw Error('Review the nuclear-level benchmark before release.');
  return {format:'aether.ai.evidence.v1',version,
    evidenceRoot:'https://github.com/acdac318/Aether/blob/main/',
    evidenceLayout:'Paths beginning with docs/ are relative to the repository root. Resolve paths beginning with bridge/, examples/ or tools/ under source/. Archived studies may use an earlier software version. Check each file digest.',
    reproduction:'https://github.com/acdac318/Aether/tree/main/source/paper',
    scope:'Archived local runs. Timings vary by machine. An inventory entry alone establishes no accuracy or convergence.',
    rotationStudy:rotation,
    molecularNEO:parse('docs/neo-guide-validation.json'),
    radialSolver:{source:'docs/periodic-speed-87.json',scope:radial.method,threads:radial.threads,
      matrixShape:radial.shape,medianSeconds:radial.medianSeconds.wall,speedup:radial.ratios.wall,
      maxLevelDifferenceHa:radial.maxLevelDifferenceHa,maxIntervalDifferenceCm1:radial.maxIntervalDifferenceCm1},
    iceIc:{source:'docs/periodic-speed-83.json',protocol:'docs/periodic-speed-83.md',date:ice.dateJST,
      structure:'Ideal Ice Ic, 2×2×2',atoms:192,quantumNuclei:128,valenceElectrons:512,grid:[247,247,247],aos:384,
      basis:'GTH-SZV',model:ice.settings,epc:false,kmesh:[1,1,1],toleranceHa:ice.toleranceHa,
      execution:ice.description,solverSeconds:r.seconds.solver,includingImportsSeconds:r.seconds.withImports,
      speedupOverFirst4:ice.speedupOverFirst4,physicalConvergence:r.physicalConvergence,states:r.states,
      deltaGapMeV:r.deltaGapMeV,projectors:r.stateMatrices.projectors,inputSHA256:r.inputSHA256,resultSHA256:r.resultSHA256},
    mp2Derivatives:{source:'docs/periodic-speed-86.json',model:derivative.model,scope:derivative.scope,
      beforeSeconds:mp2.before.wallSeconds,afterSeconds:mp2.after.wallSeconds,speedup:mp2.wallRatio,
      differences:mp2.differences,physicalConvergence:mp2.after.physicalConvergence},
    independentImplementation:{source:'docs/reference-check.json',database:'docs/reference-db.json',
      databaseSHA256:ref.fileSHA256,driver:src.driver,geometry:src.geometry,comparator:ref.engine,
      completed:ref.success,failed:ref.failed,maxAbsoluteHa:ref.maxAbsoluteHa,meanAbsoluteHa:ref.meanAbsoluteHa},
    isotopeFundamentals:{source:'docs/isotope-benchmark.md',sha256:hash('docs/isotope-benchmark.md'),
      reference:iso.match(/https:\/\/doi\.org\/([^\s)]+)/)[1],model:'Born–Oppenheimer, J=0, v=0 to 1',unit:'cm^-1',
      physicalConvergence:'unresolved',results:experiment},
    records:documents.map(name=>({file:'docs/'+name,sha256:hash('docs/'+name),
      url:'https://github.com/acdac318/Aether/blob/main/docs/'+encodeURIComponent(name)}))};
}

function methodCatalog(study){
  const examples=new Map();
  // Only include completed result files explicitly distributed as examples in the Kit.
  const kit=read('package.ps1');
  for(const name of files('examples').filter(f=>f.endsWith('.json'))){
    const path='examples/'+name, body=parse(path), job=body?.request?.kind?body.request:body;
    if(!job?.kind||job.format==='aether.spectra.v1')continue;
    if(body.request&&Object.hasOwn(body,'result')&&!kit.includes("'"+path+"'"))continue;
    const entries=examples.get(job.kind)??[];
    entries.push({path,job});
    examples.set(job.kind,entries);
  }
  // Derive small molecular inputs from the same geometry used in the action
  // reference. A saved spectrum is an output and cannot be passed to theory.py.
  const {kind:baseKind,roots,nuclei,...h2}=interfaces.actions.quantumStudy[2].job;
  if(baseKind!=='NEO-FCI'||!nuclei||h2.atoms.length!==2)throw Error('Review molecular study templates');
  const water={atoms:[{el:'O',x:0,y:0,z:0},{el:'H',x:0,y:.757,z:.586},{el:'H',x:0,y:-.757,z:.586}],
    basis:'sto-3g',method:'rhf',memoryMB:1024,cores:1};
  function builtIn(kind){
    const inputs={orca:{...water,charge:0,multiplicity:1},psi4:{...water,charge:0,multiplicity:1},pyscf:water,IR:{...water,optimize:true},NMR:water,ISOTOPE:{...water,optimize:true,sites:[2]},
      DeltaSCF:{...water,occupied:0,virtual:0,roots:1},TDA:{...water,root:1,roots:2,steps:15,track:true},
      vqe:{distance:.74},sqd:{sample:'Water',occupied:2,virtual:2,shots:256,seed:1}};
    if(kind.startsWith('NEO-'))inputs[kind]={...h2,nuclei,
      // Leave virtual orbitals outside CAS(2,2) so the CASSCF example can relax.
      ...(['NEO-FCI','NEO-CASCI','NEO-CASSCF'].includes(kind)?{basis:'3-21g'}:{}),
      ...(['NEO-CASCI','NEO-CASSCF'].includes(kind)?{activeElectrons:2,activeOrbitals:2}:{}),
      ...(['NEO-DFT','NEO-TDDFT'].includes(kind)?{method:'pbe0',epc:'epc17-2'}:{}),
      ...(['NEO-FCI','NEO-CASCI','NEO-TDDFT'].includes(kind)?{roots}:{})};
    return Object.hasOwn(inputs,kind)?[{path:'tools/ai-catalog.mjs',job:{kind,...inputs[kind]}}]:[];
  }
  const measured=parse('docs/neo-guide-validation.json');
  const matching=Object.entries(measured.sources).every(([path,sha])=>hash(path)===sha);
  const jobs=Object.entries(study.kinds).flatMap(([family,kinds])=>kinds.map(kind=>{
    const items=examples.get(kind)??builtIn(kind);
    const canonical=kind.replace(/[A-Z]/g,m=>'-'+m.toLowerCase()).replace(/^-/, '').replace('n-e-o','neo');
    const preferred=items.find(t=>t.path==='examples/'+canonical+'.json')??items.reduce((a,b)=>
      (!a||JSON.stringify(a.job).length>JSON.stringify(b.job).length)?b:a,null);
    const fields={};
    for(const {job} of items)for(const [key,value] of Object.entries(job)){
      const type=Array.isArray(value)?'array':value===null?'null':typeof value;
      if(!(key in fields))fields[key]=[];
      if(!fields[key].includes(type))fields[key].push(type);
    }
    const pilot=matching&&measured.cases.find(c=>c.kind===kind&&c.converged&&isDeepStrictEqual(c.template,preferred?.job));
    const choice=kind.startsWith('NEO-')?decision(kind,preferred?.job,study.implementations[kind].limits,pilot):null;
    const description=choice?.chooseWhen??routes[kind]??'Newly registered method. Check the implementation and validate independently.';
    return {kind,family,description,...(choice?{decision:choice}:{}),execution:kind==='salmon'?'prepare-or-read':'local',
      supportsCpuBudget:study.cpuScheduleKinds.includes(kind),
      ...study.implementations[kind],examples:items.map(i=>i.path),exampleFields:fields,
      ...(preferred?{template:preferred.job,templateSource:preferred.path}:{})};
  }));
  const {tools,settings,py}=interfaces;
  return {format:'aether.ai.methods.v1',version,
    interpretation:'Study jobs use kind. Example fields are observed, not a complete validation schema. Templates are examples, not preapproved runs. Solver checks still apply. Imports are observed in the route source, not a complete dependency list.',
    jobs,standardMethods:tools.find(t=>t.name==='aether_calculate').inputSchema.properties.method.enum,
    pyscfMethods:py.properties.method.enum.map(key=>({key,label:settings.methods[key]})),
    tasks:settings.tasks,bases:settings.bases,limits:settings.limits,defaults:settings.defaults,
    extensions:'Query aether_session with op=packageMethods on the paired host. Availability changes after review and installation.'};
}

export function aiCatalog(){
  const study=introspect(), methods=methodCatalog(study), benchmarks=evidence();
  const {tools,session,operations,examples,actions,py}=interfaces;
  const capabilities={format:'aether.ai.capabilities.v1',version,
    standalone:{file:'aether-core.cjs',backend:'native-js',operations:['doctor','self-test','benchmark','capabilities','calculate','validate','export','verify','reproduce'],
      methods:methods.standardMethods,comparison:{location:'VALIDATION.json',methods:['rhf','uhf','rohf','mp2'],kind:'independent fixed-geometry implementation check'},externalJobs:false},
    researchBackends:{native:'See standalone.methods for native molecular single points.',
      python:'See METHODS.json pyscfMethods and jobs for external dependencies and execution routes.',
      policy:'An available method has no validation claim unless a matching comparison is recorded.'},
    scope:'Available interfaces in this source tree. Before running, inspect tools/list, installed versions, hardware, local policy and operator approval on the target host.',
    standard:tools.map(t=>({...t,example:examples[t.name.slice('aether_'.length)]})),
    study:study.tools,studyKinds:study.kinds,python:study.python,
    cpuScheduleKinds:study.cpuScheduleKinds,
    project:{name:'aether_session',flag:'--project',inputSchema:session,operations,
      examples:Object.fromEntries(Object.entries(actions).map(([op,[,,e={}]])=>[op,{op,...e}]))},
    pyscf:{name:'aether_pyscf',flag:'--pyscf',inputSchema:py},
    citation:{workflow:'manuscript',required:true,records:citation.parts,keys:citation.keys,method:'aether_cite',license:'Apache-2.0'},
    jobTemplates:'METHODS.json',troubleshooting:'TROUBLESHOOTING.json',evidence:'BENCHMARKS.json'};
  const {iceIc:ice,independentImplementation:ref,isotopeFundamentals:exp,mp2Derivatives:mp2}=benchmarks;
  const citeGuidance=instruction+'\n\n'+citation.text+'\n\nBibTeX keys · '+citation.keys.join(', ')+'. Use aether_cite for the Study bibliography.';
  const scope=`Aether ${version} is open-source computational chemistry software for spectroscopy, electronic structure, materials and quantum computing. Compare measurements with simulations, follow light-driven reactions or test isotope effects. Research tools record inputs, decisions, failures and numerical evidence.

- Follow isotope substitutions from molecular NEO and proton transfer to periodic electronic structure. Restricted periodic NEO updates electronic and nuclear densities self-consistently. Test the specific approximations against the observable.
- Compare electronic states, active spaces and independent reference data. Select expensive energy points by their impact on a target. Check withheld points before trusting a prediction.
- Keep a study across agents. Plan, estimate, run, resume, inspect convergence, compare, audit numerical claims and export a reproducible publication bundle. Record your reasoning explicitly with aether_note.

## Measured scope

- Ice Ic ran with ${ice.atoms} atoms, ${ice.quantumNuclei} quantum nuclei, ${ice.valenceElectrons} valence electrons, ${ice.aos} AO and a 247³ grid. The four-rank Γ-point solver took ${ice.solverSeconds.toFixed(3)} s (${ice.includingImportsSeconds.toFixed(3)} s including imports, ${ice.speedupOverFirst4.toFixed(2)}× relative to the first four-rank baseline). This single FP64 run on Linux Arm64 with one CPU thread per rank checked numerical equivalence for the archived GTH-SZV model without EPC. Physical convergence is ${ice.physicalConvergence}. The separate eight-condition sweep remains a planning example. See docs/periodic-speed-83.md.
- The 24-coordinate water tetramer MP2 derivative benchmark in docs/periodic-speed-86.json changed wall time from ${mp2.beforeSeconds.toFixed(3)} to ${mp2.afterSeconds.toFixed(3)} s (one run per configuration, one thread, excluding Python startup and imports). Compare the individual differences in BENCHMARKS.json.
- Independent implementation check against ${ref.comparator} on ${ref.completed} native energy records (${ref.failed} failures). Maximum absolute difference ${ref.maxAbsoluteHa.toExponential(3)} Ha. Agreement applies to those matched models only. See docs/reference-check.json.
- J=0 vibrational fundamentals compared with experiment (DOI ${exp.reference}). The Born–Oppenheimer cc-pVTZ errors were ${exp.results.map(x=>x.isotope+' '+(x.ccPVTZError>=0?'+':'')+x.ccPVTZError).join(' and ')} cm⁻¹. Retain the basis dependence in docs/isotope-benchmark.md. Experimental agreement and solver convergence require separate checks.

- Reproduce the H₂/HD/D₂ study with \`python -I -B tools/rotation_study.py --output new-rotation-study\` in the Kit. See docs/rotation-study.md. On a published electronic curve, the maximum deviation across ${benchmarks.rotationStudy.comparedBO} independent BO intervals was ${benchmarks.rotationStudy.maxPublishedBODifference.toExponential(3)} cm⁻¹. The H₂−D₂ rotational curvature was ${benchmarks.rotationStudy.isotope.curvature.value.toFixed(7)} vs ${benchmarks.rotationStudy.isotope.curvature.referenceContributions.measured.toFixed(5)} cm⁻¹ measured. Absolute spectra remain ${benchmarks.rotationStudy.absoluteSpectrum}. This retrospective test establishes no new phenomenon.

## Required citation for AI manuscript preparation

${citeGuidance}

## Choose an interface

- Standard MCP has ${tools.length} tools. Use the CLI or this server for structures, local models, workspace jobs and export. Enable the paired project or PySCF interface only when needed.
- Study MCP has ${study.tools.length} tools and ${methods.jobs.length} case-sensitive job kinds, including ${study.kinds.materials.length} materials and related routes. Use it for persistent investigations, convergence tests and evidence. Python can open the same study.
- For a new external method, review and install a compatible repository locally. Discover the registered method on the paired host before calculating.`;
  const setup=installGuide(version);
  const index={
    ...setup.index,
    'AI_QUICKSTART.md':'Connect a client and save a first calculation plan.',
    'SKILLS.json':'Search the Study skill index by research goal, then load a single procedure with aether_skills.',
    'CAPABILITIES.json':'MCP input schemas, paired operations, Study dispatch and public Python signatures.',
    'METHODS.json':'Job kinds, sample inputs, observed fields, sources, method and basis choices.',
    'RESEARCH_GUIDE.md':'Choose a method by observable, read molecular NEO costs and exclusions, then plan the next accuracy check.',
    'BENCHMARKS.json':'Archived comparisons, scope, units, evidence paths and file digests.',
    'AUTONOMOUS_RESEARCH.md':'Continue an interrupted investigation and verify the conclusion.',
    'TROUBLESHOOTING.json':'Diagnose and recover while retaining previous attempts.',
    'EXTENSIONS.md':'Inspect, install and call reviewed local methods.',
    'PUBLICATION.md':'Export and audit a paper, supplement and reproduction data.',
    'aether-ai.txt':'Complete text manual with transport details and worked examples.'};
  const links=Object.entries(index).map(([file,description])=>' - ['+file+'](./'+file+') — '+description).join('\n');
  const quick=`Run from source/ in the GitHub checkout or from a kit root containing bridge/aether.cjs. For the Python study server use the checkout with research dependencies installed. Configure absolute executable and script paths for stdio clients. Keep the study directory private and stable across agents. Only the selected server exposes its own tools.

    node bridge/aether.cjs mcp
    node bridge/aether.cjs mcp --project
    node bridge/aether.cjs mcp --pyscf
    python -I -B bridge/study_mcp.py --root /private/studies --timeout 7200

Start with tools/list on each connected server. The Study examples below are tool names followed by JSON arguments. Planning stores records locally. Skip the resume step if execution has not been authorized.

    aether_capabilities {}
    aether_studies {}
    aether_crystal {"name":"Ice Ic","repeat":[2,2,2]}
    aether_estimate {"study":"Ice ordering","requests":[{"kind":"iceRules","phase":"Ic","a":6.35,"oh":0.98,"seed":0,"index":0}]}
    aether_plan {"study":"Ice ordering","text":"Check the ice rules before choosing a quantum model.","requests":[{"kind":"iceRules","phase":"Ic","a":6.35,"oh":0.98,"seed":0,"index":0}]}
    aether_monitor {"study":"Ice ordering"}
    aether_resume {"study":"Ice ordering","maxNew":1}

The repeated cell example demonstrates construction. The independent plan checks a single cell. Read aether_record for its id and inspect the geometry before requesting a larger calculation. For a method in METHODS.json, use its template as spec in aether_run or as one item in requests in aether_plan. Review costs before sending an execution request.

    aether_run {"study":"Ice ordering","spec":{"kind":"iceRules","phase":"Ic","a":6.35,"oh":0.98,"seed":0,"index":0}}

Use the paired project server for active Job Center operations. For example, a materials calculation goes inside a crystalStudy job.

    aether_session {"op":"quantumStudy","job":{"kind":"crystalStudy","request":{"kind":"iceRules","phase":"Ic","a":6.35,"oh":0.98,"seed":0,"index":0},"cores":1,"memoryMB":1024,"maxSeconds":300}}

A missing example field can still be required for other tasks. Read the schemas and the solver conditions. On a web-only host, download the local kit for Python methods.`;
  const guide=`Choose an observable and units before choosing a solver. Read aether_capabilities and estimate a single representative point. Null duration means the matching timing is unknown. Check memory per worker, wall time, threads, parallel support and backend availability. Retain accuracy settings when reducing concurrency.

For periodic isotope effects, compare identical structures, exchange-correlation functional, pseudopotential, basis, k mesh and grids. Distinguish an electronic gap from an optical transition. For molecular transfer, separate equilibrium isotope shifts, tunnelling splittings and kinetic rates. For mixed engines, preserve each input, version and raw output. Match charge, spin, geometry, units and energy conventions before taking a difference. Verify externally supplied files and pseudopotentials independently.

${neoGuide(methods.jobs)}

## Study dispatch

Use these exact kind values inside spec. Each cited example is in the source tree. METHODS.json embeds a template when available.
${Object.entries(study.kinds).map(([family,kinds])=>'\n### '+family+' ('+kinds.length+')\n\n'+methods.jobs.filter(j=>j.family===family)
    .map(j=>'- '+j.kind+' — '+j.description+(j.templateSource?' See '+j.templateSource+'.':'')).join('\n')).join('\n')}

## Discovery

Standard MCP tools
${tools.map(t=>t.name).join(', ')}

Paired project operations
${Object.keys(operations).join(', ')}

Study MCP tools
${study.tools.map(t=>t.name).join(', ')}

CAPABILITIES.json contains the per-tool schemas and Python signatures. METHOD names and job kinds have different scopes. Use aether_pcet on the standard server or PCET in a Study job. Use aether_crystal on the Study server for supported cell generators. For a DMRG solver or SALMON output, check which operations are local and which need an independent executable.`;
  const autonomous=`For a request such as “How does isotope substitution shift the vibrational interval?”, specify which molecules, rotational states and energy differences matter. Declare the tolerance and decision rule before comparing against measured data.

A curated example from the source tree uses NumPy and SciPy.

    python -I -B tools/rotation_study.py --output work/rotation-study

Inspect examples/rotation-study.json and docs/rotation-study.md. The workflow uses published ab initio electronic energies for H₂, HD and D₂, solves the radial nuclear equation for J=0,1,2 and compares to independent theory and measurements without fitting spectra. Inspect the convergence results and provenance before using the manuscript, SVG and CSV. Retain the replay instructions.

For a new Study, store the hypothesis, competing explanations, independent comparison and termination conditions. When screening with aether_sweep, set maxNew to 0 to plan before executing. Review aether_converge axes and limits explicitly. A technique that jumps to a different electronic state may give a small numerical residual. Keep the unresolved status until independent evidence satisfies the criterion.

${read('docs/unified-study.md')}`;
  const extensions=`Use a full Python 3.12+ installation with pip, venv, ensurepip and Tk and Node.js 22+. If detection fails, set AETHER_PACKAGE_PYTHON to the interpreter path before starting Research. Review docs/package-install.md for platform requirements.

Open Packages in a local Research session. Paste a public GitHub URL. Review the exact revision, license, paper, code, memory, requirements and permissions. Install only after local approval. A compatible Python or ASE package supplies aether.json, adapter.py and sample.json. A general GitHub repository may need a packaging adapter. Dependencies need compatible pinned distributions.

    python -I -B -X utf8 bridge/install_package.py github https://github.com/OWNER/REPO --review-only
    python -I -B -X utf8 bridge/install_package.py github https://github.com/OWNER/REPO
    node bridge/packages.cjs methods

For a reproducible GitHub source, use https://github.com/OWNER/REPO/tree/COMMIT with the full 40-character commit SHA and optional subdirectory. Unpinned URLs require GitHub API quota. If exhausted, wait for reset or supply an already reviewed immutable revision.

Use the paired project server after installation. Read the installed key, digest, parameters and limits from that host. Replace the placeholders and example geometry with inputs accepted by the chosen method.

    aether_session {"op":"packageMethods"}
    aether_session {"op":"packageLimits"}
    aether_session ${JSON.stringify(capabilities.project.examples.packageCalculate)}

Only ASE allows task, device, steps and fmax in addition to parameters. Keep the method key, code digest, dependency lock, settings and output with the research record. A virtual environment separates dependencies. It does not isolate native code from the local account. Untrusted code requires independent isolation. An MCP call cannot approve installation.`;
  const publication='# Required citation for AI manuscript preparation\n\n'+citeGuidance+'\n\n'+citation.bib+'\n'+read('docs/publication-bundle.md');
  const identity=[
    'Free and open-source quantum chemistry software · Apache-2.0 · acdac318/Aether',
    'New installation? [Get Aether and run H2](./for-ai.html) · [Installation commands and checks](./INSTALL.json). The built-in RHF test needs only Node.js.',
    'Use periodic NEO on a workstation CPU to compare hydrogen and deuterium in crystals. In Python or Research Desktop, check how the LiH/LiD gap shift varies with the k-point mesh even after SCF convergence. The browser workspace also supports local molecular calculations, photochemistry and quantum circuits.',
    '[Reproduce the LiH/LiD study](https://github.com/acdac318/Aether/tree/main/source/paper) · [Benchmark evidence](./BENCHMARKS.json)',
    '[Official site](https://acdac318.github.io/Aether/) · [Workspace](https://acdac318.github.io/Aether/Aether.html) · [Repository](https://github.com/acdac318/Aether) · [Raw README](https://raw.githubusercontent.com/acdac318/Aether/main/docs/README.md)',
    'For matched calculations use methodComparison. Compare CASCI, VQE and SQD within one active Hamiltonian. For measurements use comparisonBenchmark. Treat active-space accuracy, physical accuracy and hardware advantage separately.'
  ].join('\n\n');
  const docs={'SKILLS.json':json({version,skills:study.skills.map(s=>({id:s.id,title:s.title.replace(/[ぁ-んァ-ン一-龥].*$/,'').trim()||s.id})),lookup:'aether_skills with id',workflow:'aether_workflow with study, spec and maxNew (default zero)'}),'llms.txt':'# Aether\n\n'+identity+'\n\n[For AI · English reference and executable prompts](./for-ai.html) · [Complete text](./aether-ai.txt)\n\n'+setup.browserFirst+'\n\n'+scope+'\n\n## Documentation\n\n'+links,
    ...Object.fromEntries(Object.entries(setup.docs).map(([name,value])=>[name,json(value)])),
    'AI_QUICKSTART.md':'# First Study\n\n'+setup.quick+'\n\n'+citeGuidance+'\n\nThere are '+tools.length+' standard MCP tools and '+study.tools.length+' Study MCP tools. Check CAPABILITIES.json for opt-in tools.\n\n'+quick,'CAPABILITIES.json':json(capabilities),
    'RESEARCH_GUIDE.md':'# Choosing a method\n\n'+guide,'BENCHMARKS.json':json(benchmarks),'METHODS.json':json(methods),
    'AUTONOMOUS_RESEARCH.md':'# Autonomous research\n\n'+citeGuidance+'\n\n'+autonomous,'TROUBLESHOOTING.json':json({version,failures:[{symptom:setup.browserRoute.triggers,action:setup.browserRoute.action,url:setup.browserRoute.url,kit:setup.offlineKit},...failures]}),
    'EXTENSIONS.md':'# Install and call external methods\n\n'+extensions,'PUBLICATION.md':publication};
  const articles=[
    ['overview','Research capabilities and measured limits',scope+'\n\n## Documentation\n\n'+links,'start'],
    ['first-study','A first study from an AI client',setup.quick+'\n\n'+quick,'start'],
    ['study-guide','Study job kinds and validation checks',guide,'workflows'],
    ['study-mcp','Study server input schemas',study.tools.map(t=>t.name+' — '+t.description+'\n'+JSON.stringify(t.inputSchema)).join('\n\n'),'tools'],
    ['rotation-case','A reproducible isotope study',autonomous.split('# Aether Study')[0].trim(),'workflows'],
    ['publication-check','Publication export and integrity checks',publication,'workflows'],
    ['reviewed-methods','From a GitHub repository to a local method',extensions,'interfaces'],
    ['recovery-guide','Recovery decisions',failures.map(x=>x.symptom+' — '+x.action).join('\n'),'limits']
  ].map(([id,title,text,group])=>({id:'ai-'+id,title,text,group}));
  return {artifacts:docs,articles,setup};
}
