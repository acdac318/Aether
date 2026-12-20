// Offline operations only. Never run commands or read paths from an imported archive.
'use strict';
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto'),os=require('node:os');
const hash=data=>crypto.createHash('sha256').update(data).digest('hex');
const json=obj=>JSON.stringify(obj,null,2)+'\n';
const checks=[
  {id:'H2',input:{xyz:'H 0 0 0\nH 0 0 .74',method:'rhf'},expected:-1.1167593073689408},
  {id:'H2',input:{xyz:'H 0 0 0\nH 0 0 .74',method:'mp2'},expected:-1.1298973809707404},
  {id:'H2O',input:{xyz:'O 0 0 0\nH -.75716 -.58626 0\nH .75716 -.58626 0',method:'rhf'},expected:-74.96299161484647},
  {id:'OH',input:{xyz:'O 0 0 0\nH 0 0 .968',method:'uhf',multiplicity:2},expected:-74.36245342108961}
];
function selfTest(run,mode,version) {
  let samples=checks,reference=null;
  if(mode==='standard'){
    const xyz='O 1.2 0 0\nN 0 0 0\nO -.83359 .8632078 0';
    samples=checks.concat([
      ['uhf','sto-3g',-201.290665102307],['rohf','sto-3g',-201.274250762258],
      ['uhf','6-31g',-203.909544401225],['rohf','6-31g',-203.899157066740]
    ].map(([method,basisSet,expected])=>({id:'NO2',input:{xyz,method,basisSet,multiplicity:2},expected})));
  }else if(mode==='full'){
    const filename=['VALIDATION.json','../docs/VALIDATION.json','../../docs/VALIDATION.json']
      .map(n=>path.resolve(__dirname,n)).find(n=>fs.existsSync(n));
    if(!filename)throw Error('For --full place the matching VALIDATION.json beside aether-core.cjs.');
    const bytes=fs.readFileSync(filename),data=JSON.parse(bytes);
    if(data.version!==version||data.schema!=='aether.validation.v1'||!data.rows?.length)
      throw Error('Missing or incompatible validation data.');
    reference={version:data.reference.version,sha256:hash(bytes),source:'VALIDATION.json',scope:'Saved Aether energies and independent PySCF energy residuals'};
    samples=data.rows.map(({id,input,aether,reference})=>({id,expected:aether.values.energy,
      independent:reference.values.energy,input:{...input,...(aether.retry?{tuning:aether.retry}:{})}}));
  }
  const tests=samples.map(({id,input,expected,independent})=>{
    try{
      const r=run(input),error=Math.abs(r.values.energy-expected);
      const stateOK=mode!=='standard'||id!=='NO2'||(r.validation.wavefunctionStability==='no_negative_mode_found'&&
        Math.abs((input.method==='rohf'?r.values:r.spinPureReference)?.spinSquared-.75)<1e-8);
      const diff=independent==null?null:Math.abs(r.values.energy-independent);
      return {id,input,expected,energy:r.values.energy,error,referenceError:diff,
        state:r.validation.wavefunctionStability,spin:r.validation.spinContamination,
        passed:r.validation.passed&&error<1e-8&&stateOK&&(diff==null||diff<=(input.method==='mp2'?1e-7:1e-8)),checks:r.validation.error};
    }catch(e){return {id,input,passed:false,error:e.message}}
  });
  return {passed:tests.every(t=>t.passed),kind:'regression',mode,reference,energyUnit:'Ha',absoluteTolerance:1e-8,tests};
}
function benchmark(run){
  const summary=x=>{const a=x.slice().sort((x,y)=>x-y);return {median:a[2],min:a[0],max:a[4],samples:x}};
  const cases=checks.map(({id,input,expected})=>{
    run(input);
    const times=[],cpu=[],scf=[],integrals=[],iterations=[],differences=[];
    for(let i=0;i<5;i++){
      const before=process.cpuUsage(),start=performance.now();
      const r=run(input),elapsed=performance.now()-start,usage=process.cpuUsage(before);
      times.push(elapsed);cpu.push((usage.user+usage.system)/1000);
      scf.push(r.diagnostics.scfMs);integrals.push(r.diagnostics.integralMs);
      iterations.push(r.iterations);differences.push(Math.abs(r.energy-expected));
    }
    return {id,input,wallMs:summary(times),cpuMs:summary(cpu),scfMs:summary(scf),integralMs:summary(integrals),iterations,
      maxErrorHa:Math.max(...differences),passed:differences.every(d=>d<1e-8)};
  });
  return {cases,passed:cases.every(x=>x.passed),warmups:1,repeats:5,processPeakRSSKiB:process.resourceUsage().maxRSS,
    cpuModel:os.cpus()[0]?.model,scope:'In-process single points including geometry and integrals. One JS worker, no result cache. CPU clock resolution varies.'};
}
const artifacts=['README.md','CITATION.cff','methods.tex','environment.yml','requirements.lock','reproduce.py',
  'inputs/calculation.json','structures/geometry.xyz','outputs/calculation.json',
  'figures/scf.svg','tables/scf.csv','validation/numerical.json'];
const save=(folder,name,value)=>fs.writeFileSync(path.join(folder,name),value,{encoding:'utf8',flag:'wx'});
function exportRun(folder,input,context,figuresOnly=false){
  const {normalize,calculate,version,citation,engineSHA256}=context;
  const project=normalize(input);
  if(project.custom)throw Error('Use built-in methods for the reproducible single-point bundle.');
  const {atoms,method,basisSet,charge,multiplicity,frozenCore,tuning}=project;
  const job={atoms,charge,multiplicity,basisSet,method,frozenCore,...(tuning?{tuning}:{})};
  if(fs.existsSync(folder))throw Error("Output folder already exists. Choose a new folder.");
  const r=calculate({...job,full:figuresOnly}),t=r.tuning;
  const energies=r.energies,lo=Math.min(...energies),hi=Math.max(...energies);
  const span=hi-lo, mid=(hi+lo)*.5;
  const range=span ? span*1.12 : 2e-6;
  const point=(e,i)=>[126+546*i/Math.max(1,energies.length-1),152-220*(e-mid)/range];
  const pts=energies.map(point);
  const every=Math.max(1,Math.ceil((pts.length-1)/9));
  const ticks=Array.from({length:5},(_,j)=>{
    const y=42+55*j,value=mid+range*(.5-j/4);
    return '<path d="M126 '+y+'H672" stroke="#e1e3e6"/><text x="114" y="'+(y+4)+'" text-anchor="end">'+
      value.toFixed(Math.min(13,Math.max(4,Math.ceil(-Math.log10(range))+2)))+'</text>';
  }).join('');
  const marks=pts.map(([x,y],i)=>'<circle cx="'+x+'" cy="'+y+'" r="3.75" fill="#222"><title>Iteration '+(i+1)+' · '+energies[i]+' Ha</title></circle>'+
    ((i%every===0 && i<=pts.length-1-every*.65)||i===pts.length-1?'<text x="'+x+'" y="285" text-anchor="middle">'+(i+1)+'</text>':'')).join('');
  const figure='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 704 328" width="704" height="328">'+
    '<rect width="704" height="328" fill="white"/><g font-family="Arial, sans-serif" fill="#202128" font-size="13">'+
    '<text x="126" y="23" font-size="16" font-weight="600">SCF energy (Ha)</text>'+ticks+
    '<path d="M126 42V262H672" fill="none" stroke="black"/><polyline points="'+pts.map(p=>p.join(',')).join(' ')+
    '" fill="none" stroke="#202128" stroke-width="1.65"/>'+marks+'<text x="399" y="315" text-anchor="middle" font-size="15">SCF iteration</text></g></svg>\n';
  if(figuresOnly){
    const {png,settings}=require('./orbital-figure.cjs')(atoms,r);
    const record={version,engineSHA256,input:job,converged:r.converged,energy:r.energy,energyUnit:'Ha',
      scfEnergiesHa:energies,validation:r.validation,stateSearch:r.stateSearch,render:settings,
      sha256:{'homo.png':hash(png),'scf.svg':hash(figure)}};
    fs.mkdirSync(folder);
    save(folder,'homo.png',png);
    save(folder,'scf.svg',figure);
    save(folder,'result.json',json(record));
    return {folder,...record};
  }
  const body=[
    '# Aether molecular single point\n\nUse a trusted Aether installation. Run node aether-core.cjs verify publication then node aether-core.cjs reproduce publication from the parent directory. Checksums detect changes, not authorship. Confirm state stability and basis convergence separately. Cite the chosen method and basis.\n',
    citation,
    `A ${method.toUpperCase()} single-point calculation was performed with Aether ${version} (native JavaScript engine) using the ${basisSet.toUpperCase()} basis, charge ${charge} and spin multiplicity ${multiplicity}. The SCF criteria were ${t.energyTolerance} hartree for the absolute energy change and ${t.densityTolerance} for the largest density matrix change. ${method==='lda'?'The functional was exchange-only LDA. ':''}${method.includes('mp2')?'The number of frozen core orbitals was '+r.frozenCore+'. ':''}Cartesian coordinates are supplied in angstrom.\n`,
    'name: aether-replay\ndependencies:\n  - nodejs='+process.versions.node+'\n',
    'node='+process.versions.node+'\naether='+version+'\nengine.sha256='+engineSHA256+'\n',
    '"""Use an independently trusted local CLI."""\nfrom pathlib import Path\nimport subprocess, sys\nif len(sys.argv)!=2: raise SystemExit("Pass the trusted CLI file as the sole argument")\nsubprocess.run(["node", str(Path(sys.argv[1]).resolve()), "reproduce", str(Path(__file__).resolve().parent)],check=True)\n',
    json(job),Molecule.toXYZ({name:r.formula,atoms}),json(r),figure,
    'iteration,scf_energy_Ha\n'+energies.map((v,i)=>(i+1)+','+v).join('\n')+'\n',json(r.validation)
  ];
  const digests=Object.fromEntries(artifacts.map((n,i)=>[n,hash(body[i])]));
  const manifest=json({schema:'aether.publication.v1',version,engineSHA256,node:process.version,
    created:new Date().toISOString(),platform:process.platform,arch:process.arch,files:digests});
  fs.mkdirSync(folder);
  for(const name of ['inputs','outputs','structures','figures','tables','validation'])fs.mkdirSync(path.join(folder,name));
  artifacts.forEach((name,i)=>save(folder,name,body[i]));
  save(folder,'manifest.json',manifest);
  save(folder,'checksums.sha256',sums(digests,manifest));
  return {folder,energy:r.energy,energyUnit:'Ha',manifestSHA256:hash(manifest)};
}
function sums(digests,manifest){
  return [...artifacts.map(n=>digests[n]+'  '+n),hash(manifest)+'  manifest.json'].join('\n')+'\n';
}
function verify(folder,context,replay){
  const read=name=>{
    const location=path.resolve(folder,name),st=fs.lstatSync(location);
    if(!st.isFile()||st.size>8*1024*1024||fs.realpathSync(location)!==path.join(fs.realpathSync(folder),name))
      throw Error('Unsafe or oversized artifact '+name);
    return fs.readFileSync(location,'utf8');
  };
  const manifest=read('manifest.json'),m=JSON.parse(manifest);
  if(m.schema!=='aether.publication.v1'||read('checksums.sha256')!==sums(m.files,manifest))throw Error('Manifest mismatch');
  const files={};
  for(const name of artifacts){
    const value=read(name);
    if(m.files[name]!==hash(value))throw Error('Changed artifact '+name);
    files[name]=value;
  }
  const result={verified:true,files:artifacts.length,manifestSHA256:hash(manifest),originalVersion:m.version,
    sameEngine:m.engineSHA256===context.engineSHA256};
  if(!replay)return result;
  const input=JSON.parse(files['inputs/calculation.json']),saved=JSON.parse(files['outputs/calculation.json']);
  if(input.custom||input.method==='custom')throw Error('Replay requires a built-in molecular method.');
  const r=context.calculate(input);
  const delta=Math.abs(saved.energy-r.energy);
  const tolerance=1e-8;
  const passed=Number.isFinite(saved.energy)&&delta<=tolerance&&saved.method===r.method&&
    saved.basisSet===r.basisSet&&saved.converged===true&&r.converged&&r.validation.numericalConvergence==='passed';
  return {...result,passed,energy:r.energy,energyUnit:'Ha',delta,tolerance};
}
const commands=['doctor','capabilities','self-test','benchmark','validate','export','verify','reproduce'];
async function run(args,context){
  const [op,...rest]=args;
  const {version,engineSHA256,normalize,calculate,validation,standalone}=context;
  const info={version,engineSHA256,node:process.version,platform:process.platform,arch:process.arch,
    engine:'Aether JavaScript',distribution:standalone?'single-file':'source'};
  const audit=x=>validation.evaluate(normalize(x));
  function need(ok){if(!ok)throw Error('Invalid arguments for '+op+'. See --help.')}
  if(['verify','reproduce'].includes(op)){
    need(rest.length===1);
    return {...info,...verify(rest[0],context,op==='reproduce')};
  }
  if(op==='export'||op==='validate'||op==='calculate'){
    if(op==='validate'&&rest[0]==='--states'){
      need(rest.length===1);
      return {...info,...validation.explore(normalize(await readInput()))};
    }
    if(op==='export')need(['--publication','--supporting-information','--figures'].includes(rest[0])&&rest.length<=2);
    else need(rest.length<=1);
    const data=await readInput(op==='export'?undefined:rest[0]);
    if(op==='export')return {...info,...exportRun(rest[1]||(rest[0]==='--figures'?'figures':'publication'),data,context,rest[0]==='--figures')};
    if(op==='calculate')return calculate(data);
    const result=audit(data);
    return {...info,...result,passed:result.validation.passed};
  }
  if(op==='self-test'){
    need(!rest.length||rest.length===1&&['--quick','--standard','--full'].includes(rest[0]));
    return {...info,...selfTest(audit,rest[0]?.slice(2)||'quick',version)};
  }
  need(!rest.length);
  if(op==='doctor'){
    const supported=Number(process.versions.node.split('.')[0])>=22;
    const utf8=Buffer.from('H₂O · ΔE').toString()==='H₂O · ΔE';
    return {...info,node22OrLater:supported,utf8,passed:supported&&utf8,
      runtime:'No npm packages or network required for built-in single points.',next:'self-test'};
  }
  if(op==='capabilities')return {...info,scope:'Local molecular CLI',elements:'H–Ar',unit:'angstrom',
    methods:['rhf','uhf','rohf','mp2','scs-mp2','lda','custom'].map(method=>({method,backend:'native',maxBasis:AetherSCFRules.basisLimit(method,'sp'),
      basisSets:Chem.basisSets,scope:method==='custom'?'Pair expression (no AO basis) or RHF correction':method==='lda'?'LDA exchange only':method==='rohf'?'high-spin restricted open shell':method==='uhf'?'unrestricted':'restricted'})),
    validation:{methods:['rhf','uhf','rohf','mp2','scs-mp2'],maxBasis:Chem.maxBasis},
    externalAvailableInThisMode:false,allEngines:'https://acdac318.github.io/Aether/CAPABILITIES.json'};
  if(op==='benchmark')return {...info,...benchmark(calculate)};
  throw Error('Unknown command');
}
async function readInput(text){
  if(text===undefined){
    const chunks=[];let bytes=0;
    for await(const b of process.stdin){
      if((bytes+=b.length)>2**21)throw Error('Input exceeds 2 MiB');
      chunks.push(b);
    }
    text=Buffer.concat(chunks).toString('utf8');
  }
  text=text.trim();
  if(!text)throw Error('Expected molecular JSON or XYZ on stdin.');
  return text.startsWith('{')?JSON.parse(text):{xyz:text};
}
module.exports={run,commands};
