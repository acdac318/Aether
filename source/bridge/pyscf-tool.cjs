'use strict';
// A single local solver request. Only the server operator controls the interpreter.
// No HTTP listener, raw input, client filenames or engine selection.
const fs=require('node:fs');
const os=require('node:os');
const path=require('node:path');
const jobs=require('./jobs.cjs');
const {External,PySCFOptions,Diagnostics}=globalThis;
const object=(properties,required=[])=>({type:'object',properties,required,additionalProperties:false});
const integer=(minimum,maximum)=>({type:'integer',minimum,maximum});
const number=(minimum,maximum)=>({type:'number',minimum,maximum});
const choice=(...values)=>({type:'string',enum:values});
const coordinate=number(-10000,10000);
const list=(items,maxItems=4096)=>({type:'array',items,minItems:0,maxItems});
const elements='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn'.split(' ');
elements.push(...'Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr'.split(' '));
const atom=object({el:choice(...elements),x:coordinate,y:coordinate,z:coordinate},['el','x','y','z']);
const {deadline}=require('./accuracy.cjs');
const host=require('./job-scheduler.cjs').limits({
  cores:Math.min(1024,os.availableParallelism?.()||os.cpus().length||1),memoryMB:Math.floor(os.totalmem()/1048576)
});
const hostSeconds=Math.floor(Math.min(365*24,Number(process.env.AETHER_MAX_HOURS??168))*3600);
if(!Number.isSafeInteger(hostSeconds)||hostSeconds<1)throw Error('Invalid AETHER_MAX_HOURS');
const maxMemory=Math.min(16777216,host.maxMemoryMB);
const schema=object({
  atoms:{type:'array',items:atom,minItems:1,maxItems:4096,description:'Inline atom coordinates in angstrom.'},
  charge:integer(-512,512),multiplicity:integer(1,1024),
  method:choice(...Object.keys(PySCFOptions.methods)),basis:choice(...Object.keys(PySCFOptions.bases)),
  task:choice(...PySCFOptions.tasks),
  cores:integer(1,host.maxCores),memoryMB:integer(256,maxMemory),
  maxSeconds:{...integer(1,hostSeconds),default:Math.min(600,hostSeconds)},
  pyscf:object({
    functional:{type:'string',pattern:'^[a-zA-Z0-9._+*,]{1,92}$'},
    device:choice('cpu','auto','gpu'),integrals:choice('conventional','fitted'),aetherSCF:choice('off','auto','verify','search','koopman'),
    adaptiveSCF:{type:'boolean'},autoRI:{type:'boolean'},sameSpin:number(0,3),oppositeSpin:number(0,3),
    sgx:{type:'boolean'},x2c:{type:'boolean'},soc:{type:'boolean'},ecp:choice('none','def2','crenbl'),ri:{type:'boolean'},newton:{type:'boolean'},frozen:integer(0,256),
    activeOrbitals:integer(1,Number.MAX_SAFE_INTEGER),activeElectrons:integer(1,Number.MAX_SAFE_INTEGER),
    activeIndices:list(integer(1,Number.MAX_SAFE_INTEGER),Number.MAX_SAFE_INTEGER),
    stateWeights:list(number(0,1),Number.MAX_SAFE_INTEGER),analyticGradient:{type:'boolean'},
    guess:choice('minao','atom','hcore','huckel','sap'),diisSpace:integer(2,32),autoNewton:{type:'boolean'},
    stability:choice('none','internal','both'),swapAlpha:list(integer(1,16384),2),swapBeta:list(integer(1,16384),2),
    spinSeed:list(number(-1,1)),masses:list(number(0,350)),numericalHessian:{type:'boolean'},
    massSets:{...list(list(number(0,350)),256),description:'Additional complete isotope mass arrays in u for one shared harmonic Hessian. Zero selects the natural average.'},
    optGradientTol:number(1e-7,3e-5),
    hessianSCFGradTol:{...number(1e-10,1e-6),description:'Numerical RHF/UHF Hessian only. Verify both energy and orbital gradient at every geometry, including optimization.'},
    hessianPredict:{type:'boolean',description:'Use the opposite displacement to seed eligible numerical HF Hessian solves. Requires hessianSCFGradTol.'},
    basisMap:{type:'object',propertyNames:{type:'string',pattern:'^(?:'+elements.join('|')+'|[1-9][0-9]{0,3})$'},
      maxProperties:4096+elements.length,additionalProperties:choice(...Object.keys(PySCFOptions.bases))},
    grid:integer(0,9),roots:integer(1,160),maxCycle:integer(5,10000),
    convTol:number(1e-12,1e-4),levelShift:number(0,5),damping:number(0,.95),
    solvent:choice('none','ddcosmo'),epsilon:number(1,200),optSteps:integer(1,900)
  })
},['atoms']);

function freeze(value){
  if(value&&typeof value==='object'){
    Object.values(value).forEach(freeze);
    Object.freeze(value);
  }
}
freeze(schema);
function check(ok,message){if(!ok)throw Error(message)}
// Validate independently of the MCP transport, including direct Node calls.
// Copy values into fresh objects to avoid mutating an already accepted job.
function clean(rule,value,key='arguments'){
  const invalid='Invalid PySCF '+key+'.';
  if(rule.type==='object'){
    check(value!==null&&typeof value==='object'&&[null,Object.prototype].includes(Object.getPrototypeOf(value)),invalid);
    if(rule.propertyNames){
      check(Object.keys(value).length<=rule.maxProperties,invalid);
      return Object.fromEntries(Object.entries(value).map(([k,v])=>[clean(rule.propertyNames,k,key),clean(rule.additionalProperties,v,key)]));
    }
    for(const k of rule.required)check(Object.hasOwn(value,k),'Missing '+k+'.');
    const out={};
    for(const [k,v] of Object.entries(value)){
      check(Object.hasOwn(rule.properties,k),'Unsupported PySCF argument.');
      out[k]=clean(rule.properties[k],v,k);
    }
    return out;
  }
  if(rule.type==='array'){
    check(Array.isArray(value)&&value.length>=rule.minItems&&value.length<=rule.maxItems,invalid);
    return Array.from(value,v=>clean(rule.items,v,'atom'));
  }
  if(rule.type==='string')check(typeof value==='string'&&(rule.enum?rule.enum.includes(value):new RegExp(rule.pattern).test(value)),invalid);
  else if(rule.type==='boolean')check(typeof value==='boolean',invalid);
  else check((rule.type==='integer'?Number.isSafeInteger(value):Number.isFinite(value))&&
      value>=rule.minimum&&value<=rule.maximum,invalid);
  return value;
}
function specification(input){
  const {maxSeconds=schema.properties.maxSeconds.default,...a}=clean(schema,input);
  const spec={engine:'pyscf',name:'Aether PySCF',method:'rhf',basis:'sto-3g',task:'sp',charge:0,multiplicity:1,
    cores:1,memoryMB:Math.min(1024,maxMemory),...a,pyscf:{optSteps:40,...a.pyscf},autoRetry:false};
  const geometry=External.request({...spec,format:'aether.project.v1'});
  check(geometry.electrons>0,'PySCF requires a positive electron count.');
  spec.pyscf=PySCFOptions.validate(spec);
  check(spec.memoryMB>=spec.cores*256,'Request at least 256 MB per core.');
  check(spec.cores<=(os.availableParallelism?.()||os.cpus().length)&&spec.memoryMB<=os.totalmem()*.75/1048576,
    'Requested resources exceed available CPU or memory.');
  const estimate=Diagnostics.resources(spec);
  // The shared predictor includes 768 MB startup overhead. Compare the workload
  // component only with the requested PySCF allocation. Keep disk checks in Job Center.
  const workspaceMB=Math.max(256,estimate.estimatedMemoryMB-768);
  if(PySCFOptions.casscf.includes(spec.method)){
    const o=spec.pyscf;
    PySCFOptions.casResources(o.activeOrbitals,o.activeElectrons,spec.multiplicity-1,spec.memoryMB,
      o.stateWeights.length||1,spec.method,Math.max(o.activeOrbitals,estimate.nbf));
  }else check(workspaceMB<=spec.memoryMB,'Estimated PySCF workspace '+workspaceMB+' MB for ~'+estimate.nbf+' functions exceeds requested memory. Increase memoryMB or reduce the calculation.');
  spec.scratchMB=estimate.scratchMB;
  return {spec,maxSeconds};
}
function interpreter(python){
  const err='Set AETHER_PYSCF to an absolute path to the installed Python interpreter.';
  check(typeof python==='string'&&python.length<=2048&&!/[\x00-\x1f\x7f]/.test(python),err);
  const wsl=process.platform==='win32'&&python.startsWith('/');
  if(wsl||process.platform!=='win32'){
    check(/^\/(?:[^/\\]+\/)*python(?:3(?:\.\d+)?)?$/.test(python)&&path.posix.normalize(python)===python,err);
  }else{
    check(/^[a-z]:[\\/]/i.test(python)&&path.win32.basename(python).toLowerCase()==='python.exe'&&
      !python.split(/[\\/]/).some(s=>s==='.'||s==='..'),err);
  }
  try{return jobs.settings([wsl?'--pyscf-wsl':'--pyscf',python])}
  catch{throw Error(err)}
}
const failures=Object.freeze({
  scf:'PySCF SCF did not converge. Review the electronic state or SCF settings.',
  disk:'Insufficient available temporary space.',
  memory:'Insufficient memory for this PySCF job.',
  basis:'The requested basis is unavailable for this calculation.'
});
function start(python,args){
  let queue,cancelDeadline,poll,finished=false,complete;
  const cancel=()=>complete?.('PySCF job cancelled.');
  const promise=new Promise((resolve,reject)=>{
    complete=(message,result)=>{
      if(finished)return;
      finished=true;
      cancelDeadline?.();clearTimeout(poll);
      try{queue?.shutdown()}catch{message='Local queue shutdown failed.'}
      if(message)reject(Error(message));
      else resolve(result);
    };
    let spec,config,maxSeconds;
    try{({spec,maxSeconds}=specification(args));config=interpreter(python)}
    catch(e){complete(e.message);return}
    const failure='Local PySCF job failed. Check the installed environment, resources and calculation settings.';
    async function monitor(){
      if(finished)return;
      try{
        const {jobs:[job]}=await queue.handle({action:'list'});
        if(finished)return;
        if(job.status==='done'){
          const {result}=await queue.handle({action:'result',id:1});
          // Revalidate the data, dropping all unknown fields and replacing free-form strings.
          const method='PySCF · '+PySCFOptions.methods[spec.method]+' / '+PySCFOptions.bases[spec.basis]+' · '+
            (spec.task==='tddft'&&spec.method==='rhf'?'TDHF':spec.task.toUpperCase())+
            (spec.pyscf.ri?' · DF':'')+(spec.pyscf.solvent==='ddcosmo'?' · ddCOSMO':'')+
            (spec.pyscf.soc?' · SOC':'')+(Object.keys(spec.pyscf.basisMap).length?' · mixed':'')+
            (spec.pyscf.frozen?' · frozen '+spec.pyscf.frozen:'');
          const safe=External.fromPySCF(spec,{...result,method});
          complete(null,safe);
        }else if(job.status==='failed'){
          const id=job.diagnosis?.id;
          complete(Object.hasOwn(failures,id)?failures[id]:failure);
        }else if(job.status==='stopped'||job.status==='stopping')cancel();
        else poll=setTimeout(monitor,100);
      }catch{complete(failure)}
    }
    try{
      const root=fs.mkdtempSync(path.join(os.tmpdir(),'aether-pyscf-mcp-'));
      queue=jobs.createQueue({...config,root});
      cancelDeadline=deadline(()=>complete('PySCF reached the '+maxSeconds+' s time limit. The job was cancelled.'),maxSeconds*1000);
      queue.handle({action:'enqueue',spec}).then(monitor,()=>complete(failure));
    }catch{complete(failure)}
  });
  return {promise,cancel};
}
module.exports={schema,start};
