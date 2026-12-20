'use strict';
// FIFO admission with simultaneous reservations. A terminating child holds its
// slot until the executor has confirmed exit, even when cancellation is slow.
const options={'--max-concurrent':'maxConcurrent','--max-cores':'maxCores','--max-memory-mb':'maxMemoryMB'};
const envNames={maxConcurrent:'AETHER_MAX_CONCURRENT',maxCores:'AETHER_MAX_CORES',maxMemoryMB:'AETHER_MAX_MEMORY_MB'};
function amount(x,k){
  if(!/^[1-9][0-9]{0,8}$/.test(String(x))||!['string','number'].includes(typeof x))
    throw Error('Invalid positive integer for '+envNames[k]);
  return Number(x);
}
function parse(argv,i,out){
  if(!Object.hasOwn(options,argv[i]))return false;
  const k=options[argv[i]];
  if(Object.hasOwn(out,k))throw Error('Duplicate operator limit '+argv[i]);
  out[k]=amount(argv[i+1],k);
  return true;
}
function limits(machine,overrides={},env=process.env){
  if(!overrides||typeof overrides!=='object'||Object.keys(overrides).some(k=>!Object.hasOwn(envNames,k)))throw Error('Unexpected operator budget.');
  const max={maxConcurrent:12,maxCores:machine.cores,maxMemoryMB:Math.floor(.75*machine.memoryMB)};
  const out={...max,maxConcurrent:1};
  for(const [k,name] of Object.entries(envNames)){
    const requested=overrides[k]??env[name]??out[k];
    const n=amount(requested,k);
    if(n>max[k]||k==='maxMemoryMB'&&n<256)throw Error(name+' must be between '+(k==='maxMemoryMB'?256:1)+' and '+max[k]+'.');
    out[k]=n;
  }
  return Object.freeze(out);
}
function snapshot(jobs,limit,budget={}){
  const result={...limit,active:0,waiting:0,usedCores:0,usedMemoryMB:0,reservedScratchMB:0};
  for(const k of ['maxConcurrent','maxCores','maxMemoryMB']){
    if(budget[k]!==undefined){
      if(!Number.isSafeInteger(budget[k])||budget[k]<1)throw Error('Invalid study budget.');
      result[k]=Math.min(result[k],budget[k]);
    }
  }
  for(const j of jobs){
    if(j.status==='queued')result.waiting++;
    if(j.status!=='running'&&j.status!=='stopping')continue;
    result.active++;
    result.usedCores+=j.spec.cores;
    result.usedMemoryMB+=j.spec.memoryMB;
    result.reservedScratchMB+=j.spec.scratchMB||0;
  }
  return result;
}
function allowed(spec,limit){
  if(!Number.isSafeInteger(spec.cores)||spec.cores<1||spec.cores>limit.maxCores||
      !Number.isSafeInteger(spec.memoryMB)||spec.memoryMB<1||spec.memoryMB>limit.maxMemoryMB)
    throw Error('Job exceeds operator or study CPU/memory budget.');
}
function block(spec,s,free){
  if(s.active>=s.maxConcurrent)return 'concurrency';
  if(s.usedCores+spec.cores>s.maxCores)return 'cpu';
  if(s.usedMemoryMB+spec.memoryMB>s.maxMemoryMB)return 'memory';
  // When idle let the runner perform its final disk check. A cache hit does
  // not need scratch space. An impossible request fails instead of starving.
  if(s.active&&free!==null&&spec.scratchMB>0&&s.reservedScratchMB+spec.scratchMB>free)return 'scratch';
  return null;
}
module.exports={parse,limits,snapshot,allowed,block};
