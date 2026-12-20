'use strict';
// Local, explicitly paired Research client. No redirects or environment proxy.
const http=require('node:http');
const {ops}=require('./study.cjs');
const jobOps={list:[],result:['id'],log:['id'],tail:['id'],stop:['id'],retry:['id'],recover:['id'],'restart-gbw':['id'],'restart-checkpoint':['id','optSteps?'],enqueue:['spec','intermediateFrom?','project?']};
const operations={...ops,...jobOps};
function schema(){
  const property={op:{type:'string',enum:Object.keys(operations)}};
  const types={offset:'integer',limit:'integer',summary:'boolean',elements:'array',view:'object',expectedRevision:'integer',archive:'object',optSteps:'integer',toleranceHa:'number',project:'boolean',intermediateFrom:'integer',id:'integer',maxHours:'number',maxMemoryMB:'integer',maxCores:'integer',maxCost:'number',reference:'number',job:'object',spec:'object',options:'object',nodes:'array',ids:'array',molecule:'object'};
  for(const args of Object.values(operations))for(const key of args){
    const name=key.replace('?','');
    property[name]={type:types[name]||'string'};
    if(name==='elements')property[name].items={type:'string'};
    if(name==='ids'||name==='nodes')property[name].items={type:name==='ids'?'integer':'object'};
  }
  return {type:'object',properties:property,required:['op'],additionalProperties:false};
}
function client(secret=process.env.AETHER_SESSION){
  const token=String(secret||'').replace(/^http:\/\/127\.0\.0\.1:4317\/#jobs=/,'');
  if(!/^[0-9a-f]{64}$/.test(token))throw Error('Set AETHER_SESSION to the private local Research URL in the client environment.');
  return async function request({op,...args}){
    if(!Object.hasOwn(operations,op))throw Error('Unknown operation. Use inspect.');
    const allowed=operations[op].map(k=>k.replace('?',''));
    if(Object.keys(args).some(k=>!allowed.includes(k)))throw Error('Supported arguments: '+allowed.join(', '));
    const payload=Buffer.from(JSON.stringify(Object.hasOwn(jobOps,op)?{action:op,...args}:{action:'study',op,...args}));
    const packageJob=['packageRun','packageCalculate'].includes(op);
    const profile=packageJob?(await request({op:'packageLimits'}))
      .find(x=>x.key===args.key&&x.sha256===args.sha256)?.policy:null;
    if(packageJob&&!profile)throw Error('Package is not approved at this SHA-256.');
    if(payload.length>(profile?profile.inputMiB*1024**2+65536:8388608))throw Error('Request exceeds input limit');
    const responseLimit=profile?profile.outputMiB*1024**2+65536:128*1024**2;
    return new Promise((resolve,reject)=>{
      const req=http.request({host:'127.0.0.1',port:4317,path:'/api/jobs',method:'POST',agent:false,
        headers:{Origin:'http://127.0.0.1:4317','Content-Type':'application/json','Content-Length':payload.length,'X-Aether-Session':token,'X-Aether-Import':'study'}},res=>{
        const chunks=[];let total=0;
        res.on('data',c=>{total+=c.length;if(total>responseLimit)req.destroy(Error('Study response exceeds buffer limit'));else chunks.push(c)});
        res.on('error',reject);
        res.on('end',()=>{
          try{
            const result=JSON.parse(Buffer.concat(chunks).toString());
            if(res.statusCode!==200)throw Error(result.error||'Research request rejected');
            if(op==='inspect')result.operations=operations;
            resolve(result);
          }catch(e){reject(e)}
        });
      });
      req.on('error',reject);
      const research=['accuracy','theorySpectrum','quantumStudy'].includes(op);
      if(research||profile){
        const seconds=profile?.maxSeconds??args.job?.maxSeconds;
        if(!Number.isSafeInteger(seconds)||seconds<=0){req.destroy(Error('Set a positive integer maxSeconds'));return}
        // Match the Desktop watchdog. Allow response transfer and process startup.
        const clear=require('./accuracy.cjs').deadline(()=>req.destroy(Error('Research request timeout. Inspect snapshot before retrying.')),
          (Math.min(seconds,365*24*3600)+25)*1000);
        req.once('close',clear);
      }else req.setTimeout(60000,()=>req.destroy(Error('Research request timeout. Inspect snapshot before retrying.')));
      req.end(payload);
    });
  };
}
module.exports={schema,client};

