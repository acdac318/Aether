// Load the exact worker from both HTML bundles. No requests leave this test.
const assert=require('node:assert/strict');
const fs=require('node:fs');
const {chromium}=require('playwright');
require('../src/model.js');
const benzene=Molecule.library.find(m=>m.name==='Benzene').atoms;
const water=Molecule.library.find(m=>m.name==='Water').atoms;
const worker=f=>fs.readFileSync(f,'utf8').split('<script type="text/plain" id="compute">')[1].split('</script>')[0];
(async()=>{
 const file=process.argv[2]||'dist/pages/Aether.html';
 const source=worker(file);
 if(!process.argv[2])assert.equal(source,worker('dist/index.html'));
 const csp=file=>fs.readFileSync(file,'utf8').match(/<meta http-equiv="Content-Security-Policy" [^>]+>/)[0];
 const policy=csp(file);
 assert.equal(policy,csp('src/index.html'));
 assert.match(policy,/script-src [^;]*'wasm-unsafe-eval'/);
 assert.ok(!policy.includes("'unsafe-eval'"));
 const browser=await chromium.launch({channel:'chrome',headless:true,args:['--disable-background-networking']});
 try{
  const p=await browser.newPage();
  await p.route(/^https?:/,r=>r.abort());
  // A worker spun up from about:blank misses the app's inherited CSP.
  await p.setContent('<!doctype html><head>'+policy+'</head><body></body>');
  const rows=await p.evaluate(async ({source,benzene,water})=>{
    const output=[];
    for(const enabled of [true,false]){
      const url=URL.createObjectURL(new Blob([enabled?'':'globalThis.WebAssembly=undefined;\n',source],{type:'text/javascript'}));
      const w=new Worker(url);
      const call=job=>new Promise((resolve,reject)=>{
        const begin=performance.now();
        w.onerror=e=>reject(Error(e.message));
        w.onmessage=({data})=>{
          if(data.error)reject(Error(data.error));
          if(!data.result)return;
          const r=data.result;
          resolve({time:performance.now()-begin,scf:r.diagnostics.scfMs,enabled,backend:r.diagnostics.fockBackend||'js',
            reused:!!r.diagnostics.integralCacheHit,values:[r.converged,r.energy,r.charges,r.orbitals,r.energies]});
        };
        w.postMessage(job);
      });
      for(const job of [{atoms:benzene},{atoms:benzene},{atoms:water,basisSet:'6-31g'},{atoms:water}]){
        output.push(await call(job));
      }
      w.terminate();URL.revokeObjectURL(url);
    }
    return output;
  },{source,benzene,water});
  for(let i=0;i<4;i++){
    assert.equal(rows[i].backend,i<3?'rust-wasm-fp64':'js');
    assert.equal(rows[i+4].backend,'js');
    assert.equal(rows[i].values[0],true);
    assert.deepEqual(rows[i].values,rows[i+4].values);
  }
  assert.equal(rows[1].reused,true);
  const vibration=await p.evaluate(async ({source,water})=>{
    const url=URL.createObjectURL(new Blob([source],{type:'text/javascript'}));
    const w=new Worker(url);
    try{
      return await new Promise((resolve,reject)=>{
        w.onerror=e=>reject(Error(e.message));
        w.onmessage=({data})=>{
          if(data.error)reject(Error(data.error));
          if(data.result)resolve(data.result);
        };
        w.postMessage({vibration:{atoms:water,method:'rhf',basisSet:'6-31g',task:'optfreq'}});
      });
    }finally{w.terminate();URL.revokeObjectURL(url)}
  },{source,water});
  assert.equal(vibration.derivatives,'aether-core-analytic');
  assert.equal(vibration.converged,true);
  assert.ok(Math.abs(vibration.energy+75.9853591764)<2e-9);
  assert.equal(vibration.frequencies.length,3);
  assert.ok(vibration.frequencies.every(x=>x>0));
  console.log('CSP, FP64 worker parity, cache reuse and analytic vibrations passed');
 }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
