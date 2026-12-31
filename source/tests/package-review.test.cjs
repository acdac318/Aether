'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const vm=require('node:vm'),fs=require('node:fs'),path=require('node:path');
const {once}=require('node:events');
const http=require('node:http');
const {createJobsServer}=require('../bridge/jobs.cjs');
const review={action:'package-review',url:'https://github.com/example/lab',language:'ja',digest:'1'.repeat(64)};

test('Only the reviewed digest is sent to an interactive installer. No command or consent from JSON.',async()=>{
  const calls=[],exports={};
  const env={AETHER_PACKAGE_PYTHON:path.resolve('python.exe'),AETHER_PACKAGES:path.resolve('registry.json'),GITHUB_TOKEN:'secret'};
  const file=require.resolve('../bridge/package-installer.cjs');
  const mock=name=>{
    if(name==='node:fs')return {statSync:()=>({isFile:()=>true})};
    if(name==='node:child_process')return {execFile:(exe,args,opts,done)=>{
      calls.push({exe,args,opts});
      done(null,JSON.stringify({registered:true,tested:true,manifestSHA256:review.digest}), '');
    }};
    return require(name);
  };
  vm.runInNewContext(fs.readFileSync(file,'utf8'),{module:exports,process:{env},__dirname:path.dirname(file),require:mock});
  const installer=exports.exports;
  for(const extra of [{url:'https://github.com@localhost/a/b'},{language:'anything'},{args:['--confirm']},{confirm:true},{digest:'bad'}])
    await assert.rejects(installer.review({...review,...extra}),/public GitHub/);
  assert.equal(calls.length,0);
  const pending=installer.review(review);
  await assert.rejects(installer.review(review),/active package/);
  assert.equal((await pending).registered,true);
  assert.equal(installer.busy(),false);
  assert.equal(calls.length,2);
  const {exe,args,opts}=calls[1];
  assert.equal(opts.shell,false);
  assert.equal(exe,env.AETHER_PACKAGE_PYTHON);
  assert.equal(opts.env.GITHUB_TOKEN,undefined);
  assert.equal(args.includes('--confirm'),false);
  assert.deepEqual([...args.slice(-7)],['github',review.url,'--desktop','--language','ja','--manifest',review.digest]);
});

test('Main method selector includes only verified packages with matching local metadata',async()=>{
  let group;
  const options={querySelector:()=>null,insertBefore:g=>{group=g}};
  const rows=[
    {name:'Angle',key:'angle@1',manifestSHA256:'verified',available:true},
    {name:'Mismatch',key:'wrong@1',manifestSHA256:'updated',available:true},
    {name:'Inactive',key:'off@1',manifestSHA256:'verified',available:false}
  ];
  const library=rows.map(({key})=>({key,digest:'verified'}));
  const database={transaction:()=>{
    const tx={objectStore:()=>({getAll:()=>({result:library})})};
    queueMicrotask(()=>tx.oncomplete());
    return tx;
  }};
  const ui={AetherPackages:{},packageResources:{},actions:{},panel:{addEventListener(){}},addEventListener(){},
    location:{hash:'',protocol:'http:',port:'4317'},TextEncoder,queueMicrotask,
    indexedDB:{open:()=>{const req={result:database};queueMicrotask(()=>req.onsuccess());return req}},
    document:{getElementById:id=>id==='method'?options:null,
      createElement:()=>({dataset:{},rows:[],append(row){this.rows.push(row)}})},
    Option:class {constructor(label,value){this.label=label;this.value=value}},
    studyAPI:{ready:()=>true,call:async op=>{assert.equal(op,'packageMethods');return rows}}
  };
  vm.runInNewContext(fs.readFileSync(require.resolve('../src/package-ui.js'),'utf8'),ui);
  await new Promise(resolve=>setImmediate(resolve));
  assert.equal(group.rows.length,1);
  assert.equal(group.rows[0].value,'package:angle@1');
});

test('Research requires a local UI request. Neither paired MCP nor a cross-site request opens an approval window.',async t=>{
  const bridge=require('../bridge/package-installer.cjs');
  let opens=0;
  t.mock.method(bridge,'review',async()=>({opened:++opens}));
  const {server,url}=createJobsServer('',{shutdown(){}});
  server.listen(0,'127.0.0.1');
  await once(server,'listening');
  t.after(()=>server.close());
  const previous=process.env.AETHER_PACKAGES;
  process.env.AETHER_PACKAGES=path.resolve('fixture-only.json');
  t.after(()=>{if(previous===undefined)delete process.env.AETHER_PACKAGES;else process.env.AETHER_PACKAGES=previous});
  const payload=JSON.stringify(review);
  const request=extra=>new Promise((resolve,reject)=>{
    const req=http.request({host:'127.0.0.1',port:server.address().port,path:'/api/jobs',method:'POST',
      headers:{host:'127.0.0.1:4317',origin:'http://127.0.0.1:4317','content-type':'application/json',
        'content-length':Buffer.byteLength(payload),'x-aether-session':url.split('=')[1],...extra}},
      res=>{res.resume();res.on('end',()=>resolve(res.statusCode))});
    req.on('error',reject);
    req.end(payload);
  });
  assert.equal(await request({'sec-fetch-site':'cross-site'}),403);
  assert.equal(await request({'sec-fetch-site':'same-origin','x-aether-session':'invalid'}),403);
  assert.equal(await request({'x-aether-import':'study'}),400);
  assert.equal(await request({'sec-fetch-site':'same-origin','x-aether-import':'study'}),400);
  assert.equal(opens,0);
  assert.equal(await request({'sec-fetch-site':'same-origin'}),200);
  assert.equal(opens,1);
});
