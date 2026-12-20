const test=require('node:test'), assert=require('node:assert/strict'),vm=require('node:vm'),fs=require('node:fs');
test('public handler discloses only cumulative counters and preserves the existing store',()=>{
  let saved=JSON.stringify({total:82,started:'2026-12-19'}),locked=false;
  const ctx={
    PropertiesService:{getScriptProperties:()=>({
      getProperty:k=>k==='aether-site-views-v1'?saved:null,
      setProperty(k,v){assert(locked);assert.equal(k,'aether-site-views-v1');saved=v}
    })},
    LockService:{getScriptLock:()=>({tryLock(){locked=true;return true},releaseLock(){locked=false}})},
    ContentService:{MimeType:{JSON:'json'},createTextOutput:s=>({setMimeType:()=>JSON.parse(s)})}
  };
  vm.runInNewContext(fs.readFileSync('tools/visitors-ga4.gs','utf8'),ctx);
  for(const parameter of [{},{report:'views'},{report:'countries'}])assert.deepEqual(ctx.doGet({parameter}),{status:'private'});
  assert.deepEqual(ctx.doPost({postData:{contents:'123'}}),{status:'invalid'});
  assert.equal(JSON.parse(saved).total,82);
  for(let n=0;n<2;n++)assert.deepEqual(ctx.doPost({postData:{contents:'aether-public-page-v1'}}),{status:'ok'});
  assert.deepEqual(JSON.parse(saved),{total:84,started:'2026-12-19'});
  for(const code of ['JP','US','XX','JP','ZZ']){
    const post=ctx.doPost({postData:{contents:'aether-public-page-v2:'+code}});
    assert.equal(post.status,'ok');
    assert.deepEqual(post,ctx.doGet({parameter:{report:'public'}}));
  }
  for(const code of ['JP:secret','us','JP ','<b>','127.0.0.1']){
    assert.deepEqual(ctx.doPost({postData:{contents:'aether-public-page-v2:'+code}}),{status:'invalid'});
  }
  assert.deepEqual(JSON.parse(saved),{total:89,started:'2026-12-19',countries:{JP:2,US:1}});
  saved=JSON.stringify({...JSON.parse(saved),internal:'private'});
  const read=()=>ctx.doGet({parameter:{report:'public'}});
  assert.deepEqual(read(),{status:'ok',total:89,countries:[{country:'JP',count:2},{country:'US',count:1}]});
  assert.equal(JSON.parse(saved).total,89);
  saved=JSON.stringify({total:4,countries:{JP:5}});
  assert.deepEqual(read(),{status:'unavailable'});
  assert(!locked);
});
