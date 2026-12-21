// Offline Chrome test. Synthetic network timing, no requests reach the counter.
const fs=require('node:fs'), assert=require('node:assert/strict'), {chromium}=require('playwright');
const base='https://acdac318.github.io/Aether/';
// For a separate gh-pages checkout set AETHER_HOME_HTML to its index.html.
const current=fs.readFileSync(process.env.AETHER_HOME_HTML||'dist/pages/index.html','utf8');
const endpoint=current.match(/installVisitors\("([^"]+)","https:\/\/acdac318\.github\.io",true\)/)?.[1];
assert.ok(endpoint,'Expected the public Home build');
const prior=process.argv[2]?fs.readFileSync(process.argv[2],'utf8'):null;
const snapshot=(total)=>({status:'ok',total,countries:[{country:'JP',count:total-2}]});
const seed={...snapshot(108),endpoint,hour:Math.floor(Date.now()/3600000)};
const seeded=current.replace(/const visitorPreview=.*?;\n/,'const visitorPreview='+JSON.stringify(seed)+';\n');
const unseeded=current.replace(/const visitorPreview=.*?;\n/,'const visitorPreview=null;\n');
const delay=ms=>new Promise(done=>setTimeout(done,ms));
(async()=>{
 const b=await chromium.launch({channel:'chrome',headless:true,args:['--disable-background-networking','--no-first-run']});
 const measurements=[];
 try{
  const p=await b.newPage({viewport:{width:1280,height:850},locale:'en-US',reducedMotion:'reduce'});
  const errors=[];
  p.on('pageerror',e=>errors.push(e.message));
  await p.addInitScript(()=>{
    window.firstCount=null;
    const obs=new MutationObserver(()=>{
      const count=document.querySelector('#publicVisitors:not([hidden]) .pvCenter strong');
      if(!count||!count.textContent)return;
      const text=count.textContent;
      obs.disconnect();
      requestAnimationFrame(()=>window.firstCount={ms:Math.round(performance.now()),text});
    });
    obs.observe(document,{childList:true,subtree:true,attributes:true,attributeFilter:['hidden']});
  });
  let html,post=0,read=0,geo=0,readDelay=150,geoDelay=1000,postDelay=350;
  await p.route('**/*',async route=>{
    const req=route.request(),url=req.url();
    const headers={'Access-Control-Allow-Origin':'*'};
    if(url.startsWith(base)&&req.resourceType()==='document')return route.fulfill({contentType:'text/html',body:html});
    if(url==='https://get.geojs.io/v1/ip/country'){
      geo++;await delay(geoDelay);return route.fulfill({headers,body:'JP'});
    }
    if(url===endpoint+'?report=public'){
      read++;await delay(readDelay);return route.fulfill({headers,json:snapshot(110)});
    }
    if(url===endpoint){
      post++;assert.equal(req.method(),'POST');assert.equal(req.postData(),'aether-public-page-v2:JP');
      await delay(postDelay);return route.fulfill({headers,json:snapshot(111)});
    }
    return route.abort();
  });
  async function check(name,source,expectFirst,clear=true){
    html=source;post=read=geo=0;
    if(clear&&p.url().startsWith(base))await p.evaluate(()=>localStorage.clear());
    await p.goto(base);
    await p.waitForFunction(()=>window.firstCount!==null);
    const first=await p.evaluate(()=>window.firstCount);
    assert.equal(first.text,expectFirst,name);
    await p.waitForFunction(()=>document.querySelector('.pvCenter strong')?.textContent==='111'&&window.firstCount);
    await p.waitForLoadState('networkidle');
    const final=await p.locator('.pvCenter strong').textContent();
    assert.equal(final,'111');assert.equal(post,1);assert.equal(geo,1);
    assert.equal(await p.locator('[data-country=JP]').getAttribute('data-pv-value'),'109');
    const sample={name,firstMs:first.ms,firstTotal:first.text,final,read,post,geo};
    measurements.push(sample);console.log(JSON.stringify(sample));
    return sample;
  }
  if(prior)await check('previous',prior,'111');
  assert.equal((await check('cold',unseeded,'110')).read,1);
  assert.equal((await check('cached',unseeded,'111',false)).read,0);
  assert.equal((await check('build',seeded,'108')).read,0);
  geoDelay=320;postDelay=90;readDelay=700;
  assert.equal((await check('lateRead',unseeded,'111')).read,1);
  geoDelay=1000;postDelay=350;readDelay=150;
  const expired=seeded.replace(JSON.stringify(seed),JSON.stringify({...seed,hour:seed.hour-25}));
  assert.equal((await check('expired',expired,'110')).read,1);
  assert.deepEqual(errors,[]);
  if(process.argv[3])fs.writeFileSync(process.argv[3],JSON.stringify({networkFixtureMs:{geoDelay,postDelay,readDelay},measurements},null,2));
 }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
