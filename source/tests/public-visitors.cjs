'use strict';
const {chromium}=require('playwright');
const fs=require('node:fs'),assert=require('node:assert/strict');
(async()=>{
  const {publicVisitorMarkup,publicVisitorCSS,publicVisitorJS}=await import('../tools/public-visitors.mjs');
  const locales=['en','ja','ko','zh','zh-TW','ar','hi','de','fr','es'];
  const site=fs.readFileSync('tools/site.css','utf8');
  const browser=await chromium.launch({channel:'chrome',headless:true,args:['--disable-background-networking','--no-first-run']});
  try{
    const p=await browser.newPage({viewport:{width:1280,height:1050}});
    p.setDefaultTimeout(3000);
    const errors=[];
    p.on('pageerror',e=>errors.push(e.message));p.on('request',r=>errors.push(r.url()));
    await p.route('**/*',route=>route.abort());
    await p.setContent('<!doctype html><html><head><meta charset="utf-8"><style>'+site+publicVisitorCSS+'</style></head><body><main><div class="front">'+publicVisitorMarkup+'</div></main><script>const lang=document.createElement("select");for(const code of '+JSON.stringify(locales)+')lang.add(new Option(code,code));\n'+publicVisitorJS+'</script></body></html>');
    const panel=p.locator('#publicVisitors'),center=panel.locator('.pvCenter strong');
    const show=data=>p.evaluate(d=>showPublicVisitors(d),data);
    assert.equal(await panel.isVisible(),false);
    for(const invalid of [null,{}, {total:2,countries:[{country:'JP',count:3}]}, {total:5,countries:[{country:'US',count:1},{country:'US',count:1}]}])assert.equal(await show(invalid),false);
    assert.equal(await panel.isVisible(),false);
    assert.equal(await show({total:0,countries:[]}),true);
    assert.equal(await center.innerText(),'0');
    assert.equal(await panel.locator('.pvList button').count(),0);
    assert.equal(await show({total:3,countries:[{country:'JP',count:3}]}),true);
    assert.equal(await panel.locator('.pvList button').count(),1);
    assert.equal(await panel.locator('.pvDonut').evaluate(d=>getComputedStyle(d).backgroundColor),'rgb(140, 92, 229)');
    const countries='JP US FR BR DE KR GB CN IN AU XX'.split(' ').map((country,i)=>({country,count:11-i}));
    assert.equal(await show({total:82,countries}),true);
    assert.equal(await panel.locator('.pvList button').count(),10);
    assert.equal(await panel.locator('.pvList button:last-child bdi').last().innerText(),'19');
    assert.equal(await panel.locator('[data-pv-value]').count(),10);
    assert.equal(await center.innerText(),'82');
    assert.match(await panel.locator('.pvDonut').evaluate(d=>getComputedStyle(d).backgroundImage),/^conic-gradient/);
    assert.equal(await panel.locator('[data-country=JP]').getAttribute('data-pv-value'),'11');
    const fill=code=>panel.locator('[data-country='+code+']').evaluate(el=>getComputedStyle(el).fill);
    assert.notEqual(await fill('JP'),await fill('US'));
    assert.notEqual(await fill('US'),await fill('CA'));
    await panel.locator('[data-region=other]').focus();
    assert.equal(await panel.locator('.pvMap .pvFocus').getAttribute('data-country'),'AU');
    await panel.locator('[data-region=JP]').focus();
    assert.equal(await panel.locator('.pvMap .pvFocus').getAttribute('data-country'),'JP');
    for(const width of [1280,820,375,320]){
      await p.setViewportSize({width,height:1080});
      for(const code of locales){
        await p.evaluate(c=>{
          document.documentElement.lang=lang.value=c;
          document.documentElement.dir=c==='ar'?'rtl':'ltr';
          document.documentElement.dataset.theme=c==='ja'&&innerWidth<500?'dark':'light';
          lang.dispatchEvent(new Event('change'));
        },code);
        assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true,width+' '+code);
        assert.equal(await panel.locator('time').innerText(),'2026/12/20');
        if(code==='ja'){
          const visible=await panel.innerText();
          assert.match(visible,/計測開始日：2026\/12\/20/);
          assert.equal(visible.match(/総アクセス数/g)?.length,1);
          assert.doesNotMatch(visible,/上位9|Natural Earth|取得日時|不明|VPN/);
          assert.equal(await panel.locator('[data-region=JP] span').innerText(),'日本');
          if(process.argv.includes('--screenshots'))await panel.screenshot({path:'work/public-visitors-test-'+width+'.png'});
        }
      }
    }
    assert.equal(await show({total:2,countries:[]}),true);
    assert.equal(await panel.locator('[data-pv-value]').count(),0);
    assert.equal(await panel.locator('[data-region=other] bdi').innerText(),'2');
    assert.equal(await show({total:-5,countries:[]}),false);
    assert.equal(await center.innerText(),'2');
    assert.deepEqual(errors,[]);
    console.log('Home visitor summary · 10 locales, 4 widths, 2 themes, view totals and country map OK');
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
