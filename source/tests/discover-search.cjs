// Static checks need only Node. --browser exercises the same files with every
// request intercepted locally, including the analytics and country endpoints.
'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const {createHash}=require('node:crypto');
const root=path.resolve(__dirname,'..'),site=path.join(root,'dist','pages');
const {owner,repo,ga4Report}=require('../tools/site.json');
const {tag:releaseTag}=require('../tools/agent-release.json');
const base='https://'+owner.toLowerCase()+'.github.io/'+repo+'/';
const read=name=>fs.readFileSync(path.join(site,name),'utf8');

async function staticChecks(){
  const {languages,messages}=await import('../tools/site-locales.mjs');
  const codes=Object.keys(languages);
  const variants=Object.fromEntries(codes.map(code=>[({zh:'zh-Hans','zh-TW':'zh-Hant'})[code]||code,base+code+'.html']));
  variants['x-default']=base;
  const titles=new Set(),descriptions=new Set();
  const stamp=createHash('sha256').update(read('aether-site.js')).digest('hex').slice(0,12);
  const assets='https://github.com/'+owner+'/'+repo+'/releases/download/'+releaseTag+'/';
  assert.ok(read('aether-site.js').includes("const downloadRoot='"+assets+"'"));
  assert.equal(read('index.html'),read('home.html'));
  const listed=[...read('sitemap.xml').matchAll(/<loc>(.*?)<\/loc>/g)].map(m=>m[1]);
  assert.deepEqual(listed.sort(),[...Object.values(variants),base+'for-ai.html',base+'how-to-make-aether-package.html'].sort());
  assert.ok(read('for-ai.html').includes('<link rel="canonical" href="'+base+'for-ai.html">'));
  const run=base+'Aether.html?lang=en#run=H2/rhf:sto-3g';
  const install=JSON.parse(read('INSTALL.json'));
  assert.ok(read('aether-ai.txt').includes('## Start a calculation from chat'));
  assert.equal(install.browserFallback.url,run);
  assert.equal(install.offlineKit.url,base+'Aether-AI.zip');
  assert.ok(read('for-ai.html').includes('id="run-browser-h2" href="'+run+'"'));
  for(const name of ['for-ai.html','llms.txt','AI_QUICKSTART.md','aether-ai.txt','TROUBLESHOOTING.json']){
    const guide=read(name);
    assert.ok(guide.includes(run)&&guide.includes('EAI_AGAIN')&&guide.includes(install.offlineKit.url),name);
    if(guide.includes('git clone'))assert.ok(guide.indexOf(run)<guide.indexOf('git clone'),name);
  }
  for(const entry of ['',...codes]){
    const name=entry?entry+'.html':'index.html',url=entry?base+name:base;
    const source=read(name),code=entry||'en';
    const initial=source.slice(0,source.indexOf('</main>'));
    assert.ok(Buffer.byteLength(initial)<64*1024,'Keep meaningful content before payloads');
    assert.ok(initial.includes('<link rel="canonical" href="'+url+'">'));
    assert.equal((initial.match(/rel="canonical"/g)||[]).length,1);
    const alternates=Object.fromEntries([...initial.matchAll(/<link rel="alternate" hreflang="([^"]+)" href="([^"]+)">/g)].map(m=>m.slice(1,3)));
    assert.deepEqual(alternates,variants);
    const app=JSON.parse(initial.match(/<script type="application\/ld\+json">([^<]+)<\/script>/)[1]);
    assert.equal(app['@type'],'SoftwareApplication');
    assert.equal(app.url,url);
    assert.ok(initial.includes('<html lang="'+app.inLanguage+'" dir="'+(code==='ar'?'rtl':'ltr')+'"'));
    if(entry)assert.equal(variants[app.inLanguage],app.url);
    assert.ok(initial.includes('<meta property="og:url" content="'+url+'">'));
    assert.ok(initial.includes('<meta property="og:image" content="'+base+'aether-share.png">'));
    assert.ok(initial.includes('<meta name="description" content="'+app.description+'">'));
    assert.equal(app.description,'Aether · '+messages[code].headline);
    assert.equal(initial.match(/<title>([^<]*)<\/title>/)?.[1],'Aether');
    assert.ok(initial.includes('data-i="headline">'+messages[code].headline));
    const intro=initial.match(/<section class="intro">([\s\S]*?)<\/section>/)[1];
    assert.match(intro, /id="orbital"/);
    assert.deepEqual([...intro.matchAll(/<(?:a|button)\b[^>]*\bid="([^"]+)"/g)].map(m=>m[1]),['openWeb','homeAskAI']);
    assert.equal(intro.match(/<button\b/g)?.length,1);
    assert.doesNotMatch(intro, /NEO|LiH|LiD|source\/paper/);
    assert.doesNotMatch(initial, /pairEvidence|reproducePair|tree\/main\/source\/paper/);
    assert.doesNotMatch(initial,/id="shareOpen"|class="siteSummary"|data-i="overviewLead"|data-i="overviewTitle"/);
    assert.match(initial,/<footer class="siteFooter"><bdi>Aether [^<]+<\/bdi>/);
    if(code==='en')assert.equal(messages.en.headline,'Open-source quantum chemistry software');
    if(code==='ja')assert.equal(messages.ja.headline,'オープンソース量子化学計算ソフトウェア');
    assert.ok(messages[code].dl.trim()&&messages[code].dl!=='DL',code);
    if(code==='en')assert.equal(messages[code].dl,'Download');
    assert.equal((initial.match(/download aria-disabled="true"><span dir="ltr" translate="no">DL<\/span>/g)||[]).length,3,code);
    assert.ok(initial.includes('href="'+assets+'SHA256SUMS"'),code);
    for(const to of ['llms.txt','for-ai.html','AI_QUICKSTART.md',...codes.map(c=>c+'.html')]){
      assert.equal(initial.includes('<a href="./'+to+'"'),to==='for-ai.html');
      if(['llms.txt','for-ai.html'].includes(to))assert.ok(initial.includes('href="./'+to+'"'));
      assert.ok(read(to).length);
    }
    if(entry){
      assert.ok(source.includes('src="./aether-site.js?v='+stamp+'"'));
      assert.ok(source.includes('href="./Aether.html?lang='+entry+'"'));
      titles.add(initial.match(/<title>([^<]+)<\/title>/)[1]);
      descriptions.add(app.description);
    }
  }
  assert.deepEqual([...titles],['Aether']);
  assert.equal(descriptions.size,codes.length);
  console.log('Static content, locale links, social metadata, structured data and sitemap verified for',codes.length,'languages.');
}

async function browserChecks(){
  const {chromium}=require('playwright');
  const browser=await chromium.launch({channel:'chrome',headless:true,args:['--disable-background-networking']});
  try{
    for(const javaScriptEnabled of [false,true]){
      const context=await browser.newContext({locale:'de-DE',javaScriptEnabled,reducedMotion:'reduce'});
      const p=await context.newPage(),errors=[],views=[];
      p.on('pageerror',e=>errors.push(e.message));
      await context.route('**/*',route=>{
        const url=route.request().url();
        const headers={'Access-Control-Allow-Origin':'*'};
        if(url===ga4Report){
          views.push(route.request().postData());
          return route.fulfill({headers,json:{status:'ok'}});
        }
        if(url==='https://get.geojs.io/v1/ip/country')return route.fulfill({headers,body:'DE'});
        if(!url.startsWith(base))return route.abort();
        const file=new URL(url).pathname.slice(new URL(base).pathname.length)||'index.html';
        if(!/^[\w.-]+$/.test(file)||!fs.existsSync(path.join(site,file)))return route.abort();
        return route.fulfill({path:path.join(site,file)});
      });
      await p.goto(base+'ja.html');
      assert.equal(await p.getAttribute('html','lang'),'ja');
      assert.equal(await p.title(),'Aether');
      assert.equal(await p.locator('.siteSummary,#shareOpen').count(),0);
      assert.deepEqual(await p.locator('.siteFooter a').evaluateAll(as=>as.map(a=>a.getAttribute('href'))),
        ['./for-ai.html','#license','#paper','https://github.com/acdac318/Aether/blob/main/docs/privacy.md']);
      assert.equal(await p.locator('.intro p').first().innerText(),'オープンソース量子化学計算ソフトウェア');
      assert.match(await p.getAttribute('#openWeb','href'),/Aether\.html\?lang=ja/);
      if(javaScriptEnabled){
        await p.waitForLoadState('networkidle');
        if(ga4Report)assert.deepEqual(views,['aether-public-page-v2:DE']);
        await p.click('#navFeatures');
        await p.waitForSelector('#features h1');
        // Simulate reader view by removing the entire author CSS from an isolated copy.
        const sizes=await p.locator('.ovBrands').evaluate(root=>{
          const f=document.createElement('iframe');
          document.body.append(f);
          f.contentDocument.body.append(root.cloneNode(true));
          const result=Array.from(f.contentDocument.querySelectorAll('svg'),node=>[
            node.getBoundingClientRect().width,node.getBoundingClientRect().height]);
          f.remove();
          return result;
        });
        assert.deepEqual(sizes,Array(4).fill([16,16]));
        await p.selectOption('#lang','ar');
        assert.equal(p.url(),base+'ar.html#features');
        assert.equal(await p.getAttribute('html','dir'),'rtl');
        assert.equal(await p.getAttribute('link[rel=canonical]','href'),base+'ar.html');
        assert.equal(JSON.parse(await p.locator('script[type="application/ld+json"]').textContent()).inLanguage,'ar');
        await p.evaluate(()=>localStorage.setItem('aether.ga4.choice','deny'));
        await p.goto(base+'fr.html#for-human');
        await p.waitForSelector('#illustrated .human');
        assert.equal(await p.inputValue('#lang'),'fr');
        await p.goto(base+'?lang=ko#for-ai');
        await p.waitForSelector('#prompt');
        assert.equal(await p.inputValue('#lang'),'ko');
        assert.equal(views.length,ga4Report?1:0);
        await p.goto(base+'?lang=ja#start');
        await p.locator('[data-mode=ai]').click();
        await p.evaluate(()=>Object.defineProperty(navigator,'clipboard',{configurable:true,value:{writeText:async text=>{window.copied=text}}}));
        const locales=require('../tools/start-locales.json');
        for(const [code,{prompt}] of Object.entries(locales)){
          await p.selectOption('#lang',code);
          await p.locator('#watch-ai [data-action=prompt]').click();
          assert.equal(await p.evaluate(()=>window.copied),prompt);
          await p.evaluate(()=>{window.copied=null;location.hash='home'});
          const quick=p.locator('#homeAskAI');
          await quick.click();
          assert.equal(await p.evaluate(()=>window.copied),prompt);
          assert.equal(await p.locator('#homeAskLabel').innerText(),locales[code].promptDone);
          await p.evaluate(()=>{location.hash='start'});
          for(const tag of [base,base+'for-ai.html','HOMO','SCF','PNG','SVG'])assert.ok(prompt.includes(tag),code+' '+tag);
          assert.equal(await p.title(),'Aether');
        }
      }else{
        assert.ok(await p.isVisible('#openWeb'));
        assert.equal(views.length,0);
      }
      assert.deepEqual(errors,[]);
      await context.close();
    }
    console.log('Script-free page, pinned routes, deep links, RTL switching and mocked privacy controls verified.');
  }finally{await browser.close()}
}
staticChecks().then(()=>process.argv.includes('--browser')?browserChecks():null)
  .catch(e=>{console.error(e.stack.slice(0,800));process.exitCode=1});
