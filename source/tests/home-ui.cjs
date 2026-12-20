'use strict';
const {chromium}=require('playwright'),assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),{pathToFileURL}=require('node:url');
(async()=>{
  const b=await chromium.launch({channel:'chrome',headless:true,args:['--disable-background-networking','--no-first-run']});
  const p=await b.newPage({locale:'en-US',viewport:{width:1420,height:920},colorScheme:'light'});
  await p.context().route(/^https?:/,r=>r.abort());
  p.setDefaultTimeout(6000);
  const errors=[];p.on('pageerror',e=>errors.push(e.stack));
  const dir=path.resolve(process.argv[2]||'docs');
  const file=name=>pathToFileURL(path.join(dir,name)).href;
  const checkWidth=()=>p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth);
  const checkFont=async selector=>{
    const font=await p.locator(selector).first().evaluate(async el=>{
      await document.fonts.ready;
      const family=getComputedStyle(el).fontFamily;
      return {family,ready:Array.from(document.fonts).some(f=>f.family.includes('Google Sans')&&f.status==='loaded')};
    });
    assert.match(font.family,/^["']?Google Sans/);assert.ok(font.ready);
  };
  try{
    await p.goto(file('how-to-make-aether-package.html'));
    assert.equal(await p.locator('.hero > svg').evaluate(el=>getComputedStyle(el).animationName),'floatPC');
    await checkFont('h1');await checkFont('#copyPrompt');
    assert.equal(await p.textContent('#copyPrompt [data-t]'),'Copy Prompt');
    await p.waitForTimeout(800);await p.screenshot({path:'work/guide-floating.png'});
    await p.emulateMedia({reducedMotion:'reduce'});
    assert.equal(await p.locator('.hero > svg').evaluate(el=>getComputedStyle(el).animationName),'none');
    await p.click('.brand');await p.waitForSelector('#openWeb');
    assert.equal(p.url(),file('home.html'));
    await checkFont('h1');
    assert.equal(await p.locator('.intro figure button,.intro figcaption,.intro [data-state]').count(),0);
    assert.doesNotMatch(await p.innerText('body'),/Orbital sketch|σg|σu/);
    const orbital=p.locator('canvas#orbital');
    const moving=()=>orbital.evaluate(el=>el.hasAttribute('data-dragging')||el.hasAttribute('data-returning'));
    const frozen=await orbital.screenshot();
    assert.ok(frozen.length>6500);
    await orbital.click();
    assert.equal(await moving(),false);
    await p.waitForTimeout(250);
    assert.ok(frozen.equals(await orbital.screenshot()),'reduced motion should hold still');
    await p.emulateMedia({reducedMotion:'no-preference'});
    await p.waitForTimeout(620);
    assert.ok(!frozen.equals(await orbital.screenshot()),'orbital motion');
    await p.screenshot({path:'work/home.png'});
    await orbital.hover();
    await p.mouse.down();
    assert.equal(await moving(),true,'respond before release');
    const pos=await orbital.boundingBox();
    await p.mouse.move(pos.x+pos.width*.84,pos.y+pos.height*.3,{steps:4});
    await p.mouse.up();
    assert.equal(await orbital.evaluate(el=>getComputedStyle(el).transform),'none','no CSS warp');
    assert.equal(await moving(),true,'returns after release');
    await p.waitForSelector('#orbital:not([data-returning]):not([data-dragging])');
    for(const key of ['Enter','Space','ArrowLeft','ArrowUp']){
      await orbital.press(key);
      assert.equal(await moving(),true);
      await p.emulateMedia({reducedMotion:'reduce'});
      await p.waitForSelector('#orbital[role="img"]:not([data-returning])');
      await p.emulateMedia({reducedMotion:'no-preference'});
      await p.waitForSelector('#orbital[role="button"]');
    }
    const touch=await b.newPage({viewport:{width:390,height:840},hasTouch:true});
    await touch.goto(file('home.html'));
    const tc=await touch.locator('#orbital').boundingBox();
    await touch.touchscreen.tap(tc.x+tc.width*.74,tc.y+tc.height*.55);
    assert.equal(await touch.locator('#orbital').evaluate(el=>el.hasAttribute('data-returning')),true);
    await touch.close();
    await p.emulateMedia({reducedMotion:'reduce'});
    assert.equal(await p.locator('.platform').count(),3);
    const targets=[];
    const pages=fs.existsSync(path.join(dir,'site.webmanifest'));
    const platformFiles=pages?
      {windows:['Research-Windows','Windows'],mac:['Research-Mac','Mac'],linux:['Research-Linux','Desktop-Linux']}:
      {windows:['Windows-Complete-x64','Windows-x64'],mac:['Mac-Apple-Silicon','Mac-Intel'],linux:['Desktop-Linux']};
    for(const [id,list] of Object.entries(platformFiles)){
      const row=p.locator('[data-os="'+id+'"]');
      for(const os of list){
        if(list.length>1)await row.locator('select').selectOption(os);
        if(pages){
          // A Pages preview opened locally must not link to a nonexistent local ZIP.
          const a=row.locator('a');
          if(await a.getAttribute('aria-disabled')==='true')assert.equal(await a.getAttribute('href'),null);
          else assert.ok((await a.getAttribute('href')).endsWith('/Aether-'+os+'.zip'));
          targets.push(os);
          continue;
        }
        const file=new URL(await row.locator('a').evaluate(el=>el.href));
        assert.ok(file.pathname.endsWith('/Aether-'+os+'.zip'));
        if(fs.existsSync('release/Aether-Windows-Complete-x64.zip'))assert.ok(fs.existsSync(file),file.href);
        targets.push(os);
      }
    }
    assert.equal(targets.length,pages?6:5);
    assert.ok(await p.locator('#manualTitle').isVisible());
    await p.click('#how a[href="#for-human"]');
    assert.ok(await p.isVisible('#for-human'));
    assert.ok(await p.locator('.human svg,.human .ovModel canvas').count()>=15);
    const ring=p.locator('.human .hu-ring .hu-dyson');
    assert.equal(await ring.count(),1);
    assert.match(await ring.getAttribute('aria-label'),/Dyson/);
    assert.equal(await ring.locator('canvas').count(),1);
    assert.equal(await ring.evaluate(el=>getComputedStyle(el).backgroundColor),'rgba(0, 0, 0, 0)');
    assert.equal(await p.locator('.human .hu-modes canvas').count(),3);
    assert.equal(await p.locator('.human .hu-tools > div').count(),10);
    assert.ok((await p.locator('.human [data-app]').first().evaluate(a=>a.href)).includes('#tutorial=water&lang='));
    await p.screenshot({path:'work/for-human.png',fullPage:true});
    await p.click('#for-human .back');
    assert.equal(await p.locator('#how a').count(),2);
    await p.evaluate(()=>{location.hash='#for-ai'});
    await p.waitForSelector('#for-ai');
    assert.ok((await p.locator('#lessons section').count())>=6);
    const count=await p.locator('.record').count();
    assert.ok(count>75);
    await p.screenshot({path:'work/for-ai.png'});
    await p.locator('#toIndex').click();
    await p.fill('#search','aether_calculate');
    assert.ok(await p.locator('.record:visible').count()>0);
    await p.locator('.record:visible summary').first().click();
    await p.screenshot({path:'work/reference.png'});
    await p.fill('#search','nonexistent-no-such-example');
    assert.ok(await p.isVisible('#nothing'));
    await p.fill('#search','');
    for(const group of await p.locator('#topic option').evaluateAll(nodes=>nodes.map(n=>n.value))){
      await p.selectOption('#topic',group);
      const n=await p.locator('.record:visible').count();assert.ok(n>0&&n<=count);
    }
    await p.selectOption('#topic','');
    const [txt]=await Promise.all([p.waitForEvent('download'),p.click('#full')]);
    assert.equal(txt.suggestedFilename(),'aether-ai.txt');
    const manual=fs.readFileSync(await txt.path(),'utf8');
    assert.ok(manual.includes('aether_calculate')&&manual.includes('aether.plan.v1'));
    assert.ok(manual.includes('H2')&&manual.length>120000);
    for(const area of ['database','problems','packages']){
      await p.goto(file('home.html')+'?lang=ja#'+area);
      const list=p.locator('#'+area+' .entry');
      assert.ok(await list.count()>0);
      if(area==='database'){
        assert.equal(await p.locator('#database select,#database .dbFacets,#database .dbFolders').count(),0);
        assert.equal(await list.count(),3);
        assert.equal(await list.locator('summary canvas').count(),3);
        assert.equal(await list.first().locator('strong').innerText(),'H₂');
        assert.match(await list.first().locator('summary').innerText(),/水素/);
        await p.fill('#database input[type=search]','H2 MP2 0.74 6-31g');
        assert.equal(await list.count(),1);await list.first().locator('summary').click();
        await list.first().locator('pre').waitFor();assert.match(await list.first().innerText(),/PySCF/);
      }else if(area==='problems'){
        await list.first().locator('summary').click();
        assert.match(await list.first().locator('a[href^="https://doi.org/"]').getAttribute('href'),/^https:\/\/doi.org\/10\./);
      }else assert.equal(await list.count(),3);
      await p.screenshot({path:'work/'+area+'-ja.png'});
    }
    await p.setViewportSize({width:375,height:812});
    for(const code of ['en','de','fr','es','ko','zh','zh-TW','hi','ar','ja']){
      await p.selectOption('#lang',code);
      assert.equal(await p.getAttribute('html','lang'),code);
      assert.equal(await p.getAttribute('html','dir'),code==='ar'?'rtl':'ltr');
      for(const hash of ['for-ai','for-human','paper','license','problems','database','packages','home']){
        await p.evaluate(key=>{location.hash=key},hash);
        await p.waitForSelector(hash==='home'?'#openWeb':'article:target');
        assert.ok(await checkWidth(),code+' '+hash);
        assert.doesNotMatch(await p.innerText('body'),/↗|undefined/);
        if(hash==='for-human')assert.ok(await p.locator('.human [data-guide]').isVisible());
        if(hash==='home'&&code==='ja')await p.screenshot({path:'work/home-ja-mobile.png',fullPage:true});
      }
      await p.click('#guide');await p.waitForSelector('#copyPrompt');
      assert.equal(await p.getAttribute('html','lang'),code);
      await p.click('.catalogLink');await p.waitForSelector('#packages:target');
      assert.equal(await p.getAttribute('html','lang'),code);
    }
    await p.goto(file('home.html')+'?lang=ja#extensions');await p.waitForSelector('#copyPrompt');
    assert.equal(await p.getAttribute('html','lang'),'ja');
    await p.click('.brand');await p.waitForSelector('#openWeb');
    const target=await p.locator('.intro [data-app]').evaluate(el=>el.href);
    assert.ok(fs.existsSync(new URL(target)));
    await p.goto(target);await p.waitForFunction(()=>globalThis.QuantumStudy?.jobFor&&state.m&&!state.busy);
    await p.setViewportSize({width:1420,height:920});
    await p.screenshot({path:'work/workspace12.png'});
    await checkFont('#aetherHome');
    const sameTab=await p.getAttribute('#aetherHome','target')!=='_blank';
    const home=sameTab?p:(await Promise.all([p.waitForEvent('popup'),p.click('#aetherHome')]))[0];
    if(sameTab)await p.click('#aetherHome');
    home.setDefaultTimeout(7000);home.on('pageerror',e=>errors.push(e.message));
    await home.waitForSelector('#openWeb');await home.click('#guide');await home.waitForSelector('#copyPrompt');
    await home.click('.brand');await home.waitForSelector('#openWeb');
    await home.click('a[href="#for-human"]');
    await home.selectOption('#lang','ko');await home.click('.human [data-guide]');
    await home.waitForSelector('#language');assert.equal(await home.getAttribute('html','lang'),'ko');
    await home.close();
    assert.deepEqual(errors,[]);console.log('Home, language, guide motion, platform links and workspace navigation passed');
  }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
