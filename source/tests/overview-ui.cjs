// Local end-to-end navigation. No agent account, notebook upload or remote calls.
const {chromium}=require('playwright'),fs=require('node:fs'),assert=require('node:assert/strict');
const {pathToFileURL}=require('node:url'),{resolve}=require('node:path');
const home=pathToFileURL(resolve(process.argv[2]||'docs/home.html')).href;
(async()=>{
 const browser=await chromium.launch({channel:'chrome',headless:true,args:['--disable-background-networking','--no-first-run']});
 try{
  for(const mobile of [false,true]){
   const page=await browser.newPage({viewport:mobile?{width:375,height:825}:{width:1380,height:940},isMobile:mobile,hasTouch:mobile,colorScheme:'light',reducedMotion:'reduce',locale:'ja-JP'});
   await page.context().route(/^https?:/,r=>r.abort());
   page.setDefaultTimeout(8000);
   const errors=[];
   page.on('pageerror',e=>{errors.push(e.message);console.log(e.message)});
   page.on('console',m=>{if(m.type()==='error')console.log(m.text().slice(0,120))});
   const click=s=>mobile?page.tap(s):page.click(s);
   const shot=name=>page.screenshot({path:'work/ov-'+name+(mobile?'-narrow':'')+'.png'});
   const fit=async()=>assert.ok(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1));
   await page.goto(home+'?lang=ja');
   await click('#navFeatures');await fit();await shot('index');
   assert.equal(await page.locator('.ovBrand').innerText(),'Aether');
   assert.equal(await page.locator('.ovBrand svg #ovLogoA').count(),1);
   assert.equal(await page.locator('.ovBrands svg').count(),4);
   assert.equal(await page.locator('.ovBrands img').count(),0);
   const muse=page.locator('.ovBrands svg').last();
   assert.equal(await muse.getAttribute('width'),'1em');
   assert.equal(await muse.getAttribute('height'),'1em');
   assert.equal(await muse.locator('path').getAttribute('stroke'),'currentColor');
   const ink=await muse.evaluate(el=>getComputedStyle(el).color);
   await page.emulateMedia({colorScheme:'dark'});
   await page.waitForSelector('html[data-theme="dark"]');
   await page.waitForFunction(ink=>getComputedStyle(document.querySelector('.ovBrands svg')).color!==ink,ink);
   await page.emulateMedia({colorScheme:'light'});
   for(const name of ['ChatGPT','Claude','Muse','Grok'])assert.ok((await page.locator('.ovBrands').innerText()).includes(name));
   assert.equal(await page.locator('.ovMachine svg [stroke],.ovMachine svg line,.ovMachine svg polyline').count(),0);
   assert.equal(await page.locator('.ovMachine > svg').count(),1);
   assert.equal(await page.locator('.ovArt').count(),0);
   for(const id of ['ai','quantum','photo','nuclei','solid']){
     await click('[data-jump='+id+']');
     await page.evaluate(()=>document.fonts.ready);
     if(!['ai','quantum'].includes(id)){
       await page.waitForFunction(id=>{
         const c=document.querySelector('#ov-'+id+' .ovVisual canvas');
         if(!c||c.width<5)return false;
         const probe=document.createElement('canvas');
         probe.width=probe.height=40;
         const ctx=probe.getContext('2d');ctx.drawImage(c,0,0,40,40);
         return ctx.getImageData(0,0,40,40).data.some((v,i)=>i%4===3&&v>0);
       },id);
     }
     await fit();await shot(id);
     if(id==='quantum'){
       assert.equal(await page.locator('#ov-quantum details').count(),0);
       assert.equal(await page.locator('#ov-quantum .ovCircuit').count(),0);
       continue;
     }
     if(id!=='ai')await page.locator('#ov-'+id+' .ovVisual canvas').first().waitFor();
     if(id==='photo'||id==='solid'){
       const bars=page.locator('#ov-'+id+' .ovChart b');
       await bars.first().waitFor();
       assert.deepEqual(await bars.allInnerTexts(),id==='photo'?['8.78','462.48','419.93']:['99.38%','>99.99%']);
     }
     await click('#ov-'+id+' .ovCompare summary');
     if(id==='ai'){
       const graph=page.locator('#ov-ai .ovCompare .ovMap');
       await graph.waitFor();
       assert.equal(await graph.locator('svg').count(),4);
       assert.equal(await graph.locator('.ovStudy').innerText(),'Aether');
       assert.doesNotMatch(await graph.innerText(),/Codex|PySCF|Periodic NEO/);
       await graph.evaluate(g=>g.scrollIntoView({block:'center'}));
       await shot('architecture');
     }
     if(id==='ai')assert.deepEqual(await page.locator('#ov-ai .ovChart b').allInnerTexts(),['150','254','293']);
     else {
       const rows=page.locator('#ov-'+id+' .ovNumbers tbody tr');
       assert.equal(await rows.count(),id==='photo'?5:3);
       if(id==='solid')assert.deepEqual(await rows.last().locator('td').allInnerTexts(),['0.13368','0.10300']);
     }
   }
   for(const topic of ['assqd','mobius','kernel','water','photo','diamond']){
     await click('#features [href="#topic-'+topic+'"]');
     const target=page.locator('#topic-'+topic);
     await page.waitForURL(new RegExp('#topic-'+topic+'$'));
     await target.waitFor({state:'visible'});
     await page.waitForFunction(()=>document.querySelector('#for-human.topicActive'));
     const pos=await target.boundingBox();
     assert(pos.y>=0&&pos.y<600,'anchor '+topic+' y='+pos.y);
     if(topic==='mobius')await shot('topic');
     await page.goBack();await page.waitForSelector('#features:target');
   }
   await click('#features [data-start-ai]');
   await page.waitForSelector('#start:target #watch-ai:not([hidden])');
   await page.goBack();await page.waitForSelector('#features:target');
   await click('#features .ovEnd [href="#start"]');await click('[data-mode='+(mobile?'mobile':'pc')+']');await fit();await shot('start');
   for(const id of ['pc','mobile','ai','desktop','colab']){
     await click('[data-mode='+id+']');
     const sel='video[data-clip='+id+']';
     await page.locator(sel).evaluate(async v=>{v.muted=true;await v.play()});
     await page.waitForFunction(sel=>document.querySelector(sel).currentTime>0.1,sel);
     assert.equal(await page.locator('video').evaluateAll(v=>v.filter(x=>!x.paused).length),1);
     await fit();
     if(id==='ai'||id==='colab')await shot(id+'-start');
     if(id==='ai'||id==='colab'){
       await page.evaluate(()=>Object.defineProperty(navigator,'clipboard',{configurable:true,value:{writeText:text=>{window.copied=text;return Promise.resolve()}}}));
       await click('[data-action='+(id==='ai'?'prompt':'cell')+']');
       const value=await page.evaluate(()=>window.copied);
       if(id==='ai')assert.match(value,/RHF\/STO-3G/);
       else{
        assert.match(value,/!pip install/);fs.writeFileSync('work/ov-colab.txt',value);
        const [download]=await Promise.all([page.waitForEvent('download'),click('[data-action=book]')]);
        assert.equal(download.suggestedFilename(),'Aether_Start.ipynb');
        assert.ok(fs.readFileSync('colab/Aether_Start.ipynb').equals(fs.readFileSync(await download.path())));
       }
     }
   }
   await page.goBack();await page.waitForSelector('#features:target');
   assert.ok(await page.locator('video').evaluateAll(v=>v.every(x=>x.paused)));
   for(const l of ['ko','zh','zh-TW','hi','ar','fr','de','es','en']){
     await page.selectOption('#lang',l);await fit();
   }
   await click('#features .back');await click('#navStart');await click('[data-mode=pc]');await fit();
   for(const code of ['ja','fr','de','hi','ar','es','ko','zh','zh-TW','en']){
     await page.selectOption('#lang',code);
     await page.locator('#watch-pc video').evaluate(async v=>{v.muted=true;await v.play()});
     await page.waitForFunction(l=>{
       const tr=document.querySelector('#watch-pc track');
       return tr.srclang===l&&tr.readyState===2&&tr.track.mode==='showing'&&tr.track.cues?.length>0;
     },code);
     await fit();
   }
   await click('#watch-pc [data-app]');await page.waitForURL(/#tutorial=water&lang=en/);
   await page.goBack();await page.waitForSelector('#start:target');
   await click('#start a[href*="tutorial=mobius"]');
   await page.waitForURL(/#tutorial=mobius&lang=en/);
   await page.waitForSelector('#tutorialIntro[open] #tutorialPractice');
   await click('#tutorialPractice');
   await page.locator('.tutorialTarget').first().waitFor();
   assert.deepEqual(errors,[]);
   console.log('Verified',mobile?'touch':'mouse','features, five clips, copy and download, back and both lessons.');
   await page.close();
  }
 }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
