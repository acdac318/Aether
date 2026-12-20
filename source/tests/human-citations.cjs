'use strict';
// node tests/human-citations.cjs (requires Playwright Chromium)
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const {chromium} = require('playwright');
const papers = require('../tools/tutorial-papers.json');
const locales = require('../tools/human-locales.json');
const tools = path.join(__dirname, '../tools');
(async function(){
  const {humanGuide,humanCSS,waterModes} = await import('../tools/human-guide.mjs');
  const {humanRing} = await import('../tools/human-ring.mjs');
  const executablePath = process.env.GUIDE_BROWSER || undefined;
  if(/brave/i.test(executablePath || '')) throw Error('Use the Chromium headless shell.');
  const browser = await chromium.launch({headless:true, executablePath,
    args:['--disable-background-networking','--disable-features=AutofillAiWalletPrivatePasses,AutofillAmbientAutofill']});
  try {
    const page = await browser.newPage({viewport:{width:360,height:760},reducedMotion:'reduce'});
    const errors = [];
    page.on('pageerror',err=>errors.push(String(err)));
    await page.route(/https?:\/\//,r=>r.abort());
    const read=file=>fs.readFileSync(path.join(tools,file),'utf8');
    await page.setContent('<style>'+read('site.css')+humanCSS+read('overview.css')+'</style><div id="illustrated"></div>');
    await page.addScriptTag({content:read('../src/model.js')+'\nconst siteWaterModes='+JSON.stringify(waterModes)+
      ',siteRing='+JSON.stringify(humanRing())+';\n'+read('site-models.js')});
    await page.evaluate(()=>{
      Object.defineProperty(navigator,'clipboard',{value:{async writeText(text){window.lastCopy=text}},configurable:true});
    });
    await page.addScriptTag({path:path.join(tools,'human-citations.js')});
    // Replacing the guide on language switch must not lose the event handler.
    for(const lang of Object.keys(locales)){
      const summary = await page.evaluate(async ({lang,guide})=>{
        document.documentElement.lang = lang;
        document.documentElement.dir = lang==='ar'?'rtl':'ltr';
        document.getElementById('illustrated').innerHTML = '<section class="human">'+guide+'</section>';
        installSiteModels();
        for(const [name,count] of [['strong',6],['tools',10]]){
          const strip=document.getElementById('hu-'+name);
          if(strip.children.length!==count||strip.scrollWidth<=strip.clientWidth||
             new Set([...strip.children].map(el=>el.offsetWidth)).size!==1)throw Error(lang+' '+name+' strip layout');
        }
        if(lang==='ja'&&/ましょう|小さな例で一つずつ試します/.test(guide))throw Error('Guide wording');
        const entries = {};
        for(const open of document.querySelectorAll('.hu-try')){
          const run = open.dataset.run || open.getAttribute('href').split('=')[1];
          if(run==='diamond'&&(!open.disabled||open.hasAttribute('href'))) throw Error('Desktop-only link');
          const id = 'topic-'+run;
          const heading = document.getElementById(id);
          const source = open.previousElementSibling;
          const copy = source.querySelector('.hu-copy');
          if(entries[run] || !heading?.textContent || open.getAttribute('aria-describedby')!==id ||
             document.querySelectorAll('#'+id).length!==1 || !copy.textContent) throw Error(id+' guide');
          window.lastCopy=null;
          copy.click();
          await Promise.resolve();
          if(copy.textContent!==copy.dataset.copied) throw Error(id+' feedback');
          entries[run] = {href:[...source.querySelectorAll('a')].map(a=>a.href),copy:window.lastCopy};
        }
        return {entries, overflow:document.documentElement.scrollWidth-window.innerWidth};
      },{lang,guide:humanGuide(lang)});
      assert.ok(summary.overflow<=1, lang+' mobile horizontal overflow '+summary.overflow);
      assert.deepEqual(Object.keys(summary.entries).sort(),Object.keys(papers).sort());
      for(const [id,[title,doi,repo,ja]] of Object.entries(papers)){
        const url = 'https://doi.org/'+doi;
        const href = [url,...(repo?['https://github.com/'+repo]:[])];
        const copy = (lang==='ja'&&ja?ja:title)+'\n'+url;
        assert.deepEqual(summary.entries[id],{href,copy},lang+' '+id);
      }
    }
    for(const [lang,width] of [['ja',1280],['ar',375]]){
      await page.setViewportSize({width,height:900});
      await page.evaluate(({lang,guide})=>{
        document.documentElement.lang=lang;
        document.documentElement.dir=lang==='ar'?'rtl':'ltr';
        document.getElementById('illustrated').innerHTML='<section class="human">'+guide+'</section>';
        installSiteModels();
      },{lang,guide:humanGuide(lang)});
      await page.click('[aria-controls="hu-strong"][data-shift="1"]');
      await page.waitForFunction(()=>Math.abs(document.getElementById('hu-strong').scrollLeft)>0);
      await page.evaluate(()=>document.getElementById('topic-mobius').scrollIntoView({block:'center'}));
      await page.waitForFunction(()=>document.querySelector('.hu-dyson canvas').width>300);
      const ring=page.locator('.hu-dyson');
      const box=await ring.boundingBox();
      assert.ok(box.x>=-1&&box.x+box.width<=width+1);
      // Read the rendered bitmap synchronously, before WebGL clears it.
      const pixels=()=>ring.evaluate(el=>{
        el.draw(0);
        const c=el.querySelector('canvas'),copy=document.createElement('canvas');
        copy.width=c.width;copy.height=c.height;
        const ctx=copy.getContext('2d');ctx.drawImage(c,0,0);
        return {corner:ctx.getImageData(0,0,1,1).data[3],image:copy.toDataURL()};
      });
      const before=await pixels();
      assert.equal(before.corner,0);
      await page.mouse.move(box.x+box.width/2,box.y+box.height/2);
      await page.mouse.down();
      await page.mouse.move(box.x+box.width/2+55,box.y+box.height/2+45,{steps:4});
      await page.mouse.up();
      assert.ok(before.image!==(await pixels()).image,'Drag changes the Dyson view');
    }
    const manual = await page.evaluate(async ()=>{
      Object.defineProperty(navigator,'clipboard',{value:null});
      document.execCommand = ()=>false;
      const source = document.querySelector('a[href$="tutorial=assqd"]').previousElementSibling;
      source.querySelector('button').click();
      const field = source.querySelector('textarea');
      return {focused:field===document.activeElement, selection:field.value.slice(field.selectionStart,field.selectionEnd)};
    });
    assert.deepEqual(manual,{focused:true,selection:papers.assqd[0]+'\nhttps://doi.org/'+papers.assqd[1]});
    assert.deepEqual(errors,[]);
    console.log(Object.keys(papers).length,'papers;',Object.keys(locales).length,'languages; horizontal guides, transparent Dyson rotation and manual copy OK');
  } finally {await browser.close()}
})().catch(err=>{console.error(err);process.exitCode=1});
