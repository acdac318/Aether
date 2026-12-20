'use strict';
const fs=require('node:fs'),path=require('node:path'),{pathToFileURL}=require('node:url');
const {execFileSync}=require('node:child_process'),assert=require('node:assert/strict');
const {createHash}=require('node:crypto');
const {chromium}=require('playwright');

const root=path.resolve(__dirname,'..'),guide=path.join(root,'docs/how-to-make-aether-package.html');
const dir=path.join(root,'work/guide-qa');
const {en,ja,files}=require('../tools/guide-content.json');
const locales={en,ja,...require('../docs/package-locales.json')};
const codes=['en','ja','ko','zh','zh-TW','ar','hi','de','fr','es'];
const scripts={ja:/[ぁ-んァ-ン]/,ko:/[가-힣]/,zh:/[\u4e00-\u9fff]/,'zh-TW':/[\u4e00-\u9fff]/,ar:/[\u0600-\u06ff]/,hi:/[\u0900-\u097f]/};
const schema=require('../docs/aether-package.schema.json').properties;
const categories=schema.category.enum;
const savedPrompts=fs.readFileSync(path.join(root,'docs/aether-package-prompt.txt'),'utf8').replaceAll('\r\n','\n');
const workflowIds=['prepare','instructions','finish'];
const hosted='https://alice.github.io/aether/guide.html';
const site='https://acdac318.github.io/Aether/',guideLink=site+'how-to-make-aether-package.html';
const source='https://github.com/example/tool';
const preamble=dict=>dict.preamble.replace('{home}',site).replace('{ai}',site+'for-ai.html');
function shortPrompt(dict,id='CC-BY-4.0',repo=''){
  return [preamble(dict),repo&&'GitHub · '+repo,dict.short.replace('{URL}',guideLink),dict.scope.replace('{license}',id)].filter(Boolean).join('\n');
}
assert.doesNotMatch(savedPrompts,/\[URL\]|\{(?:URL|license|home|ai|termsURL|scope)\}/);
const python=process.env.AETHER_TEST_PYTHON||'python';
fs.mkdirSync(dir,{recursive:true});
assert.deepEqual(Object.keys(locales).sort(),[...codes].sort());

(async()=>{
  const browser=await chromium.launch({channel:'chrome',headless:true,args:['--disable-background-networking','--no-first-run']});
  try{
    const p=await browser.newPage({locale:'en-US',viewport:{width:1366,height:1040},acceptDownloads:true,reducedMotion:'reduce',colorScheme:'light'});
    const errors=[],requests=[];
    p.on('pageerror',e=>errors.push(e.message));p.setDefaultTimeout(7000);
    await p.route(/^https?:/,route=>{
      const u=new URL(route.request().url());
      if(u.origin+u.pathname===hosted&&route.request().isNavigationRequest())
        return route.fulfill({path:guide,contentType:'text/html; charset=utf-8'});
      requests.push(u.href);return route.abort();
    });
    await p.addInitScript(()=>Object.defineProperty(navigator,'clipboard',{value:{writeText:async text=>{window.copied=text}}}));
    await p.goto(pathToFileURL(guide).href);
    const workflow=p.locator('#workflow'),steps=workflow.locator('ol.steps > li');
    const verification=p.locator('details#format details#verification');
    const text=selector=>p.locator(selector).textContent();
    const goTop=()=>p.evaluate(()=>window.scrollTo({top:0,behavior:'instant'}));
    const headings=new Set(),shorts=new Set(),fullPrompts=new Set();
    async function choose(code){
      await p.selectOption('#language',code);
      const direction=code==='ar'?'rtl':'ltr';
      assert.equal(await p.locator('html').getAttribute('lang'),code);
      assert.equal(await p.locator('html').getAttribute('dir'),direction);
      assert.equal(await workflow.evaluate(n=>getComputedStyle(n).direction),direction);
      assert.equal(await p.locator('#language').evaluate(n=>getComputedStyle(n).direction),'ltr');
      assert.equal(await p.locator('#language').inputValue(),code);
    }
    async function copy(selector,expected){
      await p.evaluate(()=>window.copied=undefined);
      await p.locator(selector).click();
      const prompt=await p.evaluate(()=>window.copied);
      assert.equal(prompt,expected,selector+' clipboard mismatch');
      assert.doesNotMatch(prompt,/file:\/+|\{URL\}|\/Users\/|[A-Za-z]:\\/i);
      return prompt;
    }
    async function checkLayout(code){
      const clipped=await p.evaluate(()=>{
        const nodes=document.querySelectorAll('header,.brand,nav,.guideTools,#themeToggle,.guideTools .aePick,.hero,.hero h1,.hero p,.heroLinks,.hero button,#workflow,#workflow ol.steps,#workflow li,#workflow h2,#workflow h3,#workflow p,section.split,section.split h2,summary,#short,#copyLink,.actions button,footer');
        return [...nodes].filter(el=>{
          const r=el.getBoundingClientRect();
          if(!r.height)return false;
          return r.left<-.5||r.right>innerWidth+.5||el.clientWidth>0&&el.scrollWidth>el.clientWidth+1||
            el.clientHeight>0&&el.scrollHeight>el.clientHeight+1&&getComputedStyle(el).overflowY!=='visible';
        }).map(el=>el.tagName+' '+el.innerText.slice(0,80));
      });
      assert.deepEqual(clipped,[],code+' overflow at '+p.viewportSize().width+' px');
      assert(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1),code+' page width');
      assert(await steps.first().isVisible());
      assert(await p.locator('#copyPrompt').isVisible());
    }
    async function checkWorkflow(code){
      const dict=locales[code];
      await choose(code);
      const nav=await text('nav a[href="#workflow"]');
      assert.equal(nav,dict.navWorkflow);
      assert.equal(await text('#workflow h2'),dict.workflow);
      assert.deepEqual(await p.locator('.tag').allTextContents(),['01','02','03']);
      assert.deepEqual(await steps.locator('h3').evaluateAll(nodes=>nodes.map(el=>el.dataset.step)),['01','02','03']);
      assert.equal(await steps.count(),3);
      for(const [i,id] of workflowIds.entries()){
        const title=await steps.nth(i).locator('h3').textContent();
        assert.equal(title,dict['step'+(i+1)]);
        assert.equal(await text('#'+id+' h2'),title,code+' step '+(i+1));
        assert.equal(await steps.nth(i).locator('p').textContent(),dict['step'+(i+1)+'text']);
        assert(title.trim()&&dict['step'+(i+1)+'text'].trim());
      }
      const content=await workflow.innerText();
      headings.add(content);
      assert.match(content,/GitHub/i);assert.match(content,/Aether/);
      if(code==='en'){
        assert.equal(nav,'Workflow');
        assert.equal(dict.step1,'Make your project');
        assert.equal(dict.step1text,'Please share the tool with the AI chat.');
        assert.equal(dict.copyShort,'Copy Prompt');
      }
      if(code==='ja'){assert.equal(nav,'ワークフロー');assert.match(content,/あなた/)}
      if(scripts[code])assert.match(content,scripts[code]);
      assert.doesNotMatch(content,/\bChen\b|陳さん|0[.,]74|Å|hydrogen|水素/i);
      assert.doesNotMatch((await p.locator('nav a,h2,h3').allTextContents()).join('\n'),/\b(?:example|exemple|ejemplo)\b|使用例|利用例/i);
      assert.equal(await p.locator('details[open]').count(),0);
      assert.equal(await verification.locator('details.file').count(),6);
      assert.equal(await verification.locator('[data-save]:visible').count(),0);
      assert.equal(await p.locator('#cmd').isVisible(),false);
      assert.equal(dict.copyShort,dict.start,code+' prompt action');
      assert.notEqual(dict.copyShort,dict.copyFull,code+' full prompt label');
      for(const selector of ['#copyPrompt','#copyLink'])
        assert.equal((await text(selector+' [data-t]')).trim(),dict.copyShort);
      assert.equal((await text('#heroFull')).trim(),dict.copyFull);
      assert.equal(await text('#classification summary'),dict.category);
      assert.equal(await text('#classification [data-t=categoryText]'),dict.categoryText);
      const short=shortPrompt(dict),full=await text('#promptFull');
      assert.equal(await text('.hero p'),dict.intro);
      assert.equal(await text('label [data-t=sourceLabel]'),dict.sourceLabel);
      assert.equal(await text('label [data-t=license]'),dict.license);
      assert.equal(await text('#short'),short);
      assert(short.includes(guideLink));assert.match(short,/GitHub/);assert.match(short,/Aether Package/);
      assert(full.startsWith(preamble(dict)));assert(full.length>2200);
      assert(full.includes(guideLink));assert(full.includes(dict.circuit));
      assert.match(full,/aether\.package\.v1/);assert.match(full,/CC-BY-4\.0/);assert.match(full,/GitHub/);
      assert.match(full,/aether\.job\.v1/);assert.match(full,/aether\.result\.v1/);assert.match(full,/sha256/i);
      if(scripts[code])assert.match(full,scripts[code]);
      assert(full.includes('category ∈ {'+categories.join(', ')+'}'));
      assert(full.includes('"tags": ["geometry", "bond-angle"]'));
      assert(savedPrompts.includes(code.toUpperCase()+'\n\n'+short+'\n\n'+full),code+' saved prompt drift');
      shorts.add(short);fullPrompts.add(full);
      await checkLayout(code);
    }
    async function toggle(id,open){
      const d=p.locator('details#'+id);
      await d.locator(':scope > summary').click();
      assert.equal(await d.evaluate(el=>el.open),open,id+' disclosure');
    }
    async function checkCopy(code,id='CC-BY-4.0',repo=''){
      const short=shortPrompt(locales[code],id,repo);
      await copy('#copyPrompt',short);await copy('#copyLink',short);
      const full=await copy('#heroFull',await text('#promptFull'));
      assert(full.startsWith(preamble(locales[code])));
      assert(full.includes(locales[code].scope.replace('{license}',id)));
      assert(full.includes(await p.locator('#licenseLink').getAttribute('href')));
      assert(full.includes(repo));
      if(id!=='CC-BY-4.0')assert.doesNotMatch(full,/CC[- ]BY|creativecommons\.org/);
      assert.equal(await text('#status'),locales[code].copied);
    }
    async function clean(){
      await goTop();
      await p.waitForFunction(()=>!document.getElementById('status').textContent);
      await p.evaluate(()=>document.fonts.ready);
      assert.equal(await p.locator('#manual').isVisible(),false);
    }

    assert.equal(await p.locator('html').getAttribute('lang'),'en');
    assert.deepEqual(await p.locator('#language option').evaluateAll(list=>list.map(el=>el.value)),codes);
    const mode=p.locator('#themeToggle');
    assert.ok(await mode.isVisible());
    assert.equal(await p.locator('.guideTools .aePick').count(),1);
    const enTitle=await mode.getAttribute('aria-label');
    assert.ok(enTitle);
    await choose('ja');
    assert.notEqual(await mode.getAttribute('aria-label'),enTitle);
    await mode.click();
    assert.equal(await p.locator('html').getAttribute('data-theme'),'dark');
    assert.equal(await p.evaluate(()=>getComputedStyle(document.body).backgroundColor),'rgb(20, 21, 22)');
    const home=new URL(await p.locator('.brand').evaluate(a=>a.href));
    assert.equal(home.searchParams.get('lang'),'ja');
    assert.equal(await p.locator('.catalogLink').evaluate(a=>a.href),home.href+'#packages');
    await p.reload();
    assert.equal(await p.locator('html').getAttribute('data-theme'),'dark');
    await mode.click();
    assert.equal(await p.locator('html').getAttribute('data-theme'),'light');
    assert.equal(await p.evaluate(()=>getComputedStyle(document.body).backgroundColor),'rgb(255, 255, 255)');
    assert.equal(await p.locator('#public,input:not(#sourceURL),[data-t=guideUrl],[data-t=hint],[data-t=hintURL],[data-t=hosted],[data-t=byline]').count(),0);
    assert.equal(await p.locator('details:not(details details)').count(),5);
    for(const code of codes){await checkWorkflow(code);await checkCopy(code)}
    for(const collection of [headings,shorts,fullPrompts])assert.equal(collection.size,10);
    await choose('en');await clean();
    const bottom=await workflow.evaluate(el=>Math.ceil(el.getBoundingClientRect().bottom));
    await p.setViewportSize({width:1366,height:bottom});
    await p.screenshot({path:path.join(dir,'desktop.png')});
    await toggle('license',true);
    assert(await p.locator('#licenseLink').isVisible());await toggle('license',false);
    await toggle('full',true);
    assert(await p.locator('#promptFull').isVisible());
    await copy('#instructions [data-copy=promptFull]',await text('#promptFull'));await toggle('full',false);
    await toggle('classification',true);
    assert.deepEqual(await p.locator('#classification .tokens code').allTextContents(),categories);
    const sample=JSON.parse('{'+await text('#classification pre')+'}');
    assert.equal(sample.category,'structure');assert.deepEqual(sample.tags,['geometry','bond-angle']);
    assert(sample.tags.every(tag=>new RegExp(schema.tags.items.pattern).test(tag)));
    assert.equal(schema.tags.maxItems,12);assert.equal(schema.tags.uniqueItems,true);
    await toggle('classification',false);
    await toggle('publish',true);
    assert.equal(await p.locator('#publish ol li').count(),3);
    assert.match(await text('#post'),/--publish --owner OWNER --repo atom-distance/);
    await toggle('publish',false);
    await toggle('format',true);
    assert.equal(await p.locator('#cmd').isVisible(),false);
    assert(await verification.locator(':scope > summary').isVisible());
    await toggle('verification',true);assert(await p.locator('#cmd').isVisible());
    const publish=fs.mkdtempSync(path.join(dir,'example-'));
    const names=new Set();
    for(const d of await verification.locator('details.file').all()){
      assert.equal(await d.evaluate(el=>el.open),false);
      await d.locator(':scope > summary').click();
      const b=d.locator('[data-save]'),file=await b.getAttribute('data-name'),key=await b.getAttribute('data-save');
      assert.ok(['aether.json','adapter.py','check.py','.gitattributes','LICENSE','README.md'].includes(file));
      assert.equal(await text('#'+key),files[key],file);
      names.add(file);
      const [download]=await Promise.all([p.waitForEvent('download'),b.click()]);
      const target=path.join(publish,file);
      await download.saveAs(target);
      assert.equal(fs.readFileSync(target,'utf8'),files[key],file+' download');
      fs.copyFileSync(target,path.join(dir,file));
      await d.locator(':scope > summary').click();
    }
    assert.equal(names.size,6);
    await toggle('verification',false);await toggle('format',false);
    console.log(execFileSync(process.execPath,[path.join(root,'tools/check_package.cjs'),publish],{encoding:'utf8'}));
    console.log(execFileSync(python,['-I','-B','-X','utf8','check.py'],{cwd:publish,encoding:'utf8'}));
    // Local preflight only. Never pass --publish during a UI test.
    console.log(execFileSync(process.execPath,[path.join(root,'tools/publish_package.cjs'),publish],{encoding:'utf8'}));
    const kit=fs.mkdtempSync(path.join(dir,'kit-'));
    for(const f of ['aether.json','adapter.py'])fs.copyFileSync(path.join(publish,f),path.join(kit,f));
    fs.copyFileSync(path.join(root,'tools/run_package.py'),path.join(kit,'run.py'));
    const manifest=JSON.parse(fs.readFileSync(path.join(kit,'aether.json'),'utf8'));
    assert.equal(manifest.category,sample.category);assert.deepEqual(manifest.tags,sample.tags);
    assert.equal(manifest.adapter.sha256,createHash('sha256').update(fs.readFileSync(path.join(kit,'adapter.py'))).digest('hex'));
    assert.equal(manifest.adapter.sha256,'98445e8e841297cf1296dbec74a68cbb67853f52f0031644fac42c39220b5e40');
    const job={format:'aether.job.v1',atoms:[0,.74].map(z=>({el:'H',x:0,y:0,z})),charge:0,multiplicity:1,pbc:[false,false,false],parameters:{first:1,second:2}};
    fs.writeFileSync(path.join(kit,'job.json'),JSON.stringify(job));
    console.log(execFileSync(python,['-I','-B','-X','utf8','run.py','--trust-code',manifest.adapter.sha256],{cwd:kit,encoding:'utf8'}));
    assert.equal(JSON.parse(fs.readFileSync(path.join(kit,'result.json'),'utf8')).result.values.distance_A,.74);

    await p.setViewportSize({width:375,height:812});
    for(const code of codes){
      await checkWorkflow(code);await toggle('full',true);await checkLayout(code);await toggle('full',false);
    }
    await choose('ja');await clean();
    const mobileBottom=await workflow.evaluate(el=>Math.ceil(el.getBoundingClientRect().bottom));
    await p.setViewportSize({width:375,height:mobileBottom});
    await p.screenshot({path:path.join(dir,'mobile.png')});
    await p.setViewportSize({width:1280,height:960});
    await checkWorkflow('ja');await workflow.screenshot({path:path.join(dir,'workflow-ja.png')});

    await p.goto(hosted+'?lang=ar&secret=omit#format');
    assert.equal(await p.locator('html').getAttribute('dir'),'rtl');
    assert.equal(await p.locator('#language').inputValue(),'ar');
    assert.equal(await p.locator('#format').evaluate(el=>el.open),true);
    await p.click('nav a[href="#publish"]');
    assert.equal(await p.locator('#publish').evaluate(el=>el.open),true);
    for(const code of codes){
      await choose(code);await checkCopy(code);
      const short=await text('#short');
      assert.ok(short.includes(guideLink));assert.doesNotMatch(short,/secret|omit|alice\.github|\?lang=|#format|#publish|\[URL\]/);
    }
    await p.fill('#sourceURL',source);
    const options=await p.locator('#packageLicense option').evaluateAll(nodes=>nodes.map(option=>option.value));
    assert.deepEqual(options,['CC-BY-4.0','MIT','Apache-2.0','BSD-3-Clause','GPL-3.0-only','MPL-2.0']);
    for(const [index,code] of codes.entries()){
      const id=options[index%options.length];
      await p.selectOption('#packageLicense',id);await choose(code);
      await checkCopy(code,id,source);
      await copy('#instructions [data-copy=promptFull]',await text('#promptFull'));
    }
    for(const invalid of ['https://user:secret@github.com/owner/repo',source+'?unsafe=secret','file:///private','https://github.com/owner/..']){
      await p.fill('#sourceURL',invalid);
      await p.evaluate(()=>window.copied=undefined);
      await p.click('#copyLink');
      assert.equal(await p.evaluate(()=>window.copied),undefined);
      assert(await p.locator('#sourceError').isVisible());
      assert.doesNotMatch(await text('#short'),/secret|private/);
    }
    await p.goto(hosted+'?lang=unknown');
    assert.equal(await p.locator('#language').inputValue(),'en');
    assert.deepEqual(requests,[]);assert.deepEqual(errors,[]);
    console.log('Guide OK · file + mocked HTTPS · 10 languages · Arabic RTL · workflow and categories · six local files · 375–1366 px');
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});

