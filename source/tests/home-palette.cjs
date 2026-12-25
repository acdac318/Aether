'use strict';
// Chrome regression test. Serve local HTML, with neither a live visit nor network requests.
const {chromium}=require('playwright');
const fs=require('node:fs'),assert=require('node:assert/strict');
const html=fs.readFileSync(process.env.AETHER_HOME_HTML||'docs/home.html');
(async()=>{
  const browser=await chromium.launch({channel:'chrome',headless:true,args:['--disable-background-networking','--no-first-run']});
  try{
    const p=await browser.newPage({viewport:{width:913,height:906},locale:'en-US',colorScheme:'dark',reducedMotion:'reduce',serviceWorkers:'block'});
    const origin='https://home.test/',errors=[];
    p.on('pageerror',err=>errors.push(err.message));
    await p.route('**/*',route=>route.request().url()===origin?route.fulfill({contentType:'text/html',body:html}):route.abort());
    await p.addInitScript(()=>localStorage.setItem('aether.appearance','light'));
    const c=await p.context().newCDPSession(p);
    await c.send('Emulation.setAutoDarkModeOverride',{enabled:true});
    await p.goto(origin);
    await p.waitForSelector('#homeAskAI:visible');
    // A stylesheet injected after page load used to change both the page
    // background and the text inside all black call-to-action buttons.
    await p.addStyleTag({content:':root, body { --bg: #111 !important; }'});
    async function check(mode){
      const light=mode==='light';
      const canvas=light?'rgb(255, 255, 255)':'rgb(20, 21, 22)';
      const ink=light?'rgb(23, 24, 28)':'rgb(244, 244, 246)';
      await p.waitForSelector('html[data-theme='+mode+']');
      const styles=await p.evaluate(()=>{
        const colors=sel=>{
          const s=getComputedStyle(document.querySelector(sel));
          return [s.backgroundColor,s.color];
        };
        return {page:colors('html'),body:colors('body'),logo:colors('.topbar .logo'),heading:colors('h1'),
          ai:colors('#homeAskAI'),button:colors('#openWeb'),download:colors('#download-app .btn')};
      });
      assert.deepEqual(styles.page,[canvas,ink]);
      assert.deepEqual(styles.body,[canvas,ink]);
      assert.equal(styles.heading[1],ink);
      assert.equal(styles.logo[1],ink);
      assert.deepEqual(styles.ai,[canvas,ink]);
      assert.deepEqual(styles.button,[ink,canvas]);
      if(await p.locator('#download-app .btn').first().getAttribute('aria-disabled')){
        assert.deepEqual(styles.download,light?['rgb(232, 235, 239)','rgb(87, 93, 104)']:['rgb(48, 51, 58)','rgb(183, 187, 196)']);
      }else assert.deepEqual(styles.download,[ink,canvas]);
      // Chrome's auto-darkening can affect painted pixels even when computed
      // style reports white. Sample actual canvas and primary button pixels.
      const shot=await p.screenshot();
      const pixels=await p.evaluate(async base64=>{
        const img=new Image();
        img.src='data:image/png;base64,'+base64;
        await img.decode();
        const el=document.createElement('canvas');
        el.width=img.width;el.height=img.height;
        const ctx=el.getContext('2d');
        ctx.drawImage(img,0,0);
        const sample=(x,y)=>'rgb('+Array.from(ctx.getImageData(x,y,1,1).data.slice(0,3)).join(', ')+')';
        const box=document.querySelector('#openWeb').getBoundingClientRect();
        return [sample(2,2),sample(box.x+12,box.y+box.height/2)];
      },shot.toString('base64'));
      assert.deepEqual(pixels,[canvas,ink]);
    }
    await check('light');
    await p.click('#themeToggle');
    await check('dark');
    await p.emulateMedia({colorScheme:'light'});
    await c.send('Emulation.setAutoDarkModeOverride',{enabled:false});
    await p.click('#themeToggle');
    await p.setViewportSize({width:375,height:900});
    await p.selectOption('#lang','ja');
    await check('light');
    assert.deepEqual(errors,[]);
    console.log('Home palette OK in Chrome with conflicting CSS, automatic darkening, toggles and mobile.');
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
