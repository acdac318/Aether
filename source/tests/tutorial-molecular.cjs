'use strict';
const {chromium}=require('playwright'),assert=require('node:assert/strict');
const path=require('node:path'),{pathToFileURL}=require('node:url');
const url=pathToFileURL(path.resolve(process.argv[2]||'dist/index.html')).href;
(async()=>{
  const browser=await chromium.launch({channel:'chrome',headless:true,args:['--disable-background-networking','--no-first-run']});
  const phone=process.argv.includes('--mobile'),lang=phone?'ja':'en';
  const p=await browser.newPage({viewport:phone?{width:380,height:730}:{width:1380,height:860},reducedMotion:'reduce'});
  const errors=[],downloads=[];
  p.on('pageerror',e=>{errors.push(e.message);console.error(e.message)});
  p.on('download',d=>downloads.push(d));
  await p.addInitScript(()=>{
    window.jobs=[];
    document.addEventListener('aether-task',({detail:r})=>jobs.push(r));
  });
  p.setDefaultTimeout(4600);
  try{
    const cases={spectra:['H2O',/cm⁻¹/],emission:['C=O',/eV/],barrier:['NH3',/kJ\/mol/],photo:['C=O',/nm/],curve:['H2',/Å/],dynamics:['H2O',/kJ\/mol/],ether:['C2H6O',/C₂H₆O/]};
    for(const [key,[formula,expect]] of Object.entries(cases)){
      if(process.argv[3]&&!process.argv[3].startsWith('--')&&process.argv[3]!==key)continue;
      await p.goto('about:blank');await p.goto(url+'#tutorial='+key+'&lang='+lang);
      const question=await p.textContent('#tutorialTitle');
      await p.click('#tutorialPractice');
      const before=downloads.length;
      let drawings=0;
      const isomerRuns=[],comparison=[];
      for(let i=0;i<45;i++){
        const node=p.locator('.tutorialTarget').first();
        await p.waitForSelector('.tutorialTarget,#tutorialConclusion[open]',{timeout:30000});
        if(await p.isVisible('#tutorialConclusion[open]'))break;
        const [id,a]=await node.evaluate(n=>[n.id,n.dataset.action]);
        if(process.argv.includes('--trace'))console.log(key,id||a,await p.innerText('#tutorialHint'));
        assert.equal(await p.locator('#tutorialCard,#reportProperty').count(),0);
        if(key==='ether'){
          const hint=await p.innerText('#tutorialHint');
          if(phone)assert.doesNotMatch(hint,/しましょう|みましょう/);
          if(id==='energy')isomerRuns.push(hint.match(/(-[\d.]+) Ha · ([\d.]+) D/).slice(1));
          if(a==='compare'||id==='comparePair'||id==='compNote')comparison.push(id||a);
          if(id==='comparePair'){
            assert.equal(await p.locator('#comparePair canvas:visible').count(),2);
            assert.match(hint,/C–O–H \/ C–O–C/);
            // Moving away from the requested result should require correction.
            await p.selectOption('#pick1','0');
          }
        }
        if(await p.isVisible('#tutorialBubble .tSkipSave')){
          if(phone)await p.click('.tSkipSave');else await node.click();
        }else if(await p.isVisible('#tutorialBubble .tAdvance'))await p.click('#tutorialBubble .tAdvance');
        else if(id==='formulaText'){drawings++;await node.fill(formula)}
        else if(id==='formulaIsomer')await node.selectOption(drawings===1?'1':'0');
        else if(id==='pick1')await node.selectOption('2');
        else if(id==='steps0')await node.fill('11');
        else if(id==='photoTask')await node.selectOption(key==='emission'?'scan':'vertical');
        else if(id==='photoPair')await node.selectOption({index:await node.evaluate(n=>[...n.options].findIndex(o=>/C.*O|O.*C/.test(o.textContent)))});
        else if(id==='photoState')await node.selectOption('0');
        else if(id==='pathTask')await node.selectOption('neb');
        else if(id==='xpKind'||id==='xpProperty')await node.selectOption('IR');
        else if(id==='xpType')await node.selectOption('sticks');
        else if(id==='xpValues')await node.fill('2174,1\n'+(phone?'4136':'4145')+',1\n4395,1');
        else if(id==='xpLayers')await node.selectOption('both');
        else if(id==='photoAxis')await node.selectOption('nm');
        else if(id==='mdFrame'||id==='photoFrame')await node.press('ArrowRight');
        else await node.click();
        await p.waitForTimeout(105);
      }
      assert.equal(await p.textContent('#tutorialQuestion'),question);
      const value=await p.innerText('#tutorialAnswer');
      assert.match(value,expect);
      assert.doesNotMatch(await p.innerText('#tutorialConclusion'),/NaN|undefined|Infinity/);
      if(key==='curve'){
        const d=await p.locator('#scanChart').evaluate(el=>({...el.dataset}));
        assert.equal(d.count,'11');
        assert.equal(d.valid,d.count);
        assert.equal(value,d.minimum+' Å');
      }
      if(key==='spectra'){
        assert.equal(await p.locator('#xpObserved option').count(),1);
        const d=await p.locator('#xpScore').evaluate(el=>({...el.dataset}));
        assert.equal(d.matched,'3');
        assert.equal(value,Number(d.largestOffset).toFixed(2)+' cm⁻¹');
        // With the second reading closer to the prediction, the third becomes the worst match.
        assert.equal(d.peak,phone?'4395':'4145');
      }
      if(key==='ether'){
        const details=await p.innerText('#tutorialScope');
        assert.match(details,/CH₃–O–CH₃ · -\d+\.\d+ Ha/);
        assert.match(details,/CH₃–CH₂–OH · -\d+\.\d+ Ha/);
        assert.deepEqual(comparison,['compare','comparePair','compNote']);
        assert.equal(isomerRuns.length,2);
        const [ether,ethanol]=isomerRuns;
        const gap=(await p.textContent('#compNote')).match(/([-\d.]+) kJ\/mol/)[1];
        assert(Math.abs((+ether[0]-ethanol[0])*2625.49964-gap)<.004);
        assert(details.includes(gap+' kJ/mol'));
        assert.match(details,/RHF\s*\/\s*STO-3G/);
        assert.deepEqual(await p.locator('#tutorialConclusion figure b').allTextContents(),[ethanol[1]+' D',ether[1]+' D']);
      }
      const jobs=await p.evaluate(()=>window.jobs);
      assert.equal(jobs.filter(j=>j.status==='done'||j.status==='warning'&&key==='barrier').length,key==='ether'?2:1,JSON.stringify(jobs));
      assert.equal(drawings,key==='ether'?2:1);
      assert.equal(downloads.length-before,phone||key==='ether'||key==='barrier'?0:1);
      await p.click('#tutorialConclusion .tAdvance');
      assert.equal(await p.locator('#tutorialConclusion,#tutorialBubble,.tutorialTarget').count(),0);
      console.log(key,value);
    }
    assert.deepEqual(errors,[]);
  }catch(e){
    console.error(await p.locator('body').innerText().then(t=>t.slice(-350)));
    throw e;
  }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});
