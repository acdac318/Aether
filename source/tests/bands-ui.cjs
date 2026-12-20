const {chromium}=require('playwright'),assert=require('node:assert/strict'),fs=require('fs'),path=require('path'),{pathToFileURL}=require('url');
(async()=>{
 const b=await chromium.launch({channel:'chrome',headless:true,args:['--disable-background-networking','--no-first-run']});
 try{
 const errors=[],p=await b.newPage({viewport:{width:1380,height:910},reducedMotion:'reduce'});p.setDefaultTimeout(7500);p.on('pageerror',e=>errors.push(e.message));
 await p.goto(pathToFileURL(path.resolve('dist/index.html')).href);
 await p.waitForFunction(()=>state.m&&!state.busy);
 await p.evaluate(()=>{panel.close();actions.sqd()});await p.selectOption('#sqdTask','qpe');
 await p.click('#sqdGo');await p.waitForSelector('#sqdQasm');const dl=p.waitForEvent('download');await p.click('#sqdJSON');
 assert.equal(JSON.parse(fs.readFileSync(await (await dl).path())).modeHa,-1.13671875);
 await p.screenshot({path:'work/qpe-ui.png'});
 await p.evaluate(()=>{panel.close();actions.bandGap()});
 const download=p.waitForEvent('download');await p.click('#bgSave');const job=JSON.parse(fs.readFileSync(await (await download).path()));
 assert.equal(job.mesh.join(' '),'2 2 2');assert.equal(job.kind,'bands');
 await p.fill('#bgXC','hse06');await p.locator('#bgXC').blur();assert.equal(JSON.parse(await p.inputValue('#bgCell')).pseudo,'gth-pbe');
 await p.fill('#bgCrystal','LiH');await p.locator('#bgCrystal').blur();
 assert.equal(JSON.parse(await p.inputValue('#bgCell')).atoms[0].el,'Li');
 await p.selectOption('#bgCoords','frac');await p.selectOption('#bgCoords','cart');
 assert.ok(Math.abs(JSON.parse(await p.inputValue('#bgCell')).atoms[1].x-2.04)<1e-9);
 await p.fill('#bgBasis','gth-dzvp-molopt');await p.fill('#bgXC','0.5*PBE+0.5*BLYP');await p.locator('#bgXC').blur();
 await p.screenshot({path:'work/band-custom.png'});
 await p.setInputFiles('#bgFile','examples/crystal/diamond.cif');
 await p.waitForFunction(()=>document.querySelector('#bgCrystal').value==='custom'&&!document.querySelector('#bgControls').disabled);
 const parsed=JSON.parse(await p.inputValue('#bgCell'));assert.equal(parsed.cell.length,3);assert.equal(parsed.atoms.length,2);
 assert.ok(Math.abs(parsed.cell[0][0]-2.52225)<1e-5);
 if(process.argv[2]){
 await p.setInputFiles('#bgFile',process.argv[2]);await p.waitForSelector('#bgGraph svg');assert.match(await p.innerText('#bgResult'),/6\.131/);
 await p.screenshot({path:'work/band-gap.png'});
 await p.selectOption('#bgPlot','dos');await p.waitForSelector('#bgDOS svg');await p.selectOption('#bgSite','3');
 await p.screenshot({path:'work/band-dos.png'});
 await p.selectOption('#bgPlot','fs');assert.equal(await p.locator('#bgGraph canvas').count(),0);
 const model=JSON.parse(fs.readFileSync(process.argv[2])),mesh=[4,4,4],points=[];
 for(let i=-2;i<2;i++)for(let j=-2;j<2;j++)for(let k=-2;k<2;k++){
   const K=[i/4,j/4,k/4],v=K.reduce((x,a)=>x+a*a,0);
   points.push({k:K,energiesEV:[v-.13,v-.08]});
 }
 Object.assign(model,{points,mesh,metallic:true,gapEV:0,meshGapEV:0,fermiEV:0,edgeIndex:1,path:[],directGapEV:.05,xc:'Synthetic test',warnings:['Synthetic data for plotting tests only']});
 Object.assign(model.settings,{mesh,path:[]});
 await p.setInputFiles('#bgFile',{name:'synthetic.json',buffer:Buffer.from(JSON.stringify(model)),mimeType:'application/json'});
 await p.waitForSelector('#bgPlot');await p.selectOption('#bgPlot','fs');await p.waitForSelector('#bgGraph canvas');
 const image=p.waitForEvent('download');await p.click('#bgPNG');
 const png=fs.readFileSync(await (await image).path());assert.equal(png.readUInt32BE(16),900);assert.equal(png.readUInt32BE(20),640);
 await p.screenshot({path:'work/synthetic-fermi.png'});
 }
 await p.goto(pathToFileURL(path.resolve('docs/home.html')).href+'?lang=ja#database');
 const search=p.locator('#database input[type=search]');
 await search.fill('H₂ MP2 6-31g');
 await p.click('#database .dbGroup summary');
 assert.equal(await p.innerText('#database .dbGroup output'),'1–12 / 101');
 await p.click('#database .dbGroup .pager button:last-child');
 assert.equal(await p.innerText('#database .dbGroup output'),'13–24 / 101');
 await search.fill('H₂ MP2 6-31g 0.74');await p.click('#database .dbGroup summary');
 await p.waitForSelector('#database tbody tr');assert.equal(await p.locator('#database tbody tr').count(),1);
 await p.screenshot({path:'work/db-search.png'});
 await search.clear();assert.equal(await p.locator('#database .dbGroup').count(),3);
 assert.deepEqual(errors,[]);console.log('QPE / gap / filters OK')
 }finally{await b.close()}
})().catch(e=>{console.error(e);process.exitCode=1})
