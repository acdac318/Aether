'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const {spawnSync}=require('node:child_process');
const root=path.join(__dirname,'..'),cli=path.join(root,'bridge/aether.cjs');
const version=fs.readFileSync(path.join(root,'bridge/VERSION'),'utf8').trim();
const water={xyz:'O 0 0 0\nH -.75716 -.58626 0\nH .75716 -.58626 0',method:'rhf'};
function exec(file,args,input,expect=0){
  const res=spawnSync(process.execPath,[file,...args],{encoding:'utf8',input:input?JSON.stringify(input):'',windowsHide:true,timeout:30000});
  assert.equal(res.status,expect,res.stderr||String(res.stdout).slice(0,200));
  return JSON.parse(expect===1?res.stderr:res.stdout);
}
async function isolated(t){
  const dir=fs.mkdtempSync(path.join(os.tmpdir(),'Aether 検証 '));
  t.after(()=>fs.rmSync(dir,{recursive:true,force:true}));
  const core=path.join(dir,'aether-core.cjs');
  const {generate}=await import('../tools/build-core.mjs');
  fs.writeFileSync(core,generate());
  return {dir,core};
}
test('isolated one-file engine and full CLI work offline, including UTF-8 paths',async t=>{
  const {core,dir}=await isolated(t);
  for(const file of [cli,core]){
    const doctor=exec(file,['doctor']);
    assert.equal(doctor.version,version);assert.ok(doctor.utf8&&doctor.passed);
    assert.ok(exec(file,['self-test']).passed);
    const cap=exec(file,['capabilities']);
    assert.ok(cap.methods.some(m=>m.method==='rhf'&&m.maxBasis>=64));
    const r=exec(file,['calculate'],{...water,name:'水 ΔE'});
    assert.equal(r.name,'水 ΔE');assert.equal(r.validation.physicalConvergence,'unresolved');
    assert.equal(r.validation.wavefunctionStability,'not_tested');
    for(const input of [water,{...water,method:'mp2'},{xyz:'O 0 0 0\nH 0 0 .968',multiplicity:2,method:'uhf'}]){
      const report=exec(file,['validate'],input);
      assert.ok(report.passed);assert.equal(report.validation.failed.length,0);
      assert.ok(Math.abs(report.values.energy-exec(file,['calculate'],input).energy)<1e-10);
    }
    assert.ok(exec(file,['calculate'],{...water,unexpected:true},1).error);
    assert.ok(exec(file,['validate'],{...water,method:'lda'},1).error);
    assert.ok(exec(file,['calculate'],{...water,tuning:{maxIterations:1}},1).error);
    const bench=exec(file,['benchmark']);
    assert.equal(bench.passed,true);assert.ok(bench.cases.every(c=>c.wallMs.samples.length===5&&c.integralMs.median>=0));
  }
  assert.deepEqual(fs.readdirSync(dir),['aether-core.cjs']);
});
test('AO checks, rigid-motion invariance, density restart and numerical diagnostics',()=>{
  require('../src/model.js');require('../src/chem.js');
  const {evaluate,assess}=require('../bridge/validation.cjs');
  const atoms=Molecule.parseXYZ(water.xyz).atoms,input={atoms,method:'rhf'};
  const r=Chem.run(input);
  const transformed=atoms.slice().reverse().map(({el,x,y,z})=>({el,x:.6*x-.8*y+3,y:.8*x+.6*y-7,z:z+4}));
  for(const trial of [{...input,atoms:transformed},{...input,restart:r.restart}]){
    const checked=evaluate(trial);
    assert.ok(checked.validation.passed);
    assert.ok(Math.abs(checked.values.energy-r.energy)<1e-9);
  }
  assert.equal(assess(input,{...r,energy:NaN}).numericalConvergence,'failed');
  assert.equal(assess(input,{...r,diagnostics:{...r.diagnostics,densityResidual:.1}}).numericalConvergence,'failed');
  assert.equal(assess({...input,method:'uhf'}, {...r,spinSquared:2}).spinContamination,'review');
});
test('publication replay works across CLI variants and refuses modified files',async t=>{
  const {core,dir}=await isolated(t);
  const folder=path.join(dir,'試料 1');
  const result=exec(core,['export','--publication',folder],water);
  assert.ok(exec(cli,['verify',folder]).verified);
  const again=exec(cli,['reproduce',folder]);
  assert.ok(again.passed&&again.sameEngine);assert.equal(again.energy,result.energy);
  assert.ok(exec(core,['export','--publication',folder],water,1).error);
  fs.appendFileSync(path.join(folder,'outputs/calculation.json'),' ');
  assert.match(exec(core,['verify',folder],null,1).error,/Changed/);
  assert.match(exec(cli,['reproduce',folder],null,1).error,/Changed/);
});
test('starter figures use the calculated orbitals, transparency and real SCF samples',async t=>{
  const {core,dir}=await isolated(t);
  for(const [name,file,input] of [['H2',core,{xyz:'H 0 0 0\nH 0 0 .74'}],['water',cli,water]]){
    const folder=path.join(dir,name);
    const out=exec(file,['export','--figures',folder],input);
    const record=JSON.parse(fs.readFileSync(path.join(folder,'result.json')));
    const result=exec(file,['calculate'],input);
    assert.ok(record.converged);
    assert.equal(out.energy,result.energy);
    assert.deepEqual(record.scfEnergiesHa,result.energies);
    assert.equal(record.render.orbitalEnergyHa,result.homo);
    const svg=fs.readFileSync(path.join(folder,'scf.svg'),'utf8');
    assert.equal(svg.match(/<circle /g).length,result.energies.length);
    assert.doesNotMatch(svg,/NaN|Infinity/);
    const png=fs.readFileSync(path.join(folder,'homo.png'));
    assert.equal(png.readUInt32BE(0),0x89504e47);
    assert.equal(png[25],6);
    assert.equal(require('node:crypto').createHash('sha256').update(png).digest('hex'),record.sha256['homo.png']);
    const raw=require('node:zlib').inflateSync(png.subarray(41,41+png.readUInt32BE(33)));
    const stride=4*png.readUInt32BE(16)+1;
    let transparent=0,opaque=0,shell=0;
    for(let r=0;r<raw.length;r+=stride)for(let i=r+4;i<r+stride;i+=4){
      if(raw[i]===0)transparent++;
      else if(raw[i]===255)opaque++;
      else shell++;
    }
    assert.ok(transparent>1000&&opaque>1000&&shell>1000);
    assert.ok(exec(file,['export','--figures',folder],input,1).error);
  }
});
test('NO2 has multiple stationary solutions at the same spin multiplicity',async t=>{
  const {core}=await isolated(t);
  const c=require('../tools/validation-cases.cjs').find(x=>x.id==='ONO'&&x.input.basisSet==='sto-3g');
  const q=exec(core,['validate','--states'],c.input);
  assert.ok(q.lowerFound);assert.equal(q.conclusiveStabilityTest,false);
  assert.ok(q.attempts.some(r=>r.energy<q.initial.values.energy-.01&&r.spinSquared>.8));
});
