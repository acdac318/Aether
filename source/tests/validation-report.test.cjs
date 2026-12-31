'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path'),os=require('node:os');
const {createHash}=require('node:crypto');
const root=path.resolve(__dirname,'..');
const read=name=>fs.readFileSync(path.join(root,name),'utf8').replace(/\r\n?/g,'\n');
const report=JSON.parse(read(fs.existsSync(path.join(root,'docs/VALIDATION.json'))?'docs/VALIDATION.json':'../docs/VALIDATION.json'));
const {cases,compare,archived}=require('../tools/validate-molecules.cjs');

test('the 390 input geometries and original tolerances stay fixed',()=>{
  const {tolerance,mp2EnergyTolerance,rows}=report;
  assert.equal(rows.length,390);
  const protocol=JSON.stringify({tolerance,mp2EnergyTolerance,inputs:rows.map(r=>r.input)});
  assert.equal(createHash('sha256').update(protocol).digest('hex'),'904f6d43825d84555b7be28d13e4075578b07d1e8ee78c624dcb6e25bb401d64');
  for(const row of rows){
    if(row.id==='N2+'||row.id==='CH'&&row.input.method==='uhf'){
      for(const solver of [row.aether,row.reference])assert.ok(solver.stateSearch.frame.accepted);
    }
  }
});

test('each measurement is tied to its source, geometry and independent reference',()=>{
  assert.equal(report.schema,'aether.validation.v1');
  assert.equal(report.reference.engine,'PySCF');
  for(const [name,sha] of Object.entries(report.sources)){
    // The released measurement hashes the code used at collection time.
    // The tests below replay every case against the current solver separately.
    const measured=name==='src/chem.js'?'history/validation-61fca75/'+name:name;
    assert.equal(createHash('sha256').update(read(measured)).digest('hex'),sha,name);
  }
  assert.equal(cases.length,report.rows.length);
  assert.ok(new Set(cases.filter(c=>c.input.atoms.length>1).map(c=>c.id)).size>=100);
  assert.ok(cases.some(c=>c.input.charge && c.input.multiplicity>1));
  assert.ok(cases.some(c=>c.input.atoms.length>=5));
  const exceptions=[];
  for(const [idx,row] of report.rows.entries()){
    const {id,group,input,reference,aether}=row;
    assert.deepEqual({id,group,input},JSON.parse(JSON.stringify(cases[idx])));
    assert.equal(typeof reference.values.energy,'number',id);
    const result=compare(input,aether,reference.values);
    for(const field of ['status','failed','errors'])assert.deepEqual(result[field],row[field],id);
    assert.ok(!row.failed.includes('energy'),id);
    if(reference.stateSearch?.trace?.length){
      const last=aether.stateSearch.checks.at(-1);
      assert.ok(Math.abs(last.curvatureHa-reference.stateSearch.trace.at(-1).lowestHa)<1e-6,id);
    }
    if(id==='ONO'){
      assert.equal(row.status,'passed');
      if(input.method==='rohf')assert.ok(Math.abs(aether.values.spinSquared-.75)<1e-9);
    }
    if(row.status!=='passed')exceptions.push([id,input.method,input.basisSet].join('/'));
  }
  assert.equal(report.rows.filter(r=>r.reference.stateSearch?.trace?.length).length,109);
  assert.deepEqual(exceptions,[]);
});
test('replay all archived points against saved energies',()=>{
  const a=archived();
  assert.equal(a.source,report.archive.source);
  let count=0;
  for(const [method,r] of Object.entries(a.groups)){
    assert.equal(r.cases,report.archive.groups[method].cases);
    assert.deepEqual(r.failures,[]);
    assert.equal(r.passed,r.cases);
    count+=r.cases;
  }
  assert.equal(count,1098);
});
test('oscillating UHF converges within the original budget across coordinate rounding',()=>{
  const row=report.rows.find(r=>r.id==='CN'&&r.input.method==='uhf'&&r.input.basisSet==='sto-3g');
  const {evaluate}=require('../bridge/validation.cjs');
  for(let k=-4;k<=4;k++){
    const atoms=row.input.atoms.map((a,i)=>i?{...a,z:a.z+k*Number.EPSILON}:a);
    const result=evaluate({...row.input,atoms});
    assert.ok(result.iterations<=Chem.tuningDefaults.maxIterations);
    assert.ok(result.validation.passed);
    assert.equal(result.stateSearch.status,'no_negative_mode_found');
    assert.deepEqual(compare(row.input,result,row.reference.values).failed,[]);
  }
});
test('single-file replay keeps the full molecular protocol',async t=>{
  const dir=fs.mkdtempSync(path.join(os.tmpdir(),'Aether 試験 '));
  t.after(()=>fs.rmSync(dir,{recursive:true,force:true}));
  const file=path.join(dir,'aether-core.cjs');
  const {buildCore}=await import('../tools/build-core.mjs');
  buildCore(file);
  const api=require(file);
  assert.equal(api.version,read('bridge/VERSION').trim());
  for(const row of report.rows){
    const {id,input,reference,aether}=row;
    const label=[id,input.method,input.basisSet].join(' ');
    let replay;
    try{replay=api.validate({...input,...(aether.retry?{tuning:aether.retry}:{})})}
    catch(error){throw new Error(label+' — '+error.message,{cause:error})}
    assert.ok(replay.validation.passed,label);
    assert.ok(Math.abs(replay.values.energy-aether.values.energy)<1e-9,label);
    const result=compare(input,replay,reference.values);
    assert.equal(result.status,row.status,label);
    assert.deepEqual(result.failed,row.failed,label);
  }
});
