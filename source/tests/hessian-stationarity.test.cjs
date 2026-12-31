'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const {spawnSync}=require('node:child_process');
const path=require('node:path');
const {schema}=require('../bridge/pyscf-tool.cjs');
const spec={engine:'pyscf',name:'Water',method:'rhf',basis:'sto-3g',charge:0,multiplicity:1,
  cores:1,memoryMB:768,task:'freq',atoms:[{el:'O',x:0,y:0,z:0},{el:'H',x:.93,y:.07,z:0},{el:'H',x:-.24,y:.94,z:.02}],
  pyscf:{numericalHessian:true,hessianSCFGradTol:1e-8,hessianPredict:true,convTol:1e-12,massSets:[[0,2.0141,2.0141]]}};
test('Numerical Hessian controls use the same constraints as the Python worker',()=>{
  const fields=schema.properties.pyscf.properties;
  assert.equal(fields.hessianSCFGradTol.minimum,1e-10);
  assert.equal(fields.hessianSCFGradTol.maximum,1e-6);
  assert.equal(fields.hessianPredict.type,'boolean');
  assert.equal(PySCFOptions.validate(spec).hessianSCFGradTol,1e-8);
  for(const kw of [{hessianSCFGradTol:0},{hessianSCFGradTol:1e-11},{hessianSCFGradTol:1e-5},
    {ri:true},{newton:true},{hessianPredict:'yes'},{adaptiveSCF:true},{numericalHessian:false}]){
    assert.throws(()=>PySCFOptions.validate({...spec,pyscf:{...spec.pyscf,...kw}}));
  }
});
const bin=process.env.AETHER_TEST_PYSCF_BIN;
test('SCF audit survives the PySCF result filter and rejects altered reports',{skip:!bin},()=>{
  const p=spawnSync(bin,['-I','-B','-X','utf8','-c',
    'import runpy,sys,json;print(json.dumps(runpy.run_path("bridge/jobs.py")["run"](json.load(sys.stdin),verbose=0),allow_nan=False))'],
    {input:JSON.stringify(spec),cwd:path.join(__dirname,'..'),encoding:'utf8',windowsHide:true,timeout:60000,
      env:{...process.env,OMP_NUM_THREADS:'1',OPENBLAS_NUM_THREADS:'1'}});
  assert.equal(p.status,0,p.stderr||String(p.error));
  const result=JSON.parse(p.stdout);
  const audit=result.execution.hessianSCF;
  assert.equal(audit.verifiedSolves,19);
  assert.equal(audit.predicted,9);
  const parsed=External.fromPySCF(spec,result);
  assert.deepEqual(parsed.execution.hessianSCF,audit);
  assert.deepEqual(parsed.numericalHessianAudit,result.numericalHessianAudit);
  for(const fake of [{verifiedSolves:17},{gradientTolerance:1e-7},{maxAbsDeltaHa:1e-12},
    {maxOrbitalGradient:1e-8},{maxOrbitalGradient:NaN},{predicted:30}]){
    result.execution.hessianSCF={...audit,...fake};
    assert.throws(()=>External.fromPySCF(spec,result));
  }
  delete result.execution.hessianSCF;
  assert.throws(()=>External.fromPySCF(spec,result));
});
test('Open-shell orbital curvature and derivative reuse survive import',{skip:!bin},()=>{
  const q={...spec,name:'OH and water',method:'uhf',multiplicity:2,atoms:[...spec.atoms,
    {el:'O',x:2.82,y:.08,z:.06},{el:'H',x:3.4,y:.05,z:.78}],
    pyscf:{...spec.pyscf,maxCycle:100,massSets:[[0,2.0141,2.0141,0,2.0141]]}};
  const p=spawnSync(bin,['-I','-B','-X','utf8','-c',
    'import runpy,sys,json;print(json.dumps(runpy.run_path("bridge/jobs.py")["run"](json.load(sys.stdin),verbose=0),allow_nan=False))'],
    {input:JSON.stringify(q),cwd:path.join(__dirname,'..'),encoding:'utf8',windowsHide:true,timeout:60000,
      env:{...process.env,OMP_NUM_THREADS:'1',OPENBLAS_NUM_THREADS:'1'}});
  assert.equal(p.status,0,p.stderr||String(p.error));
  const result=JSON.parse(p.stdout);
  const parsed=External.fromPySCF(q,result);
  const audit=result.execution.hessianSCF.internalUHF;
  assert.equal(audit.restarts,1);
  assert.deepEqual(parsed.execution.hessianSCF.internalUHF,audit);
  assert.deepEqual(parsed.numericalHessianAudit,result.numericalHessianAudit);
  audit.minCurvature=-.01;
  assert.throws(()=>External.fromPySCF(q,result));
});
