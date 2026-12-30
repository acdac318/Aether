'use strict';
// The fitted integral route in job settings and imported results. The sample comes from bridge/jobs.py with PySCF 2.15.1.
const assert=require('node:assert/strict');
const {test}=require('node:test');
require('../src/external.js');
require('../src/pyscf-options.js');
const {schema}=require('../bridge/pyscf-tool.cjs');
const {External,PySCFOptions}=globalThis;
const {input,result}=require('./fitted-water.json');
const settings=pyscf=>PySCFOptions.validate({...input,pyscf});
const read=(change=()=>{},pyscf=input.pyscf)=>{
  const reply=structuredClone(result);
  change(reply);
  const full=PySCFOptions.calculation({...input,format:'aether.pyscf.v1',pyscf});
  return External.fromPySCF({...input,pyscf:full.pyscf},reply);
};

test('conventional integrals stay the default and approximations are exclusive',()=>{
  assert.equal(settings({}).integrals,'conventional');
  assert.equal(settings({integrals:'fitted'}).integrals,'fitted');
  for(const other of ['ri','sgx','autoRI'])assert.throws(()=>settings({integrals:'fitted',[other]:true}));
  assert.throws(()=>settings({integrals:'other'}));
  assert.deepEqual(schema.properties.pyscf.properties.integrals.enum,['conventional','fitted']);
});

test('a fitted result keeps its report',()=>{
  const out=read();
  assert.equal(out.electronicSettings.integrals,'fitted');
  assert.deepEqual(out.execution.fitted,result.execution.fitted);
  assert.equal(out.execution.stages.at(-1).name,'Fitted SCF');
});

test('mismatched routes are rejected',()=>{
  assert.throws(()=>read(r=>{delete r.execution.fitted}));
  assert.throws(()=>read(r=>{r.execution.fitted.storage='float16'}));
  assert.throws(()=>read(r=>{r.electronicSettings.integrals='conventional'}));
  assert.throws(()=>read(()=>{},{}),/integral/);
});
