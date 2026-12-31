'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs'), path=require('node:path');
const dbpath=require.resolve('../bridge/reference-db.cjs');
function readWith(t,change){
  const original=fs.readFileSync;
  t.mock.method(fs,'readFileSync',function(name,...args){
    const data=original.call(fs,name,...args);
    return change(path.basename(name),data);
  });
  try{
    delete require.cache[dbpath];
    return require(dbpath).load();
  }finally{
    delete require.cache[dbpath];
    fs.readFileSync.mock.restore();
  }
}
test('archived native data only pass with a matching source, database and replay check',t=>{
  const db=require(dbpath);
  const q=db.spec('H',.74,'rhf','sto-3g');
  const r=db.lookup(q);
  assert.ok(r.hit);
  assert.equal(r.driver.source,require('../docs/reference-db.json').driver.source);
  assert.equal(db.digest(q),r.digest);
  if(r.replay){
    assert.equal(r.replay.archivedSource,r.driver.source);
    assert.equal(r.replay.records,1098);
    assert.throws(()=>readWith(t,(name,data)=>{
      if(name!=='reference-db.json')return data;
      const table=JSON.parse(data);
      table.rows[0][4]+=1.e-10;
      return Buffer.from(JSON.stringify(table));
    }),/Stale database/);
    assert.throws(()=>readWith(t,(name,data)=>name==='reference-replay.json'?Buffer.from('{}'):data),/Stale database/);
  }
  for(const module of ['chem.js','molecular-symmetry.js','scf-rules.js']){
    assert.throws(()=>readWith(t,(name,data)=>name===module?data+'\n// next version':data),/Stale database/);
  }
});
