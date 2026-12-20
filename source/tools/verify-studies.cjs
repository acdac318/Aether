// Recheck measured quantities, ignoring clocks. Files are parsed as data only.
'use strict';
const fs=require('node:fs'), path=require('node:path'), assert=require('node:assert/strict');
const {createHash}=require('node:crypto');
const name='REPRODUCTIONS.json';
const read=file=>JSON.parse(fs.readFileSync(file,'utf8'));
const root=[__dirname,path.resolve(__dirname,'../docs'),path.resolve(__dirname,'../../docs')]
  .find(folder=>fs.existsSync(path.join(folder,name)));
const tolerances={'Ha':1e-9,'cm⁻¹':1e-5,'meV':1e-4,'eV':1e-6,t:1e-9,'S/ℏ':1e-6,ratio:1e-7,fraction:1e-8};
function compare(stored,actual){
  assert.equal(stored.schema,'aether.reproductions.v1');
  for(const key of ['schema','version','sourceSHA256','waterSHA256'])assert.deepEqual(actual[key],stored[key],key);
  const near=(a,b,t,label)=>assert.ok(Number.isFinite(a)&&Number.isFinite(b)&&Math.abs(a-b)<=t,label+' · '+a+' vs '+b);
  assert.equal(actual.entries.length,stored.entries.length);
  for(const [i,e] of actual.entries.entries()){
    const ref=stored.entries[i];
    for(const key of ['id','title','quantity','unit','comparison','sources'])assert.deepEqual(e[key],ref[key],key);
    const eps=tolerances[e.unit];
    assert.ok(eps>0);
    near(e.calculated,ref.calculated,eps,e.title);
    if(ref.reference===null){
      assert.equal(e.reference,null);
      assert.equal(e.difference,null);
    }else{
      near(e.reference,ref.reference,eps,e.title+' comparator');
      near(e.difference,e.calculated-e.reference,1e-13,e.title+' arithmetic');
    }
  }
  const a=actual.records,b=stored.records;
  const checks=(key,n,field,tolerance)=>{
    const rows=a[key].result;
    assert.equal(rows.length,n,key);
    for(const [i,item] of rows.entries()){
      assert.equal(item.converged,true);
      assert.deepEqual(item.input,b[key].result[i].input);
      near(item[field],b[key].result[i][field],tolerance,key+' '+i);
    }
    return rows;
  };
  for(const item of checks('molecular',8,'energyHa',1e-9))
    near(item.absErrorHa,Math.abs(item.energyHa-item.referenceHa),1e-14,'water energy difference');
  for(const item of checks('solid',4,'shiftMeV',1e-4))assert.equal(item.physical,'unresolved');
  for(const iso of ['H','D']){
    const values=data=>data.vibrations.result.at(-1)[iso].fundamentalsCm;
    assert.equal(values(a).length,3);
    values(a).forEach((x,i)=>near(x,values(b)[i],1e-5,'water '+iso+' '+i));
  }
  const lines=a.rotation.comparison.lines;
  assert.equal(lines.length,9);
  assert.equal(lines.filter(row=>row.referenceBO!=null).length,7);
  lines.forEach((row,i)=>{
    const ref=b.rotation.comparison.lines[i];
    for(const k of ['species','J','referenceBO','experiment'])assert.equal(row[k],ref[k]);
    near(row.calculatedBO,ref.calculatedBO,1e-5,'rotational interval');
  });
  const q=a.electronic;
  near(q.result.energy-q.nuclearRepulsionHa,q.electronicHa,1e-13,'remove nuclear repulsion');
  near(q.electronicHa,q.direct.electronicHa,1e-9,'Jordan-Wigner');
  near(q.electronicHa,q.paper.referenceElectronicHa,5e-9,'printed precision');
  return {passed:true,observables:actual.entries.length,scope:'Numerical replay. Timing and experimental accuracy are separate.',tolerances};
}
if(require.main===module){
  if(!root||process.argv.length>3)throw Error('Use verify-studies.cjs [new-study/REPRODUCTIONS.json] with the reference files beside the script or in docs.');
  const reference=read(path.join(root,name));
  const water=fs.readFileSync(path.join(root,'water-replay.json'),'utf8').replace(/\r\n/g,'\n');
  assert.equal(createHash('sha256').update(water).digest('hex'),reference.waterSHA256);
  const fresh=process.argv[2];
  console.log(JSON.stringify({mode:fresh?'compare with supplied run':'check saved data only',...compare(reference,fresh?read(fresh):reference)}));
}
module.exports=compare;
