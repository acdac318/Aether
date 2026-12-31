'use strict';
const {test}=require('node:test');
const assert=require('node:assert/strict');
const {readFileSync}=require('node:fs');
const vm=require('node:vm');
const {resolve}=require('node:path');
function load(file){return readFileSync(resolve(__dirname,'..',file),'utf8')}
require('../src/model.js');
const reader=vm.runInThisContext(load('tools/database.js')+'\ndatabaseReader()');
const locales=require('../tools/database-locales.json');
const rows=reader.native(require('../docs/reference-db.json'),require('../docs/reference-check.json'));
const water={format:'aether.calculation.v1',name:'Water',input:{atoms:Molecule.library.find(r=>r.name==='Water').atoms,
  method:'Example/MP2',basisSet:'my-basis'},energy:-1,unit:'Ha'};
test('native archive retains all records and independent comparisons for every language',()=>{
  assert.equal(Object.keys(locales).length,10);
  for(const [code,labels] of Object.entries(locales)){
    assert.deepEqual(Object.keys(labels).sort(),Object.keys(locales.en).sort());
    assert.match(labels.prompt,/results\.json/);
    const index=reader.index(rows,labels);
    assert.deepEqual(reader.search(index,'').map(g=>[g.title,g.rows.length]),[[labels.H2,606],[labels.LiH,306],[labels.HF,186]],code);
    assert.ok(index.every(item=>item.text===null));
    const [group]=reader.search(index,'H₂ MP2 6-31G 0.74');
    assert.ok(index.every(item=>typeof item.text==='string'));
    assert.equal(group.rows.length,1);
    assert.equal(group.rows[0].comparison.unit,'Ha');
    assert.ok(group.rows[0].comparison.engine.includes('PySCF'));
    assert.equal(reader.search(index,labels.HF)[0].formula,'HF');
  }
  assert.ok(rows.every(row=>Number.isFinite(row.comparison.delta)));
});
test('arbitrary methods, molecules, JSON arrays and legacy JSONL',()=>{
  const legacy={format:'aether.catalog-row.v1',spec:{atoms:water.input.atoms,method:'custom/CC',basis:'custom'},result:{energy:-2},digest:'a'.repeat(64)};
  const mixed=reader.parse([water,legacy].map(r=>JSON.stringify(r)).join('\n'));
  const index=reader.index(mixed,locales.ja);
  assert.equal(reader.search(index,'水 custom/CC')[0].rows[0].energy,-2);
  assert.equal(reader.search(index,'H2O Example/MP2 my-basis')[0].rows[0].packet.name,'Water');
  assert.equal(reader.parse(JSON.stringify(rows)).length,1098);
  const other={...water,input:{method:'NoBasis',atoms:Molecule.library[0].atoms},name:'Ethanol'};
  const variants=reader.parse(JSON.stringify([other,{...other,name:'Another isomer'}]));
  assert.equal(reader.search(reader.index(variants,locales.en),'C2H6O').length,2);
  for(const data of [[],[water,null],{...legacy,digest:'bad'},{...water,unit:'eV'},{...water,energy:'0'},
      {...water,input:{method:'bad',atoms:[{el:'<x>',x:0,y:0,z:0}]}}]){
    assert.throws(()=>reader.parse(JSON.stringify(data)));
  }
});
test('public GitHub files only, no credentials, reviews pinned to commits',()=>{
  const blob='https://github.com/a/repo/blob/main/one/two.jsonl',raw='https://raw.githubusercontent.com/a/repo/main/one/two.jsonl';
  assert.equal(reader.github(blob).raw,raw);
  assert.equal(reader.github(raw).page,blob);
  for(const url of [blob+'?token=x',blob+'#a',blob+'.exe',blob.replace('https','http'),
      blob.replace('github.com','github.com.example.com'),blob.replace('github.com','name@github.com'),
      blob.replace('/blob/','/raw/'),blob.replace('two','%2ftwo')])assert.throws(()=>reader.github(url));
  for(const {url} of require('../docs/database-sources.json').sources)
    assert.match(reader.github(url).ref,/^[0-9a-f]{40}$/);
});
test('GitHub preview loads only JSON and limits the bytes read',async t=>{
  const url='https://github.com/example/records/blob/main/collection.json';
  const mock=t.mock.method(global,'fetch',async()=>new Response(JSON.stringify(water)));
  const result=await reader.download(url);
  const [remote,options]=mock.mock.calls[0].arguments;
  assert.equal(remote,'https://raw.githubusercontent.com/example/records/main/collection.json');
  assert.equal(options.credentials,'omit');
  assert.equal(options.redirect,'error');
  assert.equal(options.referrerPolicy,'no-referrer');
  assert.equal(reader.parse(result.text)[0].formula,'H2O');
  mock.mock.mockImplementation(async()=>new Response('[]',{headers:{'Content-Length':String(reader.limit+1)}}));
  await assert.rejects(reader.download(url));
});
