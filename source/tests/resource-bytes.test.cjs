'use strict';
const {test}=require('node:test');
const assert=require('node:assert/strict');
const {readFileSync}=require('node:fs');
const vm=require('node:vm');
const read=file=>readFileSync(require.resolve('../src/'+file),'utf8');
const src=read('resource-bytes.js');
const grid=JSON.parse(read('dyson-grid.js').split('const attachmentGrid=')[1].trim().slice(0,-1));
for(const native of [true,false]){
  test('Binary decoding matches the stored grid and every byte, native='+native,()=>{
    const decoder=vm.runInNewContext((native?'':'Uint8Array.fromBase64=undefined;\n')+src+'\naetherResourceBytes',{atob});
    for(const encoded of ['',Buffer.from(Array.from({length:256},(_,i)=>i)).toString('base64'),grid.base64]){
      const result=decoder(encoded);
      assert.equal(result.byteOffset,0);
      assert.equal(result.byteLength,result.buffer.byteLength);
      assert.deepEqual(Buffer.from(result.buffer),Buffer.from(encoded,'base64'));
    }
    assert.throws(()=>decoder('invalid=???'));
  });
}
test('Offline site renders only the requested page and preserves attachment bytes',()=>{
  const body=read('package-ui.js').split('function embeddedSite(')[1].split('const onlineSite=')[0];
  const files=['<h1>Aether 日本語</h1><a href="./aether-package-starter.zip">DL</a>',
    '<a href="./aether-package.schema.json">Schema</a><a href="./aether-package-starter.zip">ZIP</a>'];
  const pages=files.map(text=>Buffer.from(text).toString('base64'));
  const assets=[['aether-package.schema.json','data:application/json;charset=utf-8,%7B%7D'],
    ['aether-package-starter.zip','data:application/zip;base64,AAEC']];
  let html,listen;
  const document={open(){},close(){},write(x){html=x},getElementById(){return {value:'ja'}},addEventListener(_,fn){listen=fn}};
  const render=vm.runInNewContext('function embeddedSite('+body+'\nembeddedSite',{document,location:{search:''},window:{scrollTo(){}},TextDecoder});
  const hits=[];
  render(pages,true,'file:///tmp/site.html','ja',s=>{hits.push(s);return Buffer.from(s,'base64')},assets);
  assert.deepEqual(hits,[pages[0]]);
  assert.match(html,/日本語/);
  assert.ok(html.includes(assets[1][1]));
  listen({target:{closest:selector=>selector==='[data-guide]'},preventDefault(){}});
  assert.deepEqual(hits,pages);
  for(const [name,data] of assets)assert.ok(html.includes('href="'+data+'" download="'+name+'"'));
});
