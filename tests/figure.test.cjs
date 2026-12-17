'use strict';
const {test}=require('node:test'),assert=require('node:assert/strict'),zlib=require('node:zlib'),vm=require('node:vm');
require('../src/model.js');require('../src/figure.js');
const m=Molecule.library[0],water=Molecule.library[1],s={resolution:[216,139],samples:4,tile:35,seed:9001};
test('camera and materials accept the requested style and reject unknown or infeasible fields',()=>{
  const a=Figure.validate({renderer:'pathtracing',resolution:[7680,4320],projection:'orthographic',material:{roughness:.48,metallic:.05},atoms:{H:'#B6BDC6',C:'#34383E',N:'#336AC4',O:'#D74750'},lighting:'soft_studio',ambient_occlusion:true});
  assert.deepEqual(Figure.validate(a),a);
  for(const x of [{bad:true},{renderer:'raycast'},{lighting:{direction:[0,0,0]}},{material:{metallic:2}},{camera:{pan:[NaN,2]}},{resolution:[8192,8192]},{samples:10000},{atoms:{H:'url(http://x)'}},{atoms:JSON.parse('{"__proto__":{}}')}])assert.throws(()=>Figure.validate(x));
  assert.throws(()=>Figure.prepare({atoms:[{el:'C',x:0,y:Infinity,z:0}]},s));
  assert.throws(()=>Figure.prepare({...m,links:[[0,300]]},s));
});
test('tile size, worker execution and work order do not alter a pixel',()=>{
  const a=Figure.render(m,s),b=Figure.render(m,{...s,tile:128});
  assert.deepEqual(a,b);
  const scene=Figure.prepare(m,s),received=[];
  const ctx=vm.createContext({postMessage:v=>received.push(v)});
  vm.runInContext(Figure.workerSource(),ctx);
  ctx.onmessage({data:{scene}});
  const index=scene.tiles.findIndex(t=>t.y>0&&t.x>40);
  ctx.onmessage({data:{index}});
  assert.deepEqual(Array.from(received[0].rgba),Array.from(Figure.trace(scene,scene.tiles[index])));
  for(const k of [{samples:1},{bounces:1},{ambient_occlusion:false},{camera:{rotation:[0,90,20]}},{projection:'perspective'},{lighting:{power:.2}},{material:{metallic:.8}},{atoms:{O:'#555555'}}])assert.notDeepEqual(Figure.render(m,{...s,...k}).data,a.data);
});
test('multiple panels share scale, transparency and projection',()=>{
  const p=Figure.prepare([m,water],{...s,background:'transparent',camera:{span:5}});
  assert.equal(p.panels.length,2);assert.equal(p.scale,108/5);
  const {data}=Figure.render([m,water],{...s,background:'transparent'});
  assert.equal(data[3],0);
  for(const k of [0,1]){
    let count=0;
    for(let y=0;y<139;y++)for(let x=108*k;x<108*(k+1);x++)if(data[4*(y*216+x)+3])count++;
    assert(count>100);
  }
});
test('PNG zlib payload, physical dimensions, SVG escaping and PDF xref',async()=>{
  const pub={publication:{width_mm:89,title:'<Figure> (A)',labels:'element'}},spec={...s,...pub};
  const png=Buffer.from(await Figure.png(water,spec));
  assert.equal(png.readUInt32BE(16),216);assert.equal(png.readUInt32BE(20),139);
  const p=png.indexOf('pHYs');assert.equal(png.readUInt32BE(p+4),Math.round(216000/89));
  const i=png.indexOf('IDAT'),raw=zlib.inflateSync(png.subarray(i+4,i+4+png.readUInt32BE(i-4)));
  const ref=Figure.render(water,spec).data;
  for(let j=0;j<139;j++){
    const row=raw.subarray(j*865+1,(j+1)*865);
    for(let k=4;k<864;k++)row[k]=(row[k]+row[k-4])&255;
    assert(row.equals(Buffer.from(ref.subarray(j*864,(j+1)*864))));
  }
  const svg=Figure.svg(water,spec);assert.match(svg,/&lt;Figure&gt;/);assert.equal(svg.match(/<circle/g).length,3);
  assert(!svg.includes('<image'));
  const pdf=Buffer.from(Figure.pdf(water,spec)).toString('ascii');
  const idx=Number(pdf.match(/startxref\n(\d+)/)[1]);
  assert.equal(pdf.slice(idx,idx+4),'xref');
  assert(!pdf.includes('/Image'));
  assert.throws(()=>Figure.pdf(m,{...s,publication:{title:'水'}}));
});
