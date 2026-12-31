'use strict';
const {test}=require('node:test');
const assert=require('node:assert/strict');
const {parseHessian,compareModes,compareIRC}=require('../bridge/orca-modes.cjs');

const block=(columns=false)=>[columns?'3 3':'3','0 1','0 1D+00 0','1 0 1','2 0 0',
  '2','0 0','1 0','2 1'].join('\n');
const text=['$orca_hessian_file','$hessian',block(),'$vibrational_frequencies','3','0 0','1 -12','2 23',
  '$normal_modes',block(true),'# Coordinates in bohr','$atoms','1','H 1.008 1 2 3','$end'].join('\n');

test('split columns, D exponents, units and imaginary indices',()=>{
  const r=parseHessian(text);
  assert.deepEqual(r.imaginary,[1]);
  assert.equal(r.atoms[0].x,.529177210903);
  assert.deepEqual(r.hessian,[[1,0,0],[0,1,0],[0,0,1]]);
  assert.equal(r.maxAsymmetry,0);
  assert.deepEqual(r.frequencies,[0,-12,23]);
});
test('reject missing or repeated sections, malformed dimensions and nonfinite values',()=>{
  for (const bad of [text.replace('0 1\n','0 2\n'),text.replace('1 -12','2 -12'),
    text.replace('3 3','3 2'),text.replace('1D+00','Infinity'),text.replace('1.008','0'),
    text.replace('1 0 1','1 0'),text.replace('$normal_modes','$other'),text+'\n$atoms'])
    assert.throws(()=>parseHessian(bad));
});
test('signed displacement changes and reordering never reuse a target mode',()=>{
  const left=parseHessian(text),right=parseHessian(text);
  right.modes=[[0,0,0],[0,0,-2],[0,-1,0]];
  right.frequencies=[0,23,-11];
  const r=compareModes(left,right);
  assert.deepEqual(r.matches.map(m=>m.right),[2,1]);
  assert.deepEqual(r.matches.map(m=>m.sign),[-1,-1]);
  assert.ok(r.matches[0].bothImaginary);
  assert.equal(r.minAbsOverlap,1);
  assert.equal(r.maxDeltaCm,1);
  right.modes[1]=[0,.9,.1];
  assert.equal(new Set(compareModes(left,right).matches.map(m=>m.right)).size,2);
  right.atoms[0].mass=2;
  assert.equal(compareModes(left,right).comparable,false);
});
const frame=d=>[{el:'C',x:0,y:0,z:0},{el:'H',x:1,y:0,z:0},
  {el:'F',x:0,y:1,z:0},{el:'O',x:0,y:0,z:d}];
const turn=a=>a.map(({el,x,y,z})=>({el,x:-y+6,y:x+7,z:z-2}));
test('IRC allows proper rigid motion and either direction',()=>{
  const x=frame(2),y=frame(3);
  assert.equal(compareIRC(turn(x),turn(y),x,y,1e-7).assignment,'forward-reactant');
  assert.equal(compareIRC(turn(y),turn(x),x,y,1e-7).assignment,'forward-product');
});
test('IRC rejects missing tolerance, reflection, element reorder, ambiguity and endpoint mismatch',()=>{
  const x=frame(2),y=frame(3);
  assert.throws(()=>compareIRC(x,y,x,y));
  assert.equal(compareIRC(frame(-2),y,x,y,1e-6).matched,false);
  assert.equal(compareIRC(x,y,y,y,1e-6).matched,false);
  assert.equal(compareIRC(x,y,x.slice().reverse(),y,1e-6).reason,'atom-order');
  assert.equal(compareIRC(x,x,x,x,1e-6).reason,'ambiguous');
  assert.equal(compareIRC(x,frame(3.01),x,y,.001).matched,false);
});
