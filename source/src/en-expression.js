// A deliberately small TeX grammar. It produces both a MathML tree and a
// numeric evaluator from the same parse. No scripts, URLs, macros or HTML.
;(function(){
'use strict';
const standard=String.raw`\frac{|V|^2}{\max(|E-D|,\epsilon)}`;
function parse(input){
  if(typeof input!=='string'||input.length>240)throw Error('length');
  let s=input.replace(/\\(?:left|right|,|;|!|quad|:)/g,'').replace(/\\(?:lvert|rvert|vert)/g,'|')
    .replace(/\\(?:cdot|times)/g,'*').replace(/\\div/g,'/').replace(/\\varepsilon|ε/g,'\\epsilon')
    .replace(/[−–]/g,'-').replace(/[×·]/g,'*').replace(/²/g,'^2').replace(/\s/g,'');
  const list=[];
  while(s){
    const t=s.match(/^(?:\\?[a-zA-Z]+|(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?|[-+*/^(){}|,])/);
    if(!t||list.length>=120)throw Error('token');
    list.push(t[0].replace(/^\\/,''));s=s.slice(t[0].length);
  }
  let pos=0,depth=0;
  const peek=()=>list[pos],take=t=>{if(list[pos++]!==t)throw Error('syntax')};
  const item=(html,fn)=>({html,fn}),wrap=t=>'<mrow>'+t+'</mrow>';
  function binary(a,b,op){
    const fx={'+':(x,y)=>x+y,'-':(x,y)=>x-y,'*':(x,y)=>x*y,'/':(x,y)=>x/y,'^':Math.pow}[op];
    let h=op==='^'?'<msup>'+a.html+b.html+'</msup>':op==='/'?'<mfrac>'+a.html+b.html+'</mfrac>':
            wrap(a.html+'<mo>'+({'*':'·','-':'−'}[op]||op)+'</mo>'+b.html);
    return item(h,v=>fx(a.fn(v),b.fn(v)));
  }
  function atom(){
    const t=list[pos++];
    if(t==='('||t==='{'||t==='|'){
      const a=expr();
      take(t==='('?')':t==='{'?'}':'|');
      if(t==='{')return item(wrap(a.html),a.fn);
      if(t==='|')return item(wrap('<mo>|</mo>'+a.html+'<mo>|</mo>'),v=>Math.abs(a.fn(v)));
      return item(wrap('<mo>(</mo>'+a.html+'<mo>)</mo>'),a.fn);
    }
    if(t==='frac'||t==='dfrac'||t==='tfrac'){
      take('{');const a=expr();take('}');take('{');const b=expr();take('}');
      return binary(a,b,'/');
    }
    if(['V','E','D','d','r','epsilon'].includes(t))return item('<mi>'+(t==='epsilon'?'ε':t)+'</mi>',v=>v[t]);
    if(t&&/^[\d.]/.test(t)&&Number.isFinite(+t))return item('<mn>'+t+'</mn>',()=>+t);
    if(['max','min','sqrt','abs','exp','ln','log'].includes(t)){
      const op=peek();
      if(op!=='('&&op!=='{')throw Error('syntax');
      pos++;
      const a=expr();let b=null;
      if(t==='max'||t==='min'){take(',');b=expr()}
      take(op==='('?')':'}');
      const h=t==='sqrt'?'<msqrt>'+a.html+'</msqrt>':wrap('<mi>'+t+'</mi><mo>(</mo>'+a.html+
        (b?'<mo>,</mo>'+b.html:'')+'<mo>)</mo>');
      const fn=t==='ln'?Math.log:Math[t];
      return item(h,b?v=>fn(a.fn(v),b.fn(v)):v=>fn(a.fn(v)));
    }
    throw Error('token');
  }
  function expr(level=0){
    if(++depth>24)throw Error('length');
    let a;
    if(peek()==='-'||peek()==='+'){
      const neg=list[pos++]==='-',z=expr(3);
      a=neg?item(wrap('<mo>−</mo>'+z.html),v=>-z.fn(v)):z;
    }else a=atom();
    while(pos<list.length){
      let t=peek(),implicit=t==='('||t==='{'||/^[A-Za-z]/.test(t);
      if(implicit)t='*';
      const power={'+':1,'-':1,'*':2,'/':2,'^':4}[t];
      if(!Number.isInteger(power)||power<level)break;
      if(!implicit)pos++;
      a=binary(a,expr(t==='^'?power:power+1),t);
    }
    depth--;return a;
  }
  const ast=expr();
  if(pos!==list.length)throw Error('syntax');
  return {math:'<math display="block" xmlns="http://www.w3.org/1998/Math/MathML">'+ast.html+'</math>',
    score:v=>{const x=ast.fn(v);if(!Number.isFinite(x)||x<0)throw Error('domain');return x}};
}
globalThis.ENExpression=Object.freeze({standard,parse});
})();

