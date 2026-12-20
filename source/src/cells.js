'use strict';
;(()=>{
  const axes=['x','y','z'];
  const check=(test,msg)=>{if(!test)throw Error(msg)};
  const finite=n=>{check(Number.isFinite(n)&&Math.abs(n)<1e100,'Invalid number or division by zero.');return n};
  const funcs={SIN:Math.sin,COS:Math.cos,TAN:Math.tan,ASIN:Math.asin,ACOS:Math.acos,ATAN:Math.atan,SQRT:Math.sqrt,ABS:Math.abs,RADIANS:a=>a*Math.PI/180,DEGREES:a=>a*180/Math.PI};
  const reduce={SUM:a=>a.reduce((n,x)=>n+x,0),AVERAGE:a=>reduce.SUM(a)/a.length,MIN:a=>Math.min(...a),MAX:a=>Math.max(...a)};
  const ref=/^[ABC][1-9]\d{0,2}$/;
  function value(source,old=0,get=()=>{throw Error('Use cell references in the coordinate sheet.')}){
    check(typeof source==='string'&&source.length<=180,'Use up to 180 characters.');
    let text=source.normalize('NFKC').trim().toUpperCase().replace(/−/g,'-').replace(/×/g,'*').replace(/÷/g,'/');
    if(/^[+*/]/.test(text))text='OLD'+text;
    if(text.startsWith('='))text=text.slice(1);
    const tokens=text.match(/(?:\d+\.?\d*|\.\d+)(?:E[+-]?\d+)?|[A-Z]+\d*|[^\s]/g)||[];
    check(tokens.length&&tokens.length<110,'Check the formula length.');
    let i=0;
    const eat=k=>tokens[i]===k?(i++,true):false;
    function atom(){
      const k=tokens[i++];
      if(k==='('){const n=sum();check(eat(')'),'Missing ).');return n}
      if(k==='OLD')return finite(old);
      if(k==='PI'){if(eat('('))check(eat(')'),'PI takes no arguments.');return Math.PI}
      if(ref.test(k))return get(k);
      if(Object.hasOwn(funcs,k)||Object.hasOwn(reduce,k)){
        check(eat('('),'Expected ( after '+k);
        const a=[];
        do{
          if(ref.test(tokens[i])&&tokens[i+1]===':'){
            const l=tokens[i],r=tokens[i+2];i+=3;check(ref.test(r),'Check cell range.');
            const x=l.charCodeAt(0),y=r.charCodeAt(0);
            check(+r.slice(1)>=+l.slice(1)&&x<=y&&+r.slice(1)<=256,'Invalid cell range.');
            for(let j=+l.slice(1);j<=+r.slice(1);j++)for(let c=x;c<=y;c++)a.push(get(String.fromCharCode(c)+j));
          }else a.push(sum());
        }while(eat(','));
        check(eat(')'),'Check the arguments to '+k);
        if(Object.hasOwn(reduce,k))return finite(reduce[k](a));
        check(a.length===1,k+' takes a single value.');return finite(funcs[k](a[0]));
      }
      check(k&&/^[\d.]/.test(k),'Unknown token '+(k||'at end of formula'));return finite(Number(k));
    }
    function unary(){
      if(eat('-'))return -unary();if(eat('+'))return unary();
      const n=atom();return eat('^')?finite(n**unary()):n;
    }
    function product(){let n=unary();for(;;){if(eat('*'))n=finite(n*unary());else if(eat('/'))n=finite(n/unary());else return n}}
    function sum(){let n=product();for(;;){if(eat('+'))n=finite(n+product());else if(eat('-'))n=finite(n-product());else return n}}
    const n=sum();check(i===tokens.length,'Unexpected input in formula.');return finite(n);
  }
  const key=(i,j)=>'ABC'[j]+(i+1);
  function solve(atoms,cells){
    check(Array.isArray(atoms)&&atoms.length>0&&atoms.length<=256&&cells&&typeof cells==='object'&&!Array.isArray(cells),'Invalid coordinate sheet.');
    const cache=new Map(),pending=new Set();let visits=0;
    for(const k of Object.keys(cells))check(ref.test(k)&&+k.slice(1)<=atoms.length,'Unknown cell '+k);
    function get(k){
      if(++visits>60000)throw Error('Too many cell references.');
      if(cache.has(k))return cache.get(k);
      check(!pending.has(k),'Circular reference at '+k);
      check(pending.size<=80,'Reference chain is too long.');
      const atom=atoms[Number(k.slice(1))-1];check(atom,'Unknown cell '+k);
      pending.add(k);
      const n=finite(atom[axes[k.charCodeAt(0)-65]]);
      const v=Object.hasOwn(cells,k)?value(cells[k],n,get):n;
      check(Math.abs(v)<=10000,k+' exceeds 10,000 Å.');
      pending.delete(k);cache.set(k,v);
      return v;
    }
    return atoms.map((a,i)=>({el:a.el,x:get(key(i,0)),y:get(key(i,1)),z:get(key(i,2))}));
  }
  function validate(cells,atoms){
    const solved=solve(atoms,cells);check(solved.every((a,i)=>Molecule.distance(a,atoms[i])<1e-8),'Saved formulas and coordinates disagree.');
    return structuredClone(cells);
  }
  function rotate(atoms,selected,axis,angle,origin){
    const ids=selected?.length?[...new Set(selected)]:atoms.map((_,i)=>i);
    check(ids.every(i=>Number.isInteger(i)&&i>=0&&i<atoms.length)&&axes.includes(axis)&&Number.isFinite(angle),'Invalid rotation.');
    const center=origin||axes.map(k=>ids.reduce((a,i)=>a+atoms[i][k],0)/ids.length);
    check(center.length===3&&center.every(Number.isFinite),'Invalid center.');
    const a=angle*Math.PI/180,c=Math.cos(a),s=Math.sin(a),j=axes.indexOf(axis),u=(j+1)%3,v=(j+2)%3;
    return atoms.map((p,i)=>{
      if(!ids.includes(i))return {...p};
      const x=p[axes[u]]-center[u],y=p[axes[v]]-center[v];
      return {...p,[axes[u]]:center[u]+x*c-y*s,[axes[v]]:center[v]+x*s+y*c};
    });
  }
  globalThis.CellMath=Object.freeze({key,value,solve,validate,rotate});
})();
