'use strict';
// Compare explicit NewGTO contractions with the ORCA 7 PrintBasis table.
// Named basis library contents, auxiliary tables, and the normalization used
// internally are separate evidence. Equal AO counts do not establish them.
const angular='SPDFGHI';
function verifyBasis(deck, printedBasis, {basisCount=null,dropped=null}={}) {
  if(!deck?.safe || !deck.basis?.assignments) throw Error('Validated ORCA Native input required');
  const issues=new Set(), unavailable=new Set(), printed=new Map();
  let spherical=0,cartesian=0,explicitAssignments=0,explicitPrimitives=0;
  let maxExponentDelta=0,maxCoefficientDelta=0;
  let normalizedShells=0,maxComparedCoefficientDelta=0;
  const seen=new Set(), visited=new Set();
  for(const [tag,shells] of Object.entries(printedBasis??{})){
    const key=tag.toLowerCase();
    if(printed.has(key)) issues.add('ambiguous-element-table');
    printed.set(key,shells);
  }
  if(!printed.size) unavailable.add('no-printed-orbital-table');
  if(dropped>0) issues.add('linear-dependence');
  const mismatch=(actual,expected)=>{
    // Half of the last printed decimal plus binary conversion roundoff.
    const rounding=.5e-10+2*Number.EPSILON*Math.max(Math.abs(actual),Math.abs(expected));
    return Math.abs(actual-expected)>rounding;
  };
  for(const assignment of deck.basis.assignments){
    const {el,index,orbital}=assignment,key=el.toLowerCase();
    seen.add(key);
    if(deck.atoms[index]?.el!==el) issues.add('atom-order');
    const shells=printed.get(key);
    if(orbital.shells) explicitAssignments++;
    if(!printed.size) continue;
    if(!Array.isArray(shells) || !shells.length){
      unavailable.add('missing-element-table');
      continue;
    }
    if(deck.basis.byAtom[index]?.newgto){
      // PrintBasis may only label by element. Do not infer shell-to-site
      // assignments for site overrides from one table for all sites.
      unavailable.add('need-site-resolved-table');
      continue;
    }
    for(const {type,primitives} of shells){
      const l=angular.indexOf(type);
      if(l<0 || type.length!==1 || !primitives.length) issues.add('invalid-shell');
      else {
        spherical+=2*l+1;
        cartesian+=(l+1)*(l+2)/2;
      }
      if(primitives.some((p,j)=>p.length!==3 || p[0]!==j+1 || !p.every(Number.isFinite) || p[1]<=0))
        issues.add('invalid-primitive');
    }
    if(!orbital.shells || visited.has(key)) continue;
    visited.add(key);
    if(orbital.shells.length!==shells.length){issues.add('shell-count');continue;}
    for(const [i,expected] of orbital.shells.entries()){
      const {type,primitives}=shells[i];
      if(type!==expected.angular) issues.add('shell-order');
      if(primitives.length!==expected.primitives.length){issues.add('primitive-count');continue;}
      // Some PrintBasis tables show normalized contractions. Independently
      // compute the norm from the INPUT, never fit a scale to the output.
      const p=expected.primitives;
      let norm=1;
      if(p.some((a,j)=>mismatch(primitives[j][2],a.coefficient))){
        const power=angular.indexOf(expected.angular)+1.5;
        let s=0;
        for(const a of p)for(const b of p){
          const overlap=2*Math.sqrt(a.exponent*b.exponent)/(a.exponent+b.exponent);
          s+=a.coefficient*b.coefficient*overlap**power;
        }
        if(s>0 && Number.isFinite(s) && p.every((a,j)=>!mismatch(primitives[j][2],a.coefficient/Math.sqrt(s)))){
          norm=Math.sqrt(s);
          normalizedShells++;
        }
      }
      for(const [j,{exponent,coefficient}] of expected.primitives.entries()){
        const [id,x,c]=primitives[j];
        if(id!==j+1 || !Number.isFinite(x) || !Number.isFinite(c)){issues.add('invalid-primitive');continue;}
        explicitPrimitives++;
        maxExponentDelta=Math.max(maxExponentDelta,Math.abs(x-exponent));
        maxCoefficientDelta=Math.max(maxCoefficientDelta,Math.abs(c-coefficient));
        if(mismatch(x,exponent)) issues.add('exponent');
        maxComparedCoefficientDelta=Math.max(maxComparedCoefficientDelta,Math.abs(c-coefficient/norm));
        if(mismatch(c,coefficient/norm)) issues.add('contraction-coefficient');
      }
    }
  }
  if([...printed.keys()].some(el=>!seen.has(el))) issues.add('unexpected-element-table');
  const haveCount=!unavailable.size && !issues.has('invalid-shell');
  if(haveCount && basisCount!==null && spherical!==basisCount) issues.add('spherical-AO-count');
  if(!explicitAssignments) unavailable.add('no-explicit-orbital-shells');
  return {
    verified:issues.size?false:unavailable.size?null:true,issues:[...issues,...unavailable],
    scope:'Explicit orbital shells and their element assignments at 10 printed decimal places',
    sphericalCount:haveCount?spherical:null,cartesianCount:haveCount?cartesian:null,
    explicitAssignments,explicitPrimitives,
    maxExponentDelta:explicitPrimitives?maxExponentDelta:null,
    maxCoefficientDelta:explicitPrimitives?maxCoefficientDelta:null,
    normalizedShells,maxComparedCoefficientDelta:explicitPrimitives?maxComparedCoefficientDelta:null,
    normalizationVerified:null,namedBasisVerified:null,auxiliaryBasisVerified:null,
    linearDependenceDetected:dropped===null?null:dropped>0
  };
}
module.exports={verifyBasis};
