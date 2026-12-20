/* Local structure suggestions and neutral 2D sketches. Coordinates are
 * starting guesses, not force-field or electronic minima. No database lookup.
 * SMILES subset based on https://www.daylight.com/dayhtml/doc/theory/theory.smiles.html
 */
'use strict';
;(()=>{
  const valence=Object.freeze({C:4,N:3,O:2,F:1,Cl:1,Br:1,I:1,S:2,P:3,B:3,Si:4,H:1});
  const MAX=48,MAX_TOTAL=160;
  const check=(v,m)=>{if(!v)throw Error(m)};
  const catalog={
    H2O:[['Water','O']],H2:[['Hydrogen','[H][H]']],O2:[['Oxygen','O=O']],N2:[['Nitrogen','N#N']],
    F2:[['Fluorine','FF']],Cl2:[['Chlorine','ClCl']],HF:[['Hydrogen fluoride','F']],HCl:[['Hydrogen chloride','Cl']],
    H2O2:[['Hydrogen peroxide','OO']],H2S:[['Hydrogen sulfide','S']],NH3:[['Ammonia','N']],PH3:[['Phosphine','P']],
    CO2:[['Carbon dioxide','O=C=O']],CO:[['Carbon monoxide','[C-]#[O+]']],HCN:[['Hydrogen cyanide','C#N']],
    CH4:[['Methane','C']],CH4O:[['Methanol','CO']],CH2O:[['Formaldehyde','C=O']],CH2O2:[['Formic acid','C(=O)O']],
    C2H2:[['Acetylene','C#C']],C2H4:[['Ethylene','C=C']],C2H6:[['Ethane','CC']],
    C2H6O:[['Ethanol','CCO'],['Dimethyl ether','COC']],
    C2H4O:[['Acetaldehyde','CC=O'],['Ethylene oxide','C1CO1'],['Vinyl alcohol','C=CO']],
    C2H4O2:[['Acetic acid','CC(=O)O'],['Methyl formate','COC=O'],['Glycolaldehyde','OCC=O']],
    C2H6O2:[['Ethylene glycol','OCCO'],['Dimethyl peroxide','COOC']],
    C2H7N:[['Ethylamine','CCN'],['Dimethylamine','CNC']],
    C3H6O:[['Acetone','CC(=O)C'],['Propanal','CCC=O'],['Allyl alcohol','C=CCO'],['Propylene oxide','CC1CO1']],
    C3H8O:[['Propan-1-ol','CCCO'],['Propan-2-ol','CC(O)C'],['Methoxyethane','COCC']],
    C4H10:[['Butane','CCCC'],['2-Methylpropane','CC(C)C']],
    C4H10O:[['Butan-1-ol','CCCCO'],['Butan-2-ol','CCC(O)C'],['2-Methylpropan-1-ol','CC(C)CO'],['tert-Butanol','CC(C)(C)O'],['Diethyl ether','CCOCC'],['1-Methoxypropane','COCCC'],['2-Methoxypropane','COC(C)C']],
    C5H12:[['Pentane','CCCCC'],['2-Methylbutane','CC(C)CC'],['2,2-Dimethylpropane','CC(C)(C)C']],
    C6H6:[['Benzene','c1ccccc1'],['Hexa-1,5-diyne','C#CCCC#C']],
    C13Cl2:[['1,7-C₁₃Cl₂','ClC1=C=C=C=C=C=C(Cl)C#CC#CC#C1']],
    C13H2:[['1,7-C₁₃H₂','C1=C=C=C=C=C=CC#CC#CC#C1']],
    C11Cl2:[['1,5-C₁₁Cl₂','ClC1=C=C=C=C(Cl)C#CC#CC#C1']],
    C6H6O:[['Phenol','Oc1ccccc1']],C6H7N:[['Aniline','Nc1ccccc1']],
    C6H12:[['Cyclohexane','C1CCCCC1'],['Hex-1-ene','C=CCCCC'],['Methylcyclopentane','CC1CCCC1']],
    C6H12O6:[['Aldohexose (open chain)','O=CC(O)C(O)C(O)C(O)CO'],['Ketohexose (open chain)','OCC(=O)C(O)C(O)C(O)CO']],
    C7H8:[['Toluene','Cc1ccccc1'],['Cycloheptatriene','C1=CC=CC=CC1']],
    C8H10:[['Ethylbenzene','CCc1ccccc1'],['o-Xylene','Cc1ccccc1C'],['m-Xylene','Cc1cccc(C)c1'],['p-Xylene','Cc1ccc(C)cc1']],
    C5H5N:[['Pyridine','n1ccccc1']],C10H8:[['Naphthalene','c1ccc2ccccc2c1']],
    C2H5NO2:[['Glycine (neutral)','NCC(=O)O']],C3H7NO2:[['Alanine (neutral)','NC(C)C(=O)O']],
    CH4N2O:[['Urea','NC(=O)N']],C2H3N:[['Acetonitrile','CC#N']],C2H5Cl:[['Chloroethane','CCCl']],
    CHCl3:[['Chloroform','ClC(Cl)Cl']],CCl4:[['Carbon tetrachloride','ClC(Cl)(Cl)Cl']]
  };
  const names={
    CH3OH:['Methanol','CO'],HCHO:['Formaldehyde','C=O'],CH3CHO:['Acetaldehyde','CC=O'],
    HCOOH:['Formic acid','C(=O)O'],CH3COOH:['Acetic acid','CC(=O)O'],CH3CO2H:['Acetic acid','CC(=O)O'],
    CH3CH2OH:['Ethanol','CCO'],C2H5OH:['Ethanol','CCO'],HOCH2CH3:['Ethanol','CCO'],
    CH3OCH3:['Dimethyl ether','COC'],CH3COCH3:['Acetone','CC(=O)C'],
    '(CH3)2CO':['Acetone','CC(=O)C'],CH3CN:['Acetonitrile','CC#N'],CH3NH2:['Methylamine','CN'],
    C6H5OH:['Phenol','Oc1ccccc1'],C6H5CH3:['Toluene','Cc1ccccc1'],C6H5NH2:['Aniline','Nc1ccccc1'],
    C6H5COOH:['Benzoic acid','O=C(O)c1ccccc1'],C6H5Cl:['Chlorobenzene','Clc1ccccc1'],
    'NH2CH2COOH':['Glycine (neutral)','NCC(=O)O'],'CO(NH2)2':['Urea','NC(=O)N'],
    '(C2H5)2O':['Diethyl ether','CCOCC'],'CH3CH2OCH2CH3':['Diethyl ether','CCOCC']
  };
  function formulaOf(atoms){
    return Molecule.counts(atoms).map(([element,n])=>element+(n===1?'':n)).join('');
  }
  function candidatesFor(text){
    if(Object.hasOwn(catalog,text))return catalog[text];
    const hit=/^C([1-9]\d?)H([1-9]\d?)(O2|O)?$/.exec(text);
    if(!hit)return null;
    const c=+hit[1],h=+hit[2];
    if(c<2||c>24)return null;
    const chain='C'.repeat(c),short=chain.slice(1);
    if(!hit[3]&&h===2*c+2)return [['Linear alkane',chain],...(c>=4?[['Branched alkane','CC(C)'+chain.slice(3)]]:[])];
    if(!hit[3]&&h===2*c)return [['Terminal alkene','C='+short],...(c>=3?[['Cycloalkane','C1'+short+'1']]:[])];
    if(!hit[3]&&h===2*c-2)return [['Terminal alkyne','C#'+short]];
    if(hit[3]==='O'&&h===2*c+2)return [['Primary alcohol',chain+'O'],['Methyl ether','CO'+short]];
    if(hit[3]==='O'&&h===2*c)return [['Aldehyde',chain+'=O'],...(c>2?[['Ketone','CC(=O)'+chain.slice(2)]]:[])];
    if(hit[3]==='O2'&&h===2*c)return [['Carboxylic acid',chain+'(=O)O'],['Formate ester','O=CO'+short]];
    return null;
  }
  function validate(graph,connected=true){
    const {atoms,links}=graph;
    check(Array.isArray(atoms)&&atoms.length>0&&atoms.length<=MAX,'Draw between 1 and 48 atoms before adding hydrogen.');
    check(atoms.every(a=>a&&Object.hasOwn(valence,a.el)),'Supported elements: H, B, C, N, O, F, Si, P, S, Cl, Br and I.');
    const bonds=Builder.validate(atoms,links);
    const used=atoms.map(()=>0),neighbors=atoms.map(()=>[]);
    for(const [i,j,k] of bonds){used[i]+=k;used[j]+=k;neighbors[i].push(j);neighbors[j].push(i)}
    const carbonMonoxide=atoms.length===2&&atoms[0].el==='C'&&atoms[1].el==='O'&&bonds[0]?.[2]===3;
    const missing=atoms.map((a,i)=>{
      const charge=a.charge||0;
      check(Number.isInteger(charge)&&Math.abs(charge)<=1&&(!charge||['C','N','O','B','S','P','Cl','F','Br','I'].includes(a.el)),'Check formal charge.');
      const h=carbonMonoxide?0:valence[a.el]+(a.el==='C'?-Math.abs(charge):a.el==='B'?-charge:charge)-used[i];
      check(h>=0,'Too many bonds at '+a.el+(i+1)+'. Reduce a bond order or remove a bond.');
      return a.el==='H'?0:h;
    });
    const joined=new Set([0]);
    for(const i of joined)for(const j of neighbors[i])joined.add(j);
    if(connected)check(joined.size===atoms.length,'Connect all atoms into one molecule or remove isolated fragments.');
    return {bonds,missing,neighbors,carbonMonoxide};
  }
  function expand(text){
    let out=text.replace(/^H([23]?)([NOS])/,'$2H$1');
    out=out.replace(/^\((CH3|CH3CH2)\)([234])([CNOS](?:H[1-3]?)?)/,(_,unit,n,center)=>
      center+('('+(unit==='CH3'?'CH3':'CH2CH3')+')').repeat(+n));
    out=out.replace(/\(([A-Za-z0-9]+)\)([1-9]\d?)/g,(_,unit,n)=>{
      check(+n<=24,'A repeated group may contain at most 24 copies.');
      const linear=['CH2','CH2CH2','CH2O','OCH2','CH2CH2O','OCH2CH2'].includes(unit);
      return (linear?unit:'('+unit+')').repeat(+n);
    });
    return out.replace(/COO(?=H|C)/g,'C(=O)O').replace(/CO(?=C)/g,'C(=O)');
  }
  function parseLine(text,condensed){
    if(text==='[C-]#[O+]')return {atoms:[{el:'C'},{el:'O'}],links:[[0,1,3]]};
    const src=condensed?expand(text):text.replaceAll('[H]','H');
    const atoms=[],links=[],branches=[],rings=new Map(),aromatic=[],hcount=[],flex=[];
    let i=0,previous=-1,order=0;
    function bond(a,b,k){
      check(a!==b&&!links.some(([u,v])=>a===u&&b===v||a===v&&b===u),'Duplicate bond or invalid ring closure.');
      if(!k)flex.push(links.length);
      links.push([a,b,k||1]);
    }
    while(i<src.length){
      const ch=src[i++];
      if(ch==='('){
        check(previous>=0&&!order&&branches.length<16,'Check the branch position or nesting depth.');
        branches.push([previous,atoms.length]);continue;
      }
      if(ch===')'){
        const last=branches.pop();
        check(last&&!order&&atoms.length>last[1],'Empty or unmatched branch.');
        previous=last[0];continue;
      }
      if('-=#'.includes(ch)){
        check(previous>=0&&!order,'A bond must connect two atoms.');
        order='-=#'.indexOf(ch)+1;continue;
      }
      if(/[0-9]/.test(ch)){
        check(!condensed&&previous>=0,'Unknown molecular formula. Supply an explicit structure or choose SMILES.');
        if(rings.has(ch)){
          const [a,k]=rings.get(ch);
          check(!(order&&k&&order!==k),'Conflicting bond orders at a ring closure.');
          bond(a,previous,order||k);rings.delete(ch);
        }else rings.set(ch,[previous,order]);
        order=0;continue;
      }
      const bracket=ch==='['&&!condensed?/^(\d{1,3})?(Cl|Br|Si|[BCNOFPSI])(H[1-4]?)?([+-])?\]/.exec(src.slice(i)):null;
      if(bracket)i+=bracket[0].length;
      const symbol=bracket?bracket[2]:ch==='C'&&src[i]==='l'||ch==='S'&&src[i]==='i'||ch==='B'&&src[i]==='r'?ch+src[i++]:ch;
      const lower=symbol==='c'||symbol==='n',el=lower?symbol.toUpperCase():symbol;
      check(Object.hasOwn(valence,el)&&(!condensed||!lower&&el!=='H'),
        'Unsupported atom or notation near '+src.slice(i-1,i+5)+'. Try CCO, CC(=O)O or c1ccccc1.');
      check(atoms.length<MAX,'The sketch is limited to 48 atoms.');
      const id=atoms.length;
      atoms.push({el,...(bracket?{isotope:+bracket[1]||0,charge:bracket[4]==='+'?1:bracket[4]==='-'?-1:0,explicitH:bracket[3]?+(bracket[3][1]||1):0}:{})});aromatic.push(lower);
      let h=0;
      if(condensed&&src[i]==='H'){
        i++;h=/[1-4]/.test(src[i]||'')?Number(src[i++]):1;
      }
      hcount.push(h);
      if(previous>=0)bond(previous,id,order);
      previous=id;order=0;
    }
    check(!order&&!branches.length&&!rings.size&&atoms.length,'An atom, branch or ring is incomplete.');
    if(condensed){
      // For a condensed tree, each leaf fixes the remaining bond order.
      const need=atoms.map((a,i)=>valence[a.el]-hcount[i]);
      for(const [a,b,k] of links){need[a]-=k;need[b]-=k}
      const remain=new Set(flex);
      while(remain.size){
        const edge=[...remain].find(e=>links[e].slice(0,2).some(a=>[...remain].filter(q=>links[q][0]===a||links[q][1]===a).length===1));
        check(edge!==undefined,'Ambiguous condensed structure. Use explicit bonds.');
        const [a,b]=links[edge],extra=Math.min(need[a],need[b],2);
        check(extra>=0,'A condensed group exceeds its valence.');
        links[edge][2]+=extra;need[a]-=extra;need[b]-=extra;remain.delete(edge);
      }
      check(need.every(x=>x===0),'Hydrogen counts do not match the drawn connectivity. Specify bond orders or use SMILES.');
    }
    if(aromatic.some(Boolean)){
      const unmatched=new Set(aromatic.flatMap((yes,k)=>yes?[k]:[]));
      const eligible=flex.filter(k=>aromatic[links[k][0]]&&aromatic[links[k][1]]);
      check([...unmatched].every(a=>eligible.filter(k=>links[k].slice(0,2).includes(a)).length>=2),
        'Use aromatic c and n only in rings, with implicit ring bonds.');
      let calls=0;
      function match(){
        if(!unmatched.size)return true;
        check(++calls<=4096,'Aromatic network is too complex. Supply alternating bonds.');
        const a=unmatched.values().next().value;
        for(const k of eligible){
          const [u,v]=links[k],b=a===u?v:a===v?u:-1;
          if(!unmatched.has(b))continue;
          unmatched.delete(a);unmatched.delete(b);
          if(match()){links[k][2]=2;return true}
          unmatched.add(a);unmatched.add(b);
        }
        return false;
      }
      check(match(),'Could not assign alternating bonds. Specify an explicit neutral ring.');
    }
    const graph={atoms,links};
    const {missing}=validate(graph);
    atoms.forEach((a,i)=>{check(a.explicitH==null||missing[i]===a.explicitH,'Bracket count does not match the supported valence.');delete a.explicitH});
    return graph;
  }
  // Find short cycles without enumerating all paths. The first cycle is
  // drawn as a regular polygon. Later cycles grow from known shared edges.
  function cycles(neighbors){
    const unique=new Map();
    for(let i=0;i<neighbors.length;i++)for(const j of neighbors[i]){
      if(i>=j)continue;
      const queue=[[i]],seen=new Set([i]);
      for(const path of queue){
        const a=path.at(-1);
        if(a===j){unique.set([...path].sort((a,b)=>a-b).join(','),path);break}
        for(const b of neighbors[a])if(!seen.has(b)&&!(a===i&&b===j)){
          seen.add(b);queue.push([...path,b]);
        }
      }
    }
    return [...unique.values()].sort((a,b)=>a.length-b.length);
  }
  function layout(graph){
    const {neighbors,bonds}=validate(graph,false);
    const out=graph.atoms.map(({el,charge,isotope})=>({el,...(charge?{charge}:{}),...(isotope?{isotope}:{})})),placed=new Set(),rings=cycles(neighbors);
    const assign=(i,x,y)=>{out[i].x=x;out[i].y=y;placed.add(i)};
    function polygon(ids){
      const N=ids.length,r=.5/Math.sin(Math.PI/N);
      let angle=0,cx=0,cy=0;
      const first=ids.findIndex(i=>placed.has(i));
      if(first>=0){
        ids=ids.slice(first).concat(ids.slice(0,first));
        if(!placed.has(ids[1])&&placed.has(ids.at(-1)))ids=[ids[0],...ids.slice(1).reverse()];
        const a=out[ids[0]],other=neighbors[ids[0]].filter(k=>placed.has(k)&&!ids.includes(k));
        if(placed.has(ids[1])){
          const b=out[ids[1]],dx=b.x-a.x,dy=b.y-a.y,h=Math.sqrt(Math.max(0,r*r-.25));
          const sign=other.length&&dx*(out[other[0]].y-a.y)-dy*(out[other[0]].x-a.x)>0?-1:1;
          cx=(a.x+b.x)/2-sign*h*dy;cy=(a.y+b.y)/2+sign*h*dx;
          if(sign<0)ids=[ids[0],...ids.slice(1).reverse()];
          angle=Math.atan2(a.y-cy,a.x-cx);
        }else{
          const b=out[other[0]];
          angle=b?Math.atan2(b.y-a.y,b.x-a.x):0;
          cx=a.x-r*Math.cos(angle);cy=a.y-r*Math.sin(angle);
        }
      }
      ids.forEach((v,k)=>{if(!placed.has(v))assign(v,cx+r*Math.cos(angle+2*Math.PI*k/N),cy+r*Math.sin(angle+2*Math.PI*k/N))});
    }
    if(rings.length)polygon(rings[0]);else assign(0,0,0);
    while(placed.size<out.length){
      const ring=rings.find(ids=>ids.some(i=>placed.has(i))&&ids.some(i=>!placed.has(i)));
      if(ring){polygon(ring);continue}
      const root=[...placed].find(i=>neighbors[i].some(j=>!placed.has(j)));
      if(root===undefined){assign(out.findIndex((_,i)=>!placed.has(i)),Math.max(...[...placed].map(i=>out[i].x))+2,0);continue}
      const i=neighbors[root].find(j=>!placed.has(j)),a=out[root];
      const adj=neighbors[root].filter(j=>placed.has(j));
      const mult=bonds.filter(b=>b[0]===root||b[1]===root).map(b=>b[2]);
      const target=mult.includes(3)||mult.filter(k=>k===2).length===2?-1:neighbors[root].length>=4?0:-.5;
      let best,score=Infinity;
      for(let k=0;k<24;k++){
        const angle=(k+2)*Math.PI/12,dx=Math.cos(angle),dy=Math.sin(angle);
        const x=a.x+dx,y=a.y+dy;
        let s=adj.reduce((z,j)=>z+((out[j].x-a.x)*dx+(out[j].y-a.y)*dy-target)**2,0);
        for(const j of placed)if(j!==root){
          const r=Math.hypot(out[j].x-x,out[j].y-y);
          s+=.014/Math.max(r,.01)**6;
        }
        if(s<score-1e-10){best=[x,y];score=s}
      }
      assign(i,...best);
    }
    return {...graph,atoms:out,links:bonds.map((b,i)=>graph.links[i][3]?[...b,graph.links[i][3]]:b)};
  }
  function parse({text,mode='auto',isomer=0}={}){
    check(typeof text==='string'&&text.trim()&&text.length<=256,'Enter 1–256 characters.');
    check(['auto','smiles','formula'].includes(mode),'Choose auto, formula or SMILES mode.');
    const value=text.normalize('NFKC').trim().replace(/≡/g,'#').replace(/[–−]/g,'-');
    check(!/\s/.test(value),'Enter a single expression without spaces.');
    const warnings=[];
    let entries=mode!=='smiles'?candidatesFor(value):null;
    let sourceType=entries?'formula':'smiles';
    if(entries)warnings.push('A formula specifies composition only. These are suggested structures, not an exhaustive isomer list.');
    else if(mode!=='smiles'&&Object.hasOwn(names,value)){
      sourceType='condensed';entries=[names[value]];
    }else if(mode!=='smiles'&&(mode==='formula'||/H/.test(value)&&!value.includes('['))){
      sourceType='condensed';entries=[[value,null]];
    }else entries=[[value,value]];
    check(Number.isInteger(isomer)&&isomer>=0&&isomer<entries.length,'Choose an available isomer.');
    const candidates=entries.map(([name,smiles])=>({name,smiles}));
    const {name,smiles}=candidates[isomer],graph=parseLine(smiles||value,!smiles);
    return layout({...graph,name,sourceType,candidates,isomer,warnings});
  }
  function to3D(graph,{addHydrogens=true}={}){
    check(typeof addHydrogens==='boolean','Choose whether to add hydrogen.');
    const {bonds,missing,neighbors,carbonMonoxide}=validate(graph);
    const count=missing.reduce((a,b)=>a+b,0);
    check(graph.atoms.length+(addHydrogens?count:0)<=MAX_TOTAL,'The completed structure exceeds 160 atoms.');
    const warnings=[...(graph.warnings||[])];
    const sketch=graph.atoms.every(a=>Number.isFinite(a.x)&&Number.isFinite(a.y)&&Math.max(Math.abs(a.x),Math.abs(a.y))<1e6)?graph:layout(graph);
    const lengths=bonds.map(([i,j])=>Math.hypot(sketch.atoms[i].x-sketch.atoms[j].x,sketch.atoms[i].y-sketch.atoms[j].y)).sort((a,b)=>a-b);
    check(!lengths.length||lengths[0]>1e-6,'Separate coincident atoms in the sketch.');
    const scale=1.45/(lengths[Math.floor(lengths.length/2)]||1);
    const ringAtoms=new Set(cycles(neighbors).flat());
    const saturated=i=>!bonds.some(([u,v,k])=>k>1&&(u===i||v===i));
    const atoms=sketch.atoms.map(({el,x,y},i)=>({el,x:(x-sketch.atoms[0].x)*scale,y:-(y-sketch.atoms[0].y)*scale,
      z:saturated(i)&&ringAtoms.has(i)?(i%2?.24:-.24):.005*Math.sin(i*2.7)}));
    const m={atoms,links:bonds};
    if(addHydrogens&&count)Builder.hydrogen(m,undefined,missing);
    if(!addHydrogens&&count)warnings.push('Hydrogen completion is off. Open valences may require a different charge or spin.');
    refine(m,carbonMonoxide);
    const name=String(graph.name||'Sketch').replace(/[\x00-\x1f]/g,' ').slice(0,64);
    const formula=formulaOf(atoms);
    const charge=graph.atoms.reduce((s,a)=>s+(a.charge||0),0);
    graph.atoms.forEach((a,i)=>{if(a.isotope)atoms[i].mass=a.isotope});
    const multiplicity=formula==='O2'&&!charge?3:1+Molecule.electrons({atoms,charge})%2;
    if(multiplicity!==1)warnings.push('Check the proposed spin multiplicity before calculation.');
    warnings.push('Approximate starting geometry. Check connectivity, stereochemistry, charge and spin, then optimize.');
    const result={...m,name,charge,multiplicity,formula,sourceType:graph.sourceType||'sketch',
      candidates:graph.candidates||[],isomer:graph.isomer||0,warnings};
    result.xyz=Molecule.toXYZ(result);
    return result;
  }
  function refine(m,carbonMonoxide){
    const {atoms,links}=m,n=atoms.length,adj=atoms.map(()=>[]),multiple=atoms.map(()=>[]);
    const id=(i,j)=>Math.min(i,j)*n+Math.max(i,j);
    const lengths=new Map(),angles=new Map(),radii={C:.76,N:.71,O:.66,H:.31,F:.57,Cl:1.02,Br:1.2,I:1.39,S:1.05,P:1.07,Si:1.11,B:.84};
    for(const [i,j,k] of links){
      adj[i].push(j);adj[j].push(i);multiple[i].push(k);multiple[j].push(k);
    }
    const flat=i=>multiple[i].includes(2)||multiple[i].includes(3);
    const rings=cycles(adj);
    const aromatic=new Set();
    for(const ring of rings)if(ring.length===6&&ring.every(flat)){
      for(let i=0;i<6;i++)aromatic.add(id(ring[i],ring[(i+1)%6]));
    }
    for(const [i,j,k] of links){
      const a=atoms[i].el,b=atoms[j].el,key=[a,b].sort().join('');
      let d=({HH:.74,CH:1.09,HN:1.01,HO:.96,FH:.92,ClH:1.275,HS:1.34,HSi:1.48})[key];
      if(!d)d=({CC:[1.53,1.34,1.20],CN:[1.47,1.28,1.16],CO:[1.43,1.22,1.13],NN:[1.45,1.25,1.098],OO:[1.46,1.208]})[key]?.[k-1];
      if(!d)d=(radii[a]+radii[b])*(k===2?.89:k===3?.8:1);
      if(aromatic.has(id(i,j)))d=key==='CC'?1.396:1.345;
      if(key==='CH'&&flat(a==='C'?i:j))d=1.082;
      if(key==='CO'&&n===3&&atoms.filter(a=>a.el==='O').length===2&&k===2)d=1.16;
      if(carbonMonoxide)d=1.128;
      lengths.set(id(i,j),d);
    }
    // Keep an entirely sp/sp² skeleton and its attached hydrogen atoms
    // coplanar. Seed trigonal CH₂ directions before projecting from 3D.
    if(atoms.some((_,i)=>flat(i))&&atoms.every((a,i)=>a.el==='H'||flat(i))){
      atoms.forEach(a=>a.z=0);
      for(let i=0;i<n;i++)if(atoms[i].el!=='H'){
        const hs=adj[i].filter(k=>atoms[k].el==='H');
        const heavy=adj[i].filter(k=>atoms[k].el!=='H');
        if(!heavy.length||!hs.length)continue;
        const a=atoms[i],b=atoms[heavy[0]];
        let dx=0,dy=0;
        for(const j of heavy){
          const x=a.x-atoms[j].x,y=a.y-atoms[j].y,d=Math.hypot(x,y);
          dx+=x/d;dy+=y/d;
        }
        const base=hs.length===2?Math.atan2(a.y-b.y,a.x-b.x):Math.atan2(dy,dx);
        hs.forEach((j,k)=>{
          const angle=base+(hs.length===2?(k?1:-1)*Math.PI/3:0);
          atoms[j].x=a.x+Math.cos(angle);atoms[j].y=a.y+Math.sin(angle);
        });
      }
    }
    for(let i=0;i<n;i++){
      const linear=multiple[i].includes(3)||multiple[i].filter(k=>k===2).length===2;
      const cos=linear?-1:flat(i)||atoms[i].el==='B'?-.5:atoms[i].el==='O'?Math.cos(104.5*Math.PI/180):atoms[i].el==='N'?Math.cos(107*Math.PI/180):-1/3;
      for(const j of adj[i])for(const k of adj[i])if(j<k){
        const u=lengths.get(id(i,j)),v=lengths.get(id(i,k));
        angles.set(id(j,k),Math.sqrt(u*u+v*v-2*u*v*cos));
      }
    }
    const constraints=[];
    for(let i=0;i<n;i++)for(let j=0;j<i;j++){
      const key=id(i,j),d=lengths.get(key),a=angles.get(key);
      constraints.push([atoms[i],atoms[j],d||a||1.42*(radii[atoms[i].el]+radii[atoms[j].el]),d?.46:a?.09:.055,!d&&!a]);
    }
    for(let pass=0;pass<150;pass++)for(const [a,b,d,f,repel] of constraints){
      const x=a.x-b.x,y=a.y-b.y,z=a.z-b.z,r=Math.sqrt(x*x+y*y+z*z);
      if(repel&&r>=d)continue;
      check(r>1e-10,'The sketch contains overlapping atoms. Clean up the layout and retry.');
      const w=f*(d/r-1);
      a.x+=x*w;a.y+=y*w;a.z+=z*w;b.x-=x*w;b.y-=y*w;b.z-=z*w;
    }
    for(const axis of ['x','y','z']){
      const center=atoms.reduce((s,a)=>s+a[axis],0)/n;
      atoms.forEach(a=>a[axis]-=center);
    }
    for(const [a,b,d,,repel] of constraints){
      const r=Molecule.distance(a,b);
      check(Number.isFinite(r)&&r>.36&&(!repel||r>d*.56),'Crowded structure. Rearrange the sketch or simplify the molecule.');
    }
  }
  function build(input){
    return to3D(parse(input),input);
  }
  globalThis.Formula=Object.freeze({build,parse,to3D,layout,validate,elements:Object.freeze(Object.keys(valence))});
})();
