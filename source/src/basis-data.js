// Standalone import of orbital Gaussian shells. No remote code or automatic requests.
// BSE schema and REST endpoints: https://molssi-bse.github.io/basis_set_exchange/web_api.html
;(() => {
  'use strict';
  const api = 'https://www.basissetexchange.org/api/';
  const symbols = (' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr '+
    'Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os '+
    'Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og').split(' ');
  const maxBytes = 4 * 1024 * 1024;
  const object = o => !!o && typeof o === 'object' && [null,Object.prototype].includes(Object.getPrototypeOf(o));
  const check = (ok,message) => { if(!ok) throw Error(message); };
  const list = (a,n) => Array.isArray(a) && a.length>=1 && a.length<=n;
  const element = value => {
    check(typeof value==='string' && /^[a-z]{1,2}$/i.test(value),'Expected an element symbol.');
    const symbol=value[0].toUpperCase()+value.slice(1).toLowerCase();
    check(symbols.includes(symbol),'Unknown element '+value+'.');
    return symbol;
  };
  function validateShells(shells){
    check(list(shells,128),'Use 1–128 shells per element.');
    let count=0;
    for(const shell of shells){
      check(Array.isArray(shell) && shell.length>=2 && shell.length<=129 && Number.isInteger(shell[0]) &&
            shell[0]>=0 && shell[0]<=6,'Expected angular momentum 0–6 and 1–128 primitive rows.');
      count+=shell.length-1;
      check(count<=1000,'Too many primitive rows for this element (limit 1000).');
      const n=shell[1]?.length;
      check(Number.isInteger(n) && n>=2 && n<=13,'Expected an exponent and 1–12 contraction coefficients.');
      const active=Array(n-1).fill(false);
      for(let i=1;i<shell.length;i++){
        const row=shell[i];
        check(Array.isArray(row) && row.length===n,'Inconsistent contraction columns.');
        check(Number.isFinite(row[0]) && row[0]>=1e-12 && row[0]<=1e12,'Gaussian exponent must be in [1e-12, 1e12].');
        for(let j=1;j<n;j++){
          check(Number.isFinite(row[j]) && Math.abs(row[j])<=1e12,'Invalid contraction coefficient.');
          if(row[j]!==0) active[j-1]=true;
        }
      }
      check(active.every(Boolean),'A contraction column cannot be entirely zero.');
    }
    return shells;
  }
  function validate(value){
    if(Array.isArray(value))return validateShells(value);
    check(object(value) && Object.keys(value).length>0,'Expected a nonempty element map.');
    for(const [key,shells] of Object.entries(value)){
      check(element(key)===key,'Use canonical element symbols.');
      validateShells(shells);
    }
    return value;
  }
  function numeric(value){
    if(typeof value==='number' && Number.isFinite(value))return value;
    check(typeof value==='string' && /^[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?$/.test(value),
          'Expected decimal numbers with optional E or D exponents.');
    const n=Number(value.replace(/[dD]/,'e'));
    check(Number.isFinite(n),'Numeric overflow.');
    return n;
  }
  function rejectECP(data){
    check(!Object.keys(data).some(k=>/^ecp(?:_|$)|^effective_core_potential/i.test(k)) &&
      !(Array.isArray(data.function_types) && data.function_types.some(t=>/ecp/i.test(t))),
      'ECP data require separate handling. Supply an orbital basis only.');
  }
  function bse(data){
    check(object(data) && object(data.elements),'Expected BSE JSON with an elements object.');
    rejectECP(data);
    check(!data.role || data.role==='orbital','Use orbital basis data, not an auxiliary fit.');
    const map={};
    for(const [z,e] of Object.entries(data.elements)){
      check(/^[1-9]\d{0,2}$/.test(z) && symbols[z] && object(e),'Invalid BSE atomic number or element.');
      rejectECP(e);
      check(list(e.electron_shells,128),'Missing or excessive BSE electron shells.');
      const out=map[symbols[z]]=[];
      for(const shell of e.electron_shells){
        check(object(shell),'Invalid BSE shell.');
        const {angular_momentum:am,exponents,coefficients,function_type:type}=shell;
        check(list(am,7) && am.every(l=>Number.isInteger(l) && l>=0 && l<=6) &&
              new Set(am).size===am.length,'Use distinct angular momenta S through I.');
        check(type===undefined || ['gto','gto_spherical'].includes(type) || (type==='gto_cartesian' && am.every(l=>l<2)),
              'Only spherical Gaussian orbitals are supported.');
        check(list(exponents,128) && list(coefficients,12) &&
              coefficients.every(c=>Array.isArray(c) && c.length===exponents.length) &&
              (am.length===1 || coefficients.length===am.length),'Inconsistent BSE contraction dimensions.');
        // BSE stores one entire contraction per column. A combined shell has one column for each L.
        am.forEach((l,k)=>{
          const columns=am.length===1?coefficients:[coefficients[k]];
          out.push([l,...exponents.map((e,i)=>[numeric(e),...columns.map(c=>numeric(c[i]))])]);
        });
      }
    }
    return validate(map);
  }
  function gaussian(text){
    const lines=text.split(/\r\n?|\n/).map((s,i)=>({s:s.replace(/[!#].*$/,'').trim(),n:i+1})).filter(x=>x.s);
    const map={};
    let current=null, started=false;
    for(let i=0;i<lines.length;i++){
      const {s,n}=lines[i], error=m=>'GBS line '+n+' · '+m;
      check(!/\b(?:ECP|PSEUDO|GENECP)\b/i.test(s),error('ECP blocks are unsupported.'));
      if(s==='****'){
        check(!current || current.length,error('Empty element block.'));
        current=null;
        continue;
      }
      if(!started && /^(?:spherical|(?:5D|7F|9G|11H|13I)(?:\s+(?:5D|7F|9G|11H|13I))*)$/i.test(s))continue;
      if(!current){
        const header=/^-?([a-z]{1,2})\s+0$/i.exec(s);
        check(header,error('Expected an element symbol followed by 0.'));
        const key=element(header[1]);
        check(!Object.hasOwn(map,key),error('Duplicate element '+key+'.'));
        current=map[key]=[];
        started=true;
        continue;
      }
      const header=/^(SP|[SPDFGHI])\s+([1-9]\d{0,2})(?:\s+(\S+))?$/i.exec(s);
      check(header,error('Expected an S–I or SP shell header and primitive count.'));
      const label=header[1].toUpperCase(), rows=Number(header[2]), scale=numeric(header[3]??'1');
      check(rows<=128 && i+rows<lines.length && scale>0,error('Invalid count, truncated shell or non-positive scale.'));
      const primitives=[];
      for(let j=0;j<rows;j++){
        const line=lines[++i], fields=line.s.split(/\s+/);
        check(label==='SP'?fields.length===3:fields.length>=2 && fields.length<=13,
              'GBS line '+line.n+' · Incorrect coefficient count for '+label+'.');
        const row=fields.map(numeric);
        row[0]*=scale*scale;
        primitives.push(row);
      }
      if(label==='SP'){
        for(const l of [0,1])current.push([l,...primitives.map(row=>[row[0],row[1+l]])]);
      }else current.push(['SPDFGHI'.indexOf(label),...primitives]);
      check(current.length<=128,error('Too many shells.'));
    }
    return validate(map);
  }
  function parse(text){
    check(typeof text==='string' && text.length<=maxBytes && new TextEncoder().encode(text).length<=maxBytes &&
          text.trim() && !text.includes('\0'),'Expected up to 4 MiB of basis text.');
    text=text.trim();
    return text.startsWith('{') ? bse(JSON.parse(text)) : gaussian(text);
  }

  function validName(name){
    return typeof name==='string' && /^[a-z0-9][a-z0-9 ._+*,()'!-]{0,119}$/i.test(name) &&
           !name.includes('..') && name===name.trim();
  }
  function requested(elements){
    check(list(elements,118),'Select 1–118 elements.');
    return Array.from(new Set(elements.map(element)));
  }
  function url(name,elements){
    check(validName(name),'Use a BSE basis name, without a URL or path.');
    const ids=requested(elements).map(e=>symbols.indexOf(e));
    return api+'basis/'+encodeURIComponent(name)+'/format/json/?elements='+ids.join(',');
  }
  async function get(endpoint){
    check(typeof globalThis.fetch==='function','This runtime does not support fetch.');
    const controller=new AbortController(), timer=setTimeout(()=>controller.abort(),15000);
    try{
      const response=await globalThis.fetch(endpoint,{credentials:'omit',redirect:'error',referrerPolicy:'no-referrer',
        signal:controller.signal,headers:{Accept:'application/json'}});
      check(response.ok && !response.redirected,'Basis Set Exchange returned HTTP '+response.status+'.');
      check(Number(response.headers?.get('Content-Length')||0)<=maxBytes,'Response exceeds 4 MiB.');
      if(!response.body?.getReader){
        const text=await response.text();
        check(new TextEncoder().encode(text).length<=maxBytes,'Response exceeds 4 MiB.');
        return text;
      }
      const reader=response.body.getReader(),decoder=new TextDecoder('utf-8',{fatal:true});
      let total=0,text='';
      while(true){
        const {value,done}=await reader.read();
        if(done)return text+decoder.decode();
        total+=value.length;
        if(total>maxBytes){controller.abort();throw Error('Response exceeds 4 MiB.');}
        text+=decoder.decode(value,{stream:true});
      }
    }finally{clearTimeout(timer);}
  }
  async function fetchBasis(name,elements){
    const wanted=requested(elements);
    const map=bse(JSON.parse(await get(url(name,wanted))));
    check(wanted.length===Object.keys(map).length && wanted.every(e=>Object.hasOwn(map,e)),
          'BSE response does not cover exactly the requested elements.');
    return map;
  }
  async function search(query=''){
    check(typeof query==='string' && query.length<=120,'Use a short search term.');
    const metadata=JSON.parse(await get(api+'metadata/'));
    check(object(metadata),'Invalid BSE metadata.');
    const needle=query.trim().toLowerCase(), names=new Set();
    for(const [key,entry] of Object.entries(metadata)){
      if(!object(entry) || (entry.role && entry.role!=='orbital'))continue;
      const name=entry.display_name||entry.basename||key;
      if(!validName(name))continue;
      if([name,key,entry.family,...(Array.isArray(entry.other_names)?entry.other_names:[])].some(
        value=>typeof value==='string' && value.toLowerCase().includes(needle)))names.add(name);
    }
    return [...names].sort((a,b)=>a.localeCompare(b,'en',{numeric:true}));
  }
  globalThis.BasisData=Object.freeze({parse,validate,url,fetch:fetchBasis,search});
})();
