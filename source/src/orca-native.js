// Lossless ORCA source for an explicitly selected, isolated native run.
// Never interpret an unknown directive as a hint, or turn a deck into shell arguments.
;(() => {
  'use strict';
  const check = (ok, message) => { if (!ok) throw Error(message); };
  const elements = ' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr'.split(' ');
  const words = text => text.toLowerCase().split(' ');
  const list = text => {
    const allowed = new Set(words(text));
    return s => {
      check(allowed.has(s.toLowerCase()), 'Unsupported enumerated value');
      return s;
    };
  };
  const number = (min, max, integer=false) => token => {
    check((integer ? /^[+-]?\d+$/ : /^[+-]?(?:\d+\.?\d*|\.\d+)(?:[de][+-]?\d+)?$/i).test(token), 'Expected a number');
    const value = Number(token.replace(/d/i,'e'));
    check(Number.isFinite(value) && min <= value && value <= max, 'Numeric value outside the supported range');
    check(value !== 0 || !/[1-9]/.test(token.split(/[ed]/i)[0]), 'Numeric underflow');
    return value;
  };
  const bool = token => list('true false')(token).toLowerCase() === 'true';
  const int = (min,max) => number(min,max,true);
  const quoted = token => {
    check(/^"[^"\s]+"$/.test(token),'Expected a single quoted name');
    return token.slice(1,-1);
  };
  const basis = 'STO-3G 3-21G 6-31G 6-31G* 6-31G** 6-31+G* 6-31++G** 6-31G(d) 6-31G(d,p) ' +
    'cc-pVDZ cc-pVTZ cc-pVQZ aug-cc-pVDZ aug-cc-pVTZ aug-cc-pVQZ def2-SV(P) def2-SVP def2-TZVP ' +
    'def2-TZVPP def2-QZVP def2-QZVPP def2-SVPD def2-TZVPD def2-TZVPPD ma-def2-SVP ma-def2-TZVP';
  const jfit = 'def2/J def2/JK def2-TZVP/JK cc-pVDZ/JK cc-pVTZ/JK';
  const cfit = 'def2-SVP/C def2-TZVP/C def2-TZVPP/C def2-QZVP/C cc-pVDZ/C cc-pVTZ/C aug-cc-pVDZ/C aug-cc-pVTZ/C';
  const solvent = list('Water Acetonitrile Methanol Ethanol Acetone Toluene Benzene Dichloromethane Chloroform THF DMSO');
  const vocabulary = {
    reference:'RKS UKS RHF UHF ROHF',
    method:'HF PBE PBE0 B3LYP B3LYP/G BP86 BLYP TPSS TPSSh M06-2X CAM-B3LYP wB97X wB97X-D4 MP2 RI-MP2 CCSD CCSD(T) DLPNO-CCSD(T)',
    orbital:basis, jfit, cfit, autoAux:'AutoAux', fit:'RIJCOSX RIJK RIJONX NoRI',
    dispersion:'D3BJ D3ZERO D4', grid:'DefGrid1 DefGrid2 DefGrid3',
    convergence:'LooseSCF NormalSCF StrongSCF TightSCF VeryTightSCF',
    solver:'TRAH SOSCF KDIIS DIIS SlowConv VerySlowConv SmartSCF',
    initial:'MORead PModel HCore Hueckel PAtom', restart:'NoAutoStart',
    task:'SP EnGrad NumGrad Opt OptTS IRC OptFreq',
    optimization:'LooseOpt TightOpt VeryTightOpt', vibrational:'Freq NumFreq',
    symmetry:'NoSym UseSym', print:'SmallPrint NormalPrint LargePrint', printBasis:'PrintBasis',
    units:'Angs Angstrom'
  };
  const categories = new Map();
  for(const [name,values] of Object.entries(vocabulary))
    for(const key of words(values)) categories.set(key,name);

  const tol = number(1e-16,.1);
  const fields = {
    pal:{nprocs:int(1,1024)},
    method:{method:list('DFT'),functional:list('hyb_gga_xc_bhandh hyb_gga_xc_bhandhlyp hyb_gga_xc_pbeh')},
    scf:{maxiter:int(1,2000), convcheckmode:int(0,2), tole:tol, tolg:tol, tolrmsp:tol,
      tolmaxp:tol, tolerr:tol, stabperform:bool, stabrestartuhfifunstable:bool,
      stabnroots:int(1,256), stabmaxiter:int(1,2000), guess:list('MORead PModel HCore Hueckel PAtom')},
    geom:{calc_hess:bool,recalc_hess:int(1,10000),maxstep:number(1e-12,100),trust:number(-100,100),
      maxiter:int(1,10000),inhess:list('Read'),inhessname:quoted},
    cpcm:{smd:bool,smdsolvent:token=>solvent(quoted(token)),thresh_h:number(0,1e8),thresh_noth:number(0,1e8),
      epsilon:number(1,1e8),refrac:number(1,1e4),rsolv:number(0,100),num_leb:int(1,100000),
      surfacetype:list('vdw_gaussian vdw_gepol gepol_ses')},
    irc:{direction:list('both forward backward'),maxiter:int(1,10000)}
  };
  const overrides = {newgto:list(basis),newauxjgto:list(jfit),newauxjkgto:list(jfit),newauxcgto:list(cfit)};
  const unique = (object,key,value) => {
    check(!Object.hasOwn(object,key),'Duplicate '+key);
    object[key]=value;
  };
  function attachment(name,kind) {
    check(/^[A-Za-z0-9][A-Za-z0-9_-]{0,63}\.(?:gbw|hess)$/i.test(name) &&
      name.toLowerCase().endsWith('.'+kind) && !/^(?:con|prn|aux|nul|com\d|lpt\d)\./i.test(name),
      'External data must be a plain local .'+kind+' filename');
    return {kind,name};
  }

  function tokenize(text) {
    check(typeof text === 'string' && text.length && text.length<=1048576 && !/[^\x09\x0a\x0d\x20-\x7e]/.test(text),
          'Use ASCII ORCA input up to 1 MiB');
    const lines = text.split(/\r?\n/), tokens=[];
    check(lines.length<=16384,'Input contains too many lines');
    for(let line=0;line<lines.length;line++){
      const raw=lines[line];
      check(raw.length<=4096 && !/[\r\\$;|&<>\x60]/.test(raw),'Invalid characters or excessive line length');
      const parts=raw.split('#');
      check(parts.length<=2 && !(parts[1] && /[%!"*]/.test(parts[1])), 'Ambiguous ORCA comment');
      const s=parts[0].trim();
      if(!s)continue;
      const row=s[0]==='!'?['!', ...s.slice(1).trim().split(/\s+/)]:s.split(/\s+/);
      for(const value of row)tokens.push({line:line+1,value});
    }
    return tokens;
  }

  function read(text) {
    const tokens=tokenize(text);
    let i=0;
    const fail = msg => {throw Error('Line '+(tokens[i]?.line || tokens.at(-1)?.line || 1)+' · '+msg);};
    const peek = () => tokens[i]?.value.toLowerCase();
    const take = () => tokens[i++]?.value ?? fail('Unexpected end of input');
    const expect = keyword => {if(peek()!==keyword)fail('Expected '+keyword);i++;};
    const element = () => {
      const s=take(), el=s[0].toUpperCase()+s.slice(1).toLowerCase();
      check(elements.includes(el)&&el,'Only explicit elements H–Kr without ECPs are supported');
      return el;
    };
    const atoms=[], keywords=[], files=[], options={}, blocks={};
    const byElement={}, byAtom={};
    let charge, multiplicity, maxcore=null;
    function definition(scope,key,type=take().toLowerCase()) {
      const target=scope[key]??={};
      check(Object.hasOwn(overrides,type),'Unsupported basis override');
      if(peek()?.startsWith('"')){
        const name=overrides[type](quoted(take()));
        unique(target,type,{name});
      }else{
        const shells=[];
        while(peek()!=='end'){
          const angular=list('S P D F G H I')(take()).toUpperCase();
          const count=int(1,256)(take()), primitives=[];
          for(let j=1;j<=count;j++){
            int(j,j)(take());
            const exponent=number(Number.MIN_VALUE,1e15)(take()),coefficient=number(-1e12,1e12)(take());
            primitives.push({exponent,coefficient});
          }
          check(primitives.some(p=>p.coefficient!==0),'Empty contraction');
          shells.push({angular,primitives});
        }
        check(shells.length && shells.length<=256,'Invalid shell count');
        unique(target,type,{shells});
      }
      expect('end');
    }
    function basisBlock() {
      while(peek()!=='end'){
        check(Object.hasOwn(overrides,peek()),'Unsupported %basis option');
        const type=take().toLowerCase();
        definition(byElement,element(),type);
      }
      expect('end');
    }
    function constraints() {
      const entries=[];
      while(peek()!=='end'){
        expect('{');
        const kind=list('B A D C')(take()).toUpperCase();
        const ids=Array.from({length:{B:2,A:3,D:4,C:1}[kind]},()=>int(0,4095)(take()));
        check(new Set(ids).size===ids.length,'Duplicate atom in constraint');
        const target=peek()==='c'?null:number(-1e4,1e4)(take());
        expect('c'); expect('}');
        entries.push({kind,ids,target});
      }
      expect('end');
      check(entries.length,'Empty constraint block');
      return entries;
    }
    function block(name) {
      const dest={};
      unique(blocks,name,dest);
      if(name==='basis')return basisBlock();
      check(Object.hasOwn(fields,name),'Unsupported ORCA block');
      while(peek()!=='end'){
        const key=take().toLowerCase();
        if(name==='geom' && key==='constraints')unique(dest,key,constraints());
        else{
          if(!Object.hasOwn(fields[name],key))fail('Unsupported %'+name+' directive');
          unique(dest,key,fields[name][key](take()));
        }
      }
      expect('end');
    }
    function route(line) {
      expect('!');
      if(tokens[i]?.line!==line)fail('Empty route');
      while(tokens[i]?.line===line){
        const item=take(), key=item.toLowerCase();
        keywords.push(item);
        const cpcm=/^cpcm\(([a-z]+)\)$/i.exec(item);
        if(cpcm) unique(options,'solvent',solvent(cpcm[1]));
        else if(/^pal\d+$/i.test(item)) unique(options,'cores',int(1,1024)(item.slice(3)));
        else {
          if(!categories.has(key))fail('Unsupported simple keyword');
          unique(options,categories.get(key),item);
        }
      }
    }
    function coordinates(){
      check(!atoms.length,'Specify only one coordinate set');
      expect('*');expect('xyz');
      charge=int(-500,500)(take());
      multiplicity=int(1,200)(take());
      const coord=number(-1e5,1e5);
      while(peek()!=='*'){
        check(atoms.length<4096,'Too many atoms');
        const line=tokens[i]?.line;
        const el=element(),x=coord(take()),y=coord(take()),z=coord(take());
        check(line===tokens[i-1].line && !atoms.some(a=>Math.hypot(a.x-x,a.y-y,a.z-z)<.1),'Check Cartesian geometry');
        atoms.push({el,x,y,z});
        while(Object.hasOwn(overrides,peek()))definition(byAtom,atoms.length-1);
        check(tokens[i]?.line!==tokens[i-1].line,'One atom per line');
      }
      expect('*');
      check(atoms.length,'Empty geometry');
    }
    while(i<tokens.length){
      const {line}=tokens[i];
      const k=peek();
      if(k==='!')route(line);
      else if(k==='*')coordinates();
      else if(k?.startsWith('%')){
        take();
        if(k==='%maxcore'){
          check(maxcore===null,'Duplicate %maxcore');
          maxcore=int(256,16777216)(take());
        }else if(k==='%moinp'){
          check(!files.length,'Duplicate %moinp');
          files.push(attachment(quoted(take()),'gbw'));
        }else block(k.slice(1));
      }else fail('Unknown input record');
      check(tokens[i]?.line!==tokens[i-1].line,'Extra record on one line');
    }
    const {pal,scf,method,geom,cpcm}=blocks;
    check(atoms.length && keywords.length,'Explicit Cartesian geometry and electronic method required');
    check(!(pal && options.cores) && (!pal || pal.nprocs),'Invalid processor count');
    const cores=pal?.nprocs??options.cores??1;
    check(maxcore===null || maxcore*cores<=16777216,'Requested memory outside supported range');
    const electrons=atoms.reduce((sum,a)=>sum+elements.indexOf(a.el),-charge);
    check(electrons>=1 && multiplicity<=electrons+1 && (electrons-multiplicity+1)%2===0,'Inconsistent electron count and spin');
    const ref=options.reference?.toUpperCase();
    check(multiplicity===1 || !['RHF','RKS'].includes(ref),'Incompatible restricted reference');
    check(!method || method.method?.toUpperCase()==='DFT' && method.functional && !options.method,'Conflicting or incomplete %method');
    const electronic=method?.functional??options.method??(ref?.endsWith('HF')?'HF':null);
    check(electronic && options.orbital,'Explicit method and orbital basis required');
    check(!(ref?.endsWith('KS') && electronic.toLowerCase()==='hf'),'HF with Kohn–Sham reference');
    check(!(ref?.endsWith('HF') && (method || words('PBE PBE0 B3LYP B3LYP/G BP86 BLYP TPSS TPSSh M06-2X CAM-B3LYP wB97X wB97X-D4').includes(electronic.toLowerCase()))),'DFT with Hartree–Fock reference');
    check(!options.initial || !scf?.guess,'Duplicate initial state');
    const guess=options.initial??scf?.guess??null;
    check((guess?.toLowerCase()==='moread')===!!files.length,'MORead requires exactly one %moinp');
    check(!!geom?.inhess===!!geom?.inhessname,'InHess Read and InHessName must occur together');
    if(geom?.inhessname)files.push(attachment(geom.inhessname,'hess'));
    if(geom?.constraints) for(const c of geom.constraints)
      check(c.ids.every(index=>index<atoms.length),'Constraint atom out of range');
    let task=options.task?.toLowerCase()??(options.optimization?'opt':'');
    check(!options.optimization || ['opt','optfreq','optts'].includes(task),'Conflicting optimization tasks');
    if(options.vibrational){
      check(['','opt','optts'].includes(task),'Conflicting vibrational tasks');
      task+='freq';
    }
    task ||= 'sp';
    check(!geom || task.startsWith('opt'),'Unused geometry controls');
    check(!blocks.irc || task==='irc','Unused IRC controls');
    check(!(options.solvent && cpcm?.smd) && !!cpcm?.smd===!!cpcm?.smdsolvent,'Ambiguous SMD / CPCM settings');
    const solvation=cpcm?.smd?'SMD':options.solvent?'CPCM':null;
    check(!cpcm || solvation,'Inactive CPCM block');
    for(const el of Object.keys(byElement))check(atoms.some(a=>a.el===el),'Basis override for absent element');
    let assignedPrimitives=0;
    const assignments=atoms.map(({el},index)=>{
      const overrides={...byElement[el],...byAtom[index]};
      check(!overrides.newauxjgto || !overrides.newauxjkgto,'Conflicting auxiliary assignments');
      for(const definition of Object.values(overrides))
        for(const shell of definition.shells??[])assignedPrimitives+=shell.primitives.length;
      check(assignedPrimitives<=65536,'Too many assigned basis primitives');
      return {index,el,orbital:overrides.newgto??{name:options.orbital},
        jfit:overrides.newauxjgto??overrides.newauxjkgto??(options.jfit?{name:options.jfit}:null),
        cfit:overrides.newauxcgto??(options.cfit?{name:options.cfit}:null)};
    });
    return {safe:true, issues:[], source:text, atoms, units:'angstrom', charge, multiplicity, electrons, cores,
      maxcore, memoryMB:maxcore===null?null:cores*maxcore, files, keywords, options, blocks, task,
      method:electronic, reference:ref??null, guess, solvation, solvent:cpcm?.smdsolvent??options.solvent??null,
      basis:{default:options.orbital,byElement,byAtom,assignments,atomIndexBase:0,
        order:'input',normalization:'ORCA',representation:'spherical'}};
  }

  function parse(text){
    try { return read(text); }
    catch(error){ return {safe:false,issues:[error.message],source:null,files:[]}; }
  }
  function write(doc){
    const source=doc?.source;
    const verified=read(source);
    check(JSON.stringify(verified)===JSON.stringify(doc),'Native input changed. Reparse the edited source before use.');
    return source;
  }
  const api=Object.freeze({parse,write});
  globalThis.OrcaNative=api;
  if(typeof module==='object' && module.exports)module.exports=api;
})();
