// Orthogonal cells cut from ideal cubic prototypes. No dependencies on molecular basis sets.
;(function installMaterials(){
  'use strict';
  const limit=2048, eps=1e-7;
  const light='H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const masses={H:1.008,He:4.003,Li:6.94,Be:9.012,B:10.81,C:12.011,N:14.007,O:15.999,F:18.998,Ne:20.18,Na:22.99,Mg:24.305,Al:26.982,Si:28.085,P:30.974,S:32.06,Cl:35.45,Ar:39.95,K:39.098,Ca:40.078,Sc:44.956,Ti:47.867,V:50.942,Cr:51.996,Mn:54.938,Fe:55.845,Co:58.933,Ni:58.693,Cu:63.546,Zn:65.38,Ga:69.723,Ge:72.63,As:74.922,Se:78.971,Br:79.904,Rb:85.468,Sr:87.62,Y:88.906,Zr:91.224,Nb:92.906,Mo:95.95,Ru:101.07,Rh:102.91,Pd:106.42,Ag:107.87,Cd:112.41,In:114.82,Sn:118.71,Sb:121.76,Te:127.60,I:126.90,Cs:132.91,Ba:137.327,La:138.91,Ce:140.12,Nd:144.24,Eu:151.96,Gd:157.25,Dy:162.5,Hf:178.49,Ta:180.95,W:183.84,Pt:195.08,Au:196.97,Pb:207.2,Bi:208.98};
  const per=(a,A,B,X,qA,qB,qX)=>({a,kind:'ABX3',elements:[A,B,X],q:[qA,qB,qX]});
  const rock=(a,A,B,q)=>({a,kind:'rocksalt',elements:[A,B],q:[q,-q]});
  const fcc=(a,A)=>({a,kind:'fcc',elements:[A],q:[0]});
  const presets={
    CsPbI3:per(6.29,'Cs','Pb','I',1,2,-1), CsPbBr3:per(5.87,'Cs','Pb','Br',1,2,-1),
    CsSnI3:per(6.20,'Cs','Sn','I',1,2,-1), SrTiO3:per(3.905,'Sr','Ti','O',2,4,-2),
    BaTiO3:per(4.00,'Ba','Ti','O',2,4,-2), CaTiO3:per(3.82,'Ca','Ti','O',2,4,-2),
    LaAlO3:per(3.79,'La','Al','O',3,3,-2), KTaO3:per(3.989,'K','Ta','O',1,5,-2),
    NaMgF3:per(3.83,'Na','Mg','F',1,2,-1), NaCl:rock(5.64,'Na','Cl',1), MgO:rock(4.21,'Mg','O',2),
    Si:{a:5.431,kind:'diamond',elements:['Si'],q:[0]}, Al:fcc(4.05,'Al'), Cu:fcc(3.615,'Cu'), Au:fcc(4.078,'Au')
  };
  const directions={'001':[[1,0,0],[0,1,0],[0,0,1]],'110':[[0,0,1],[1,-1,0],[1,1,0]],'111':[[1,-1,0],[1,1,-2],[1,1,1]]};
  const own=(o,k)=>Object.prototype.hasOwnProperty.call(o,k);
  const check=(ok,message)=>{if(!ok)throw new Error(message)};
  const isObject=o=>o&&typeof o==='object'&&!Array.isArray(o);
  function keys(o,names){check(isObject(o)&&Object.keys(o).every(k=>names.includes(k)),'Unsupported option');}
  function range(v,min,max,label,integer=false){
    check((integer?Number.isInteger(v):Number.isFinite(v))&&v>=min&&v<=max,label+' '+min+'–'+max+(integer?' (integer)':''));return v;
  }
  const gcd=(a,b)=>b?gcd(b,a%b):a;
  const mod=(x,n)=>((x%n)+n)%n;
  const round=x=>Number(x.toFixed(9));
  function formula(counts,reduce=true){
    const d=reduce?Object.values(counts).reduce(gcd):1;
    return Object.entries(counts).map(([k,v])=>k+(v===d?'':v/d)).join('');
  }
  function options(input){
    const defaults={preset:'CsPbI3',mode:'bulk',orientation:'001',nx:1,ny:1,nz:1,a:undefined,vacuum:16,termination:'A',symmetric:false,
      film:'SrTiO3',filmNx:undefined,filmNy:undefined,filmNz:1,filmA:undefined,filmTermination:'B',gap:2.5,shiftX:0,shiftY:0};
    keys(input,Object.keys(defaults));
    const o={...defaults,...input};
    for(const k of ['preset','film'])check(typeof o[k]==='string'&&own(presets,o[k]),'Unknown crystal preset');
    check(['bulk','slab','interface'].includes(o.mode),'Unknown model type');
    check(typeof o.orientation==='string'&&own(directions,o.orientation),'Use 001, 110 or 111');
    check(['A','B'].includes(o.termination)&&['A','B'].includes(o.filmTermination),'Unknown termination');
    check(typeof o.symmetric==='boolean','Symmetric must be boolean');
    if(o.a===undefined)o.a=presets[o.preset].a;
    if(o.filmA===undefined)o.filmA=presets[o.film].a;
    if(o.filmNx===undefined)o.filmNx=o.nx;
    if(o.filmNy===undefined)o.filmNy=o.ny;
    for(const k of ['a','filmA'])range(o[k],2,12,k);
    for(const k of ['nx','ny','nz','filmNx','filmNy','filmNz'])range(o[k],1,12,k,true);
    range(o.vacuum,0,100,'Vacuum / Å');range(o.gap,.5,15,'Gap / Å');
    for(const k of ['shiftX','shiftY'])range(o[k],-1,1,k);
    return o;
  }
  const fccSites=[[0,0,0],[0,.5,.5],[.5,0,.5],[.5,.5,0]];
  function motif(p){
    if(p.kind==='ABX3')return [[0,0,0,0],[.5,.5,.5,1],[.5,.5,0,2],[0,.5,.5,2],[.5,0,.5,2]];
    const base=fccSites.map(r=>[...r,0]);
    if(p.kind==='fcc')return base;
    const diamond=p.kind==='diamond';
    return base.concat(fccSites.map(([x,y,z])=>diamond?[x+.25,y+.25,z+.25,0]:[(x+.5)%1,y,z,1]));
  }
  // Integer orthogonal basis. Retain the lower face and exclude its translated upper face.
  function orient(name,hkl){
    const p=presets[name],axes=directions[hkl],norm=axes.map(r=>r.reduce((n,x)=>n+x*x,0));
    const planes=new Map();
    for(const [x,y,z,i] of motif(p))for(let j=-3;j<=3;j++)for(let k=-3;k<=3;k++)for(let l=-3;l<=3;l++){
      const uvw=axes.map(([a,b,c],h)=>((x+j)*a+(y+k)*b+(z+l)*c)/norm[h]);
      if(uvw.some(u=>u<0||u>=1))continue;
      const [u,v,w]=uvw;
      if(!planes.has(w))planes.set(w,{w,sites:[],counts:{}});
      const plane=planes.get(w),el=p.elements[i];
      plane.sites.push({u,v,el,role:'ABX'[i],q:p.q[i]});
      plane.counts[el]=(plane.counts[el]||0)+1;
    }
    const layers=[...planes.values()].sort((a,b)=>a.w-b.w);
    layers.forEach(l=>{l.label=formula(l.counts)});
    return {layers,scale:norm.map(Math.sqrt)};
  }
  function terminations(preset,orientation='001'){
    const o=options({preset,orientation}),ls=orient(o.preset,o.orientation).layers;
    return {A:ls[0].label,B:ls[1%ls.length].label};
  }
  function stack(o,film){
    const name=film?o.film:o.preset,a=film?o.filmA:o.a;
    const {layers,scale}=orient(name,o.orientation);
    const [nx,ny,nz]=film?[o.filmNx,o.filmNy,o.filmNz]:[o.nx,o.ny,o.nz];
    const bulk=o.mode==='bulk',n=layers.length,L=n*nz+(!bulk&&o.symmetric?1:0);
    const face=(film?o.filmTermination:o.termination)==='B'?1:0;
    const start=bulk?0:mod(face-(film?0:L-1),n);
    const planes=Array.from({length:L},(_,i)=>{
      const layer=layers[(i+start)%n];
      return {...layer,z:(Math.floor((i+start)/n)+layer.w-layers[start].w)*scale[2]*a};
    });
    const depth=bulk?nz*scale[2]*a:planes[L-1].z;
    const count=planes.reduce((s,p)=>s+p.sites.length,0);
    return {nx,ny,planes,depth,count,x:a*scale[0]*nx,y:a*scale[1]*ny};
  }
  // Search equal repeat ratios along both axes. Prefer lower atom count at equal mismatch.
  function match(input={}){
    const o=options(input),base=stack({...o,mode:'interface'},false),film=stack({...o,mode:'interface'},true);
    let best=null;
    for(let n=1;n<=12;n++)for(let m=1;m<=12;m++){
      const count=n*n*base.count+m*m*film.count;
      if(count>limit)continue;
      const mismatch=100*(m*o.filmA/(n*o.a)-1);
      if(!best||Math.abs(mismatch)<Math.abs(best.mismatch)-1e-9)best={nx:n,ny:n,filmNx:m,filmNy:m,mismatch,count};
    }
    return best;
  }
  function build(input={}){
    const o=options(input),base=stack(o,false),film=o.mode==='interface'?stack(o,true):null;
    const count=p=>p.count*p.nx*p.ny;
    check(count(base)+(film?count(film):0)<=limit,'Supercell exceeds '+limit+' atoms');
    const bulk=o.mode==='bulk',pad=bulk?0:o.vacuum/2;
    const L=[base.x,base.y,base.depth+(film?o.gap+film.depth:0)+2*pad].map(round);
    check(L[2]>eps,'Increase nz or vacuum');
    const atoms=[],sites=[];
    function append(part,slab,offset){
      const sx=part==='film'?o.shiftX:0,sy=part==='film'?o.shiftY:0;
      for(const p of slab.planes)for(let i=0;i<slab.nx;i++)for(let j=0;j<slab.ny;j++)for(const r of p.sites){
        const x=round(mod((i+r.u+sx)/slab.nx,1)*L[0])%L[0],y=round(mod((j+r.v+sy)/slab.ny,1)*L[1])%L[1];
        atoms.push({el:r.el,x,y,z:round(p.z+offset)});
        sites.push({part,role:r.role,q:r.q});
      }
    }
    append('base',base,pad);
    let fit=null;
    if(film){
      append('film',film,pad+base.depth+o.gap);
      const natural=[film.x,film.y];
      fit={natural,mismatch:natural.map((a,i)=>100*(a/L[i]-1)),strain:natural.map((a,i)=>100*(L[i]/a-1))};
    }
    const name=o.preset+(film?'-'+o.film:'')+'-'+o.orientation+'-'+o.mode;
    return inspect({name,options:o,atoms,sites,cell:L.map((a,i)=>L.map((_,j)=>i===j?a:0)),pbc:[true,true,bulk],fit,edits:0});
  }
  function inspect(m){
    const {atoms,sites,cell,options:o,fit}=m,bulk=o.mode==='bulk',n=atoms.length;
    const [X,Y,Z]=cell.map((r,i)=>r[i]);
    const counts={},layers=[],warnings=[],bonds=[];
    for(const k of [o.preset,...(fit?[o.film]:[])])for(const el of presets[k].elements)if(atoms.some(a=>a.el===el))counts[el]=0;
    let mass=0,q=0;
    const sorted=atoms.map((_,i)=>i).sort((a,b)=>atoms[a].z-atoms[b].z);
    for(const i of sorted){
      const {el,z}=atoms[i],s=sites[i];
      counts[el]=(counts[el]||0)+1; mass+=masses[el];
      if(!layers.length||Math.abs(layers.at(-1).z-z)>1e-5)layers.push({z,counts:{},formalCharge:0,indices:[]});
      const p=layers.at(-1);
      p.indices.push(i);p.counts[el]=(p.counts[el]||0)+1;
      p.formalCharge=s.q===null||p.formalCharge===null?null:p.formalCharge+s.q;
      q=s.q===null||q===null?null:q+s.q;
    }
    for(const p of layers)p.label=formula(p.counts);
    const depth=layers.at(-1).z-layers[0].z,vacuum=bulk?null:round(Z-depth);
    const strain=fit?Math.max(...fit.strain.map(Math.abs)):0;
    let min2=Math.min(X*X,Y*Y,Z*Z),nearest=[0,0],z2=Z*Z,inter2=Infinity;
    const kinds=sites.map(s=>presets[s.part==='film'?o.film:o.preset].kind);
    const radii=sites.map((s,i)=>(s.part==='film'?o.filmA:o.a)*({ABX3:.59,rocksalt:.59,diamond:.5,fcc:.78}[kinds[i]]));
    const coord=sites.map((s,i)=>s.role==='B'&&kinds[i]==='ABX3'?0:null);
    for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
      const a=atoms[i],b=atoms[j],si=sites[i],sj=sites[j];
      const x=Math.abs(a.x-b.x),y=Math.abs(a.y-b.y),z=Math.abs(a.z-b.z);
      const dx=Math.min(x,X-x),dy=Math.min(y,Y-y),dz=Math.min(z,Z-z),h2=dx*dx+dy*dy;
      const d2=h2+dz*dz;
      if(d2<min2){min2=d2;nearest=[i,j]}
      z2=Math.min(z2,h2+(Z-z)**2);
      if(si.part!==sj.part){if(si.part!=='extra'&&sj.part!=='extra')inter2=Math.min(inter2,h2+z*z);continue}
      const kind=kinds[i];
      const center=coord[i]!==null&&sj.role==='X'?i:coord[j]!==null&&si.role==='X'?j:-1;
      if((kind==='ABX3'&&center<0)||(kind==='rocksalt'&&si.role===sj.role))continue;
      const cutoff=radii[i]**2;
      if(h2+(bulk?dz: z)**2>=cutoff)continue;
      if(x*x+y*y+z*z<cutoff)bonds.push([i,j]);
      if(center>=0){
        // Count distinct equivalent neighbors, including both half-box images for a one-cell repeat.
        for(const u of [dx,X-dx])for(const v of [dy,Y-dy])for(const w of (bulk?[dz,Z-dz]:[z]))
          if(u*u+v*v+w*w<cutoff)coord[center]++;
      }
    }
    const cs=coord.filter(v=>v!==null);
    const coordination=cs.length?{centers:cs.length,mean:cs.reduce((s,v)=>s+v,0)/cs.length,under:cs.filter(v=>v<6).length}:null;
    const top=part=>sorted.filter(i=>sites[i].part===part);
    const base=top('base'),film=top('film');
    const gap=base.length&&film.length?atoms[film[0]].z-atoms[base.at(-1)].z:null;
    const valid=min2>=.01;
    if(!valid)warnings.push('overlap');else if(min2<1)warnings.push('close');
    if(strain>5)warnings.push('strain');
    if(!bulk&&vacuum<10)warnings.push('vacuum');
    if(gap!==null&&gap<=0)warnings.push('crossing');
    if(q===null)warnings.push('unknownCharge');else if(q!==0)warnings.push('charge');
    if(!bulk&&layers.some(l=>l.formalCharge))warnings.push('polar');
    const analysis={valid,count:n,counts,formula:formula(counts),composition:formula(counts,false),area:X*Y,volume:X*Y*Z,
      density:bulk?mass*1.6605390666/(X*Y*Z):null,depth,vacuum,gap,formalCharge:q,layers,
      nearestDistance:Math.sqrt(min2),nearest,zImageDistance:Math.sqrt(z2),interfaceDistance:Number.isFinite(inter2)?Math.sqrt(inter2):null,
      coordination,warnings,canEdit:valid&&n<=256&&Object.keys(counts).every(el=>light.includes(el))};
    return {...m,analysis,bonds};
  }
  function edit(model,change){
    keys(change,['op','index','el','x','y','z']);
    const {op,index}=change;
    check(['move','substitute','remove','add'].includes(op),'Unknown site edit');
    const atoms=model.atoms.slice(),sites=model.sites.slice();
    if(op!=='add')range(index,0,atoms.length-1,'Site index',true);
    if(op==='remove'){
      check(atoms.length>1,'Keep at least one site');atoms.splice(index,1);sites.splice(index,1);
    }else{
      const add=op==='add',i=add?atoms.length:index;
      check(i<limit,'Supercell exceeds '+limit+' atoms');
      const atom={...atoms[i]};
      if(change.el!==undefined)atom.el=change.el;
      check(typeof atom.el==='string'&&own(masses,atom.el),'Unknown element');
      for(const [j,key] of ['x','y','z'].entries()){
        const length=model.cell[j][j];
        const value=change[key]===undefined?atom[key]:change[key];
        range(value,0,length,key+' / Å');
        atom[key]=value===length&&model.pbc[j]?0:value;
      }
      if(add||atom.el!==atoms[i].el)sites[i]={part:add?'extra':sites[i].part,role:null,q:null};
      atoms[i]=atom;
    }
    return inspect({...model,edits:model.edits+1,atoms,sites});
  }
  function cluster(m){
    check(m.analysis.canEdit,'Finite editor requires 1–256 H–Ar atoms with no overlaps');
    const electrons=m.atoms.reduce((s,a)=>s+light.indexOf(a.el)+1,0);
    return {name:m.name,atoms:m.atoms.map(a=>({...a})),charge:0,multiplicity:1+electrons%2};
  }
  const decimal=x=>x.toFixed(10);
  const position=a=>[a.x,a.y,a.z].map(decimal).join(' ');
  function qe(m,v){
    keys(v,['ecutwfc','ecutrho','kx','ky','kz','task','pseudo','soc','freeze','smearing']);
    const els=Object.keys(m.analysis.counts),bulk=m.pbc[2],task=v.task??'scf';
    check(['scf','relax'].includes(task),'Invalid task');
    const w=range(v.ecutwfc??60,5,500,'ecutwfc'),rho=range(v.ecutrho??w*8,4*w,20*w,'ecutrho');
    const mesh=['kx','ky','kz'].map((k,i)=>range(v[k]??(!bulk&&i===2?1:Math.max(1,Math.ceil(24/m.cell[i][i]))),1,i===2&&!bulk?1:48,k,true));
    const pseudo=v.pseudo??{};keys(pseudo,els);
    const species=els.map(el=>{
      const file=pseudo[el]??(el+'.UPF');
      check(typeof file==='string'&&/^[a-zA-Z0-9][a-zA-Z0-9_.+-]{0,90}\.UPF$/i.test(file)&&!file.includes('..'),'Invalid UPF filename');
      return el+' '+masses[el]+' '+file;
    });
    const freeze=range(v.freeze??0,0,task==='relax'?m.analysis.layers.length-1:0,'Fixed planes',true);
    const fixed=new Set(m.analysis.layers.slice(0,freeze).flatMap(l=>l.indices));
    const soc=v.soc??false,smear=v.smearing??els.some(e=>['Al','Cu','Au'].includes(e));
    check(typeof soc==='boolean'&&typeof smear==='boolean','Invalid spin or occupation setting');
    return ['&CONTROL'," calculation = '"+task+"',"," prefix = 'aether',"," pseudo_dir = './',"," outdir = './',",'/',
      '&SYSTEM',' ibrav = 0,',' nat = '+m.atoms.length+',',' ntyp = '+els.length+',',' ecutwfc = '+w+',',' ecutrho = '+rho+',',
      smear?" occupations = 'smearing', smearing = 'mv', degauss = 0.01,":" occupations = 'fixed',",
      ...(soc?[' noncolin = .true., lspinorb = .true.,']:[]),'/', '&ELECTRONS',' conv_thr = 1.0d-8,','/',
      ...(task==='relax'?['&IONS'," ion_dynamics = 'bfgs',",'/']:[]),
      'ATOMIC_SPECIES',...species,'CELL_PARAMETERS angstrom',...m.cell.map(r=>r.map(decimal).join(' ')),
      'ATOMIC_POSITIONS angstrom',...m.atoms.map((a,i)=>a.el+' '+position(a)+(fixed.has(i)?' 0 0 0':'')),
      'K_POINTS automatic',mesh.join(' ')+' 0 0 0',''].join('\n');
  }
  function write(m,format,v={}){
    check(m?.analysis?.valid,'Resolve overlapping sites before export');
    const L=m.cell.map((r,i)=>r[i]);
    if(format==='qe')return qe(m,v);
    if(format==='xyz')return [m.atoms.length,'Lattice="'+m.cell.flat().map(decimal).join(' ')+'" Properties=species:S:1:pos:R:3 pbc="'+m.pbc.map(b=>b?'T':'F').join(' ')+'"',
      ...m.atoms.map(a=>a.el+' '+position(a)),''].join('\n');
    check(format==='cif','Unsupported file type');
    return ['data_aether',"_space_group_name_H-M_alt 'P 1'",'_space_group_IT_number 1',
      ...L.map((v,i)=>'_cell_length_'+'abc'[i]+' '+decimal(v)),...['alpha','beta','gamma'].map(a=>'_cell_angle_'+a+' 90'),
      'loop_','_space_group_symop_operation_xyz',"'x,y,z'",'loop_','_atom_site_label','_atom_site_type_symbol',
      '_atom_site_fract_x','_atom_site_fract_y','_atom_site_fract_z','_atom_site_occupancy',
      ...m.atoms.map((a,i)=>a.el+(i+1)+' '+a.el+' '+[a.x,a.y,a.z].map((x,j)=>decimal((x/L[j])%1)).join(' ')+' 1'),''].join('\n');
  }
  // The editor and its worker share the exact same lattice search and geometry checks.
  function workerSource(){
    return '('+installMaterials.toString()+')();\n'+`self.onmessage=({data})=>{
      try{
        const best=Materials.match(data);
        if(!best)return postMessage({unmatched:true});
        const {nx,ny,filmNx,filmNy}=best;
        postMessage({building:best.count});
        postMessage({result:Materials.build({...data,nx,ny,filmNx,filmNy})});
      }catch(e){postMessage({error:e.message})}
    }`;
  }
  globalThis.Materials=Object.freeze({presets,build,match,terminations,edit,write,cluster,workerSource,elements:Object.keys(masses),limit});
})();
