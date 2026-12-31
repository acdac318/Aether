// Both the built-in benchmark and contributed files are read-only. Loading a
// file must never install a calculation, execute code or imply verification.
function databaseReader() {
  const limit=32*1024*1024;
  const normalize=s=>s.normalize('NFKC').toLowerCase();
  function native(db,check){
    const refs=new Map(check.rows.map(([key,energy,delta])=>[key,{energy,delta}]));
    return db.rows.map(([el,d,method,basisSet,energy,iterations,digest])=>({
      driver:db.driver,digest,input:{...db.defaults,method,basisSet,atoms:[{el,x:0,y:0,z:0},{el:'H',x:d,y:0,z:0}]},
      formula:el==='H'?'H2':el==='F'?'HF':'LiH',distance:d,energy,iterations,converged:true,
      comparison:{engine:check.engine,...refs.get(digest),unit:'Ha'}
    }));
  }
  function github(url){
    const u=new URL(url);
    if(u.protocol!=='https:'||u.username||u.password||u.port||u.search||u.hash)throw Error();
    const path=u.pathname.slice(1).split('/');
    if(u.hostname==='github.com'&&path[2]==='blob')path.splice(2,1);
    else if(u.hostname!=='raw.githubusercontent.com')throw Error();
    if(path.length<4||path.some(k=>!k||/%(?:2f|5c|00)/i.test(k))||!path.slice(0,2).every(k=>/^[a-z0-9._-]+$/i.test(k))||!/\.(jsonl?|ndjson)$/i.test(path.at(-1)))throw Error();
    const [user,repo,ref,...file]=path;
    return {raw:'https://raw.githubusercontent.com/'+path.join('/'),
      page:'https://github.com/'+[user,repo,'blob',ref,...file].join('/'),user,repo,ref};
  }
  async function download(url,signal){
    const source=github(url);
    const response=await fetch(source.raw,{credentials:'omit',referrerPolicy:'no-referrer',redirect:'error',signal});
    if(!response.ok||Number(response.headers.get('Content-Length'))>limit)throw Error();
    const stream=response.body.getReader(),decoder=new TextDecoder('utf-8',{fatal:true});
    let bytes=0,text='';
    while(true){
      const {done,value}=await stream.read();
      if(done)break;
      bytes+=value.byteLength;
      if(bytes>limit){await stream.cancel();throw Error()}
      text+=decoder.decode(value,{stream:true});
    }
    return {text:text+decoder.decode(),source};
  }
  function record(packet){
    const legacy=packet?.format==='aether.catalog-row.v1';
    if(legacy&&!/^[a-f0-9]{64}$/.test(packet.digest))throw Error();
    if(!legacy&&packet?.format!=null&&packet.format!=='aether.calculation.v1')throw Error();
    const input=legacy?packet.spec:packet.input,energy=legacy?packet.result?.energy:packet.energy;
    const name=packet.name??input?.name??'';
    if(typeof name!=='string'||!Number.isFinite(energy)||typeof input?.method!=='string'||!input.method.trim())throw Error();
    const basis=input.basisSet??input.basis;
    if(basis!=null&&typeof basis!=='string')throw Error();
    if(packet.unit!=null&&packet.unit!=='Ha')throw Error();
    const atoms=input.atoms;
    if(!Array.isArray(atoms)||!atoms.length||atoms.length>50000)throw Error();
    for(const a of atoms){
      if(!a||!Molecule.elements.includes(a.el)&&a.el!=='D'&&a.el!=='T'||!/^[A-Z][a-z]?$/.test(a.el)||
          !['x','y','z'].every(k=>Number.isFinite(a[k])&&Math.abs(a[k])<=1e6))throw Error();
    }
    const f=Molecule.formula(atoms).normalize('NFKC');
    const formula=({FH:'HF',HLi:'LiH'})[f]||f;
    const [a,b]=atoms,distance=atoms.length===2?Math.hypot(a.x-b.x,a.y-b.y,a.z-b.z):null;
    return {input,energy,name:name.trim(),formula,distance,packet,imported:true};
  }
  function parse(text){
    let items;
    try{items=JSON.parse(text)}catch{
      items=text.split(/\r?\n/).filter(line=>line.trim()).map(line=>JSON.parse(line));
    }
    if(!Array.isArray(items))items=[items];
    if(!items.length||items.length>10000)throw Error();
    return items.map(record);
  }
  function index(rows,t){
    return rows.map(row=>{
      const title=t[row.formula]||row.name||t.molecule;
      const key=row.formula+'|'+(t[row.formula]?'':normalize(row.name||''));
      return {row,key,title,text:null};
    });
  }
  function search(indexed,query){
    const words=normalize(query).trim().split(/\s+/).filter(Boolean),groups=new Map();
    for(const item of indexed){
      const {row,key,title}=item;
      // Most visitors just expand one molecule. Materialise the search
      // strings only for an actual query and reuse until the next refresh.
      if(words.length){
        item.text??=normalize([row.formula,title,row.name,row.input.method,row.input.basisSet,row.input.basis,row.input.task,
          row.distance,row.energy,row.comparison?.engine,row.source?.page,row.localName,row.digest].join(' '));
        if(!words.every(w=>item.text.includes(w)))continue;
      }
      if(!groups.has(key))groups.set(key,{key,title,formula:row.formula,rows:[]});
      groups.get(key).rows.push(row);
    }
    return Array.from(groups.values());
  }
  return {native,github,download,parse,index,search,limit};
}

// Render real coordinates using the Aether palette and bond finder. A slight
// rotation separates depth layers. Large geometries use dots to avoid quadratic
// numbers of bonds in a compact thumbnail.
function databaseDiagram(row){
  const canvas=document.createElement('canvas');
  canvas.setAttribute('aria-hidden','true');canvas.width=360;canvas.height=200;
  const ctx=canvas.getContext('2d');
  if(!ctx)return canvas;
  const atoms=row.input.atoms.map(a=>a.el==='D'||a.el==='T'?{...a,el:'H'}:a);
  const small=atoms.length<=256;
  const pts=atoms.map(({el,x,y,z})=>{
    const u=.91*x-.41*z,v=.95*y+.31*(.41*x+.91*z);
    return {el,x:.98*u-.2*v,y:-.2*u-.98*v,z:.95*(.41*x+.91*z)-.31*y,
      r:small?({H:.24,Li:.45,C:.35,N:.35,O:.34,F:.33,Cl:.41}[el]||.36):.16};
  });
  const extents=['x','y'].map(k=>[Math.min(...pts.map(a=>a[k]-a.r)),Math.max(...pts.map(a=>a[k]+a.r))]);
  const [[left,right],[top,bottom]]=extents;
  const k=Math.min(306/(right-left),150/(bottom-top));
  for(const p of pts){
    p.x=180+(p.x-(left+right)/2)*k;p.y=100+(p.y-(top+bottom)/2)*k;p.r*=k;
  }
  if(small)for(const [i,j] of Molecule.bonds(atoms)){
    const a=pts[i],b=pts[j];
    ctx.lineWidth=Math.min(24,.132*k);ctx.strokeStyle='#929aa9';ctx.lineCap='round';
    ctx.beginPath();ctx.moveTo(a.x,a.y);ctx.lineTo(b.x,b.y);ctx.stroke();
  }
  for(const {el,x,y,r} of pts.sort((a,b)=>a.z-b.z)){
    ctx.beginPath();ctx.arc(x,y,r,0,Math.PI*2);
    ctx.fillStyle=el==='H'?'#e7ebf2':Molecule.color(el)||'#8994aa';ctx.fill();
    if(!small)continue;
    const shine=ctx.createRadialGradient(x-.35*r,y-.42*r,.04*r,x-.15*r,y-.2*r,1.26*r);
    shine.addColorStop(0,'#ffffffdf');shine.addColorStop(.36,'#ffffff0a');
    shine.addColorStop(.6,'#10172b13');shine.addColorStop(.9,'#10172b85');shine.addColorStop(1,'#10172b40');
    ctx.fillStyle=shine;ctx.fill();
  }
  return canvas;
}

function installDatabase(db,check,translations,catalog){
  const reader=databaseReader(),base=reader.native(db,check),imports=new Map();
  const root=by('database'),list=root.querySelector('.entries'),search=root.querySelector('[type=search]');
  const form=root.querySelector('form'),url=form.querySelector('[type=url]'),load=form.querySelector('button');
  const status=by('loaded'),restore=by('restoreRows'),prompt=by('dbPrompt'),pages=by('dbPages');
  const save=root.querySelector('.json'),perPage=12;
  const example=base.find(r=>r.formula==='H2'&&r.distance===.74&&r.input.method==='rhf'&&r.input.basisSet==='sto-3g');
  const sample={format:'aether.calculation.v1',name:'Hydrogen',
    input:{method:example.input.method,basisSet:example.input.basisSet,charge:example.input.charge,
      multiplicity:example.input.multiplicity,atoms:example.input.atoms},energy:example.energy,unit:'Ha'};
  const el=(name,text,cls)=>{
    const node=document.createElement(name);
    if(text!=null)node.textContent=text;
    if(cls)node.className=cls;
    return node;
  };
  function button(text,fn){
    const node=el('button',text);node.type='button';node.onclick=fn;return node;
  }
  const pretty=f=>f.replace(/[0-9]/g,x=>'₀₁₂₃₄₅₆₇₈₉'[+x]);
  let labels,indexed,matching,page=0,active;
  function nav(box,total,current,go){
    box.replaceChildren();
    box.hidden=total<=perPage;
    const prev=button(dict().prev,()=>go(current-1)),next=button(dict().next,()=>go(current+1));
    prev.disabled=current===0;next.disabled=(current+1)*perPage>=total;
    const output=el('output',(current*perPage+1)+'–'+Math.min(total,(current+1)*perPage)+' / '+total);
    output.dir='ltr';box.append(prev,output,next);
  }
  function groupCard(group){
    const {title,formula,rows}=group;
    const card=el('details',null,'entry dbGroup'),head=el('summary');
    const label=el('span',null,'dbName'),symbol=el('strong',pretty(formula));symbol.dir='ltr';
    label.append(symbol,el('span',title));
    // Pick an actual record near a typical bond length for each bundled scan.
    // For a custom or filtered set, the preview always uses an available row.
    const target={H2:.74,LiH:1.60,HF:.92}[formula];
    const cover=target?rows.reduce((a,b)=>Math.abs(b.distance-target)<Math.abs(a.distance-target)?b:a):rows[0];
    head.append(databaseDiagram(cover),label,el('i',null,'dbArrow'));card.append(head);
    card.ontoggle=()=>{
      if(!card.open||card.children.length>1)return;
      const panel=el('div',null,'dbBody'),table=el('table'),wrap=el('div',null,'dbScroll');
      const pager=el('div',null,'pager'),source=el('p',null,'dbSource'),pre=el('pre');
      const hasR=rows.some(r=>r.distance!=null),hasCheck=rows.some(r=>r.comparison);
      const header=table.createTHead().insertRow();
      const columns=[labels.method,labels.basis];
      if(hasR)columns.push(labels.distance+' (Å)');
      columns.push(labels.energy+' (Ha)');
      if(hasCheck)columns.push('Δ PySCF (Ha)');
      columns.push('JSON');
      for(const title of columns)header.append(el('th',title));
      const body=table.createTBody();pre.dir='ltr';wrap.append(table);
      panel.append(wrap,pager,source,pre,button(dict().copy,e=>copy(e.currentTarget,pre)));
      card.append(panel);
      function show(n){
        body.replaceChildren();
        function select(tr,row){
          for(const line of body.rows)line.querySelector('button').setAttribute('aria-pressed',String(line===tr));
          source.replaceChildren();
          if(row.imported){
            source.append(labels.unverified+' · ');
            if(row.source){
              const link=el('a',row.source.user+'/'+row.source.repo+' · '+row.source.ref);
              link.href=row.source.page;link.rel='noopener noreferrer';link.target='_blank';
              source.append(link);
            }else source.append(row.localName);
          }else source.textContent='Aether · '+row.comparison.engine;
          pre.textContent=JSON.stringify(row.packet||row,null,2);
          head.querySelector('canvas').replaceWith(databaseDiagram(row));
        }
        for(const row of rows.slice(n*perPage,(n+1)*perPage)){
          const tr=body.insertRow();
          const fields=[row.input.method,row.input.basisSet||row.input.basis||'—'];
          if(hasR)fields.push(row.distance==null?'—':row.distance.toFixed(4));
          fields.push(row.energy.toFixed(10));
          if(hasCheck)fields.push(row.comparison?.delta?.toExponential(2)??'—');
          for(const value of fields){
            const cell=tr.insertCell();cell.dir='ltr';cell.textContent=value;
          }
          const inspect=button('{ }',()=>select(tr,row));
          inspect.setAttribute('aria-label','JSON · '+fields.join(' · '));
          tr.insertCell().append(inspect);
          if(row.imported){
            tr.cells[0].append(el('small',row.source?.user||labels.unverified));
          }
          if(body.rows.length===1)select(tr,row);
        }
        nav(pager,rows.length,n,x=>{show(x);panel.scrollIntoView({block:'start'})});
      }
      show(0);
    };
    return card;
  }
  function draw(){
    list.replaceChildren(...matching.slice(page*perPage,(page+1)*perPage).map(groupCard));
    if(!matching.length)list.append(el('p',dict().empty));
    save.disabled=!matching.length;
    nav(pages,matching.length,page,x=>{page=x;draw();search.scrollIntoView({block:'start'})});
  }
  function update(){
    page=0;matching=reader.search(indexed,search.value);
    draw();
  }
  function refresh(){
    labels=translations[lang.value]||translations.en;
    for(const node of root.querySelectorAll('[data-db]'))node.textContent=labels[node.dataset.db];
    search.placeholder=labels.search;
    search.setAttribute('aria-label',labels.search);
    prompt.textContent=labels.prompt+'\n\n'+JSON.stringify(sample);
    const rows=[...[...imports.values()].flat(),...base];
    restore.hidden=!imports.size;
    status.textContent=imports.size?labels.unverified+' · '+(rows.length-base.length):'';
    indexed=reader.index(rows,labels);
    update();
  }
  function ingest(text,source,localName){
    const rows=reader.parse(text);
    for(const row of rows){row.source=source;row.localName=localName}
    imports.set(source?.page||localName,rows);
    search.value='';refresh();
  }
  form.onsubmit=async e=>{
    e.preventDefault();
    if(active)return;
    active=new AbortController();
    const request=active,timer=setTimeout(()=>request.abort(),30000);
    load.disabled=true;status.textContent='GitHub …';
    try{
      const {source,text}=await reader.download(url.value.trim(),request.signal);
      if(active===request)ingest(text,source);
    }catch{if(active===request)status.textContent=labels.invalid}
    finally{
      clearTimeout(timer);
      if(active===request){active=null;load.disabled=false}
    }
  };
  for(const item of catalog.sources){
    const src=reader.github(item.url);
    if(!/^[0-9a-f]{40}$/.test(src.ref))throw Error('A reviewed dataset needs a fixed commit');
    by('dbIndex').append(button(src.user+'/'+src.repo+' · '+src.ref.slice(0,8),()=>{
      url.value=src.page;form.requestSubmit();
    }));
  }
  by('dbFile').onclick=()=>by('localRows').click();
  by('localRows').onchange=async e=>{
    const file=e.target.files[0];if(!file)return;
    try{
      if(file.size>reader.limit)throw Error();
      ingest(await file.text(),null,file.name);
    }catch{status.textContent=dict().invalid}
    finally{e.target.value=''}
  };
  restore.onclick=()=>{
    active?.abort();active=null;load.disabled=false;imports.clear();
    search.value=url.value='';refresh();
  };
  save.onclick=()=>{
    const rows=matching.flatMap(g=>g.rows.map(r=>r.imported?{...r.packet,previewSource:r.source?.page||r.localName}:r));
    const link=el('a');link.download='aether-database.json';
    link.href=URL.createObjectURL(new Blob([JSON.stringify(rows,null,2)],{type:'application/json'}));
    link.click();setTimeout(()=>URL.revokeObjectURL(link.href),60000);
  };
  by('dbCopy').onclick=e=>copy(e.currentTarget,prompt);
  search.oninput=update;
  lang.addEventListener('change',refresh);
  refresh();
}
