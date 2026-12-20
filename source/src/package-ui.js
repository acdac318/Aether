;(()=>{
'use strict';
const P=AetherPackages, R=packageResources, t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const enc=new TextEncoder(), $p=id=>document.getElementById('pkg'+id);
const button=(id,label,cls='btn')=>'<button type="button" class="'+cls+'" id="pkg'+id+'">'+label+'</button>';
const primaryButton=(id,en,ja)=>button(id,t(en,ja),'btn primary');
const note=(en,ja)=>'<p class="pkHint">'+t(en,ja)+'</p>';
const json=x=>JSON.stringify(x,null,2)+'\n';
const liveCircuits=new Map();
let request,epoch=0,dbPromise;
function db(){
  return dbPromise??=new Promise((resolve,reject)=>{
    const req=indexedDB.open('aether.packages.v1',1);
    req.onupgradeneeded=()=>req.result.createObjectStore('library',{keyPath:'key'});
    req.onsuccess=()=>resolve(req.result);
    req.onerror=()=>{dbPromise=null;reject(req.error)};
  });
}
async function records(action='getAll',arg){
  const database=await db();
  return new Promise((resolve,reject)=>{
    const tx=database.transaction('library',action==='getAll'?'readonly':'readwrite'),s=tx.objectStore('library');
    const req=action==='getAll'?s.getAll():s[action](arg);
    tx.oncomplete=()=>resolve(req.result);
    tx.onabort=()=>reject(tx.error||Error('Library unavailable'));
  });
}
function info(message,bad=false){
  const box=$p('Info');
  if(box){box.textContent=message;box.classList.toggle('pkError',bad)}
}
function listen(id,fn){
  const b=$p(id);
  if(!b)return;
  const n=epoch;
  b.onclick=async e=>{
    if(b.disabled)return;
    b.disabled=true;info('');
    try{await fn(e,n)}catch(err){if(n===epoch)info(err.message,true)}
    finally{b.disabled=false}
  };
}
const valid=n=>epoch===n&&panel.open&&$p('Body');
function screen(body){
  epoch++;request?.abort();request=null;
  show('Aether Packages','','<section id="pkgBody">'+body+'<div id="pkgInfo" role="status"></div></section>',true);
  listen('Back',home);
  return epoch;
}
panel.addEventListener('close',()=>{if(!panel.open){epoch++;request?.abort()}});
async function copy(value){
  try{await navigator.clipboard.writeText(value);info(t('Copied','コピーしました'))}
  catch{const a=document.createElement('textarea');a.value=value;$p('Info').replaceChildren(a);a.select()}
}
// Both pages come exclusively from the bundled resources, never from a package or a job.
function embeddedSite(pages,homeFirst,workspace,initialLanguage){
  function render(home,locale){
    const html=new TextDecoder().decode(Uint8Array.from(atob(pages[home?0:1]),x=>x.charCodeAt(0)));
    document.open();
    window.aetherEmbedded=true;
    window.aetherMediaBase=workspace.slice(0,workspace.lastIndexOf('/')+1);
    window.aetherSiteLanguage=locale;
    document.write(html);
    document.close();
    const language=document.getElementById(home?'lang':'language');
    // Translated guide sections can change after the popup has opened.
    document.addEventListener('click',e=>{
      if(e.target.closest(home?'[data-guide]':'.brand,.catalogLink')){
        e.preventDefault();
        if(location.hash)history.replaceState(null,'',location.href.split('#')[0]);
        const catalog=e.target.closest('.catalogLink');
        render(!home,language.value);
        if(catalog)location.hash='packages';
      }else if(home&&e.target.closest('[data-app]')){
        e.preventDefault();
        const hash=e.target.closest('[data-app]').hash;
        if(/^#tutorial=[a-z-]+&lang=[a-zA-Z-]+$/.test(hash))location.assign(workspace+(location.search==='?lesson'?'':'?lesson')+hash);
        else window.close();
      }
    });
    window.scrollTo(0,0);
  }
  const lesson=location.search==='?lesson';
  const lang=lesson?new URLSearchParams(location.hash.slice(1)).get('lang')||initialLanguage:initialLanguage;
  render(homeFirst,lang);
  if(lesson)location.hash='for-human';
}
const onlineSite=location.protocol==='https:'||location.protocol==='http:'&&location.port!=='4317';
const homeLink=document.getElementById('aetherHome');
// An extracted website can be in any directory. Only accept known layouts,
// never an arbitrary return URL. Standalone desktop sessions have no sibling site.
function siteEntry(){
  if(onlineSite)return './home.html';
  if(location.protocol!=='file:'||location.hash.startsWith('#desktop'))return null;
  const origin=new URLSearchParams(location.search).get('home');
  if(origin==='docs'&&/\/dist\/index\.html$/i.test(location.pathname))return '../docs/home.html';
  if(origin==='index'&&/\/Aether\.html$/i.test(location.pathname))return './index.html';
  if(origin==='home'||/\/(?:release|web|pages)\/(?:Aether|index)\.html$/i.test(location.pathname))return './home.html';
  return null;
}
const homePath=siteEntry();
function homeURL(hash=''){
  const lang=AetherLocale.siteCode(globalThis.interfaceLanguage||'en');
  // A lesson may also have been opened from a direct local bookmark.
  const fallback=location.protocol==='file:'&&/\/dist\/index\.html$/i.test(location.pathname)?'../docs/home.html':'./home.html';
  const href=(homePath||fallback)+'?lang='+encodeURIComponent(lang)+hash;
  return AetherTheme.link(href);
}
globalThis.updateWorkspaceHome=()=>{
  if(homeLink&&homePath&&globalThis.interfaceLanguage)homeLink.setAttribute('href',homeURL('#home'));
};
addEventListener('aether-appearance',globalThis.updateWorkspaceHome);
globalThis.returnToGuide=()=>{
  try{
    const origin=JSON.parse(sessionStorage.getItem('aether.lesson.from'));
    if(origin?.to===location.href&&history.length>1&&new URL(origin.from).origin===location.origin&&new URL(origin.from).hash==='#for-human'){
      history.back();return;
    }
  }catch{}
  if(!homePath&&location.search==='?lesson'){
    guide(window,true);return;
  }
  location.assign(homeURL('#for-human'));
};
if(homeLink&&!homePath){
  homeLink.target='_blank';
  homeLink.onclick=e=>{
    e.preventDefault();
    const win=window.open('about:blank','_blank');if(!win)return;
    win.opener=null;guide(win,true);
  };
}
function guide(target,homeFirst=false){
  const initialLanguage=AetherLocale.siteCode(globalThis.interfaceLanguage);
  if(onlineSite){
    location.assign('./how-to-make-aether-package.html?lang='+encodeURIComponent(initialLanguage));return;
  }
  const contents=new TextDecoder().decode(Uint8Array.from(atob(R.guide),x=>x.charCodeAt(0)));
  // A self-contained guide also works from a single offline Aether.html.
  const links={'aether-package.schema.json':new Blob([R.schema],{type:'application/json'}),'aether-package-starter.zip':new Blob([Uint8Array.from(atob(R.starter),x=>x.charCodeAt(0))],{type:'application/zip'})};
  const tab=homeFirst?target:window.open('about:blank','_blank');
  if(tab)tab.opener=null;
  Promise.all(Object.entries(links).map(async ([name,blob])=>{
    const data=await new Promise((resolve,reject)=>{const reader=new FileReader();reader.onload=()=>resolve(reader.result);reader.onerror=reject;reader.readAsDataURL(blob)});
    return [name,data];
  })).then(assets=>{
    let page=contents;
    for(const [name,data] of assets)page=page.replaceAll('href="./'+name+'"','href="'+data+'" download="'+name+'"');
    if(!tab){download('how-to-make-aether-package.html',page,'text/html;charset=utf-8');return}
    const bytes=new TextEncoder().encode(page);
    const encoded=btoa(Array.from(bytes,b=>String.fromCharCode(b)).join(''));
    const homeSource=new TextDecoder().decode(Uint8Array.from(atob(R.home),x=>x.charCodeAt(0))).replace('href="./aether-package-starter.zip"',()=> 'href="'+assets.find(([k])=>k.endsWith('.zip'))[1]+'"');
    const homeBytes=btoa(Array.from(new TextEncoder().encode(homeSource),b=>String.fromCharCode(b)).join(''));
    const workspace=JSON.stringify(location.href.split(/[?#]/)[0]).replaceAll('<','\\u003c');
    const call='('+embeddedSite.toString()+')('+JSON.stringify([homeBytes,encoded])+','+Boolean(homeFirst)+','+workspace+','+JSON.stringify(initialLanguage)+')';
    const doc='<!doctype html><html><head><meta charset="utf-8"></head><body><script>setTimeout(function(){'+call+'},0)<\/script></body></html>';
    // Keep an offline popup in its original local context. Chromium rejects
    // file navigation from a blob document even when generated by that file.
    if(location.protocol==='file:'){
      tab.document.open();tab.document.write(doc);tab.document.close();return;
    }
    const url=URL.createObjectURL(new Blob([doc],{type:'text/html;charset=utf-8'}));
    tab.location.replace(url);setTimeout(()=>URL.revokeObjectURL(url),60000);
  }).catch(e=>{tab?.close();info(e.message,true)});
}
const kind=m=>({circuit:t('Quantum circuit','量子回路'),extension:t('Browser','ブラウザ'),python:'Python',ase:'ASE'})[m.kind];
const categoryTitle=id=>{
  const title={
    'electronic-structure':['Electronic structure','電子状態'],'molecular-mechanics':['Molecular mechanics','分子力学'],
    structure:['Structure','分子構造'],dynamics:['Dynamics','動力学'],reactions:['Reactions','化学反応'],
    spectroscopy:['Spectroscopy','分光'],materials:['Materials','材料'],'quantum-computing':['Quantum computing','量子計算'],
    'machine-learning':['Machine learning','機械学習'],analysis:['Analysis','解析'],visualization:['Visualization','可視化'],
    workflow:['Workflow','ワークフロー'],interoperability:['Interoperability','データ連携'],education:['Education','教育'],
    other:['Other','その他'],uncategorized:['Uncategorized','未分類']
  }[P.categories.includes(id)?id:'uncategorized'];
  return t(...title);
};
const sub=m=>[categoryTitle(m.category),kind(m),m.version,(m.authors||[]).join(', '),m.year].filter(Boolean).join('  ·  ');
function entry(id,m){
  return button(id,'<span><b translate="no">'+esc(m.name)+'</b><small translate="no">'+esc(sub(m))+'</small></span><span aria-hidden="true">›</span>','pkEntry');
}
async function home(){
  const n=screen(`<div class="pkLoad"><label>GitHub<input type="url" id="pkgURL" autocomplete="off" spellcheck="false" placeholder="https://github.com/owner/repository"></label>
    ${primaryButton('Fetch','Review','内容を確認')}</div>
    <div class="pkRow">${button('Local',t('Open local files','ファイルから開く'),'link')}
      ${button('Guide','How to make Aether Package','link')}</div>
    <div class="pkRow">${btn('packageHub',t('Package 2.0 · Extensions','Package 2.0 · 拡張機能'))}${btn('profiles',t('Environments','研究環境'))}</div>
    <input hidden id="pkgFile" type="file" accept=".json,.py,.aetherpkg,.aetherprofile,.aetherbundle" multiple>
    <div class="pkRow">
      <label style="flex:1;min-width:145px">${t('Category','主分類')}<select id="pkgCategory"></select></label>
      <label style="flex:1.4;min-width:155px">${t('Search packages and tags','パッケージとタグを検索')}<input type="search" id="pkgSearch" autocomplete="off" spellcheck="false"></label>
    </div>
    <div id="pkgEmpty" class="small" role="status" hidden>${t('No matching packages.','一致するパッケージはありません。')}</div>
    <div id="pkgLibrary"></div>
    <div id="pkgSamples"><h3>${t('Try a sample','サンプルを試す')}</h3>
    <div class="pkList">${R.samples.map((s,i)=>entry('Sample'+i,JSON.parse(s.manifest))).join('')}</div></div>`);
  listen('Guide',()=>guide());
  listen('Local',()=>{info(t('Select aether.json together with adapter.py if supplied.','aether.json と、同梱の adapter.py があれば一緒に選択してください。'));$p('File').click()});
  $p('File').onchange=async e=>{
    const files=[...e.target.files];e.target.value='';
    try{
      if(files.length===1&&/\.(aetherpkg|aetherprofile|aetherbundle)$/i.test(files[0].name))return await readFile(files[0]);
      const file=files.find(f=>f.name.endsWith('.json')),py=files.find(f=>f.name==='adapter.py');
      if(files.length!==(py?2:1)||!file||file.size>Extensions.maxBytes)throw Error(t('Choose one manifest up to 256 KiB and optionally adapter.py.','256 KiB以内のJSON 1件と必要な adapter.py を指定してください。'));
      await read(new Uint8Array(await file.arrayBuffer()),file.name,py||null,n);
    }catch(err){if(valid(n))info(err.message,true)}
  };
  listen('Fetch',async()=>{
    const url=$p('URL').value.trim();
    if(!/^https:\/\/(?:github\.com|raw\.githubusercontent\.com)\//i.test(url))throw Error(t('Use a public GitHub URL. For an unpackaged paper or tool, open the conversion guide above.','公開GitHubのURLを指定してください。未変換の論文やツールには、上の作成ガイドをご利用ください。'));
    await read(url,'',null,n);
  });
  $p('URL').onkeydown=e=>{if(e.key==='Enter')$p('Fetch').click()};
  R.samples.forEach((s,i)=>listen('Sample'+i,()=>read(s.manifest,'aether.json',s.adapter&&enc.encode(s.adapter),n)));
  const rows=R.samples.map((x,i)=>({button:$p('Sample'+i),m:JSON.parse(x.manifest),group:'Samples'}));
  const categories=$p('Category'),search=$p('Search');
  const filter=()=>{
    const q=search.value.toLowerCase().trim().split(/\s+/);
    const groups=new Set();
    for(const {m,button,group} of rows){
      const name=m.category||'uncategorized';
      const text=[name,categoryTitle(name),m.id,m.name,m.version,m.kind,m.description,m.doi,
        ...(m.authors||[]),...(m.packagers||[]),...(m.tags||[])].join(' ').toLowerCase();
      const visible=(!categories.value||categories.value===name)&&q.every(k=>text.includes(k));
      button.style.display=visible?'':'none';
      if(visible)groups.add(group);
    }
    for(const g of ['Library','Samples'])$p(g).hidden=!groups.has(g);
    $p('Empty').hidden=groups.size>0;
  };
  const refresh=()=>{
    const active=categories.value,used=new Set(rows.map(({m})=>m.category||'uncategorized'));
    categories.replaceChildren(new Option(t('All categories','すべての分類'),''),...[...P.categories,'uncategorized']
      .filter(k=>used.has(k)).map(k=>new Option(categoryTitle(k),k)));
    categories.value=active;filter();
  };
  search.oninput=filter;categories.onchange=filter;refresh();
  try{
    const stored=await records();if(!valid(n))return;
    const library=$p('Library');
    if(!stored.length){library.hidden=true;return}
    library.innerHTML='<h3>'+t('Library','ライブラリ')+'</h3><div class="pkList">'+stored.map((s,i)=>entry('Item'+i,s.manifest)).join('')+'</div>';
    stored.forEach((s,i)=>rows.push({button:$p('Item'+i),m:s.manifest,group:'Library'}));
    refresh();
    stored.forEach((x,i)=>listen('Item'+i,async()=>{const p=await P.restore(x,resolvePolicy);if(valid(n))await detail(p,true,x.settings)}));
  }catch(e){if(valid(n))info(e.message,true)}
}
async function resolvePolicy(m){
  if(!globalThis.studyAPI?.ready())return null;
  try{
    const rows=await studyAPI.call('packageLimits');
    return rows.find(x=>x.key===m.id+'@'+m.version&&x.sha256===m.adapter.sha256&&x.kind===m.kind)?.policy;
  }catch{return null}
}
async function read(input,filename,adapter,n){
  if(!valid(n))return;
  request?.abort();const ac=request=new AbortController();
  info(t('Checking manifest and SHA-256…','内容と SHA-256 を照合中…'));
  const raw=await Extensions.read(input,{filename,signal:ac.signal});
  if(!valid(n)||ac.signal.aborted)return;
  let format;
  try{format=JSON.parse(raw.text)?.format}catch{}
  if(globalThis.AetherLab&&AetherLab.accepts({format}))return AetherLab.open(JSON.parse(raw.text),raw.source);
  if(format!==P.format){
    const ext=await Extensions.load(raw.bytes,{filename:raw.filename});
    ext.source=raw.source;
    if(valid(n)&&!ac.signal.aborted)showExtension(ext);
    return;
  }
  const pkg=await P.parse(raw,{resolvePolicy,adapter,signal:ac.signal});
  if(raw.source!=='local'){
    try{
      const bytes=await Extensions.licenseFile(raw.source,ac.signal);
      pkg.licenseText=new TextDecoder('utf-8',{fatal:true,ignoreBOM:true}).decode(bytes);
      pkg.licenseReview={...P.licenseReview(pkg.manifest.license,pkg.licenseText),sha256:await P.hash(bytes)};
    }catch{pkg.licenseReview=P.licenseReview(pkg.manifest.license)}
  }
  if(valid(n)&&!ac.signal.aborted)await review(pkg,n);
}
async function review(pkg,n){
  const old=(await records()).find(x=>x.key===pkg.key);
  if(!valid(n))return;
  if(old&&pkg.digest!==old.digest)throw Error(t('This version already exists with a different manifest. Ask the publisher for a new version.','同じ版に異なる内容が登録済みです。公開者に新しいバージョンを依頼してください。'));
  if(old)return detail(pkg,true,old.settings);
  return detail(pkg,false);
}
function details(p){
  const m=p.manifest;
  const audit=p.licenseReview||P.licenseReview(m.license);
  const verdict={
    unknown:t('Unknown license','許諾不明'),missing:t('LICENSE not checked or unavailable','LICENSE未確認または取得不可'),
    conflict:t('Conflicting or restricted terms','宣言と不一致、または用途制限あり'),review:t('Manual review needed','個別確認が必要'),
    matched:t('Identifiers match. Check rights and dependencies.','識別子は一致。権利と依存関係は別途確認してください。')
  }[audit.status];
  const rows=[[t('License review','ライセンスの照合'),verdict],[t('Detected','検出した表記'),audit.detected.join(', ')],['LICENSE SHA-256',audit.sha256],[t('Authors','原著者'),m.authors?.join(', ')],[t('Publication','論文'),[m.paper,m.year].filter(Boolean).join(' · ')],['DOI',m.doi],[t('Packaged by','パッケージ作成者'),m.packagers?.join(', ')],[t('Tool version','原ツールの版'),m.toolVersion],[t('License','ライセンス'),m.license],[t('Project','プロジェクト'),m.homepage],[t('Requires','必要な環境'),m.requirements?.join(' · ')]];
  if(m.adapter)rows.push([t('Memory estimate','必要メモリの目安'),m.estimatedMemoryMB?m.estimatedMemoryMB+' MiB':t('Not supplied','記載なし')]);
  rows.unshift([t('Category','主分類'),categoryTitle(m.category)],[t('Tags','タグ'),m.tags?.join(' · ')]);
  return `<div class="pkTitle"><small>${esc(kind(m)+'   /   '+p.key)}</small><h3 translate="no">${esc(m.name)}</h3>${m.description?'<p translate="no">'+esc(m.description)+'</p>':''}</div>
    ${p.source!=='local'?'<div class="pkRow"><small translate="no">'+esc(p.source)+'</small>'+button('Recheck',t('Check version','公開版を確認'),'link')+'</div>':''}
    <dl>${rows.filter(([,v])=>v).map(([k,v])=>'<dt>'+k+'</dt><dd translate="no">'+esc(v)+'</dd>').join('')}</dl>
    <details class="pkCode"><summary>${t('Source & checksums','ソースとハッシュ値')}</summary><p translate="no">${esc(p.source)}<br>aether.json · ${esc(p.digest)}
    ${m.adapter?'<br>adapter.py · '+esc(m.adapter.sha256):''}</p><pre>${esc(p.json)}</pre>${p.code?'<pre>'+esc(p.code)+'</pre>':''}</details>`;
}
function settings(m,prior){
  const fields=Object.entries(m.parameters||{}).map(([k,p],i)=>{
    const label=esc(p.label||k),id='pkgP'+i,v=prior?.parameters?.[k]??p.default;
    if(p.type==='boolean')return '<label class="pkCheck"><input id="'+id+'" type="checkbox" '+(v?'checked':'')+'>'+label+'</label>';
    if(p.type==='choice')return '<label>'+label+'<select id="'+id+'">'+p.options.map(x=>'<option '+(v===x?'selected ':'')+'value="'+esc(x)+'">'+esc(x)+'</option>').join('')+'</select></label>';
    return field(label,id,v,p.type==='string'?'text':'number','step="'+(p.type==='integer'?'1':'any')+'" '+['min','max'].filter(x=>p[x]!=null).map(x=>x+'="'+p[x]+'"').join(' '));
  });
  if(m.kind==='ase')fields.push(select(t('Calculation','計算'),'pkgTask',{sp:t('Energy & forces','エネルギーと力'),opt:t('Optimize','最適化')}),select(t('Device','実行環境'),'pkgDevice',{cpu:'CPU',cuda:'CUDA'}),field(t('Step limit','最大ステップ'),'pkgSteps',prior?.steps??50,'number','min="1" max="500"'),field('Fmax · eV/Å','pkgFmax',prior?.fmax??.05,'number','min="0" step="any"'));
  return fields.length?'<div class="pkSettings">'+fields.join('')+'</div>':'';
}
function values(m){
  const parameters=Object.fromEntries(Object.entries(m.parameters||{}).map(([k,p],i)=>{
    const a=$p('P'+i);
    return [k,p.type==='boolean'?a.checked:a.type==='number'?a.valueAsNumber:a.value];
  }));
  return {parameters,...(m.kind==='ase'?{task:$p('Task').value,device:$p('Device').value,steps:$p('Steps').valueAsNumber,fmax:$p('Fmax').valueAsNumber}:{})};
}
const runCommand=p=>'python -I -B -X utf8 run.py --trust-code '+p.manifest.adapter.sha256;
function kit(p,j){
  const m=p.manifest,z=FrameExport.archive();
  z.add('aether.json',p.json);z.add('CITATION.txt',P.citation(p)+'\n');
  z.add('provenance.json',json({key:p.key,source:p.source,manifestSHA256:p.digest,adapterSHA256:m.adapter?.sha256}));
  if(j){
    z.add('adapter.py',p.code);z.add('job.json',json(j));z.add('run.py',R.check);
    z.add('.gitattributes','adapter.py -text\n');
    if(m.kind==='ase')z.add('model_runner.py',R.runner);
    if(m.requirements?.length)z.add('requirements.txt',m.requirements.join('\n')+'\n');
    z.add('README.txt',['Aether Package · '+p.key,'','Review the source, terms and dependencies before running. This runs with your local privileges.','Use a dedicated Python environment with any listed dependencies already available.','Compare the hash with a trusted source. Run in the extracted directory after review:',runCommand(p),'','Load result.json under Extensions > Aether Packages > '+p.key+'.','Keep job.json and aether.json unchanged for provenance. Results are never overwritten.'].join('\n'));
  }
  download(p.key+(j?'-run':'')+'.zip',z.finish('application/zip'));
}
function runView(p,j,r,receipt){
  const m=p.manifest;
  P.result(m,j,r);
  const ase=m.kind==='ase',values=ase?{'Energy / eV':r.energyEV,'Max |F| / eV Å⁻¹':Math.max(...r.forces.map(v=>Math.hypot(...v))),Status:r.status}:r.values;
  const table=ase?{columns:['#','Atom','Fx','Fy','Fz'],rows:r.forces.map((v,i)=>[i+1,r.atoms[i].el,...v])}:r.table;
  screen(`<div class="pkRow">${button('Return','← '+esc(p.key),'link')}${button('SaveResult',t('Save result','結果を保存'))}</div>
    <div class="pkTitle"><small>${esc(Molecule.formula(j.atoms))} · ${esc(m.name)}</small>
    <h3>${esc(ase?(r.converged?t('Calculation finished','計算完了'):t('Not converged','未収束')):r.summary)}</h3></div>
    <dl>${Object.entries(values).map(([k,v])=>'<dt>'+esc(k)+'</dt><dd>'+esc(v)+'</dd>').join('')}</dl>
    ${table?'<div class="pkGrid"><table class="labTable"><thead><tr>'+table.columns.map(x=>'<th>'+esc(x)+'</th>').join('')+'</tr></thead><tbody>'+table.rows.slice(0,200).map(row=>'<tr>'+row.map(x=>'<td>'+esc(x)+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>'+ (table.rows.length>200?note('First 200 rows shown. The download includes all rows.','先頭200行を表示しています。保存時は全行を含みます。'):''):''}
    <details class="pkCode"><summary>${t('Inputs & citation','入力条件と引用')}</summary><p>${esc(P.citation(p))}</p><pre>${esc(json(j))}</pre></details>
    ${r.atoms?button('LoadAtoms',t('Open geometry','結果の構造を開く')):''}`);
  listen('Return',()=>detail(p,true,j));
  listen('SaveResult',()=>download(p.key+'-result.json',json({...receipt,citation:P.citation(p),manifest:m,source:p.source}),'application/json'));
  listen('LoadAtoms',()=>{
    const atoms=r.atoms.map(({el,x,y,z})=>({el,x,y,z}));
    close();openMolecule({name:m.name,atoms,charge:j.charge,multiplicity:j.multiplicity,...(j.cell?{cell:j.cell,pbc:j.pbc}:{})},{run:false});
  });
}
async function detail(p,installed,prior){
  const m=p.manifest,simple=['extension','circuit'].includes(m.kind);
  const tools=!installed?primaryButton('Add','Add to library','ライブラリに追加'):simple?primaryButton('Use','Configure in Aether','Aether で設定'):'';
  const controls=installed&&!simple;
  const canInstall=!simple&&p.source!=='local'&&globalThis.studyAPI?.ready()&&studyAPI.reviewPackage;
  const n=screen(`<div class="pkRow">${button('Back','← '+t('Library','一覧'),'link')}${button('Copy',t('Copy citation','引用をコピー'),'link')}</div>
    ${details(p)}
    ${canInstall?`<div id="pkgInstaller">
      ${note('Research checks the exact GitHub revision and PyPI dependencies. Approve the code in the local window to create a private environment, run the sample and enable this method for paired AI.','GitHub の版と PyPI の依存関係を照合します。専用ウィンドウでコードを承認すると、専用環境を作ってサンプルを試験し、接続中の AI にもこの手法を追加します。')}
      ${primaryButton('Install','Install in Research…','Research にインストール…')}</div>`:''}
    ${!installed&&!simple?note('Adding stores source files locally. Review the code before you authorize execution.','追加時はファイルをこの端末に保存します。実行を許可する前にコードを確認してください。'):''}
    ${controls?`<div class="pkRow">${named()}<small>${state.m.atoms.length} atoms · ${state.m.charge||0} / ${state.m.multiplicity||1}</small></div>
      ${settings(m,prior)}
      <div class="pkRow" id="pkgActions">${primaryButton('Kit','Download run kit','実行用 ZIP を保存')}${button('Import',t('Open result','結果を開く'))}<input id="pkgResult" type="file" accept=".json" hidden></div>
      <details id="pkgHelp" class="pkCode"><summary>${t('Run with Python or connect to Research','Python での実行・Research との連携')}</summary>
      ${note('Extract the kit and review the code, license and dependencies. In a dedicated environment run the following, then open result.json here.','ZIP を展開してコード・ライセンス・依存関係を確認後、専用環境で以下を実行します。result.json をこの画面で開けます。')}
      <pre>${runCommand(p)}</pre>${button('Command',t('Copy command','コマンドをコピー'),'link')}
      ${note('To run directly, register the reviewed adapter with the Research administrator. See docs/packages-runtime.md in Aether Kit.','Research から直接実行するには、確認済みのアダプターを登録してください。Aether Kit の docs/packages-runtime.md に手順があります。')}</details>`:''}
    <div class="pkRow">${installed?button('Remove',t('Remove from library','登録を解除'),'link'):''}${installed&&simple?button('Export',t('Save package','パッケージを保存')):''}${tools}</div>`);
  listen('Copy',()=>copy(P.citation(p)));
  listen('Install',async()=>{
    info(t('Resolving dependencies… Check the local approval window before running this code.','依存関係を確認中です。端末の承認ウィンドウで内容をご確認ください。'));
    const receipt=await studyAPI.reviewPackage(p.source,p.digest);
    if(receipt.key!==p.key||receipt.sha256!==m.adapter.sha256||receipt.manifestSHA256!==p.digest||!receipt.tested||!receipt.registered)
      throw Error(t('Package approval mismatch.','承認したパッケージと一致しません。'));
    if(!installed)await records('add',p);
    await syncMethods();
    if(!valid(n))return;
    await detail(p,true,prior);
    info(t('Sample passed. Available in Research and paired AI.','サンプルの試験に合格しました。Research と接続済みの AI から使えます。'));
  });
  listen('Recheck',async()=>{
    request?.abort();request=new AbortController();
    const raw=await Extensions.read(p.source,{signal:request.signal});
    const next=await P.parse(raw,{resolvePolicy,signal:request.signal});
    if(!valid(n))return;
    if(next.manifest.id!==m.id)throw Error(t('Package identity changed','パッケージ ID が変わっています'));
    if(next.digest===p.digest){info(t('This matches the published files.','公開ファイルと一致しています。'));return}
    if(next.key===p.key)throw Error(t('The publisher changed files under the same version.','同じ版で公開内容が変更されています。'));
    await review(next,n);
  });
  listen('Add',async()=>{
    await records('add',p);
    await syncMethods();
    if(valid(n))await detail(p,true);
  });
  listen('Export',()=>kit(p));
  listen('Remove',async()=>{
    await records('delete',p.key);
    await syncMethods();
    if(liveCircuits.has(p.key)){
      const old=liveCircuits.get(p.key);liveCircuits.delete(p.key);
      if(NitrogenCircuit.list().some(d=>JSON.stringify(d)===old))NitrogenCircuit.unregister(m.circuit.id);
    }
    if(valid(n))await home();
  });
  listen('Use',async()=>{
    if(m.kind==='circuit'){
      const id=m.circuit.id,exists=NitrogenCircuit.list().some(d=>d.id===id);
      const value=NitrogenCircuit.register(m.circuit);
      if(!exists)liveCircuits.set(p.key,JSON.stringify(NitrogenCircuit.validate(m.circuit)));
      MolecularSQD.open(state.m,null,null,value);
      return;
    }
    const ext=await Extensions.load(m.extension);
    Object.assign(ext,{source:p.source,citation:P.citation(p),sha256:p.digest,version:m.version,name:m.name});
    if(valid(n))showExtension(ext);
  });
  if(!controls)return;
  if(m.kind==='ase'){$p('Task').value=prior?.task||'sp';$p('Device').value=prior?.device||'cpu'}
  const prepare=async(policy)=>{
    const settings=values(m),j=P.job(m,state.m,settings.parameters,settings);
    const cap=policy?.inputMiB??8;
    if(enc.encode(JSON.stringify(j)).length>cap*1024**2)throw Error('Job exceeds '+cap+' MiB');
    if(policy&&j.atoms.length>policy.maxAtoms)throw Error(t('Atom limit','原子数の上限')+' '+policy.maxAtoms);
    await records('put',{...p,settings});
    return j;
  };
  listen('Kit',async()=>{const j=await prepare();if(valid(n)){kit(p,j);$p('Help').open=true}});
  listen('Command',()=>copy(runCommand(p)));
  listen('Import',()=>$p('Result').click());
  $p('Result').onchange=async e=>{
    const f=e.target.files[0];e.target.value='';if(!f)return;
    try{
      if(f.size>24*1024**2)throw Error('Result exceeds 24 MiB');
      const r=JSON.parse(await f.text());
      if(r.format!=='aether.package-result.v1'||r.key!==p.key||r.manifestSHA256!==p.digest||r.adapterSHA256!==m.adapter.sha256)throw Error(t('Package version or digest mismatch. Use result.json from this run kit.','版・ハッシュ値が一致しません。この実行用 ZIP の result.json を開いてください。'));
      const j=P.job(m,r.job,r.job.parameters,r.job);
      if(j.format!==r.job.format||j.model!==r.job.model)throw Error('Incompatible job');
      if(await P.hash(enc.encode(json(j)))!==r.jobSHA256)throw Error('Input checksum mismatch');
      if(valid(n))runView(p,j,r.result,r);
    }catch(err){if(valid(n))info(err.message,true)}
  };
  if(!globalThis.studyAPI?.ready())return;
  try{
    const list=await studyAPI.call('packageList');
    if(!valid(n)||!list.some(x=>x.key===p.key&&x.sha256===m.adapter.sha256&&x.kind===m.kind))return;
    $p('Installer')?.remove();
    const profile=await resolvePolicy(m);
    if(!valid(n))return;
    if(profile){
      const summary=document.createElement('p');
      summary.className='muted';
      summary.textContent=[profile.trust,profile.cores+' CPU',profile.memoryMB+' MiB',
        profile.maxConcurrent+t(' concurrent',' 件並列'),profile.maxSeconds+' s',
        profile.maxAtoms+t(' atoms',' 原子'),profile.maxParameters+t(' parameters',' パラメータ'),
        'I/O '+profile.inputMiB+' / '+profile.outputMiB+' MiB','adapter '+profile.adapterKiB+' KiB'].join(' · ');
      $p('Actions').before(summary);
    }
    $p('Kit').classList.remove('primary');
    $p('Actions').insertAdjacentHTML('afterbegin',primaryButton('Run','Run locally','ローカル実行'));
    listen('Run',async()=>{
      const job=await prepare(profile);if(!valid(n))return;
      await TaskDesk.submit({title:m.name,level:p.key,compute:async()=>{
        const r=await studyAPI.call('packageRun',{key:p.key,job,sha256:m.adapter.sha256});
        P.result(m,job,r);
        return {format:'aether.package-result.v1',key:p.key,manifestSHA256:p.digest,adapterSHA256:m.adapter.sha256,jobSHA256:await P.hash(enc.encode(json(job))),job,result:r};
      },present:receipt=>runView(p,job,receipt.result,receipt)});
    });
  }catch(e){if(valid(n))info(e.message,true)}
}
actions.packages=home;
let methods=[],revision=0;
function appendMethods(select){
  select.querySelector('optgroup[data-packages]')?.remove();
  if(!methods.length)return;
  const group=document.createElement('optgroup');
  group.dataset.packages='true';
  group.label=t('Installed in Research','Research に導入済み');
  for(const row of methods)group.append(new Option(row.name+' · '+row.key,'package:'+row.key));
  select.insertBefore(group,select.querySelector('option[value="new"]'));
}
async function syncMethods(){
  if(!globalThis.studyAPI?.ready())return;
  const ticket=++revision;
  try{
    const rows=await studyAPI.call('packageMethods'),library=await records();
    if(ticket!==revision)return;
    methods=rows.filter(r=>r.available&&library.some(p=>p.key===r.key&&p.digest===r.manifestSHA256));
  }catch{if(ticket!==revision)return;methods=[]}
  appendMethods(document.getElementById('method'));
}
async function openMethod(key){
  const saved=(await records()).find(p=>p.key===key);
  const p=saved&&await P.restore(saved,resolvePolicy);
  if(!p||!methods.some(row=>row.key===key&&row.manifestSHA256===p.digest))
    throw Error(t('Check this method in the package library.','ライブラリで手法の登録内容を確認してください。'));
  return detail(p,true,saved.settings);
}
globalThis.PackageUI={async importChoice(input){
  await home();
  if(typeof input==='string'){
    $p('URL').value=input;$p('Fetch').click();
  }else{
    const files=new DataTransfer();for(const file of input)files.items.add(file);
    $p('File').files=files.files;$p('File').dispatchEvent(new Event('change',{bubbles:true}));
  }
},appendMethods,openMethod,open:async raw=>{
  if(raw.source==='local'&&JSON.parse(raw.text).adapter){await home();info(t('Choose aether.json and adapter.py together.','aether.json と adapter.py を一緒に選んでください。'));return}
  const n=screen(button('Back','← '+t('Library','一覧'),'link'));
  try{request=new AbortController();const p=await P.parse(raw,{resolvePolicy,signal:request.signal});await review(p,n)}catch(err){if(valid(n))info(err.message,true)}
}};
queueMicrotask(syncMethods);
if(location.hash==='#packages'||location.hash.startsWith('#package='))queueMicrotask(async()=>{
  await home();
  if($p('URL')&&location.hash.startsWith('#package=')){
    const value=new URLSearchParams(location.hash.slice(1)).get('package')||'';
    if(/^https:\/\/(?:github\.com|raw\.githubusercontent\.com)\//i.test(value)&&value.length<=2048)$p('URL').value=value;
    else info(t('Invalid GitHub URL','GitHub の URL が無効です'),true);
  }
});
})();
