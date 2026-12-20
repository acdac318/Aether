// Runs in the static site and in the standalone app's offline popup.
const by=id=>document.getElementById(id);
const online=/^https?:$/.test(location.protocol),embedded=window.aetherEmbedded||location.protocol==='blob:';
const docs=format==='release'&&location.protocol==='file:'&&location.pathname.toLowerCase().endsWith('/docs/home.html');
const app=docs?'../dist/index.html':format==='web'?'./index.html':'./Aether.html';
const lang=by('lang');
// GitHub's signed-out header and repository tree leave little room on short displays.
const repoLink=document.querySelector('.githubLink');
if(repoLink){
  const shortPage=matchMedia('(max-height: 767px)');
  const positionRepository=()=>{repoLink.hash=shortPage.matches?'readme':''};
  positionRepository();
  shortPage.addEventListener('change',positionRepository);
}
const initialLanguage=()=>AetherLocale.select(Object.keys(messages),{requested:window.aetherSiteLanguage});
lang.value=initialLanguage();
let pinnedLanguage=!!window.aetherSiteLanguage||new URLSearchParams(location.search).has('lang');
const dict=()=>messages[lang.value];
const appURL=online?new URL(app,location.href).href:'[AETHER_WEB_URL]';
const desktopOnPages=format==='pages'&&online;
const canDownload=!embedded&&(desktopOnPages||(format==='release'&&location.protocol==='file:')||releasePublished);
const platforms=[...document.querySelectorAll('.platform')];
function downloads(){
  for(const row of platforms){
    const select=row.querySelector('select'),anchor=row.querySelector('a'),name=dict()[row.dataset.os];
    const target=select?select.value:row.querySelector('small').dataset.file;
    if(select){
      select.setAttribute('aria-label',name+' · '+dict().edition);
      // Editions can be compared before downloads are available.
      AetherPicker.attach(select);
    }
    anchor.setAttribute('aria-label',name+' · '+dict().dl);
    if(canDownload){
      anchor.title=name+' · '+dict().dl;
      anchor.href=(online||format!=='release'?downloadRoot:docs?'../release/':'./')+'Aether-'+target+'.zip';
      anchor.removeAttribute('aria-disabled');
    }else anchor.title=dict().pending;
  }
  by('pending').hidden=canDownload;
  by('install').hidden=!canDownload;
}
by('download-app').addEventListener('change',downloads);
const records=[...document.querySelectorAll('.record')].map(el=>({
  el,group:el.dataset.group,search:(el.id+' '+el.textContent).normalize('NFKC').toLowerCase()
}));
function filter(){
  const terms=by('search').value.normalize('NFKC').toLowerCase().trim().split(/\s+/);
  const topic=by('topic').value;
  let count=0;
  for(const row of records){
    row.el.hidden=!!(topic&&row.group!==topic)||!terms.every(t=>row.search.includes(t));
    if(!row.el.hidden)count++;
  }
  by('matches').textContent=count+' / '+records.length;
  by('nothing').hidden=count!==0;
}
by('search').oninput=by('topic').onchange=filter;
by('toIndex').onclick=()=>{
  by('refHeading').scrollIntoView();
  by('search').focus({preventScroll:true});
};
async function copy(button,source){
  try{await navigator.clipboard.writeText(source.textContent)}
  catch{
    const selection=window.getSelection();
    selection.selectAllChildren(source);
    try{if(!document.execCommand('copy'))return}catch{return}
    selection.removeAllRanges();
  }
  const key=button.id==='copy'?'prompt':'copy';
  const labels=button.closest("#for-ai")?messages.en:dict();
  button.textContent=labels.copied;
  clearTimeout(button.feedback);
  button.feedback=setTimeout(()=>button.textContent=labels[key],1600);
}
function attachCopy(pre){
  const action=document.createElement('button');
  action.type='button';action.textContent=messages.en.copy;
  action.dataset.i='copy';
  if(pre.id==='prompt'){action.id='copy';action.textContent=messages.en.prompt;action.dataset.i='prompt'}
  action.onclick=()=>copy(action,pre);
  pre.after(action);
}
by('copyCitation')?.addEventListener('click',()=>copy(by('copyCitation'),by('citationText')));
for(const row of records)attachCopy(row.el.querySelector('pre'));
by('aiLinks').hidden=!!embedded;
by('for-ai').lang='en';by('for-ai').dir='ltr';
  // A standalone offline popup has no neighbouring files. Construct its export locally.
if(!online){
  by('full').onclick=event=>{
    event.preventDefault();
    const lesson=by('lessons').cloneNode(true);
    for(const b of lesson.querySelectorAll('button'))b.remove();
    const text=['# Aether',...records.map(({el})=>'## '+el.querySelector('summary').textContent+'\n\n'+el.querySelector('pre').textContent),...[...lesson.querySelectorAll('h2,p,pre')].map(n=>n.textContent)].join('\n\n');
    const a=document.createElement('a');a.download='aether-ai.txt';
    a.href=URL.createObjectURL(new Blob([text],{type:'text/plain;charset=utf-8'}));
    a.click();setTimeout(()=>URL.revokeObjectURL(a.href),60000);
  };
}
function setLanguage(){
  const m=dict();
  AetherTheme.bind(by('themeToggle'),lang.value);
  AetherPicker.attach(lang);
  document.documentElement.lang=lang.value;
  document.documentElement.dir=lang.value==='ar'?'rtl':'ltr';
  for(const el of document.querySelectorAll('[data-i]'))el.textContent=(el.closest("#for-ai")?messages.en:m)[el.dataset.i];
  by('orbital').setAttribute('aria-label',m.orbital);
  by('search').placeholder=messages.en.search;
  by('search').setAttribute('aria-label',messages.en.search);
  by('topic').setAttribute('aria-label',messages.en.all);
  by('topic').options[0].textContent=messages.en.all;
  const fragment=document.querySelector('template[data-lang="'+lang.value+'"]').content.cloneNode(true);
  by('illustrated').replaceChildren(fragment.querySelector('.human'));
  by('lessons').replaceChildren(by('englishWalk').content.cloneNode(true));
  const walker=document.createTreeWalker(by('lessons'),NodeFilter.SHOW_TEXT);
  while(walker.nextNode())walker.currentNode.data=walker.currentNode.data.replaceAll('[AETHER_WEB_URL]',appURL);
  by('lessons').querySelector('pre').id='prompt';
  for(const pre of by('lessons').querySelectorAll('pre')){
    const block=document.createElement('div');block.className='snippet';
    pre.before(block);block.append(pre);attachCopy(pre);
  }

  renderOverview(lang.value);
  renderGettingStarted(lang.value);
  installSiteModels();
  syncSiteLinks();
  downloads();filter();
}
function syncSiteLinks(){
  const m=dict(),suffix=lang.value==='en'&&!pinnedLanguage?'':'?lang='+lang.value;
  for(const a of document.querySelectorAll('[data-guide]'))a.setAttribute('href',AetherTheme.link('./how-to-make-aether-package.html'+suffix));
  const workspace=search=>{
    const query=new URLSearchParams(search);
    if(!embedded&&location.protocol==='file:')query.set('home',docs?'docs':location.pathname.endsWith('/index.html')?'index':'home');
    return AetherTheme.link(app+(query.size?'?'+query:''));
  };
  for(const a of document.querySelectorAll('[data-app]')){
    const fragment=a.getAttribute('href').split('#')[1]||'';
    const tutorial=embedded&&fragment==='run=CH2O/photo'?'photo':new URLSearchParams(fragment).get('tutorial');
    if(tutorial&&/^[a-z-]+$/.test(tutorial)){
      a.setAttribute('href',(embedded?'':workspace(''))+'#tutorial='+tutorial+'&lang='+lang.value);
    }else if(embedded){
      if(a.id!=='openWeb')a.textContent=a.closest('#for-ai')?messages.en.workspace:m.workspace;
      a.setAttribute('href','#home');
    }else a.setAttribute('href',workspace(pinnedLanguage?suffix:'')+a.hash);
  }
}
function route(){
  const key=location.hash.slice(1);
  if(key==='extensions'){
    if(embedded)by('guide').click();
    else location.replace(by('guide').href); // Retire this legacy redirect so Back cannot bounce.
    return;
  }
  const topic=/^topic-[a-z-]+$/.test(key)?by(key):null;
  by('for-human').classList.toggle('topicActive',!!topic);
  document.querySelector('main>.front').hidden=!!topic;
  const active=topic?by('for-human'):document.querySelector('main>article:target');
  syncStartVideo();
  for(const item of [by('navFeatures'),by('navStart')]){
    if(item.hash==='#'+key)item.setAttribute('aria-current','page');
    else item.removeAttribute('aria-current');
  }
  document.title='Aether';
  if(topic){
    topic.tabIndex=-1;
    topic.focus({preventScroll:true});
    topic.scrollIntoView({block:'start'});
  }else if(active||key==='home')window.scrollTo(0,0);
}
lang.onchange=()=>{
  pinnedLanguage=true;
  AetherLocale.choose(lang.value);
  setLanguage();
  if(!embedded){
    const url=new URL(location.href);
    url.searchParams.set('lang',lang.value);
    try{history.replaceState(null,'',url)}catch{/* local file navigation may disallow this */}
  }
  route();
};
// Save only a same-origin path when the user enters a lesson. Use the
// browser's native traversal so that scroll and expanded sections survive.
document.addEventListener('click',event=>{
  const link=event.target.closest('a[data-app]');
  if(embedded||!link?.hash.startsWith('#tutorial=')||event.defaultPrevented||event.button!==0||event.metaKey||event.ctrlKey||event.shiftKey)return;
  try{sessionStorage.setItem('aether.lesson.from',JSON.stringify({to:link.href,from:location.href,index:history.length}))}catch{}
});
setLanguage();
window.addEventListener('aether-appearance',syncSiteLinks);
window.addEventListener('hashchange',route);
window.addEventListener('popstate',()=>{
  if(embedded)return;
  pinnedLanguage=new URLSearchParams(location.search).has('lang');
  const code=initialLanguage();
  if(Object.hasOwn(messages,code)&&lang.value!==code){lang.value=code;setLanguage()}
});
route();
