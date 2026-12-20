// Shared by the website, package guide and workspace. Run in <head> before paint.
(()=>{
  const key='aether.appearance',system=matchMedia('(prefers-color-scheme: dark)');
  const valid=v=>['light','dark','system'].includes(v);
  const read=()=>{try{return localStorage.getItem(key)}catch{return null}};
  const remember=v=>{try{localStorage.setItem(key,v)}catch{}};
  const local=location.protocol==='file:';
  const incoming=local&&new URLSearchParams(location.search).get('theme');
  const stored=read(),navigation=performance.getEntriesByType?.('navigation')?.[0]?.type;
  const inherit=valid(incoming)&&(!valid(stored)||!['reload','back_forward'].includes(navigation));
  let mode=inherit?incoming:valid(stored)?stored:'system',explicit=inherit||valid(stored);
  if(inherit)remember(mode);
  const strings={
    en:['Switch to dark mode','Switch to light mode'],ja:['ダークモードに切り替える','ライトモードに切り替える'],
    ko:['다크 모드로 전환','라이트 모드로 전환'],zh:['切换到深色模式','切换到浅色模式'],
    'zh-TW':['切換至深色模式','切換至淺色模式'],fr:['Activer le mode sombre','Activer le mode clair'],
    de:['Dunkelmodus aktivieren','Hellmodus aktivieren'],es:['Activar modo oscuro','Activar modo claro'],
    ar:['التبديل إلى الوضع الداكن','التبديل إلى الوضع الفاتح'],hi:['डार्क मोड चालू करें','लाइट मोड चालू करें'],
    pt:['Ativar modo escuro','Ativar modo claro'],it:['Attiva il tema scuro','Attiva il tema chiaro'],
    ru:['Включить тёмную тему','Включить светлую тему'],id:['Gunakan mode gelap','Gunakan mode terang']
  };
  let button,lang='en';
  function label(){
    if(!button)return;
    const labels=strings[lang==='zh-Hant'?'zh-TW':lang]||strings[lang.split('-')[0]]||strings.en;
    button.title=labels[document.documentElement.dataset.theme==='dark'?1:0];
    button.setAttribute('aria-label',button.title);
  }
  function preview(value){
    const dark=value==='dark'||value==='system'&&system.matches;
    document.documentElement.dataset.theme=dark?'dark':'light';
    const meta=document.querySelector('meta[name="theme-color"]');
    if(meta)meta.content=dark?'#191d23':'#ffffff';
    label();
  }
  function update(value,save){
    explicit=valid(value);
    mode=explicit?value:'system';
    if(save)remember(mode);
    preview(mode);
    window.dispatchEvent(new CustomEvent('aether-appearance',{detail:mode}));
  }
  const set=value=>{if(valid(value))update(value,true)};
  function bind(el,code,commit=set){
    lang=code;
    if(button!==el){
      button=el;
      button.innerHTML='<svg aria-hidden="true" viewBox="0 0 28 28" width="24" height="24">'+
        '<mask id="aeNight"><rect width="28" height="28" fill="white"/><circle class="aeShade" cx="19" cy="9" r="8.1" fill="black"/></mask>'+
        '<g mask="url(#aeNight)"><circle class="aeSun" cx="14" cy="14" r="6" fill="currentColor"/></g>'+
        '<path class="aeRays" d="M14 2v2 M14 24v2 M2 14h2 M24 14h2 M5.51 5.51 7 7 M21 21l1.49 1.49 M5.51 22.49 7 21 M21 7l1.49-1.49" fill="none" stroke="currentColor" stroke-width="1.85" stroke-linecap="round"/>'+
        '<path class="aeStar" fill="currentColor" d="M19 4.3Q19.4 8 23 8.4Q19.4 9 19 12.5Q18.6 9 15 8.4Q18.6 8 19 4.3Z"/></svg>';
      button.onclick=()=>commit(document.documentElement.dataset.theme==='dark'?'light':'dark');
    }
    label();
  }
  // Browsers may isolate localStorage per file. Carry only a known preference
  // between Aether files, leaving ordinary web links and tutorial hashes intact.
  function link(href){
    if(!local||!explicit)return href;
    const hash=href.indexOf('#'),base=hash<0?href:href.slice(0,hash);
    const q=base.indexOf('?'),path=q<0?base:base.slice(0,q);
    const params=new URLSearchParams(q<0?'':base.slice(q+1));
    params.set('theme',mode);
    return path+'?'+params+(hash<0?'':href.slice(hash));
  }
  system.addEventListener('change',()=>{if(mode==='system')update(explicit?mode:null,false)});
  window.addEventListener('storage',e=>{
    if((e.key===key||e.key===null)&&e.storageArea===localStorage)update(read(),false);
  });
  window.addEventListener('pageshow',e=>{
    if(e.persisted&&read()!==mode)update(read(),false);
  });
  preview(mode);
  window.AetherTheme=Object.freeze({bind,set,preview,link,get mode(){return mode},get explicit(){return explicit}});
})();
