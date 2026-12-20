// Inlined into the workspace and every static entry point. Never query location
// services or external hosts. Store explicit choices only, never inferred ones.
const AetherLocale=(()=>{
  const key='aether.language';
  function match(raw,available){
    if(typeof raw!=='string'||!raw)return null;
    let locale;
    try{locale=new Intl.Locale(raw.replaceAll('_','-'))}catch{return null}
    const {baseName,language,script,region}=locale;
    if(available.includes(baseName))return baseName;
    if(language==='zh'||language==='yue'){
      const traditional=script?script==='Hant':language==='yue'||['TW','HK','MO'].includes(region);
      return (traditional?['zh-Hant','zh-TW']:['zh-Hans','zh']).find(code=>available.includes(code))||null;
    }
    return available.includes(language)?language:null;
  }
  function stored(){
    try{return localStorage.getItem(key)}catch{return null}
  }
  function select(available,{requested,manual=available}={}){
    const pinned=requested||new URLSearchParams(location.search).get('lang');
    if(pinned)return match(pinned,manual)||'en';
    const chosen=match(stored(),manual);
    if(chosen)return chosen;
    for(const code of [...(navigator.languages||[]),navigator.language]){
      const lang=match(code,available);
      if(lang)return lang;
    }
    return 'en';
  }
  function choose(code){
    try{localStorage.setItem(key,code)}catch{}
    try{
      const url=new URL(location.href);
      if(url.searchParams.has('lang')){
        url.searchParams.set('lang',code);
        history.replaceState(history.state,'',url);
      }
    }catch{}
  }
  const siteCode=code=>code==='zh-Hans'?'zh':code==='zh-Hant'?'zh-TW':code;
  return {match,stored,select,choose,siteCode};
})();
