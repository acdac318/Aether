// Only the hosted guide shell records views. No user identifiers on the official site.
function installVisitors(endpoint,allowedOrigin,aggregate=false){
  if(!endpoint||!online||embedded||format==='release'||!allowedOrigin||location.origin!==allowedOrigin)return;
  if(aggregate&&(format!=='pages'||!/^\/Aether\/(?:index\.html|home\.html)?$/.test(location.pathname)))return;
  function report(){
    if(!aggregate||typeof showPublicVisitors!=='function')return;
    fetch(endpoint+'?report=public',{credentials:'omit',cache:'no-store',referrerPolicy:'no-referrer'})
      .then(r=>r.json()).then(showPublicVisitors).catch(()=>{});
  }
  function post(body){
    // Avoid retrying an ambiguous response: recording could already have succeeded.
    fetch(endpoint,{method:'POST',body,credentials:'omit',cache:'no-store',
      referrerPolicy:'no-referrer',keepalive:true}).then(async r=>{
        if(aggregate&&typeof showPublicVisitors==='function'&&!showPublicVisitors(await r.json()))report();
      }).catch(report);
  }
  function record(){
    if(!allowAetherMeasurement())return report();
    if(!aggregate){
      // Optional self-hosted unique browser counter, independent of the Pages counter.
      try{
        const key='aether.visitor.v1';
        let id=localStorage.getItem(key);
        if(!/^[0-9a-f]{32}$/.test(id||'')){
          id=Array.from(crypto.getRandomValues(new Uint8Array(16)),b=>b.toString(16).padStart(2,'0')).join('');
          localStorage.setItem(key,id);
        }
        if(localStorage.getItem(key)===id)post(id);
      }catch{}
      return;
    }
    const controller=new AbortController();
    let done=false;
    // Slow DNS or network startup should not force a still-open visit into Other.
    // The visibility/pagehide handlers flush immediately on departure.
    const timer=setTimeout(fallback,20000);
    function fallback(){send('XX')}
    function visibility(){if(document.visibilityState==='hidden')fallback()}
    function send(code){
      if(done)return;
      done=true;
      clearTimeout(timer);
      controller.abort();
      window.removeEventListener('pagehide',fallback);
      document.removeEventListener('visibilitychange',visibility);
      if(allowAetherMeasurement())post('aether-public-page-v2:'+(/^[A-Z]{2}$/.test(code)?code:'XX'));
    }
    window.addEventListener('pagehide',fallback);
    document.addEventListener('visibilitychange',visibility);
    // A country-only text response. Never forward IPs, referrers, paths or page titles.
    fetch('https://get.geojs.io/v1/ip/country',{credentials:'omit',referrerPolicy:'no-referrer',
      redirect:'error',cache:'no-store',signal:controller.signal})
      .then(r=>r.ok?r.text():'XX').then(code=>send(code.trim())).catch(fallback);
  }
  if(document.prerendering)document.addEventListener('prerenderingchange',record,{once:true});
  else record();
}

function allowAetherMeasurement(){
  if(navigator.doNotTrack==='1'||navigator.globalPrivacyControl===true)return false;
  try{return localStorage.getItem('aether.ga4.choice')!=='deny'}catch{return true}
}
