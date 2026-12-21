// Only the hosted guide shell records views. No user identifiers on the official site.
function installVisitors(endpoint,allowedOrigin,aggregate=false){
  if(!endpoint||!online||embedded||format==='release'||!allowedOrigin||location.origin!==allowedOrigin)return;
  if(aggregate&&(format!=='pages'||!/^\/Aether\/(?:index\.html|home\.html)?$/.test(location.pathname)))return;
  const visual=aggregate&&typeof showPublicVisitors==='function';
  const cacheKey='aether.publicTotals.v1';
  const hour=()=>Math.floor(Date.now()/3600000);
  let live=false,reading=null,previewTimer,displayed='';
  function canStore(){
    return visual&&navigator.globalPrivacyControl!==true&&allowAetherMeasurement(true);
  }
  function display(data,source){
    if(!visual||!data||!Array.isArray(data.countries)||data.countries.length>676)return false;
    if(source==='read'&&live)return true; // An earlier GET must never roll back a completed count.
    if(source==='preview'){
      const age=hour()-data.hour;
      if(data.endpoint!==endpoint||!Number.isInteger(data.hour)||age<0||age>=24)return false;
    }else if(data.status!=='ok')return false;
    try{
      const snapshot={total:data.total,countries:data.countries.map(({country,count})=>({country,count}))};
      const key=JSON.stringify(snapshot);
      if(key!==displayed&&!showPublicVisitors(snapshot))return false;
      displayed=key;
      if(source==='post')live=true;
      if(source!=='preview'&&canStore()){
        try{localStorage.setItem(cacheKey,JSON.stringify({endpoint,hour:hour(),...snapshot}))}catch{}
      }
      return true;
    }catch{return false}
  }
  function preview(){
    if(!visual)return false;
    let local;
    if(canStore())try{local=JSON.parse(localStorage.getItem(cacheKey))}catch{}
    const seed=typeof visitorPreview==='undefined'?null:visitorPreview;
    return [seed,local].filter(Boolean).sort((a,b)=>b.hour-a.hour||b.total-a.total)
      .some(d=>display(d,'preview'));
  }
  function report(){
    if(!visual||live||reading)return;
    reading=fetch(endpoint+'?report=public',{credentials:'omit',cache:'no-store',referrerPolicy:'no-referrer'})
      .then(r=>r.ok?r.json():null).then(d=>display(d,'read')).catch(()=>{}).finally(()=>{reading=null});
  }
  function post(body){
    clearTimeout(previewTimer);
    // Avoid retrying an ambiguous response: recording could already have succeeded.
    fetch(endpoint,{method:'POST',body,credentials:'omit',cache:'no-store',
      referrerPolicy:'no-referrer',keepalive:true}).then(async r=>{
        if(visual&&(!r.ok||!display(await r.json(),'post')))report();
      }).catch(report);
  }
  function record(){
    const ready=preview();
    if(visual&&!ready&&typeof preparePublicVisitors==='function'){
      setTimeout(()=>{if(!displayed)preparePublicVisitors()},200);
      setTimeout(()=>{
        const panel=document.getElementById('publicVisitors');
        if(!displayed&&panel?.getAttribute('aria-busy')==='true'){
          panel.hidden=true;
          panel.removeAttribute('aria-busy');
        }
      },30000);
    }
    if(!allowAetherMeasurement(aggregate))return report();
    // The public aggregate has no client ID. GPC mode never calls a geolocation service.
    if(aggregate&&navigator.globalPrivacyControl===true)return post('aether-public-page-v2:XX');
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
    // Cold load with a stalled country lookup: ask for totals independently.
    // The write is still made once and only once, with the original 20 s deadline.
    if(visual&&!ready)previewTimer=setTimeout(report,200);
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
      if(allowAetherMeasurement(true))post('aether-public-page-v2:'+(navigator.globalPrivacyControl!==true&&/^[A-Z]{2}$/.test(code)?code:'XX'));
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

function allowAetherMeasurement(aggregate=false){
  if(navigator.doNotTrack==='1'||(!aggregate&&navigator.globalPrivacyControl===true))return false;
  try{return localStorage.getItem('aether.ga4.choice')!=='deny'}catch{return aggregate}
}
