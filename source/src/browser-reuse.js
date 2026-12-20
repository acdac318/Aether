// Same-origin, optional IndexedDB reuse for the built-in single-point worker.
// A storage error is a cache miss. Jobs never wait on writes or send data elsewhere.
;(()=>{
  'use strict';
  const database='aether.single-points.v1',table='results',maxEntries=32,limit=1_048_576;
  const elements=' H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar'.split(' ');
  const scalar=v=>Number.isFinite(v)&&Math.abs(v)<1e12;
  const vector=(v,n)=>Array.isArray(v)&&v.length===n&&v.every(scalar);
  const object=v=>v!==null&&typeof v==='object'&&!Array.isArray(v)&&Object.getPrototypeOf(v)===Object.prototype;
  const fields=(v,allowed)=>object(v)&&Object.keys(v).every(k=>allowed.includes(k));
  const sum=a=>a.reduce((s,n)=>s+n,0);
  const close=(a,b)=>scalar(a)&&scalar(b)&&Math.abs(a-b)<1e-6;
  function eligible(m){
    if(!fields(m,['atoms','charge','method','basisSet','multiplicity','tuning','frozenCore','custom','restart'])||
       m.custom!=null||m.restart!=null||!['rhf','uhf','mp2','scs-mp2','lda'].includes(m.method)||
       !['sto-3g','3-21g','6-31g'].includes(m.basisSet)||!Number.isInteger(m.charge)||
       !Number.isInteger(m.multiplicity)||m.multiplicity<1||typeof m.frozenCore!=='boolean')return false;
    // A pre-stability UHF result cannot stand in for a new orbital search.
    if(m.method==='uhf'&&m.multiplicity>1&&m.tuning?.stateSearch!=='first')return false;
    if(m.tuning!==undefined)globalThis.SCFTuning.checked(m.tuning);
    return Array.isArray(m.atoms)&&m.atoms.length>0&&m.atoms.length<=64&&
      m.atoms.every(a=>fields(a,['el','x','y','z'])&&elements.indexOf(a.el)>0&&[a.x,a.y,a.z].every(scalar));
  }
  function flatSettings(v){
    return object(v)&&Object.entries(v).every(([k,x])=>/^[a-zA-Z0-9_]{1,48}$/.test(k)&&
      (k==='iterationRules'?typeof x==='string'&&JSON.stringify(globalThis.AetherSCFRules.parse(x))===x:scalar(x)||typeof x==='boolean'||(typeof x==='string'&&/^[a-zA-Z0-9_-]{1,48}$/.test(x))||
       (k==='eriPointGroup'&&(x===null||typeof x==='string'&&/^[A-Za-z0-9∞]{1,24}$/.test(x)))||
       (k==='symmetryOperations'&&Array.isArray(x)&&x.length<=256&&x.every(s=>typeof s==='string'&&(
         /^[a-zA-Z0-9σ(),-]{1,40}$/.test(s)||/^(?:rotation|mirror|inversion|improper) · \d{1,3} \[\d{1,2}(?:,\d{1,2}){0,63}\]$/.test(s))))));
  }
  function valid(r,m){
    const keys=['energy','scfEnergy','correlationEnergy','sameSpinEnergy','oppositeSpinEnergy','functional','exchangeEnergy','gridElectrons','gridPoints',
      'tuning','diagnostics','frozenCore','energies','nuclearEnergy','electronicEnergy','orbitals','charges','basis','basisSet','electrons',
      'nAlpha','nBeta','spinSquared','spinPopulations','iterations','converged','dipole','dipoleDebye','restart'];
    if(!fields(r,keys)||r.converged!==true||r.basisSet!==m.basisSet||!Array.isArray(r.basis)||!Array.isArray(r.orbitals))return false;
    const z=m.atoms.map(a=>elements.indexOf(a.el)),u=m.method==='uhf',n=r.basis.length;
    const e=sum(z)-m.charge,spin=m.multiplicity-1;
    const expected=sum(z.map(k=>m.basisSet==='sto-3g'?(k<=2?1:k<=10?5:9):(k<=2?2:k<=10?9:13)));
    if(n<1||n>(globalThis.AetherSCFRules?.basisLimit(m.method)??64)||n!==expected||e!==r.electrons||r.nAlpha!==(e+spin)/2||r.nBeta!==(e-spin)/2||
       !Number.isInteger(r.nAlpha)||r.nBeta<0||r.nAlpha>n||!Number.isInteger(r.frozenCore)||r.frozenCore<0||
       !vector(r.charges,z.length)||!close(sum(r.charges),m.charge)||!vector(r.spinPopulations,z.length)||
       !vector(r.dipole,3)||!close(Math.hypot(...r.dipole),r.dipoleDebye)||!scalar(r.spinSquared)||
       !Number.isInteger(r.iterations)||r.iterations<1||r.iterations>1000||!vector(r.energies,r.iterations)||
       !close(r.scfEnergy,r.energies.at(-1))||!scalar(r.nuclearEnergy)||!scalar(r.electronicEnergy)||
       !close(r.energy,r.nuclearEnergy+r.electronicEnergy)||!close(r.energy,r.scfEnergy+(r.correlationEnergy??0)))return false;
    for(const k of ['sameSpinEnergy','oppositeSpinEnergy','exchangeEnergy','gridElectrons','gridPoints'])
      if(k in r&&!scalar(r[k]))return false;
    if(m.method.endsWith('mp2')?!scalar(r.correlationEnergy):r.correlationEnergy!==null)return false;
    if(m.method==='lda'?r.functional!=='LDA_X':r.functional!==undefined)return false;
    if(!flatSettings(r.tuning)||!flatSettings(r.diagnostics))return false;
    const tuning=globalThis.SCFTuning.checked(m.tuning||{});
    if(r.tuning.iterationRules!==tuning.iterationRules||!Object.keys(tuning).every(k=>r.tuning[k]===tuning[k]))return false;
    if(!r.basis.every(b=>{
      if(!fields(b,['atom','r','axis','alpha','w','label'])||!Number.isInteger(b.atom)||!m.atoms[b.atom]||
        ![-1,0,1,2].includes(b.axis)||typeof b.label!=='string'||!/^\d{1,2}(s|p[xyz])$/.test(b.label)||
        !Array.isArray(b.alpha)||b.alpha.length<1||b.alpha.length>12||!b.alpha.every(x=>scalar(x)&&x>0)||
        !vector(b.w,b.alpha.length)||!vector(b.r,3))return false;
      return ['x','y','z'].every((k,i)=>close(b.r[i]*.529177210544,m.atoms[b.atom][k]));
    }))return false;
    if(r.orbitals.length!==n*(u?2:1)||!r.orbitals.every(o=>
      fields(o,['energy','occupation','coefficients','spin'])&&scalar(o.energy)&&vector(o.coefficients,n)&&
      (u?['alpha','beta'].includes(o.spin)&&[0,1].includes(o.occupation):o.spin===undefined&&[0,2].includes(o.occupation))))return false;
    if(sum(r.orbitals.map(o=>o.occupation))!==e||
      (u&&sum(r.orbitals.map(o=>o.spin==='alpha'?o.occupation:0))!==r.nAlpha))return false;
    const key=[u?'UHF':m.method==='lda'?'LDA_X':'RHF',m.basisSet,r.nAlpha,r.nBeta,...z].join('/');
    const d=r.restart;
    return fields(d,['format','key','matrices'])&&d.format==='aether.density.v1'&&d.key===key&&
      Array.isArray(d.matrices)&&d.matrices.length===(u?2:1)&&d.matrices.every(v=>vector(v,n*n));
  }
  const encoder=new TextEncoder();
  async function digest(text){
    const bytes=await crypto.subtle.digest('SHA-256',encoder.encode(text));
    return Array.from(new Uint8Array(bytes),b=>b.toString(16).padStart(2,'0')).join('');
  }
  function transact(mode,run){
    return new Promise(resolve=>{
      let db,done=false,value,tx;
      const timer=setTimeout(()=>{if(tx)try{tx.abort()}catch{}finish()},850);
      function finish(result){
        if(done)return;
        done=true;clearTimeout(timer);db?.close();resolve(result);
      }
      try{
        const open=indexedDB.open(database,1);
        open.onblocked=open.onerror=()=>finish();
        open.onupgradeneeded=()=>open.result.createObjectStore(table).createIndex('byTime','created');
        open.onsuccess=()=>{
          db=open.result;
          if(done){db.close();return}
          try{
            tx=db.transaction(table,mode);
            tx.onabort=tx.onerror=()=>finish();
            tx.oncomplete=()=>finish(value);
            run(tx.objectStore(table),x=>{value=x});
          }catch{finish()}
        };
      }catch{finish()}
    });
  }
  let epoch=0;
  async function lookup(key,m){
    const record=await transact('readonly',(s,set)=>{
      const req=s.get(key);req.onsuccess=()=>set(req.result);
    });
    if(!record||typeof record.raw!=='string'||record.raw.length>limit||
        record.checksum!==await digest(key+'\n'+record.raw))return;
    const result=JSON.parse(record.raw);
    if(valid(result,m))return result;
  }
  async function put(key,m,r,stamp){
    if(!valid(r,m))return;
    const raw=JSON.stringify(r);
    if(raw.length>limit)return;
    const checksum=await digest(key+'\n'+raw);
    if(stamp!==epoch)return;
    await transact('readwrite',s=>{
      s.put({raw,checksum,created:Date.now()},key);
      const n=s.count();
      n.onsuccess=()=>{
        let extra=n.result-maxEntries;
        if(extra<=0)return;
        const cursor=s.index('byTime').openKeyCursor();
        cursor.onsuccess=()=>{
          const c=cursor.result;
          if(c&&extra>0){s.delete(c.primaryKey);extra--;c.continue()}
        };
      };
    });
  }
  async function dispatch(worker,input,{current=()=>true,bypass=false}={}){
    const handler=worker.onmessage,stamp=epoch;
    let key,cached,m=input;
    try{
      const source=globalThis.document?.getElementById('compute')?.textContent;
      if(source&&globalThis.crypto?.subtle&&globalThis.indexedDB&&eligible(input)){
        m=structuredClone(input);
        // Keep the entire wire payload including the ordered atoms and all SCF settings.
        const payload=JSON.stringify(m);
        key=await digest('aether.single-points.v1\n'+await digest(source)+'\n'+payload);
        if(!bypass&&current())cached=await lookup(key,m);
      }
    }catch{cached=null}
    if(!current()||worker.onmessage!==handler)return;
    if(cached&&epoch===stamp){
      handler.call(worker,{data:{result:{...cached,reused:true}}});
      return;
    }
    if(key)worker.onmessage=function(event){
      if(event.data?.result&&current()&&stamp===epoch)put(key,m,event.data.result,stamp).catch(()=>{});
      return handler.call(this,event);
    };
    try{worker.postMessage(m)}catch(e){handler.call(worker,{data:{error:e.message}})}
  }
  async function clear(){
    epoch++;
    return !!(await transact('readwrite',(s,set)=>{s.clear();set(true)}));
  }
  const label=()=>globalThis.interfaceLanguage==='ja'?'この端末の保存結果を再利用 · Shift＋クリックで再計算':'Reused on this device · Shift-click Run to recalculate';
  globalThis.BrowserReuse=Object.freeze({dispatch,clear,label,valid});
})();
