// Optional, tab-local preflight. Keep File handles only while there is an active list.
;(() => {
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const el=k=>document.getElementById('ma'+k);
  const stem=f=>f.name.replace(/\.[^.]+$/,'').normalize('NFC').toLowerCase();
  const MiB=1048576;
  let list=[],filter='',query='',orphaned=0,revision=0;
  function mount(){
    const b=document.createElement('button');
    b.className='btn';b.type='button';b.id='migrationAudit';
    b.textContent=list.length?t('Back to audit','一覧に戻る')+' · '+list.length:t('Audit files…','一括点検…');
    b.onclick=open;
    document.getElementById('migrationSample').after(b);
  }
  function labels(){
    return {mapped:t('Mapped','反映'),review:t('Review','要確認'),blocked:t('Blocked','未対応'),error:t('Error','読込エラー')};
  }
  function references(){
    return {none:'—',ready:t('Ready','照合可'),ambiguous:t('Ambiguous','重複'),blocked:t('Pending','保留'),
      error:t('Invalid log','ログエラー'),mismatch:t('Mismatch','不一致')};
  }
  function selected(){
    const q=query.toLowerCase().trim();
    return list.filter(r=>(!filter||filter===r.status||filter==='ready'&&r.reference==='ready'||
      filter==='issues'&&['ambiguous','error','mismatch'].includes(r.reference))&&
      [r.file.name,r.log?.name,r.level,r.note].join(' ').toLowerCase().includes(q));
  }
  function render(){
    const rows=selected(),names=labels(),refs=references();
    el('CSV').disabled=!rows.length;el('Clear').disabled=!list.length;
    el('Status').textContent=rows.length+' / '+list.length+' · '+
      Object.entries(names).map(([k,v])=>v+' '+list.filter(r=>r.status===k).length).join(' · ')+
      (orphaned?' · '+t('Unmatched logs','対応入力なし')+' '+orphaned:'');
    el('Rows').innerHTML=rows.map(r=>'<button type="button" class="btn" data-index="'+list.indexOf(r)+'" '+
      'style="display:grid;grid-template-columns:1fr auto;gap:3px 8px;align-items:start;width:100%;height:auto;text-align:start;padding:9px;margin-bottom:5px;white-space:normal">'+
      '<b style="overflow-wrap:anywhere;min-width:0" translate="no">'+esc(r.file.name)+'</b><strong>'+names[r.status]+'</strong>'+
      '<span class="small" style="overflow-wrap:anywhere;min-width:0">'+esc(r.level)+'</span><span class="small">Δ '+refs[r.reference]+'</span>'+
      (r.note?'<span class="small" style="grid-column:1/-1;overflow-wrap:anywhere;min-width:0">'+esc(r.note)+'</span>':'')+'</button>').join('');
  }
  function cell(v){
    if(typeof v==='number'&&Number.isFinite(v))return String(v);
    const s=String(v??'').replace(/[\x00-\x1f\x7f\u202a-\u202e\u2066-\u2069]/g,' ');
    return '"'+(/^[\s\uFEFF]*[=+\-@＝＋－＠]/.test(s)?"'":'')+s.replace(/"/g,'""')+'"';
  }
  function exportRows(){
    const lines=selected().map(r=>[r.file.name,r.status,r.level,r.reference,r.log?.name,r.energy,r.note].map(cell).join(','));
    if(lines.length)download('orca-audit.csv','\uFEFFinput,status,settings,reference,log,orca_Ha,detail\r\n'+lines.join('\r\n')+'\r\n','text/csv;charset=utf-8');
  }
  async function inspect(file,logs,duplicate){
    const log=!duplicate&&logs.length===1?logs[0]:null;
    const row={file,log,status:'error',level:'',reference:log?'blocked':logs.length?'ambiguous':'none',note:''};
    try{
      const m=Migration.map(await file.text(),file.name),s=m.spec;
      const issue=m.features.find(f=>f.status===(m.blocked?'blocked':'review'));
      row.status=m.blocked?'blocked':issue?'review':'mapped';
      row.level=s?[s.method.toUpperCase(),s.basis,s.task.toUpperCase(),s.atoms.length+' atoms'].join(' · '):m.source.route.slice(0,90);
      if(issue)row.note=issue.source+' · '+issue.note;
      if(s&&log){
        try{
          const ref=Migration.compare(m,await log.text());
          row.reference=ref.compatible?'ready':'mismatch';
          if(ref.compatible)row.energy=ref.energy;
          else row.note=ref.warnings[0]||row.note;
        }catch(e){row.reference='error';row.note=e.message}
      }
    }catch(e){row.note=e.message}
    row.note=row.note.slice(0,200);
    return row;
  }
  async function scan(files){
    const inputs=files.filter(f=>/\.inp$/i.test(f.name)),logs=files.filter(f=>/\.(?:out|log)$/i.test(f.name));
    if(!inputs.length||inputs.length+logs.length!==files.length)
      throw Error(t('Choose .inp files with optional .out or .log files.','入力 .inp と必要な .out または .log をまとめて選んでください。'));
    if(inputs.length>100||files.length>200||files.reduce((n,f)=>n+f.size,0)>64*MiB||
      inputs.some(f=>f.size>MiB)||logs.some(f=>f.size>8*MiB))
      throw Error(t('Split the selection into smaller groups within the limits above.','上記の上限に収まるようにファイルを分けてください。'));
    const version=++revision,root=el('Rows');
    list=[];filter=el('Filter').value='';query=el('Query').value='';orphaned=0;
    render();el('Clear').disabled=false;
    const current=()=>version===revision&&root.isConnected&&root.closest('dialog')?.open!==false;
    orphaned=logs.filter(l=>!inputs.some(f=>stem(f)===stem(l))).length;
    for(const f of inputs){
      if(!current())return;
      el('Status').textContent=t('Checking','照合中')+' '+(list.length+1)+' / '+inputs.length+' · '+f.name;
      const row=await inspect(f,logs.filter(l=>stem(l)===stem(f)),inputs.filter(i=>stem(i)===stem(f)).length>1);
      if(!current())return;
      list.push(row);
      await new Promise(resolve=>setTimeout(resolve,0));
    }
    if(current())render();
  }
  function open(){
    revision++;
    const options={'':t('All files','すべて'),...labels(),ready:t('Reference ready','参照値あり'),issues:t('Log issues','ログ要確認')};
    const control=(key,label)=>'<button type="button" class="btn" id="ma'+key+'">'+label+'</button>';
    show(t('ORCA file audit','ORCA 一括点検'),'',[
      '<p>'+t('Select .inp files and any matching .out or .log files together. Open a row to review it. No jobs are queued.','入力 .inp と同名の .out または .log をまとめて選択します。各行から個別の確認画面に進めます。ジョブは投入しません。')+'</p>',
      '<div class="small">'+t('100 inputs · 200 files · 64 MiB total · 1 MiB per input · 8 MiB per log','入力 100 件・計 200 ファイル・合計 64 MiB・入力 1 MiB/件・ログ 8 MiB/件')+'</div>',
      bar(control('Choose',t('Choose files…','ファイルを選択…'))+control('Single',t('Single input','個別入力'))+control('Clear',t('Clear list','一覧を消去'))+control('CSV','CSV')),
      '<input type="file" id="maFiles" accept=".inp,.out,.log" multiple hidden style="display:none">',
      '<div class="split">'+field(t('Search','検索'),'maQuery',query,'search')+select(t('Filter','絞り込み'),'maFilter',options)+'</div>',
      '<div role="status" class="small" id="maStatus" style="overflow-wrap:anywhere"></div>',
      '<div id="maRows" style="overflow:auto;max-height:48vh"></div>'
    ].join(''),true);
    el('Filter').value=filter;
    el('Filter').onchange=e=>{filter=e.target.value;render()};
    el('Query').oninput=e=>{query=e.target.value;render()};
    el('CSV').onclick=exportRows;
    el('Clear').onclick=()=>{revision++;list=[];filter=el('Filter').value='';query=el('Query').value='';orphaned=0;render()};
    el('Single').onclick=()=>openMigration();
    el('Choose').onclick=()=>el('Files').click();
    el('Files').onchange=async e=>{
      const files=Array.from(e.target.files);e.target.value='';
      if(!files.length)return;
      try{await scan(files)}catch(err){if(e.target.isConnected)el('Status').textContent=err.message}
    };
    el('Rows').onclick=async e=>{
      const b=e.target.closest('button[data-index]'),r=list[b?.dataset.index];
      if(!r)return;
      const version=++revision;
      try{
        const text=await r.file.text(),log=r.log?await r.log.text():null;
        if(version===revision&&b.isConnected&&b.closest('dialog')?.open!==false)openMigration(text,r.file.name,log);
      }catch(err){if(b.isConnected)el('Status').textContent=err.message}
    };
    render();
  }
  globalThis.MigrationBatch=Object.freeze({mount,open});
})();
