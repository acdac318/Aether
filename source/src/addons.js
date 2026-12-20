'use strict';
let captureTask,extensionTask,extensionPreview;
const githubSample='https://github.com/microsoft/discovery/blob/main/agents/psi4/tools/psi4/example-input-files/water.xyz';
function showExtension(pkg){
  extensionPreview=pkg;
  const fields=pkg.parameterInfo.map((x,i)=>field(esc(x.label),'param'+i,x.value,'number','step="any"')).join('');
  show('拡張機能を追加','',`<div><h3>${esc(pkg.name)}　${esc(pkg.version)}</h3><p>${esc(pkg.description)}</p></div>
    ${pkg.workflows.map(w=>'<div class="note">'+esc(w.name)+'<br>'+w.steps.map(x=>esc(x.method+' / '+x.basisSet+(x.frozenCore?' · FC':''))).join(' → ')+'</div>').join('')}
    ${pkg.methods.length?'<p>手法　'+pkg.methods.map(m=>esc(m.name)).join('、')+'</p>':''}
    ${fields?'<div class="split">'+fields+'</div>':''}
    ${pkg.molecules.length?select('追加後に開く構造','addMol',Object.fromEntries([['now','今の構造を使う'],...pkg.molecules.map((m,i)=>['m'+i,m.name+' · '+Molecule.formula(m.atoms)])])):''}
    <details><summary>出典・SHA-256・式</summary><p class="mono">${esc(pkg.source)}<br>${pkg.sha256}</p>${pkg.methods.map(m=>'<p class="mono">'+esc(m.expression)+'</p>').join('')}</details>
    ${primary('installExt','この端末に追加')}`);
  if(pkg.molecules.length)$('#addMol').value='m0';
}
async function loadExtension(input,opts={}){
  const ac=new AbortController();
  extensionTask?.abort();extensionTask=ac;
  notify('内容を確認中…');
  try{
    const raw=await Extensions.read(input,{...opts,signal:ac.signal});
    if(/^[{]/.test(raw.text)&&JSON.parse(raw.text)?.format==='aether.package.v1'){
      if(!ac.signal.aborted&&$('#github')&&panel.open)await PackageUI.open(raw);
      return;
    }
    const data=await Extensions.load(raw.bytes,{filename:raw.filename,signal:ac.signal});
    data.source=raw.source;
    if(!ac.signal.aborted&&$('#github')&&panel.open)showExtension(data);
  }catch(e){if(!ac.signal.aborted)notify(e.message)}
  finally{if(ac===extensionTask)extensionTask=null}
}
function abortExtra(){captureTask?.abort();extensionTask?.abort()}
panel.addEventListener('close',abortExtra);
function mediaFields(){
  const kind=$('#mediaKind').value,video=kind!=='png';
  const sizes=video?{'1280x720':'1280 × 720','1920x1080':'1920 × 1080','3840x2160':'3840 × 2160','960x960':'960 × 960'}:{'3600x2400':'3600 × 2400','4800x3200':'4800 × 3200','6000x4000':'6000 × 4000','3840x2160':'3840 × 2160','2400x2400':'2400 × 2400'};
  $('#mediaFields').innerHTML=select('サイズ（px）','pixels',sizes)+
    select('背景','paper',video?{white:'白',stage:'作業画面と同じ',dark:'黒系'}:{white:'白',stage:'作業画面と同じ',transparent:'透明',dark:'黒系'})+
    (video?select('長さ','seconds',{3:'3 秒',6:'6 秒',10:'10 秒',15:'15 秒'})+(kind==='trajectory'?'':select('フレームレート','fps',{24:'24 fps',30:'30 fps',60:'60 fps'})):select('印刷解像度','dpi',{300:'300 dpi',600:'600 dpi'}));
  if(video)$('#seconds').value=6;
  if($('#fps'))$('#fps').value=30;
  $('#startExport').textContent=video?'動画を保存':'画像を保存';
  $('#notice').textContent='';
}
Object.assign(actions,{
  extensions(){
    show('拡張機能','',`<label>公開 GitHub の URL<input type="url" id="github" placeholder="https://github.com/owner/repo" autocomplete="off" spellcheck="false"></label>
      <p>リポジトリの aether.json、手法・一括計算の JSON、分子の XYZ を読み込めます。外部のプログラムは実行しません。</p>
      ${bar(btn('exampleUrl','水の XYZ で試す','','link')+primary('fetchExt','読み込む'))}
      <div class="list">${choice('packages','','Aether Packages','GitHub · Python · ASE · DOI')}${choice('localExt','','ファイルから追加','手元の JSON・XYZ を読み込む')}${choice('builtInExt','','サンプルで試す','原子対の式 3 種と構造 4 種')}${choice('methods','','手法を管理','追加した式を編集・保存する')}${choice('sdk','','外部の計算プログラム','Python などの手法をつなぐ')}</div>
      <input type="file" id="extFile" accept=".xyz,.json" hidden>`);
    $('#github').onkeydown=e=>{if(e.key==='Enter')actions.fetchExt()};
    $('#extFile').onchange=async e=>{
      const f=e.target.files[0];if(!f)return;
      try{if(f.size>Extensions.maxBytes)throw Error('ファイルサイズが上限を超えています。');await loadExtension(new Uint8Array(await f.arrayBuffer()),{filename:f.name})}catch(err){notify(err.message)}
    };
  },
  localExt(){$('#extFile').click()},
  exampleUrl(){$('#github').value=githubSample;return actions.fetchExt()},
  fetchExt(){
    const url=$('#github').value.trim();if(!/^https:\/\//i.test(url))throw Error('GitHub の https リンクを貼り付けてください。');
    return loadExtension(url);
  },
  builtInExt(){return loadExtension(demoExtension)},
  installExt(){
    const p=extensionPreview;
    const pkg=Extensions.configure(p,Object.fromEntries(p.parameterInfo.map(({id},i)=>[id,$('#param'+i).valueAsNumber])));
    pkg.sha256=p.sha256;pkg.version=p.version;
    const meta={source:p.source,sha256:pkg.sha256,parameters:pkg.parameters,version:pkg.version,...(p.citation?{citation:p.citation}:{})};
    const ids=pkg.methods.map(m=>{
      const copy={...m};
      if(store.methods.some(x=>x.name===m.name&&x.expression!==m.expression)){
        const alt=store.methods.find(x=>x.type===m.type&&x.expression===m.expression&&x.extension?.sha256===pkg.sha256);
        if(alt)return alt.id;
        copy.name=m.name.slice(0,39)+' · '+(store.methods.length+1);
      }
      const id=addMethod(copy),item=store.methods.find(x=>x.id===id);
      item.extension=meta;
      return id;
    });
    store.workflows??=[];
    for(const flow of pkg.workflows){
      store.workflows=store.workflows.filter(x=>x.name!==flow.name||x.extension?.sha256!==pkg.sha256);
      store.workflows.push({...flow,extension:meta});
    }
    store.added??=[];
    for(const m of pkg.molecules){
      if(!store.added.some(e=>e.name===m.name&&JSON.stringify(e.atoms)===JSON.stringify(m.atoms)))store.added.push({...m,jp:pkg.name});
    }
    const k=$('#addMol')?.value,chosen=k&&k!=='now'?pkg.molecules[+k.slice(1)]:null;
    close();
    if(chosen)openMolecule(chosen,{method:ids[0]||'rhf',run:false});
    else if(ids.length){state.method=ids[0];invalidate()}else save();
    if(pkg.workflows.length){actions.batch();$('#batchPlan').selectedIndex=$('#batchPlan').options.length-pkg.workflows.length;return}
    notify(`手法 ${ids.length} 件・構造 ${pkg.molecules.length} 件を読み込みました。`);
  },
  sdk(){
    show('外部の計算プログラム','',`<p>現在の構造を保存し、配布キットの中で自分のプログラムを実行できます。プログラムは標準入力から JSON を受け取り、結果を JSON で返します。</p>
      <div class="note mono">node bridge/method.cjs input.aether.json -- python examples/pair.py &gt; result.json</div>
      <p>input.aether.json は保存したファイル名に置き換えてください。信頼できる手法だけを実行してください。</p>
      ${bar(btn('json','入力を保存')+btn('import','結果を開く'))}`)
  },
  media(){
    const kinds={png:'静止画 · PNG'};
    if(MediaExport.supported()){kinds.rotation='360° 回転 · WebM';if(state.m.source?.frameCount>1&&sourceText())kinds.trajectory='構造履歴 · WebM'}
    show('画像・動画を書き出す','',named()+btn('motion',globalThis.interfaceLanguage==='ja'?'動画スタジオを開く':'Open movie studio')+select('形式','mediaKind',kinds)+`<div class="split" id="mediaFields"></div><p>分子全体を画面に収めて描き直します。操作パネルや選択マークは入りません。</p>
      <progress id="mediaProgress" value="0" max="1" hidden style="accent-color:var(--blue);width:100%"></progress>
      <button data-action="startExport" id="startExport" class="btn primary"></button>`);
    $('#mediaKind').onchange=mediaFields;mediaFields();
  },
  async startExport(el){
    if(captureTask){captureTask.abort();return}
    const ctl=captureTask=new AbortController(),progress=$('#mediaProgress');
    const kind=$('#mediaKind').value,[width,height]=$('#pixels').value.split('x').map(Number);
    const opts={width,height,signal:ctl.signal,background:$('#paper').value==='stage'?currentColor():$('#paper').value,dpi:Number($('#dpi')?.value||300),seconds:Number($('#seconds')?.value||6),fps:Number($('#fps')?.value||30),
      onProgress:f=>{progress.value=f;el.textContent='書き出し中 '+Math.round(f*100)+'%　中止'}};
    progress.hidden=false;el.textContent='書き出し中　中止';$('#notice').textContent='';
    const fields=$$('#panel select');fields.forEach(s=>s.disabled=true);
    const file=state.m.name+'-'+(kind==='png'?view.mode:kind);
    const wasSpinning=view.spin;if(wasSpinning)scene.spin(false);
    try{
      if(kind==='trajectory')opts.frames=Formats.parse(sourceText(),state.m.source.filename).trajectory;
      const blob=await MediaExport[kind==='png'?'png':'video'](view,opts);
      if(!ctl.signal.aborted){
        download(file+(kind==='png'?'.png':'.webm'),blob);
        notify(`${width} × ${height} px · ${(blob.size/1048576).toFixed(2)} MB を書き出しました。`);
      }
    }catch(e){if(panel.open&&el.isConnected)notify(e.message)}
    finally{
      if(wasSpinning)scene.spin(true);captureTask=null;progress.hidden=true;el.textContent=kind==='png'?'画像を保存':'動画を保存';
      fields.forEach(s=>s.disabled=false);
    }
  }
});
startWorkspace();startLanguage();
if(location.hash==='#draw'||/\/Aether-Draw\.html$/i.test(location.pathname))queueMicrotask(()=>actions.formula());
