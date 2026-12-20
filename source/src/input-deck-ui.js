// A local, text-only workbench. Files are associated only by explicit selection.
;(()=>{
  'use strict';
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const id=k=>document.getElementById('deck'+k);
  const button=(key,label,primary=false)=>'<button type="button" class="btn '+(primary?'primary':'')+'" id="deck'+key+'">'+label+'</button>';
  const fileButton=(key,label,ext)=>button(key,label)+'<input id="deck'+key+'File" type="file" style="display:none" accept="'+ext+'">';
  const raw=s=>new Blob([new TextEncoder().encode(s)],{type:'text/plain;charset=utf-8'});
  const shortName=(s,def)=>s.split(/[\\/]/).at(-1).replace(/[\u0000-\u001F]/g,'').slice(0,130)||def;
  let recent;
  function openInputDeck(text,filename=''){
    const api=InputDeck;
    function fresh(type){
      const extension=type==='orca'?'.inp':'.gjf';
      let generated;
      try{generated=Formats.write(state.m,{format:type,method:(state.m.multiplicity||1)>1?'uhf':'rhf'})}
      catch{generated=type==='orca'?'! RHF STO-3G SP\n\n':'#p RHF/STO-3G SP\n\nAether\n\n'}
      return api.parse(generated,'aether'+extension,type);
    }
    let d=typeof text==='string'?api.parse(text,filename):recent||fresh('orca');
    let first=d;
    let index=0,section=-1,associated=null;
    show(t('Native input editor','入力ファイル編集'),'',[
      bar(fileButton('Load',t('Open input','入力を開く'),'.inp,.gjf,.com,.gau,.txt,.in')+
        button('NewORCA','ORCA · '+t('Current geometry','現在の構造'))+button('NewG','Gaussian · '+t('Current geometry','現在の構造'))),
      '<div class="row" id="deckTabs" role="tablist" style="display:flex;flex-wrap:wrap;gap:4px" translate="no"></div>',
      '<div class="row"><span class="pill" id="deckEngine"></span><span class="small" id="deckName" translate="no"></span></div>',
      '<div class="split">'+select(t('Job','ジョブ'),'deckJob',{})+select(t('Section','セクション'),'deckPart',{})+'</div>',
      '<textarea id="deckRaw" spellcheck="false" rows="12" class="mono" wrap="off" translate="no" aria-label="Native input" style="resize:vertical;white-space:pre;overflow:auto;line-height:1.55"></textarea>',
      bar(button('Check',t('Review edits','変更を確認'))+button('Duplicate',t('Duplicate job','ジョブを複製'))+button('Add',t('Add job','ジョブを追加'))+button('Undo',t('Revert','元に戻す'))),
      '<div id="deckCheckBox" class="note"></div>',
      '<div id="deckAssoc">'+bar(fileButton('Bind',t('Associate XYZ','XYZ を対応付け'),'.xyz')+button('Inline',t('Embed coordinates','座標を埋め込む')))+'<p class="small" id="deckAssocStatus"></p></div>',
      '<details><summary style="cursor:pointer">'+t('Restart from GBW or CHK','GBW・CHK からの再開準備')+'</summary>'+
      '<p>'+t('Choose a trusted local copy. Only its basename is used. Place it beside the exported input. Verify method, basis, charge and spin in the target program.','信頼できるコピーを選択します。ファイル名のみを使用します。出力した入力と同じフォルダーに置き、計算手法・基底・電荷・スピンを確認してください。')+'</p>'+
      bar(fileButton('Prior',t('Choose prior file','前回のファイルを選択'),'.gbw,.chk'))+
      '<div class="split">'+field(t('Prior file name','前回のファイル名'),'deckPrevious','')+'<div id="deckDestination">'+field(t('New checkpoint name','新規チェックポイント名'),'deckTarget','aether-next.chk')+'</div></div>'+
      button('Restart',t('Insert restart keywords','再開キーワードを挿入'))+'</details>',
      '<details id="deckBlocks"><summary style="cursor:pointer">'+t('ORCA basis and frozen core','ORCA 基底と凍結内殻')+'</summary>'+
      '<div class="split">'+select(t('Directive','指定'),'deckDirective',{NewGTO:'NewGTO',AddGTO:'AddGTO',NewNCore:'NewNCore'})+
      field(t('Element','元素'),'deckElement','O')+field(t('Named basis or core electrons','基底名または内殻電子数'),'deckValue','def2-TZVP')+'</div>'+
      button('Insert',t('Insert in current job','現在のジョブに挿入'))+'</details>',
      '<div class="small" role="status" id="deckStatus" style="overflow-wrap:anywhere"></div>',
      bar(button('Preview',t('Open geometry only','構造のみ開く'))+button('Map','ORCA → PySCF')+button('Single',t('Save job','このジョブを保存'))+button('Save',t('Save all jobs','全ジョブを保存'),true))
    ].join(''),true);
    const box=id('Raw'),tools=InputEdit.attach(box);
    let history=[],active=0;
    const tabs=[{d}];
    function activate(next,newDocument){
      sync();
      if(newDocument&&tabs.length>=16)throw Error(t('16 open inputs. Save and reopen the editor.','入力は 16 件までです。保存後に開き直してください。'));
      tabs[active]={d,first,history,index,section,associated};
      if(newDocument)tabs.push({d:newDocument,first:newDocument,history:[],index:0,section:-1,associated:null});
      active=next;
      ({d,first,history,index,section,associated}=tabs[active]);
      paint();
    }
    function apply(next,j=index,k=-1){
      if(next!==d){
        history.push({d,index,section});if(history.length>8)history.shift();
        if(next.jobs[j]?.raw!==d.jobs[j]?.raw||j!==index)associated=null;
      }
      d=recent=next;index=Math.min(j,d.jobs.length-1);section=k<d.jobs[index].parts.length?k:-1;
    }
    const report=message=>{if(box.isConnected)id('Status').textContent=message};
    function sync(){
      const before=d;
      apply(api.replace(d,index,section,box.value),index,section);
      return before!==d;
    }
    const call=fn=>async()=>{
      try{report('');await fn()}catch(e){report(e.message)}
    };
    function chooser(key,fn){
      id(key).onclick=()=>id(key+'File').click();
      id(key+'File').onchange=call(async()=>{
        const input=id(key+'File'),f=input.files[0];input.value='';
        if(f)await fn(f);
      });
    }
    function paint(){
      const job=d.jobs[index],audit=api.audit(d,index),orca=d.type==='orca';
      tabs[active].d=d;
      id('Tabs').replaceChildren(...tabs.map((tab,i)=>{
        const el=document.createElement('button');el.type='button';el.className='chip';
        el.setAttribute('role','tab');el.setAttribute('aria-selected',String(i===active));
        el.style.cssText='white-space:nowrap;max-width:200px;overflow:hidden;text-overflow:ellipsis;'+(i===active?'background:#dfecee;color:#19575c;font-weight:600':'');
        el.title=shortName(tab.d.filename,'input');el.textContent=(i+1)+' · '+el.title;
        el.onclick=call(()=>{if(i!==active)activate(i)});
        return el;
      }));
      const engine=orca?'ORCA':'Gaussian',ref=audit.reference;
      const data=associated?.result||audit.structure;
      recent=d;
      id('Name').textContent=shortName(d.filename,'input')+'  ·  '+(d.eol==='\r\n'?'CRLF':d.eol==='\n'?'LF':'CR')+'  ·  UTF-8'+(d.bom?' BOM':'');
      id('Engine').textContent=engine+'  ·  '+(orca?'$new_job':'Link1');
      id('Job').replaceChildren(...d.jobs.map((j,i)=>new Option((i+1)+' / '+d.jobs.length+'   '+(j.raw.match(/^[ \t]*[!#][^\n\r]*/m)?.[0]||'').trim().slice(0,80),i)));
      id('Job').value=index;
      id('Part').replaceChildren(new Option(t('Whole job','ジョブ全体'),-1),...job.parts.map((p,i)=>new Option((i+1)+' · '+p.name,i)));
      id('Part').value=section;
      box.value=section<0?job.raw:job.parts[section].text;
      tools.reset();
      id('CheckBox').innerHTML='<b>'+t('Native text retained','入力原文を保持')+'</b> · '+(data?data.atoms.length+' atoms · q '+data.charge+' · M '+data.multiplicity:esc(audit.error||''))+
        '<br>'+t('Geometry preview transfers coordinates, charge and multiplicity only. Native directives require review in the original engine. No execution.','構造へ渡すのは座標・電荷・多重度のみです。各指定は元のエンジンで確認してください。実行しません。')+
        (audit.flags.length?'<br><strong>'+t('Review','要確認')+'</strong> · '+esc(audit.flags.join('  /  ')):'')+
        ((data?.warnings||[]).length?'<br>'+esc(data.warnings.join(' ')):'');
      id('Assoc').hidden=!ref;id('Inline').disabled=!associated;
      id('AssocStatus').textContent=ref?(associated?t('Linked locally. Native text unchanged.','対応付け済み。原文は変更していません。'):ref.path):'';
      id('Preview').disabled=!data;id('Map').hidden=!orca;
      id('Destination').hidden=orca;id('Blocks').hidden=!orca;
      id('Previous').placeholder=orca?'previous.gbw':'previous.chk';
      id('PriorFile').accept=orca?'.gbw':'.chk';
      id('Undo').disabled=!history.length&&d===first;
    }
    const change=(k,fn)=>{id(k).onclick=call(()=>{sync();fn();paint()})};
    id('Job').onchange=call(()=>{const j=+id('Job').value;sync();index=Math.min(j,d.jobs.length-1);section=-1;associated=null;paint()});
    id('Part').onchange=call(()=>{const k=+id('Part').value;sync();section=k<d.jobs[index].parts.length?k:-1;paint()});
    box.oninput=()=>{
      id('Undo').disabled=false;id('Preview').disabled=true;id('Inline').disabled=true;
      id('CheckBox').textContent=t('Edited. Review to refresh the geometry and section list.','編集中。「変更を確認」で構造とセクションを更新します。');
    };
    id('Undo').onclick=()=>{const prior=history.pop()||{d:first,index:0,section:-1};({d,index,section}=prior);associated=null;paint();report('')};
    change('Check',()=>{section=-1});
    id('NewORCA').onclick=call(()=>activate(tabs.length,fresh('orca')));
    id('NewG').onclick=call(()=>activate(tabs.length,fresh('gaussian')));
    change('Duplicate',()=>apply(api.append(d,d.jobs[index].raw),d.jobs.length));
    change('Add',()=>apply(api.append(d,fresh(d.type).jobs[0].raw),d.jobs.length));
    chooser('Load',async f=>{const source=await api.decode(f);if(box.isConnected)activate(tabs.length,api.parse(source,f.name))});
    chooser('Bind',async f=>{
      const source=await api.decode(f);
      if(box.isConnected){sync();associated=api.bindXYZ(d,index,source,f.name);paint()}
    });
    change('Inline',()=>{if(associated)apply(associated.inline)});
    chooser('Prior',f=>{id('Previous').value=f.name});
    change('Restart',()=>apply(api.restart(d,index,id('Previous').value,id('Target').value)));
    id('Directive').onchange=()=>{id('Value').value=id('Directive').value==='NewNCore'?'2':'def2-TZVP'};
    change('Insert',()=>apply(api.orcaBlock(d,index,id('Directive').value,id('Element').value.trim(),id('Value').value.trim())));
    const outputName=()=>shortName(d.filename,d.type==='orca'?'input.inp':'input.gjf');
    id('Save').onclick=call(()=>{sync();download(outputName(),raw(api.stringify(d)));paint()});
    id('Single').onclick=call(()=>{
      sync();download(outputName().replace(/\.[^.]*$/,'')+'-'+(index+1)+(d.type==='orca'?'.inp':'.gjf'),raw(d.jobs[index].raw));paint();
      report(t('Single job only. Check inherited keywords and referenced files.','単独ジョブです。前のジョブから引き継ぐ条件と参照ファイルを確認してください。'));
    });
    id('Map').onclick=call(()=>{sync();openMigration((associated?.inline||d).jobs[index].raw,outputName())});
    id('Preview').onclick=call(()=>{
      sync();const result=associated?.result||api.geometry(d,index);
      const name=cleanTitle(outputName().replace(/\.[^.]+$/,''))+' · '+(index+1);
      close();openMolecule({name,atoms:result.atoms,charge:result.charge,multiplicity:result.multiplicity},
        {method:result.multiplicity>1?'uhf':'rhf',run:false});
    });
    paint();
  }
  globalThis.openLargeLog=async file=>{
    show(t('Reading log','ログの読み込み'),'',
      '<p>'+esc(file.name)+' · '+(file.size/1048576).toFixed(1)+' MiB</p>'+
      '<progress id="deckProgress" style="width:100%"></progress>'+
      '<p>'+t('Extracting coordinates, energies and status. Retain the complete source separately.','座標、エネルギー、状態を抽出します。完全な原本は別途保管してください。')+'</p>'+button('Stop',t('Cancel','中止')));
    const meter=id('Progress'),ctrl=new AbortController();
    id('Stop').onclick=()=>{ctrl.abort();close()};
    clearPlayback=()=>ctrl.abort();
    try{
      const text=await Formats.extractLog(file,{signal:ctrl.signal,progress:(n,total)=>{meter.max=total;meter.value=n}});
      if(!meter.isConnected||ctrl.signal.aborted)return;
      const label=file.name.replace(/\.(log|out)$/i,'.excerpt.$1');
      useText(text,label);
      notify(t('Selected records only. Keep the original log.','ログの抜粋です。完全な原本を保管してください。'));
    }catch(e){if(!ctrl.signal.aborted){close();notify(e.message)}}
  };
  globalThis.openWaveGuide=name=>{
    const orca=/\.gbw$/i.test(name),ext=orca?'gbw':'chk',exe=orca?'orca_2mkl':'formchk';
    const command='node bridge/wave.cjs "previous.'+ext+'" --exe "/absolute/path/to/'+exe+'" --project';
    show(t('Local checkpoint tools','ローカルの再開データ'),'',[
      '<strong>'+esc(name)+'</strong>',
      '<p>'+t('To prepare a restart, use a trusted copy under a different basename from the new job. The input editor only uses its name.','再開用には信頼できるコピーを新しいジョブと異なる名前で使います。入力編集で参照するのはファイル名だけです。')+'</p>',
      button('GuideRestart',t('Prepare restart','再開を準備')),
      '<h3>'+t('Open the orbitals','軌道を表示')+'</h3>',
      '<p>'+t('Use Node in the Aether Kit directory with your own licensed utility. Substitute the actual trusted paths, including .exe on Windows. Open the printed JSON file here.','配布キットのディレクトリで Node と手元の正規の変換ソフトを使います。信頼できる実際のパスに置き換え、Windows では .exe を含めます。表示された JSON をここで開いてください。')+'</p>',
      '<pre class="mono" style="white-space:pre-wrap;overflow-wrap:anywhere" translate="no">'+esc(command)+'</pre>'
    ].join(''));
    id('GuideRestart').onclick=()=>{
      openInputDeck();
      if(id('Engine').textContent.startsWith('ORCA')!==orca)id(orca?'NewORCA':'NewG').click();
      id('Previous').value=name;
      id('Previous').closest('details').open=true;id('Previous').focus();
    };
  };
  globalThis.openInputDeck=openInputDeck;
  actions.inputDeck=()=>openInputDeck();
  actions.nativeDeck=()=>openInputDeck($('#external').value,$('#engine').value==='orca'?'input.inp':'input.gjf');
})();
