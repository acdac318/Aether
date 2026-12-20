// Local editing only. No execution, filesystem resolution or automatic AI requests.
;(()=>{
  'use strict';
  const tr=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const tokens=s=>s.match(/[^\s]+|[ \t]+|\r\n|[\s\S]/g)||[];
  // Bounded LCS in the changed window. Oversized edits require manual review.
  function edits(a,b){
    let p=0,n=a.length,m=b.length;
    while(p<n&&p<m&&a[p]===b[p])p++;
    while(n>p&&m>p&&a[n-1]===b[m-1]){n--;m--}
    if(p===n&&p===m)return [];
    const stride=m-p+1;
    if((n-p+1)*stride>1500000)return null;
    const cells=new Uint32Array((n-p+1)*stride);
    const at=(i,j)=>(i-p)*stride+j-p;
    for(let i=n-1;i>=p;i--)for(let j=m-1;j>=p;j--){
      const k=at(i,j);
      cells[k]=a[i]===b[j]?1+cells[k+stride+1]:Math.max(cells[k+1],cells[k+stride]);
    }
    const result=[];
    let i=p,j=p;
    while(i<n||j<m){
      if(i<n&&j<m&&a[i]===b[j]){i++;j++;continue}
      const start=i,offset=j;
      while((i<n||j<m)&&!(i<n&&j<m&&a[i]===b[j])){
        if(j<m&&(i>=n||cells[at(i,j+1)]>cells[at(i+1,j)]))j++;
        else i++;
      }
      result.push({start,end:i,text:b.slice(offset,j).join('')});
    }
    return result;
  }
  function merge(base,manual,next){
    // Keep a handwritten route extension on the route, even when the wizard
    // adds a %scf block at the same newline.
    const orca=/^[ \t]*!/m.test(base);
    const parts=[base,manual,next].map(s=>{
      const rows=[...s.matchAll(orca?/^[ \t]*![^\r\n]*/gm:/^[ \t]*#[^\r\n]*/gm)];
      const row=rows[0];
      if(rows.length!==1)return null;
      return [s.slice(0,row.index),row[0],s.slice(row.index+row[0].length)];
    });
    if(parts.every(Boolean)){
      const out=parts[0].map((_,i)=>mergeTokens(parts[0][i],parts[1][i],parts[2][i]));
      const bad=out.find(r=>!r.ok);
      return bad?{...bad,text:manual}:{ok:true,text:out.map(r=>r.text).join('')};
    }
    if(base!==manual&&base!==next&&manual!==next&&parts[0]&&!parts[1])return {ok:false,text:manual,reason:'route'};
    return mergeTokens(base,manual,next);
  }
  function mergeTokens(base,manual,next){
    if(manual===base||manual===next)return {ok:true,text:next};
    if(base===next)return {ok:true,text:manual};
    const stop=reason=>({ok:false,text:manual,reason});
    if(Math.max(base.length,manual.length,next.length)>200000)return stop('size');
    const a=tokens(base),left=edits(a,tokens(manual)),right=edits(a,tokens(next));
    if(!left||!right)return stop('size');
    // A deleted line or replaced token must never swallow a user insertion.
    const changes=left.slice();
    for(const r of right){
      if(left.some(l=>l.start===r.start&&l.end===r.end&&l.text===r.text))continue;
      if(left.some(l=>(l.start<r.end&&r.start<l.end)||
        (l.start===l.end&&r.start===r.end&&l.start===r.start)))return stop('overlap');
      changes.push(r);
    }
    changes.sort((x,y)=>x.start-y.start||x.end-y.end);
    let text='',cursor=0;
    for(const x of changes){
      text+=a.slice(cursor,x.start).join('')+x.text;cursor=x.end;
    }
    return {ok:true,text:text+a.slice(cursor).join('')};
  }
  function diff(a,b){
    if(Math.max(a.length,b.length)>200000)return null;
    const left=tokens(a),steps=edits(left,tokens(b));
    if(!steps)return null;
    const result=[];
    let cursor=0;
    for(const {start,end,text} of steps){
      if(start>cursor)result.push(['same',left.slice(cursor,start).join('')]);
      if(end>start)result.push(['remove',left.slice(start,end).join('')]);
      if(text)result.push(['add',text]);
      cursor=end;
    }
    if(cursor<left.length)result.push(['same',left.slice(cursor).join('')]);
    return result;
  }
  function dependencies(raw){
    const refs=new Set();
    for(const m of raw.matchAll(/^[ \t]*(?:%(?:oldchk|chk|moinp|rwf|int|d2e|oldmatrix|basisfile)\b[ \t]*=?[ \t]*|\*[ \t]*xyzfile[ \t]+[-+]?\d+[ \t]+\d+[ \t]+|@)(?:"([^"\r\n]+)"|'([^'\r\n]+)'|([^\s#]+))/gim)){
      refs.add(m[1]||m[2]||m[3]);
      if(refs.size>=128)break;
    }
    return [...refs];
  }
  function multi(text,ranges,value){
    if(!ranges.length||ranges.length>128||value.length>4096)throw Error('1–128 ranges · 4096 characters');
    let cursor=0,result='';
    for(const [a,b] of [...ranges].sort(([a],[b])=>a-b)){
      if(!Number.isSafeInteger(a)||!Number.isSafeInteger(b)||a<cursor||a>b||b>text.length)throw Error(tr('Overlapping selections','選択範囲が重なっています'));
      result+=text.slice(cursor,a)+value;cursor=b;
    }
    return result+text.slice(cursor);
  }
  function fillVariables(text,values){
    if(!values||typeof values!=='object'||Array.isArray(values))throw Error('JSON object required');
    let count=0;
    return text.replace(/\{\{([A-Za-z]\w{0,63})\}\}/g,(_,k)=>{
      const v=values[k];
      if(!Object.hasOwn(values,k)||!['string','number','boolean'].includes(typeof v)||
         (typeof v==='number'&&!Number.isFinite(v))||/[\r\n\0]/.test(v)||String(v).length>256||++count>4096)
        throw Error(tr('Check template value · ','変数を確認 · ')+k);
      return String(v);
    });
  }
  // The wizard has a narrower vocabulary than the raw editor. Only unambiguous
  // form fields are synchronized. Unmapped tokens remain in the text.
  function wizard(text,engine){
    const orca=engine==='orca',routes=text.match(orca?/^[ \t]*![^\r\n]*/gm:/^[ \t]*#[^\r\n]*/gm);
    if(routes?.length!==1||/^\s*(?:\$new_job|--link1--)/im.test(text))throw Error(tr('Select a single job with one keyword line.','キーワード行が 1 つの単独ジョブを選択してください。'));
    const words=(orca?routes[0].split('#',1)[0]:routes[0]).trim().toLowerCase().replace(orca?/^!/:/^#[pnt]?\s*/,'').split(/\s+/).filter(Boolean);
    const methods={rhf:'rhf',uhf:'uhf',mp2:'mp2',pbe0:'pbe0',pbe1pbe:'pbe0',b3lyp:'b3lyp','b3lyp/g':'b3lyp'};
    const fields={},pending=[];
    const put=(k,v)=>{if(Object.hasOwn(fields,k))throw Error(tr('Duplicate · ','重複 · ')+k);fields[k]=v};
    let opt=false,freq=false,sp=false;
    const todo=orca?words:words.flatMap(w=>w.includes('/')&&Object.hasOwn(methods,w.split('/')[0])?w.split('/'):w);
    for(const w of todo){
      if(Object.hasOwn(methods,w))put('externalMethod',methods[w]);
      else if(['sto-3g','3-21g','6-31g','cc-pvdz'].includes(w))put('externalBasis',w);
      else if(w==='sp')sp=true;
      else if(w==='optfreq')opt=freq=true;
      else if(/^(?:verytight|tight)?opt(?:=|$)/.test(w))opt=true;
      else if(/^freq(?:=|$)/.test(w))freq=true;
      else pending.push(w);
    }
    if(sp&&(opt||freq))throw Error(tr('Conflicting tasks','計算の種類が競合しています'));
    if(opt||freq||sp)fields.task=opt?freq?'optfreq':'opt':freq?'freq':'sp';
    if(!fields.externalMethod||!fields.externalBasis)throw Error(tr('The form requires a supported method and basis. Text retained.','フォーム対応の手法と基底が必要です。原文は保持しています。'));
    const charge=text.match(orca?/^[ \t]*\*\s*xyz\s+([-+]?\d+)\s+(\d+)\s*$/im:/^[ \t]*([-+]?\d+)[ \t]+(\d+)[ \t]*$/m);
    if(charge){fields.q=String(+charge[1]);fields.mult=String(+charge[2])}
    return {fields,pending};
  }
  function keywordMap(){
    const map=new Map();
    const add=(word,description)=>map.set(word.toLowerCase(),{word,description});
    for(const [key,row] of Object.entries(globalThis.OrcaLab?.choices||{})){
      if(['solvent','guess','solvation','property'].includes(key))continue;
      const label={
        method:['Electronic structure method','電子状態計算の手法'],basis:['Orbital basis set','軌道基底関数'],
        dispersion:['Empirical dispersion correction','分散補正'],convergence:['SCF convergence threshold','SCF の収束精度'],
        grid:['Numerical integration grid','数値積分格子'],solver:['SCF convergence algorithm','SCF 収束手法'],
        optLevel:['Geometry convergence threshold','構造最適化の収束精度'],fit:['Integral approximation','積分近似'],
        cfit:['Correlation fitting basis','相関計算用の補助基底'],jfit:['Coulomb / exchange fitting basis','交換・クーロン補助基底'],
        pno:['Pair natural orbital thresholds','対自然軌道の閾値'],ref:['Reference determinant','参照波動関数']
      }[key];
      for(const word of Object.values(row))add(word,label?tr(...label):key);
    }
    for(const [word,en,ja] of [
      ['SP','Single-point energy','一点エネルギー'],['Opt','Optimize geometry','構造最適化'],['Freq','Vibrational frequencies','振動数解析'],
      ['NumFreq','Numerical frequencies','数値振動数'],['3-21G','Orbital basis set','軌道基底関数'],
      ['%maxcore','ORCA memory per process, MB','ORCA のプロセス当たりのメモリ MB'],['%pal','ORCA parallel processes','ORCA の並列設定'],
      ['%scf','SCF options','SCF 設定'],['%geom','Geometry controls','構造最適化設定'],['%moinp','Read molecular orbitals','分子軌道を読む'],
      ['%Mem','Total Gaussian memory','Gaussian の合計メモリ'],['%NProcShared','Gaussian CPU count','Gaussian の CPU 数'],
      ['%Chk','Checkpoint file','再開ファイル'],['%OldChk','Prior checkpoint','以前の再開ファイル'],
      ['PBE1PBE','Gaussian PBE0','Gaussian の PBE0'],['SCF','Self-consistent field','自己無撞着場法'],
      ['Pop','Population analysis','電子分布解析'],['Integral','Numerical integration','数値積分'],
      ['CPCM(Water)','Continuum solvent model','連続溶媒モデル'],['MORead','Read orbitals','軌道読込'],
      ['NMR','Magnetic shielding','磁気遮蔽'],['Hirshfeld','Hirshfeld charges','Hirshfeld 電荷'],['CHELPG','Electrostatic potential charges','静電ポテンシャル電荷']
    ])add(word,tr(en,ja));
    return map;
  }
  function attach(box,{native=false,mode=()=> 'orca',generate=null}={}){
    const map=keywordMap(),t=tr,$=k=>root.querySelector('[data-edit="'+k+'"]');
    const root=document.createElement('div');
    const row=content=>'<div class="row" style="display:flex;flex-wrap:wrap;gap:6px;margin:6px 0">'+content+'</div>';
    const btn=(k,s)=>'<button type="button" class="chip" data-edit="'+k+'">'+s+'</button>';
    const field=(k,title)=>'<label style="flex:1;min-width:95px">'+title+'<input spellcheck="false" data-edit="'+k+'"></label>';
    const area=(k,title)=>'<label>'+title+'<textarea class="mono" spellcheck="false" data-edit="'+k+'" rows="5" maxlength="1048576" translate="no"></textarea></label>';
    const pre=k=>'<pre data-edit="'+k+'" translate="no" class="mono"></pre>';
    const details=(key,name,html)=>'<details data-edit="'+key+'"><summary style="cursor:pointer;font-weight:600">'+name+'</summary>'+html+'</details>';
    root.style.cssText='min-width:0;margin-top:6px;overflow-wrap:anywhere';
    root.innerHTML=[
      '<div class="small" role="status" data-edit="Status"></div>',
      row((native?btn('Sync',t('Text → form','原文 → フォーム')):'')+btn('Compare',t('Compare','差分'))+btn('Complete',t('Complete · Ctrl+Space','補完 · Ctrl+Space'))+btn('Revert',t('Previous edit','前の版'))),
      '<div data-edit="Choices" style="display:flex;flex-wrap:wrap;gap:4px"></div>',
      details('Review',t('Compare and merge','比較と統合'),
        '<p class="small">'+t('Red is current text. Green is proposed. Paste a previous file or AI suggestion. Apply only after checking.','赤は現在の原文、緑は提案です。以前の入力や AI の提案を貼り付け、確認してから反映してください。')+'</p>'+
        row((native?btn('Generated',t('From form','フォームから')):'')+btn('History',t('Previous version','前の版'))+btn('File',t('From file','ファイルから')))+
        '<input data-edit="Open" type="file" style="display:none" accept=".inp,.gjf,.com,.txt,.in">'+
        area('Proposal',t('Proposed text','提案テキスト'))+pre('Diff')+
        row(btn('Apply',t('Replace with reviewed proposal','確認した提案で置換'))+btn('Keep',t('Keep my text','原文を維持')))),
      details('Tools',t('Find, replace and templates','検索・置換・テンプレート'),
        row(field('Find',t('Find','検索'))+field('Replace',t('Replace with','置換後')))+
        row(btn('Next',t('Next','次へ'))+btn('One',t('Replace','置換'))+btn('All',t('Replace all','すべて置換'))+
        btn('Indent',t('Indent lines','インデント'))+btn('Dedent',t('Outdent','字下げ解除')))+
        area('Vars',t('Template values · {{basis}} → {"basis":"def2-TZVP"}','変数の値 · {{basis}} → {"basis":"def2-TZVP"}'))+
        btn('Fill',t('Preview substitution','置換案を見る'))),
      details('Multi',t('Multiple cursors · Alt+click','複数カーソル · Alt+クリック'),
        '<p class="small">'+t('Alt+click in the text or select a range and add it. An empty replacement deletes selected ranges. Review before applying.','本文で Alt+クリック、または範囲を選択して追加します。置換後を空欄にすると選択部分を削除します。反映前に差分を確認できます。')+'</p>'+
        row(btn('Mark',t('Add selection','選択箇所を追加'))+btn('Unmark',t('Clear positions','選択を解除')))+
        '<div data-edit="Marks" class="small" translate="no"></div>'+
        row(field('Multiple',t('Insert or replace','挿入または置換'))+btn('Patch',t('Preview changes','差分を見る')))),
      details('Syntax',t('Syntax and file references','構文・外部ファイル参照'),
        '<div class="small" data-edit="Refs" translate="no"></div><p class="small">'+t('Hover for help. Amber words need review and may be custom keywords. References are not opened.','マウスを重ねると説明が出ます。黄は独自キーワードを含む要確認箇所です。参照ファイルは開きません。')+'</p>'+pre('Code'))
    ].join('');
    (box.closest('label')||box).after(root);
    const history=[],saved=new Map(),ranges=[];
    let engine=mode(),base=null,generated=null,pending=false,autoProposal=null,timer;
    const status=s=>$('Status').textContent=s;
    const remember=s=>{
      if(s!=null&&s!==history.at(-1)){history.push(s);if(history.length>12)history.shift()}
      $('Revert').disabled=!history.length;
    };
    const command=(name,fn)=>{$(name).onclick=async()=>{try{await fn()}catch(e){status(e.message)}}};
    function syntax(){
      if(!$('Syntax').open)return;
      const raw=box.value;
      $('Refs').textContent=t('References · ','参照 · ')+(dependencies(raw).join(' · ')||'—');
      const pre=$('Code');pre.replaceChildren();
      const lines=raw.slice(0,30000).split('\n');
      for(let i=0;i<lines.length;i++){
        const line=lines[i],route=/^\s*[!#]/.test(line);
        const number=document.createElement('span');
        number.className='lineNumber';number.textContent=String(i+1).padStart(3,' ')+'  ';pre.append(number);
        for(const word of line.split(/(\s+)/)){
          if(!word)continue;
          const key=word.toLowerCase().split('=')[0],item=map.get(key);
          if(!item&&(!route||/^\s|^[!#]/.test(word))){pre.append(word);continue}
          const part=document.createElement('span');part.textContent=word;
          if(item){part.title=item.description;part.className=word.startsWith('%')?'directive':'keyword'}
          else if(key.includes('/')&&key.split('/').every(k=>map.has(k))){
            part.className='keyword';part.title=key.split('/').map(k=>map.get(k).description).join(' · ');
          }else{
            part.title=t('Review keyword on line ','キーワードを確認 · ')+(i+1);
            part.className='unknownKeyword';
          }
          pre.append(part);
        }
        pre.append('\n');
      }
      if(raw.length>30000)pre.append('…');
    }
    function compare(){
      if(!$('Review').open)return;
      const body=$('Diff'),a=box.value,b=$('Proposal').value;
      body.replaceChildren();$('Apply').disabled=!b||a===b;
      if(a===b){body.textContent=t('No changes','変更なし');return}
      const chunks=diff(a,b);
      if(!chunks||chunks.length>3000){
        body.textContent=t('Large change. Compare both text areas manually.','変更量が多いため、両方のテキスト欄を確認してください。');
        return;
      }
      for(const [kind,text] of chunks){
        if(kind==='same'){body.append(text);continue}
        const part=document.createElement(kind==='add'?'ins':'del');
        part.textContent=text;
        body.append(part);
      }
    }
    function unmark(){ranges.length=0;$('Marks').textContent='';$('Patch').disabled=true}
    function mark(){
      const a=box.selectionStart,b=box.selectionEnd;
      if(ranges.some(([p,q])=>a===p&&b===q))return;
      if(ranges.length>=128)return status('128');
      ranges.push([a,b]);
      const head=box.value.slice(0,a).split('\n');
      $('Marks').textContent+=(ranges.length>1?'   ·   ':'')+head.length+':'+(head.at(-1).length+1)+(b===a?' ▏':'  «'+box.value.slice(a,Math.min(a+30,b))+'»');
      $('Multi').open=true;$('Patch').disabled=false;
    }
    function refresh(){
      unmark();
      clearTimeout(timer);$('Choices').replaceChildren();
      timer=setTimeout(()=>{if(box.isConnected){syntax();compare()}},100);
    }
    function propose(s,automatic=false){
      if(automatic&&$('Review').open&&$('Proposal').value!==autoProposal&&$('Proposal').value)return;
      autoProposal=automatic?s:null;$('Proposal').value=s;$('Review').open=true;compare();
    }
    function change(text){
      if(text.length>1048576)throw Error('1 MiB');
      if(text===box.value)return;
      remember(box.value);box.value=text;
      box.dispatchEvent(new Event('input',{bubbles:true}));
    }
    function update(next){
      const type=mode();
      if(type!==engine){
        saved.set(engine,{base,text:box.value});
        const prior=saved.get(type);
        engine=type;base=prior?.base??null;box.value=prior?.text??'';
        $('Review').open=false;
      }
      generated=next;
      if(base===null){base=next;if(!box.value)box.value=next}
      const r=merge(base,box.value,next);
      pending=!r.ok;
      if(r.ok){
        if(box.value!==r.text){remember(box.value);box.value=r.text}
        base=next;
        status(box.value===next?'':t('Manual edits retained. Check the merged input before export.','手書き部分を維持しました。保存前に統合内容を確認してください。'));
      }else{
        status(t('Conflicting edits. Your text is intact. Review the proposed form output.','編集が競合しています。原文を保持しました。フォームの生成案を確認してください。'));
        propose(next,true);
      }
      refresh();
    }
    function invalid(message){
      generated=null;
      status(t('Form incomplete. Your text is retained. ','フォームの入力を確認してください。原文は保持しています。')+message);
    }
    function find(){
      const q=$('Find').value;
      if(!q)return;
      let i=box.value.indexOf(q,box.selectionEnd);
      if(i<0)i=box.value.indexOf(q);
      if(i<0)return status(t('No match','一致なし'));
      box.focus();box.setSelectionRange(i,i+q.length);
    }
    function complete(){
      const raw=box.value,i=box.selectionStart,j=box.selectionEnd;
      const prefix=raw.slice(0,i).match(/[^\s!#]*$/)?.[0]||'';
      const words=[...map.values()].filter(x=>x.word.toLowerCase().startsWith(prefix.toLowerCase())).slice(0,16);
      $('Choices').replaceChildren();
      if(!words.length)return status(t('No matching keyword','該当する候補なし'));
      for(const {word,description} of words){
        const el=document.createElement('button');el.type='button';el.className='chip';el.textContent=word;el.title=description;
        el.onclick=()=>{
          if(raw!==box.value)return;
          const p=i-prefix.length;
          change(raw.slice(0,p)+word+raw.slice(j));
          box.focus();box.setSelectionRange(p+word.length,p+word.length);
        };
        $('Choices').append(el);
      }
    }
    function indent(n){
      const a=box.selectionStart,b=box.selectionEnd;
      const p=box.value.lastIndexOf('\n',a-1)+1;
      let q=box.value.indexOf('\n',Math.max(a,b-1));if(q<0)q=box.value.length;
      const lines=box.value.slice(p,q).replace(n>0?/^(?=.)/gm:/^(?: {1,2}|\t)/gm,n>0?'  ':'');
      change(box.value.slice(0,p)+lines+box.value.slice(q));
      box.focus();box.setSelectionRange(p,p+lines.length);
    }
    if(native){
      command('Generated',()=>{if(generated!=null)propose(generated,true)});
      command('Sync',()=>{
        const {fields,pending:extra}=wizard(box.value,mode());
        for(const [key,v] of Object.entries(fields))document.getElementById(key).value=v;
        const next=generate();
        generated=base=next;pending=false;
        status(t('Form updated. Text retained. Review all advanced settings. ','フォームへ反映しました。原文を保持しています。詳細設定も確認してください。')+extra.join(' '));
        globalThis.captureConditions?.();
      });
    }
    command('Complete',complete);
    command('Next',find);
    command('One',()=>{
      const q=$('Find').value,p=box.selectionStart;
      if(!q||box.value.slice(p,box.selectionEnd)!==q)return find();
      change(box.value.slice(0,p)+$('Replace').value+box.value.slice(box.selectionEnd));
      box.setSelectionRange(p+$('Replace').value.length,p+$('Replace').value.length);find();
    });
    command('All',()=>{
      const q=$('Find').value,v=$('Replace').value;
      if(!q)return;
      const count=box.value.split(q).length-1;
      if(box.value.length+count*(v.length-q.length)>1048576)throw Error('1 MiB');
      change(box.value.replaceAll(q,()=>v));status(count+t(' replacements',' 件置換しました'));
    });
    command('Indent',()=>indent(1));command('Dedent',()=>indent(-1));
    command('Fill',()=>propose(fillVariables(box.value,JSON.parse($('Vars').value))));
    command('Compare',()=>propose(generated??history.at(-1)??box.value,true));
    command('History',()=>propose(history.at(-1)??box.value));
    command('File',()=>$('Open').click());
    $('Open').onchange=async e=>{
      const file=e.target.files[0];e.target.value='';if(!file)return;
      try{
        if(file.size>1048576)throw Error('1 MiB');
        const text=new TextDecoder('utf-8',{fatal:true}).decode(await file.arrayBuffer());
        if(box.isConnected)propose(text);
      }catch(err){status(err.message)}
    };
    command('Apply',()=>{
      if(!$('Proposal').value)return;
      change($('Proposal').value);
      if(generated!=null)base=generated;
      pending=false;$('Review').open=false;status(t('Applied. Previous text saved in this dialog.','反映しました。直前の原文をこの画面で保管しています。'));
    });
    command('Keep',()=>{
      if(generated!=null)base=generated;
      pending=false;$('Review').open=false;status(t('Using your text. Form settings may differ.','原文を使用します。フォームと異なる項目があります。'));
    });
    command('Revert',()=>{
      if(!history.length)return;
      box.value=history.pop();box.dispatchEvent(new Event('input',{bubbles:true}));
      $('Revert').disabled=!history.length;
    });
    command('Mark',mark);command('Unmark',unmark);command('Patch',()=>propose(multi(box.value,ranges,$('Multiple').value)));
    unmark();
    $('Proposal').oninput=()=>{clearTimeout(timer);timer=setTimeout(compare,100)};
    $('Review').ontoggle=compare;$('Syntax').ontoggle=syntax;
    box.addEventListener('keydown',e=>{
      if(e.isComposing)return;
      if((e.ctrlKey||e.metaKey)&&e.code==='Space'){e.preventDefault();complete()}
      if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==='f'){
        e.preventDefault();$('Tools').open=true;$('Find').value=box.value.slice(box.selectionStart,box.selectionEnd);$('Find').focus();
      }
    });
    box.addEventListener('click',e=>{if(e.altKey)mark()});
    box.addEventListener('input',()=>{
      refresh();
      if(!pending)status(native&&box.value!==base?t('Manual text · export only','手動編集 · 書き出し専用'):'');
    });
    $('Revert').disabled=true;
    return {update,invalid,refresh,reset:()=>{history.length=0;$('Revert').disabled=true;$('Review').open=false;refresh()}};
  }
  globalThis.InputEdit=Object.freeze({merge,diff,dependencies,fillVariables,multi,wizard,attach});
})();
