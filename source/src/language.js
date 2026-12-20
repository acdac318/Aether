'use strict';
// Keep calculations, labels supplied by researchers and external files in their original form.
(()=>{
  const codes='en ja zh-Hans zh-Hant ko fr de es pt it ru ar hi id aa ab ae af ak am an as av ay az ba be bg bh bi bm bn bo br bs ca ce ch co cr cs cu cv cy da dv dz ee el eo et eu fa ff fi fj fo fy ga gd gl gn gu gv ha he ho hr ht hu hy hz ia ie ig ii ik io is iu jv ka kg ki kj kk kl km kn kr ks ku kv kw ky la lb lg li ln lo lt lu lv mg mh mi mk ml mn mr ms mt my na nb nd ne ng nl nn no nr nv ny oc oj om or os pa pi pl ps qu rm rn ro rw sa sc sd se sg si sk sl sm sn so sq sr ss st su sv sw ta te tg th ti tk tl tn to tr ts tt tw ty ug uk ur uz ve vi vo wa wo xh yi yo za zu fil yue ceb haw'.split(' ');
  const packs='aether.languages';
  let lang='en',extra={},translator=null,epoch=0;
  function code(x){return Intl.getCanonicalLocales(x)[0]||'en'}
  try{extra=JSON.parse(localStorage.getItem(packs)||'{}')||{}}catch{}
  let tutorialLanguage=location.hash.startsWith('#tutorial=')&&new URLSearchParams(location.hash.slice(1)).get('lang');
  const locales=['en','ja',...Object.keys(translations.other),...Object.keys(extra)];
  lang=AetherLocale.select(locales,{requested:tutorialLanguage,manual:[...codes,...Object.keys(extra)]});
  const raw=new WeakMap(),attributes=new WeakMap(),pending=new Map();
  const japanese=/[ぁ-ゟ゠-ヿ一-鿿、。々「」]+/gu;
  const dict=translations.en;
  const override={'（':'(','）':')','　':' ','＋':'+','／':'/','：':': ','～':'–','〜':'–','、':', ','。':'. ','「':'“','」':'”'};
  function english(v){
    if(Object.hasOwn(dict,v))return dict[v];
    const sub=v.replace(japanese,(s,i)=>{
      const translated=dict[s]??override[s]??s;
      return (i&&/[\w%)]/.test(v[i-1])?' ':'')+translated+(/^[a-zA-Z0-9]/.test(v.slice(i+s.length))?' ':'');
    });
    return sub.replace(/[（）　＋／：～〜、。「」]/g,x=>override[x]).replaceAll(' ·  · ',' · ').replace(/\s{2,}/g,' ').trim();
  }
  const base=()=>lang.split('-')[0];
  let local={};
  const known=new Set([...Object.values(dict),...Object.keys(translations.other.fr||{})]);
  const name=c=>{try{return new Intl.DisplayNames([c,'en'],{type:'language'}).of(c)}catch{return c}};
  const languageData={
    'Workspace':'ワークスペース','Structure':'構造','Calculate':'計算','Results':'結果','Workflows':'ワークフロー','Extensions':'拡張機能',
    'Research':'研究','New from formula…':'化学式・構造式から作成…','Coordinate sheet…':'座標シート…','Materials & interfaces…':'材料・界面…','Protein viewer…':'タンパク質…','Formula':'化学式','Sheet':'座標表','Run from chat…':'チャットから実行…','Citation…':'引用情報…','SCF & symmetry…':'SCF と対称性…','Clear pending…':'未完了分を削除…','Connect…':'接続方法…','Planning only':'実行せずに条件を作成','Plan resources…':'リソースと実行条件を決める…','Planning estimate. Confirm CPU, RAM and storage on the target computer.':'概算です。実行先のコア数、メモリと空き容量を確認してください。','Save the setup and open the file in the connected window to run the job.':'条件を保存し、接続後の画面で開いてから実行してください。',
    'Language':'言語','Apply language':'言語を変更','Language pack':'言語パック','Load language pack':'言語パックを開く','Save template':'テンプレートを保存','Language code':'言語コード',
    'Use browser translation':'ブラウザの翻訳を使う','Setting':'設定','Show tools':'ツールを開く','Resize tools':'ツールのサイズを調整','Collapse tools':'ツールをたたむ','Drag to resize · Double-click to reset':'ドラッグでサイズ調整 · ダブルクリックで元に戻す','Settings':'環境設定','Save setup':'条件を保存',
    'Calculation':'計算条件','Unit cell':'単位格子','Cutoff · 4 points':'カットオフ · 4 点','Single input':'単一入力','Sweep':'収束テスト','Relax ions':'構造最適化','SCF iterations':'SCF 反復上限','Cubic box':'立方セル','Use loaded lattice':'読込済みの格子','Occupations':'占有数','Box edge (Å)':'セルの辺（Å）','Mixing':'混合係数','SCF threshold (Ry)':'SCF しきい値（Ry）','Fixed':'固定','Read UPF recommendations':'UPF の推奨値を読み込む','Save first input':'最初の入力を保存','Save plan · .aether':'計算条件を保存 · .aether',
    'Offline interface':'オフライン表示','English fallback for missing labels.':'未翻訳部分は英語で表示します。'
  };
  const skip='script,style,code,pre,textarea,#name,#projectName,#answer,#diagText,#jobsText,font,.translated-ltr font,.translated-rtl font,[translate=no]:not(html),[data-user-text]';
  function translate(v,node){
    const label=v.trim();if(!label||!/[ぁ-鿿a-zA-Z]/u.test(label))return v;
    if(label===state.m?.name||label===store.title&&store.title!=='マイプロジェクト'||label===store.draft?.name)return v;
    if(lang==='ja')return languageData[label]??v;
    const en=english(label),loc=local;
    let str=Object.hasOwn(loc,en)?loc[en]:en;
    if(str===en&&lang!=='en'){
      // Keep computed values and units intact, including messages such as "Engine · CPU".
      const parts=en.split(/(\s+·\s+|\s+—\s+|\n)/);
      if(parts.length>1)str=parts.map(p=>Object.hasOwn(loc,p)?loc[p]:p).join('');
    }
    if(lang!=='en'&&translator&&str===en&&known.has(en)&&en.length>2){
      const event=epoch;
      if(!pending.has(en))pending.set(en,translator.translate(en).catch(()=>en));
      pending.get(en).then(t=>{
        if(node&&node.isConnected&&event===epoch&&t!==en&&raw.get(node)?.source===v){
          raw.get(node).last=t;node.nodeValue=t;
        }
      });
    }
    return v.slice(0,v.indexOf(label))+str+v.slice(v.indexOf(label)+label.length);
  }
  function renderText(n,force){
    if(!n.parentElement||n.parentElement.closest(skip))return;
    const old=raw.get(n);
    if(!force&&old&&old.last===n.nodeValue)return;
    const source=old&&old.last===n.nodeValue?old.source:n.nodeValue;
    const last=translate(source,n);raw.set(n,{source,last});
    if(last!==n.nodeValue)n.nodeValue=last;
  }
  function walk(n,force=false){
    if(n.nodeType===3){renderText(n,force);return}
    if(n.nodeType!==1||n.matches('script,style,[translate=no]'))return;
    const prev=attributes.get(n)||{};
    for(const k of ['title','aria-label','placeholder'])if(n.hasAttribute(k)){
      const v=n.getAttribute(k),src=prev[k]?.last===v?prev[k].source:v,txt=translate(src);
      prev[k]={source:src,last:txt};if(v!==txt)n.setAttribute(k,txt);
      attributes.set(n,prev);
    }
    for(const child of n.childNodes)walk(child,force);
  }
  function apply(){
    globalThis.interfaceLanguage=lang;
    local={...translations.other[base()],...translations.other[lang],...extra[lang]};
    document.documentElement.lang=lang;
    document.documentElement.dir=/^(ar|he|fa|ur|ps|sd|ug|yi|dv|ku|ks)(-|$)/.test(lang)?'rtl':'ltr';
    document.title='Aether — '+translate('量子化学ワークスペース');
    $('#langShortcut').textContent=lang.toUpperCase();
    AetherTheme.bind($('#themeToggle'),lang,chooseAppearance);
    if(store.title==='マイプロジェクト')$('#projectName').textContent=translate('マイプロジェクト');
    globalThis.Workbench?.translate();
    walk(document.body,true);
    globalThis.updateWorkspaceHome();
  }
  function install(c,t=null){
    lang=code(c);epoch++;pending.clear();translator?.destroy?.();translator=t;
    if(!tutorialLanguage)AetherLocale.choose(lang);
    apply();close();
    notify(lang==='ja'?'言語を変更しました。':name(lang)+(lang!=='en'&&!translator?' · English fallback for missing labels.':''));
  }
  // Never fight a browser translator over the same DOM nodes. Detach while writing
  // translations and bound repeat edits to a single node within a short burst.
  const churn=new WeakMap();
  const watch=()=>observer.observe(document.body,{subtree:true,childList:true,characterData:true,attributes:true,attributeFilter:['aria-label','placeholder','title']});
  const observer=new MutationObserver(records=>{
    const nodes=new Set(),now=performance.now();
    for(const r of records){
      const target=r.target;
      const previous=churn.get(target);
      const n=previous&&now-previous.at<100?previous.hits+1:1;
      churn.set(target,{at:now,hits:n});
      if(n>8&&r.type!=='childList')continue;
      if(r.type==='childList'){
        for(const child of r.addedNodes)if(n<=8||child.nodeType!==3)nodes.add(child);
      }else nodes.add(target);
    }
    observer.disconnect();
    try{for(const n of nodes)if(n.isConnected&&!nodes.has(n.parentElement))walk(n)}
    finally{watch()}
  });
  globalThis.startLanguage=()=>{apply();watch()};
  if(location.hash.startsWith('#tutorial='))globalThis.setTutorialLanguage=c=>{
    const next=code(({'zh':'zh-Hans','zh-TW':'zh-Hant'})[c]||c);
    if(!codes.includes(next))return;
    tutorialLanguage=c;lang=next;epoch++;pending.clear();translator?.destroy?.();translator=null;
    const params=new URLSearchParams(location.hash.slice(1));params.set('lang',c);
    try{history.replaceState(history.state,'','#'+params.toString())}catch{}
    apply();
  };
  globalThis.localLabel=v=>translate(v);
  globalThis.applyLabLanguage=(locale,labels)=>{
    const lang=code(locale);
    if(lang==='ja'||lang==='en')throw Error('Choose a separate locale for a custom language pack.');
    extra={...extra,[lang]:{...labels}};
    install(lang);
  };
  actions.languages=()=>{
    const labels=[...new Set([lang,...codes,...Object.keys(extra)])].map(c=>'<option lang="'+esc(c)+'" value="'+esc(c)+'">'+esc(name(c))+'　'+esc(c)+'</option>').join('');
    show('Language','', '<label>Language<select id="languageChoice" translate="no">'+labels+'</select></label>'+
      '<div id="languageInfo" class="note"></div>'+primary('applyLanguage','Apply language')+
      '<details><summary>Language pack</summary><div class="toolStack">'+field('Language code','languageTag',lang,'text','maxlength="48"')+
      bar(btn('translateDevice','Use browser translation')+btn('languageTemplate','Save template'))+
      '<label>Load language pack<input id="languageImport" type="file" accept=".json"></label></div></details>');
    const pick=$('#languageChoice'),tag=$('#languageTag');
    const info=()=>{
      let c;try{c=code(tag.value.trim())}catch{$('#languageInfo').textContent='Check the BCP 47 language code.';return}
      const available=extra[c]||translations.other[c]||translations.other[c.split('-')[0]];
      $('#languageInfo').textContent=c==='ja'||c==='en'?'Offline interface':(available?'Offline labels available. ':'Language pack or browser translation required. ')+'English fallback for missing labels.';
      $('[data-action="translateDevice"]').disabled=!globalThis.Translator||['ja','en'].includes(c);
    };
    pick.value=lang;pick.onchange=()=>{tag.value=pick.value;info()};tag.oninput=info;info();
    AetherPicker.attach(pick);
    $('#languageImport').onchange=async e=>{
      try{
        const file=e.target.files[0];if(!file||file.size>1500000)throw Error('Use a language pack smaller than 1.5 MB.');
        const obj=JSON.parse(await file.text()),c=code(obj.locale);
        if(!obj.messages||typeof obj.messages!=='object'||!Object.values(obj.messages).every(t=>typeof t==='string'&&t.length<4096))throw Error('Invalid language pack.');
        const next={...extra,[c]:obj.messages};localStorage.setItem(packs,JSON.stringify(next));extra=next;install(c);
      }catch(error){notify(error.message)}
    };
  };
  actions.applyLanguage=()=>install($('#languageTag').value.trim());
  actions.languageTemplate=()=>{
    const c=code($('#languageTag').value.trim());
    const vals=[...new Set([...Object.values(dict),...Object.keys(languageData)])].filter(Boolean);
    const messages=Object.fromEntries(vals.map(v=>[v,extra[c]?.[v]||translations.other[c]?.[v]||v]));
    download('aether-'+c+'.json',JSON.stringify({locale:c,messages},null,2),'application/json');
  };
  let translationRequest;
  panel.addEventListener('close',()=>translationRequest?.abort());
  actions.translateDevice=async button=>{
    const targetLanguage=code($('#languageTag').value.trim()),config={sourceLanguage:'en',targetLanguage};
    if(!globalThis.Translator||await Translator.availability(config)==='unavailable')throw Error('This language pair is unavailable. Import a language pack.');
    if(!button?.isConnected)return;
    translationRequest?.abort();
    const ctl=translationRequest=new AbortController();
    button.disabled=true;const timer=setTimeout(()=>ctl.abort(),90000);
    try{
      const device=await Translator.create({...config,signal:ctl.signal,monitor:m=>m.addEventListener('downloadprogress',e=>{if(!ctl.signal.aborted)notify(Math.round(e.loaded*100)+'%')})});
      if(!button.isConnected||!panel.open||ctl.signal.aborted){device.destroy?.();return}
      install(targetLanguage,device);
    }catch(e){if(button.isConnected&&panel.open)notify(ctl.signal.aborted?'Translation cancelled.':e.message)}
    finally{clearTimeout(timer);if(ctl===translationRequest)translationRequest=null;button.disabled=false}
  };
})();
