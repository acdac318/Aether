// Declarative Aether packages. Importing never installs or evaluates JS.
// A package compiles into the same three-field methods as the built-in editor.
;(() => {
  'use strict';
  const FORMAT = 'aether.extension.v1';
  const MAX_BYTES = 256*1024;
  const LIMIT = '拡張ファイルの上限は 256 KiB です。';
  const URL_ERROR = 'GitHub の公開リポジトリ、または JSON・XYZ のファイル URL を HTTPS で指定してください。';
  const originals = new WeakMap();
  const encoder = new TextEncoder();
  const record = obj => obj && typeof obj==='object' && !Array.isArray(obj);
  const check = (ok,message) => { if (!ok) throw Error(message); };
  const printable = value => !/[\x00-\x1f\x7f-\x9f\u202a-\u202e\u2066-\u2069]/u.test(value);
  function label(value,limit,field) {
    check(typeof value==='string' && value.trim() && value.length<=limit && printable(value),
      field+' は 1〜'+limit+' 文字のテキストにしてください。');
    return value.trim();
  }
  function shape(obj,names,field) {
    check(record(obj) && Object.keys(obj).every(k=>names.includes(k)),field+' に未対応の項目が含まれています。');
  }
  function stringPath(parts) {
    return parts.map(x=>encodeURIComponent(x)).join('/');
  }

  // Rebuild the URL from validated components. Never follow a response link
  // or a server redirect. Repository roots use GitHub's default branch.
  // https://docs.github.com/en/rest/repos/contents#get-repository-content
  function github(input) {
    const text=input.trim();
    check(text.length<=2048 && /^https:\/\/(?:github\.com|raw\.githubusercontent\.com)\//i.test(text) &&
      !/[\\\x00-\x1f\x7f]/.test(text),URL_ERROR);
    let url,parts;
    try {
      url=new URL(text);
      // Look at the original path before URL normalization can hide dot segments.
      parts=text.split(/[?#]/)[0].split('/').slice(3);
      if (parts.at(-1)==='') parts.pop();
      parts=parts.map(x=>decodeURIComponent(x));
    } catch { throw Error(URL_ERROR); }
    check((!url.search || /^\?raw=(?:1|true)$/.test(url.search)) &&
      !url.username && !url.password && !url.port &&
      parts.every(x=>x && x!=='.' && x!=='..' && printable(x) && !/[\\/%#?]/.test(x)),URL_ERROR);
    const [owner,repo,...tail]=parts;
    check(owner && repo && /^[A-Za-z0-9_-]{1,100}$/.test(owner) && /^[A-Za-z0-9_.-]{1,100}$/.test(repo),URL_ERROR);
    if (url.hostname==='github.com' && !tail.length) {
      const name=repo.replace(/\.git$/i,'');
      check(name && name!=='.' && name!=='..',URL_ERROR);
      const base=owner+'/'+name;
      return {source:'https://github.com/'+base,filename:'aether.json',root:true,
        url:'https://api.github.com/repos/'+base+'/contents/aether.json'};
    }
    if (url.hostname==='github.com') {
      const action=tail.shift();
      check(['blob','raw','tree'].includes(action) && tail.length,URL_ERROR);
      if (action==='tree') tail.push('aether.json');
    }
    check(tail.length>=2 && /\.(?:json|xyz)$/i.test(tail.at(-1)),URL_ERROR);
    const raw='https://raw.githubusercontent.com/'+stringPath([owner,repo,...tail]);
    return {source:raw,url:raw,filename:tail.at(-1),root:false};
  }

  async function download(target,signal,cap=MAX_BYTES) {
    const controller=new AbortController();
    function cancel(){controller.abort();}
    if (signal?.aborted) throw Error('読み込みを中止しました。');
    signal?.addEventListener('abort',cancel,{once:true});
    const timer=setTimeout(cancel,15000);
    try {
      const response=await fetch(target.url,{method:'GET',mode:'cors',credentials:'omit',referrerPolicy:'no-referrer',
        redirect:'error',cache:'no-store',signal:controller.signal,
        headers:{Accept:target.root?'application/vnd.github.raw+json':'text/plain, application/json'}});
      check(!response.redirected,'転送されたファイルを取得できません。直接の URL を指定してください。');
      if (response.status===404) throw Error(target.root?'既定ブランチの直下に aether.json が見つかりません。公開 JSON または XYZ のリンクでも開けます。':'指定した公開ファイルが見つかりません。');
      check(response.ok,'GitHub から取得できませんでした（HTTP '+response.status+'）。公開範囲や API の利用制限を確認してください。');
      check(Number(response.headers.get('content-length') || 0)<=cap,cap===MAX_BYTES?LIMIT:'Adapter exceeds approved limit');
      check(response.body?.getReader,'ファイルが空です。');
      const reader=response.body.getReader(),chunks=[];
      let size=0;
      while (true) {
        const {value,done}=await reader.read();
        if (done) break;
        size+=value.byteLength;
        check(size<=cap,cap===MAX_BYTES?LIMIT:'Adapter exceeds approved limit');
        chunks.push(value);
      }
      const bytes=new Uint8Array(size);
      let p=0;
      for (const chunk of chunks) {bytes.set(chunk,p);p+=chunk.byteLength;}
      return bytes;
    } catch (e) {
      if (signal?.aborted) throw Error('読み込みを中止しました。');
      if (controller.signal.aborted) throw Error('GitHub の応答が 15 秒以内に完了しませんでした。');
      if (e instanceof TypeError) throw Error('GitHub に接続できませんでした。ネットワークを確認するかローカルの JSON・XYZ を使ってください。');
      throw e;
    } finally {
      clearTimeout(timer);
      signal?.removeEventListener('abort',cancel);
      controller.abort();
    }
  }

  function config(defaults={},overrides={}) {
    check(record(defaults) && Object.keys(defaults).length<=24,'parameters は 24 項目以内のオブジェクトにしてください。');
    shape(overrides,Object.keys(defaults),'パラメーターの指定');
    const parameters={},parameterInfo=[];
    for (const [id,raw] of Object.entries(defaults)) {
      check(/^[a-zA-Z][a-zA-Z0-9_]{0,31}$/.test(id) && !Object.hasOwn(Object.prototype,id),
        'パラメーター名は英字で始まる半角英数字と _ の 32 文字以内です。');
      const def=typeof raw==='number'?{default:raw}:raw;
      shape(def,['default','min','max','label'],'パラメーター');
      const min=def.min===undefined?-Number.MAX_VALUE:def.min;
      const max=def.max===undefined?Number.MAX_VALUE:def.max;
      const value=Object.hasOwn(overrides,id)?overrides[id]:def.default;
      check([min,max,def.default,value].every(Number.isFinite) &&
        min<=def.default && def.default<=max && min<=value && value<=max,
        id+' の値または範囲を確認してください。');
      parameters[id]=value;
      parameterInfo.push({id,...def,label:label(def.label??id,48,'パラメーター表示名'),value});
    }
    return {parameters,parameterInfo};
  }
  function expand(expression,parameters) {
    check(typeof expression==='string' && expression.trim() && expression.length<=360,'式は 1〜360 文字で指定してください。');
    const result=expression.replace(/\$([a-zA-Z][a-zA-Z0-9_]*)/g,(_,id)=>{
      check(Object.hasOwn(parameters,id),'未定義のパラメーターがあります。 '+id);
      return '('+String(parameters[id])+')';
    });
    // Validate every summand independently so malformed parentheses cannot
    // change the scope of a selector or an adjacent term.
    Methods.validate({name:'term',type:'pairs',expression:result});
    return result;
  }
  function summand(term,parameters) {
    shape(term,['expression','pair'],'terms');
    const f='('+expand(term.expression,parameters)+')';
    if (term.pair===undefined) return f;
    check(Array.isArray(term.pair) && term.pair.length===2 &&
      term.pair.every(el=>Molecule.elements.indexOf(el)>0),'pair に二つの元素記号（H〜Ar）を指定してください。');
    const [a,b]=term.pair.map(el=>Molecule.elements.indexOf(el)).sort((x,y)=>x-y);
    // Both atomic numbers are integers in increasing order. The expression
    // max(0,1-d²) gives exactly 1 at the selected pair and 0 elsewhere.
    const t='1-(Zi-'+a+')^2-(Zj-'+b+')^2';
    return '(('+t+'+abs('+t+'))/2)*'+f;
  }
  function method(item,parameters) {
    shape(item,['name','type','expression','terms'],'手法');
    const name=label(item.name,48,'手法名');
    check((item.terms===undefined)!==(item.expression===undefined),'expression または terms のどちらか一つが必要です。');
    let expression;
    if (item.terms!==undefined) {
      check(Array.isArray(item.terms) && item.terms.length>=1 && item.terms.length<=12,'terms は 1〜12 項目で指定してください。');
      expression=item.terms.map(t=>summand(t,parameters)).join('+');
    } else expression=expand(item.expression,parameters);
    check(expression.length<=360,name+' は展開後の式が 360 文字を超えています。');
    return Methods.validate({name,type:item.type,expression});
  }
  function molecule(entry,filename) {
    shape(entry,['xyz','name','charge'],'構造');
    const charge=entry.charge===undefined?0:entry.charge;
    check(Number.isInteger(charge) && Math.abs(charge)<=99,'構造の電荷は −99〜99 の整数で指定してください。');
    check(typeof entry.xyz==='string' && entry.xyz.length<=MAX_BYTES,'xyz に座標テキストを指定してください。');
    const parsed=Molecule.parseXYZ(entry.xyz);
    const fallback=parsed.name || (filename||'').replace(/\.xyz$/i,'') || Molecule.formula(parsed.atoms);
    return {name:label(entry.name??fallback.slice(0,64),64,'分子名'),atoms:parsed.atoms,charge};
  }
  function unique(entries) {
    return new Set(entries.map(e=>e.name.toLowerCase())).size===entries.length;
  }
  function build(data,overrides) {
    const {manifest:m,source,sha256,filename}=data;
    shape(m,['format','name','description','version','parameters','methods','molecules','workflows'],'パッケージ');
    check(m.format===undefined || m.format===FORMAT,'このバージョンの拡張形式には対応していません。');
    const packs=m.workflows??[];
    check(Array.isArray(packs)&&packs.length<=16,'ワークフローは 16 件までです。');
    const workflows=packs.map(pack=>{
      shape(pack,['name','steps'],'ワークフロー');
      check(Array.isArray(pack.steps)&&pack.steps.length>0&&pack.steps.length<=12,'条件は 1〜12 件です。');
      return {name:label(pack.name,64,'ワークフロー名'),steps:pack.steps.map(item=>{
        shape(item,['method','basisSet','frozenCore'],'計算条件');
        const {method,basisSet='sto-3g',frozenCore=false}=item;
        check(['rhf','uhf','mp2','scs-mp2'].includes(method)&&['sto-3g','3-21g','6-31g'].includes(basisSet)&&typeof frozenCore==='boolean'&&(!frozenCore||method.endsWith('mp2')),'対応する内蔵手法、基底、内殻設定を指定してください。');
        return {method,basisSet,frozenCore};
      })};
    });
    check(unique(workflows),'同名のワークフローがあります。');
    const rawMethods=m.methods===undefined?[]:m.methods;
    const rawMolecules=m.molecules===undefined?[]:m.molecules;
    check(Array.isArray(rawMethods) && rawMethods.length<=32 && Array.isArray(rawMolecules) &&
      rawMolecules.length<=16 && rawMethods.length+rawMolecules.length+workflows.length>0,
      '手法は最大 32 件、構造は最大 16 件です。手法・構造・ワークフローのいずれかが必要です。');
    const {parameters,parameterInfo}=config(m.parameters,overrides);
    const methods=rawMethods.map(x=>method(x,parameters));
    const molecules=rawMolecules.map(x=>molecule(x,filename));
    check(unique(methods)&&unique(molecules),'パッケージ内の手法名または分子名が重複しています。');
    const result={name:label(m.name??methods[0]?.name??molecules[0]?.name??workflows[0].name,80,'拡張名'),
      description:m.description===undefined?'':label(m.description,400,'説明'),
      version:m.version===undefined?'':label(m.version,32,'バージョン'),
      methods,molecules,workflows,parameters,parameterInfo,source,sha256};
    originals.set(result,data);
    return result;
  }
  function configure(loaded,overrides={}) {
    const data=originals.get(loaded);
    check(data && record(overrides),'拡張を読み込んでから値を指定してください。');
    return build(data,{...loaded.parameters,...overrides});
  }
  async function read(input, options={}) {
    let source='local',filename=options.filename||'',bytes;
    // Pasting a URL is a deliberate network action. File contents cannot
    // cause another fetch even if they consist of a valid GitHub URL.
    if (!filename && typeof input==='string' && /^\s*[a-z][\w+.-]*:\/\//i.test(input)) {
      const target=github(input);
      source=target.source; filename=target.filename;
      bytes=await download(target,options.signal);
    } else if (input instanceof Uint8Array) bytes=input.slice();
    else {
      check(typeof input==='string'||record(input)||Array.isArray(input),'JSON・XYZ または GitHub の URL を指定してください。');
      bytes=encoder.encode(typeof input==='string'?input:JSON.stringify(input));
    }
    check(bytes.length>0,'ファイルが空です。');
    check(bytes.length<=MAX_BYTES,LIMIT);
    check(globalThis.crypto?.subtle,'SHA-256 が利用できません。HTTPS、localhost またはローカル版で開いてください。');
    const digest=await globalThis.crypto.subtle.digest('SHA-256',bytes);
    const sha256=Array.from(new Uint8Array(digest),n=>n.toString(16).padStart(2,'0')).join('');
    if (options.sha256!==undefined) check(typeof options.sha256==='string' &&
      sha256===options.sha256.toLowerCase(),'SHA-256 が一致しません。配布元とファイルの版を確認してください。');
    check(!options.signal?.aborted,'読み込みを中止しました。');
    let text;
    try {text=new TextDecoder('utf-8',{fatal:true}).decode(bytes).trim();}
    catch {throw Error('UTF-8 の JSON または XYZ を指定してください。');}
    return {text,filename,source,sha256,bytes};
  }
  async function licenseFile(source,signal){
    const file=github(source);
    check(file.filename==='aether.json','Expected aether.json');
    return download({...file,url:file.url.slice(0,-11)+'LICENSE'},signal);
  }
  async function adapter(source,signal,cap){
    const file=github(source);
    check(file.filename==='aether.json','Use aether.json next to adapter.py');
    return download({...file,url:file.url.slice(0,-11)+'adapter.py'},signal,cap);
  }
  async function load(input, options={}) {
    const {text,filename,source,sha256}=await read(input,options);
    let manifest;
    if (/\.xyz$/i.test(filename) || (!/\.json$/i.test(filename) && !/^[\[{]/.test(text))) {
      manifest={molecules:[{xyz:text}]};
    } else {
      try {manifest=JSON.parse(text);}
      catch {throw Error('JSON を解析できません。ファイル形式を確認してください。');}
      if (Array.isArray(manifest)) manifest={methods:manifest};
      else if (record(manifest) && Object.hasOwn(manifest,'type')) manifest={methods:[manifest]};
    }
    return build({manifest,source,sha256,filename},options.parameters);
  }
  globalThis.Extensions=Object.freeze({read,adapter,licenseFile,load,configure,format:FORMAT,maxBytes:MAX_BYTES});
})();
