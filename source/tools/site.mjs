// Offline Home and guides. Only the hosted builds may use an optional visitor endpoint.
import {readFileSync,writeFileSync,mkdirSync,existsSync} from 'node:fs';
import {Script} from 'node:vm';
import {fileURLToPath} from 'node:url';
import {googleSans} from './typography.mjs';
import {publicVisitorCSS,publicVisitorJS,publicVisitorMarkup} from './public-visitors.mjs';
import {orbitalScan} from './orbital-motion.mjs';
import {languages,messages} from './site-locales.mjs';
import {discoverPages} from './discover-search.mjs';
import {startNotebook} from './start-notebook.mjs';
import {humanGuide,humanCSS,waterModes} from './human-guide.mjs';
import {humanRing} from './human-ring.mjs';
import {walkthrough} from './ai-walkthrough.mjs';
import {openProblems} from './open-problems.mjs';
import packageIndex from './package_index.cjs';
import nativeDB from '../bridge/reference-db.cjs';
import {createHash} from 'node:crypto';
import {execFileSync} from 'node:child_process';
import {homedir} from 'node:os';
import {join} from 'node:path';
import {generateValidation} from './build-validation.mjs';
import {aiReference as details} from './ai-reference.mjs';
import {aiCatalog} from './ai-catalog.mjs';
import {linkGuide} from './plan-guide.mjs';
import {installHTML,sourceNote} from './ai-install.mjs';
import {citation,homeCitation,reservedDOI,sync,verify as verifyCitations} from './citations.mjs';
if(!process.argv.includes('--check-ai'))sync();
verifyCitations();
const {artifacts,articles,setup}=aiCatalog();
const chapters=details.map(record=>({...record,text:sourceNote(record.text)+record.text}));
const aiReference=[...articles,...chapters];
process.chdir(fileURLToPath(new URL('..',import.meta.url)));
const read=p=>readFileSync(p,'utf8');
const {owner,repo,releasePublished,visitorEndpoint,ga4Report:viewReceiver}=JSON.parse(read('tools/site.json'));
const paperURL=citation.paperURL||(homeCitation.softwareDOI?'https://doi.org/'+homeCitation.softwareDOI:''),licenseURL='https://www.apache.org/licenses/LICENSE-2.0';
if(viewReceiver!=null&&(visitorEndpoint||!/^https:\/\/script\.google\.com\/macros\/s\/[A-Za-z0-9_-]+\/exec$/.test(viewReceiver)))throw Error('Check aggregate endpoint');
if(visitorEndpoint!=null){
  const url=new URL(visitorEndpoint);
  if(url.protocol!=='https:'||url.username||url.password||url.search||url.hash||url.pathname!=='/visitors')throw Error('Expected an HTTPS /visitors endpoint');
}
if(![owner,repo].every(s=>/^[\w.-]+$/.test(s)))throw Error('Check GitHub owner and repository');
for(const url of [paperURL,licenseURL]){
  if(url&&(!/^https:\/\/[^<>"'\s]+$/.test(url)||new URL(url).username||new URL(url).password))throw Error('Invalid site URL');
}
const esc=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const website='https://'+owner.toLowerCase()+'.github.io/'+repo+'/';
const repository='https://github.com/'+owner+'/'+repo;
const releaseTag=setup.docs['DOWNLOADS.json'].tag;
if(!/^v[\w.-]+$/.test(releaseTag))throw Error('Invalid desktop release tag.');
const assetRoot=repository+'/releases/download/'+releaseTag+'/';
const shareImage=website+'aether-share.png';
const privacyURL=repository+'/blob/main/docs/privacy.md';
const js=x=>JSON.stringify(x).replace(/</g,'\\u003c');
const logo=read('art/logo.svg'), v=citation.version;
const cite=homeCitation.text;
const guide='./how-to-make-aether-package.html';
const t=key=>'<span data-i="'+key+'">'+esc(messages.en[key])+'</span>';
const guideLink=(id,label)=>'<a data-guide id="'+id+'" href="'+guide+'">'+label+'</a>';
const views=Object.keys(languages).map(code=>`<template data-lang="${code}"><section class="human">${humanGuide(code)}</section></template>`).join('\n');
const englishWalk=walkthrough('en');
const topics={start:'Setup',links:'Chat & links',tools:'CLI & MCP',project:'Project',python:'Python',workflows:'Workflows',interfaces:'Interfaces',limits:'Limitations'};
const slug=new Set();
const reference=aiReference.map(({id,title,text,group})=>{
  if(!/^[a-z0-9_-]+$/i.test(id)||slug.has(id)||!title||!text||!topics[group])throw Error('Invalid entry '+id+' / '+group);
  slug.add(id);
  return `<details class="record" id="ref-${id}" data-group="${group}"><summary><span>${topics[group]}</span>${esc(title)}</summary><pre dir="ltr">${esc(text)}</pre></details>`;
}).join('\n');
const plain=html=>html.replace(/<pre[^>]*>/g,'\n~~~\n').replaceAll('</pre>','\n~~~\n').replaceAll('<h2>','\n## ').replaceAll('<h3>','\n### ').replace(/<li[^>]*>/g,'\n- ').replace(/<\/(p|li|h[23])>|<br\s*\/?>/g,'\n').replace(/<[^>]+>/g,'').replaceAll('&lt;','<').replaceAll('&gt;','>').replaceAll('&quot;','"').replaceAll('&#39;',"'").replaceAll('&amp;','&').trim();
const manual=['# Aether '+v+' · AI operations manual',setup.browserFirst.split('\n')[0]+' If the terminal reports EAI_AGAIN or cannot resolve a host, use an interactive browser. For local figure export, download '+setup.offlineKit+' in the browser. See the installation section below for offline commands.','Use the web app address for [AETHER_WEB_URL]. The web app is Aether.html next to this guide in Pages, or index.html in the Web archive.',...articles.map(r=>'## '+r.title+'\n\n'+r.text),plain(walkthrough('en')),...chapters.map(r=>'## '+r.title+' ('+topics[r.group]+')\n\n'+r.text)].join('\n\n')+'\n';
if(/[\u3040-\u30ff\u3400-\u9fff]/.test(manual))throw Error('Translate the non-English AI reference before publishing: '+manual.split('\n').find(l=>/[\u3040-\u30ff\u3400-\u9fff]/.test(l)).slice(0,88));
artifacts['aether-ai.txt']=manual;
const checkAI=process.argv.includes('--check-ai');
const targets=checkAI?['docs']:['docs','dist/web','dist/pages'];
if(!checkAI&&process.argv.includes('--release-ai'))targets.push('release');
for(const dir of targets){
  if(!checkAI)mkdirSync(dir,{recursive:true});
  for(const [name,value] of Object.entries(artifacts)){
    const path=dir+'/'+name,data=value.trimEnd().replace(/\r\n?/g,'\n')+'\n';
    if(!data.trim()||/([A-Z]:[\\/]+Users[\\/]+|\/home\/[^/\s]+\/\.ssh\/|gh[pousr]_[a-zA-Z0-9]{30,})/.test(data))throw Error('Review AI artifact '+name);
    if(existsSync(path)&&read(path).replace(/\r\n?/g,'\n')===data)continue;
    if(checkAI)throw Error('Outdated '+path+'. Run node tools/site.mjs to regenerate all AI guides.');
    writeFileSync(path,data);
  }
}
if(checkAI||process.argv.includes('--ai-only')){
  console.log((checkAI?'Verified ':'Generated ')+Object.keys(artifacts).length+' AI references against source schemas and evidence.');
  process.exit(0);
}
const aiLinks=Object.keys(artifacts).filter(k=>k!=='aether-ai.txt').map(name=>'<a download href="./'+name+'">'+name+'</a>').join(' · ');
const platform=(id,options)=>`<div class="platform" data-os="${id}">
<label ${options.length>1?'for="os-'+id+'"':''}>${t(id)}</label>
${options.length>1?`<select dir="ltr" id="os-${id}">${options.map(([value,label])=>'<option value="'+value+'">'+label+'</option>').join('')}</select>`:`<small data-file="${options[0][0]}">${options[0][1]}</small>`}
<a class="btn" download aria-disabled="true"><span dir="ltr" translate="no">DL</span></a></div>`;
const article=(id,key,inner,style='')=>`<article id="${id}" class="${style}"><a class="back" href="#home">${t('home')}</a><h1>${t(key)}</h1>${inner}</article>`;
const catalog=await packageIndex(['examples/packages/angle','examples/packages/morse','examples/packages/ase'],{strict:true});
const referenceDB=nativeDB.load(),comparison=JSON.parse(read('docs/reference-check.json'));
if(comparison.fileSHA256!==createHash('sha256').update(read('docs/reference-db.json')).digest('hex'))throw Error('Invalid comparison source');
for(const p of openProblems)if(!/^10\.\d+\//.test(p.doi)||!p.question||!p.evidence||!p.first||!p.tags.length)throw Error('Missing paper evidence');
const list=(id,lead,extras='')=>article(id,id,`<p class="discoverNote">${t(lead)}</p>${extras}
<div class="browse"><input type="search" autocomplete="off" dir="auto"><select></select><button class="json">${t('saveJson')}</button></div>
<div class="pager"><button class="prev">${t('prev')}</button><output dir="ltr"></output><button class="next">${t('next')}</button></div>
<div class="entries"></div>`,'discover');
const wheel=JSON.parse(read('tools/start-wheel.json'));
if(wheel.name!==`aether_research-${v}-py3-none-any.whl` ||
   createHash('sha256').update(Buffer.from(wheel.data,'base64')).digest('hex')!==wheel.digest)
  throw Error('Colab package is stale or corrupted. Run python/build_release.py.');
const notebook=startNotebook(wheel);
const captions={};
// WebVTT cue lines keep subtitles clear of the controls being demonstrated.
// All languages share the same recording and cue positions.
const cueLines={
  mobile:{6:32,7:30,8:31,9:37,10:34},pc:{6:18,7:23},
  desktop:{4:24},colab:{6:6,7:6,11:15}
};
const subtitles=JSON.parse(read('tools/start-captions.json'));
for(const clip of ['pc','mobile','ai','desktop','colab']){
  const original=read('art/start/'+clip+'.en.vtt').trim().replace(/\r/g,'');
  const [, ...cues]=original.split(/\n\n+/);
  const timings=cues.map((cue,i)=>{
    const line=cueLines[clip]?.[i];
    return cue.split('\n')[0]+(line==null?'':' line:'+line+'%')+(clip==='mobile'?' size:88%':'');
  });
  for(const code of Object.keys(languages)){
    (captions[code]??={});
    const words=code==='en'?cues.map(v=>v.split('\n').slice(1).join('\n')):subtitles[code]?.[clip];
    if(words?.length!==cues.length||words.some(s=>!s?.trim()||s.includes('-->')))throw Error('Check subtitles '+code+' / '+clip);
    captions[code][clip]='WEBVTT\n\n'+timings.map((time,i)=>time+'\n'+words[i]).join('\n\n')+'\n';
  }
}
if(existsSync('colab'))writeFileSync('colab/Aether_Start.ipynb',JSON.stringify(notebook,null,1)+'\n');
const fullDownloads=`${platform('windows',[['Windows-Complete-x64','x64 · PySCF + Psi4'],['Windows-x64','x64 · PySCF']])}
${platform('mac',[['Mac-Apple-Silicon','Apple silicon'],['Mac-Intel','Intel']])}
${platform('linux',[['Desktop-Linux','Linux · ZIP']])}`;
const main=`<!doctype html>
<html lang="en" translate="no"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="theme-color" content="#ffffff">
<!-- hosted share metadata -->
<script>${read('src/appearance.js')}</script>
<title>Aether</title>
<meta name="aether-version" content="${v}">
<link rel="help" type="text/html" href="./for-ai.html" title="Aether agent documentation">
<link rel="alternate" type="text/plain" href="./llms.txt" title="Aether AI index">
<link rel="alternate" type="text/plain" href="./aether-ai.txt" title="Aether AI manual">
<link rel="icon" href="data:image/svg+xml;base64,${Buffer.from(logo).toString('base64')}">
<style>${googleSans}
${read('tools/site.css')}
${read('tools/share.css')}
${humanCSS}
${read('tools/overview.css')}
${read('tools/database.css')}
${publicVisitorCSS}
${read('tools/feature-plots.css')}
${read('src/appearance.css')}
${read('src/option-picker.css')}
</style></head><body id="home">
<header class="topbar"><a class="logo" href="#home" dir="ltr">${logo}Aether</a><nav>
<a class="githubLink" dir="ltr" href="${repository}" target="_blank" rel="noopener noreferrer">GitHub<svg viewBox="0 0 16 16" width="15" height="15" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M3.5 12.5l9-9m-8 0h8v8"/></svg></a>
<button id="themeToggle" type="button" class="aetherTheme" translate="no"></button>
<select aria-label="Language" id="lang" dir="ltr">${Object.entries(languages).map(([code,name])=>`<option value="${code}">${name}</option>`).join('')}</select>
</nav></header>
<main><div class="front">
<section class="intro"><div><h1 dir="ltr">Aether</h1>
<p>${t('headline')}</p>
<div class="homeActions">
<a class="btn primary" id="openWeb" data-app href="./Aether.html">${t('workspace')}</a>
<button type="button" id="homeAskAI" hidden>
<svg width="24" height="24" viewBox="0 0 24 24" aria-hidden="true"><defs><linearGradient id="aiShine" x2="1" y2="1"><stop stop-color="#ec388c"/><stop offset=".47" stop-color="#9255dd"/><stop offset="1" stop-color="#20b798"/></linearGradient></defs><path fill="url(#aiShine)" d="M10 3Q11 11 19 12Q11 13 10 22Q9 13 1 12Q9 11 10 3M19 0Q19.6 4.4 24 5Q19.6 5.6 19 10Q18.4 5.6 14 5Q18.4 4.4 19 0Z"/></svg>
<span id="homeAskLabel"></span>
<svg class="copyMark" width="19" height="19" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><g><rect x="8" y="8" width="13" height="13" rx="3"/><path d="M4 15Q3 14.5 3 12V6Q3 3 6 3H12Q15 3 15 5"/></g><path class="copiedMark" d="m4 12 5 5L20 6"/></svg>
</button>
<div id="homeAskStatus" role="status"></div>
<textarea id="homeAskManual" dir="auto" readonly hidden></textarea>
</div></div>
<figure><canvas id="orbital" width="800" height="584" role="img" aria-label="${messages.en.orbital}"></canvas></figure>
</section>
<div id="download-app">
${fullDownloads}
</div>
<p class="note" id="pending" hidden>${t('pending')}</p><p class="note" id="install" hidden>${t('install')}</p>
<article class="paperRow" id="paper" aria-labelledby="paperTitle">
<div class="paperTitle"><h2 id="paperTitle">${t('paper')}</h2>
${paperURL&&!reservedDOI?`<a id="paperLink" dir="ltr" href="${esc(paperURL)}">${esc(paperURL)}</a>`:`<a id="manuscript" href="${repository}/blob/main/docs/Aether-manuscript.pdf">${t('manuscriptPDF')} (PDF)</a>`}</div>
<div class="citationLine"><p id="citationText" lang="en" dir="ltr">${esc(cite)}</p>
<button id="copyCitation" type="button" aria-live="polite" aria-describedby="citationText" data-i="copy">${esc(messages.en.copy)}</button></div>
<nav class="refFiles" dir="ltr">${['BibTeX','RIS','CITATION.cff'].map((title,i)=>'<a download="CITATION.'+['bib','ris','cff'][i]+'" href="data:text/plain;charset=utf-8,'+encodeURIComponent([homeCitation.bib,homeCitation.ris,homeCitation.cff][i])+'">'+title+'</a>').join('')}<a href="${esc(licenseURL)}">Apache 2.0</a></nav>
</article>
<nav class="researchLinks exploreLinks">
<a id="navFeatures" href="#features">Features</a>
</nav>
<nav id="how" class="researchLinks"><a id="navStart" href="#start">Get started</a><a id="manualTitle" href="#for-human">${t('manual')}<span aria-hidden="true">→</span></a></nav>
<nav class="researchLinks"><a href="#problems">${t('problems')}</a><a href="#database">${t('database')}</a>${guideLink('guide',t('extensions'))}</nav>
${publicVisitorMarkup}
<footer class="siteFooter"><bdi>Aether ${esc(v)}</bdi><nav>
<a href="./for-ai.html">API</a><a href="#license">${t('license')}</a><a href="#paper">${t('paper')}</a><a href="${esc(privacyURL)}">${t('gaPrivacy')}</a>
</nav></footer>
</div>
<article id="features" class="ov"></article>
<article id="start" class="ov"></article>
${list('problems','scope')}
${list('packages','packageNote',`<div class="aiActions">${guideLink('packageAuthor','How to make Aether Package')}<a data-starter class="btn" href="./aether-package-starter.zip" download>ZIP · ${catalog.packages.length} ${t('packages')}</a></div>`)}
${article('database','database',`
<div class="dbTools">
  <input type="search" autocomplete="off" dir="auto"><button class="json">${t('saveJson')}</button>
</div>
<details id="dbShare">
  <summary data-db="contribute"></summary>
  <p data-db="how"></p>
  <form class="dbTools">
    <input type="url" required dir="ltr" autocomplete="off" aria-label="GitHub URL" placeholder="https://github.com/user/repo/blob/main/results.json">
    <button type="submit" data-db="load"></button>
    <button type="button" id="dbFile" data-db="local"></button>
    <input type="file" id="localRows" accept=".json,.jsonl,.ndjson" hidden>
  </form>
  <div id="dbIndex"></div>
  <p data-db="publish"></p>
  <pre id="dbPrompt" dir="auto"></pre>
  <button id="dbCopy">${t('copy')}</button>
  <a id="dbSubmit" href="https://github.com/acdac318/Aether/edit/main/docs/database-sources.json" rel="noopener noreferrer" target="_blank" data-db="submit"></a>
</details>
<div id="dbStatus"><span id="loaded" role="status"></span><button id="restoreRows" data-db="reset" hidden></button></div>
<div class="entries"></div>
<div id="dbPages" class="pager"></div>
<div id="dbAbout"><p data-db="storage"></p>
  <a href="https://github.com/acdac318/Aether/blob/main/docs/reference-db.json">reference-db.json</a>
  <a href="https://github.com/acdac318/Aether/blob/main/docs/reference-check.json">reference-check.json</a>
</div>`,'discover')}
${article('for-human','manual','<div id="illustrated"></div>')}
${article('for-ai','ai',`<div class="aiActions">
<a class="btn primary" href="./aether-ai.txt" download="aether-ai.txt" id="full">${t('full')} · TXT</a>
<button id="toIndex">${t('reference')}</button>
</div>
<aside class="citeRule"><strong>${t('citeHead')}</strong><p>${t('citeRule')}</p><a href="#paper">${t('paper')}</a> · <a href="#license">Apache 2.0</a></aside>
<p id="aiLinks" dir="ltr"><a href="./for-ai.html">Download Aether and run your first calculation</a><br>${aiLinks}</p>
<div id="lessons"></div>
<div class="reference"><h2 id="refHeading" tabindex="-1">${t('reference')}</h2>
<div class="refBar"><input type="search" id="search" dir="auto" autocomplete="off">
<select id="topic"><option value="">${messages.en.all}</option>${Object.entries(topics).filter(([k])=>aiReference.some(r=>r.group===k)).map(([k,name])=>`<option value="${k}">${name}</option>`).join('')}</select><output id="matches" dir="ltr" for="search topic"></output></div>
<div id="nothing" hidden>${t('none')}</div>
<div id="records" lang="en" dir="ltr">${reference}</div></div>`)}
${article('license','license',`<p>Copyright © 2026 Rinka Miura</p><p><a href="${esc(licenseURL)}">Apache License 2.0</a> · <a download="LICENSE.txt" href="data:text/plain;charset=utf-8,${encodeURIComponent(read('LICENSE'))}">LICENSE</a> · <a download="NOTICE.txt" href="data:text/plain;charset=utf-8,${encodeURIComponent(read('NOTICE'))}">NOTICE</a></p><p>${t('softwareTerms')}</p><p>${t('terms')}</p><p><a href="${privacyURL}" rel="noopener noreferrer">${t('gaPrivacy')}</a></p><a href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>`,'brief')}
</main>
${views}
<template id="englishWalk"><div class="walk">${englishWalk}</div></template>
<script>
(()=>{
'use strict';
const format='release',messages=${js(messages)},releasePublished=${Boolean(releasePublished)};
const downloadRoot='${assetRoot}';
${read('src/locale.js')}
const starterBook=${js(notebook)},excitationData=${js(JSON.parse(read('tools/feature-photo.json')))};
${read('src/model.js')}
${read('src/figure.js')}
const ovImages=${js({
  mark:logo.replaceAll('logoA','ovLogoA'),
  brands:[
    ...['openai','claude','grok','muse'].map(id=>read('art/ai-'+id+'.svg').replace(/<title>.*?<\/title>/g,''))
  ],
  computer:read('art/quantum-machine.svg')
})};
const overviewLocales=${js(JSON.parse(read('tools/overview-locales.json')))};
const overviewKeys=Object.keys(overviewLocales.en).sort().join(',');
for(const locale of Object.keys(messages))if(Object.keys(overviewLocales[locale]).sort().join(',')!==overviewKeys)throw Error('Incomplete '+locale+' overview');
const siteWaterModes=${js(waterModes)};
const siteRing=${js(humanRing())};
${read('tools/site-models.js')}
${read('tools/feature-plots.js')}
${read('tools/overview.js')}
const startCaptions=${js(captions)};
const startLocales=${js(JSON.parse(read('tools/start-locales.json')))};
${read('tools/get-started.js')}
${read('src/option-picker.js')}
${read('tools/site-ui.js')}
${read('tools/human-citations.js')}
${publicVisitorJS}
const visitorPreview=null;
${read('tools/visitors.js')}
installVisitors(${js(viewReceiver??visitorEndpoint??null)},${js('https://'+owner.toLowerCase()+'.github.io')},${Boolean(viewReceiver)});
${read('tools/discover.js')}
discover(${js(openProblems)},${js(catalog.packages)});
${read('tools/database.js')}
installDatabase(${js(referenceDB)},${js(comparison)},${js(JSON.parse(read('tools/database-locales.json')))},${js(JSON.parse(read('docs/database-sources.json')))});
${read('tools/home-orbital.js')}
animateOrbital(by('orbital'),${js(orbitalScan())});
})();
</script></body></html>`;
if(main.includes('↗'))throw Error('Unwanted external link marker');
for(const source of main.split('<script>').slice(1))new Script(source.split('</script>')[0]);
// A static document can be indexed and read even without a JS runtime or hash navigation.
function agentPage(app){
  return `<!doctype html>
<html lang="en" dir="ltr"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Aether</title>
${app==='Aether.html'?'<link rel="canonical" href="'+website+'for-ai.html">':''}
<meta name="description" content="Download Aether and run your first H2 calculation with Node.js. Check energies and convergence, then explore periodic NEO, Python and MCP.">
<link rel="alternate" type="application/json" href="./INSTALL.json">
<link rel="alternate" type="text/plain" href="./llms.txt"><link rel="alternate" type="text/plain" href="./aether-ai.txt">
<style>
:root{color-scheme:light dark;--panel:light-dark(#f5f5f7,#222328);--line:light-dark(#dedee3,#43444a)}
body{font:16px/1.6 system-ui,sans-serif;margin:2.5rem auto;max-width:56rem;padding:0 5%;overflow-wrap:anywhere}
pre{white-space:pre-wrap;background:var(--panel);padding:1em;border-radius:12px}
summary{cursor:pointer;padding:.7em 0;border-top:1px solid var(--line)}summary span{display:inline-block;font-size:.8rem;opacity:.8;margin-right:1em}
a{color:inherit;text-underline-offset:.2em}a:hover{text-decoration-color:#b854b7}h1,h2{line-height:1.2;letter-spacing:-.03em}h1{font-size:clamp(2rem,5vw,3rem);margin-bottom:.5em}h2{margin-top:1.9em}
nav{display:flex;flex-wrap:wrap;gap:.45em 1.15em;border-block:1px solid var(--line);padding:.9em 0}nav a:first-child,dt{font-weight:650}
.setup p,.setup li{max-width:78ch}.setup pre{margin:.65em 0 1.2em}.setup code{font: .9rem/1.55 ui-monospace,monospace}
table{width:100%;border-collapse:collapse;table-layout:fixed}td,th{padding:.75em .55em;text-align:left;vertical-align:top;border-bottom:1px solid var(--line)}tr>:first-child{width:20%;padding-left:0}tr>:last-child{padding-right:0}
dl{display:grid;grid-template-columns:max-content auto;gap:.7em 1.8em}dd{margin:0}
@media(max-width:620px){body{margin:1.4rem auto}dl{display:block}dd{margin-bottom:1em}.setup table,.setup td code{font-size:.83rem}td,th{padding:.55em .25em}}
</style></head>
<body><main><a href="./home.html">Aether</a> · <a href="./home.html#for-ai">Search interactive reference</a>
<h1>Aether ${v} · For AI</h1>
${installHTML(setup,esc).replace('<nav aria-label="Setup">',linkGuide(app,esc,JSON.parse(artifacts['SKILLS.json']).skills)+'<nav aria-label="Setup">')}
<p>Use periodic NEO to study H/D isotope effects in solids. <a href="${repository}/tree/main/source/paper">Reproduce the LiH/LiD study</a> or check the <a href="./BENCHMARKS.json">benchmark evidence</a> before citing a result.</p>
<p>Replace [AETHER_WEB_URL] with the address of <a href="./${app}">the workspace</a>. Keep credentials out of prompts and shared files.</p>
<p>${esc(messages.en.citeRule)}</p>${englishWalk.replaceAll('./Aether.html','./'+app)}<h2 id="reference">Reference</h2>
<p>Unless a section specifies another location, start relative paths such as <code>bridge/</code> and <code>examples/</code> in the checkout’s <code>source/</code> directory. Verify available files against <a href="./FILEMAP.json">the directory map</a> when using a desktop archive.</p>${reference}</main></body></html>`;
}
writeFileSync('docs/for-ai.html',agentPage('../dist/index.html'));
writeFileSync('docs/home.html',main);
await import('./guide.mjs');
mkdirSync('dist',{recursive:true});
writeFileSync('dist/Start.html',read('tools/Start.html').replace('%%AETHER_VERSION%%',v).replace('/* GOOGLE_SANS */',()=>googleSans).replace('/* BROWSER_LOCALE */',()=>read('src/locale.js')));
for(const mode of ['web','pages']){
  mkdirSync('dist/'+mode,{recursive:true});
  for(const name of ['how-to-make-aether-package.html','aether-package.schema.json','aether-package-prompt.txt','aether-package-starter.zip'])
    writeFileSync('dist/'+mode+'/'+name,readFileSync('docs/'+name));
  let page=main.replace("format='release'","format='"+mode+"'");
  if(mode==='pages'){
    // Optional read-only aggregate, generated separately. No network during the build.
    if(viewReceiver && existsSync('work/visitor-preview.json')){
      const {endpoint,hour,total,countries}=JSON.parse(read('work/visitor-preview.json'));
      const age=Math.floor(Date.now()/3600000)-hour;
      if(endpoint===viewReceiver && age>=0 && age<24 && Array.isArray(countries)){
        const snapshot={endpoint,hour,total,countries:countries.map(({country,count})=>({country,count}))};
        page=page.replace('const visitorPreview=null;',()=> 'const visitorPreview='+js(snapshot)+';');
      }
    }
    const icons=[192,512].map(size=>({src:'./aether-'+size+'.png',sizes:size+'x'+size,type:'image/png'}));
    for(const n of [180,192,512]){
      const asset='aether-'+n+'.png';
      writeFileSync('dist/pages/'+asset,readFileSync('art/'+asset));
    }
    writeFileSync('dist/pages/site.webmanifest',JSON.stringify({name:'Aether',short_name:'Aether',start_url:'./Aether.html',scope:'./',id:'./Aether.html',display:'standalone',background_color:'#ffffff',theme_color:'#ffffff',icons},null,2));
    writeFileSync('dist/pages/aether-share.png',readFileSync('art/aether-share.png'));
  }
  if(mode==='pages'){
    const editions=[platform('windows',[['Research-Windows','Research · x64'],['Windows','Lite']]),
      platform('mac',[['Research-Mac','Research · Universal'],['Mac','Lite']]),
      platform('linux',[['Research-Linux','Research · x64 / ARM64'],['Desktop-Linux','Lite']])].join('\n');
    page=page.replace(fullDownloads,editions).replace(t('install'),t('researchInstall')+' <a href="'+assetRoot+'SHA256SUMS" download>SHA-256</a>');
  }
  if(mode==='web')writeFileSync('dist/web/home.html',page);
  writeFileSync('dist/'+mode+'/for-ai.html',agentPage(mode==='pages'?'Aether.html':'index.html'));
  for(const id of ['pc','mobile','ai','desktop','colab']){
    for(const ext of ['jpg','mp4','en.vtt']){
      const asset=id+'.'+ext, source='art/start/'+asset;
      const data=readFileSync(source);
      for(const dir of ['dist/'+mode,...(mode==='web'?['docs']:[])])
        writeFileSync(dir+'/aether-start-'+asset,data);
    }
  }
  if(mode==='pages'){
    const entries=discoverPages(page,{website,repository,version:v,languages,messages,licenseURL,shareImage,
      criticalCSS:read('tools/site.css')+'\n'+read('src/appearance.css')});
    for(const [name,data] of Object.entries(entries))writeFileSync('dist/pages/'+name,data);
    for(const ext of ['bib','ris','cff'])writeFileSync('dist/pages/CITATION.'+ext,homeCitation[ext]);
    writeFileSync('dist/pages/.nojekyll','');
  }
}
generateValidation('dist/pages',setup.docs['INSTALL.json'].commit);
const winPython=join(homedir(),'AppData','Local','Python','bin','python.exe');
const python=process.env.AETHER_DOCS_PYTHON||(process.platform!=='win32'?'python3':existsSync(winPython)?winPython:'python');
execFileSync(python,['-I','-B','-X','utf8','tools/ai-kit.py'],{stdio:'inherit',windowsHide:true});
