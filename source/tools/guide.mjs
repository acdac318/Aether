// Generate an offline page. The English guide and conversion prompt are static for readers without JS.
import {googleSans} from './typography.mjs';
import {readFileSync,writeFileSync} from 'node:fs';
import {fileURLToPath} from 'node:url';
process.chdir(fileURLToPath(new URL('..',import.meta.url)));
const read=f=>readFileSync(f,'utf8');
const {en,ja,files}=JSON.parse(read('tools/guide-content.json'));
const translations={en,ja,...JSON.parse(read('docs/package-locales.json'))};
const categories=JSON.parse(read('docs/aether-package.schema.json')).properties.category.enum;
import {languages,messages} from './site-locales.mjs';
const homeURL='https://acdac318.github.io/Aether/';
const licenses={
  'CC-BY-4.0':'https://creativecommons.org/licenses/by/4.0/',
  MIT:'https://spdx.org/licenses/MIT.html',
  'Apache-2.0':'https://spdx.org/licenses/Apache-2.0.html',
  'BSD-3-Clause':'https://spdx.org/licenses/BSD-3-Clause.html',
  'GPL-3.0-only':'https://spdx.org/licenses/GPL-3.0-only.html',
  'MPL-2.0':'https://spdx.org/licenses/MPL-2.0.html'
};
// Keep the static HTML, downloadable text and offline clipboard identical.
function packagePrompts(dict,home,license,termsURL,source=''){
  const intro=dict.preamble.replace('{home}',home).replace('{ai}',home+'for-ai.html');
  const guide=home+'how-to-make-aether-package.html';
  const context=source?intro+'\nGitHub · '+source:intro;
  const scope=dict.scope.replace('{license}',license);
  return {
    short:[context,dict.short.replace('{URL}',guide),scope].join('\n'),
    full:[context,'Aether Package · '+guide,'',dict.promptFull.replace('{scope}',scope).replace('{termsURL}',termsURL)].join('\n')
  };
}
const defaults=dict=>packagePrompts(dict,homeURL,'CC-BY-4.0',licenses['CC-BY-4.0']);
for(const [lang,l] of Object.entries(translations)){
  l.promptFull+='\ncategory ∈ {'+categories.join(', ')+'}\n"tags": ["geometry", "bond-angle"]';
  l.promptFull+='\n\n'+l.circuit;
  for(const k of Object.keys(en))if(!l[k])throw Error(lang+' missing '+k);
  if(!l.short.includes('{URL}')||!l.promptFull.includes('aether.package.v1')||
    !l.scope.includes('{license}')||!l.promptFull.includes('{scope}')||!l.promptFull.includes('{termsURL}')||
    !l.preamble.includes('{home}')||!l.preamble.includes('{ai}'))throw Error(lang+' incomplete');
}
const esc=s=>s.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');
const txt=(key,tag='span')=>`<${tag} data-t="${key}">${esc(en[key])}</${tag}>`;
const btn=(id)=>`<button class="simple" type="button" data-copy="${id}">${txt('copy')}</button>`;
const names={manifest:'aether.json',adapter:'adapter.py',test:'check.py',gitattributes:'.gitattributes',licenseFile:'LICENSE',readme:'README.md'};
const file=(id)=>`<details class="file"><summary>${names[id]}</summary><div class="fileHeader">${btn(id)}<button class="simple" data-save="${id}" data-name="${names[id]}">${txt('save')} ↓</button></div><pre id="${id}">${esc(files[id])}</pre></details>`;
const template=`<!DOCTYPE html>
<html lang="en" translate="no">
<head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="referrer" content="no-referrer"><meta name="theme-color" content="#ffffff">
<meta name="description" content="Create, test and publish an Aether Package on GitHub from your source code.">
<title>Aether</title>
<link rel="icon" href="data:image/svg+xml;base64,${Buffer.from(read('art/logo.svg')).toString('base64')}">
<script>${read('src/appearance.js')}</script>
<style>
${googleSans}
*{box-sizing:border-box}html{scroll-behavior:smooth;scroll-padding-top:22px}body{margin:0;background:#fff;color:#121314;font:16px/1.6 'Google Sans','Segoe UI','Hiragino Sans','Yu Gothic UI',sans-serif;--blue:#202124;--sub:#505256;--paper:#f5f5f6}
.wrap{width:min(1140px,89%);margin:auto}
a,button{color:var(--blue);font:inherit;font-weight:600;text-decoration:none}button{border:0;cursor:pointer;background:none;padding:0}a:hover,button:hover{color:#54565b}button:focus-visible,a:focus-visible,select:focus-visible,summary:focus-visible{outline:3px solid #9669ee;outline-offset:3px}
header,.brand,nav,.actions,.fileHeader,footer{display:flex;align-items:center}header,footer{justify-content:space-between;gap:15px;min-height:80px}.brand{font-size:24px;letter-spacing:-.8px;font-weight:650;color:#171719;gap:8px}.brand svg{width:33px;height:32px}nav{gap:clamp(12px,2.4vw,37px);flex-wrap:wrap;justify-content:center}nav a{font-size:14px;color:#38393b;font-weight:540}
select{font:inherit;font-size:14px;padding:9px;border:none;color:#28292b;background:var(--paper);border-radius:6px;max-width:43vw}
.guideTools{display:flex;align-items:center;gap:8px;flex:none}
h1,h2,h3,p,pre,ol{margin:0}h1,h2,h3{font-family:'Google Sans','Segoe UI',sans-serif;line-height:1.18;overflow-wrap:anywhere}h1{font-size:clamp(41px,5vw,72px);letter-spacing:-.044em;font-weight:620}
h1 strong{display:block;font-weight:inherit;color:#121314;direction:ltr;unicode-bidi:isolate}h2{font-size:clamp(25px,2.7vw,37px);font-weight:580;letter-spacing:-.03em}h3{font-size:21px;font-weight:640;letter-spacing:-.02em}
:is(:lang(ja),:lang(hi)) h1{display:flex;flex-direction:column-reverse;letter-spacing:-.042em}:is(:lang(ja),:lang(hi)) h1>span{font-size:.68em;margin-top:4px}
:lang(hi) h1,:lang(ar) h1,:lang(ar) h2,:lang(ar) h3,:lang(hi) h3{letter-spacing:0;line-height:1.45}:lang(ko){word-break:keep-all}
p,li{color:var(--sub);overflow-wrap:anywhere}p{margin-top:14px}.hero{display:grid;grid-template-columns:minmax(0,1.15fr) minmax(0,1fr);align-items:center;gap:18px;padding:clamp(30px,4.3vw,68px) 0 clamp(50px,5.2vw,86px)}
.hero>svg{display:block;width:100%;justify-self:end}.hero p{font-size:clamp(17px,1.4vw,21px);line-height:1.56;max-width:485px;text-wrap:balance;margin:20px 0 26px}.actions{gap:12px;flex-wrap:wrap}
.main,.alt{font-size:15px;display:inline-flex;justify-content:center;align-items:center;gap:12px;min-height:47px;padding:12px 20px;border-radius:8px;transition:background .16s,transform .16s}.main{background:#161719;color:white}.main:hover{background:#37393d;color:#fff}.main:active{transform:scale(.985)}.alt{background:#ededef}
#copyPrompt{width:min(100%,445px);font-size:clamp(21px,1.9vw,26px);font-weight:560;min-height:78px;letter-spacing:-.018em;justify-content:space-between;line-height:1.28;padding:19px 29px;border-radius:10px;text-align:start;overflow-wrap:anywhere}
.heroLinks .catalogLink{display:inline-flex;align-items:center;border-radius:8px;padding:9px 15px;background:var(--surface,#eff1f5);color:#242632}.heroLinks{display:flex;align-items:center;gap:12px 25px;flex-wrap:wrap;margin-top:15px;font-size:15px}.heroLinks a,.heroLinks button{font-weight:570}.heroLinks :is(a,button):hover{text-decoration:underline;text-underline-offset:4px}.heroLinks{gap:12px 30px}
.workflow{background:#f7f7f8;padding:45px 0 54px;text-align:center}.steps{list-style:none;padding:0;display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:4%;margin-top:30px}.steps svg{width:105px;height:77px}.steps p{font-size:16px;margin:10px auto 0;max-width:300px}.steps h3{color:#171719;line-height:1.45;margin-top:9px}.steps h3:before,.tag{color:#686a70;display:block;font-size:14px;line-height:1.6;letter-spacing:.075em;font-weight:670;font-variant-numeric:tabular-nums}.steps h3:before{content:attr(data-step);margin-bottom:5px}
.split{display:grid;grid-template-columns:minmax(215px,.78fr) minmax(0,1.6fr);gap:7%;padding-block:34px}.split h2{font-size:clamp(21px,2.1vw,27px);line-height:1.36;letter-spacing:-.025em}.split .tag{margin-bottom:4px}#prepare{margin-top:24px}#finish{padding-bottom:46px}.panel{min-width:0}
details{background:var(--paper);border-radius:8px;margin-top:10px}details:first-child{margin-top:0}summary{cursor:pointer;font-weight:600;padding:16px 19px;overflow-wrap:anywhere}summary::marker{color:#161719;font-size:14px}details>div.body{padding:0 20px 20px}.body>details{background:#fff}.body>p:first-child{margin-top:0}
pre,code{direction:ltr;unicode-bidi:isolate;font:13px/1.65 Consolas,'SFMono-Regular',monospace;overflow-wrap:anywhere;white-space:pre-wrap}
pre{max-height:400px;overflow:auto;padding:14px 16px 21px;color:#222326;text-align:left}#promptFull{direction:inherit;font-family:inherit;font-size:15px;line-height:1.7;text-align:start}
.fileHeader{justify-content:flex-end;gap:22px;padding:0 16px}.simple,.minor,footer{font-size:14px}.minor{margin-top:19px}
#short{font-size:18px;line-height:1.58;overflow-wrap:anywhere;white-space:pre-wrap;padding:20px;background:#f6f6f7;border-radius:8px}
#instructions .actions{margin:14px 0 18px}.tokens{display:flex;gap:6px;flex-wrap:wrap;margin-top:15px}.tokens code{padding:3px 9px;background:#ececed;color:#343539;border-radius:4px}
.check,.files{margin-top:15px}.check{background:#ececed;border-radius:7px;overflow:hidden}.check .fileHeader{justify-content:space-between;padding-top:10px;font-size:13px}.body ol{padding-inline-start:22px}.body li{margin-bottom:10px}
footer{padding-block:25px;min-height:75px}#status{position:fixed;bottom:18px;left:50%;transform:translateX(-50%);border-radius:8px;background:#18191b;color:white;padding:11px 20px;font-size:14px;z-index:10}#status:empty{display:none}#manual{position:fixed;inset:10%;width:80%;height:80%;z-index:15}
@keyframes floatPC{0%,100%{transform:translateY(5px)}50%{transform:translateY(-8px)}}
@keyframes stepIn{from{opacity:.68;transform:translateY(9px)}to{opacity:1;transform:none}}
@media(prefers-reduced-motion:no-preference){.hero>svg{animation:floatPC 5.6s ease-in-out infinite}.steps>*{animation:stepIn .55s ease-out backwards}.steps>:nth-child(2){animation-delay:.10s}.steps>:nth-child(3){animation-delay:.20s}}
@media(prefers-reduced-motion:reduce){*{animation:none!important;transition:none!important;scroll-behavior:auto!important}}
@media(max-width:900px){nav{display:none}.steps{gap:22px}.hero{grid-template-columns:minmax(0,1.3fr) minmax(0,1fr)}}
@media(max-width:760px){.wrap{width:88%}header{min-height:65px}.brand{font-size:22px}.hero{grid-template-columns:1fr;gap:14px;padding:25px 0 32px}.hero>svg{width:min(85%,300px);margin:auto}.hero h1{font-size:clamp(34px,10vw,52px)}.hero p{font-size:16px;margin:17px 0}#copyPrompt{min-height:70px;width:100%;padding:16px 21px}.heroLinks{font-size:14px}.steps,.split{grid-template-columns:minmax(0,1fr);gap:27px}.workflow{padding-block:32px}.split{gap:14px;padding-block:20px}.split h2{font-size:22px}#short{font-size:16px}.body>details .body{padding-inline:10px}.actions button{flex:1 1 150px}footer{flex-wrap:wrap}}
html[data-theme=dark]{color-scheme:dark}
html[data-theme=dark] body{background:#141516;color:#f4f4f5;--blue:#e8e8eb;--paper:#202123;--sub:#c9cacc}
html[data-theme=dark] :is(nav a,.brand,.steps h3,pre,select){color:#f4f4f5}
html[data-theme=dark] :is(.tag,a:hover,button:hover),html[data-theme=dark] summary::marker{color:#caafff}
html[data-theme=dark] :is(.workflow,.body>details){background:#1b1c1f}
html[data-theme=dark] :is(#short,.alt,.tokens code,.check,.heroLinks .catalogLink){color:#f1f1f3;background:#2c2d30}
html[data-theme=dark] .main{background:#f4f4f5;color:#151618}
html[data-theme=dark] .main:hover{background:#d6d7d9;color:#111}
:where(html[data-theme=dark]) h1 strong{color:#f4f4f5}
h1 strong{width:fit-content}
@supports(background-clip:text){
 h1 strong{background:linear-gradient(112deg,#dd0879 3%,#833cd7 48%,#087e90 82%,#007962);background-clip:text;color:transparent}
 html[data-theme=dark] h1 strong{background-image:linear-gradient(112deg,#ff4ba8,#bc98ff,#52dcec,#00d6ae)}
}
.steps li:nth-child(1) h3:before{color:#bc0665}.steps li:nth-child(2) h3:before{color:#7142c0}.steps li:nth-child(3) h3:before{color:#007060}
html[data-theme=dark] .steps li:nth-child(1) h3:before{color:#ff72c2}
html[data-theme=dark] .steps li:nth-child(2) h3:before{color:#c8abff}
html[data-theme=dark] .steps li:nth-child(3) h3:before{color:#22dabb}
@media(forced-colors:active){html[data-theme] h1 strong{background:none;color:CanvasText}}
${read('src/appearance.css')}
${read('src/option-picker.css')}
.guideTools :is(select,.aePick){max-width:min(31vw,168px);font-size:14px}
.packageFields{display:grid;grid-template-columns:minmax(0,1.65fr) minmax(0,1fr);align-items:end;gap:15px}
.packageFields label{display:grid;gap:7px;min-width:0;font-size:15px;font-weight:600;overflow-wrap:anywhere}
.packageFields :is(select,input){width:100%;min-width:0;max-width:none;min-height:48px;border:1px solid transparent;border-radius:8px;padding:10px 12px;background:var(--paper);color:inherit;font-family:inherit;font-size:16px;font-weight:400}
.packageFields input:focus-visible{outline:3px solid #9966d6;outline-offset:2px}
.packageFields input[aria-invalid=true]{border-color:currentColor}
#sourceError{font-size:14px;margin-top:6px}
@media(max-width:550px){.packageFields{grid-template-columns:minmax(0,1fr)}}
</style>
</head>
<body id="top">
<header class="wrap"><a class="brand" href="./home.html" aria-label="Aether Home">${read('art/logo.svg')}Aether</a>
<nav><a href="#workflow">${txt('navWorkflow')}</a><a href="#instructions">${txt('navPrompt')}</a><a href="#format">${txt('navSpec')}</a><a href="#publish">${txt('navGit')}</a></nav>
<div class="guideTools"><button id="themeToggle" type="button" class="aetherTheme" translate="no"></button>
<select id="language" aria-label="Language" dir="ltr">${Object.entries(languages).map(([code,name])=>`<option value="${code}">${name}</option>`).join('')}</select></div></header>
<main>
<div class="wrap hero">
<div><h1>${txt('title')} <strong>Aether Package</strong></h1>
${txt('intro','p')}
<button class="main" id="copyPrompt">${txt('copyShort')} <span aria-hidden="true">⧉</span></button>
<div class="heroLinks"><a href="#prepare">${txt('license')} ↓</a><a class="catalogLink" href="./home.html#packages">Packages</a><button data-copy="promptFull" id="heroFull">${txt('copyFull')}</button><a href="./aether-package-starter.zip" download>${txt('starter')} ↓</a></div></div>
${read('art/package-hero.svg')}
</div>
${read('art/package-steps.svg')}
<section id="workflow" class="workflow"><div id="story" class="wrap">${txt('workflow','h2')}
<ol class="steps" role="list">${['moleculeStep','promptStep','importStep'].map((name,i)=>`<li><svg aria-hidden="true" viewBox="0 0 120 88"><use href="#${name}"/></svg><h3 data-step="0${i+1}" data-t="step${i+1}">${esc(en['step'+(i+1)])}</h3>${txt('step'+(i+1)+'text','p')}</li>`).join('')}</ol>
</div></section>
<section id="prepare" class="wrap split">
<div><span class="tag">01</span>${txt('step1','h2')}</div>
<div class="panel">
<div class="packageFields">
<label>${txt('sourceLabel')}<input id="sourceURL" type="url" dir="ltr" placeholder="https://github.com/owner/repo" autocomplete="off" spellcheck="false" aria-describedby="sourceError"></label>
<label>${txt('license')}<select id="packageLicense" dir="ltr">${Object.keys(licenses).map(id=>`<option value="${id}">${id==='CC-BY-4.0'?'CC BY 4.0':id}</option>`).join('')}</select></label>
</div>
<p id="sourceError" role="alert" hidden>${txt('sourceInvalid')}</p>
<details id="license"><summary>${txt('terms')}</summary>
<div class="body"><a id="licenseLink" href="${licenses['CC-BY-4.0']}" dir="ltr">CC BY 4.0</a>
${txt('licenseText','p')}<p class="minor">${txt('caution')} <a href="https://creativecommons.org/faq/#can-i-apply-a-creative-commons-license-to-software">FAQ</a></p></div></details></div></section>
<section id="instructions" class="wrap split">
<div><span class="tag">02</span>${txt('step2','h2')}</div>
<div class="panel"><div id="short">${esc(defaults(en).short)}</div>
<div class="actions"><button class="main" id="copyLink">${txt('copyShort')}</button><button class="alt" data-copy="promptFull">${txt('copyFull')}</button></div>
<details class="prompt" id="full"><summary>${txt('full')}</summary><pre id="promptFull">${esc(defaults(en).full)}</pre></details>
<details id="classification"><summary>${txt('category')}</summary><div class="body">${txt('categoryText','p')}
<div class="tokens" dir="ltr">${categories.map(x=>`<code>${esc(x)}</code>`).join('')}</div>
<pre>"category": "structure",
"tags": ["geometry", "bond-angle"]</pre></div></details>
<details id="format"><summary>${txt('spec')}</summary>
<div class="body"><a href="./aether-package.schema.json">JSON Schema</a>
<div class="tokens"><code>python</code><code>ase</code><code>extension</code><code>circuit</code></div>${txt('technical','p')}
<div class="tokens"><code>authors</code><code>packagers</code><code>doi</code><code>year</code><code>category</code><code>tags</code><code>toolVersion</code><code>version</code><code>license</code></div>${txt('metadata','p')}
<details id="verification" class="prompt"><summary>${txt('verification')}</summary>
<p id="example">${txt('verificationText')} <strong>H₂ · 0.740000 Å</strong></p>
<div class="files">${Object.keys(names).map(file).join('')}</div>
<div class="check"><div class="fileHeader">${txt('local')}${btn('cmd')}</div><pre id="cmd">python -I -B -X utf8 check.py</pre></div>
<div class="check"><div class="fileHeader">SHA-256 ${btn('sha')}</div><pre id="sha">python -I -B -c "import hashlib,pathlib; print(hashlib.sha256(pathlib.Path('adapter.py').read_bytes()).hexdigest())"</pre></div></details></div></details></div></section>
<section id="finish" class="wrap split">
<div><span class="tag">03</span>${txt('step3','h2')}</div>
<div class="panel"><details id="publish"><summary>${txt('github')}</summary><div class="body"><p><a href="https://docs.github.com/en/repositories/creating-and-managing-repositories/adding-locally-hosted-code-to-github">GitHub Docs</a></p><ol>${[1,2,3].map(i=>txt('gh'+i,'li')).join('')}</ol>
<div class="check"><div class="fileHeader">Aether Kit · CLI ${btn('verify')}</div><pre id="verify">node tools/check_package.cjs ./atom-distance
node tools/publish_package.cjs ./atom-distance</pre></div>
<div class="check"><div class="fileHeader">GitHub CLI · public ${btn('post')}</div><pre id="post">node tools/publish_package.cjs ./atom-distance --publish --owner OWNER --repo atom-distance</pre></div>
</div></details></div></section>
</main>
<footer class="wrap"><span>Aether · aether.package.v1</span><a href="#top">${txt('back')} ↑</a></footer>
<div id="status" role="status" aria-live="polite"></div><textarea id="manual" aria-label="Copy" hidden readonly></textarea>
<script>
${read('src/option-picker.js')}
;
(()=>{
'use strict';
const locale=${JSON.stringify(translations).replace(/</g,'\\u003c')};
const el=id=>document.getElementById(id),lang=el('language');
const licenses=${JSON.stringify(licenses)},homeURL=${JSON.stringify(homeURL)};
${packagePrompts.toString()}
const source=el('sourceURL'),license=el('packageLicense');
function refreshPrompts(){
  const raw=source.value.trim(),id=license.value;
  // Never copy credentials, query parameters or the current page URL into a prompt.
  const valid=!raw||/^https:\\/\\/github\\.com\\/[a-z0-9-]+\\/(?!\\.{1,2}\\/?$)[a-z0-9_.-]+\\/?$/i.test(raw);
  el('sourceError').hidden=valid;
  source.setAttribute('aria-invalid',String(!valid));
  const terms=el('licenseLink');
  terms.href=licenses[id];
  terms.textContent=license.selectedOptions[0].textContent;
  const prompts=packagePrompts(locale[lang.value],homeURL,id,licenses[id],valid?raw:'');
  el('short').textContent=prompts.short;
  el('promptFull').textContent=prompts.full;
  el('manual').hidden=true;
  return valid;
}
source.oninput=license.onchange=refreshPrompts;
const catalogue=${JSON.stringify(Object.fromEntries(Object.keys(languages).map(c=>[c,messages[c].packages])))};
${read('src/locale.js')}
lang.value=AetherLocale.select(Object.keys(locale),{requested:window.aetherSiteLanguage});
let pinnedLanguage=!!window.aetherSiteLanguage||new URLSearchParams(location.search).has('lang');
function refreshLinks(){
  const home=document.querySelector('.brand');
  const href='./home.html'+(lang.value==='en'&&!pinnedLanguage?'':'?lang='+lang.value);
  if(!home.href.startsWith('blob:'))home.setAttribute('href',AetherTheme.link(href));
  document.querySelector('.catalogLink').href=home.getAttribute('href')+'#packages';
}
addEventListener('aether-appearance',refreshLinks);
function refresh(){
  const dict=locale[lang.value];
  document.documentElement.lang=lang.value;
  document.documentElement.dir=lang.value==='ar'?'rtl':'ltr';
  AetherTheme.bind(el('themeToggle'),lang.value);
  AetherPicker.attach(lang);
  document.querySelector('.catalogLink').textContent=catalogue[lang.value];
  refreshLinks();
  for(const node of document.querySelectorAll('[data-t]'))node.textContent=dict[node.dataset.t];
  refreshPrompts();
}
let clock;
async function copy(id){
  if((id==='short'||id==='promptFull')&&!refreshPrompts()){
    source.focus();return;
  }
  const value=el(id).textContent,manual=el('manual');
  try{await navigator.clipboard.writeText(value)}catch{
    manual.value=value;manual.hidden=false;manual.focus();manual.select();
    let ok=false;try{ok=document.execCommand('copy')}catch{}
    if(!ok)return;manual.hidden=true;
  }
  clearTimeout(clock);el('status').textContent=locale[lang.value].copied;clock=setTimeout(()=>el('status').textContent='',1800);
}
el('copyPrompt').onclick=()=>copy('short');
el('copyLink').onclick=()=>copy('short');
lang.onchange=()=>{pinnedLanguage=true;AetherLocale.choose(lang.value);refresh()};
const unfold=id=>{const node=el(id);if(node?.tagName==='DETAILS')node.open=true};
for(const a of document.querySelectorAll('nav a'))a.addEventListener('click',()=>unfold(a.hash.slice(1)));
unfold(location.hash.slice(1));
addEventListener('hashchange',()=>unfold(location.hash.slice(1)));
for(const b of document.querySelectorAll('[data-copy]'))b.onclick=()=>copy(b.dataset.copy);
for(const b of document.querySelectorAll('[data-save]'))b.onclick=()=>{
  const a=document.createElement('a');
  a.href=URL.createObjectURL(new Blob([el(b.dataset.save).textContent],{type:'application/octet-stream'}));
  a.download=b.dataset.name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),30000);
};
el('manual').onkeydown=e=>{if(e.key==='Escape')el('manual').hidden=true};
el('manual').onblur=()=>el('manual').hidden=true;
refresh();
})();
</script></body></html>`;
writeFileSync('docs/how-to-make-aether-package.html',template);
const prompts=['How to make Aether Package',...Object.entries(translations).map(([lang,v])=>{
  const {short,full}=defaults(v);
  return [lang.toUpperCase(),short,full].join('\n\n');
})];
writeFileSync('docs/aether-package-prompt.txt',prompts.join('\n\n')+'\n');
console.log('Guide · '+Object.keys(translations).join(', '));
