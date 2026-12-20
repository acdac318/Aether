// The root remains self-contained for existing links. Localized entries use
// the same application code from a single cacheable file beside the workspace.
import {Script} from 'node:vm';
import {createHash} from 'node:crypto';

const copy={
  en:['Features','Get started'],
  ja:['特徴','はじめ方'],
  ko:['특징','시작하기'],
  zh:['功能','快速入门'],
  'zh-TW':['功能','開始使用'],
  ar:['المزايا','البدء'],
  hi:['विशेषताएँ','शुरुआत'],
  de:['Funktionen','Einstieg'],
  fr:['Fonctionnalités','Démarrer'],
  es:['Funciones','Primeros pasos'],
};
const language=key=>({zh:'zh-Hans','zh-TW':'zh-Hant'})[key]||key;
const html=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const js=value=>JSON.stringify(value).replaceAll('<','\\u003c');

function head(code,url,{website,repository,version,languages,messages,licenseURL,shareImage}){
  const name=messages[code].headline;
  const description='Aether · '+name;
  const title='Aether · '+name;
  const alternate=[...Object.keys(languages).map(k=>[language(k),website+k+'.html']),['x-default',website]];
  const application={
    '@context':'https://schema.org','@type':'SoftwareApplication','@id':website+'#software',
    name:'Aether',url,description,softwareVersion:version,applicationCategory:'ScienceApplication',
    applicationSubCategory:'Computational chemistry',operatingSystem:'Windows, macOS, Linux, Web',
    inLanguage:language(code),license:licenseURL,isAccessibleForFree:true,
    sameAs:repository,image:shareImage,softwareHelp:website+'for-ai.html'
  };
  return `<title>Aether</title>
<link rel="canonical" href="${url}">
${alternate.map(([lang,href])=>'<link rel="alternate" hreflang="'+lang+'" href="'+href+'">').join('\n')}
<link rel="manifest" href="./site.webmanifest">
<link rel="apple-touch-icon" sizes="180x180" href="./aether-180.png">
<meta name="description" content="${html(description)}">
<meta property="og:type" content="website">
<meta property="og:url" content="${url}">
<meta property="og:site_name" content="Aether">
<meta property="og:title" content="${html(title)}">
<meta property="og:description" content="${html(description)}">
<meta property="og:image" content="${shareImage}">
<meta property="og:image:type" content="image/png">
<meta property="og:image:width" content="1200">
<meta property="og:image:height" content="630">
<meta property="og:image:alt" content="Aether">
<meta name="twitter:card" content="summary_large_image">
<meta name="twitter:title" content="${html(title)}">
<meta name="twitter:description" content="${html(description)}">
<meta name="twitter:image" content="${shareImage}">
<meta name="twitter:image:alt" content="Aether">
<script type="application/ld+json">${js(application)}</script>`;
}

// Preserve the standalone root alongside compact fixed-language documents.
// Put the text and links ahead of the fonts, reference manual and orbital data.
export function discoverPages(source,config){
  const {website,languages,messages,criticalCSS}=config;
  const codes=Object.keys(languages);
  if(codes.some(key=>!copy[key]||!messages[key]))throw Error('Missing static Home translation.');
  const at=marker=>{
    const i=source.indexOf(marker);
    if(i===-1)throw Error('Home generation needs '+marker);
    return i;
  };
  const styles=at('<style>'),styleEnd=at('</style>'),guide=at('<article id="features"'),
    mainEnd=at('</main>'),templates=at('<template data-lang='),script=source.lastIndexOf('<script>');
  if(!(styles<styleEnd&&styleEnd<guide&&guide<mainEnd&&mainEnd<templates&&templates<script))
    throw Error('Review the static Home document structure.');
  const prefix=source.slice(0,styles).replace('<title>Aether</title>','');
  const css=source.slice(styles+7,styleEnd);
  const body=source.slice(styleEnd+8,guide);
  const links=source.slice(mainEnd,templates);
  // Only the hosted guide has language paths. Keep the existing origin,
  // privacy checks and event payload for all of its published filenames.
  const gate=String.raw`^\/Aether\/(?:index\.html|home\.html)?$`;
  const pagesGate=gate.replace('index', '(?:'+codes.join('|')+'|index)');
  const ui=source.slice(script+8,source.lastIndexOf('</script>'));
  if(!ui.includes(gate)||!ui.includes("url.searchParams.set('lang',lang.value);"))throw Error('Review hosted routes.');
  const runtime=`(()=>{
const theme=document.createElement('style');theme.textContent=${js(css)};document.head.append(theme);
document.querySelector('main').insertAdjacentHTML('beforeend',${js(source.slice(guide,mainEnd))});
document.body.insertAdjacentHTML('beforeend',${js(source.slice(templates,script))});
const fixed=document.documentElement.dataset.entry;
if(fixed){
  window.aetherSiteLanguage=new URLSearchParams(location.search).get('lang')||fixed;
  const syncMetadata=()=>{
    const code=document.getElementById('lang').value;
    const title='Aether · '+${js(Object.fromEntries(codes.map(k=>[k,messages[k].headline])))}[code];
    const description=title;
    const url=${js(website)}+code+'.html';
    document.querySelector('link[rel="canonical"]').href=url;
    document.querySelector('meta[property="og:url"]').content=url;
    for(const key of ['title','description']){
      const tags='meta[property="og:'+key+'"],meta[name="twitter:'+key+'"],meta[name="'+key+'"]';
      for(const meta of document.querySelectorAll(tags))meta.content=key==='title'?title:description;
    }
    const json=document.querySelector('script[type="application/ld+json"]');
    json.textContent=JSON.stringify({...JSON.parse(json.textContent),url,description,
      inLanguage:${js(Object.fromEntries(codes.map(k=>[k,language(k)])))}[code]});
  };
  window.addEventListener('DOMContentLoaded',syncMetadata,{once:true});
  document.addEventListener('change',event=>{if(event.target.id==='lang')syncMetadata()});
}
${ui.replace(gate,()=>pagesGate)
    .replace("url.searchParams.set('lang',lang.value);",`if(fixed){
      url.pathname=url.pathname.replace(/[^/]+$/,lang.value+'.html');
      url.searchParams.delete('lang');window.aetherSiteLanguage=lang.value;
    }else url.searchParams.set('lang',lang.value);`)
}
})();`;
  new Script(runtime);
  const key=createHash('sha256').update(runtime).digest('hex').slice(0,12);
  const style=`<style>${criticalCSS}</style>`;
  function page(entry){
    const code=entry||'en',m=messages[code];
    const url=entry?website+entry+'.html':website;
    const loc=markup=>markup.replace(/data-i="([\w-]+)">[^<]*/g,(_,name)=>{
      if(!m[name])throw Error('Missing '+name+' for '+code);
      return 'data-i="'+name+'">'+html(m[name]);
    });
    const first=prefix.replace('lang="en"','lang="'+language(code)+'" dir="'+(code==='ar'?'rtl':'ltr')+'"'+(entry?' data-entry="'+entry+'"':''))
      .replace('<!-- hosted share metadata -->',()=>head(code,url,config));
    const front=loc(body).replace('<option value="'+code+'">','<option value="'+code+'" selected>')
      .replace('href="#features">Features','href="#features">'+html(copy[code][0]))
      .replace('href="#start">Get started','href="#start">'+html(copy[code][1]))
      .replace('aria-label="'+messages.en.orbital+'"','aria-label="'+html(m.orbital)+'"')
      .replace('data-app href="./Aether.html"',entry?'data-app href="./Aether.html?lang='+entry+'"':'data-app href="./Aether.html"');
    const fallbacks=`<noscript><style>.intro figure,#download-app,#pending,#themeToggle,#lang,#copyCitation,.researchLinks{display:none}.intro{grid-template-columns:1fr}</style>
<nav class="links"><a href="./Aether.html#tutorial=water&amp;lang=${code}">${html(m.manual)}</a><a href="./how-to-make-aether-package.html?lang=${code}">${html(m.extensions)}</a></nav></noscript>`;
    return first+style+front.replace(/<\/div>\s*$/u,()=>fallbacks+'</div>')+loc(links)+
      (entry?'<script src="./aether-site.js?v='+key+'"></script>':'<script>'+runtime+'</script>')+'</body></html>';
  }
  const sitemap=[website,...codes.map(code=>website+code+'.html'),website+'for-ai.html',website+'how-to-make-aether-package.html'];
  const files={'aether-site.js':runtime,'sitemap.xml':'<?xml version="1.0" encoding="UTF-8"?>\n'+
    '<urlset xmlns="http://www.sitemaps.org/schemas/sitemap/0.9">\n'+
    sitemap.map(url=>'  <url><loc>'+html(url)+'</loc></url>').join('\n')+'\n</urlset>\n'};
  for(const code of codes)files[code+'.html']=page(code);
  files['home.html']=files['index.html']=page('');
  return files;
}
