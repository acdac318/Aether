// One offline source changes the website, agent instructions and manuscript references together.
import {existsSync,readFileSync,writeFileSync} from 'node:fs';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {resolve} from 'node:path';
const root=fileURLToPath(new URL('..',import.meta.url));
const read=name=>JSON.parse(readFileSync(resolve(root,name),'utf8'));
const version=readFileSync(resolve(root,'bridge/VERSION'),'ascii').trim();
if(!/^(?:0|[1-9]\d*)\.(?:0|[1-9]\d*)\.(?:0|[1-9]\d*)(?:rc[1-9]\d*)?$/.test(version))
  throw Error('Expected MAJOR.MINOR.PATCH with an optional rcN suffix in bridge/VERSION');
const raw={...read('tools/citation.json'),version},site=read('tools/site.json');
const checkout=existsSync(resolve(root,'../pyproject.toml')) && existsSync(resolve(root,'bridge/__init__.py')) &&
  existsSync(resolve(root,'../docs/zenodo.json')) && !existsSync(resolve(root,'python/pyproject.toml'));
const need=(ok,name)=>{if(!ok)throw Error('Invalid citation metadata in '+name)};
const field=(s,k)=>{need(typeof s==='string'&&s.trim()===s&&s.length&&s.length<600&&!/[\x00-\x1f<>\\{}]/u.test(s),k);return s};
function names(xs){
  need(Array.isArray(xs)&&xs.length,'authors');
  return xs.map(a=>{
    if(a.orcid)need(/^https:\/\/orcid\.org\/(?:\d{4}-){3}\d{3}[\dX]$/.test(a.orcid),'orcid');
    return {family:field(a.family,'family'),given:field(a.given,'given'),...(a.orcid?{orcid:a.orcid}:{})};
  });
}
const doi=(s,k)=>{
  if(s===null)return null;
  need(/^10\.\d{4,9}\/[a-z0-9._;()/:+-]+$/i.test(field(s,k)),k);return s;
};
const year=y=>{need(Number.isInteger(y)&&y>=1900&&y<=2100,'year');return y};
const q=JSON.stringify;
const tex=s=>String(s).replace(/[#$%&_]/g,c=>'\\'+c).replace(/\^/g,'\\textasciicircum{}').replace(/~/g,'\\textasciitilde{}');
const atext=a=>a.map(x=>x.given+' '+x.family).join(', ');
const cffNames=(a,prefix='')=>a.map(x=>prefix+'  - family-names: '+q(x.family)+'\n'+prefix+'    given-names: '+q(x.given)+(x.orcid?'\n'+prefix+'    orcid: '+q(x.orcid):'')).join('\n');
function bib(type,id,fields){
  return '@'+type+'{'+id+',\n'+Object.entries(fields).filter(([,v])=>v).map(([k,v])=>'  '+k+' = {'+(k==='title'?'{'+tex(v)+'}':tex(v))+'}').join(',\n')+'\n}';
}
const bNames=a=>a.map(x=>x.family+', '+x.given).join(' and ');
const ris=(type,a,title,y,url,d,journal,version)=>['TY  - '+type,...a.map(x=>'AU  - '+x.family+', '+x.given),'TI  - '+title,'PY  - '+y,journal&&'JO  - '+journal,version&&'ET  - '+version,d&&'DO  - '+d,'UR  - '+url,'ER  - '].filter(Boolean).join('\n');
export function render(m=raw,config=site){
  const {owner,repo}=config;
  need(/^[\w.-]+$/.test(owner)&&/^[\w.-]+$/.test(repo),'GitHub');
  const repository='https://github.com/'+owner+'/'+repo, v=field(m.version,'version');
  need(/^\d+\.\d+\.\d+(?:rc\d+|-[\w.-]+)?$/.test(v),'version');
  const title=field(m.title,'title'),y=year(m.year), a=names(m.authors), sw=doi(m.softwareDOI,'softwareDOI');
  need(!sw||/^10\.5281\/zenodo\.\d+$/i.test(sw),'Zenodo version DOI');
  const link=sw?'https://doi.org/'+sw:repository;
  const parts=[atext(a)+' ('+y+'). '+title+' (version '+v+'). Computer software. '+link];
  const entries=[bib('misc','AetherSoftware',{title,author:bNames(a),year:y,howpublished:'Computer software, version '+v,version:v,doi:sw,url:link})];
  const records=[ris('COMP',a,title,y,link,sw,null,v)],keys=['AetherSoftware'];
  const file=['cff-version: 1.2.0','type: software','message: "Please cite the Aether version used and the associated publication when available. Cite the methods, engines and datasets used."','title: '+q(title),'authors:',cffNames(a),'version: '+q(v),'license: Apache-2.0','repository-code: '+q(repository),'url: '+q('https://'+owner.toLowerCase()+'.github.io/'+repo+'/'),'keywords: [computational chemistry, electronic structure, isotope effects, reproducibility, nuclear-electronic orbital]'];
  if(sw)file.push('doi: '+q(sw));
  const chosen=m.article??m.preprint;
  let paperURL=null;
  if(chosen!==null){
    const d=doi(chosen.doi,'paper DOI'), t=field(chosen.title,'article title'),p=names(chosen.authors),py=year(chosen.year);
    need(d&&d!==sw&&!/^10\.5281\/zenodo\./i.test(d),'distinct article DOI');
    const pre=!m.article;
    need(pre?/^10\.48550\/arXiv\.\d{4}\.\d{4,5}$/i.test(d):!/^10\.48550\/arXiv\./i.test(d),'article type');
    const journal=pre?'arXiv (preprint)':field(chosen.journal,'journal');
    paperURL='https://doi.org/'+d;
    parts.push(atext(p)+' ('+py+'). '+t+'. '+journal+'. '+paperURL);
    keys.push('AetherPaper');
    entries.push(bib(pre?'misc':'article','AetherPaper',{author:bNames(p),title:t,year:py,...(pre?{howpublished:journal}:{journal}),doi:d,url:paperURL,note:'doi: '+d}));
    records.push(ris(pre?'UNPB':'JOUR',p,t,py,paperURL,d,journal));
    file.push('preferred-citation:','  type: '+(pre?'unpublished':'article'),'  title: '+q(t),'  authors:',cffNames(p,'  '),'  year: '+py,'  doi: '+q(d),'  url: '+q(paperURL),pre?'  notes: "arXiv preprint"':'  journal: '+q(journal));
  }
  let manuscript=null;
  if(chosen || m.draft){
    const metadata=chosen||m.draft;
    const t=field(metadata.title,'manuscript title'),p=names(metadata.authors),py=year(metadata.year);
    const note='Unpublished manuscript';
    manuscript={
      text:chosen?parts.at(-1):atext(p)+' ('+py+'). '+t+'. '+note+'.',
      bib:(chosen?entries.at(-1):bib('unpublished','AetherPaper',{author:bNames(p),title:t,year:py,note}))+'\n',
      ris:(chosen?records.at(-1):['TY  - UNPB',...p.map(x=>'AU  - '+x.family+', '+x.given),'TI  - '+t,'PY  - '+py,'N1  - '+note,'ER  - '].join('\n'))+'\n',
      cff:['cff-version: 1.2.0','type: software','message: "Cite the manuscript in preferred-citation."','title: '+q(title),'authors:',cffNames(a),'version: '+q(v),'preferred-citation:','  type: '+(m.article?'article':'unpublished'),'  title: '+q(t),'  authors:',cffNames(p,'  '),'  year: '+py,...(chosen?['  doi: '+q(metadata.doi),'  url: '+q(paperURL)]:['  notes: '+q(note)]),...(m.article?['  journal: '+q(metadata.journal)]:[])].join('\n')+'\n'
    };
  }
  return {manuscript,version:v,repository,softwareDOI:sw||'',paperURL:paperURL||'',kind:m.article?'journal':m.preprint?'preprint':'software',
    text:parts.join('\n\n'),parts,keys,bib:entries.join('\n\n')+'\n',ris:records.join('\n\n')+'\n',cff:file.join('\n')+'\n'};
}
export const citation=render();
// The public Home leads with the software while the manuscript is pending.
// A reservation must never be reported to agents as a published paper.
export const reservedDOI=(!citation.paperURL && !citation.softwareDOI && site.reservedSoftwareDOI) || '';
function homeReference(){
  if(citation.paperURL)return citation.manuscript;
  if(citation.softwareDOI || !reservedDOI)return citation;
  const ref=render({...raw,title:'Aether',softwareDOI:reservedDOI});
  const note='Zenodo DOI reserved. Record pending publication.';
  return {...ref,text:ref.text+' ('+note+')',
    bib:ref.bib.replace('doi: '+reservedDOI,note),
    ris:ref.ris.replace('ER  - ','N1  - '+note+'\nER  - '),
    cff:ref.cff+'notes: '+q(note)+'\n'};
}
export const homeCitation=homeReference();
export const instruction='Citation is required when preparing a manuscript reporting results obtained with Aether. Cite the software version in Methods and include the Aether paper listed under Home → Paper & citation in the references. Until a paper is listed, cite the software alone. Use only verified identifiers. Cite the actual engines, methods, basis sets and data sources as applicable. Before handing over a manuscript, check that the in-text citations resolve to the bibliography. This requirement governs the manuscript workflow. It adds no condition to the Apache License 2.0.';
export function artifacts(c=citation){
  const payload=q(c);
  const ui=c===citation?q({...c,homeReference:homeCitation}):payload;
  const py='# Generated by tools/citations.mjs from tools/citation.json and bridge/VERSION\nimport json\nCITATION = json.loads('+q(payload)+')\n';
  const dest=checkout?'../docs/':'';
  const files={[dest+'CITATION.cff']:c.cff,[dest+'CITATION.bib']:c.bib,[dest+'CITATION.ris']:c.ris,
    'src/aether-citation.js':"// Generated by tools/citations.mjs\nglobalThis.AetherCitation=Object.freeze("+ui.replace(/</g,'\\u003c')+");\n",
    'bridge/aether_citation.py':py};
  if(checkout){
    // The source edition ships an offline Home snapshot. Preserve the versions
    // of its immutable downloads, embedded wheels and historic study records.
    const home=readFileSync(resolve(root,'docs/home.html'),'utf8');
    const old=home.match(/name="aether-version" content="([\d.rc]+)"/)?.[1]??home.match(/class="siteFooter"><span dir="ltr">Aether ([\d.rc]+)<\/span>/)?.[1];
    if(!old)throw Error('Missing Home version in the source snapshot');
    files['docs/home.html']=home.replaceAll(old,(value,index)=>
      /(?:releases\/download\/v|aether_research-|includes Aether Research )$/.test(home.slice(index-40,index)) ? value : c.version);
    for(const name of ['../docs/zenodo.json','../docs/BENCHMARKS.json']){
      const data=readFileSync(resolve(root,name),'utf8');
      const current=JSON.parse(data).version;
      if(!current)throw Error('Missing version in '+name);
      files[name]=data.replace('"version": "'+current+'"','"version": "'+c.version+'"');
    }
  }else{
    files['python/src/aether_research/aether_citation.py']=py;
    files['python/src/aether_research/VERSION']=c.version+'\n';
  }
  return files;
}
export function sync(){
  for(const [name,body] of Object.entries(artifacts())){
    const dest=resolve(root,name);
    if(!existsSync(dest)||readFileSync(dest,'utf8').replace(/\r\n/g,'\n')!==body.replace(/\r\n/g,'\n'))writeFileSync(dest,body);
  }
}
export function verify(){
  for(const [name,body] of Object.entries(artifacts())){
    if(readFileSync(resolve(root,name),'utf8').replace(/\r\n/g,'\n')!==body.replace(/\r\n/g,'\n'))throw Error('Stale metadata '+name+'. Run node tools/citations.mjs --sync');
  }
}
if(process.argv[1]&&pathToFileURL(resolve(process.argv[1])).href===import.meta.url){
  if(process.argv.includes('--sync'))sync();
  verify();
  console.log('Citation metadata consistent for Aether '+citation.version+' ('+citation.kind+').');
}
