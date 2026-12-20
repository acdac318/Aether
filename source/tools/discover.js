// All catalogue text goes through textContent, including user-supplied local data.
function discover(problems,packages){
  const el=(name,content,cls)=>{
    const node=document.createElement(name);
    if(content!=null)node.textContent=content;
    if(cls)node.className=cls;
    return node;
  };
  const dl=(name,data)=>{
    const a=el('a');a.download=name;
    a.href=URL.createObjectURL(new Blob([JSON.stringify(data,null,2)],{type:'application/json'}));
    a.click();setTimeout(()=>URL.revokeObjectURL(a.href),60000);
  };
  const japanese=()=>lang.value==='ja';
  const tagNames={quantum:'量子計算',methods:'手法・アルゴリズム',light:'光化学',organic:'有機',materials:'材料',biology:'生物',experiment:'実験',dynamics:'動力学',spectra:'分光',catalysis:'触媒',web:'Web',desktop:'PC',hpc:'スパコン'};
  const tagName=x=>japanese()&&tagNames[x]||x;
  function setup(id,data,tags,render,getTags){
    const panel=by(id),input=panel.querySelector('input[type=search]'),filter=panel.querySelector('select'),results=panel.querySelector('.entries');
    const prev=panel.querySelector('.prev'),next=panel.querySelector('.next'),stats=panel.querySelector('output');
    let page=0,rows=[],matching=[];
    const size=12;
    function draw(){
      results.replaceChildren();
      const from=page*size,to=Math.min(from+size,matching.length);
      for(let i=from;i<to;i++)results.append(render(matching[i]));
      if(!matching.length)results.append(el('p',dict().empty));
      stats.textContent=(matching.length?from+1+'–'+to:'0')+' / '+matching.length;
      prev.hidden=next.hidden=matching.length<=size;
      prev.disabled=!page;next.disabled=to>=matching.length;
    }
    function update(){
      const words=input.value.toLowerCase().normalize('NFKC').trim().split(/\s+/);
      matching=rows.filter(r=>(!filter.value||r.tags.includes(filter.value))&&words.every(w=>r.text.includes(w))).map(r=>r.item);
      page=0;draw();
    }
    function refresh(){
      const value=filter.value;
      filter.replaceChildren(new Option(dict().all,''));
      for(const tag of tags())filter.add(new Option(tagName(tag),tag));
      filter.value=value;filter.setAttribute('aria-label',dict().topics);
      input.setAttribute('aria-label',dict().search);input.placeholder=dict().search;
      rows=data.map(item=>{
        const tags=getTags(item);
        return {item,tags,text:(JSON.stringify(item)+' '+tags.map(tagName).join(' ')).normalize('NFKC').toLowerCase()};
      });
      update();
    }
    prev.onclick=()=>{page--;draw();panel.scrollIntoView()};
    next.onclick=()=>{page++;draw();panel.scrollIntoView()};
    input.oninput=filter.onchange=update;
    panel.querySelector('.json').onclick=()=>dl('aether-'+id+'.json',matching);
    lang.addEventListener('change',refresh);refresh();
    return refresh;
  }
  const distinct=(arr,fn)=>[...new Set(arr.flatMap(fn))].sort();
  // Match by identifier so filtering and reordering the catalogue do not affect shortcuts.
  const related={
    '10.1038/s41467-023-37587-6':'assqd','10.1103/PhysRevResearch.4.033154':'kernel',
    '10.1073/pnas.2203533119':'assqd','10.1073/pnas.1619152114':'assqd',
    '10.1063/1.4937771':'curve','10.1021/acs.jctc.2c00953':'barrier',
    '10.1063/5.0151544':'neo','10.1002/cphc.201601244':'photo',
    '10.1021/acs.jpclett.6c01200':'photo','10.1038/s41467-024-46406-5':'emission',
    '10.1021/acs.jpca.0c08440':'photo','10.1063/1.4808442':'emission',
    '10.1038/ncomms9246':'emission','10.1002/cplu.202400591':'water',
    '10.1038/s41586-023-06008-5':'pcet','10.1021/acs.jpclett.3c02589':'spectra',
    '10.1038/s41467-020-20066-7':'interface','10.1038/s41563-025-02456-8':'dynamics',
    '10.1038/s41524-025-01855-4':'diamond','10.1021/ol0610486':'ether',
    '10.1063/1.4793557':'isotope','10.1021/acs.jctc.6c01469':'kernel',
    '10.1021/ct100005d':'photo','10.1038/s41467-026-77230-8':'barrier',
    '10.1063/5.0103644':'diamond','10.1063/5.0261000':'assqd'
  };
  setup('problems',problems,()=>distinct(problems,p=>p.tags),p=>{
    const ja=japanese(),box=el('details',null,'entry'),head=el('summary');
    head.append(el('small',p.tags.map(tagName).join('   ·   ')),el('strong',ja?p.ja:p.title),el('p',ja?p.questionJa:p.question));
    const ref=el('a',p.source+' ('+p.year+') · DOI '+p.doi);
    ref.href='https://doi.org/'+p.doi;ref.target='_blank';ref.rel='noopener noreferrer';
    box.append(head,el('h3',dict().first),el('p',ja?p.firstJa:p.first),el('h3',dict().evidence),el('p',ja?p.evidenceJa:p.evidence),ref);
      if(related[p.doi]){
        const shortcut=el('a',overviewLocales[lang.value].tutorial+' →','ovRelated');
        shortcut.href='#topic-'+related[p.doi];
        box.append(shortcut);
      }
      const example=p.first.match(/\bH2\/(curve|vqe:1024)\b/);
    if(example&&!embedded){
      const action=el('a',dict().web+' · '+example[0]);
      action.href=app+'#run='+example[0];box.append(action);
    }
    return box;
  },p=>p.tags);
  const pkgTags=p=>[p.kind,p.category,...p.tags];
  setup('packages',packages,()=>distinct(packages,pkgTags),p=>{
    const box=el('section',null,'entry');
    box.append(el('small',p.category+'   ·   '+p.kind+'   ·   v'+p.version),el('h2',p.name),el('p',p.description),el('p',[p.authors?.join(', '),p.license,p.doi].filter(Boolean).join('  ·  ')),el('code','SHA-256  '+p.manifestSHA256));
    return box;
  },pkgTags);
}
