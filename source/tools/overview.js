// Static-site sections share the Home language switch and its ordinary workspace links.
const overviewNames={
  en:['Features','Get started'],ja:['特徴','はじめ方'],ko:['특징','시작하기'],zh:['功能','快速入门'],'zh-TW':['功能','開始使用'],
  de:['Funktionen','Einstieg'],fr:['Fonctionnalités','Démarrer'],es:['Funciones','Primeros pasos'],ar:['المزايا','البدء'],hi:['विशेषताएँ','शुरुआत']
};
function overviewTitle(code,index){
  const label=(overviewNames[code]||overviewNames.en)[index];
  by(index?'navStart':'navFeatures').textContent=label;
  return '<a class="back" href="#home">← '+dict().home+'</a><h1>'+label+'</h1>';
}
function ovSteps(steps){
  return '<ol class="ovFlow">'+steps.map((s,i)=>'<li style="--i:'+i+'"><small dir="ltr">0'+(i+1)+'</small><span>'+s+'</span></li>').join('')+'</ol>';
}
function ovLink(id,label){
  return '<a class="ovLink" data-app href="./Aether.html#tutorial='+id+'">'+label+' <span>→</span></a>';
}
function ovBrands(){
  const names=['ChatGPT','Claude','Grok','Muse'];
  return '<figure class="ovBrands"><div dir="ltr">'+
    names.map((name,i)=>'<div><span aria-hidden="true">'+ovImages.brands[i]+'</span>'+name+'</div>').join('')+
    '</div></figure>';
}
function ovTable(head,rows){
  const cells=(tag,row)=>row.map(v=>'<'+tag+'>'+v+'</'+tag+'>').join('');
  return '<div class="ovNumbers"><table dir="ltr"><thead><tr>'+cells('th',head)+'</tr></thead><tbody>'+
    rows.map(row=>'<tr>'+cells('th',row.slice(0,1))+cells('td',row.slice(1))+'</tr>').join('')+'</tbody></table></div>';
}
function renderOverview(code){
  const el=by('features'),t=overviewLocales[code];
  const photo=excitationData;
  const topics=[
    ['ai',[t.plan,t.save,t.resume],null,[]],
    ['quantum',[t.build,t.method,t.simulate],null,['mobius','assqd','kernel']],
    ['photo',[t.before,t.light,t.spectrum],['Formaldehyde','CH₂O'],['photo','emission']],
    ['nuclei',[t.mass,t.change,t.compare],['Water','H₂O → D₂O'],['pcet','water','isotope','neo']],
    ['solid',[t.crystal,t.gap,t.experiment],['LiH','LiH → LiD'],['diamond']]
  ];
  function evidence(id){
    const details=(title,content)=>'<details class="ovCompare"><summary>'+t.results+' · <bdi>'+title+'</bdi></summary>'+content+'</details>';
    if(id==='ai')return details('Agent Usability','<div class="ovStudyGrid">'+ovMap(t)+ovTokens(t)+'</div>');
    if(id==='photo')return details('CH₂O · UV-Vis',
      ovTable(['eV','Aether · CIS','PySCF · TDA'],photo.cis.map(([v],i)=>['S'+'₁₂₃₄₅'[i],v.toFixed(8),photo.tda[i][0].toFixed(8)]))+
      '<div class="ovConditions" dir="ltr">RHF/STO-3G · Node '+photo.node+' (ARM64) · PySCF '+photo.pyscf+' (x64)</div>');
    if(id==='nuclei')return details('ΔE (D − H) · eV / H',
      ovTable(['eV / H','Aether','CP2K'],[['H₂O','−0.252777','−0.252237'],['LiH','−0.241167','−0.241144'],['Ice Ic','−0.240888','−0.240254']]));
    if(id==='solid')return details('LiH · LiD · 2 K',
      ovTable(['eV','Aether',t.optical],gapPairs.map(([v,ref],i)=>[gapSystems[i],v.toFixed(5),ref.toFixed(5)]))+
      '<div class="ovConditions" dir="ltr">18³ · GTH-TZVP　|　'+t.match+' = 100 × (1 − |E − Eₑₓₚ| / Eₑₓₚ)</div>');
    return '';
  }
  function shortcuts(lessons){
    const methods={assqd:'AS-SQD',kernel:'VQE',photo:'UV-Vis',pcet:'PCET',neo:'NEO'};
    if(!lessons.length)return '<nav class="ovTopics"><a href="#start" data-start-ai>'+startLocales[code].agentTitle+' →</a><a href="#for-ai">'+dict().ai+' →</a></nav>';
    return '<nav class="ovTopics" aria-label="'+t.tutorial+'">'+lessons.map(id=>'<a href="#topic-'+id+'">'+t['link_'+id]+(methods[id]?' · '+methods[id]:'')+' →</a>').join('')+'</nav>';
  }
  function section([id,steps,model,lessons],i){
    const molecule=model?'<div class="ovModel" data-model="'+model[0]+'" aria-hidden="true"></div><bdi dir="ltr">'+model[1]+'</bdi>':'';
    const visual=id==='ai'?ovBrands():id==='quantum'?'<div class="ovMachine" aria-hidden="true">'+ovImages.computer+'</div>':molecule;
    const chart=id==='photo'?ovTimes(t):id==='solid'?ovAgreement(t):'';
    return '<section id="ov-'+id+'" tabindex="-1"><div class="ovSplit"><div class="ovVisual">'+visual+'</div><div class="ovResult">'+
      '<div class="ovKicker"><span><bdi>0'+(i+1)+'</bdi>　'+t[id+'Result']+'</span><button data-up aria-label="'+t.contents+'">↑</button></div>'+
      '<h2>'+t[id]+'</h2>'+ovSteps(steps)+shortcuts(lessons)+chart+
      '</div></div>'+evidence(id)+'</section>';
  }
  el.innerHTML=overviewTitle(code,0)+'<div class="ovBody"><div class="ovIndex"><div class="ovBrand" dir="ltr">'+ovImages.mark+'Aether</div><div>'+
    topics.map(([id],i)=>'<button data-jump="'+id+'"><small>0'+(i+1)+'</small>'+t[id]+'<span>↓</span></button>').join('')+'</div></div>'+
    topics.map(section).join('')+'<div class="ovEnd"><a class="btn primary" href="#start">'+overviewNames[code][1]+' →</a></div></div>';
  playOverview(el);
  el.onclick=e=>{
    if(e.target.closest('[data-start-ai]'))by('start').querySelector('[data-mode=ai]').click();
    const b=e.target.closest('button');
    if(!b)return;
    const dest=b.dataset.jump?by('ov-'+b.dataset.jump):el.querySelector('[data-jump]');
    dest.focus({preventScroll:true});
    (b.dataset.jump?dest:el).scrollIntoView({behavior:matchMedia('(prefers-reduced-motion: reduce)').matches?'instant':'smooth'});
  };
}
