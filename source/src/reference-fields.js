// Published scalar fields open through the same CUBE renderer as user files.
// Only the authors' orbital values are loaded. No SCF result is fabricated.
'use strict';
const ReferenceFields=(()=>{
  const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const dataset='https://doi.org/10.5281/zenodo.15495263';
  const license='https://creativecommons.org/licenses/by/4.0/';
  const authors='Igor Rončević, Alberto Baiardi & Fabian Paschke';
  const records=[{
    id:'c13cl2-attachment',name:'C₁₃Cl₂ · Dyson',grid:attachmentGrid,iso:.012,
    title:()=>t('Dyson orbital · electron attachment','Dyson 軌道 · 電子付着'),
    detail:()=>t('An electron joins the neutral ring. The colors show opposite signs of the wave.','中性の輪が電子を1個受け取るときの波です。2色は波の正と負を表します。'),
    method:'MS-CASPT2 · S9A',authors,dataset,license,
    source:'attachment.cube',article:'https://doi.org/10.1126/science.aea3321',
    // Look along the normal to the ring, with the chlorine pair horizontal.
    angle:[.61-Math.PI/2,.12-Math.PI/2,-Math.PI/2],
    style:{palette:'red',skin:'glass',opacity:.83}
  }];
  const find=id=>records.find(r=>r.id===id);
  const current=()=>find(studio.cube?.reference);
  function linked(){
    return find(new URLSearchParams(location.hash.slice(1)).get('field')||
      document.querySelector('meta[name="aether-field"]')?.content);
  }
  function open(record){
    const {base64,atoms,delta,origin,counts,minIso}=record.grid;
    const raw=atob(base64),bytes=Uint8Array.from(raw,c=>c.charCodeAt(0));
    const field=new Float32Array(bytes.buffer);
    if(new Uint8Array(new Uint16Array([1]).buffer)[0]!==1){
      const dv=new DataView(bytes.buffer);
      for(let i=0;i<field.length;i++)field[i]=dv.getFloat32(i*4,true);
    }
    if(field.length!==counts.reduce((n,x)=>n*x,1))throw Error('Incomplete orbital grid');
    const cube={kind:'cube',atoms,origin,delta,counts,field,minIso,reference:record.id,
      style:{...view.surface,...record.style,density:false},
      credit:['Aether · '+record.source+' · '+record.authors+' · '+record.dataset,
        'CC BY 4.0 '+record.license+' · cropped Float32 grid · bohr, a.u.']};
    openCube(cube,record.name,{angle:record.angle,iso:record.iso});
  }
  function cards(){
    return '<div class="list" translate="no">'+records.map(r=>choice('referenceGrid','',esc(r.name)+' · '+r.method,
      esc(r.title())+' · Zenodo · CC BY 4.0','data-field="'+r.id+'"')).join('')+'</div>';
  }
  function info(r){
    const link=(url,title)=>'<a target="_blank" rel="noopener noreferrer" href="'+url+'">'+title+'</a>';
    return '<div class="orbReference" translate="no">'+
      btn('surfaceView',esc(r.title()),'','chip','data-id="cube"')+
      '<p>'+esc(r.detail())+'</p><small>'+r.method+' · '+link(r.article,t('Paper','論文'))+' · '+link(r.dataset,'Zenodo')+
      '<br>'+esc(r.source)+' · '+t('Cropped grid','格子外周を切り取り')+'<br>'+esc(r.authors)+' · '+link(r.license,'CC BY 4.0')+'</small></div>';
  }
  actions.referenceGrid=el=>open(find(el.dataset.field));
  return {current,open,linked,find,info,cards};
})();
