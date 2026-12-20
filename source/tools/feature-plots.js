// Home uses the same comparison points as docs/lih-screened.md (18³, GTH-TZVP).
// Calculate the isotope difference and percent agreement from the eV pairs.
const gapPairs=[[4.96118,4.992],[5.09486,5.095]];
gapPairs.push(gapPairs[1].map((x,i)=>x-gapPairs[0][i]));
const gapSystems=['LiH','LiD','D − H'];

function ovVertical({axis,labels,values,scale,format=String}){
  const ticks=Array.from({length:5},(_,i)=>'<span style="bottom:'+i*25+'%">'+scale*i/4+'</span>').join('');
  const bars=values.map((v,i)=>'<div class="ovColumn" style="--i:'+i+';--height:'+(100*v/scale)+'%">'+
    '<div class="ovAmount"><i></i><b>'+format(v)+'</b></div><span>'+labels[i]+'</span></div>').join('');
  return '<figure class="ovChart" dir="ltr"><figcaption dir="auto">'+axis+'</figcaption>'+
    '<div class="ovPlot"><div class="ovTicks" aria-hidden="true">'+ticks+'</div>'+bars+'</div></figure>';
}
function ovAgreement(t){
  const values=gapPairs.slice(0,2).map(([v,ref])=>100*(1-Math.abs(v-ref)/ref));
  return ovVertical({axis:t.match+' (%)',labels:gapSystems.slice(0,2),values,scale:100,
    format:v=>v>99.99&&v<100?'&gt;99.99%':v.toFixed(2)+'%'});
}
function ovTimes(t){
  const values=excitationData.warmMS.map(v=>[...v].sort((a,b)=>a-b)[Math.floor(v.length/2)]);
  return ovVertical({axis:t.time+' (ms)',labels:['Aether · CIS<br>ARM64','PySCF · '+t.iter+'<br>x64','PySCF · '+t.dense+'<br>x64'],
    values,scale:Math.ceil(Math.max(...values)/100)*100,format:x=>x.toFixed(2)});
}
function ovTokens(t){
  const values=[150,254,293];
  return ovVertical({axis:t.audit+' · '+t.work,labels:['Aether Study<br>+ PySCF','PySCF<br>+ HDF5','PySCF<br>+ JSON'],
    values,scale:300});
}
function ovMap(t){
  return '<figure class="ovMap" dir="ltr">'+
    '<div class="ovAI"><b>AI</b><span aria-label="ChatGPT, Claude, Grok, Muse">'+ovImages.brands.join('')+'</span></div><i></i>'+
    '<div class="ovChannel">MCP &nbsp; / &nbsp; Python API</div><i></i>'+
    '<div class="ovStudy"><b>Aether</b></div><i></i>'+
    '<div class="ovStore"><b dir="auto">'+t.records+'</b><span>JSON &nbsp;·&nbsp; CSV &nbsp;·&nbsp; SVG</span></div></figure>';
}
let ovObserver;
function playOverview(el){
  ovObserver?.disconnect();
  ovObserver=new IntersectionObserver(entries=>{
    for(const e of entries){
      e.target.classList.toggle('ovPlaying',e.isIntersecting);
      if(e.isIntersecting)e.target.classList.add('ovSeen');
    }
  },{threshold:0.12});
  for(const item of el.querySelectorAll('.ovFlow,.ovChart'))ovObserver.observe(item);
}
