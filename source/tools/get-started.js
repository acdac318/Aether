let startPanel=matchMedia('(max-width:640px)').matches?'mobile':'pc';
function syncStartVideo(){
  for(const video of by('start').querySelectorAll('video')){
    if(location.hash!=='#start'||video.dataset.clip!==startPanel){video.pause();continue}
    if(video.hasAttribute('src'))continue;
    const clip=startPanel;
    const url=(embedded?window.aetherMediaBase||'./':'./')+'aether-start-'+clip;
    video.poster=url+'.jpg';
    video.onerror=()=>{video.hidden=true;video.nextElementSibling.hidden=false};
    video.src=url+'.mp4';
    const track=video.querySelector('track');
    // File origin caption loads are blocked by browsers. Inline an identical VTT instead.
    const code=lang.value;
    track.srclang=code;
    track.label=lang.selectedOptions[0].textContent;
    track.default=true;
    track.src='data:text/vtt;charset=utf-8,'+encodeURIComponent(startCaptions[code][clip]);
    track.track.mode='showing';
  }
}
function oneCell(){
  const code=starterBook.cells.filter(c=>c.cell_type==='code').map(c=>c.source.join(''));
  return [
    '# Environment setup · run this entire cell on a CPU runtime',
    code[0],code[1],code[2],
    'from ipywidgets import Tab, Output',
    'from IPython.display import display',
    'tabs = Tab(children=[Output() for _ in range(4)])',
    'for i, (title, text) in enumerate([',
    '    ("Environment setup", "Aether · CPU · RHF/STO-3G"),',
    '    ("Install", "!pip install -q ./" + wheel.name),',
    '    ("Import", "import aether as ae\\nAether " + ae.__version__),',
    '    ("First calculation", "H₂ at " + str(distance) + " Å\\n" + ("Energy (Ha) " + str(result["energy"]) if result["converged"] else "SCF did not converge"))',
    ']):',
    '    tabs.set_title(i, title)',
    '    tabs.children[i].append_stdout(text)',
    'tabs.selected_index = 3',
    'display(tabs)'
  ].join('\n');
}
async function copyStarterText(content,manual){
  try{await navigator.clipboard.writeText(content)}
  catch{
    manual.value=content;
    manual.hidden=false;
    manual.select();
    try{if(!document.execCommand('copy'))return false}
    catch{return false}
  }
  manual.hidden=true;
  return true;
}
let homeCopyTimer;
function renderGettingStarted(code){
  const el=by('start'),t=startLocales[code]||startLocales.en;
  const old=el.querySelector('video[data-clip="'+startPanel+'"]');
  const playhead=old?.currentTime||0,resume=old&&!old.paused;
  for(const v of el.querySelectorAll('video'))v.pause();
  const prompt=t.prompt;
  const ask=by('homeAskAI'),label=by('homeAskLabel'),status=by('homeAskStatus'),manual=by('homeAskManual');
  function resetAsk(){
    ask.classList.remove('isCopied');
    label.textContent=t.askAI;
    status.textContent='';
  }
  clearTimeout(homeCopyTimer);
  resetAsk();
  ask.hidden=false;
  ask.title=t.copyPrompt;
  manual.setAttribute('aria-label',t.copyManually);
  manual.hidden=true;
  ask.onclick=async()=>{
    clearTimeout(homeCopyTimer);
    const ok=await copyStarterText(prompt,manual);
    if(lang.value!==code)return;
    resetAsk();
    if(!ok){status.textContent=t.copiedSelection;return}
    ask.classList.add('isCopied');
    label.textContent=t.promptDone;
    status.textContent=t.copiedPrompt;
    homeCopyTimer=setTimeout(resetAsk,2800);
  };
  const action=(id,label)=>'<button class="btn primary" data-action="'+id+'">'+label+'</button>';
  const water='<a class="btn primary" data-app href="./Aether.html#tutorial=water">'+t.water+'</a>';
  const web=[
    t.build,
    t.run];
  const group=[
    ['pc',t.pcLabel,t.pcTitle,[t.pcInstructions,...web],water],
    ['mobile',t.mobileLabel,t.mobileTitle,[t.mobileInstructions,...web],water],
    ['ai',t.agent,t.agentTitle,[
      t.install,
      t.folder,
      t.send],
      action('prompt',t.copyPrompt)+'<a class="ovLink" href="'+(embedded||!online?'#for-ai':'./for-ai.html')+'">'+t.setup+' →</a>','<p class="ovPrompt">'+prompt+'</p>'],
    ['desktop',t.desktop,t.desktopTitle,[
      t.choose,
      t.unzip,
      t.calculate],
      '<a class="btn primary" href="#download-app">'+t.download+'</a>',canDownload?'':'<p class="ovPrompt">'+dict().pending+'</p>'],
    ['colab','Google Colab',t.colabTitle,[
      t.save,
      t.upload,
      t.rerun],
      action('book',t.saveNotebook)+action('cell',t.copyAll)+'<a class="ovLink" target="_blank" rel="noopener" href="https://colab.research.google.com/">Google Colab →</a>',
      '<p class="ovPrompt">'+t.notebookHelp+'</p>']
  ];
  el.innerHTML=overviewTitle(code,1)+'<div class="ovBody" lang="'+code+'" dir="'+(code==='ar'?'rtl':'ltr')+'"><div class="ovModes">'+group.map(([id,label])=>'<button data-mode="'+id+'" aria-controls="watch-'+id+'">'+label+'</button>').join('')+'</div>'+
    group.map(([id,label,title,steps,actions,note=''])=>'<section class="ovWatch" id="watch-'+id+'" hidden><div><video playsinline controls preload="none" aria-label="'+label+'" data-clip="'+id+'"><track kind="captions" srclang="en" label="English"></video><p hidden>'+t.noVideo+'</p></div><div><h2>'+title+'</h2><ol>'+steps.map(step=>'<li>'+step+'</li>').join('')+'</ol><div class="ovActions">'+actions+'</div>'+note+'</div></section>').join('')+
    '<div id="ovFeedback" role="status"></div><textarea aria-label="'+t.copyManually+'" id="ovManual" dir="auto" hidden readonly></textarea>'+
    '<div class="ovEnd"><h2>'+t.next+'</h2><div class="ovActions">'+ovLink('mobius',t.ring)+'<a class="ovLink" href="#for-human">'+t.tutorials+' →</a></div></div></div>';
  function showStart(id){
    startPanel=id;
    for(const b of el.querySelectorAll('[data-mode]')){
      const show=b.dataset.mode===id;
      b.setAttribute('aria-pressed',String(show));
      by('watch-'+b.dataset.mode).hidden=!show;
    }
    by('ovFeedback').textContent='';
    by('ovManual').hidden=true;syncStartVideo();
  }
  el.onclick=async e=>{
    const button=e.target.closest('button');
    if(!button)return;
    if(button.dataset.mode)return showStart(button.dataset.mode);
    const kind=button.dataset.action;
    if(kind==='book'){
      const a=document.createElement('a');
      a.href=URL.createObjectURL(new Blob([JSON.stringify(starterBook,null,1)+'\n'],{type:'application/x-ipynb+json'}));
      a.download='Aether_Start.ipynb';a.click();setTimeout(()=>URL.revokeObjectURL(a.href),10000);return;
    }
    if(kind!=='prompt'&&kind!=='cell')return;
    const content=kind==='prompt'?prompt:oneCell(),manual=by('ovManual'),msg=by('ovFeedback');
    const ok=await copyStarterText(content,manual);
    msg.textContent=ok?(kind==='cell'?t.copiedCell:t.copiedPrompt):t.copiedSelection;
  };
  showStart(startPanel);
  if(playhead && location.hash==='#start'){
    const current=el.querySelector('video[data-clip="'+startPanel+'"]');
    current.currentTime=playhead;
    if(resume)current.play().catch(()=>{ /* keep the play button available */ });
  }
}
