// Only share the canonical Home URL. Never share a workspace URL, project or query string.
function installShare(home,strings,by,language){
  const panel=by('sharePanel'),open=by('shareOpen'),video=by('shareVideo'),manual=by('shareManual');
  let labels,post,question,attachment,videoURL;
  function refresh(){
    labels=strings[language()]||strings.en;
    const caption=labels[attachment?13:2]+' #Aerther';
    post=caption+'\n'+home;
    question=labels[7]+'\n'+post;
    for(const [id,index] of Object.entries({shareLabel:0,shareTitle:1,shareSave:3,sharePost:4,shareURL:5,shareNative:8}))by(id).textContent=labels[index];
    by('shareClose').setAttribute('aria-label',labels[11]);
    by('shareGuide').textContent=attachment?labels[6]:labels[14]+' '+labels[12];
    by('shareLabel').textContent=attachment?labels[8]:labels[0];
    by('shareTitle').textContent=attachment?labels[8]:labels[1];
    video.setAttribute('aria-label',labels[8]);
    by('shareCaption').textContent=post;
    by('shareMedia').hidden=!attachment;
    panel.classList.toggle('shareLinkOnly',!attachment);
    by('shareNative').hidden=!(navigator.share&&navigator.canShare?.(attachment?{files:[attachment],text:post}:{text:post}));
    if(!attachment)by('shareNative').textContent=labels[0];
    by('shareX').href='https://twitter.com/intent/tweet?'+new URLSearchParams({text:caption,url:home});
    by('shareReddit').href='https://www.reddit.com/submit?'+new URLSearchParams({title:caption,url:home});
    by('shareGmail').href='https://mail.google.com/mail/?'+new URLSearchParams({view:'cm',fs:'1',su:'Aether · #Aerther',body:post});
  }
  refresh();
  if(!by('shareOpen').closest('#filmStudio'))new MutationObserver(refresh).observe(document.documentElement,{attributes:true,attributeFilter:['lang']});
  function message(ok,text){
    by('shareMessage').textContent=labels[ok?9:10];
    manual.hidden=ok;
    if(!ok){manual.value=text;manual.focus();manual.select()}
  }
  async function copy(text){
    try{await navigator.clipboard.writeText(text);message(true,text)}
    catch{
      manual.hidden=false;manual.value=text;manual.focus();manual.select();
      let ok=false;
      try{ok=document.execCommand('copy')}catch{}
      message(ok,text);
    }
  }
  by('shareURL').onclick=()=>copy(home);
  by('sharePost').onclick=()=>copy(post);
  by('shareGPT').onclick=by('shareGemini').onclick=()=>copy(question);
  open.onclick=()=>{
    manual.hidden=true;by('shareMessage').textContent='';
    refresh();
    panel.showModal();
    if(attachment){
      videoURL=URL.createObjectURL(attachment);
      by('shareSave').href=video.src=videoURL;
      by('shareSave').download=attachment.name;
      by('shareSave').textContent=labels[3].replace('MP4',attachment.name.endsWith('mp4')?'MP4':'WebM');
      if(!matchMedia('(prefers-reduced-motion: reduce)').matches)video.play().catch(()=>{});
    }
  };
  by('shareNative').onclick=async()=>{
    try{await navigator.share(attachment?{files:[attachment],text:post}:{text:post})}
    catch(e){if(e.name!=='AbortError')by('shareMessage').textContent=attachment?by('shareSave').textContent:labels[4]}
  };
  by('shareClose').onclick=()=>panel.close();
  function release(){
    if(!videoURL)return;
    video.pause();video.removeAttribute('src');video.load();
    by('shareSave').removeAttribute('href');
    URL.revokeObjectURL(videoURL);videoURL=null;
  }
  panel.addEventListener('close',release);
  panel.addEventListener('click',e=>{
    if(e.target!==panel)return;
    const r=panel.getBoundingClientRect();
    if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)panel.close();
  });
  return {
    ready(blob,format){
      if(!['mp4','webm'].includes(format))return;
      attachment=new File([blob],'Aether.'+format,{type:'video/'+format});
      refresh();open.hidden=false;
    },
    clear(){
      release();attachment=null;open.hidden=true;
      if(panel.open)panel.close();
    }
  };
}
