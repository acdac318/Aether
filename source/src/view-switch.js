// Segmented-control motion study adapted for Aether. Selection follows the
// renderer, including keyboard actions and calculations which cannot yet run.
const viewSwitch=(()=>{
  const group=document.querySelector('#stage .tabs'),legend=document.querySelector('#legend');
  const buttons=Array.from(group.querySelectorAll('button[data-key]'));
  const pill=document.createElement('span');
  pill.className='viewSelection';pill.setAttribute('aria-hidden','true');group.prepend(pill);
  const reduce=matchMedia('(prefers-reduced-motion: reduce)');
  const style=getComputedStyle(group);
  function spring(token,initial){
    const [k,c]=style.getPropertyValue(token).trim().split(/\s+/).map(Number);
    return {k,c,at:initial,to:initial,v:0};
  }
  const left=spring('--view-position',0),width=spring('--view-position',0),caption=spring('--view-caption',1);
  const reset=(s,x)=>{s.at=s.to=x;s.v=0};
  function advance(s,dt){
    s.v+=((s.to-s.at)*s.k-s.c*s.v)*dt;
    s.at+=s.v*dt;
  }
  let selected,frame=0,last,content='',pending=0;
  function paint(){
    // Constrain both edges, including the stretch, on interrupted moves.
    const inset=Math.min(...buttons.map(b=>b.offsetLeft));
    const end=Math.max(...buttons.map(b=>b.offsetLeft+b.offsetWidth));
    const w=Math.max(0,Math.min(width.at,end-inset));
    const x=Math.max(inset,Math.min(end-w,left.at));
    const room=Math.max(0,Math.min(x-inset,end-w-x));
    const stretch=Math.min(.065,Math.abs(left.v)/6500,2*room/Math.max(1,w));
    pill.style.width=w+'px';
    pill.style.transform='translateX('+x+'px) scale('+(1+stretch)+','+(1-stretch/2)+')';
    const c=caption.at,fade=1-Math.max(0,Math.min(1,c));
    legend.style.opacity=fade?String(1-fade):'';
    legend.style.translate=fade?'0 '+(c<0?-c*10:-6*fade)+'px':'';
    legend.style.filter=fade?'blur('+(4*fade)+'px)':'';
  }
  function tick(now){
    const dt=Math.max(0,Math.min(1/30,(now-last)/1000));last=now;
    if(pending>0&&(pending-=dt)<=0){
      legend.innerHTML=content;
      caption.at=-.4;caption.to=1;
    }
    const springs=[left,width,caption];
    for(let i=0;i<4;i++)for(const s of springs)advance(s,dt/4);
    if(pending<=0&&springs.every(s=>Math.abs(s.to-s.at)<.001&&Math.abs(s.v)<.01)){
      for(const s of springs)reset(s,s.to);
      frame=0;
    }else frame=requestAnimationFrame(tick);
    paint();
  }
  function fit(){
    cancelAnimationFrame(frame);frame=0;
    if(pending>0)legend.innerHTML=content;
    pending=0;reset(caption,1);
    pill.hidden=!selected;
    if(selected){
      reset(left,selected.offsetLeft);
      reset(width,selected.offsetWidth);
    }
    paint();
  }
  function sync(html){
    const next=buttons.find(b=>b.classList.contains('active'));
    content=html;
    if(!next||!selected||reduce.matches||!group.offsetWidth){
      selected=next;legend.innerHTML=content;fit();
    }else if(next!==selected){
      selected=next;
      left.to=next.offsetLeft;width.to=next.offsetWidth;
      pending=.14;caption.to=0;
      if(!frame){last=performance.now();frame=requestAnimationFrame(tick)}
    }else if(pending<=0)legend.innerHTML=content;
  }
  const observer=new ResizeObserver(fit);
  observer.observe(group);
  for(const b of buttons)observer.observe(b);
  reduce.addEventListener('change',fit);
  group.addEventListener('keydown',event=>{
    const i=buttons.indexOf(event.target);
    if(i<0||event.ctrlKey||event.metaKey||event.altKey)return;
    const step=getComputedStyle(group).direction==='rtl'?-1:1;
    const index={Home:0,End:buttons.length-1,ArrowLeft:i-step,ArrowRight:i+step}[event.key];
    if(!Number.isInteger(index))return;
    event.preventDefault();event.stopPropagation();
    const target=buttons[(index+buttons.length)%buttons.length];
    target.focus({preventScroll:true});target.click();
  });
  return {sync};
})();
