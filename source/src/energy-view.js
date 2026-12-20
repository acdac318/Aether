// Unit choices affect presentation only. Always convert from the original Hartree value.
const EnergyView=(()=>{
  const units=['Ha','eV','kcal/mol','kJ/mol'];
  const motion=matchMedia('(prefers-reduced-motion: reduce)');
  const active=new Map();
  const blank='\u2007';
  const display=(v,u)=>num(v*AetherProfile.units[u]);
  function picker(select){
    select.setAttribute('aria-label',globalThis.interfaceLanguage==='ja'?'エネルギー単位':globalThis.localLabel?.('Energy unit')||'Energy unit');
    AetherPicker.attach(select,'unit',(label,from,to)=>spin(label,[{labels:[from,to]}]));
  }
  function stop(el){
    const run=active.get(el);
    if(!run)return;
    active.delete(el);
    for(const wheel of run.wheels)wheel.cancel();
    // Leave the final glyphs in their original boxes. Only remove the
    // off-screen rows and the empty columns that have already closed.
    for(const cell of Array.from(run.line.children)){
      cell.removeAttribute('data-wheel');
      cell.firstElementChild?.remove();
      if(cell.hasAttribute('data-reserve'))cell.remove();
    }
    run.line.classList.remove('erReels');
    el.classList.remove('rolling');
  }
  motion.addEventListener('change',()=>{if(motion.matches)for(const el of active.keys())stop(el)});

  // Align by place value, including any carry into a formerly blank column.
  // Only build one turn plus the remainder for large changes (bounded DOM).
  function tracks(a,b){
    const split=s=>s.match(/^([−-]?)(\d+)(?:\.(\d+))?(?:e([+-]?)(\d+))?$/i);
    const from=split(a),to=split(b);
    if(!from||!to)return [];
    const columns=[];
    function mark(previous='',next=''){
      if(previous||next)columns.push({labels:previous===next?[next]:[previous||blank,next||blank]});
    }
    function digits(l,r,f='',g=''){
      const w=Math.max(l.length,r.length),places=Math.max(f.length,g.length);
      const source=l.padStart(w)+f.padEnd(places),target=r.padStart(w)+g.padEnd(places);
      const start=source.replaceAll(' ','0'),end=target.replaceAll(' ','0');
      const direction=start>end?-1:1;
      // Fixed precision adds places such as .000000 to 1 → 10. These are
      // stationary and must not change when the leading digit carries.
      let limit=w+places;
      while(limit>w&&start[limit-1]===end[limit-1])limit--;
      // Prefix differences give the number of ticks at each decimal place.
      // Once large, keep just the final digit to avoid expensive huge rotations.
      let distance=0;
      for(let i=0;i<w+places;i++){
        if(i===w)mark(f?'.':'',g?'.':'');
        distance=distance*10+direction*(Number(end[i])-Number(start[i]));
        if(distance>=20)distance=10+distance%10;
        const before=source[i].trim()||blank,after=target[i].trim()||blank;
        if(!distance||i>=limit){mark(before,after);continue}
        const labels=[before];
        for(let j=1;j<distance;j++)labels.push(String((Number(start[i])+direction*j+20)%10));
        labels.push(after);
        // With a short run the tens wheel of 1 → 10 turns on the last tick,
        // and the reverse borrow is on the first tick of 10 → 1.
        const tailA=Number(start.slice(i+1,limit)),tailB=Number(end.slice(i+1,limit));
        const ticks=Math.abs(tailB-tailA+direction*distance*10**(limit-i-1));
        let first=0,last=1;
        if(distance===1&&ticks>1&&ticks<20){
          last=(direction>0?ticks-tailB:tailA+1)/ticks;
          first=last-1/ticks;
        }
        columns.push({labels,reverse:direction<0,first,last});
      }
    }
    mark(from[1],to[1]);
    digits(from[2],to[2],from[3],to[3]);
    if(from[5]||to[5]){
      mark(from[5]?'e':'',to[5]?'e':'');mark(from[4],to[4]);
      digits(from[5]||'',to[5]||'');
    }
    return columns;
  }
  function roll(el,previous){
    spin(el,tracks(previous,el.textContent));
  }
  function spin(el,columns){
    stop(el);
    if(!columns.length||motion.matches||!el.animate||!el.getClientRects().length)return;
    const line=document.createElement('span'),pending=[];
    line.className='erLine erReels';
    // Each strip travels *to* its resting baseline. A fractional line height
    // can no longer accumulate into a final-frame jump after many turns.
    const timing={duration:300,easing:'cubic-bezier(.11,.81,.22,1)',fill:'both'};
    for(const {labels,reverse,first=0,last=1} of columns){
      const cell=document.createElement('span'),next=labels.at(-1);
      cell.textContent=next===blank?'':next;
      cell.dataset.wheel=(reverse?[...labels].reverse():labels).join('\n');
      line.append(cell);
      if(labels.length===1)continue;
      // The final character is the only selectable text. All earlier rows
      // are generated content and never enter the accessible numeric value.
      const stack=document.createElement('span');
      stack.setAttribute('aria-hidden','true');
      stack.className=reverse?'erBelow':'erAbove';
      const rows=labels.slice(0,-1);
      stack.dataset.rows=(reverse?rows.reverse():rows).join('\n');
      cell.append(stack);
      const start={transform:'translateY('+(reverse?-100:100)*rows.length+'%)'};
      const end={transform:'none'};
      if(next===blank)cell.dataset.reserve=labels[0];
      if(next===blank||labels[0]===blank)cell.className='erResize';
      pending.push({cell,start,end,first,last});
    }
    if(!pending.length)return;
    el.replaceChildren(line);
    el.classList.add('rolling');
    // A font's tabular digit can be narrower than 1ch. Read the actual
    // advances together before starting any animation, including outgoing
    // places. Closing their boxes gradually keeps the sign beside the number.
    for(const {cell,start,end} of pending){
      if(cell.className!=='erResize')continue;
      // Let the glyph determine its exact resting width. An explicit width
      // round-tripped through CSS text can lose a fraction of a pixel per
      // digit. Slide a ceiling over the intrinsic width instead.
      const ceiling=Math.ceil(parseFloat(getComputedStyle(cell).width))+'px';
      const outgoing=cell.hasAttribute('data-reserve');
      start.maxWidth=outgoing?ceiling:'0px';
      end.maxWidth=outgoing?'0px':ceiling;
    }
    const wheels=pending.map(({cell,start,end,first,last})=>{
      const frames=[{...start,offset:0}];
      if(first>0)frames.push({...start,offset:first});
      if(last<1)frames.push({...end,offset:last});
      frames.push({...end,offset:1});
      return cell.animate(frames,timing);
    });
    const run={line,wheels};
    active.set(el,run);
    wheels[0].onfinish=()=>{if(active.get(el)===run)stop(el)};
  }
  function render(box,energy){
    const unit=units.includes(store.units)?store.units:'Ha';
    const value=display(energy,unit);
    const current=box.querySelector('.energyRoll');
    if(current&&box.querySelector('select')?.value===unit&&current.dataset.hartree===String(energy))return;
    if(current)stop(current);
    const number=document.createElement('span'),select=document.createElement('select');
    number.className='energyRoll';number.translate=false;number.dir='ltr';
    number.dataset.hartree=String(energy);number.textContent=value;
    select.id=box.id+'Unit';
    for(const key of units){
      const opt=document.createElement('option');
      opt.label=opt.value=key;select.add(opt);
    }
    select.value=unit;
    select.addEventListener('change',()=>{
      if(store.units===select.value||!units.includes(select.value))return;
      const prior=store.units;
      store.units=select.value;save();sync(prior);
    });
    box.replaceChildren(number,' ',select);
    if(box.id==='energy')box.title=value+' '+unit;
    picker(select);
  }
  function sync(prior){
    if(store.units===prior)return;
    for(const el of document.querySelectorAll('.energyRoll[data-hartree]')){
      const box=el.parentElement,select=box.querySelector('select');
      const value=Number(el.dataset.hartree);
      stop(el);
      el.textContent=display(value,store.units);
      select.value=store.units;picker(select);
      if(box.id==='energy')box.title=el.textContent+' '+store.units;
      if(!box.closest('dialog:not([open])'))roll(el,display(value,prior));
    }
  }
  return {render,picker,sync,roll};
})();
