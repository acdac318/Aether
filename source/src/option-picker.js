// Keep the select as the source of values and dispatch its normal change events.
// The same menu works in a static page and inside a modal workspace dialog.
(()=>{
  const instances=new WeakMap();
  let dismiss;
  const icon=path=>'<svg aria-hidden="true" width="18" height="18" viewBox="0 0 20 20" fill="none" stroke="currentColor" stroke-width="1.65" stroke-linecap="round" stroke-linejoin="round">'+path+'</svg>';
  const globe=icon('<circle cx="10" cy="10" r="8"/><ellipse cx="10" cy="10" rx="3.5" ry="8"/><path d="M2 10h16"/>');
  const chevron=icon('<path d="m5.5 8 4.5 4.5L14.5 8"/>');
  const check=icon('<path d="m3.5 10 4.6 4.5 8.4-9"/>');
  function attach(select,kind,onLabelChange){
    if(instances.has(select)){instances.get(select)();return}
    const unit=kind==='unit',language=!unit&&!select.id.startsWith('os-'),large=select.options.length>18;
    const wrap=document.createElement('span'),button=document.createElement('button');
    const uid=select.id+'Menu';
    wrap.className='aePick '+(unit?'aeUnit':language?'aeLocale':'aeEdition')+(large?' aeFull':'');
    wrap.setAttribute('translate','no');
    button.type='button';button.className='aePickButton';button.id=select.id+'Button';
    button.setAttribute('aria-haspopup','listbox');button.setAttribute('aria-expanded','false');
    button.innerHTML=(language?globe:'')+'<bdi></bdi>'+chevron;
    const labels=Array.from(select.labels||[]);
    select.before(wrap);wrap.append(select,button);
    for(const label of labels)label.htmlFor=button.id;
    select.tabIndex=-1;select.setAttribute('aria-hidden','true');
    const title=opt=>opt?.label.split('　')[0]||'';
    const name=()=>select.getAttribute('aria-label')||'Language';
    function sync(){
      const value=title(select.selectedOptions[0]);
      const label=button.querySelector('bdi'),prior=label.textContent;
      // A change can reach the same picker through both its own event and a
      // synchronized display. Leave the running label animation intact.
      if(value!==prior){
        label.textContent=value;
        if(prior)onLabelChange?.(label,prior,value);
      }
      button.setAttribute('aria-label',name()+' · '+value);
      button.disabled=select.disabled;
      button.title=value;
    }
    instances.set(select,sync);sync();
    select.addEventListener('change',sync);
    select.addEventListener('focus',()=>button.focus());
    function open(){
      if(button.disabled)return;
      const wasOpen=button.getAttribute('aria-expanded')==='true';
      dismiss?.();
      if(wasOpen)return;
      const events=new AbortController(),on=(target,event,fn,capture=false)=>target.addEventListener(event,fn,{capture,signal:events.signal});
      const panel=document.createElement('div'),list=document.createElement('div');
      panel.className='aeMenu'+(unit?' aeUnitList':language?' aeLangList':'');
      panel.setAttribute('translate','no');
      list.setAttribute('role','listbox');list.setAttribute('aria-label',name());list.id=uid;
      list.tabIndex=-1;list.className='aeOptions';
      const input=large?document.createElement('input'):null;
      const empty=large?document.createElement('div'):null;
      if(input){
        input.type='search';input.placeholder='English · 日本語 · DE';input.autocomplete='off';input.spellcheck=false;
        input.setAttribute('aria-label',name());input.setAttribute('role','combobox');
        input.setAttribute('aria-expanded','true');input.setAttribute('aria-controls',uid);
        const lang=document.documentElement.lang.split('-')[0];
        const messages={ja:'該当する言語がありません',en:'No languages found',fr:'Aucune langue trouvée',es:'No se encontraron idiomas',de:'Keine Sprache gefunden',ko:'검색 결과가 없습니다',ar:'لم يتم العثور على لغة',hi:'कोई भाषा नहीं मिली',zh:'没有匹配的语言'};
        empty.textContent=document.documentElement.lang==='zh-Hant'?'沒有相符的語言':messages[lang]||messages.en;
        empty.hidden=true;empty.className='aeEmpty';empty.setAttribute('role','status');
        panel.append(input,empty);
      }
      panel.append(list);
      const items=Array.from(select.options,(opt,i)=>{
        const row=document.createElement('div');
        row.setAttribute('role','option');row.id=uid+'-'+i;
        row.setAttribute('aria-selected',String(opt.selected));
        row.innerHTML=(language?'<bdi></bdi>':'')+'<span dir="auto"></span>'+check;
        row.querySelector('span').textContent=title(opt);
        if(language)row.firstChild.textContent=opt.value.toUpperCase();
        row.hidden=opt.hidden||opt.disabled;
        list.append(row);
        return row;
      });
      // Match language names in the active interface as well as endonyms and codes.
      let languageNames;
      if(large)try{languageNames=new Intl.DisplayNames(document.documentElement.lang,{type:'language'})}catch{}
      const searchKeys=large&&Array.from(select.options,opt=>{
        let localized='';
        try{localized=languageNames?.of(opt.value)||''}catch{}
        return [opt.value,title(opt),localized].join(' ').toLocaleLowerCase();
      });
      const host=button.closest('dialog')||document.body;
      if(typeof panel.showPopover==='function')panel.popover='manual';
      host.append(panel);panel.showPopover?.();
      button.setAttribute('aria-controls',uid);button.setAttribute('aria-expanded','true');
      const focus=input||list;
      let index=select.selectedIndex,typed='',time=0;
      function position(){
        if(!button.isConnected||!button.getClientRects().length){close();return}
        const rect=button.getBoundingClientRect(),vw=document.documentElement.clientWidth;
        const vh=window.visualViewport?.height||innerHeight,offset=window.visualViewport?.offsetTop||0;
        panel.style.minWidth=Math.min(rect.width,vw-24)+'px';
        const rtl=document.documentElement.dir==='rtl';
        const x=rtl?rect.left:rect.right-panel.offsetWidth;
        panel.style.left=Math.max(12,Math.min(vw-panel.offsetWidth-12,x))+'px';
        const above=rect.top-offset-18,below=vh+offset-rect.bottom-18;
        const flip=below<Math.min(300,list.scrollHeight+14)&&above>below;
        panel.style.maxHeight=Math.max(84,Math.min(456,flip?above:below))+'px';
        panel.style.top=(flip?rect.top-6-panel.offsetHeight:rect.bottom+6)+'px';
        panel.style.transformOrigin=(rtl?'left':'right')+(flip?' bottom':' top');
      }
      function mark(i){
        items[index]?.classList.remove('aeCurrent');
        index=i;
        const target=items[index];
        if(!target){focus.removeAttribute('aria-activedescendant');return}
        target.classList.add('aeCurrent');
        focus.setAttribute('aria-activedescendant',target.id);
        const top=target.offsetTop;
        if(top<list.scrollTop)list.scrollTop=top;
        else if(top+target.offsetHeight>list.scrollTop+list.clientHeight)list.scrollTop=top+target.offsetHeight-list.clientHeight;
      }
      function close(refocus=false){
        events.abort();observer.disconnect();panel.remove();dismiss=null;
        button.removeAttribute('aria-controls');button.setAttribute('aria-expanded','false');
        if(refocus)button.focus({preventScroll:true});
      }
      function commit(i){
        if(!items[i]||items[i].hidden)return;
        close(true);
        if(select.selectedIndex===i)return;
        select.selectedIndex=i;
        for(const type of ['input','change'])select.dispatchEvent(new Event(type,{bubbles:true}));
      }
      const observer=new MutationObserver(()=>{if(!button.isConnected)close()});
      observer.observe(host,{childList:true,subtree:true});
      dismiss=close;
      on(window,'pointerdown',e=>{if(!panel.contains(e.target)&&!wrap.contains(e.target))close()},true);
      on(window,'focusin',e=>{if(!panel.contains(e.target)&&!wrap.contains(e.target))close()},true);
      on(window,'resize',position);
      on(window,'scroll',e=>{if(!panel.contains(e.target))position()},true);
      if(window.visualViewport)on(visualViewport,'resize',position);
      if(host.tagName==='DIALOG')on(host,'close',()=>close());
      on(list,'click',e=>commit(items.indexOf(e.target.closest('[role=option]'))));
      if(input)on(input,'input',()=>{
        const search=input.value.trim().toLocaleLowerCase();
        items.forEach((row,i)=>{row.hidden=select.options[i].disabled||select.options[i].hidden||!searchKeys[i].includes(search)});
        const first=items.findIndex(row=>!row.hidden);
        empty.hidden=first!==-1;
        mark(first);
        position();
      });
      on(window,'keydown',e=>{
        if(e.isComposing)return;
        e.stopPropagation();
        const keys=['ArrowUp','ArrowDown','Home','End','Enter','Escape','Tab'];
        if(e.key==='Tab'){close(true);return}
        if(input&&(e.key==='Home'||e.key==='End'))return;
        if(keys.includes(e.key)||!input&&e.key===' ')e.preventDefault();
        if(e.key==='Escape')return close(true);
        if(e.key==='Enter'||(!input&&e.key===' '))return commit(index);
        const choices=items.map((row,i)=>row.hidden?-1:i).filter(i=>i>=0);
        if(!choices.length)return;
        const current=choices.indexOf(index);
        if(e.key==='Home')mark(choices[0]);
        else if(e.key==='End')mark(choices.at(-1));
        else if(e.key==='ArrowDown')mark(choices[(current+1)%choices.length]);
        else if(e.key==='ArrowUp')mark(choices[(current+choices.length-1)%choices.length]);
        else if(!input&&e.key.length===1&&!e.ctrlKey&&!e.metaKey){
          typed=(performance.now()-time>750?'':typed)+e.key.toLocaleLowerCase();time=performance.now();
          const i=choices.find(i=>[title(select.options[i]),select.options[i].value].some(s=>s.toLocaleLowerCase().startsWith(typed)));
          if(i!=null)mark(i);
        }
      },true);
      position();mark(index);
      focus.focus({preventScroll:true});
    }
    button.addEventListener('click',open);
    button.addEventListener('keydown',e=>{
      if(e.key==='ArrowDown'||e.key==='ArrowUp'){e.preventDefault();open()}
    });
  }
  globalThis.AetherPicker=Object.freeze({attach});
})();
