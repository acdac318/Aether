// Rendering only. No request, storage, identifying information or fabricated
// fallback totals. A bad refresh leaves the last valid snapshot on screen.
const visitorLabels={
    en:['Visitors worldwide','Since ','Total views','Other'],
    ja:['世界からのアクセス','計測開始日：','総アクセス数','その他'],
    ko:['전 세계 방문 현황','집계 시작일 ','총 조회수','기타'],
    zh:['全球访问情况','统计开始日期：','总访问量','其他'],
    'zh-TW':['全球瀏覽情況','統計起始日：','總瀏覽次數','其他'],
    ar:['الزيارات حول العالم','منذ ','إجمالي المشاهدات','أخرى'],
    hi:['दुनिया भर से विज़िट','गणना शुरू ','कुल व्यू','अन्य'],
    de:['Besuche weltweit','Seit ','Aufrufe gesamt','Sonstige'],
    fr:['Visites dans le monde','Depuis le ','Vues totales','Autres'],
    es:['Visitas de todo el mundo','Desde ','Vistas totales','Otros']
  };

// Reserve the real map and summary while a cold connection is pending.
// No fabricated zero, proportions or placeholder geography.
function preparePublicVisitors(){
  const root=document.getElementById('publicVisitors');
  if(!root||!root.hidden)return;
  const map=root.querySelector('.pvMap');
  if(!map.querySelector('svg'))map.insertAdjacentHTML('afterbegin',visitorMapSVG);
  function heading(){
    const words=visitorLabels[lang.value]||visitorLabels.en;
    root.querySelector('#pvHeading').textContent=words[0];
    root.querySelector('.pvSince').textContent=words[1];
    root.querySelector('.pvDonut span').textContent=words[2];
  }
  heading();
  root.pvRefresh=heading;
  lang.addEventListener('change',heading);
  window.addEventListener('popstate',heading);
  root.setAttribute('aria-busy','true');
  root.hidden=false;
}

function showPublicVisitors(snapshot){
  const root=document.getElementById('publicVisitors');
  if(!root||!snapshot||!Number.isSafeInteger(snapshot.total)||snapshot.total<0||!Array.isArray(snapshot.countries))return false;
  const map=root.querySelector('.pvMap'),tip=root.querySelector('.pvTip');
  if(!map.querySelector('svg'))map.insertAdjacentHTML('afterbegin',visitorMapSVG);
  const regions=map.pvRegions??=new Map(Array.from(map.querySelectorAll('[data-country]'),g=>[g.dataset.country,g]));
  const codes=new Set(),counts=new Map(),total=snapshot.total;
  let summed=0;
  for(const record of snapshot.countries){
    if(!record||typeof record.country!=='string'||!/^[A-Z]{2}$/.test(record.country)||
       codes.has(record.country)||!Number.isSafeInteger(record.count)||record.count<0)return false;
    const {country,count}=record;
    codes.add(country);
    summed+=count;
    if(summed>total)return false;
    if(country!=='XX'&&regions.has(country)&&count>0)counts.set(country,count);
  }
  const top=[...counts].sort(([a,x],[b,y])=>y-x||a.localeCompare(b,'en')).slice(0,9);
  const max=top[0]?.[1]||0;
  const remainder=total-top.reduce((sum,[,count])=>sum+count,0);
  const ranked=new Set(top.map(([code])=>code));
  if(remainder)top.push(['other',remainder]);
  const locale=visitorLabels;
  const palette=['#8c5ce5','#3ebfba','#ef519e','#436ace','#c48af2','#119a86','#c63877','#579ee6','#f390bc'];
  const scale=root.querySelector('.pvScale'),donut=root.querySelector('.pvDonut'),list=root.querySelector('.pvList');
  const buttons=new Map();
  let current='',labels,names,numbers;
  const title=code=>code==='other'?labels[3]:names?.of(code)||code;
  function highlight(country){
    current=country||'';
    const category=current&&!ranked.has(current)?'other':current;
    for(const [key,btn] of buttons)btn.classList.toggle('pvFocus',key===category);
    for(const key of counts.keys()){
      regions.get(key).classList.toggle('pvFocus',country===key||country==='other'&&!ranked.has(key));
    }
    if(!counts.has(country))tip.hidden=true;
  }
  function showTip(event,code){
    if(code!==current)highlight(code);
    const box=map.getBoundingClientRect();
    tip.textContent=title(code)+' · '+numbers.format(counts.get(code));
    tip.hidden=false;
    tip.style.left=Math.max(0,Math.min(box.width-tip.offsetWidth,event.clientX-box.left-tip.offsetWidth/2))+'px';
    tip.style.top=Math.max(0,event.clientY-box.top-tip.offsetHeight-10)+'px';
  }
  map.onpointermove=map.onpointerdown=e=>{
    const code=e.target.closest('[data-pv-value]')?.dataset.country;
    if(code)showTip(e,code);
    else if(current)highlight('');
  };
  map.onpointerleave=()=>highlight('');
  for(const [code,node] of regions){
    const value=counts.get(code);
    node.classList.remove('pvFocus');
    if(!value){node.removeAttribute('data-pv-value');node.style.removeProperty('--pv-shade');continue}
    node.dataset.pvValue=value;
    node.style.setProperty('--pv-shade',(max===1?100:100*Math.log(value)/Math.log(max))+'%');
  }
  scale.hidden=max<2;
  function render(){
    const code=Object.hasOwn(locale,lang.value)?lang.value:'en';
    labels=locale[code];
    names=typeof Intl.DisplayNames==='function'?new Intl.DisplayNames([code],{type:'region'}):null;
    numbers=new Intl.NumberFormat(code);
    const percent=new Intl.NumberFormat(code,{style:'percent',maximumFractionDigits:1});
    tip.hidden=true;highlight('');
    root.querySelector('#pvHeading').textContent=labels[0];
    root.querySelector('.pvSince').textContent=labels[1];
    scale.firstElementChild.textContent=numbers.format(1);
    scale.lastElementChild.textContent=numbers.format(max);
    const countText=numbers.format(total);
    donut.querySelector('span').textContent=labels[2];
    donut.querySelector('strong').textContent=countText;
    donut.style.setProperty('--pv-size',100/countText.length+'cqi');
    let sum=0;
    const parts=[];
    buttons.clear();list.replaceChildren();
    list.style.setProperty('--pv-lines',Math.max(1,Math.ceil(top.length/2)));
    for(const [i,[country,value]] of top.entries()){
      const color=country==='other'?'var(--pv-other)':palette[i];
      const start=100*sum/total;
      sum+=value;
      parts.push(color+' '+start+'% '+100*sum/total+'%');
      const row=document.createElement('li'),button=document.createElement('button');
      button.type='button';button.dataset.region=country;
      button.style.setProperty('--pv-swatch',color);
      const label=document.createElement('span'),amount=document.createElement('bdi'),ratio=document.createElement('small');
      label.textContent=title(country);amount.textContent=numbers.format(value);
      ratio.textContent=percent.format(value/total);
      button.append(label,amount,ratio);
      button.onpointerenter=button.onfocus=button.onclick=()=>highlight(country);
      button.onpointerleave=button.onblur=()=>highlight('');
      row.append(button);list.append(row);buttons.set(country,button);
    }
    donut.style.background=parts.length===1?(top[0][0]==='other'?'var(--pv-other)':palette[0]):
      parts.length?'conic-gradient('+parts.join(',')+')':'';
    root.removeAttribute('aria-busy');
    root.hidden=false;
  }
  if(root.pvRefresh){
    lang.removeEventListener('change',root.pvRefresh);
    window.removeEventListener('popstate',root.pvRefresh);
  }
  root.pvRefresh=render;
  lang.addEventListener('change',render);
  window.addEventListener('popstate',render);
  render();
  return true;
}
