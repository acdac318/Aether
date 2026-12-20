// Interactive molecular and reaction energy levels. Each horizontal segment remains a native XY series in Excel.
;(()=>{
'use strict';
const t=(a,b)=>globalThis.interfaceLanguage==='ja'?b:a;
const palette={occupied:'1343A2',empty:'B75129',reaction:'54429D'};
function orbitals(orbs,lo,hi,unit,spin){
  const input=orbs.map((o,index)=>({...o,index})).filter(o=>spin==='both'||o.spin===spin);
  const subs={alpha:input.filter(o=>o.spin==='alpha'),beta:input.filter(o=>o.spin==='beta')};
  const h=input.findLastIndex(o=>o.occupation>0);
  const rows=input.map((o,i)=>{
    const prefix=o.spin==='alpha'?'α ':o.spin==='beta'?'β ':'';
    const subset=subs[o.spin]||input;
    const j=o.spin?subset.indexOf(o):i,k=o.spin?subset.findLastIndex(x=>x.occupation>0):h;
    if(j<lo||j>hi)return null;
    if(!Number.isFinite(o.energy))throw Error(t('Orbital energies are unavailable.','軌道エネルギーを取得できません。'));
    const l=k<0?'MO '+(o.index+1):j===k?'HOMO':j===k+1?'LUMO':j<k?'HOMO−'+(k-j):'LUMO+'+(j-k-1);
    const energy=o.energy*(unit==='eV'?Ha:1);
    return {id:o.index,label:prefix+l,energy,occ:o.occupation,spin:o.spin||'',color:o.occupation>0?palette.occupied:palette.empty};
  }).filter(Boolean);
  if(rows.some(x=>!Number.isFinite(x.energy)))throw Error('Orbital energies are unavailable.');
  const sorted=rows.slice().sort((a,b)=>a.energy-b.energy);
  const groups=[];
  for(const a of sorted){
    if(!groups.length||Math.abs(a.energy-groups.at(-1)[0].energy)>(unit==='eV'?1e-4:4e-6))groups.push([]);
    groups.at(-1).push(a);
  }
  for(const g of groups)g.forEach((o,j)=>{
    o.x0=.08+.8*j/g.length;o.x1=.08+.8*(j+.76)/g.length;
    o.group=g.length;o.member=j;
  });
  return rows;
}
function reaction(text){
  const rows=text.trim().split(/\r?\n/).filter(x=>x.trim()).map((line,id)=>{
    const f=line.trim().split(/\s*[,;\t]\s*/);
    if(f.length!==2||!f[0]||!f[1]||!Number.isFinite(+f[1]))throw Error('One label and one energy per row, separated by a comma.');
    return {id,label:f[0].slice(0,48),energy:+f[1],color:palette.reaction,x0:id+.14,x1:id+.86};
  });
  if(rows.length<2||rows.length>40)throw Error('Use 2–40 states.');
  return rows;
}
function diagram(rows,name,unit,path,highlight=-1){
  const W=path?Math.max(720,rows.length*158):720,H=path?500:Math.max(495,rows.length*32+126);
  const values=rows.map(x=>x.energy),lo=Math.min(...values),hi=Math.max(...values),span=hi-lo||1;
  const top=72,bot=H-68,from=104,to=path?W-24:432;
  const x=v=>from+v*(to-from)/(path?rows.length:1),y=v=>top+(bot-top)*(.10+.80*(hi-v)/span);
  let svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 '+W+' '+H+'" width="'+W+'" height="'+H+'" role="img" aria-label="'+esc(name)+'" style="font-family:Arial,sans-serif;font-variant-numeric:tabular-nums"><rect width="100%" height="100%" fill="white"/>';
  function text(a,b,s,size=15,color='#22334A',align='start',bold=400){return '<text x="'+a+'" y="'+b+'" text-anchor="'+align+'" font-size="'+size+'" font-weight="'+bold+'" fill="'+color+'">'+esc(s)+'</text>'}
  function line(a,b,c,d,col='#dbe1e8',w=1,dash=''){return '<line x1="'+a+'" y1="'+b+'" x2="'+c+'" y2="'+d+'" stroke="'+col+'" stroke-width="'+w+'" stroke-dasharray="'+(dash||'none')+'"/>'}
  svg+=text(30,36,name.slice(0,52),21,'#12243f','start',600)+text(W-27,36,unit,15,'#455a72','end')+line(82,top,82,bot,'#243349',1.4);
  for(let i=0;i<=(hi===lo?0:5);i++){
    const v=hi-i*span/5;
    svg+=line(77,y(v),82,y(v),'#243349')+text(69,y(v)+4,num(v,span<.01?4:2),13,'#485C73','end')+line(83,y(v),to,y(v),'#e5eaf1',1,'3 4');
  }
  if(path)svg+=line(82,bot,W-24,bot,'#243349',1.4)+text(W/2,H-25,'Reaction coordinate',15,'#243349','middle');
  const sorted=path?rows:rows.slice().sort((a,b)=>b.energy-a.energy);
  const pos=sorted.map(o=>y(o.energy));
  if(!path){
    for(let i=1;i<pos.length;i++)pos[i]=Math.max(pos[i],pos[i-1]+25);
    pos[pos.length-1]=Math.min(pos.at(-1),bot);
    for(let i=pos.length-2;i>=0;i--)pos[i]=Math.min(pos[i],pos[i+1]-25);
  }
  for(const [i,o] of sorted.entries()){
    const Y=y(o.energy),a=x(o.x0),b=x(o.x1),center=(a+b)/2,c='#'+o.color;
    if(path&&i)svg+=line(x(rows[i-1].x1),y(rows[i-1].energy),a,Y,'#697698',1.8,'5 5');
    if(!path){
      const left=o.group>1?center:Math.max(b+3,420);
      svg+=line(left,Y+3,455,pos[i],'#becada',1,'2 3');
    }
    svg+='<g data-level="'+o.id+'" style="cursor:pointer"><title>'+esc(o.label+'  '+o.energy+' '+unit)+'</title>';
    if(o.id===highlight)svg+='<rect x="'+(a-8)+'" y="'+(Y-14)+'" width="'+(b-a+16)+'" height="28" rx="4" fill="#E7F1FF"/>';
    svg+=line(a,Y,b,Y,c,3);
    if(path){
      svg+=text(center,Y-14,o.label.slice(0,15),14,c,'middle',600)+text(center,Y+24,num(o.energy,2),14,'#374964','middle');
    }else{
      if(o.occ&&b-a>24){
        const arrows=o.occ===2?[-7,7]:[0];
        if(o.occ===1||o.occ===2)for(const dx of arrows){
          const X=center+dx,v=(o.spin==='beta'||dx>0)?1:-1;
          svg+=line(X,Y-v*9,X,Y+v*12,c,1.9)+line(X,Y+v*12,X-4,Y+v*6,c,1.9)+line(X,Y+v*12,X+4,Y+v*6,c,1.9);
        }else svg+=text(center,Y-7,num(o.occ,3),12,c,'middle');
      }
      svg+=text(468,pos[i]+5,o.label,15,c,'start',600)+text(W-29,pos[i]+5,num(o.energy,unit==='eV'?3:6),15,'#253a54','end');
    }
    svg+='</g>';
  }
  if(!path)svg+=text(86,H-23,t('Occupied','占有'),14,'#'+palette.occupied)+text(225,H-23,t('Unoccupied','空軌道'),14,'#'+palette.empty);
  return svg+'</svg>';
}
function open(path=false){
  const orbs=state.result?.orbitals||[];
  if(!path&&!orbs.length){notify(t('Calculate or import orbital energies first.','先に軌道エネルギーを計算または読み込んでください。'));return}
  const spin=orbs.some(o=>o.spin==='alpha'||o.spin==='beta');
  const blocks=spin?['alpha','beta'].map(s=>orbs.filter(o=>o.spin===s)):[orbs];
  const spinNames={...(blocks[0].length&&blocks[1]?.length?{both:'α + β'}:{}),...(blocks[0].length?{alpha:'α'}:{}),...(blocks[1]?.length?{beta:'β'}:{})};
  // Per-spin ordinals keep both frontier regions visible even if all α
  // orbitals precede the β block in the source. Clicks retain original IDs.
  function range(selected){
    const sets=spin&&selected!=='both'?[blocks[selected==='alpha'?0:1]]:blocks.filter(a=>a.length);
    const h=sets.map(a=>a.findLastIndex(o=>o.occupation>0));
    const total=Math.max(0,...sets.map(a=>a.length));
    const lo=Math.max(1,Math.min(...h)-2),hi=Math.min(total,Math.max(...h)+5);
    return {total,lo,hi};
  }
  const initial=range('both'),n=initial.total;
  const title=state.m.name+' · '+(path?'Reaction energy':(state.result?.method||level()));
  const button=(k,v,cls='')=>'<button type="button" id="ld'+k+'" class="btn '+cls+'">'+v+'</button>';
  const int=(name,id,v)=>field(name,id,v,'number','min="1" max="'+n+'" step="1"');
  const chart=path?t('Reaction energy diagram','反応エネルギー図'):t('Orbital energy diagram','軌道エネルギー図');
  show(chart,'','<div id="levelEditor"><div id="levelGraphic"></div><div class="labCol">'+
    field(t('Title','タイトル'),'ldName',title)+
    (path?select(t('Energy unit','エネルギー単位'),'ldUnit',{'kJ/mol':'kJ/mol','kcal/mol':'kcal/mol',eV:'eV',Ha:'Ha'})+
      '<label>'+t('State, energy','状態名, エネルギー')+'<textarea id="ldRows" spellcheck="false" rows="7" placeholder="Reactants, 0&#10;TS, 42.6&#10;Product, -13.1"></textarea></label>':
      '<div class="split">'+int(t('First MO','先頭 MO'),'ldLo',initial.lo)+int(t('Last MO','末尾 MO'),'ldHi',initial.hi)+'</div>'+
      select(t('Energy unit','エネルギー単位'),'ldUnit',{eV:'eV',Ha:'Ha'})+
      (spin?select('Spin','ldSpin',spinNames)+'<p>'+t('MO indices start at 1 within each spin.','MO 番号はスピンごとに 1 から数えます。')+'</p>':'')+
      '<p>'+t('Click a level to inspect the corresponding orbital.','準位を押すと対応する軌道を3Dで確認できます。')+'</p>')+
    '<div id="ldInfo" role="status"></div>'+button('Excel','Excel · .xlsx','primary')+
    bar(button('SVG','SVG')+button('PNG','PNG'))+
    (path?btn('pes','PES…'):btn('energyLevels',t('Reaction levels…','反応エネルギー図…')))+'</div></div>',true);
  const id=k=>$('#ld'+k),box=$('#levelGraphic');
  if(path){
    id('Rows').value=store.levelRows||'';
    if(['kJ/mol','kcal/mol','eV','Ha'].includes(store.levelUnit))id('Unit').value=store.levelUnit;
  }
  EnergyView.picker(id('Unit'));
  let rows=[],svg='';
  function refresh(){
    try{
      const unit=id('Unit').value;
      if(!path&&(!Number.isSafeInteger(+id('Lo').value)||!Number.isSafeInteger(+id('Hi').value)||+id('Lo').value<1||+id('Hi').value<+id('Lo').value||+id('Hi').value>+id('Hi').max))throw Error('Check orbital indices.');
      rows=path?reaction(id('Rows').value):orbitals(orbs,+id('Lo').value-1,+id('Hi').value-1,unit,id('Spin')?.value||'both');
      if(rows.length>100||!rows.length)throw Error('Select 1–100 levels.');
      svg=diagram(rows,id('Name').value,unit,path,view.mode==='orbital'?state.mo:-1);box.innerHTML=svg;
      if(path){store.levelRows=id('Rows').value;store.levelUnit=unit;save()}
      const last=rows.at(-1).energy-rows[0].energy;
      id('Info').textContent=path?'ΔE = '+num(last,3)+' '+unit:rows.length+' MO · '+id('Lo').value+' – '+id('Hi').value;
      for(const k of ['Excel','SVG','PNG'])id(k).disabled=false;
    }catch(e){
      box.textContent=path?t('Enter your energies or select a computed path in PES.','各点のエネルギーを入力するか、PESで計算点を選んでください。'):e.message;
      id('Info').textContent=e.message;
      for(const k of ['Excel','SVG','PNG'])id(k).disabled=true;
    }
  }
  const file=()=>id('Name').value||'Aether';
  $('#levelEditor').oninput=e=>{
    if(!path&&e.target===id('Spin')){
      const {lo,hi,total}=range(id('Spin').value);
      id('Lo').max=id('Hi').max=total;id('Lo').value=lo;id('Hi').value=hi;
    }
    refresh();
  };
  if(!path)box.onclick=e=>{const g=e.target.closest('[data-level]');if(!g)return;close();switchTool('orbitalPanel');actions.pickMO({dataset:{id:g.dataset.level}})};
  id('Excel').onclick=()=>download(file()+'.xlsx',EnergyBook.levels(file(),rows,id('Unit').value,path));
  id('SVG').onclick=()=>download(file()+'.svg',svg,'image/svg+xml');
  id('PNG').onclick=async()=>{
    const image=new Image(),url=URL.createObjectURL(new Blob([svg],{type:'image/svg+xml'})),name=file();
    try{
      image.src=url;await image.decode();
      const canvas=document.createElement('canvas'),scale=Math.min(3,7200/Math.max(image.width,image.height));
      canvas.width=Math.round(image.width*scale);canvas.height=Math.round(image.height*scale);
      canvas.getContext('2d').drawImage(image,0,0,canvas.width,canvas.height);
      canvas.toBlob(blob=>{if(blob)download(name+'.png',blob);else notify('Cannot render PNG.')});
    }catch(e){notify(e.message)}finally{URL.revokeObjectURL(url)}
  };
  refresh();
}
actions.orbitalDiagram=()=>open(false);
actions.energyLevels=()=>open(true);
})();
