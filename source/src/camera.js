'use strict';
const SKY='#d6edff',CLASSIC='#8180cc';
const bgChoices={classic:'Periwinkle',on:'青水色',off:'白',custom:'指定色'};
function backgroundColor(mode,custom){
  if(mode==='theme'||(!mode&&store.dots!==false))return document.documentElement.dataset.theme==='dark'?'#151a21':'#dfedfc';
  if(mode==='classic')return CLASSIC;
  if(mode==='off'||(!mode&&store.dots===false))return '#ffffff';
  return mode==='custom'&&/^#[\da-f]{6}$/i.test(custom)?custom:SKY;
}
const currentColor=()=>backgroundColor(store.background,store.color);
function background(c=currentColor()){
  document.documentElement.style.setProperty('--sky',c);
  stage.classList.toggle('plain',c==='#ffffff');
  stage.classList.toggle('dark',c.slice(1).match(/../g).reduce((n,x,i)=>n+parseInt(x,16)*[.21,.72,.07][i],0)<151);
}
function bgFields(camera=false){
  return row('<select aria-label="背景色" id="'+(camera?'cameraBg':'dots')+'">'+opt('theme',themeLabel('Follow theme','テーマに合わせる'))+Object.entries(bgChoices).map(([v,t])=>opt(v,t)).join('')+'</select><input style="max-width:61px" aria-label="指定色" type="color" id="'+(camera?'cameraColor':'backColor')+'" value="'+esc(store.color||SKY)+'">');
}
function setupBg(live){
  const dd=$(live?'#cameraBg':'#panel #dots'),color=$(live?'#cameraColor':'#panel #backColor');
  dd.value=store.background||(store.dots===false?'off':'on');
  function preview(){
    if(live){store.background=dd.value;store.color=color.value;save()}
    background(backgroundColor(dd.value,color.value));
  }
  dd.onchange=preview;color.oninput=()=>{dd.value='custom';preview()};
}
function euler(m){
  const y=Math.asin(Math.min(1,Math.max(-1,-m[6]))),g=Math.abs(Math.cos(y))<1e-7;
  return [g?0:Math.atan2(m[7],m[8]),y,g?Math.atan2(-m[1],m[4]):Math.atan2(m[3],m[0])].map(v=>v*180/Math.PI);
}
const sizes={'3600x2400':'3:2　3600 × 2400','3840x2160':'16:9　3840 × 2160','2400x2400':'1:1　2400 × 2400','2400x3600':'2:3　2400 × 3600','6000x4000':'3:2　6000 × 4000'};
const size=()=>Object.hasOwn(sizes,store.photoSize)?store.photoSize:'3600x2400';
function viewport(){
  const [w,h]=size().split('x').map(Number),aspect=w/h,width=canvas.clientWidth,height=canvas.clientHeight;
  const fh=Math.min(width/aspect,height),fw=fh*aspect;
  return {aspect,width,height,fh,fw};
}
function currentFrame(){
  if(view.frame)return view.frame;
  const {aspect,width,height,fh,fw}=viewport(),s=view.viewport;
  return {aspect,x:(s.cx-width/2)/fw,y:(s.cy-height/2)/fh,scale:s.scale/fh};
}
function cameraSync(){
  if(!view.viewport)return;
  const active=studio.tab==='camera'&&$('#dock').offsetWidth;
  if(!active&&!view.locked)return;
  const {width,height,fh,fw}=viewport(),crop=$('#crop');
  const a=(width-fw)/2,b=(height-fh)/2;
  crop.hidden=false;
  crop.style.clipPath='polygon(evenodd,0 0,100% 0,100% 100%,0 100%,0 0,'+[[a,b],[a+fw,b],[a+fw,b+fh],[a,b+fh],[a,b]].map(p=>p.map(x=>x+'px').join(' ')).join(',')+')';
  if(!active)return;
  const {x,y}=currentFrame();
  const arr=[...euler(view.m),x*100,y*100,view.zoom*100];
  arr.forEach((v,i)=>{const input=$('#cam'+i);if(input&&document.activeElement!==input)input.value=+v.toFixed(4)});
}
function setPose(pose){
  if(!pose||!Array.isArray(pose.m)||pose.m.length!==9||!pose.m.every(x=>Number.isFinite(x)&&Math.abs(x)<1.0001)||
    ![pose.zoom,pose.frame?.x,pose.frame?.y,pose.frame?.scale].every(Number.isFinite)||pose.zoom<.27||pose.zoom>4.01||
    pose.frame.scale<=0||pose.frame.scale>30||Math.abs(pose.frame.x)>20||Math.abs(pose.frame.y)>20||!Object.hasOwn(sizes,pose.size))throw Error('保存した構図を確認してください。');
  scene.freeze();store.photoSize=pose.size;
  view.m=pose.m.slice();view.zoom=pose.zoom;view.frame={...pose.frame,aspect:viewport().aspect};view.locked=true;
  $('#locked').hidden=false;refresh();drawTools();scene.update();stashView();
}
function getPose(){return {m:[...view.m],zoom:view.zoom,size:size(),frame:{...currentFrame()}}}
function unlockFrame(){
  if(view.frame){
    const {width,height,fh,fw}=viewport();
    view.dx=view.frame.x*fw;view.dy=view.frame.y*fh-height*(width<560?.03:.002);
    const base=Math.min(width*.745/view.fw,height*(width<560?.54:.642)/view.fh,255);
    view.zoom=Math.min(4,Math.max(.28,view.frame.scale*fh/base));
  }
  view.frame=null;view.locked=false;$('#locked').hidden=true;$('#crop').hidden=true;
}
function cameraPanel(){
  const frozen=view.locked;
  const nums=labels=>'<div class="numRow">'+labels.map(([t,i])=>field(t,'cam'+i,'','text','autocomplete="off" title="+60 · =OLD-15" '+(frozen?'disabled':''))).join('')+'</div>';
  toolBody.innerHTML=toolGroup('回転角（°）',nums([['X',0],['Y',1],['Z',2]])+'<p></p>'+row(['正面','右側','上面'].map((v,i)=>btn('ortho',v,'','btn','data-id="'+i+'" '+(frozen?'disabled':''))).join('')))+
    toolGroup('位置と倍率（%）',nums([['左右',3],['上下',4],['倍率',5]]),''+(globalThis.interfaceLanguage==='ja'?'相対回転は +60、式は =OLD-15。':'Use +60 to add 60° or =OLD-15 to subtract 15°.')+'')+
    toolGroup('構図','<div class="toolStack">'+row(btn(frozen?'unlock':'lock',frozen?'固定を解除':'構図を固定')+tile('savePose','記録'))+
    (store.poses?.length?'<select id="poses" aria-label="記録した構図">'+opt('','構図を呼び出す')+store.poses.map((p,i)=>opt(i,p.name)).join('')+'</select>':'')+'</div>')+
    toolGroup('背景',bgFields(true))+
    toolGroup('写真のサイズ','<div class="toolStack">'+select('','photoSize',sizes)+primary('takePhoto','PNG を撮影')+btn('media','動画・印刷設定','','link')+'</div>','明るい範囲を 300 dpi で撮影します。操作部は写りません。');
  setupBg(true);
  $('#photoSize').value=size();$('#photoSize').disabled=frozen;
  $('#photoSize').onchange=e=>{const prev=currentFrame();store.photoSize=e.target.value;const {fw,fh,height,width}=viewport();view.dx=prev.x*fw;view.dy=prev.y*fh-height*(width<560?.03:.002);save();scene.draw()};
  if($('#poses'))$('#poses').onchange=e=>{if(e.target.value!=='')setPose(store.poses[+e.target.value])};
  for(let i=0;i<6;i++)$('#cam'+i).onchange=()=>{
    if(view.locked)return;
    const pos=currentFrame(),v=[...euler(view.m),pos.x*100,pos.y*100,view.zoom*100];
    try{v[i]=CellMath.value($('#cam'+i).value,v[i])}
    catch(e){notify(e.message);scene.update();return}
    if(!v.every(Number.isFinite)||v[5]<28||v[5]>400||Math.max(Math.abs(v[3]),Math.abs(v[4]))>200){notify('位置は ±200%、倍率は 28〜400% です。');scene.update();return}
    const {fw,fh,height,width}=viewport();scene.freeze();
    if(i<3)view.m=Renderer.rotate(...v.slice(0,3).map(x=>x*Math.PI/180));
    else if(i===3)view.dx=v[3]*fw/100;
    else if(i===4)view.dy=v[4]*fh/100-height*(width<560?.03:.002);
    else view.zoom=v[5]/100;
    scene.draw();stashView();
    $('#cam'+i).value=String(+v[i].toFixed(5));
  };
  for(const field of $$('#toolBody input[id^=cam]'))if(field.type==='text')field.onkeydown=e=>{if(e.key==='Enter')field.blur()};
  cameraSync();
}
Object.assign(actions,{
  camera(){scene.freeze();switchTool('camera');refresh();scene.draw()},
  ortho(el){if(!view.locked){view.m=Renderer.rotate(...[[0,0],[0,-Math.PI/2],[Math.PI/2,0]][+el.dataset.id]);scene.update()}},
  unlock(){unlockFrame();refresh();drawTools();scene.draw();stashView()},
  lock(){scene.freeze();scene.draw();setPose(getPose())},
  savePose(){actions.lock();show('構図を記録','',field('名前','poseName',state.m.name+' '+((store.poses?.length||0)+1))+primary('keepPose','記録'))},
  keepPose(){const name=cleanTitle($('#poseName').value);if(!name)throw Error('名前を指定してください。');(store.poses??=[]).unshift({...getPose(),name});store.poses.length=Math.min(32,store.poses.length);save();drawTools();close()},
  async takePhoto(el){
    if(!view.locked)actions.lock();
    const ctl=$('[data-action="takePhoto"]');ctl.disabled=true;ctl.textContent='撮影中…';
    const [width,height]=size().split('x').map(Number);
    try{const image=await MediaExport.png(view,{width,height,frame:{...view.frame},background:currentColor(),dpi:300});
      download(state.m.name+'-'+view.mode+'-'+width+'x'+height+'.png',image);notify('固定した構図で撮影しました。')}
    finally{ctl.disabled=false;ctl.textContent='PNG を撮影'}
  }
});
