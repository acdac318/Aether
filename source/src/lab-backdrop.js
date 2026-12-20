// Session-only backdrop. Never add the File, its name or object URL to store,
// renderer state, the export pipeline or any extension message.
;(()=>{
'use strict';
const t=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
const el=id=>document.getElementById('backdrop'+id);
let current=null,pending=null,sequence=0,opacity=35;
function styles(){
  if(el('Styles'))return;
  const css=document.createElement('style');
  css.id='backdropStyles';
  css.textContent=`
    #backdropLayer{position:absolute;inset:0;z-index:-1;pointer-events:none;overflow:hidden}
    #backdropLayer>*{display:block;width:100%;height:100%;object-fit:cover;pointer-events:none}
    #backdropLayer~.identity,#backdropLayer~#legend,#backdropLayer~.playbar #percent{
      background:color-mix(in srgb,var(--sky) 92%,transparent);border-radius:6px;box-shadow:0 0 0 5px color-mix(in srgb,var(--sky) 92%,transparent)}
    #backdropPanel{display:grid;gap:14px;min-width:0}
    #backdropPanel input{min-width:0;width:100%}
    #backdropPanel input[type=file]{height:auto;padding:10px}
    #backdropPanel input[type=range]{padding:0;accent-color:var(--blue)}
    #backdropPanel p{margin:0;line-height:1.6;overflow-wrap:anywhere}
    #backdropPanel .row{gap:8px;flex-wrap:wrap}
    #backdropStatus{font-weight:600}
  `;
  document.head.append(css);
}
function update(message){
  if(!el('Status'))return;
  el('Status').textContent=message??(pending?t('Loading media…','読み込み中…'):!current?
    t('Using the regular background.','通常の背景です。'):
    [current.type,current.running?t('Playing','再生中'):t('Stopped','停止中')].join(' · '));
  el('Toggle').textContent=current?.running?t('Stop','停止'):t('Play','再生');
  el('Toggle').disabled=el('Opacity').disabled=!current;
  el('Remove').disabled=!current&&!pending;
  el('Value').textContent=opacity+'%';
}
function dispose(x){
  if(!x)return;
  clearTimeout(x.timeout);
  const m=x.media;
  m.onload=m.onloadeddata=m.onerror=null;
  if(!x.gif)m.pause();
  m.removeAttribute('src');
  if(!x.gif)m.load();
  x.layer.remove();
  x.layer.replaceChildren();
  if(x.still)x.still.width=x.still.height=0;
  URL.revokeObjectURL(x.url);
}
function remove(){
  ++sequence;
  dispose(pending);pending=null;
  dispose(current);current=null;
  update();
}
function errorMessage(){
  return t('Choose a local GIF, WebM or MP4 that this browser can decode.','このブラウザーで再生できるローカルのGIF・WebM・MP4を選んでください。');
}
function setMotion(x){
  const m=x.media;
  const play=x.running&&!document.hidden;
  if(x.gif){
    if(play){
      if(!m.hasAttribute('src'))m.src=x.url;
      if(m.parentNode!==x.layer)x.layer.replaceChildren(m);
    }else if(x.still){
      x.layer.replaceChildren(x.still);
      m.removeAttribute('src'); // stop the native GIF animation, including offscreen decoding
    }
  }else if(play){
    m.play().catch(()=>{
      if(x!==current||!x.running||document.hidden)return;
      x.running=false;update(t('Playback paused. Choose Play to resume.','再生を開始できません。再生ボタンを押してください。'));
    });
  }else{
    m.pause();
    if(!x.running)m.currentTime=0;
  }
  update();
}
async function choose(file){
  if(!file)return;
  const token=++sequence;
  dispose(pending);pending=null;
  update(t('Loading media…','読み込み中…'));
  try{
    // Inspect the container, not the extension or attacker-controlled MIME.
    // In particular, do not send HTML, SVG or playlist files to media elements.
    const header=new Uint8Array(await file.slice(0,12).arrayBuffer());
    if(token!==sequence)return;
    const signature=String.fromCharCode(...header);
    const gif=/^GIF8[79]a/.test(signature);
    const mime=gif?'image/gif':signature.slice(4,8)==='ftyp'?'video/mp4':
      signature.startsWith('\x1a\x45\xdf\xa3')?'video/webm':null;
    if(!mime)throw Error();
    const media=document.createElement(gif?'img':'video'),layer=document.createElement('div');
    const url=URL.createObjectURL(file.slice(0,file.size,mime));
    const x=pending={gif,url,layer,media,type:mime.split('/')[1].toUpperCase(),
      running:!matchMedia('(prefers-reduced-motion: reduce)').matches};
    layer.id='backdropLayer';layer.setAttribute('aria-hidden','true');
    layer.style.opacity=String(opacity/100);media.draggable=false;
    if(gif)media.alt='';
    else{
      media.defaultMuted=media.muted=true;media.volume=0;media.loop=true;media.playsInline=true;
      media.preload='auto';media.disablePictureInPicture=true;media.disableRemotePlayback=true;
    }
    const failed=()=>{
      if(pending===x){dispose(x);pending=null}
      else if(current===x){dispose(x);current=null}
      else return;
      update(errorMessage());
    };
    const ready=()=>{
      if(x!==pending)return;
      clearTimeout(x.timeout);
      media.onload=media.onloadeddata=null;
      if(gif){
        // Per canvas semantics drawImage uses the default frame of an animated image.
        // Bound the still buffer even for a large user-supplied image.
        const k=Math.min(1,1920/media.naturalWidth,1080/media.naturalHeight);
        x.still=document.createElement('canvas');
        x.still.width=Math.max(1,Math.round(media.naturalWidth*k));
        x.still.height=Math.max(1,Math.round(media.naturalHeight*k));
        x.still.getContext('2d').drawImage(media,0,0,x.still.width,x.still.height);
      }else if(!media.videoWidth||!media.videoHeight){failed();return}
      dispose(current);current=x;pending=null;
      layer.style.opacity=String(opacity/100);layer.append(media);
      document.getElementById('scene').before(layer);
      setMotion(x);
    };
    media.onerror=failed;
    if(gif)media.onload=ready;else media.onloadeddata=ready;
    x.timeout=setTimeout(failed,20000);
    media.src=url;
  }catch{
    if(sequence===token){dispose(pending);pending=null;update(errorMessage())}
  }
}
actions.labBackdrop=()=>{
  styles();
  show(t('3D background · video or GIF','3D背景 · 動画・GIF'),'' ,`
    <section id="backdropPanel">
      <label>${t('Choose a local file · MP4, WebM, GIF','端末内のファイルを選択 · MP4、WebM、GIF')}
        <input type="file" id="backdropFile" accept="video/mp4,video/webm,image/gif,.mp4,.webm,.gif">
      </label>
      <p role="status" id="backdropStatus"></p>
      <label>${t('Opacity','不透明度')} <output id="backdropValue" for="backdropOpacity"></output>
        <input id="backdropOpacity" type="range" min="0" max="100" value="${opacity}">
      </label>
      <div class="row">
        <button type="button" class="btn" id="backdropToggle"></button>
        <button type="button" class="btn" id="backdropRemove">${t('Remove','取り外す')}</button>
      </div>
      <p>${t('Silent playback in this tab. Stop returns to the first frame. The file stays on this device and is excluded from projects, shared profiles and exports.',
        'このタブだけで無音再生します。停止すると先頭のフレームに戻ります。ファイルは端末内に留まり、プロジェクト、共有環境、書き出しには含まれません。')}</p>
    </section>`);
  el('File').onchange=e=>{const file=e.target.files[0];e.target.value='';choose(file)};
  el('Opacity').oninput=e=>{
    opacity=e.target.valueAsNumber;
    if(current)current.layer.style.opacity=String(opacity/100);
    update();
  };
  el('Toggle').onclick=()=>{if(current){current.running=!current.running;setMotion(current)}};
  el('Remove').onclick=remove;
  update();
};
document.addEventListener('visibilitychange',()=>{if(current)setMotion(current)});
window.addEventListener('pagehide',remove);
})();

