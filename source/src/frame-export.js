// Local frame series export. No scripts or external links in generated PresentationML.
;(() => {
  'use strict';
  const lang=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  // Old project names can contain one or more status labels, even after switching
  // the interface to English. Canvas text never passes through the DOM translator.
  const geometryLabels=new Map([
    ['最適化収束','Optimized'],['最適化未収束','Not converged'],
    ['入力構造','Input geometry'],['出力ファイルの構造','Output geometry']
  ]);
  function defaultTitle(name,atoms){
    const parts=String(name??'').split(/\s+·\s+/);
    const sample=globalThis.Molecule?.library?.find(m=>m.jp===parts[0]);
    if(sample)parts[0]=sample.name;
    return parts.map((part,i)=>{
      if(geometryLabels.has(part))return geometryLabels.get(part);
      if(!atoms?.length||!/[ぁ-ヿ一-鿿]/u.test(part))return part;
      // Unknown imported titles have no reliable translation. Use the formula
      // for the initial suggestion only. Never rewrite an edited film title.
      return i?'':Molecule.formula(atoms);
    }).filter(Boolean).join(' · ');
  }
  const check=(v,msg)=>{if(!v)throw Error(msg)};
  const stop=s=>{if(s?.aborted)throw new DOMException('Export cancelled','AbortError')};
  const delay=t=>new Promise(r=>setTimeout(r,t));
  const sizeLimit=512*1024*1024;
  const over=()=>lang('Export exceeds 512 MiB. Select fewer frames.','512 MiB を超えました。枚数を減らしてください。');
  const enc=new TextEncoder();
  const crcTable=Uint32Array.from({length:256},(_,c)=>{
    for(let i=0;i<8;i++)c=(c>>>1)^((c&1)?0xedb88320:0);
    return c;
  });
  // ZIP32, method 0. Only fixed ASCII paths generated in this module reach add().
  function archive(){
    const body=[],directory=[];
    let offset=0;
    function header(...fields){
      const v=new DataView(new ArrayBuffer(fields.reduce((n,f)=>n+(Array.isArray(f)?4:2),0)));
      let i=0;
      for(const f of fields)if(Array.isArray(f)){v.setUint32(i,f[0],true);i+=4}else{v.setUint16(i,f,true);i+=2}
      return v;
    }
    function add(path,value){
      const name=enc.encode(path), bytes=typeof value==='string'?enc.encode(value):value;
      const length=bytes.length;
      check(offset+length+76+name.length*2<sizeLimit,over());
      let crc=0xffffffff;
      for(let j=0;j<length;j++)crc=(crc>>>8)^crcTable[(crc^bytes[j])&255];
      const fields=[20,0x800,0,0,33,[~crc],[length],[length],name.length,0];
      const local=header([0x04034b50],...fields);
      body.push(local,name,bytes);
      directory.push(header([0x02014b50],20,...fields,0,0,0,[0],[offset]),name);
      offset+=local.byteLength+name.length+length;
    }
    return {add,finish(type){
      const n=directory.length/2,sz=directory.reduce((a,f)=>a+f.byteLength,0);
      check(n<65535&&offset+sz+22<=sizeLimit,over());
      return new Blob([...body,...directory,header([0x06054b50],0,0,n,n,[sz],[offset],0)],{type});
    }};
  }

  const xml=s=>String(s??'').replace(/[^\x09\x0A\x0D\x20-\uD7FF\uE000-\uFFFD\u{10000}-\u{10FFFF}]/gu,'')
    .replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;').replaceAll("'",'&apos;');
  const decl='<?xml version="1.0" encoding="UTF-8" standalone="yes"?>';
  const relNS='http://schemas.openxmlformats.org/officeDocument/2006/relationships';
  const ns=`xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" xmlns:r="${relNS}"`;
  const rels=(...pairs)=>decl+'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'+
    pairs.map(([type,target],i)=>`<Relationship Id="rId${i+1}" Type="${relNS}/${type}" Target="${target}"/>`).join('')+'</Relationships>';
  const tree='<p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/><p:nvPr/></p:nvGrpSpPr><p:grpSpPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/></a:xfrm></p:grpSpPr>';
  const clrMap='<p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr>';
  const fill=hex=>`<a:solidFill><a:srgbClr val="${hex}"/></a:solidFill>`;
  const fonts='<a:latin typeface="Arial"/><a:ea typeface="Yu Gothic"/><a:cs typeface="Arial"/>';
  function theme(){
    const colors={dk1:'132339',lt1:'FFFFFF',dk2:'44566B',lt2:'EBF0F6',accent1:'126A85',accent2:'146BCF',accent3:'5C69B5',accent4:'D78233',accent5:'BD4939',accent6:'008877',hlink:'146BCF',folHlink:'5C69B5'};
    const spot='<a:solidFill><a:schemeClr val="phClr"/></a:solidFill>';
    return decl+`<a:theme ${ns} name="Aether"><a:themeElements><a:clrScheme name="Aether">${Object.entries(colors).map(([k,v])=>`<a:${k}><a:srgbClr val="${v}"/></a:${k}>`).join('')}</a:clrScheme>
      <a:fontScheme name="Aether"><a:majorFont>${fonts}</a:majorFont><a:minorFont>${fonts}</a:minorFont></a:fontScheme>
      <a:fmtScheme name="Aether"><a:fillStyleLst>${spot.repeat(3)}</a:fillStyleLst><a:lnStyleLst>${[6350,12700,19050].map(w=>`<a:ln w="${w}">${spot}<a:prstDash val="solid"/></a:ln>`).join('')}</a:lnStyleLst>
      <a:effectStyleLst>${'<a:effectStyle><a:effectLst/></a:effectStyle>'.repeat(3)}</a:effectStyleLst>
      <a:bgFillStyleLst>${spot.repeat(3)}</a:bgFillStyleLst></a:fmtScheme></a:themeElements></a:theme>`;
  }
  function deck(add,count){
    const type='application/vnd.openxmlformats-officedocument.';
    const slides=Array.from({length:count},(_,i)=>['slide','slides/slide'+(i+1)+'.xml']);
    const parts=[['presentation','presentation.xml'],['slideMaster','slideMasters/slideMaster1.xml'],['slideLayout','slideLayouts/slideLayout1.xml'],...slides];
    add('[Content_Types].xml',decl+`<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
      <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
      <Default Extension="xml" ContentType="application/xml"/><Default Extension="png" ContentType="image/png"/>
      <Override PartName="/ppt/theme/theme1.xml" ContentType="${type}theme+xml"/>
      ${parts.map(([kind,path])=>`<Override PartName="/ppt/${path}" ContentType="${type}presentationml.${kind==='presentation'?'presentation.main':kind}+xml"/>`).join('')}</Types>`);
    add('_rels/.rels',rels(['officeDocument','ppt/presentation.xml']));
    add('ppt/_rels/presentation.xml.rels',rels(parts[1],...slides));
    add('ppt/presentation.xml',decl+`<p:presentation ${ns}>
      <p:sldMasterIdLst><p:sldMasterId id="2147483648" r:id="rId1"/></p:sldMasterIdLst>
      <p:sldIdLst>${slides.map((_,i)=>`<p:sldId id="${256+i}" r:id="rId${i+2}"/>`).join('')}</p:sldIdLst>
      <p:sldSz cx="12192000" cy="6858000" type="screen16x9"/><p:notesSz cx="6858000" cy="9144000"/></p:presentation>`);
    add('ppt/theme/theme1.xml',theme());
    add('ppt/slideMasters/slideMaster1.xml',decl+`<p:sldMaster ${ns}><p:cSld>${tree}</p:spTree></p:cSld>
      <p:clrMap bg1="lt1" tx1="dk1" bg2="lt2" tx2="dk2" accent1="accent1" accent2="accent2" accent3="accent3" accent4="accent4" accent5="accent5" accent6="accent6" hlink="hlink" folHlink="folHlink"/>
      <p:sldLayoutIdLst><p:sldLayoutId id="2147483649" r:id="rId1"/></p:sldLayoutIdLst>
      <p:txStyles><p:titleStyle/><p:bodyStyle/><p:otherStyle/></p:txStyles></p:sldMaster>`);
    add('ppt/slideMasters/_rels/slideMaster1.xml.rels',rels(['slideLayout','../slideLayouts/slideLayout1.xml'],['theme','../theme/theme1.xml']));
    add('ppt/slideLayouts/slideLayout1.xml',decl+`<p:sldLayout ${ns} type="blank" preserve="1"><p:cSld name="Blank">${tree}</p:spTree></p:cSld>${clrMap}</p:sldLayout>`);
    add('ppt/slideLayouts/_rels/slideLayout1.xml.rels',rels(['slideMaster','../slideMasters/slideMaster1.xml']));
  }
  function slide(add,f,i,n,filename,w,h) {
    const emu=p=>Math.round(p*12700);
    const box=(x,y,w,h)=>`<a:xfrm><a:off x="${emu(x)}" y="${emu(y)}"/><a:ext cx="${emu(w)}" cy="${emu(h)}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom>`;
    const shape=(id,name,x,y,w,h,body='',color='')=>`<p:sp><p:nvSpPr><p:cNvPr id="${id}" name="${name}"/><p:cNvSpPr txBox="${body?1:0}"/><p:nvPr/></p:nvSpPr><p:spPr>${box(x,y,w,h)}${color?fill(color):'<a:noFill/>'}</p:spPr>${body}</p:sp>`;
    const text=(id,name,x,y,w,h,s,size,color='132339',bold=0,align='l')=>{
      if(!s)return '';
      const content=String(s).replace(/\s+/g,' ').trim();
      const wide=Array.from(content).reduce((a,c)=>a+(c.charCodeAt(0)>255?1:.56),0);
      const points=Math.round(100*Math.max(8,Math.min(size,w/Math.max(1,wide))));
      return shape(id,name,x,y,w,h,`<p:txBody><a:bodyPr anchor="ctr" lIns="0" rIns="0" tIns="0" bIns="0"><a:normAutofit/></a:bodyPr>
        <a:p><a:pPr algn="${align}"/><a:r><a:rPr lang="en-US" sz="${points}" b="${bold}">${fill(color)}${fonts}</a:rPr><a:t>${xml(content)}</a:t></a:r></a:p></p:txBody>`);
    };
    const scale=Math.min(892/w,390/h),dx=w*scale,dy=h*scale;
    const picture=`<p:pic><p:nvPicPr><p:cNvPr id="7" name="${filename}" descr="${xml(f.caption)}"/><p:cNvPicPr><a:picLocks noChangeAspect="1"/></p:cNvPicPr><p:nvPr/></p:nvPicPr>
      <p:blipFill><a:blip r:embed="rId2"/><a:stretch><a:fillRect/></a:stretch></p:blipFill><p:spPr>${box((960-dx)/2,78+(390-dy)/2,dx,dy)}</p:spPr></p:pic>`;
    const body=[
      text(2,'Title',34,11,733,31,f.title||'Aether',22,'132339',1),
      text(3,'Subtitle',34,42,733,21,f.subtitle,12,'44566B'),
      text(4,'Step',777,14,149,25,'Step '+(f.step??i+1),15,'126A85',1,'r'),
      text(5,'Frame index',777,42,149,21,(i+1)+' / '+n,11,'44566B',0,'r'),
      shape(6,'Header line',34,69,892,1,'','DBE4EB'), picture,
      shape(8,'Footer line',34,476,892,1,'','DBE4EB'),
      text(9,'Caption',34,480,892,41,f.caption,14),
      shape(10,'Timeline',34,524,892,2,'','DBE4EB'),shape(11,'Progress',34,524,892*(i+1)/n,2,'','126A85')
    ].join('');
    add('ppt/slides/slide'+(i+1)+'.xml',decl+`<p:sld ${ns}><p:cSld><p:bg><p:bgPr>${fill('FFFFFF')}</p:bgPr></p:bg>${tree}${body}</p:spTree></p:cSld>${clrMap}</p:sld>`);
    add('ppt/slides/_rels/slide'+(i+1)+'.xml.rels',rels(['slideLayout','../slideLayouts/slideLayout1.xml'],['image','../media/'+filename]));
  }

  function recorderType(){
    if(!globalThis.MediaRecorder?.isTypeSupported||!globalThis.HTMLCanvasElement?.prototype.captureStream)return '';
    return ['video/webm;codecs=vp8','video/webm'].find(t=>MediaRecorder.isTypeSupported(t))||'';
  }
  function exactVideo(){
    if(!globalThis.MediaExport?.muxWebM||!globalThis.MediaExport?.webpFrame||!globalThis.document)return false;
    const c=document.createElement('canvas');
    c.width=c.height=2;
    return c.toDataURL('image/webp').startsWith('data:image/webp');
  }
  const supported=f=>f==='png'||f==='pptx'||f==='webm'&&!!(exactVideo()||recorderType())||f==='mp4'&&!!globalThis.MP4Export?.supported();
  // A real-time fallback for embedding FrameExport independently of Aether's VP8 muxer.
  async function record(first,next,count,fps,signal,progress){
    const type=recorderType();
    check(type,lang('WebM unavailable. Export PNG instead.','この環境では WebM を利用できません。PNG で出力してください。'));
    const c=document.createElement('canvas');
    c.width=first.width;c.height=first.height;
    const ctx=c.getContext('2d',{alpha:false});
    let stream=c.captureStream(0),track=stream.getVideoTracks()[0],rec,error;
    const chunks=[];
    try{
      if(!track?.requestFrame){
        stream.getTracks().forEach(t=>t.stop());
        stream=c.captureStream(fps);track=stream.getVideoTracks()[0];
      }
      rec=new MediaRecorder(stream,{mimeType:type,videoBitsPerSecond:8000000});
      rec.ondataavailable=e=>{if(e.data.size)chunks.push(e.data)};
      rec.onerror=e=>{error=e.error||Error('WebM encoding failed')};
      const done=new Promise(resolve=>{rec.onstop=resolve});
      rec.start();
      for(let i=0;i<count;i++){
        const frame=i?await next(i):first;
        ctx.fillStyle='white';ctx.fillRect(0,0,c.width,c.height);ctx.drawImage(frame,0,0);
        track.requestFrame?.();
        await delay(1000/fps);
        stop(signal);if(error)throw error;
        progress(i+1,count);
      }
      rec.stop();await done;stop(signal);
      if(error)throw error;
      const out=new Blob(chunks,{type:'video/webm'});
      check(out.size&&out.size<=sizeLimit,'WebM recording failed or exceeded 512 MiB');
      return out;
    }finally{
      if(rec?.state==='recording')rec.stop();
      stream.getTracks().forEach(t=>t.stop());
    }
  }
  async function make({format,frames,render,fps=3,progress=()=>{},signal}={}){
    stop(signal);
    const max=format==='mp4'?6000:1000;
    check(Array.isArray(frames)&&frames.length>0&&frames.length<=max&&typeof render==='function','Expected 1–'+max+' frames and a renderer');
    check(Number.isFinite(fps)&&fps>=1&&fps<=60,'Expected 1–60 fps');
    check(['png','pptx','webm','mp4'].includes(format),'Unknown frame format');
    const movie=format==='webm',ppt=format==='pptx',n=frames.length;
    let width,height;
    const next=async i=>{
      await delay(0);stop(signal);
      const canvas=await render(frames[i],i);
      stop(signal);
      const w=canvas?.width,h=canvas?.height;
      check(Number.isInteger(w)&&Number.isInteger(h)&&Math.min(w,h)>0&&Math.max(w,h)<=8192&&w*h<=24e6&&
        (canvas.toBlob||canvas.convertToBlob),'Expected a canvas up to 8192 px and 24 MP');
      if(!i){width=w;height=h}
      check(!movie||width===w&&height===h,'All WebM frames must have identical dimensions');
      return canvas;
    };
    if(format==='mp4'){
      check(supported('mp4'),lang('H.264 unavailable. Try WebM or PNG.','H.264 を利用できません。WebM または PNG をお試しください。'));
      return MP4Export.encode({count:n,fps,next,progress,signal});
    }
    if(movie&&!exactVideo())return record(await next(0),next,n,fps,signal,progress);
    const {add,finish}=archive(),manifest=[],packets=[];
    if(ppt)deck(add,n);
    let bytes=0;
    for(let i=0;i<n;i++){
      const c=await next(i),f=frames[i]??{};
      if(movie){
        const part=await MediaExport.webpFrame(c,Math.round(i*1000/fps));
        packets.push(part);bytes+=part.data.size;
        check(bytes<sizeLimit,over());
      }else{
        const file='frame-'+String(i+1).padStart(4,'0')+'.png';
        const img=c.convertToBlob?await c.convertToBlob({type:'image/png'}):await new Promise(r=>c.toBlob(r,'image/png'));
        check(img?.type==='image/png','PNG encoding failed');
        add((ppt?'ppt/media/':'')+file,new Uint8Array(await img.arrayBuffer()));
        if(ppt)slide(add,f,i,n,file,c.width,c.height);
        else{
          const info={index:i,file,width:c.width,height:c.height,step:f.step??i+1};
          for(const k of ['title','subtitle','caption','time','timeUnit','temperature','energy','energyUnit','gradient','frequency','phase'])
            if(typeof f[k]==='string'||Number.isFinite(f[k]))info[k]=f[k];
          manifest.push(info);
        }
      }
      stop(signal);progress(i+1,n);
    }
    stop(signal);
    if(movie)return MediaExport.muxWebM(width,height,n/fps,packets);
    if(!ppt)add('manifest.json',JSON.stringify({format:'aether.frames.v1',fps,frames:manifest},null,2));
    return finish(ppt?'application/vnd.openxmlformats-officedocument.presentationml.presentation':'application/zip');
  }

  function controls(id,label=lang('Export frames','連続フレームを書き出す')){
    return `<details><summary>${label} · PPTX / PNG${supported('mp4')?' / MP4':''}${supported('webm')?' / WebM':''}</summary>
      <div class="split"><label>${lang('Format','形式')}<div class="select"><select id="${id}Fmt">
      <option value="pptx">PowerPoint · PPTX</option><option value="png">PNG · ZIP</option>
      ${supported('mp4')?'<option value="mp4">MP4 · H.264</option>':''}
      ${supported('webm')?'<option value="webm">WebM</option>':''}</select></div></label>
      <label>${lang('Frames (even spacing)','出力枚数（等間隔）')}<input type="number" id="${id}Count" min="2" step="1"></label>
      <label>${lang('Image width','横幅')}<div class="select"><select id="${id}Width"><option>1280</option><option selected>1920</option><option>3840</option></select></div></label>
      <label id="${id}Rate">fps<input type="number" id="${id}Fps" value="3" min="1" max="60" step="1"></label></div>
      <div class="row"><button id="${id}Save" type="button" class="btn">${lang('Export','書き出す')}</button>
      <span class="pill" id="${id}Info" role="status"></span></div></details>`;
  }
  function bind(id,{view,frames,name='Aether',stop:pause,limit=frames.length,min=2}){
    const el=s=>document.getElementById(id+s);
    const button=el('Save'),info=el('Info'),count=el('Count'),format=el('Fmt'),fps=el('Fps'),width=el('Width');
    const label=button.textContent,max=Math.min(250,limit);
    const reset=()=>{
      const mp4=format.value==='mp4';
      el('Rate').style.display=mp4||format.value==='webm'?'':'none';
      width.options[2].disabled=mp4;
      if(mp4&&+width.value>1920)width.value='1920';
      fps.max=mp4?40:60;
      if(+fps.value>+fps.max)fps.value=fps.max;
      info.textContent=lang('Source frames: ','元の枚数 ')+limit+' · '+lang('Max. ','最大 ')+max;
    };
    count.min=min;count.max=max;count.value=Math.min(24,max);
    format.onchange=reset;reset();
    let running;
    button.onclick=async()=>{
      if(running)return running.abort();
      let capture;
      try{
        const n=+count.value,kind=format.value;
        const range=min===max?String(min):min+'–'+max;
        check(count.checkValidity()&&n>=min,lang('Choose '+range+' frames.','出力枚数は '+range+' 枚で指定してください。'));
        const video=kind==='webm'||kind==='mp4';
        check(!video||fps.checkValidity()&&+fps.value>=1,'1–'+fps.max+' fps');
        pause?.();
        const source=typeof frames==='function'?frames():frames;
        const chosen=Array.from({length:n},(_,i)=>{
          const f=source[Math.round(i*(source.length-1)/(n-1))];
          return {...f,title:defaultTitle(f.title)};
        });
        const w=+width.value;
        capture=MediaExport.captureFrames(view,chosen,{width:w,height:w*9/16});
        running=new AbortController();
        for(const x of [count,format,fps,width])x.disabled=true;
        button.textContent=lang('Cancel','中止');
        info.textContent='0 / '+n;
        const render=(f,i)=>{
          const c=capture.draw(i,n);
          if(kind==='pptx')return c;
          const g=c.getContext('2d');
          g.save();g.resetTransform();g.scale(w/1280,w/1280);
          g.fillStyle='#182E40';g.font='600 21px Arial, sans-serif';
          g.fillText(f.title+'   ·   '+f.subtitle,30,39,1000);
          g.textAlign='right';g.fillStyle='#126A85';g.fillText('Step '+f.step,1250,39,210);
          g.font='20px Arial, sans-serif';g.textAlign='left';g.fillStyle='#35465A';
          g.fillText(f.caption,30,693,1220);g.restore();
          return c;
        };
        const blob=await make({format:kind,frames:chosen,render,fps:video?+fps.value:3,signal:running.signal,
          progress:(i,total)=>{info.textContent=i+' / '+total}});
        stop(running.signal);
        download(name+'-frames.'+(kind==='png'?'zip':kind),blob);
      }catch(e){info.textContent=e.name==='AbortError'?lang('Cancelled','中止しました'):e.message}
      finally{
        capture?.dispose();running=null;
        button.textContent=label;
        for(const x of [count,format,fps,width])x.disabled=false;
      }
    };
    return ()=>running?.abort();
  }
  globalThis.FrameExport=Object.freeze({make,supported,controls,bind,archive,defaultTitle});
})();
