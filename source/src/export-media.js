// Offline capture from 3D geometry. No screen capture, real-time recording,
// browser extension or remote encoder. Container specifications: docs/media.md.
;(() => {
  'use strict';
  const noop = () => {};
  const yieldUI = () => new Promise(resolve => setTimeout(resolve, 0));
  const stop = signal => {
    if (signal?.aborted) throw new DOMException('書き出しを中止しました。', 'AbortError');
  };
  function check(ok, message) { if (!ok) throw new Error(message); }
  function supported() {
    if (typeof document === 'undefined') return false;
    if (globalThis.VideoFrame && globalThis.VideoEncoder?.isConfigSupported) return true;
    const c = document.createElement('canvas');
    c.width = c.height = 2;
    return c.toDataURL('image/webp').startsWith('data:image/webp');
  }

  // Rotate the original camera basis by a known angle, avoiding drift from
  // accumulated matrix multiplications. Positions and normals rotate together.
  function turn(m, angle) {
    const c = Math.cos(angle), s = Math.sin(angle);
    return m.map((v,i) => i<3 ? c*v+s*m[i+6] : i<6 ? v : c*v-s*m[i-6]);
  }

  // One fixed orthographic scale per export. For a full turn the horizontal
  // envelope of a projected point is its distance to the camera's Y axis.
  function fit(state, frames, rotate, width, height) {
    let x0=Infinity, x1=-Infinity, y0=Infinity, y1=-Infinity;
    const m = state.m, c = state.center, orbital = state.mode === 'orbital';
    function include(x,y,z,r) {
      const u = x*m[0]+y*m[1]+z*m[2], v = x*m[3]+y*m[4]+z*m[5];
      const dx = rotate ? Math.hypot(u,x*m[6]+y*m[7]+z*m[8]) : u;
      x0=Math.min(x0,(rotate ? -dx : dx)-r); x1=Math.max(x1,dx+r);
      y0=Math.min(y0,v-r); y1=Math.max(y1,v+r);
    }
    const f = orbital ? .65 : state.style === 'space' ? 1.85 : state.style === 'wire' ? .38 : 1;
    for (const frame of frames || [state]) {
      for (const p of frame.atoms) {
        const r=(p.el==='H' ? .29 : p.el==='O' ? .423 : p.el==='C' ? .448 : .402)*f;
        include(p.x-c[0],p.y-c[1],p.z-c[2],r);
      }
    }
    if (orbital) {
      const {points,step} = state.mesh;
      for(let n=0; n<points.length; n+=7) include(points[n],points[n+1],points[n+2],step*1.1);
    }
    const scale = Math.min(width*.82/(x1-x0),height*.82/(y1-y0));
    state.dx = -scale*(x0+x1)/2;
    state.dy = scale*(y0+y1)/2 - .002*height;
    return scale;
  }

  function prepare(view, options, movie) {
    const {width=movie?1280:3600, height=movie?720:2400, background='white'} = options;
    check(Number.isInteger(width) && Number.isInteger(height) && Math.min(width,height)>=64 &&
          Math.max(width,height)<=8192 && width*height <= (movie ? 9e6 : 24e6),
          '画像は 64〜8192 px の範囲で、静止画は 2400 万画素、動画は 900 万画素以内にしてください。');
    check((/^#[a-f0-9]{6}$/i.test(background)||['white','dark','transparent'].includes(background)) && !(movie && background==='transparent'),
          '動画の背景には白またはダークを選択してください。');
    check(view?.atoms?.length && view.m?.length===9 && view.center?.length===3, '分子を表示してから書き出してください。');
    const s = structuredClone(view), frames = movie && options.frames ? structuredClone(options.frames) : null;
    if (frames) {
      check(frames.length>=2 && frames.length<=250 && frames.every(f => f.atoms?.length===s.atoms.length &&
        f.atoms.every((a,i)=> a.el===s.atoms[i].el && [a.x,a.y,a.z].every(Number.isFinite))),
        '同じ原子の順序で記録した 2〜250 点の構造が必要です。');
      s.mode='structure'; s.mesh=null; s.charges=[];
    }
    check(s.mode!=='orbital' || s.mesh?.points?.length, '軌道の計算と描画が終わってから書き出してください。');
    s.selected=[]; s.spin=false; s.appear=1;
    if (typeof options.labels==='boolean') s.labels=options.labels;
    const logicalHeight = 640 * Math.max(1,height/width), logicalWidth = logicalHeight*width/height;
    const dpr = height/logicalHeight;
    const pixelArea = width*height;
    // The renderer crops atom-only buffers before sampling. Budget the
    // uncropped orbital case separately. A 2× grid enables alpha-aware AA.
    const budget = s.mode!=='orbital' && options.fit!==false ? 35e6 : 20e6;
    const factor = Math.min(movie&&pixelArea>1.1e6 ? 1.25 : 2, Math.sqrt(budget/pixelArea));
    const config = {width:logicalWidth, height:logicalHeight, dpr, night:background==='dark',
      labels:options.labels, factor:dpr*Math.max(1,factor)};
    if(options.frame){
      const {x,y,aspect,scale}=options.frame;
      check([x,y,aspect,scale].every(Number.isFinite)&&scale>0&&Math.abs(width/height-aspect)<.002,'構図と画像の縦横比を合わせてください。');
      s.frame={x,y,aspect,scale};
      config.scale=logicalHeight*scale;
    } else if (options.fit!==false || movie) {
      delete s.frame;
      config.scale = fit(s,frames,movie&&!frames,logicalWidth,logicalHeight);
    } else {
      // Match zoom and pan in a resized viewport when requested.
      const screen = document.getElementById('scene');
      s.dx *= logicalWidth/(screen?.clientWidth||logicalWidth);
      s.dy *= logicalHeight/(screen?.clientHeight||logicalHeight);
    }
    const canvas = document.createElement('canvas');
    canvas.width=width; canvas.height=height;
    const painter = Renderer.create(canvas,null,noop,noop);
    const state = Object.assign(painter.state,s), initial = s.m;
    const ctx = canvas.getContext('2d');
    function draw(index,count) {
      if (frames) {
        state.atoms = frames[index].atoms;
        state.bonds = Molecule.bonds(state.atoms);
      } else if (movie) {
        state.m = turn(initial,2*Math.PI*index/count);
      }
      painter.draw(false,config);
      if (background!=='transparent') {
        ctx.save();
        ctx.resetTransform();
        ctx.globalCompositeOperation='destination-over';
        ctx.fillStyle=background==='dark' ? '#101827':background==='white'?'#ffffff':background;
        ctx.fillRect(0,0,width,height);
        ctx.restore();
      }
      return canvas;
    }
    return {draw,width,height,steps:frames?.length, dispose() {
      painter.dispose(); canvas.width=canvas.height=1;
    }};
  }

  function blobOf(canvas,type,quality) {
    return new Promise((resolve,reject) => canvas.toBlob(blob => {
      if (blob && blob.type===type) resolve(blob);
      else reject(new Error('このブラウザーで画像を生成できません。解像度を下げるか別のブラウザーをお試しください。'));
    },type,quality));
  }

  function uint(value, size=1) {
    while(value >= 256**size) size++;
    const bytes = new Uint8Array(size);
    for(let i=size-1;i>=0;i--) { bytes[i]=value%256; value=Math.floor(value/256); }
    return bytes;
  }

  // PNG pHYs uses pixels per metre. Replace existing canvas density metadata
  // without decompressing or recompressing the pixel data.
  async function density(blob,dpi) {
    const bytes = new Uint8Array(await blob.arrayBuffer()), view = new DataView(bytes.buffer);
    const ppm = Math.round(dpi/.0254);
    const payload = Uint8Array.of(112,72,89,115,...uint(ppm,4),...uint(ppm,4),1);
    let crc = -1;
    for (const byte of payload) {
      crc ^= byte;
      for(let k=0;k<8;k++) crc=(crc>>>1)^((crc&1)?0xedb88320:0);
    }
    let at=33, after=33;
    while(at+12<=bytes.length) {
      const type=view.getUint32(at+4);
      if(type===0x70485973) { after=at+12+view.getUint32(at); break; }
      if(type===0x49444154) { after=at; break; }
      at+=view.getUint32(at)+12;
    }
    return new Blob([blob.slice(0,at),uint(9,4),payload,uint((~crc)>>>0,4),blob.slice(after)],{type:'image/png'});
  }
  async function png(view, options={}) {
    const {signal,onProgress=noop,dpi=300} = options;
    check(Number.isInteger(dpi) && dpi>=1 && dpi<=4800,'解像度は 1〜4800 dpi の整数で指定してください。');
    stop(signal);
    const capture = prepare(view,options,false);
    try {
      onProgress(0); await yieldUI(); stop(signal);
      const canvas = capture.draw(0,1);
      onProgress(.7); stop(signal);
      const image = await density(await blobOf(canvas,'image/png'),dpi);
      stop(signal); onProgress(1);
      return image;
    } finally { capture.dispose(); }
  }

  // EBML, single VP8 track, millisecond timebase. Write an explicit duration,
  // keyframe index and SeekHead so desktop players can seek through the file.
  function ebml(id,...parts) {
    const payload = new Blob(parts);
    let w=1;
    while(payload.size>=128**w-1) w++;
    return new Blob([uint(id),uint(128**w+payload.size,w),payload]);
  }
  function webm(width,height,seconds,packets) {
    const e=ebml, ms=seconds*1000, duration=new DataView(new ArrayBuffer(8));
    duration.setFloat64(0,ms);
    const header=e(0x1a45dfa3,e(0x4286,uint(1)),e(0x42f7,uint(1)),e(0x42f2,uint(4)),e(0x42f3,uint(8)),
      e(0x4282,'webm'),e(0x4287,uint(2)),e(0x4285,uint(2)));
    const info=e(0x1549a966,e(0x2ad7b1,uint(1000000)),e(0x4489,duration),e(0x4d80,'Aether'),e(0x5741,'Aether'));
    const tracks=e(0x1654ae6b,e(0xae,e(0xd7,uint(1)),e(0x73c5,uint(1)),e(0x83,uint(1)),e(0x86,'V_VP8'),
      e(0x23e383,uint(Math.round(ms*1e6/packets.length))),e(0xe0,e(0xb0,uint(width)),e(0xba,uint(height)))));
    const seek = pos=>e(0x114d9b74,e(0x4dbb,e(0x53ab,uint(0x1c53bb6b)),e(0x53ac,uint(pos,8))));
    const clusters=[], cues=[];
    let position=seek(0).size+info.size+tracks.size;
    for(let index=0; index<packets.length;) {
      const base = packets[index].time, blocks=[];
      check(packets[index].key,'動画のキーフレームを取得できませんでした。');
      do {
        const {time,key,data}=packets[index++];
        const relative=time-base;
        check(relative>=0 && relative<=32767,'動画の時刻が範囲外です。');
        blocks.push(e(0xa3,Uint8Array.of(0x81,relative>>8,relative&255,key?0x80:0),data));
      } while(index<packets.length && !(packets[index].key && packets[index].time-base>=990));
      const cluster=e(0x1f43b675,e(0xe7,uint(base)),...blocks);
      clusters.push(cluster);
      cues.push(e(0xbb,e(0xb3,uint(base)),e(0xb7,e(0xf7,uint(1)),e(0xf1,uint(position)))));
      position+=cluster.size;
    }
    const segment=e(0x18538067,seek(position),info,tracks,...clusters,e(0x1c53bb6b,...cues));
    return new Blob([header,segment],{type:'video/webm'});
  }

  // Browsers without WebCodecs can supply a native VP8 keyframe in each lossy
  // WebP image. Skip arbitrary ancillary RIFF chunks, including padding bytes.
  async function webpFrame(canvas,time) {
    const blob=await blobOf(canvas,'image/webp',.94);
    const bytes=new DataView(await blob.arrayBuffer());
    for(let i=12; i+8<=bytes.byteLength;) {
      const len=bytes.getUint32(i+4,true);
      if(bytes.getUint32(i)===0x56503820 && i+8+len<=bytes.byteLength)
        return {key:true,time,data:blob.slice(i+8,i+8+len)};
      i+=8+len+len%2;
    }
    throw new Error('VP8 を生成できません。このブラウザーで動画の書き出しは利用できません。');
  }

  async function video(view, options={}) {
    const {seconds=6,fps=30,signal,onProgress=noop} = options;
    check(supported(),'このブラウザーで動画の書き出しは利用できません。');
    check(Number.isFinite(seconds) && seconds>=.25 && seconds<=30 && Number.isInteger(fps) && fps>=1 && fps<=60,
          '長さは 0.25〜30 秒、フレームレートは 1〜60 fps の範囲で指定してください。');
    stop(signal);
    const capture=prepare(view,options,true);
    const {width,height}=capture;
    const count=capture.steps || Math.max(2,Math.round(fps*seconds));
    const rate=count/seconds;
    const config={codec:'vp8',width,height,framerate:Math.max(1,rate),latencyMode:'quality',
      bitrate:Math.min(48e6,Math.max(2e6,Math.round(width*height*rate*.38)))};
    const packets=[];
    let encoder=null, error=null;
    try {
      onProgress(0);
      if (globalThis.VideoFrame && globalThis.VideoEncoder?.isConfigSupported &&
          (await VideoEncoder.isConfigSupported(config).catch(()=>null))?.supported) {
        encoder=new VideoEncoder({
          output(chunk) {
            const data=new Uint8Array(chunk.byteLength);
            chunk.copyTo(data);
            packets.push({key:chunk.type==='key',time:Math.round(chunk.timestamp/1000),data});
          },
          error(e) { error=e; },
        });
        encoder.configure(config);
      }
      const us=i=>Math.round(i*seconds*1e6/count);
      for(let i=0;i<count;i++) {
        await yieldUI(); stop(signal);
        if (error) throw error;
        const canvas=capture.draw(i,count);
        if (encoder) {
          const frame=new VideoFrame(canvas,{timestamp:us(i),duration:us(i+1)-us(i),alpha:'discard'});
          try { encoder.encode(frame,{keyFrame:i%Math.max(1,Math.round(rate))===0}); }
          finally { frame.close(); }
          while(encoder.encodeQueueSize>4 && !error) { await yieldUI(); stop(signal); }
        } else packets.push(await webpFrame(canvas,Math.round(us(i)/1000)));
        onProgress((i+1)/count*.98);
      }
      stop(signal);
      if (encoder) await encoder.flush();
      if (error) throw error;
      packets.sort((a,b)=>a.time-b.time);
      check(packets.length===count && packets.every((p,i)=>p.time===Math.round(us(i)/1000)),
        '動画のフレームが欠落しました。解像度を下げてもう一度お試しください。');
      stop(signal);
      const blob=webm(width,height,seconds,packets);
      onProgress(1);
      return blob;
    } finally {
      if (encoder && encoder.state!=='closed') encoder.close();
      capture.dispose();
    }
  }
  globalThis.MediaExport=Object.freeze({png,video,supported,muxWebM:webm,webpFrame,
    captureFrames:(view,frames,options={})=>prepare(view,{...options,frames},true)});
})();
