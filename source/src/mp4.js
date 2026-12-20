// Offline, silent, single-track MP4 for a constant frame sequence. Encoded
// samples are kept in decode order. Reject reordering rather than assuming
// a composition timeline for arbitrary external AVC data.
;(()=>{
  'use strict';
  const lang=(en,ja)=>globalThis.interfaceLanguage==='ja'?ja:en;
  const check=(condition,message)=>{if(!condition)throw Error(message)};
  const stop=signal=>{if(signal?.aborted)throw new DOMException('Export cancelled','AbortError')};
  const tooBig=()=>lang('MP4 exceeds 512 MB. Choose fewer frames or a smaller size.','MP4 が 512 MB を超えました。枚数か横幅を減らしてください。');
  const fallback=()=>lang('H.264 encoding unavailable. Try 1280 × 720, WebM or PNG.','H.264 に対応していません。1280 × 720、WebM または PNG をお試しください。');
  const unavailable=()=>lang('The H.264 encoder dropped or reordered a frame. Try fewer pixels or use WebM.','H.264 でフレームが欠落または入れ替わりました。解像度を下げるか WebM を選んでください。');
  const ascii=s=>Uint8Array.from(s,c=>c.charCodeAt(0));
  const zeros=n=>new Uint8Array(n);
  function integers(size,list){
    const out=zeros(list.length*size),v=new DataView(out.buffer);
    for(let i=0;i<list.length;i++){
      const n=list[i];
      check(Number.isSafeInteger(n)&&n>=0&&n<2**(8*size),'MP4 field out of range');
      if(size===2)v.setUint16(2*i,n);else v.setUint32(4*i,n);
    }
    return out;
  }
  const short=(...values)=>integers(2,values),long=(...values)=>integers(4,values);
  function box(type,...parts){
    const size=8+parts.reduce((s,p)=>s+p.length,0);
    const out=zeros(size);out.set(long(size));out.set(ascii(type),4);
    let at=8;
    for(const p of parts){out.set(p,at);at+=p.length}
    return out;
  }
  const full=(type,flags,...parts)=>box(type,long(flags),...parts);
  const matrix=long(0x10000,0,0,0,0x10000,0,0,0,0x40000000);
  const scale=90000;
  const maxBytes=512000000;
  function mux(width,height,fps,config,packets,bytes){
    const count=packets.length;
    const at=i=>Math.round(i*scale/fps),duration=at(count);
    const ftyp=box('ftyp',ascii('isom'),long(512),ascii('isomiso2avc1mp41'));
    const mvhd=full('mvhd',0,long(0,0,scale,duration,0x10000),short(0x100,0),zeros(8),matrix,zeros(24),long(2));
    const tkhd=full('tkhd',7,long(0,0,1,0,duration),zeros(16),matrix,long(width*65536,height*65536));
    const mdhd=full('mdhd',0,long(0,0,scale,duration),short(0x55c4,0)); // language und
    const hdlr=full('hdlr',0,long(0),ascii('vide'),zeros(12),ascii('Aether H.264\0'));
    const vmhd=full('vmhd',1,zeros(8));
    const dinf=box('dinf',full('dref',0,long(1),full('url ',1)));
    const compressor=zeros(32);
    compressor[0]=6;compressor.set(ascii('Aether'),1);
    const avc1=box('avc1',zeros(6),short(1),zeros(16),short(width,height),
      long(0x00480000,0x00480000,0),short(1),compressor,short(24,0xffff),box('avcC',config));
    const stsd=full('stsd',0,long(1),avc1);
    const times=[],sync=[];
    for(let i=0;i<count;i++){
      const duration=at(i+1)-at(i);
      if(times.at(-1)===duration)times[times.length-2]++;
      else times.push(1,duration);
      if(packets[i].key)sync.push(i+1);
    }
    check(sync[0]===1&&config?.[0]===1&&config.length>=7,unavailable());
    const stts=full('stts',0,long(times.length/2),integers(4,times));
    const stss=full('stss',0,long(sync.length),integers(4,sync));
    // One contiguous chunk. The sample sizes allow seeking to any keyframe.
    const stsc=full('stsc',0,long(1,1,count,1));
    const stsz=full('stsz',0,long(0,count),integers(4,packets.map(p=>p.data.length)));
    function metadata(offset){
      const stco=full('stco',0,long(1,offset));
      const stbl=box('stbl',stsd,stts,stss,stsc,stsz,stco);
      const minf=box('minf',vmhd,dinf,stbl);
      const mdia=box('mdia',mdhd,hdlr,minf);
      return box('moov',mvhd,box('trak',tkhd,mdia));
    }
    // Place moov before mdat, allowing playback before full download.
    const offset=ftyp.length+metadata(0).length+8;
    check(offset+bytes<=maxBytes,tooBig());
    return new Blob([ftyp,metadata(offset),long(bytes+8),ascii('mdat'),...packets.map(p=>p.data)],{type:'video/mp4'});
  }
  function supported(){
    return !!(globalThis.VideoEncoder?.isConfigSupported&&globalThis.VideoFrame&&
      globalThis.document?.createElement('video')?.canPlayType('video/mp4; codecs="avc1.42001f"'));
  }
  async function configure(width,height,fps){
    const mb=Math.ceil(width/16)*Math.ceil(height/16);
    const mbps=mb*Math.max(1,fps);
    const levels=[['1f',3600,108000],['20',5120,216000],['28',8192,245760],['2a',8704,522240],
      ['32',22080,589824],['33',36864,983040],['34',36864,2073600]];
    const level=levels.find(([,max,rate])=>mb<=max&&mbps<=rate)?.[0];
    check(level,fallback());
    const bitrate=Math.min(16000000,Math.max(1500000,Math.round(width*height*Math.max(6,fps)*.21)));
    const base={width,height,framerate:fps,bitrate,latencyMode:'realtime',avc:{format:'avc'}};
    // Baseline first so the sample table needs no presentation-time offsets.
    for(const prefix of ['4200','42E0','4D40','6400']){
      const config={...base,codec:'avc1.'+prefix+level};
      if((await VideoEncoder.isConfigSupported(config).catch(()=>null))?.supported)return config;
    }
    throw Error(fallback());
  }
  async function encode({count,fps,next,progress,signal}){
    check(supported(),fallback());
    stop(signal);
    const first=await next(0),{width,height}=first;
    check(width%2===0&&height%2===0&&width*height<=8294400&&Math.min(width,height)>=32,
      lang('Choose even dimensions from 32 px up to 4K.','縦横とも 32 px 以上の偶数、最大 4K を指定してください。'));
    const options=await configure(width,height,fps);
    stop(signal);
    const us=i=>Math.round(1e6*i/fps);
    const packets=[];
    let config,bytes=0,error;
    const encoder=new VideoEncoder({
      error:e=>{error=e},
      output(chunk,metadata){
        if(error)return;
        try{
          const description=metadata?.decoderConfig?.description;
          if(description){
            const d=ArrayBuffer.isView(description)?new Uint8Array(description.buffer,description.byteOffset,description.byteLength):new Uint8Array(description);
            if(config)check(config.length===d.length&&config.every((b,i)=>d[i]===b),unavailable());
            else config=d.slice();
          }
          check(chunk.timestamp===us(packets.length)&&chunk.byteLength>0,unavailable());
          bytes+=chunk.byteLength;
          check(bytes<=maxBytes,tooBig());
          const data=zeros(chunk.byteLength);chunk.copyTo(data);
          packets.push({data,key:chunk.type==='key'});
        }catch(e){error=e}
      }
    });
    try{
      encoder.configure(options);
      for(let i=0;i<count;i++){
        stop(signal);if(error)throw error;
        const canvas=i?await next(i):first;
        check(canvas.width===width&&canvas.height===height,'MP4 frame dimensions differ');
        const frame=new VideoFrame(canvas,{timestamp:us(i),duration:us(i+1)-us(i),alpha:'discard'});
        try{encoder.encode(frame,{keyFrame:i%Math.max(1,Math.round(fps))===0})}
        finally{frame.close()}
        while(encoder.encodeQueueSize>3&&!error){
          stop(signal);
          await new Promise(resolve=>setTimeout(resolve,2));
        }
        progress(i+1,count);
      }
      stop(signal);
      if(error)throw error;
      await encoder.flush();
      if(error)throw error;
      stop(signal);
      check(config&&packets.length===count,unavailable());
      return mux(width,height,fps,config,packets,bytes);
    }finally{
      if(encoder.state!=='closed')encoder.close();
    }
  }
  globalThis.MP4Export=Object.freeze({supported,encode});
})();
