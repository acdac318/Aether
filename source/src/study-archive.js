'use strict';
// A small ZIP32 writer for generated study files. File names never come from the input plan.
;(()=>{
  const utf8=new TextEncoder();
  const lookup=Uint32Array.from({length:256},(_,i)=>{
    let n=i;
    for(let k=0;k<8;k++)n=n&1?(n>>>1)^0xedb88320:n>>>1;
    return n;
  });
  const crc=bytes=>{
    let n=0xffffffff;
    for(const v of bytes)n=(n>>>8)^lookup[(n^v)&255];
    return (n^0xffffffff)>>>0;
  };
  function record(length,fields){
    const v=new DataView(new ArrayBuffer(length));
    for(const [offset,width,n] of fields)v['setUint'+width](offset,n,true);
    return v.buffer;
  }
  async function pack(files){
    const body=[],dir=[];
    let offset=0,len=0;
    for(const [key,value] of Object.entries(files)){
      if(!/^[a-zA-Z0-9_-]+\.[a-z0-9]{2,6}$/.test(key))throw Error('Invalid archive name');
      const name=utf8.encode(key),bytes=utf8.encode(value);
      let method=0,content=bytes;
      try{
        const stream=new Blob([bytes]).stream().pipeThrough(new CompressionStream('deflate-raw'));
        const zipped=new Uint8Array(await new Response(stream).arrayBuffer());
        if(zipped.length<bytes.length){method=8;content=zipped}
      }catch{ /* Uncompressed ZIP entries also work in older browsers. */ }
      const fields=[[4,16,20],[6,16,0x800],[8,16,method],[12,16,33],[14,32,crc(bytes)],[18,32,content.length],[22,32,bytes.length],[26,16,name.length]];
      body.push(record(30,[[0,32,0x04034b50],...fields]),name,content);
      dir.push(record(46,[[0,32,0x02014b50],[4,16,20],...fields.map(([o,w,v])=>[o+2,w,v]),[42,32,offset]]),name);
      offset+=30+name.length+content.length;len+=46+name.length;
    }
    const count=dir.length/2;
    const end=record(22,[[0,32,0x06054b50],[8,16,count],[10,16,count],[12,32,len],[16,32,offset]]);
    return new Blob([...body,...dir,end],{type:'application/zip'});
  }
  globalThis.StudyArchive=Object.freeze({pack});
})();
