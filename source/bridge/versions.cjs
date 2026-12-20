'use strict';
// Private gzip snapshots. Only opaque generated identifiers ever reach the filesystem.
const fs=require('node:fs'), path=require('node:path'), os=require('node:os'), crypto=require('node:crypto');
const {gunzipSync}=require('node:zlib');
const MiB=1024**2,max=16*MiB,sha=b=>crypto.createHash('sha256').update(b).digest('hex');
const check=(ok,msg)=>{if(!ok)throw Error(msg||'Invalid private snapshot.')};
const id=x=>typeof x==='string'&&/^[0-9a-f]{32}$/.test(x);
const digest=x=>typeof x==='string'&&/^[0-9a-f]{64}$/.test(x);
const title=x=>typeof x==='string'&&x.trim()&&x.length<=128&&!/[\0-\x1f\x7f]/.test(x);
const keep=x=>[0,5,12,24,50].includes(x);
function privateDir(){
  const base=process.env.AETHER_CACHE||path.join(os.homedir(),'.aether');
  const root=path.join(path.resolve(base),'versions-v1');
  const dir=path.join(root,process.env.AETHER_PROJECT?sha(path.resolve(process.env.AETHER_PROJECT)).slice(0,32):'default');
  for(const folder of [root,dir]){
    fs.mkdirSync(folder,{mode:0o700,recursive:true});
    check(fs.lstatSync(folder).isDirectory());
  }
  return dir;
}
function execute(m){
  const fields={list:[],appearance:['theme'],open:['id'],drop:['id'],save:['title','pinned','data','digest'],keep:['keep']};
  check(m&&Object.getPrototypeOf(m)===Object.prototype&&Object.hasOwn(fields,m.op)&&
    Object.keys(m).every(k=>k==='op'||fields[m.op].includes(k))&&fields[m.op].length===Object.keys(m).length-1);
  const dir=privateDir(),index=path.join(dir,'index.json');
  const filename=k=>{check(id(k));return path.join(dir,k+'.aether')};
  function read(file,limit){
    const st=fs.lstatSync(file);
    check(st.isFile()&&st.size>0&&st.size<=limit);
    return fs.readFileSync(file);
  }
  const db=fs.existsSync(index)?JSON.parse(read(index,MiB)):{keep:12,items:[]};
  check(keep(db.keep)&&Array.isArray(db.items)&&db.items.length<=256&&db.items.every(x=>
    id(x.id)&&digest(x.digest)&&title(x.title)&&typeof x.pinned==='boolean'&&Number.isSafeInteger(x.time)&&
    Number.isSafeInteger(x.size)&&x.size>0&&x.size<=max));
  let items=db.items;
  const out=()=>({keep:db.keep,items,...(db.theme?{theme:db.theme}:{})});
  if(m.op==='list')return out();
  let incoming=null,file;
  if(m.op==='drop'||m.op==='open'){
    const entry=items.find(x=>x.id===m.id);
    check(entry,'Version not found.');
    if(m.op==='open'){
      const bytes=read(filename(entry.id),max);
      check(bytes.length===entry.size&&sha(bytes)===entry.digest,'Snapshot checksum mismatch.');
      return {data:bytes.toString('base64'),digest:entry.digest};
    }
    items=items.filter(x=>x!==entry);
  }else if(m.op==='appearance'){
    check(['dark','light','system'].includes(m.theme));
    db.theme=m.theme;
  }else if(m.op==='keep'){
    check(keep(m.keep));
    db.keep=m.keep;
  }else{
    check(title(m.title)&&typeof m.pinned==='boolean'&&typeof m.data==='string'&&digest(m.digest));
    if(!m.pinned&&(!db.keep||items[0]?.digest===m.digest))return out();
    incoming=Buffer.from(m.data,'base64');
    check(incoming.length&&incoming.length<=max&&incoming.toString('base64')===m.data&&sha(incoming)===m.digest);
    const raw=gunzipSync(incoming,{maxOutputLength:max});
    const bundle=JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(raw));
    check(bundle?.format==='aether.bundle.v1'&&bundle.project?.format==='aether.project.v1'&&
      Array.isArray(bundle.project.atoms)&&bundle.project.atoms.length>0);
    const entry={id:crypto.randomBytes(16).toString('hex'),time:Date.now(),size:incoming.length,
      pinned:m.pinned,title:m.title,digest:m.digest};
    items=[entry,...items];file=filename(entry.id);
    let bytes=0,count=0;
    items=items.filter(x=>x.pinned||(++count<=db.keep&&(bytes+=x.size)<=64*MiB));
    check(items.length<=256&&items.reduce((n,x)=>n+x.size,0)<=256*MiB,'Version storage full. Export and delete older saved versions.');
  }
  const obsolete=db.items.filter(x=>!items.includes(x));
  const tmp=path.join(dir,crypto.randomUUID()+'.tmp');
  if(file)fs.writeFileSync(file,incoming,{flag:'wx',mode:0o600});
  try{
    fs.writeFileSync(tmp,JSON.stringify(out()),{flag:'wx',mode:0o600});
    fs.renameSync(tmp,index);
  }catch(e){if(file)fs.unlinkSync(file);throw e}
  finally{if(fs.existsSync(tmp))fs.unlinkSync(tmp)}
  for(const old of obsolete)fs.unlinkSync(filename(old.id));
  return out();
}
async function respond(req,res,{token,authority,origin}){
  const send=(status,result)=>{
    if(!req.complete)res.setHeader('Connection','close');
    res.writeHead(status,{'Content-Type':'application/json; charset=utf-8','Cache-Control':'no-store',
      'Cross-Origin-Resource-Policy':'same-origin','X-Content-Type-Options':'nosniff'});
    res.end(JSON.stringify(result));
  };
  const h=req.headers;
  if(req.method!=='POST'||h.host!==authority||req.headersDistinct.host?.length!==1||h.origin!==origin||
      (h['sec-fetch-site']&&h['sec-fetch-site']!=='same-origin')||h['x-aether-session']!==token)
    return send(403,{error:'Open the private Aether session again.'});
  if(h['content-type']!=='application/json'||h['content-encoding']||h['transfer-encoding']||
      !h['content-length']||Number(h['content-length'])>23*MiB)return send(400,{error:'Invalid version request size.'});
  try{
    const chunks=[];for await(const b of req)chunks.push(b);
    send(200,execute(JSON.parse(new TextDecoder('utf-8',{fatal:true}).decode(Buffer.concat(chunks)))));
  }catch(e){
    send(400,{error:/^(Version storage full|Version not found|Snapshot checksum)/.test(e.message)?e.message:'Could not read or write the private snapshot.'});
  }
}
module.exports={respond,execute};
