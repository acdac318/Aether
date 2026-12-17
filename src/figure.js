// Orthographic and perspective molecular figures. No dependencies beyond model.js.
// Lengths in ångström. Camera coordinates have +y up and +z toward the viewer.
;(() => {
  'use strict';
  const {abs,max,min,hypot,cos,sin,sqrt,PI,round,ceil,floor}=Math;
  const baseColors={H:'#B6BDC6',C:'#34383E',O:'#D74750',N:'#336AC4'};
  const defaults={
    renderer:'pathtracing',resolution:[1600,1000],background:'#FFFFFF',projection:'orthographic',
    material:{roughness:.48,metallic:.05},atoms:baseColors,lighting:'soft_studio',ambient_occlusion:true,
    camera:{rotation:[16,21,6],zoom:1,pan:[0,0],fov:35},
    samples:12,bounces:2,seed:41,tile:128,atom_scale:1,bond_radius:.099,exposure:1,
    publication:{width_mm:89,font_size:7,font:'Helvetica',labels:'none',title:''}
  };
  const presets={nature:{width_mm:89,font_size:7,font:'Helvetica'},'nature-wide':{width_mm:183,font_size:7,font:'Helvetica'},
    macromolecules:{width_mm:82.55,font_size:8,font:'Helvetica'},'macromolecules-wide':{width_mm:177.8,font_size:8,font:'Helvetica'}};
  const studio={direction:[-.50,.74,.67],color:'#fff9f0',power:1.03,radius:.34,ambient:.37};
  const check=(ok,msg)=>{if(!ok)throw Error(msg)};
  const record=v=>v&&typeof v==='object'&&!Array.isArray(v)&&[Object.prototype,null].includes(Object.getPrototypeOf(v));
  function keys(o,pattern,label){
    check(record(o),'Expected an object for '+label+'.');
    for(const k of Object.keys(o))check(Object.hasOwn(pattern,k),'Unsupported '+label+' field '+String(k).slice(0,48));
  }
  const real=(v,a,b)=>Number.isFinite(v)&&v>=a&&v<=b;
  const number=(n,a,b,label,integer=false)=>{check(real(n,a,b)&&(!integer||Number.isInteger(n)),label+' must be '+a+'–'+b+(integer?' (integer).':'.'));return n};
  const vector=(v,n,a,b,label)=>{check(Array.isArray(v)&&v.length===n&&Array.from(v).every(k=>real(k,a,b)),'Check '+label+' ('+n+' finite numbers).');return [...v]};
  const color=(s,label)=>{check(typeof s==='string'&&/^#[\da-f]{6}$/i.test(s),'Use #RRGGBB for '+label+'.');return s.toUpperCase()};
  const rgb=s=>[1,3,5].map(i=>parseInt(s.slice(i,i+2),16)/255);
  const linear=s=>rgb(s).map(a=>a<=.04045?a/12.92:((a+.055)/1.055)**2.4);
  const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
  const plus=(a,b,k=1)=>a.map((v,i)=>v+b[i]*k),diff=(a,b)=>plus(a,b,-1),mul=(a,k)=>a.map(x=>x*k);
  const unit=a=>mul(a,1/hypot(...a));
  const axes=[0,1,2];
  function validate(spec={}){
    keys(spec,defaults,'figure');
    const s={...defaults,...spec};
    check(s.renderer==='pathtracing','Renderer must be pathtracing.');
    s.resolution=vector(s.resolution,2,32,8192,'resolution');
    check(s.resolution.every(Number.isInteger)&&s.resolution[0]*s.resolution[1]<=33554432,'Use integer pixels up to 8192 per axis and 33,554,432 pixels in total.');
    if(s.background!=='transparent')s.background=color(s.background,'background');
    check(['orthographic','perspective'].includes(s.projection),'Unknown projection.');
    for(const [k,a,b,integer] of [['samples',1,256,true],['tile',32,512,true],['seed',0,4294967295,true],['bounces',1,5,true],['atom_scale',.25,4],['bond_radius',0,.35],['exposure',.05,12]])number(s[k],a,b,k,integer);
    check(typeof s.ambient_occlusion==='boolean','ambient_occlusion must be a boolean.');
    keys(s.camera,{...defaults.camera,span:0,target:[]},'camera');
    const c=s.camera={...defaults.camera,...s.camera};
    c.rotation=vector(c.rotation,3,-36000,36000,'rotation');
    c.pan=vector(c.pan,2,-2,2,'pan');
    if(Object.hasOwn(c,'target'))c.target=vector(c.target,3,-10000,10000,'target');
    if(Object.hasOwn(c,'span'))number(c.span,.01,10000,'camera.span');
    number(c.zoom,.02,50,'zoom');number(c.fov,3,120,'fov');
    keys(s.material,defaults.material,'material');
    s.material={...defaults.material,...s.material};
    number(s.material.roughness,.05,1,'roughness');number(s.material.metallic,0,1,'metallic');
    keys(s.publication,defaults.publication,'publication');
    const p=s.publication={...defaults.publication,...s.publication};
    number(p.width_mm,10,1000,'width_mm');number(p.font_size,3,60,'font_size');
    check(['Helvetica','Courier','Times-Roman'].includes(p.font)&&['none','index','element'].includes(p.labels),'Check vector font and labels.');
    check(typeof p.title==='string'&&p.title.length<=140&&!/[\x00-\x1f\x7f]/.test(p.title),'Use a single-line title up to 140 characters.');
    check(record(s.atoms)&&Object.keys(s.atoms).length<=103,'Expected an element color map in atoms.');
    s.atoms={...baseColors,...s.atoms};
    for(const [k,v] of Object.entries(s.atoms)){
      check(Molecule.elements.indexOf(k)>0,'Unknown element in palette.');
      s.atoms[k]=color(v,k);
    }
    if(s.lighting!=='soft_studio'){
      keys(s.lighting,studio,'lighting');
      const l=s.lighting={...studio,...s.lighting};
      l.direction=vector(l.direction,3,-10000,10000,'light direction');
      check(hypot(...l.direction)>1e-7,'Light direction must be nonzero.');
      l.color=color(l.color,'key light');
      number(l.power,0,20,'power');number(l.ambient,0,4,'ambient');number(l.radius,0,2,'radius');
    }
    return s;
  }
  function rotation(deg){
    const [a,b,c]=deg.map(f=>f*PI/180);
    const A=cos(a),B=cos(b),C=cos(c),u=sin(a),v=sin(b),w=sin(c);
    return [[B*C,C*v*u-w*A,C*v*A+w*u],[B*w,w*v*u+C*A,w*v*A-C*u],[-v,B*u,B*A]];
  }
  const atomRadius={H:.245,He:.25,Li:.423,Be:.39,B:.36,C:.355,N:.34,O:.329,F:.312,Ne:.31,P:.407,S:.40,Cl:.395,Br:.425,I:.453};
  function box(parts){
    return {lo:axes.map(k=>min(...parts.map(p=>p.lo[k]))),hi:axes.map(k=>max(...parts.map(p=>p.hi[k])))};
  }
  function tree(parts){
    const nodes=[],ordered=[];
    function insert(a){
      const b=box(a),pos=nodes.length;
      const node={...b,skip:0,first:0,count:0};nodes.push(node);
      if(a.length<=4){
        node.first=ordered.length;node.count=a.length;ordered.push(...a);
      }else{
        const widths=diff(b.hi,b.lo),axis=widths.indexOf(max(...widths));
        a.sort((p,q)=>p.lo[axis]+p.hi[axis]-q.lo[axis]-q.hi[axis]);
        const mid=a.length>>1;
        insert(a.slice(0,mid));insert(a.slice(mid));
      }
      node.skip=nodes.length;
      return pos;
    }
    insert(parts.slice());
    return {nodes,primitives:ordered};
  }
  function setUp(m,r,s){
    check(record(m)&&Array.isArray(m.atoms)&&m.atoms.length>=1&&m.atoms.length<=512,'Choose 1–512 atoms per panel.');
    const rotate=v=>r.map(row=>dot(row,v));
    const atoms=m.atoms.map((a,i)=>{
      check(record(a)&&Molecule.elements.indexOf(a.el)>0,'Invalid atom '+(i+1)+'.');
      const c=rotate(vector([a.x,a.y,a.z],3,-10000,10000,'atom '+(i+1)));
      const radius=(atomRadius[a.el]||.398)*s.atom_scale;
      const paint=s.atoms[a.el]||Molecule.color(a.el);
      return {index:i,el:a.el,c,radius,paint};
    });
    const links=m.links??Molecule.bonds(m.atoms);
    check(Array.isArray(links)&&links.length<=2048,'Use up to 2048 bonds per panel.');
    const bounds=box(atoms.map(a=>({lo:a.c.map(x=>x-a.radius),hi:a.c.map(x=>x+a.radius)})));
    const center=s.camera.target?rotate(s.camera.target):mul(plus(bounds.lo,bounds.hi),.5);
    const parts=[];
    function add(start,end,radius,paint){
      const d=diff(end,start),len=hypot(...d);
      if(len<1e-8&&start!==end)return;
      const axis=len?mul(d,1/len):[0,0,0];
      parts.push({x:start[0],y:start[1],z:start[2],u:axis[0],v:axis[1],w:axis[2],len,
        r:radius,albedo:linear(paint),lo:axes.map(j=>min(start[j],end[j])-radius),hi:axes.map(j=>max(start[j],end[j])+radius)});
    }
    for(const a of atoms){a.c=diff(a.c,center);add(a.c,a.c,a.radius,a.paint)}
    const edges=[];
    for(const pair of links){
      check(Array.isArray(pair)&&pair.length>=2&&pair[0]!==pair[1]&&pair.slice(0,2).every(k=>Number.isInteger(k)&&k>=0&&k<atoms.length),'Invalid bond indices.');
      const [a,b]=pair.map(i=>atoms[i]);
      const rad=min(s.bond_radius,.95*a.radius,.95*b.radius);
      if(!rad)continue;
      const mid=mul(plus(a.c,b.c),.5);
      if(hypot(...diff(a.c,b.c))<1e-5)continue;
      add(a.c,mid,rad,a.paint);add(mid,b.c,rad,b.paint);
      edges.push({a:a.index,b:b.index,radius:rad});
    }
    // Optional cell guides use the same world coordinates and ray tracer as the
    // molecule. Include endpoints in camera fitting without adding fake atoms.
    const guides=[];
    for(const line of m.cellLines??[]){
      const start=diff(rotate(vector(line.start,3,-10000,10000,'start')),center);
      const end=diff(rotate(vector(line.end,3,-10000,10000,'end')),center);
      const radius=number(line.radius??.02,.0001,.35,'radius');
      add(start,end,radius,color(line.color??'#526675','cell line'));
      guides.push({c:start,radius},{c:end,radius});
    }
    const {nodes,primitives}=tree(parts);
    return {atoms,edges,nodes,primitives,guides};
  }
  function prepare(molecules,spec){
    const s=validate(spec),[width,height]=s.resolution;
    const list=Array.isArray(molecules)?molecules:[molecules];
    check(list.length>=1&&list.length<=4&&width>=32*list.length,'Use 1–4 panels with at least 32 pixels each.');
    const panels=list.map(m=>setUp(m,rotation(s.camera.rotation),s)),pw=width/panels.length,ph=height;
    const shortest=min(pw,ph);
    const perspective=s.projection==='perspective',focal=.5*shortest/Math.tan(s.camera.fov*PI/360);
    let fit=0,maxZ=0;
    for(const p of panels)for(const a of p.atoms.concat(p.guides)){
      const [x,y,z]=a.c;
      const inv=max((abs(x)+a.radius)/pw,(abs(y)+a.radius)/ph)*2/.82;
      fit=max(fit,inv+(perspective?max(0,z+a.radius)/focal:0));
      maxZ=max(maxZ,z+a.radius);
    }
    // All panels share a physical scale. Perspective zoom changes focal length.
    const base=s.camera.span?shortest/s.camera.span:1/fit,scale=base*s.camera.zoom;
    const eye=perspective?focal/base:maxZ+1;
    check(eye>maxZ,'Camera intersects the molecule. Increase camera.span.');
    for(const [i,p] of panels.entries()){
      p.left=round(i*pw);p.right=round((i+1)*pw);
      p.cx=(i+.5+s.camera.pan[0])*pw;p.cy=(.5+s.camera.pan[1])*ph;
      const ext=p.atoms.concat(p.guides).map(a=>{
        const [x,y,z]=a.c,r=a.radius;
        const q=x=>perspective?scale*eye/(eye-x):scale;
        const u=q(z-r),v=q(z+r);
        return [p.cx+min((x-r)*u,(x-r)*v),p.cy-min((y-r)*u,(y-r)*v),
          p.cx+max((x+r)*u,(x+r)*v),p.cy-max((y+r)*u,(y+r)*v)];
      });
      p.rect=[max(p.left,floor(min(...ext.map(v=>v[0])))),max(0,floor(min(...ext.map(v=>v[3])))),
        min(p.right,ceil(max(...ext.map(v=>v[2])))),min(height,ceil(max(...ext.map(v=>v[1]))))];
    }
    const l=s.lighting==='soft_studio'?studio:s.lighting;
    const light={...l,dir:unit(l.direction),tint:linear(l.color)};
    const background=s.background==='transparent'?[0,0,0]:linear(s.background);
    const tiles=[];
    for(let y=0;y<height;y+=s.tile)for(let x=0;x<width;x+=s.tile)tiles.push({x,y,w:min(s.tile,width-x),h:min(s.tile,height-y)});
    return {s,width,height,tiles,panels,scale,perspective,eye,light,background};
  }
  // This function is self-contained so a dedicated worker can run identical
  // tile arithmetic. Its input is validated geometry and plain numeric options.
  function trace(scene,tile){
    const {min,max,abs,sqrt,PI,sin,cos,floor,pow}=Math;
    const {s,width,scale,eye,perspective,light,background}=scene;
    const {samples:N,bounces}=s;
    const {w,h,x:X,y:Y}=tile;
    const result=new Uint8ClampedArray(w*h*4);
    const transparent=s.background==='transparent';
    const linearToByte=x=>Math.round(255*min(1,max(0,x<=.0031308?12.92*x:1.055*pow(x,1/2.4)-.055)));
    if(!transparent){
      const a=linearToByte(background[0]),b=linearToByte(background[1]),c=linearToByte(background[2]);
      for(let k=0;k<result.length;k+=4){result[k]=a;result[k+1]=b;result[k+2]=c;result[k+3]=255}
    }
    let nodes,prims,hit,distance;
    // Stackless pre-order BVH. Finite cylinders terminate inside atom spheres.
    function intersect(x,y,z,dx,dy,dz,shadow){
      const ix=dx?1/dx:1e30,iy=dy?1/dy:1e30,iz=dz?1/dz:1e30;
      hit=null;distance=1e30;
      for(let i=0;i<nodes.length;){
        const node=nodes[i],l=node.lo,h=node.hi;
        const x0=(l[0]-x)*ix,x1=(h[0]-x)*ix,y0=(l[1]-y)*iy,y1=(h[1]-y)*iy,z0=(l[2]-z)*iz,z1=(h[2]-z)*iz;
        if(max(min(x0,x1),min(y0,y1),min(z0,z1),0)>min(max(x0,x1),max(y0,y1),max(z0,z1),distance)){
          i=node.skip;continue;
        }
        i++;
        for(let j=node.first;j<node.first+node.count;j++){
          const p=prims[j],u=x-p.x,v=y-p.y,w=z-p.z;
          let a=1,b=u*dx+v*dy+w*dz,c=u*u+v*v+w*w-p.r*p.r,parallel=0,start=0;
          if(p.len){
            parallel=dx*p.u+dy*p.v+dz*p.w;start=u*p.u+v*p.v+w*p.w;
            a-=parallel*parallel;b-=parallel*start;c-=start*start;
          }
          if(a<1e-12||b>=0)continue;
          const d=b*b-a*c;
          if(d<0)continue;
          const t=(-b-sqrt(d))/a;
          if(t<=1e-6||t>=distance)continue;
          if(p.len){const k=start+t*parallel;if(k<0||k>p.len)continue}
          if(shadow)return true;
          distance=t;hit=p;
        }
      }
      return !!hit;
    }
    const [lx,ly,lz]=light.dir;
    const len=sqrt(lx*lx+ly*ly),ux=len?ly/len:1,uy=len?-lx/len:0;
    const vx=-lz*uy,vy=lz*ux,vz=lx*uy-ly*ux;
    const [lr,lg,lb]=light.tint;
    const rough=s.material.roughness,metal=s.material.metallic,a2=rough**4;
    const ambient=light.ambient,base=.96*(1-metal),f0=.04*(1-metal);
    const fract=x=>x-floor(x);
    function hash(k){
      k=Math.imul(k^(k>>>16),0x7feb352d);
      k=Math.imul(k^(k>>>15),0x846ca68b);
      return ((k^(k>>>16))>>>0)/4294967296;
    }
    const lens=[];
    // Square-root disk sampling of a finite distant light and cosine-weighted
    // secondary directions. Pixel seed is independent of tile/worker schedule.
    for(let j=0;j<N;j++){
      const rr=sqrt((j+.5)/N)*light.radius,angle=(j*.61803398875+hash(s.seed))*2*PI;
      const r=rr*cos(angle),t=rr*sin(angle),iv=1/sqrt(1+rr*rr);
      lens.push([(lx+r*ux+t*vx)*iv,(ly+r*uy+t*vy)*iv,(lz+t*vz)*iv]);
    }
    for(const panel of scene.panels){
      const [x0,y0,x1,y1]=panel.rect;
      if(x1<=X||x0>=X+w||y1<=Y||y0>=Y+h)continue;
      nodes=panel.nodes;prims=panel.primitives;
      for(let py=max(Y,y0);py<min(Y+h,y1);py++)for(let px=max(X,x0);px<min(X+w,x1);px++){
        const seed=(px+py*width)^s.seed;
        const jx=hash(seed),jy=hash(seed^0x19f03ad),azimuth=hash(seed^0x53ce135b),elevation=hash(seed^0x3eff0251);
        let red=0,green=0,blue=0,covered=0;
        for(let sample=0;sample<N;sample++){
          const fx=N===1?.5:fract(jx+sample/N),fy=N===1?.5:fract(jy+sample*.61803398875);
          const u=(px+fx-panel.cx)/scale,v=(panel.cy-py-fy)/scale;
          const inv=perspective?1/sqrt(u*u+v*v+eye*eye):0;
          let x=perspective?0:u,y=perspective?0:v,z=eye;
          let dx=u*inv,dy=v*inv,dz=perspective?-eye*inv:-1;
          if(!intersect(x,y,z,dx,dy,dz,false))continue;
          covered++;
          let wr=1,wg=1,wb=1;
          for(let bounce=0;bounce<bounces;bounce++){
            const p=hit,albedo=p.albedo;
            x+=dx*distance;y+=dy*distance;z+=dz*distance;
            let nx=x-p.x,ny=y-p.y,nz=z-p.z;
            if(p.len){
              const h=nx*p.u+ny*p.v+nz*p.w;
              nx-=h*p.u;ny-=h*p.v;nz-=h*p.w;
            }
            const q=1/sqrt(nx*nx+ny*ny+nz*nz);
            nx*=q;ny*=q;nz*=q;
            x+=nx*2e-5;y+=ny*2e-5;z+=nz*2e-5;
            const R=albedo[0],G=albedo[1],B=albedo[2];
            const l=lens[(sample+bounce*7)%N],l0=l[0],l1=l[1],l2=l[2];
            const nl=nx*l0+ny*l1+nz*l2,nv=max(1e-6,-dx*nx-dy*ny-dz*nz);
            if(nl>0&&light.power&&!intersect(x,y,z,l0,l1,l2,true)){
              // GGX distribution, Smith masking and Schlick Fresnel. Power
              // normalizes incident flux so a white Lambertian normal to the
              // key has radiance of approximately one at power=1.
              const hv=sqrt(max(1e-12,.5*(1-dx*l0-dy*l1-dz*l2)));
              const nh=min(1,(nv+nl)/(2*hv)),d0=1+(a2-1)*nh*nh;
              const ggx=a2/(d0*d0);
              const smith=1/((nl+sqrt(a2+(1-a2)*nl*nl))*(nv+sqrt(a2+(1-a2)*nv*nv)));
              const schlick=(1-hv)**5,diffuse=base*(1-schlick),specular=ggx*smith;
              const a=diffuse+specular*metal*(1-schlick),b=specular*(f0*(1-schlick)+schlick),lightWeight=nl*light.power;
              red+=wr*lr*(a*R+b)*lightWeight;green+=wg*lg*(a*G+b)*lightWeight;blue+=wb*lb*(a*B+b)*lightWeight;
            }
            // Diffuse bounce estimator plus a constant reflected studio term.
            const sr=f0+metal*R,sg=f0+metal*G,sb=f0+metal*B;
            red+=wr*sr*ambient;green+=wg*sg*ambient;blue+=wb*sb*ambient;
            if(!base)break;
            wr*=R*base;wg*=G*base;wb*=B*base;
            if(!s.ambient_occlusion){red+=wr*ambient;green+=wg*ambient;blue+=wb*ambient}
            if(!s.ambient_occlusion&&bounce+1===bounces)break;
            const theta=2*PI*fract(azimuth+sample*.75487766624669+bounce*.41421356237);
            const f=fract(elevation+sample*.569840290998+bounce*.73205080757);
            const a=cos(theta)*sqrt(f),b=sin(theta)*sqrt(f),d=sqrt(1-f);
            const k=nz<0?-1:1,m=-1/(k+nz),n=nx*ny*m;
            dx=a*(1+k*nx*nx*m)+b*n+d*nx;
            dy=a*k*n+b*(k+ny*ny*m)+d*ny;
            dz=-a*k*nx-b*ny+d*nz;
            if(!intersect(x,y,z,dx,dy,dz,bounce+1===bounces)){
              if(s.ambient_occlusion){red+=wr*ambient;green+=wg*ambient;blue+=wb*ambient}
              break;
            }
          }
        }
        if(!covered)continue;
        const k=((py-Y)*w+(px-X))*4;
        const exposure=s.exposure/(transparent?covered:N),bg=transparent?0:(N-covered)/N;
        result[k]=linearToByte(red*exposure+background[0]*bg);
        result[k+1]=linearToByte(green*exposure+background[1]*bg);
        result[k+2]=linearToByte(blue*exposure+background[2]*bg);
        result[k+3]=transparent?Math.round(255*covered/N):255;
      }
    }
    return result;
  }
  function workerSource(){
    return "'use strict';const trace="+trace.toString()+";let scene;globalThis.onmessage=({data})=>{if(data.scene){scene=data.scene;return}const i=data.index,rgba=trace(scene,scene.tiles[i]);postMessage({index:i,rgba},[rgba.buffer])};";
  }
  function paste(out,tile,rgba){
    const {x,y,w,h}=tile;
    for(let j=0;j<h;j++)out.data.set(rgba.subarray(j*w*4,(j+1)*w*4),((y+j)*out.width+x)*4);
  }
  function render(m,spec,progress){
    const scene=prepare(m,spec),{width,height,tiles}=scene;
    const out={width,height,data:new Uint8ClampedArray(width*height*4)};
    for(let i=0;i<tiles.length;i++){
      paste(out,tiles[i],trace(scene,tiles[i]));
      progress?.({done:i+1,total:tiles.length});
    }
    return out;
  }
  const bytes=s=>new TextEncoder().encode(s);
  const crcTable=Uint32Array.from({length:256},(_,i)=>{
    let c=i;for(let j=0;j<8;j++)c=(c>>>1)^((c&1)?0xedb88320:0);return c;
  });
  function chunk(name,data){
    const array=new Uint8Array(12+data.length),view=new DataView(array.buffer);
    view.setUint32(0,data.length);array.set(bytes(name),4);array.set(data,8);
    let crc=-1;
    for(let j=4;j<array.length-4;j++)crc=crcTable[(crc^array[j])&255]^(crc>>>8);
    view.setUint32(array.length-4,crc^-1);
    return array;
  }
  async function encode(out,mm=89){
    const {width,height,data}=out;
    check(Number.isInteger(width)&&Number.isInteger(height)&&width*height<=33554432&&data?.length===4*width*height,'Invalid RGBA image.');
    number(mm,10,1000,'width_mm');
    const header=new Uint8Array(13),view=new DataView(header.buffer);
    view.setUint32(0,width);view.setUint32(4,height);header[8]=8;header[9]=6;
    const phys=new Uint8Array(9),p=new DataView(phys.buffer);
    p.setUint32(0,round(width*1000/mm));p.setUint32(4,round(width*1000/mm));phys[8]=1;
    const codec=new CompressionStream('deflate'),writer=codec.writable.getWriter();
    const compressed=new Response(codec.readable).arrayBuffer();
    const stride=4*width;
    for(let y=0;y<height;y+=16){
      const n=min(height-y,16),batch=new Uint8Array(n*(stride+1));
      for(let j=0;j<n;j++){
        const a=(stride+1)*j,b=(y+j)*stride;batch[a]=1;
        for(let k=0;k<stride;k++)batch[a+1+k]=data[b+k]-(k>=4?data[b+k-4]:0);
      }
      await writer.write(batch);
    }
    await writer.close();
    const pieces=[new Uint8Array([137,80,78,71,13,10,26,10]),chunk('IHDR',header),chunk('sRGB',new Uint8Array([0])),
      chunk('pHYs',phys),chunk('IDAT',new Uint8Array(await compressed)),chunk('IEND',new Uint8Array(0))];
    const result=new Uint8Array(pieces.reduce((n,p)=>n+p.length,0));
    let off=0;for(const p of pieces){result.set(p,off);off+=p.length}
    return result;
  }
  async function png(molecules,spec,progress){
    const s=validate(spec);
    return encode(render(molecules,s,progress),s.publication.width_mm);
  }
  // Editable orthographic/perspective projections. Spheres, clipped bond
  // segments and labels are native vector objects, with no embedded bitmap.
  const fmt=v=>String(+v.toFixed(5));
  const xml=s=>String(s).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;').replaceAll("'",'&apos;');
  const luminance=s=>dot(linear(s),[.2126,.7152,.0722]);
  function vectors(m,spec){
    const {s,width,height,scale,eye,perspective,panels}=prepare(m,spec),pub=s.publication;
    const mm=pub.width_mm,ratio=mm*72/25.4/width,size=pub.font_size/ratio;
    const ops=[];
    if(s.background!=='transparent')ops.push({type:'rect',x:0,y:0,w:width,h:height,c:s.background});
    for(const p of panels){
      ops.push({type:'clip',x:p.left,y:0,w:p.right-p.left,h:height});
      const items=[],factor=z=>scale*(perspective?eye/(eye-z):1);
      const proj=([x,y,z])=>({x:p.cx+x*factor(z),y:p.cy-y*factor(z),z});
      for(const a of p.atoms){
        const o=proj(a.c);
        const radius=a.radius*factor(o.z);
        items.push({...o,type:'circle',r:radius,c:a.paint,tag:pub.labels==='element'?a.el:pub.labels==='index'?String(a.index+1):''});
      }
      for(const edge of p.edges){
        const a=p.atoms[edge.a],b=p.atoms[edge.b],delta=diff(b.c,a.c);
        const n=min(40,2*max(1,ceil(abs(delta[2])/.12)));
        for(let j=0;j<n;j++){
          const u=proj(plus(a.c,delta,j/n)),v=proj(plus(a.c,delta,(j+1)/n));
          const z=(u.z+v.z)/2;
          items.push({type:'line',x:u.x,y:u.y,u:v.x,v:v.y,z:z-edge.radius*.3,w:2*edge.radius*factor(z),c:j<n/2?a.paint:b.paint});
        }
      }
      items.sort((a,b)=>a.z-b.z);
      for(const op of items){
        ops.push(op);
        if(op.tag)ops.push({type:'text',x:op.x,y:op.y+.33*size,c:luminance(op.c)<.32?'#ffffff':'#14243b',text:op.tag,size});
      }
      ops.push({type:'end'});
    }
    if(pub.title)ops.push({type:'text',text:pub.title,x:width/2,y:size*1.35,size,c:s.background!=='transparent'&&luminance(s.background)<.25?'#ffffff':'#14243b'});
    return {ops,width,height,ratio,mm,font:pub.font};
  }
  function svg(m,spec){
    const {ops,width,height,mm,font}=vectors(m,spec);
    const a=['<svg xmlns="http://www.w3.org/2000/svg" width="'+fmt(mm)+'mm" height="'+fmt(mm*height/width)+'mm" viewBox="0 0 '+width+' '+height+'" font-family="'+font+',Arial,sans-serif">'];
    let clip=0;
    for(const op of ops){
      const {x,y,w,h,u,v,r,c,type}=op;
      if(type==='rect'||type==='clip'){
        const rect='<rect x="'+x+'" y="'+y+'" width="'+w+'" height="'+h+'"'+(c?' fill="'+c+'"':'')+'/>';
        if(type==='rect')a.push(rect);
        else{clip++;a.push('<defs><clipPath id="frame'+clip+'">'+rect+'</clipPath></defs><g clip-path="url(#frame'+clip+')">')}
      }
      if(type==='end')a.push('</g>');
      if(type==='line')a.push('<path d="M'+fmt(x)+' '+fmt(y)+' L'+fmt(u)+' '+fmt(v)+'" stroke="'+c+'" stroke-width="'+fmt(w)+'" stroke-linecap="round"/>');
      if(type==='circle')a.push('<circle cx="'+fmt(x)+'" cy="'+fmt(y)+'" r="'+fmt(r)+'" fill="'+c+'"/>');
      if(type==='text')a.push('<text x="'+fmt(x)+'" y="'+fmt(y)+'" fill="'+c+'" font-size="'+fmt(op.size)+'" text-anchor="middle">'+xml(op.text)+'</text>');
    }
    a.push('</svg>');return a.join('\n');
  }
  function pdf(m,spec){
    const {ops,width,height,ratio,font}=vectors(m,spec),a=['1 J 1 j'];
    const val=x=>fmt(x*ratio),pair=(x,y)=>val(x)+' '+val(height-y);
    for(const op of ops){
      const {x,y,w,h,u,v,c,r,type}=op;
      const paint=c?rgb(c).map(fmt).join(' '):'';
      if(type==='rect'||type==='clip')a.push((type==='clip'?'q ':paint+' rg ')+pair(x,y+h)+' '+val(w)+' '+val(h)+' re '+(type==='clip'?'W n':'f'));
      if(type==='end')a.push('Q');
      if(type==='line')a.push(paint+' RG '+val(w)+' w '+pair(x,y)+' m '+pair(u,v)+' l S');
      if(type==='circle'){
        const d=r*.5522847498307936;
        a.push(paint+' rg '+pair(x+r,y)+' m '+pair(x+r,y+d)+' '+pair(x+d,y+r)+' '+pair(x,y+r)+' c '+
          pair(x-d,y+r)+' '+pair(x-r,y+d)+' '+pair(x-r,y)+' c '+pair(x-r,y-d)+' '+pair(x-d,y-r)+' '+pair(x,y-r)+' c '+
          pair(x+d,y-r)+' '+pair(x+r,y-d)+' '+pair(x+r,y)+' c f');
      }
      if(type==='text'){
        check(/^[\x20-\x7e]*$/.test(op.text),'Use SVG for Unicode titles or use an ASCII title in PDF.');
        const len=op.text.length*op.size*(font==='Courier'?.6:.54);
        a.push(paint+' rg BT /F1 '+val(op.size)+' Tf '+pair(x-len/2,y)+' Td ('+op.text.replace(/[()\\]/g,'\\$&')+') Tj ET');
      }
    }
    const stream=a.join('\n')+'\n',parts=[
      '<< /Type /Catalog /Pages 2 0 R >>',
      '<< /Type /Pages /Count 1 /Kids [3 0 R] >>',
      '<< /Type /Page /Parent 2 0 R /MediaBox [0 0 '+val(width)+' '+val(height)+'] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>',
      '<< /Type /Font /Subtype /Type1 /BaseFont /'+font+' >>',
      '<< /Length '+stream.length+' >>\nstream\n'+stream+'endstream'];
    let data='%PDF-1.4\n',xref='xref\n0 6\n0000000000 65535 f \n';
    for(const [i,p] of parts.entries()){
      xref+=String(data.length).padStart(10,'0')+' 00000 n \n';
      data+=(i+1)+' 0 obj\n'+p+'\nendobj\n';
    }
    return bytes(data+xref+'trailer\n<< /Size 6 /Root 1 0 R >>\nstartxref\n'+data.length+'\n%%EOF\n');
  }
  globalThis.Figure=Object.freeze({validate,prepare,trace,paste,render,png,encode,svg,pdf,rotation,workerSource,presets,
    studio:Object.freeze({...studio,direction:Object.freeze([...studio.direction])})});
})();
