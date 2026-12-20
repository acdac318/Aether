'use strict';
// Orthographic software rasterizer. Nearest analytic sphere and cylinder
// intersections are depth-tested per pixel, including during manipulation.
(() => {
  const {min,max,sqrt,sin,cos,hypot,round,ceil,floor}=Math;
  const clamp=(x,a,b)=>max(a,min(b,x));
  const rgb=c=>[parseInt(c.slice(1,3),16),parseInt(c.slice(3,5),16),parseInt(c.slice(5),16)];
  function mult(a,b){return a.map((_,i)=>a[i-i%3]*b[i%3]+a[i-i%3+1]*b[i%3+3]+a[i-i%3+2]*b[i%3+6])}
  function rotate(x,y,z=0){
    const a=cos(x),b=sin(x),c=cos(y),d=sin(y),e=cos(z),f=sin(z);
    return mult([e,-f,0,f,e,0,0,0,1],mult([c,0,d,0,1,0,-d,0,c],[1,0,0,0,a,-b,0,b,a]));
  }
  const blend=(a,b,f)=>a.map((v,i)=>round(v+(b[i]-v)*f));
  function chargeColor(q){return blend([224,230,244],q<0?[239,48,70]:[29,92,242],min(1,Math.abs(q)*2.4))}
  // Soft key from above-left, sky fill and low white bounce. The light is
  // integrated over a broad source, with a choice of surface roughness.
  function shade(data,k,nx,ny,nz,red,green,blue,ao,lift,sheen){
    const key=-.459*nx-.673*ny+.58*nz;
    const light=.465*(key+sqrt(key*key+.22));
    const sky=.5-.5*ny;
    const under=max(0,.38*nx+.8*ny-.48*nz+.16);
    const bounce=under*under;
    const wash=max(0,-.424*nx-.56*ny+.712*nz);
    const broad=wash*wash*(.37+.63*wash);
    const right=max(0,.884*nx-.37*ny+.279*nz),fill=right*right*right;
    const half=max(0,-.259*nx-.379*ny+.888*nz);
    const h2=half*half,h4=h2*h2,h8=h4*h4,h16=h8*h8,h32=h16*h16;
    // A broad satin highlight keeps the element hue through the brightest area.
    const reflection=sheen*(13*h8+14*h16+9*h32+6*fill*fill);
    const value=(.32+.13*sky+.668*light+.16*bounce+.095*fill)*ao;
    const edge=(1-nz)*(1-nz)*(3+5*sky+4*fill);
    const soft=(lift*broad+6*bounce+1.7+reflection+edge)*ao;
    const i=k*4;
    data[i]=red*value+soft+light*1.1;
    data[i+1]=green*value+soft;
    data[i+2]=blue*value+soft+(1-light)*3.2;
    data[i+3]=255;
  }

  // Above the small-molecule regime, use a camera-space hash grid to avoid
  // testing every atom pair for contact shading. The cell width covers the
  // longest nonbonded cutoff. Always add explicit bonds, even very long ones.
  function contacts(ps,linked){
    if(ps.length<96)return ()=>ps;
    const size=4.7*max(...ps.map(p=>p.r)),cells=new Map();
    if(!(size>0))return ()=>ps;
    const key=(x,y,z)=>x+','+y+','+z;
    for(const p of ps){
      const id=key(floor(p.x/size),floor(p.y/size),floor(p.z/size));
      if(!cells.has(id))cells.set(id,[]);
      cells.get(id).push(p);
    }
    return p=>{
      const near=[],x=floor(p.x/size),y=floor(p.y/size),z=floor(p.z/size);
      for(let i=x-1;i<=x+1;i++)for(let j=y-1;j<=y+1;j++)for(let k=z-1;k<=z+1;k++){
        const cell=cells.get(key(i,j,k));if(cell)near.push(...cell);
      }
      for(const i of linked[p.i].keys())if(!near.includes(ps[i]))near.push(ps[i]);
      return near;
    };
  }
  // For a point on a sphere and any neighbouring sphere, the solid angle
  // and its projection onto the tangent plane depend only on the cosine of
  // the angle to the neighbour. Tabulate that smooth function per neighbour.
  // This also models the narrowing gap where a bond meets an atom.
  function neighbours(p,ps,bonded){
    const refs=[];
    for(const q of ps){
      if(q===p)continue;
      const dx=q.x-p.x,dy=q.y-p.y,dz=q.z-p.z,l=hypot(dx,dy,dz);
      if(!l)continue;
      const rod=bonded.get(q.i)||0;
      if(!rod && l>p.r+q.r*3.7)continue;
      refs.push({x:dx/l,y:dy/l,z:dz/l,l,q,rod,priority:rod?2:q.r/l});
    }
    refs.sort((a,b)=>b.priority-a.priority||a.q.i-b.q.i);
    refs.length=min(refs.length,9);
    for(const ref of refs){
      const {x,y,z,l,q,rod}=ref;
      const align=max(0,-.459*x-.673*y+.58*z);
      const limit=sqrt(max(0,1-(rod/p.r)**2));
      const facing=clamp((p.r-.64*q.r)/l,-1,.98);
      const weight=128/(1-facing),values=new Float32Array(129);
      for(let i=0;i<=128;i++){
        const c=facing+i/weight;
        const d=sqrt(max(q.r*q.r,l*l+p.r*p.r-2*p.r*l*c));
        const f=clamp((l*c-p.r+.64*q.r)/(d+.35*q.r),0,1);
        // A soft contact band around each atom–bond junction fades along
        // the spherical surface. Only the intersected pixels receive light.
        let amount=(q.r/d)**2*f*(.61+.31*align);
        if(rod)amount+=(.32+.12*align)/(1+27*max(0,limit-c));
        values[i]=1-min(.61,amount);
      }
      Object.assign(ref,{facing,weight,values});
    }
    return refs;
  }
  function sphere(p,data,z,w,h,refs,finish){
    const {x,y,z:z0,r,color:[red,green,blue]}=p;
    const graphite=max(red,green,blue)<110;
    const lift=graphite?29:green>140&&blue>140?16:12;
    const ir=1/r,hi=min(h-1,floor(y+r));
    const sheen=finish*(min(red,green,blue)>140?.47:1);
    for(let j=max(0,ceil(y-r));j<=hi;j++){
      const ny=(j-y)*ir,r2=1-ny*ny,dx=sqrt(max(0,r2))*r,end=min(w-1,floor(x+dx));
      for(let i=max(0,ceil(x-dx)),k=j*w+i;i<=end;i++,k++){
        const nx=(i-x)*ir,nz=sqrt(max(0,r2-nx*nx)),d=z0+nz*r;
        if(z[k]>=d)continue;
        z[k]=d;
        let ao=1;
        for(let t=0;t<refs.length;t++){
          const q=refs[t],c=nx*q.x+ny*q.y+nz*q.z-q.facing;
          if(c<=0)continue;
          const u=min(127.999,c*q.weight),j=u|0,v=q.values;
          ao*=v[j]+(v[j+1]-v[j])*(u-j);
        }
        shade(data,k,nx,ny,nz,red,green,blue,max(.34,ao),lift,sheen);
      }
    }
  }
  function cylinder(p,q,r,data,z,w,h,finish){
    const a=q.x-p.x,b=q.y-p.y,c=q.z-p.z,len=hypot(a,b),full=hypot(a,b,c);
    if(len<.01)return;
    const ux=a/len,uy=b/len,s=c/full,t=len/full;
    const xmin=max(0,ceil(min(p.x,q.x)-r)),xmax=min(w-1,floor(max(p.x,q.x)+r));
    const ymin=max(0,ceil(min(p.y,q.y)-r)),ymax=min(h-1,floor(max(p.y,q.y)+r));
    const edgeA=sqrt(max(0,p.r*p.r-r*r)),edgeB=full-sqrt(max(0,q.r*q.r-r*r));
    for(let j=ymin;j<=ymax;j++)for(let i=xmin,k=w*j+i;i<=xmax;i++,k++){
      const dx=i-p.x,dy=j-p.y,perp=(dy*ux-dx*uy)/r;
      if(Math.abs(perp)>1)continue;
      const ct=sqrt(1-perp*perp),along=dx*ux+dy*uy;
      const u=(along+r*ct*s)/t;
      if(u<0||u>full)continue;
      const depth=p.z+u*s+r*ct*t;
      if(z[k]>=depth)continue;
      z[k]=depth;
      const nx=-uy*perp-s*ux*ct,ny=ux*perp-s*uy*ct,nz=ct*t;
      const ca=r/(r+.79*max(0,u-edgeA)),cb=r/(r+.79*max(0,edgeB-u));
      const ao=(1-.48*ca*ca)*(1-.48*cb*cb);
      shade(data,k,nx,ny,nz,177,178,180,ao,15+10*nz,.31*finish);
    }
  }
  function label(ctx,x,y,text,fill='#263449',color='#fff',size=12){
    ctx.save();ctx.font=`600 ${size}px "Segoe UI", sans-serif`;
    const width=ctx.measureText(text).width+16;
    ctx.beginPath();ctx.roundRect(x-width/2,y-12,width,24,7);
    ctx.fillStyle=fill;ctx.fill();ctx.fillStyle=color;
    ctx.textAlign='center';ctx.textBaseline='middle';ctx.fillText(text,x,y-.5);ctx.restore();
  }
  function axes(c,m){
    const ctx=c.getContext('2d');ctx.clearRect(0,0,180,180);
    ctx.save();ctx.scale(2,2);ctx.translate(45,45);ctx.lineCap='round';
    for(const i of [0,1,2].sort((a,b)=>m[6+a]-m[6+b])){
      let x=m[i]*25,y=-m[i+3]*25;
      const color=['#ef6779','#14af92','#4f72f4'][i];
      ctx.strokeStyle=color;ctx.fillStyle=color;ctx.lineWidth=2.3;
      ctx.beginPath();ctx.moveTo(0,0);ctx.lineTo(x,y);ctx.stroke();
      ctx.beginPath();ctx.arc(x,y,3,0,Math.PI*2);ctx.fill();
      ctx.font='bold 11px Segoe UI';ctx.textBaseline='middle';ctx.textAlign='center';
      ctx.fillText('XYZ'[i],x*1.48,y*1.48);
    }
    ctx.beginPath();ctx.arc(0,0,4,0,Math.PI*2);ctx.fillStyle='#8996ab';ctx.fill();ctx.restore();
  }
  // The worker returns oriented level crossings, two grid coordinates and
  // one interpolated coordinate per sample. Reconnect adjacent cells as a
  // surface net, separately for each sign. Cache topology across rotations.
  const meshes=new WeakMap();
  function net(mesh,atoms,center){
    const {points,step,delta=[step,step,step],potential}=mesh;
    let cached=meshes.get(points);
    if(cached)return cached;
    const offset=mesh.offset||['x','y','z'].map((name,i)=>min(...atoms.map(a=>a[name]))-2-center[i]);
    const lookup=new Map(),vertices=[],triangles=[],pot=[];
    function vertex(id,p){
      let i=lookup.get(id);
      if(i===undefined){
        i=vertices.length;
        lookup.set(id,i);
        vertices.push(0,0,0,0,0,0,0,0);
      }
      for(let j=0;j<6;j++)vertices[i+j]+=points[p+j];
      vertices[i+6]+=points[p]*points[p+3]+points[p+1]*points[p+4]+points[p+2]*points[p+5];
      vertices[i+7]+=points[p+6];
      if(potential)pot[i/8]=(pot[i/8]||0)+potential[p/7];
      return i;
    }
    for(let p=0;p<points.length;p+=7){
      const x=(points[p]-offset[0])/delta[0],y=(points[p+1]-offset[1])/delta[1],z=(points[p+2]-offset[2])/delta[2];
      const i=round(x),j=round(y),k=round(z);
      const dx=Math.abs(i-x),dy=Math.abs(j-y),dz=Math.abs(k-z);
      // Coordinates use an 8-bit cell index for each grid axis.
      let id=i+256*j+65536*k+(points[p+6]>0?16777216:0),u,v;
      if(dx>=dy&&dx>=dz){id+=floor(x)-i;u=256;v=65536}
      else if(dy>dz){id+=256*(floor(y)-j);u=1;v=65536}
      else {id+=65536*(floor(z)-k);u=1;v=256}
      const a=vertex(id,p),b=vertex(id-u,p),c=vertex(id-u-v,p),d=vertex(id-v,p);
      triangles.push(a,b,c,c,d,a);
    }
    for(let i=0;i<vertices.length;i+=8){
      const n=Math.abs(vertices[i+7]),l=hypot(vertices[i+3],vertices[i+4],vertices[i+5])||1;
      if(potential)pot[i/8]/=n;
      let distance=vertices[i+6];
      for(let j=0;j<3;j++){
        vertices[i+j]/=n;
        distance-=vertices[i+j]*vertices[i+j+3];
        vertices[i+j+3]/=l;
      }
      // Halfway from the cell centroid to its least-displaced tangent fit.
      const shift=clamp(distance*.5/l,-.15*step,.15*step);
      for(let j=0;j<3;j++)vertices[i+j]+=shift*vertices[i+j+3];
    }
    cached={pot,v:new Float32Array(vertices),faces:new Uint32Array(triangles)};
    meshes.set(points,cached);
    return cached;
  }
  function surface(data,z,w,h,mesh,m,cx,cy,scale,atoms,center,settings){
    const wire=settings.skin==='mesh',solid=settings.skin==='solid',classic=settings.palette==='classic';
    const range=settings.range>0?settings.range:.05;
    const colors=settings.positive?[rgb(settings.positive),rgb(settings.negative)]:settings.density?[[188,12,135],[34,85,218]]:settings.palette==='red'?[[222,11,8],[12,38,227]]:settings.palette==='film'?[[8,216,218],[255,29,100]]:classic?[[0,139,3],[163,0,1]]:wire?[[0,13,255],[255,4,0]]:[[12,38,227],[222,11,8]];
    const map=Array.from({length:255},(_,i)=>{
      const stops=settings.palette==='diverging'?[[214,35,39],[236,239,250],[18,72,218]]:[[220,26,23],[255,139,17],[244,232,34],[37,207,90],[10,189,228],[21,66,235],[29,19,151]];
      const t=i/254*(stops.length-1),k=min(stops.length-2,floor(t));
      return blend(stops[k],stops[k+1],t-k);
    });
    const {v,faces,pot}=net(mesh,atoms,center);
    const view=new Float32Array(v.length),shade=new Uint8Array(w*h),highlights=new Uint8Array(w*h),tint=pot.length?new Int8Array(w*h):null;
    for(let i=0;i<v.length;i+=8){
      const x=v[i],y=v[i+1],d=v[i+2],a=v[i+3],b=v[i+4],c=v[i+5];
      view[i]=cx+scale*(m[0]*x+m[1]*y+m[2]*d);
      view[i+1]=cy-scale*(m[3]*x+m[4]*y+m[5]*d);
      view[i+2]=scale*(m[6]*x+m[7]*y+m[8]*d);
      const nx=m[0]*a+m[1]*b+m[2]*c,ny=m[3]*a+m[4]*b+m[5]*c,nz=m[6]*a+m[7]*b+m[8]*c;
      const light=-.405*nx+.67*ny+.62*nz;
      const half=max(0,-.238*nx+.392*ny+.888*nz);
      view[i+3]=16+31*(light+sqrt(light*light+.1))+11*max(0,1-nz)+4*max(0,-ny);
      const h2=half*half,h4=h2*h2,h8=h4*h4,h16=h8*h8;
      view[i+4]=min(206,145*h16*h16*h16+39*h8+14*h4);
    }
    for(let n=0;n<faces.length;n+=3){
      const a=faces[n],b=faces[n+1],c=faces[n+2];
      const x=view[a],y=view[a+1],d=view[a+2],lum=view[a+3];
      const bx=view[b]-x,by=view[b+1]-y,bd=view[b+2]-d,bl=view[b+3]-lum;
      const cx=view[c]-x,cy=view[c+1]-y,cd=view[c+2]-d,cl=view[c+3]-lum;
      const det=bx*cy-by*cx;
      if(Math.abs(det)<1e-7)continue;
      const u=cy/det,t=-cx/det,r=-by/det,s=bx/det;
      const x0=max(0,ceil(x+min(0,bx,cx))),x1=min(w-1,floor(x+max(0,bx,cx)));
      const y0=max(0,ceil(y+min(0,by,cy))),y1=min(h-1,floor(y+max(0,by,cy)));
      if(x0>x1||y0>y1)continue;
      const sign=v[a+7]>0?0:128;
      const edgeA=wire?.64*hypot(u+r,t+s):0,edgeB=wire?.64*hypot(u,t):0,edgeC=wire?.64*hypot(r,s):0;
      for(let j=y0;j<=y1;j++)for(let i=x0,k=w*j+i;i<=x1;i++,k++){
        const m=(i-x)*u+(j-y)*t,n=(i-x)*r+(j-y)*s;
        if(m<-.00001||n<-.00001||m+n>1.00001)continue;
        const depth=d+bd*m+cd*n;
        if(depth<=z[k])continue;
        if(wire&&m>edgeB&&n>edgeC&&1-m-n>edgeA)continue;
        if(tint)tint[k]=round(127*clamp((pot[a/8]*(1-m-n)+pot[b/8]*m+pot[c/8]*n)/range,-1,1));
        z[k]=depth;shade[k]=sign+clamp(round(lum+bl*m+cl*n),1,127);
        highlights[k]=round(view[a+4]*(1-m-n)+view[b+4]*m+view[c+4]*n);
      }
    }
    for(let k=0;k<shade.length;k++){
      const c=shade[k];if(!c)continue;
      const pos=c<128,l=c&127,i=k*4;
      const opacity=wire||solid?1:settings.opacity??.7;
      const old=data[i+3]/255,combined=opacity+old*(1-opacity);
      const a=combined?opacity/combined:0,base=tint?map[tint[k]+127]:colors[pos?0:1];
      const f=wire?1:tint?.16+l/90:.18+max(0,l-18)/74,glint=wire?0:highlights[k]+(settings.density?12:0);
      for(let j=0;j<3;j++)data[i+j]=data[i+j]*(1-a)+a*(base[j]*f+glint);
      data[i+3]=round(255*combined);
    }
  }
  // Resolve a regular sample grid in premultiplied alpha. Explicit filtering
  // also keeps transparent silhouettes clean in PNG exports on CPU canvases.
  function resolve(source,dest,w,h,samples){
    const size=samples*samples,step=w*4;
    let k=0;
    for(let y=0;y<h;y+=samples)for(let x=0;x<w;x+=samples,k+=4){
      let red=0,green=0,blue=0,alpha=0;
      for(let j=0,b=(y*w+x)*4;j<samples;j++,b+=step)for(let i=0,p=b;i<samples;i++,p+=4){
        const weight=source[p+3];
        alpha+=weight;
        red+=weight*source[p];
        green+=weight*source[p+1];
        blue+=weight*source[p+2];
      }
      if(alpha){
        dest[k]=red/alpha;dest[k+1]=green/alpha;dest[k+2]=blue/alpha;
        dest[k+3]=alpha/size;
      }
    }
  }
  function create(canvas,axis,onSelect,onZoom){
    const ctx=canvas.getContext('2d'),raster=document.createElement('canvas'),rc=raster.getContext('2d');
    const s={atoms:[],bonds:[],m:rotate(0,0),zoom:1,dx:0,dy:0,spin:false,style:'ball',finish:'satin',selected:[],labels:false,mode:'structure',charges:[],mesh:null};
    let projection=[],drag=null,tick=0,anim=0,resizeId,spinId=0,moving=false;
    // Only the interactive view gets a transient, depth-tested orbital
    // layer. Camera state, molecular geometry and the exported mesh never
    // inherit the presentation transform.
    let entering=null,overlay=null;
    function stopReveal(){
      if(!overlay)return;
      overlay.animation.onfinish=null;
      overlay.animation.cancel();
      overlay.layer.remove();
      overlay=null;
    }
    function revealOrbital(){entering=s.mesh;update()}
    function draw(fast=false,config){
      stopReveal();
      const reveal=entering&&entering===s.mesh&&!config&&s.mode==='orbital'&&!s.spin&&!drag&&
        !s.locked&&!s.labels&&!s.selected.length&&!s.layerEnabled&&canvas.isConnected&&canvas.animate&&
        !matchMedia('(prefers-reduced-motion: reduce)').matches;
      entering=null;
      if(reveal)fast=true;
      if(!s.atoms.length)return;
      const width=config?.width??canvas.clientWidth,height=config?.height??canvas.clientHeight;
      if(!width||!height)return;
      const dpr=config?.dpr??min(3,devicePixelRatio||1);
      const factor=config?.factor??(fast?min(dpr,1.1,1250/width):min(3,3250/width,2750/height,sqrt(6200000/(width*height))));
      if(canvas.width!==round(width*dpr)||canvas.height!==round(height*dpr)){canvas.width=round(width*dpr);canvas.height=round(height*dpr)}
      const {m,atoms,bonds}=s,orbit=s.mode==='orbital';
      const f=s.style==='space'?1.85:s.style==='wire'?.38:1;
      const frame=s.frame;
      const fh=frame?min(width/frame.aspect,height):0;
      const scale=config?.scale??(frame?fh*frame.scale:s.zoom*s.appear*min(width*.745/s.fw,height*(width<560?.54:.642)/s.fh,255));
      const cx=width*.5+(frame?frame.x*fh*frame.aspect:s.dx),cy=frame?height*.5+frame.y*fh:height*(width<560?.53:.502)+s.dy;
      if(!config)s.viewport={width,height,cx,cy,scale};
      projection=atoms.map((p,i)=>{
        const [x,y,z]=[p.x-s.center[0],p.y-s.center[1],p.z-s.center[2]];
        const r=(p.el==='H'?.247:p.el==='O'?.366:p.el==='C'?.39:Molecule.elements.indexOf(p.el)>18?.50:.365)*(orbit&&s.mesh?.quantumSite===i?.12:f)*scale*(s.atomRadii?.[i]||1);
        const charge=s.mode==='charge'?s.charges[i]:null;
        const color=s.basisColors?.[i]?rgb(s.basisColors[i]):charge!=null?chargeColor(charge):rgb(s.atomColors?.[i]||Molecule.color(p.el));
        return {x:cx+scale*(m[0]*x+m[1]*y+m[2]*z),y:cy-scale*(m[3]*x+m[4]*y+m[5]*z),z:scale*(m[6]*x+m[7]*y+m[8]*z),r,color,i};
      });
      // Allocate full-size buffers only when needed. Snap the crop origin to
      // device pixels so a static model never shifts during supersampling.
      let x0=0,y0=0,x1=width,y1=height;
      if(!orbit&&!s.layerEnabled){
        x0=clamp(floor(min(...projection.map(p=>p.x-p.r))*dpr-2)/dpr,0,width);
        y0=clamp(floor(min(...projection.map(p=>p.y-p.r))*dpr-2)/dpr,0,height);
        x1=min(width,max(...projection.map(p=>p.x+p.r))+2);
        y1=min(height,max(...projection.map(p=>p.y+p.r))+2);
      }
      const samples=clamp(floor(factor/dpr+.001),1,4);
      const rw=max(1,ceil((x1-x0)*factor/samples)),rh=max(1,ceil((y1-y0)*factor/samples));
      const w=rw*samples,h=rh*samples;
      if(raster.width!==rw||raster.height!==rh){raster.width=rw;raster.height=rh}
      const ox=x0*factor+.5,oy=y0*factor+.5;
      const ps=projection.map(p=>({...p,x:p.x*factor-ox,y:p.y*factor-oy,z:p.z*factor,r:p.r*factor}));
      const buffer=rc.createImageData(rw,rh),data=samples===1?buffer.data:new Uint8ClampedArray(w*h*4);
      const z=new Float32Array(w*h).fill(-Infinity);
      const finish=s.finish==='matte'?0:s.finish==='gloss'?2.22:.91;
      const rod=scale*factor*(orbit&&s.mesh?.quantumSite!=null?.021:s.style==='wire'?.041:s.style==='space'?0:.068);
      const linked=atoms.map(()=>new Map());
      const visible=!s.layerEnabled||s.layerStructure!==false;
      if(visible&&rod)for(const [j,i,order=1] of bonds){
        const envelope=rod*(order===1?1:.64+.86*(order-1));
        linked[i].set(j,envelope);linked[j].set(i,envelope);
        const a=ps[i],b=ps[j],len=hypot(b.x-a.x,b.y-a.y)||1;
        for(let k=0;k<order;k++){
          const v=(k-(order-1)/2)*rod*1.72/len,offset=p=>({...p,x:p.x+(b.y-a.y)*v,y:p.y-(b.x-a.x)*v});
          cylinder(offset(a),offset(b),rod*(order===1?1:.64),data,z,w,h,finish);
        }
      }
      if(visible){
        const near=contacts(ps,linked);
        for(const p of ps)sphere(p,data,z,w,h,neighbours(p,near(p),linked[p.i]),finish);
      }
      if(s.layerEnabled)for(const layer of [...(s.layers||[])].reverse())if(layer.visible&&layer.settings.opacity>0)
        surface(data,z.slice(),w,h,layer.mesh,m,cx*factor-ox,cy*factor-oy,scale*factor,atoms,s.center,layer.settings);
      const lobes=reveal?rc.createImageData(w,h):null;
      if(orbit&&s.mesh)surface(lobes?.data||data,z,w,h,s.mesh,m,cx*factor-ox,cy*factor-oy,scale*factor,atoms,s.center,s.mesh.surfaceStyle||s.surface||{});
      if(samples>1)resolve(data,buffer.data,w,h,samples);
      rc.putImageData(buffer,0,0);ctx.setTransform(dpr,0,0,dpr,0,0);ctx.clearRect(0,0,width,height);
      ctx.imageSmoothingQuality=fast?'low':'high';ctx.drawImage(raster,x0,y0,w/factor,h/factor);
      if(lobes){
        const layer=document.createElement('canvas');
        layer.width=w;layer.height=h;layer.setAttribute('aria-hidden','true');
        Object.assign(layer.style,{position:'absolute',inset:'0',width:w/factor+'px',height:h/factor+'px',
          pointerEvents:'none',transformOrigin:cx+'px '+cy+'px'});
        layer.getContext('2d').putImageData(lobes,0,0);
        canvas.after(layer);
        const animation=layer.animate([{opacity:.12,transform:'scale(.944)'},{opacity:1,transform:'scale(1)'}],
          {duration:206,easing:'cubic-bezier(.16,.76,.26,1)',fill:'forwards'});
        overlay={layer,animation};
        animation.onfinish=()=>{if(overlay?.animation===animation)draw()};
      }
      if(s.layerEnabled)for(const n of s.annotations||[])label(ctx,n.x*width,n.y*height,n.text,'#ffffffdb',n.color,14);
      if(config?.labels!==false&&(s.labels||s.mode==='charge')){
        for(const p of [...projection].sort((a,b)=>a.z-b.z)){
          const text=s.mode==='charge'?(s.charges[p.i]>0?'+':'')+s.charges[p.i].toFixed(3):(globalThis.AetherIsotopeLab?.isD(atoms[p.i])?'D':atoms[p.i].el)+(p.i+1);
          label(ctx,p.x,p.y,text,'#ffffffed','#253451',12);
        }
      }
      if(s.vector){
        const d=s.vector,l=hypot(...d);
        if(l>1e-7){
          const dx=scale*1.75*(m[0]*d[0]+m[1]*d[1]+m[2]*d[2])/l,dy=-scale*1.75*(m[3]*d[0]+m[4]*d[1]+m[5]*d[2])/l;
          ctx.save();ctx.translate(cx,cy);ctx.rotate(Math.atan2(dy,dx));
          const tip=hypot(dx,dy);
          ctx.fillStyle='#0c987e';ctx.beginPath();ctx.moveTo(0,-2.2);ctx.lineTo(tip-14,-2.2);ctx.lineTo(tip-14,-8);ctx.lineTo(tip,0);ctx.lineTo(tip-14,8);ctx.lineTo(tip-14,2.2);ctx.lineTo(0,2.2);if(tip>16)ctx.fill();ctx.restore();
          label(ctx,cx+dx,cy+dy-18,l.toFixed(3)+' D','#087c69');
        }
      }
      if(config)return;
      for(const index of s.selected){
        const p=projection[index];if(!p)continue;
        ctx.beginPath();ctx.arc(p.x,p.y,p.r+4,0,Math.PI*2);ctx.strokeStyle='#325bff';ctx.lineWidth=2;ctx.stroke();
      }
      if(s.selected.length===2){
        const [a,b]=s.selected.map(i=>projection[i]);
        ctx.setLineDash([5,4]);ctx.lineWidth=2;ctx.strokeStyle='#1671ff';
        ctx.beginPath();ctx.moveTo(a.x,a.y);ctx.lineTo(b.x,b.y);ctx.stroke();ctx.setLineDash([]);
        label(ctx,(a.x+b.x)/2,(a.y+b.y)/2,Molecule.distance(atoms[a.i],atoms[b.i]).toFixed(3)+' Å','#275bf0');
      }
      if(axis)axes(axis,m);onZoom?.(Math.round(s.zoom*100));
    }
    function update(fast=false){cancelAnimationFrame(tick);tick=requestAnimationFrame(()=>draw(fast))}
    function spin(on){
      if(on&&s.locked)return;
      s.spin=on;cancelAnimationFrame(spinId);
      let last=performance.now();
      function loop(now){
        if(!s.spin)return;
        if(!drag){s.m=mult(rotate(0,.00043*min(60,now-last)),s.m);draw(true)}
        last=now;spinId=requestAnimationFrame(loop);
      }
      if(on)spinId=requestAnimationFrame(loop);else update();
    }
    function reset(animated=false){
      if(s.locked)return;
      cancelAnimationFrame(anim);cancelAnimationFrame(zoomFrame);
      s.zoom=1;s.dx=s.dy=0;s.m=rotate(...s.angle);s.appear=1;
      if(animated&&!matchMedia('(prefers-reduced-motion: reduce)').matches){
        const start=performance.now();
        function ease(now){const f=min(1,max(0,(now-start)/530)),v=(1-f)**3;
          s.appear=1-.18*v;s.m=mult(rotate(.08*v,-.32*v,.025*v),rotate(...s.angle));
          draw(f<1);if(f<1)anim=requestAnimationFrame(ease);
        }
        anim=requestAnimationFrame(ease);
      } else update();
    }
    function load(mol,animated=true){
      s.atoms=mol.atoms;s.bonds=mol.links||Molecule.bonds(s.atoms);s.angle=mol.angle||[.28,.34,.1];
      s.mode='structure';s.mesh=null;s.selected=[];
      const m=rotate(...s.angle);
      const coords=s.atoms.map(({x,y,z})=>[0,3,6].map(i=>m[i]*x+m[i+1]*y+m[i+2]*z));
      const bounds=[0,1,2].map(i=>{const v=coords.map(t=>t[i]);return [min(...v),max(...v)]});
      const mid=bounds.map(([a,b])=>(a+b)*.5);
      s.center=[0,1,2].map(i=>m[i]*mid[0]+m[i+3]*mid[1]+m[i+6]*mid[2]);
      const span=bounds.map(([a,b])=>b-a);
      s.fw=max(span[0]+.72,span[2]*.7+.7,1.65);s.fh=max(span[1]+.72,span[2]*.68+.7,1.7);
      reset(animated);
    }
    let zoomGoal=1,zoomFrame=0;
    function zoom(k){
      if(s.locked)return;
      zoomGoal=clamp(s.zoom*k,.28,4);cancelAnimationFrame(zoomFrame);
      const start=performance.now(),from=s.zoom;
      function animate(now){
        const t=matchMedia('(prefers-reduced-motion: reduce)').matches?1:clamp((now-start)/204,0,1);
        s.zoom=from+(zoomGoal-from)*(1-(1-t)**3);draw(t<1);
        zoomFrame=t<1?requestAnimationFrame(animate):0;
      }
      zoomFrame=requestAnimationFrame(animate);
    }
    const end=()=>{moving=false;update()};
    let wheelEnd;
    canvas.addEventListener('wheel',e=>{e.preventDefault();if(s.locked)return;s.zoom=clamp(s.zoom*Math.exp(-e.deltaY*.00135),.28,4);update(true);clearTimeout(wheelEnd);wheelEnd=setTimeout(end,160)},{passive:false});
    canvas.addEventListener('contextmenu',e=>{
      e.preventDefault();
      if(!globalThis.AetherLab?.hasContext())return;
      const rect=canvas.getBoundingClientRect(),x=e.clientX-rect.left,y=e.clientY-rect.top;
      const hit=projection.map(p=>({i:p.i,z:p.z+sqrt(p.r*p.r-(x-p.x)**2-(y-p.y)**2)}))
        .filter(p=>isFinite(p.z)).sort((a,b)=>b.z-a.z)[0];
      AetherLab.context(e,hit?.i);
    });
    const pointers=new Map();
    const pinch=()=>{const [a,b]=[...pointers.values()];return hypot(a.clientX-b.clientX,a.clientY-b.clientY)};
    canvas.addEventListener('pointerdown',e=>{
      canvas.setPointerCapture(e.pointerId);pointers.set(e.pointerId,e);
      cancelAnimationFrame(anim);s.appear=1;
      drag={x:e.clientX,y:e.clientY,dx:s.dx,dy:s.dy,m:s.m,pan:e.shiftKey||e.button!==0};
      if(pointers.size===2){drag.pinch=pinch();drag.zoom=s.zoom;moving=true}
    });
    canvas.addEventListener('pointermove',e=>{
      if(!drag||!pointers.has(e.pointerId))return;
      pointers.set(e.pointerId,e);
      const dx=e.clientX-drag.x,dy=e.clientY-drag.y;
      if(s.locked){if(hypot(dx,dy)>4)moving=true;return}
      if(pointers.size===2&&drag.pinch)s.zoom=clamp(drag.zoom*pinch()/drag.pinch,.28,4);
      else if(drag.pan){s.dx=drag.dx+dx;s.dy=drag.dy+dy}
      else if(pointers.size===1)s.m=mult(rotate(dy*.009,dx*.009),drag.m);
      if(hypot(dx,dy)>4)moving=true;
      if(moving)update(true);
    });
    function up(e){
      pointers.delete(e.pointerId);
      if(drag&&!moving&&e.type==='pointerup'&&!drag.pan){
        const r=canvas.getBoundingClientRect(),x=e.clientX-r.left,y=e.clientY-r.top;
        const p=projection.map(p=>({...p,depth:p.z+sqrt(p.r*p.r-(x-p.x)**2-(y-p.y)**2)})).filter(p=>isFinite(p.depth)).sort((a,b)=>b.depth-a.depth)[0];
        const {cx,cy,scale}=s.viewport||{};
        const point=s.center.map((v,i)=>v+((x-cx)*s.m[i]+(cy-y)*s.m[i+3])/scale);
        onSelect?.(p?.i,point,e);
      }
      drag=null;end();
    }
    canvas.addEventListener('pointerup',up);canvas.addEventListener('pointercancel',up);
    const sizeObserver=new ResizeObserver(()=>{
      const v=s.viewport;
      if(v&&v.width===canvas.clientWidth&&v.height===canvas.clientHeight)return;
      clearTimeout(resizeId);
      // Keep the aspect ratio correct even during an interactive resize.
      draw(true);resizeId=setTimeout(()=>update(),55);
    });
    sizeObserver.observe(canvas);
    function dispose(){entering=null;stopReveal();spin(false);sizeObserver.disconnect();clearTimeout(resizeId);clearTimeout(wheelEnd);cancelAnimationFrame(zoomFrame);cancelAnimationFrame(anim);cancelAnimationFrame(tick)}
    function freeze(){cancelAnimationFrame(anim);cancelAnimationFrame(zoomFrame);s.appear=1;spin(false)}
    return {state:s,freeze,load,reset,zoom,spin,update,draw,dispose,revealOrbital};
  }
  globalThis.Renderer={create,rotate,net};
})();
