// The guide and feature pages use the same molecular geometries as the
// workspace. Rendering is local, with one depth buffer per visible preview.
function siteModel(id){
  if(id==='ring')return {atoms:siteRing.atoms,links:Molecule.bonds(siteRing.atoms)};
  if(id==='LiH'){
    // Conventional rocksalt cell, including boundary images. The thin lines
    // only mark the twelve edges. They do not indicate covalent bonds.
    const atoms=[],frame=[];
    for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=0;k<3;k++){
      if(!(i%2||j%2||k%2)){
        for(const [value,delta] of [[i,18],[j,6],[k,2]])if(!value)frame.push([atoms.length,atoms.length+delta]);
      }
      atoms.push({el:(i+j+k)%2?'H':'Li',x:2.031*(i-1),y:2.031*(j-1),z:2.031*(k-1)});
    }
    return {atoms,links:[],frame};
  }
  const source=Molecule.library.find(m=>m.name===id);
  if(!source)return null;
  const links=Molecule.bonds(source.atoms).map(([i,j])=>[i,j,id==='Nitrogen'?3:id==='Formaldehyde'&&j===1?2:1]);
  return {atoms:source.atoms,links};
}
function siteModelRenderer(box,id,m,mode){
  const {cos,sin,abs,max,min,PI,sqrt}=Math,tau=2*PI;
  let canvas=document.createElement('canvas'),ctx,gpu,gl;
  const square=!!box.closest('.hu-tool-icon'),ring=id==='ring',crystal=id==='LiH';
  const aspect=square?1:ring?1.55:1.62;
  canvas.style.aspectRatio=String(aspect);
  box.replaceChildren(canvas);
  // Conventional element colors. The thin metallic cylinders are bonds.
  const colors={H:[233,237,243],C:[65,69,81],N:[42,81,221],O:[229,40,49],Cl:[70,194,58],Li:[154,93,214]};
  const radii={H:.228,C:.33,N:.333,O:.34,Cl:.453,Li:.477};
  const radius=el=>crystal&&el==='H'?.395:radii[el];
  const center=['x','y','z'].map(key=>{
    if(ring||crystal)return 0;
    const c=m.atoms.map(a=>a[key]);
    return (min(...c)+max(...c))/2;
  });
  let W,H,img,rgba,depth,under,k;
  // Diffuse key, specular half-vector and rim lighting match the orbital on Home.
  // Shade only the surface visible along each ray. A separate transparent pass
  // over the orbitals keeps their rear surfaces from obscuring the skeleton.
  function shade(index,x,y,z,color,ao,glass){
    const key=-.42*x-.72*y+.55*z;
    const light=.47*(key+sqrt(key*key+.18)),edge=1-min(1,abs(z)),rim=edge*edge*edge;
    const half=max(0,-.245*x-.404*y+.881*z),h2=half*half,h4=h2*h2,h8=h4*h4;
    const glint=h8*h8*h4*h2*half;
    const shine=65*glint+20*glint*glint*glint+rim*(glass?54:24);
    const f=(.5+.51*light-.075*y+.08*max(0,y-.48))*ao;
    const i=index*4,a=glass?.56+.21*rim:1,b=glass&&under[i+3]?1-a:0;
    rgba[i]=(color[0]*f+shine)*(1-b)+(b?under[i]*b:0);
    rgba[i+1]=(color[1]*f+shine+2)*(1-b)+(b?under[i+1]*b:0);
    rgba[i+2]=(color[2]*f+shine+5)*(1-b)+(b?under[i+2]*b:0);
    rgba[i+3]=255*(a+b);
  }
  function sphere([x,y,z],r,color){
    const i0=max(0,Math.ceil(x-r)),i1=min(W-1,Math.floor(x+r));
    const j0=max(0,Math.ceil(y-r)),j1=min(H-1,Math.floor(y+r));
    for(let j=j0;j<=j1;j++){
      const v=(j-y)/r,w=1-v*v;
      for(let i=i0,l=j*W+i;i<=i1;i++,l++){
        const u=(i-x)/r,t=w-u*u;
        if(t<=0)continue;
        const n=sqrt(t),d=z+r*n;
        if(d<=depth[l])continue;
        depth[l]=d;
        shade(l,u,v,n,color,.97+min(.05,z/W*.15),false);
      }
    }
  }
  // Analytic ray intersections for cylindrical bonds, including their tilt.
  function rod([x,y,z],[a,b,c],r,offset,color){
    a-=x;b-=y;c-=z;
    const len=Math.hypot(a,b);
    if(len<.001)return;
    const u=a/len,v=b/len,co=len/Math.hypot(len,c),si=c/Math.hypot(len,c);
    x-=v*offset;y+=u*offset;
    const i0=max(0,Math.floor(x+min(0,a)-r)),i1=min(W-1,Math.ceil(x+max(0,a)+r));
    const j0=max(0,Math.floor(y+min(0,b)-r)),j1=min(H-1,Math.ceil(y+max(0,b)+r));
    for(let j=j0;j<=j1;j++)for(let i=i0,l=j*W+i;i<=i1;i++,l++){
      const p=((j-y)*u-(i-x)*v)/r;
      if(abs(p)>=1)continue;
      const q=sqrt(1-p*p),t=((i-x)*u+(j-y)*v+si*r*q)/len;
      if(t<0||t>1)continue;
      const d=z+c*t+co*r*q;
      if(d<=depth[l])continue;
      depth[l]=d;
      shade(l,-v*p-u*si*q,u*p-v*si*q,co*q,color,.66+1.3*t*(1-t),false);
    }
  }
  // Decode the exact attachment contour made by the workspace renderer
  // at build time, only once the card scrolls into view.
  function orbitals(){
    const {mesh,n}=siteRing;
    const data=new DataView(Uint8Array.from(atob(mesh),c=>c.charCodeAt(0)).buffer);
    const points=[],faces=new Uint16Array((data.byteLength-10*n)/2);
    const red=[222,11,8],blue=[12,38,227];
    for(let i=0;i<n*10;i+=10){
      points.push([data.getInt16(i,true)/4096,data.getInt16(i+2,true)/4096,data.getInt16(i+4,true)/4096,
        data.getInt8(i+6)/127,data.getInt8(i+7)/127,data.getInt8(i+8)/127,data.getUint8(i+9)?red:blue]);
    }
    for(let j=0;j<faces.length;j++)faces[j]=data.getUint16(10*n+2*j,true);
    return {points,faces};
  }
  let orbital,frame;
  // Upload the fixed ring geometry once. Only the camera changes on a frame.
  // Lazy initialization avoids allocating contexts for closed guide sections.
  function ringDevice(gl){
    const program=gl.createProgram();
    for(const [type,src] of [[gl.VERTEX_SHADER,`
      attribute vec3 position,normal,color;
      uniform mat3 camera;
      uniform vec2 scale;
      varying vec3 n,tint;
      void main(){
        vec3 pos=camera*position;
        gl_Position=vec4(pos.xy*scale,-pos.z*.15,1.);
        n=camera*normal;
        tint=color;
      }`],[gl.FRAGMENT_SHADER,`
      precision mediump float;
      varying vec3 n,tint;
      uniform float glass;
      void main(){
        vec3 v=normalize(n);
        float key=dot(v,vec3(-.42,-.72,.55));
        float light=.47*(key+sqrt(key*key+.18));
        float rim=pow(max(0.,1.-abs(v.z)),3.);
        float g=pow(max(0.,dot(v,vec3(-.245,-.404,.881))),23.);
        float shine=65.*g+20.*g*g*g+rim*(24.+30.*glass);
        float f=(.5+.51*light-.075*v.y+.08*max(0.,v.y-.48))*.96;
        gl_FragColor=vec4((tint*f+vec3(shine,shine+2.,shine+5.))/255.,1.-glass*(.44-.21*rim));
      }`]]){
      const shader=gl.createShader(type);
      gl.shaderSource(shader,src);gl.compileShader(shader);gl.attachShader(program,shader);
      gl.deleteShader(shader);
    }
    gl.linkProgram(program);
    if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error('Missing WebGL shading support');
    gl.useProgram(program);
    const vertices=[],indices=[];
    function strip(rows,columns){
      const base=vertices.length/9;
      for(let i=0;i<rows;i++)for(let j=0;j<columns;j++){
        const a=base+i*columns+j,b=base+i*columns+(j+1)%columns;
        indices.push(a,b,a+columns,b,b+columns,a+columns);
      }
    }
    for(const {x,y,z,el} of m.atoms){
      const r=radius(el);
      strip(20,32);
      for(let i=0;i<=20;i++)for(let j=0;j<32;j++){
        const a=PI*i/20,b=tau*j/32,u=sin(a)*cos(b),v=sin(a)*sin(b),w=cos(a);
        vertices.push(x+r*u,y+r*v,z+r*w,u,v,w,...colors[el]);
      }
    }
    for(const [i,j] of m.links){
      const a=m.atoms[i],b=m.atoms[j],x=b.x-a.x,y=b.y-a.y,z=b.z-a.z;
      const d=Math.hypot(x,y),l=Math.hypot(d,z);
      strip(1,16);
      for(const p of [a,b])for(let n=0;n<16;n++){
        const c=cos(tau*n/16),s=sin(tau*n/16);
        const u=(-y*c-x*z*s/l)/d,v=(x*c-y*z*s/l)/d,w=d*s/l;
        vertices.push(p.x+.115*u,p.y+.115*v,p.z+.115*w,u,v,w,179,185,196);
      }
    }
    const opaque=indices.length;
    orbital??=orbitals();
    const base=vertices.length/9;
    if(base+orbital.points.length>65535)throw Error('Ring mesh index range');
    for(const i of orbital.faces)indices.push(i+base);
    for(const [x,y,z,u,v,w,c] of orbital.points)vertices.push(x,y,z,u,v,w,...c);
    gl.bindBuffer(gl.ARRAY_BUFFER,gl.createBuffer());
    gl.bufferData(gl.ARRAY_BUFFER,new Float32Array(vertices),gl.STATIC_DRAW);
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,gl.createBuffer());
    gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,new Uint16Array(indices),gl.STATIC_DRAW);
    for(const [index,name] of ['position','normal','color'].entries()){
      const loc=gl.getAttribLocation(program,name);
      gl.enableVertexAttribArray(loc);gl.vertexAttribPointer(loc,3,gl.FLOAT,false,36,index*12);
    }
    const camera=gl.getUniformLocation(program,'camera'),glass=gl.getUniformLocation(program,'glass'),scale=gl.getUniformLocation(program,'scale');
    gl.enable(gl.DEPTH_TEST);
    gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
    return project=>{
      gl.viewport(0,0,W,H);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
      gl.uniform2f(scale,2*k/W,-2*k/H);
      gl.uniformMatrix3fv(camera,false,[...project(1,0,0,false),...project(0,1,0,false),...project(0,0,1,false)]);
      gl.uniform1f(glass,0);gl.drawElements(gl.TRIANGLES,opaque,gl.UNSIGNED_SHORT,0);
      gl.uniform1f(glass,1);gl.colorMask(false,false,false,false);
      gl.drawElements(gl.TRIANGLES,indices.length-opaque,gl.UNSIGNED_SHORT,2*opaque);
      gl.colorMask(true,true,true,true);gl.depthFunc(gl.EQUAL);gl.enable(gl.BLEND);
      gl.drawElements(gl.TRIANGLES,indices.length-opaque,gl.UNSIGNED_SHORT,2*opaque);
      gl.disable(gl.BLEND);gl.depthFunc(gl.LESS);
    };
  }
  function surfaces(project){
    orbital??=orbitals();
    const {points,faces}=orbital;
    frame??=new Float32Array(points.length*9);
    for(let i=0,j=0;i<points.length;i++,j+=9){
      const [x,y,z,u,v,w,c]=points[i],a=project(x,y,z),n=project(u,v,w,false);
      frame[j]=a[0];frame[j+1]=a[1];frame[j+2]=a[2];
      frame[j+3]=n[0];frame[j+4]=n[1];frame[j+5]=n[2];
      frame[j+6]=c[0];frame[j+7]=c[1];frame[j+8]=c[2];
    }
    under.set(rgba);
    const color=[0,0,0];
    for(let i=0;i<faces.length;i+=3)triangle(9*faces[i],9*faces[i+1],9*faces[i+2]);
    function triangle(i,j,h){
      const x=frame[i],y=frame[i+1],a=frame[j]-x,b=frame[j+1]-y,c=frame[h]-x,d=frame[h+1]-y;
      const det=a*d-b*c;
      if(abs(det)<1e-5)return;
      const i0=max(0,Math.ceil(x+min(0,a,c))),i1=min(W-1,Math.floor(x+max(0,a,c)));
      const j0=max(0,Math.ceil(y+min(0,b,d))),j1=min(H-1,Math.floor(y+max(0,b,d)));
      for(let py=j0;py<=j1;py++){
        let u=((i0-x)*d-(py-y)*c)/det,v=((py-y)*a-(i0-x)*b)/det;
        for(let px=i0,l=py*W+i0;px<=i1;px++,l++,u+=d/det,v-=b/det){
          const w=1-u-v;
          if(min(w,u,v)<-.00001)continue;
          const z=frame[i+2]*w+frame[j+2]*u+frame[h+2]*v;
          if(z<=depth[l])continue;
          depth[l]=z;
          const nx=frame[i+3]*w+frame[j+3]*u+frame[h+3]*v;
          const ny=frame[i+4]*w+frame[j+4]*u+frame[h+4]*v;
          const nz=frame[i+5]*w+frame[j+5]*u+frame[h+5]*v;
          const r=1/sqrt(max(1e-8,nx*nx+ny*ny+nz*nz));
          for(let t=0;t<3;t++)color[t]=frame[i+t+6]*w+frame[j+t+6]*u+frame[h+t+6]*v;
          shade(l,nx*r,ny*r,nz*r,color,.94+z/W*.16,true);
        }
      }
    }
  }
  const span={Water:2.48,Hydrogen:1.49,Nitrogen:2.18,Formaldehyde:4.25,LiH:11.7,ring:10.65,Ammonia:3.2,Ethanol:4.72}[id];
  const fixed=matchMedia('(prefers-reduced-motion: reduce)');
  let yaw=0,pitch=0,drag;
  function software(){
    if(gl){
      gl.getExtension('WEBGL_lose_context')?.loseContext();
      gl=gpu=null;
      canvas=canvas.cloneNode();box.replaceChildren(canvas);W=0;
    }
    ctx=canvas.getContext('2d');
  }
  draw.dispose=()=>gl?.getExtension('WEBGL_lose_context')?.loseContext();
  function draw(now){
    const width=canvas.clientWidth;
    if(!width)return;
    if(!gpu&&!ctx){
      if(ring)gl=canvas.getContext('webgl',{alpha:true,antialias:true,powerPreference:'low-power'});
      if(gl){
        try{gpu=ringDevice(gl)}catch{software()}
      }else software();
    }
    if(gpu&&gl.isContextLost())software();
    if(!gpu&&!ctx)return;
    const target=min(gpu?1100:ring?550:856,Math.round(width*min(2.6,max(2,devicePixelRatio||1))));
    if(W!==target){
      W=canvas.width=target;H=canvas.height=Math.round(W/aspect);
      if(!gpu){
        img=ctx.createImageData(W,H);rgba=img.data;depth=new Float32Array(W*H);
        if(ring)under=new Uint8ClampedArray(rgba.length);
      }
    }
    const phase=fixed.matches?0:now*.00054;
    const tilt=mode?0:pitch+(ring?.58+.105*sin(phase):crystal?.39+.112*sin(phase):.22+.2*sin(phase));
    const turn=mode?0:yaw+(ring?-.05-.17*cos(phase*.72):crystal?.54+.17*cos(phase*.72):.4*cos(phase*.72));
    const roll=mode?0:ring?-.14+.048*cos(phase):crystal?-.03:-.133+.077*cos(phase*.82);
    const u=cos(tilt),v=sin(tilt),p=cos(turn),q=sin(turn),a=cos(roll),b=sin(roll);
    function project(x,y,z,point=true){
      const y1=u*y-v*z,z1=v*y+u*z,x2=x*p+q*z1,z2=z1*p-q*x,X=a*x2+b*y1,Y=b*x2-a*y1;
      return point?[W/2+X*k,H/2+Y*k,z2*k]:[X,Y,z2];
    }
    // A manual drag can turn the long axis upright. Allow for the outermost
    // orbital at the front edge as well as the radii of the atoms.
    k=W/span;
    if(!mode&&!square){
      for(const {el,x,y,z} of m.atoms){
        const [sx,sy]=project(x-center[0],y-center[1],z-center[2],false);
        const r=radius(el);
        k=min(k,.475*H/(abs(sy)+r),.475*W/(abs(sx)+r));
      }
      // The published lobes also extend past the chlorine pair. Fit the
      // actual rotated contour, even when only the software path is available.
      if(ring){
        orbital??=orbitals();
        let mx=0,my=0;
        for(const point of orbital.points){
          const [sx,sy]=project(point[0],point[1],point[2],false);
          mx=max(mx,abs(sx));my=max(my,abs(sy));
        }
        k=min(k,.475*H/my,.475*W/mx);
      }
    }
    if(gpu)return gpu(project);
    depth.fill(-1e4);rgba.fill(0);
    const points=m.atoms.map(({x,y,z},i)=>{
      if(mode){
        // Exaggerate Aether's normalized H2O eigenvectors on a common slow clock.
        const f=fixed.matches?0:.3*sin(now*.00000214*mode[0]);
        return project((i?i===1?-.758075:.758075:0)+f*mode[1+2*i],(i?-.602775:.03303)+.285+f*mode[2+2*i],0);
      }
      return project(x-center[0],y-center[1],z-center[2]);
    });
    const metal=[179,185,196];
    for(const [i,j] of m.frame||[])rod(points[i],points[j],.021*k,0,metal);
    for(const [i,j,order=1] of m.links){
      for(let n=0;n<order;n++)rod(points[i],points[j],k*(order>1?.054:ring?.115:.092),k*.158*(n-(order-1)/2),metal);
    }
    for(const [i,{el}] of m.atoms.entries())sphere(points[i],k*radius(el),colors[el]);
    if(ring)surfaces(project);
    ctx.putImageData(img,0,0);
  }
  if(!square&&!mode){
    box.style.pointerEvents='auto';box.style.cursor='grab';
    if(ring)box.onkeydown=e=>{
      const key=e.key;
      if(!['ArrowLeft','ArrowRight','ArrowDown','ArrowUp','Home'].includes(key))return;
      e.preventDefault();
      if(key==='Home')yaw=pitch=0;
      else if(key==='ArrowLeft'||key==='ArrowRight')yaw+=(key==='ArrowRight'?1:-1)*.2;
      else pitch+=(key==='ArrowDown'?1:-1)*.2;
      if(fixed.matches)draw(0);
    };
    box.onpointerdown=e=>{
      if(!e.isPrimary||e.button)return;
      drag={x:e.clientX,y:e.clientY,yaw,pitch};
      box.style.cursor='grabbing';box.setPointerCapture(e.pointerId);
    };
    box.onpointermove=e=>{
      if(!drag||!e.isPrimary)return;
      yaw=drag.yaw+(e.clientX-drag.x)*.012;
      pitch=drag.pitch+(e.clientY-drag.y)*.012;
      if(fixed.matches)draw(0);
    };
    box.onlostpointercapture=()=>{drag=null;box.style.cursor='grab'};
  }
  return draw;
}
let disposeModels=()=>{};
function installSiteModels(){
  disposeModels();
  // The guide is recreated on language changes. Observe its own rails so
  // navigation also follows touch, keyboard, resizing and direct topic links.
  const railObserver=new ResizeObserver(entries=>{
    for(const {target} of entries)target.onscroll();
  });
  for(const rail of document.querySelectorAll('#illustrated .hu-rail')){
    const strip=rail.querySelector('.hu-strip'),buttons=rail.querySelector('.hu-buttons');
    const [prev,next]=buttons.children;
    const rtl=document.documentElement.dir==='rtl';
    strip.onscroll=()=>{
      const position=Math.abs(strip.scrollLeft),end=strip.scrollWidth-strip.clientWidth;
      buttons.hidden=end<2;
      prev.disabled=position<1;
      next.disabled=position>=end-1;
      rail.classList.toggle('hu-over-left',!(rtl?next:prev).disabled);
      rail.classList.toggle('hu-over-right',!(rtl?prev:next).disabled);
    };
    buttons.onclick=event=>{
      const button=event.target.closest('button');
      if(!button||button.disabled)return;
      const [a,b]=strip.children,step=b.offsetLeft-a.offsetLeft;
      strip.scrollBy({left:step*Number(button.dataset.shift),behavior:reduced.matches?'instant':'smooth'});
    };
    strip.onscroll();
    railObserver.observe(strip);
  }
  const previews={
    '.hu-lead > svg':'Water',
    '#topic-neo ~ figure > svg':'Hydrogen',
    '#topic-assqd ~ figure > svg':'Nitrogen',
    '#topic-curve .hu-tool-icon > svg':'Hydrogen',
    '#topic-photo .hu-tool-icon > svg':'Formaldehyde',
    '#topic-emission .hu-tool-icon > svg':'Formaldehyde',
    '#topic-ether .hu-tool-icon > svg':'Ethanol',
    '#topic-barrier .hu-tool-icon > svg':'Ammonia',
    '#topic-isotope .hu-tool-icon > svg':'Hydrogen',
    '#topic-dynamics .hu-tool-icon > svg':'Water',
    '.hu-process>div:first-child .hu-plate svg':'Water',
    '.hu-modes > figure:nth-child(1) svg':'Water',
    '.hu-modes > figure:nth-child(2) svg':'Water',
    '.hu-modes > figure:nth-child(3) svg':'Water'
  };
  for(const [selector,id] of Object.entries(previews)){
    const old=document.querySelector('#illustrated '+selector);
    if(!old)continue;
    const box=document.createElement('div');
    box.className='ovModel preview';box.dataset.model=id;box.setAttribute('aria-hidden','true');
    if(id==='Nitrogen'){
      // Keep the energy sketch and replace the diagram of the two atoms.
      const curve=old.querySelector('path');
      for(const v of [...old.children])if(v!==curve&&v!==old.children[1])v.remove();
      old.setAttribute('viewBox','0 0 320 110');
      const group=document.createElement('div');
      group.className='ovNitrogen';
      old.replaceWith(group);
      group.append(old,box);
    }else old.replaceWith(box);
  }
  const reduced=matchMedia('(prefers-reduced-motion: reduce)'),active=new Set(),calls=[];
  let tick,prev=0;
  function animate(now){
    if(now-prev>32){
      for(const b of active)b.draw(now);
      prev=now;
    }
    if(active.size&&!reduced.matches)tick=requestAnimationFrame(animate);
  }
  function sync(){
    cancelAnimationFrame(tick);
    if(!active.size)return;
    if(!reduced.matches)tick=requestAnimationFrame(animate);
    else for(const b of active)b.draw(0);
  }
  const io=new IntersectionObserver(items=>{
    for(const item of items){
      const b=item.target;
      if(!b.isConnected||!b.draw)continue;
      if(item.isIntersecting){active.add(b);b.draw(performance.now())}
      else active.delete(b);
    }
    sync();
  });
  const size=new ResizeObserver(items=>{
    for(const {target} of items)if(active.has(target))target.draw(performance.now());
  });
  for(const box of document.querySelectorAll('.ovModel')){
    const id=box.dataset.model,m=siteModel(id);
    if(!m)continue;
    const group=box.closest('.hu-modes');
    const mode=group?siteWaterModes[[...group.children].indexOf(box.parentElement)]:null;
    box.draw=siteModelRenderer(box,id,m,mode);
    if(!box.draw)continue;
    calls.push(box);io.observe(box);size.observe(box);
  }
  reduced.addEventListener('change',sync);
  disposeModels=()=>{
    cancelAnimationFrame(tick);io.disconnect();size.disconnect();railObserver.disconnect();active.clear();
    reduced.removeEventListener('change',sync);
    for(const box of calls){
      box.draw.dispose();delete box.draw;
      box.onkeydown=box.onpointerdown=box.onpointermove=box.onlostpointercapture=null;
    }
  };
}
