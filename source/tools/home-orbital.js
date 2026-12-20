// Inline in Home. No workers, third-party libraries or network requests.
function animateOrbital(canvas,scan,{manual=false}={}){
  const {min,max,dx,dy,coeff,exponents:e,weights:w}=scan;
  // Reuse the same geometry on the GPU and on machines with WebGL disabled.
  // A depth-only pass over the four half-lobes avoids accumulating opacity.
  function renderer(gl){
    const program=gl.createProgram();
    function shader(kind,source){
      const s=gl.createShader(kind);
      gl.shaderSource(s,source);gl.compileShader(s);
      if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw Error(gl.getShaderInfoLog(s));
      gl.attachShader(program,s);gl.deleteShader(s);
    }
    shader(gl.VERTEX_SHADER,`
      attribute vec3 pos;
      attribute vec4 normal;
      varying vec4 v;
      void main(){
        gl_Position=vec4(pos*vec3(0.5076142,-0.695361,-.4),1.);
        v=normal;
      }`);
    shader(gl.FRAGMENT_SHADER,`
      precision mediump float;
      varying vec4 v;
      uniform vec4 color;
      void main(){
        vec3 n=normalize(v.xyz);
        float key=dot(n,vec3(-.42,-.72,.55));
        float light=.47*(key+sqrt(key*key+.18));
        float rim=pow(max(0.,1.-abs(n.z)),3.);
        float shine=pow(max(0.,dot(n,vec3(-.245,-.404,.881))),23.);
        float spec=(64.+3.*color.w)*shine+17.*shine*shine*shine+rim*(23.+29.*color.w);
        float f=(.53+.49*light-.075*n.y+.08*max(0.,n.y-.48))*v.w;
        gl_FragColor=vec4((color.xyz*f+vec3(spec,spec+2.,spec+5.))/255.,1.-color.w*(.22-.18*rim));
      }`);
    gl.linkProgram(program);
    if(!gl.getProgramParameter(program,gl.LINK_STATUS))throw Error(gl.getProgramInfoLog(program));
    gl.useProgram(program);
    const pos=gl.getAttribLocation(program,'pos'),normal=gl.getAttribLocation(program,'normal');
    const color=gl.getUniformLocation(program,'color'),grids=new Map(),objects=[];
    gl.enableVertexAttribArray(pos);gl.enableVertexAttribArray(normal);
    gl.enable(gl.DEPTH_TEST);gl.blendFuncSeparate(gl.SRC_ALPHA,gl.ONE_MINUS_SRC_ALPHA,gl.ONE,gl.ONE_MINUS_SRC_ALPHA);
    let count=0,lobes=0;
    function draw(object){
      gl.bindBuffer(gl.ARRAY_BUFFER,object.vertex);
      gl.vertexAttribPointer(pos,3,gl.FLOAT,false,28,0);
      gl.vertexAttribPointer(normal,4,gl.FLOAT,false,28,12);
      gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,object.index);
      gl.uniform4fv(color,object.color);
      gl.drawElements(gl.TRIANGLES,object.size,gl.UNSIGNED_SHORT,0);
    }
    return {
      begin(){
        count=lobes=0;gl.viewport(0,0,W,H);
        gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
      },
      submit(n,m,glass){
        const key=n*100+m;
        if(!grids.has(key)){
          const indices=new Uint16Array(n*m*6),buffer=gl.createBuffer();
          for(let i=0,j=0;i<n;i++)for(let k=0;k<m;k++){
            const a=i*(m+1)+k,b=a+m+1;
            indices[j++]=a;indices[j++]=a+1;indices[j++]=b;
            indices[j++]=b;indices[j++]=a+1;indices[j++]=b+1;
          }
          gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,buffer);
          gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,indices,gl.STATIC_DRAW);grids.set(key,buffer);
        }
        if(glass&&!lobes){lobes=count;gl.colorMask(false,false,false,false)}
        const obj=objects[count++]??(objects[count-1]={vertex:gl.createBuffer(),color:new Float32Array(4)});
        obj.size=n*m*6;obj.index=grids.get(key);obj.color.set(material);
        gl.bindBuffer(gl.ARRAY_BUFFER,obj.vertex);
        gl.bufferData(gl.ARRAY_BUFFER,mesh.subarray(0,(n+1)*(m+1)*stride),gl.DYNAMIC_DRAW);
        draw(obj);
      },
      finish(){
        gl.colorMask(true,true,true,true);
        gl.enable(gl.BLEND);gl.depthFunc(gl.EQUAL);
        for(let i=lobes;i<count;i++)draw(objects[i]);
        gl.depthFunc(gl.LESS);gl.disable(gl.BLEND);
      }
    };
  }
  const gl=canvas.getContext('webgl',{alpha:true,antialias:true,preserveDrawingBuffer:manual,powerPreference:'low-power'});
  let gpu=gl?renderer(gl):null;
  const ctx=gl?null:canvas.getContext('2d',{alpha:true});
  if(!ctx&&!gpu)return;
  const material=new Float32Array(4);
  const {abs,sqrt,exp,cos,sin,PI}=Math;
  const tau=2*PI,iso=.106;
  const reduce=matchMedia('(prefers-reduced-motion: reduce)');
  // A transient camera offset is independent of the continuous bond scan.
  let held=null,key=null,yawOffset=0,pitchOffset=0,returning=null,origin=null,magnification=1;
  function resetPose(){
    const id=held;
    held=key=returning=origin=null;
    magnification=1;
    yawOffset=pitchOffset=0;
    canvas.removeAttribute?.('data-dragging');
    canvas.removeAttribute?.('data-returning');
    if(id!==null && canvas.hasPointerCapture?.(id))canvas.releasePointerCapture(id);
  }
  function decay(now){
    if(!returning)return;
    const t=Math.max(0,now-returning.start)/116;
    if(t>=10){resetPose();return}
    const weight=(1+t)*exp(-t);
    yawOffset=returning.yaw*weight;pitchOffset=returning.pitch*weight;
    magnification=1+returning.zoom*weight+(returning.tap ? Math.max(0,.044-returning.zoom)*t*exp(1-t) : 0);
  }
  function release(event){
    if(held===null&&!key)return;
    const yaw=yawOffset,pitch=pitchOffset,zoom=magnification-1;
    const tap=event?.type==='pointerup'&&origin&&!origin.moved;
    resetPose();
    if(reduce.matches||!visible||document.hidden||!(yaw||pitch||zoom||tap))return;
    yawOffset=yaw;pitchOffset=pitch;magnification=1+zoom;
    returning={yaw,pitch,zoom,tap,start:performance.now()};
    canvas.setAttribute('data-returning','');
  }
  function tapMode(){
    resetPose();
    canvas.setAttribute?.('role',reduce.matches?'img':'button');
    canvas.tabIndex=reduce.matches?-1:0;
  }
  if(!manual){
  canvas.addEventListener?.('pointerdown',event=>{
    if(!event.isPrimary||event.button!==0||held!==null||reduce.matches||!visible||document.hidden)return;
    const {width,height}=canvas.getBoundingClientRect();
    if(!width||!height)return;
    // The contact is the neutral point, even when re-grabbing a moving pose.
    // Freeze the scales for this drag so a resize cannot move the origin.
    origin={x:event.clientX,y:event.clientY,width,height,yaw:yawOffset,pitch:pitchOffset,moved:false};
    key=returning=null;held=event.pointerId;
    canvas.removeAttribute('data-returning');
    canvas.setPointerCapture?.(held);canvas.setAttribute('data-dragging','');
  });
  canvas.addEventListener?.('pointermove',event=>{
    if(held===null||event.pointerId!==held)return;
    const dx=event.clientX-origin.x,dy=event.clientY-origin.y;
    if(dx*dx+dy*dy>=9)origin.moved=true;
    yawOffset=Math.max(-1.32,Math.min(1.32,origin.yaw+2.64*dx/origin.width));
    pitchOffset=Math.max(-.51,Math.min(.51,origin.pitch-1.02*dy/origin.height));
  });
  for(const name of ['pointerup','pointercancel','lostpointercapture']){
    canvas.addEventListener?.(name,event=>{if(held!==null&&event.pointerId===held)release(event)});
  }
  const offsets={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,.48],ArrowDown:[0,-.48],Enter:[.88,.18],' ':[-.88,.18]};
  canvas.addEventListener?.('keydown',event=>{
    if(reduce.matches||held!==null||!Object.hasOwn(offsets,event.key))return;
    event.preventDefault();
    if(!event.repeat){resetPose();key=event.key;[yawOffset,pitchOffset]=offsets[key]}
  });
  canvas.addEventListener?.('keyup',event=>{if(event.key===key)release()});
  canvas.addEventListener?.('blur',release);
  canvas.addEventListener?.('click',event=>{
    if(event.detail===0&&!reduce.matches&&held===null&&!key&&!returning){
      key='Enter';[yawOffset,pitchOffset]=offsets.Enter;release();
    }
  });
  reduce.addEventListener('change',tapMode);
  tapMode();
  }
  let W,H,scale,pixels,depth,rgba,base,clock=0,previous=0,id=0,visible=true;
  const rows=60,columns=56,stride=7;
  // Staging buffer for a single strip mesh (screen xyz, rgb and opacity).
  const mesh=new Float32Array((rows+1)*(columns+1)*stride);
  let ax,ay,az,bx,by,bz,cx,cy,cz;
  function camera(t,angle,pitch){
    const tilt=1.03+.15*sin(t-.6)+pitch,yaw=.23*sin(t+.5)+angle,roll=-.315+.065*cos(t);
    const c=cos(roll),s=sin(roll),u=cos(yaw),v=sin(yaw),p=cos(tilt),q=sin(tilt);
    ax=c*u;ay=c*v*q-s*p;az=c*v*p+s*q;
    bx=s*u;by=s*v*q+c*p;bz=s*v*p-c*q;
    cx=-v;cy=u*q;cz=u*p;
  }
  function vertex(k,x,y,z,nx,ny,nz,r,g,b,glass,occlusion){
    x*=magnification;y*=magnification;z*=magnification;
    const X=ax*nx+ay*ny+az*nz,Y=bx*nx+by*ny+bz*nz,Z=cx*nx+cy*ny+cz*nz;
    if(gpu){
      if(k===0){material[0]=r;material[1]=g;material[2]=b;material[3]=glass?1:0}
      mesh[k]=ax*x+ay*y+az*z;mesh[k+1]=bx*x+by*y+bz*z;mesh[k+2]=cx*x+cy*y+cz*z;
      mesh[k+3]=X;mesh[k+4]=Y;mesh[k+5]=Z;mesh[k+6]=occlusion;
      return;
    }
    const key=-.42*X-.72*Y+.55*Z;
    const light=.47*(key+sqrt(key*key+.18));
    const rim=Math.pow(1-Math.min(1,abs(Z)),3);
    const half=Math.max(0,-.245*X-.404*Y+.881*Z);
    const glint=Math.pow(half,23);
    const shine=(glass?67:64)*glint+17*glint*glint*glint+rim*(glass?52:23);
    const k1=(.53+.49*light-.075*Y+.08*Math.max(0,Y-.48))*occlusion;
    mesh[k]=W/2+scale*(ax*x+ay*y+az*z);
    mesh[k+1]=H/2+scale*(bx*x+by*y+bz*z);
    mesh[k+2]=cx*x+cy*y+cz*z;
    mesh[k+3]=r*k1+shine;
    mesh[k+4]=g*k1+shine+2;
    mesh[k+5]=b*k1+shine+5;
    mesh[k+6]=glass?.78+.18*rim:1;
  }
  // Depth testing both passes lets the real atomic positions show through the
  // closest orbital surface without double-darkening its back faces.
  function triangle(i,j,k,glass){
    const x=mesh[i],y=mesh[i+1],a=mesh[j]-x,b=mesh[j+1]-y,c=mesh[k]-x,d=mesh[k+1]-y;
    const det=a*d-b*c;
    if(abs(det)<1e-6)return;
    const x0=Math.max(0,Math.ceil(x+Math.min(0,a,c))),x1=Math.min(W-1,Math.floor(x+Math.max(0,a,c)));
    const y0=Math.max(0,Math.ceil(y+Math.min(0,b,d))),y1=Math.min(H-1,Math.floor(y+Math.max(0,b,d)));
    const du=d/det,dv=-b/det;
    for(let py=y0;py<=y1;py++){
      let u=(x0-x)*du-(py-y)*c/det,v=(x0-x)*dv+(py-y)*a/det;
      for(let px=x0,h=py*W+x0;px<=x1;px++,h++,u+=du,v+=dv){
        const l=1-u-v;
        if(u<-.00001||v<-.00001||l<-.00001)continue;
        const z=mesh[i+2]*l+mesh[j+2]*u+mesh[k+2]*v;
        if(z<=depth[h])continue;
        depth[h]=z;
        const off=h*4,f=glass?mesh[i+6]*l+mesh[j+6]*u+mesh[k+6]*v:1;
        const under=glass&&base[off+3]!==0?1-f:0,alpha=f+under;
        const m=f/alpha,n=under/alpha;
        rgba[off]=(mesh[i+3]*l+mesh[j+3]*u+mesh[k+3]*v)*m+base[off]*n;
        rgba[off+1]=(mesh[i+4]*l+mesh[j+4]*u+mesh[k+4]*v)*m+base[off+1]*n;
        rgba[off+2]=(mesh[i+5]*l+mesh[j+5]*u+mesh[k+5]*v)*m+base[off+2]*n;
        rgba[off+3]=255*alpha;
      }
    }
  }
  function drawGrid(n,m,glass=false){
    if(gpu)return gpu.submit(n,m,glass);
    const size=(m+1)*stride;
    for(let i=0;i<n;i++)for(let j=0,k=i*size;j<m;j++,k+=stride){
      triangle(k,k+stride,k+size,glass);
      triangle(k+size,k+stride,k+size+stride,glass);
    }
  }
  function atom(x,y,carbon){
    const radius=carbon?.262:.167,n=24,m=36;
    for(let i=0,k=0;i<=n;i++){
      const z=cos(PI*i/n),a=sin(PI*i/n);
      for(let j=0;j<=m;j++,k+=stride){
        const u=a*cos(tau*j/m),v=a*sin(tau*j/m);
        const ao=carbon?1-.12*Math.max(0,-u*Math.sign(x)):1-.18*Math.max(0,-(.52*u*Math.sign(x)+.85*v*Math.sign(y)));
        vertex(k,x+u*radius,y+v*radius,z*radius,u,v,z,carbon?68:232,carbon?71:235,carbon?85:241,false,ao);
      }
    }
    drawGrid(n,m);
  }
  function rod(x,y,X,Y,r){
    const a=X-x,b=Y-y,len=Math.hypot(a,b),n=10,m=20;
    for(let i=0,k=0;i<=n;i++)for(let j=0;j<=m;j++,k+=stride){
      const t=i/n,q=cos(tau*j/m),u=-b*q/len,v=a*q/len,z=sin(tau*j/m);
      const shade=.76+.24*sin(PI*t);
      vertex(k,x+a*t+u*r,y+b*t+v*r,r*z,u,v,z,174,180,193,false,shade);
    }
    drawGrid(n,m);
  }
  // In the frame of the C=C axis, ψ(x,y,z)=z F(x,y²+z²). For each x,
  // find the two radii where r F=iso, then reconstruct the full contour
  // from z=iso/F. Normals come from the analytical Cartesian gradient.
  function orbital(a,C){
    let f0,f1,f2,g0,g1,g2;
    function section(x){
      const A=(x-a)*(x-a),B=(x+a)*(x+a);
      const p0=w[0]*C*exp(-e[0]*A),q0=w[0]*C*exp(-e[0]*B);
      const p1=w[1]*C*exp(-e[1]*A),q1=w[1]*C*exp(-e[1]*B);
      const p2=w[2]*C*exp(-e[2]*A),q2=w[2]*C*exp(-e[2]*B);
      f0=p0+q0;f1=p1+q1;f2=p2+q2;
      g0=(x-a)*p0+(x+a)*q0;g1=(x-a)*p1+(x+a)*q1;g2=(x-a)*p2+(x+a)*q2;
    }
    function peak(){
      let l=0,h=1.4;
      for(let i=0;i<15;i++){
        const r=(l+h)*.5,t=r*r;
        if(f0*exp(-e[0]*t)*(1-2*e[0]*t)+f1*exp(-e[1]*t)*(1-2*e[1]*t)+f2*exp(-e[2]*t)*(1-2*e[2]*t)>0)l=r;
        else h=r;
      }
      return (l+h)*.5;
    }
    function value(r){
      const t=r*r;
      return r*(f0*exp(-e[0]*t)+f1*exp(-e[1]*t)+f2*exp(-e[2]*t));
    }
    function boundary(l,h,inside){
      for(let i=0;i<18;i++){
        const x=(l+h)*.5;
        section(x);
        if((value(peak())>iso)===inside)l=x;else h=x;
      }
      return inside?l:h;
    }
    section(0);
    const start=value(peak())<iso?boundary(0,a,false):0,end=boundary(a,a+1.65,true);
    function radius(l,h,inside){
      for(let i=0;i<17;i++){
        const r=(l+h)*.5;
        if((value(r)>iso)===inside)l=r;else h=r;
      }
      return (l+h)*.5;
    }
    for(const side of [-1,1])for(const phase of [-1,1]){
      let k=0;
      for(let i=0;i<=rows;i++){
        const x=start+(end-start)*(.5-.5*cos(PI*i/rows));
        section(x);
        const p=peak(),tip=(i===0&&start>0)||i===rows;
        const low=tip?p:radius(0,p,false),high=tip?p:radius(p,1.85,true);
        for(let j=0;j<=columns;j++,k+=stride){
          const r=low+(high-low)*(.5-.5*cos(tau*j/columns)),t=r*r;
          const m0=exp(-e[0]*t),m1=exp(-e[1]*t),m2=exp(-e[2]*t);
          const F=f0*m0+f1*m1+f2*m2,z=iso/F;
          const y=tip||j===0||j===columns||j===columns/2?0:(j<columns/2?1:-1)*sqrt(Math.max(0,t-z*z));
          const grad=2*z*(e[0]*f0*m0+e[1]*f1*m1+e[2]*f2*m2);
          const X=2*z*(e[0]*g0*m0+e[1]*g1*m1+e[2]*g2*m2),Y=y*grad,Z=z*grad-F;
          const norm=1/sqrt(X*X+Y*Y+Z*Z+1e-18);
          const shade=1-.12*exp(-3*((x-a)*(x-a)+t));
          vertex(k,side*x,y,phase*z,side*X*norm,Y*norm,phase*Z*norm,
            phase>0?(lightPage?58:102):(lightPage?206:232),
            phase>0?(lightPage?187:218):(lightPage?48:68),
            phase>0?(lightPage?172:201):(lightPage?133:156),true,shade);
        }
      }
      drawGrid(rows,columns,true);
    }
  }
  const darkBackdrop=matchMedia('(prefers-color-scheme: dark)');
  let lightPage=true;
  function paint(options){
    const theme=document.documentElement?.dataset?.theme;
    lightPage=manual?!options.dark:theme?theme!=='dark':!darkBackdrop.matches;
    const width=manual?options.width:canvas.clientWidth;
    if(!width)return;
    const ratio=manual?1:gpu?Math.max(1.45,devicePixelRatio||1):Math.max(1.25,devicePixelRatio||1);
    const next=Math.min(manual?1920:gpu?1200:864,Math.round(width*ratio));
    if(next!==W){
      canvas.width=W=next;canvas.height=H=Math.round(W*.73);scale=W/3.94;
      if(!gpu){
        pixels=ctx.createImageData(W,H);
        rgba=pixels.data;depth=new Float32Array(W*H);base=new Uint8ClampedArray(rgba.length);
      }
    }
    if(gpu)gpu.begin();
    else{depth.fill(-99);rgba.fill(0);base.fill(0)}
    const t=clock*tau/10200;
    const s=.5-.5*cos(t*2+.8);
    const a=(min+(max-min)*s)*.5;
    const pos=s*(coeff.length-1),i=Math.min(coeff.length-2,Math.floor(pos));
    if(returning)decay(performance.now());
    if(manual){
      magnification=options.camera==='zoom'?.94+.06*cos(t):1;
      camera(options.camera==='still'||options.camera==='zoom'?0:t,options.camera==='orbit'?t:0,0);
    }else camera(t,yawOffset,pitchOffset);
    for(const sign of [-1,1]){
      rod(-a,.066*sign,a,.066*sign,.042);
      atom(sign*a,0,true);
      for(const h of [-1,1]){
        const x=sign*(a+dx),y=h*dy;
        rod(sign*a,0,x,y,.052);atom(x,y,false);
      }
    }
    if(!gpu)base.set(rgba);
    orbital(a,coeff[i]+(coeff[i+1]-coeff[i])*(pos-i));
    if(gpu)gpu.finish();
    else ctx.putImageData(pixels,0,0);
    return 2*a;
  }
  // Exports own their clock and render synchronously, including in a detached
  // canvas. No display events, timers or page-level observers are registered.
  if(manual){
    let disposed=false;
    return {
      frame(ms,{width=canvas.width,dark=false,camera='sweep'}={}){
        if(disposed||gl?.isContextLost())throw Error('Orbital renderer unavailable');
        if(!Number.isFinite(ms)||!Number.isFinite(width)||width<2)throw RangeError('Invalid orbital frame');
        clock=ms%10200;
        return paint({width,dark,camera});
      },
      dispose(){
        if(disposed)return;
        disposed=true;
        gl?.getExtension('WEBGL_lose_context')?.loseContext();
        depth=base=rgba=pixels=gpu=null;
      }
    };
  }
  darkBackdrop.addEventListener?.('change',()=>sync());
  globalThis.addEventListener?.('aether-appearance',()=>sync());
  function tick(now){
    if(!canvas.isConnected||!visible||document.hidden){id=0;return}
    if(reduce.matches){id=0;tapMode();paint();return}
    if(held!==null||key||returning||!previous||now-previous>=(gpu?16:32)){
      if(previous)clock+=Math.min(85,now-previous);
      previous=now;paint();
    }
    id=requestAnimationFrame(tick);
  }
  function sync(){
    if(id)cancelAnimationFrame(id);
    previous=id=0;
    if(!canvas.isConnected||document.hidden||!visible){resetPose();return}
    paint();
    if(!reduce.matches)id=requestAnimationFrame(tick);
  }
  if(gl){
    canvas.addEventListener('webglcontextlost',event=>{event.preventDefault();cancelAnimationFrame(id)});
    canvas.addEventListener('webglcontextrestored',()=>{gpu=renderer(gl);sync()});
  }
  const observer=new IntersectionObserver(([entry])=>{visible=entry.isIntersecting;sync()});
  observer.observe(canvas);
  new ResizeObserver(sync).observe(canvas);
  reduce.addEventListener('change',sync);
  document.addEventListener('visibilitychange',sync);
  sync();
}
