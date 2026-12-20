// Orthographic projection of the actual signed AO expansion. Coordinates in angstrom.
// No browser, graphics library, remote rendering or stored molecular images.
'use strict';
const {crc32,deflateSync}=require('node:zlib');

function encode(width,height,rgba){
  function chunk(type,bytes){
    const block=Buffer.alloc(12+bytes.length);
    block.writeUInt32BE(bytes.length);
    block.write(type,4);
    bytes.copy(block,8);
    block.writeUInt32BE(crc32(block.subarray(4,-4)),block.length-4);
    return block;
  }
  const header=Buffer.alloc(13);
  header.writeUInt32BE(width);header.writeUInt32BE(height,4);
  header[8]=8;header[9]=6;
  return Buffer.concat([Buffer.from('89504e470d0a1a0a','hex'),chunk('IHDR',header),
    chunk('IDAT',deflateSync(rgba)),chunk('IEND',Buffer.alloc(0))]);
}

const dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const sub=(a,b)=>a.map((x,i)=>x-b[i]);
const cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
const unit=a=>a.map(x=>x/Math.hypot(...a));
const rgb=hex=>hex.slice(1).match(/../g).map(x=>parseInt(x,16));

function renderHomo(atoms,result){
  const {Molecule,Chem}=globalThis;
  const occupied=result.orbitals.filter(o=>o.occupation>0);
  if(!occupied.length||!result.converged)throw Error('A converged occupied molecular orbital is required.');
  const mo=occupied.reduce((x,y)=>x.energy>=y.energy?x:y);
  const pos=atoms.map(({x,y,z})=>[x,y,z]);
  const view=unit([.37,-.49,.79]);
  // Align diatomics so both nuclei remain visible even for a bond along z.
  const direction=pos.length===2?unit(sub(pos[1],pos[0])):null;
  if(direction && Math.abs(direction[2])>.72)view.splice(0,3,...unit([.71,.7,-.09]));
  const face=direction||[1,.28,0];
  const y=unit(cross(view,face)),x=cross(y,view);
  const group=pos.map(p=>[dot(p,x),dot(p,y),dot(p,view)]);
  const balls=group.map(([a,b,c],i)=>({a,b,c,r:atoms[i].el==='H'?.155:.265,color:rgb(Molecule.color(atoms[i].el))}));
  const links=Molecule.bonds(atoms).map(([i,j])=>{
    const a=group[i],v=sub(group[j],a);
    return {a,v,length2:dot(v,v)};
  });
  const axes=[0,1,2].map(k=>group.map(p=>p[k]));
  const min=axes.map(a=>Math.min(...a)),max=axes.map(a=>Math.max(...a));
  const edge=.055;
  const spacing=Math.max(.055,...sub(max,min).map(v=>(v+5)/160));
  const margin=2.5,origin=min.map(a=>a-margin);
  const [nx,ny,nz]=sub(max,min).map(v=>1+Math.ceil((v+2*margin)/spacing));
  const field=new Float64Array(nx*ny*nz);
  let left=min[0]-.35,right=max[0]+.35,bottom=min[1]-.35,top=max[1]+.35,seen=false;
  for(let i=0;i<nx;i++)for(let j=0;j<ny;j++){
    const a=origin[0]+i*spacing,b=origin[1]+j*spacing;
    const X=x[0]*a+y[0]*b,Y=x[1]*a+y[1]*b,Z=x[2]*a+y[2]*b;
    for(let k=0;k<nz;k++){
      const z=origin[2]+k*spacing;
      const val=Chem.evaluate(result.basis,mo.coefficients,X+view[0]*z,Y+view[1]*z,Z+view[2]*z);
      field[(i*ny+j)*nz+k]=val;
      if(Math.abs(val)>=edge){
        if(i<2||j<2||k<2||i>=nx-2||j>=ny-2||k>=nz-2)
          throw Error('HOMO extends beyond the render grid. Adjust the isovalue in the workspace.');
        seen=true;
        left=Math.min(left,a);right=Math.max(right,a);bottom=Math.min(bottom,b);top=Math.max(top,b);
      }
    }
  }
  if(!seen)throw Error('No HOMO surface at this isovalue. Choose a lower value in the workspace.');
  const size=1024,scale=Math.max(right-left,top-bottom)/(.86*size);
  const width=Math.ceil((right-left)/scale+.14*size),height=Math.ceil((top-bottom)/scale+.14*size);
  const pixels=Buffer.alloc((width*4+1)*height);
  const light=unit([-.52,.8,.72]),half=unit([light[0],light[1],light[2]+1]);
  const clamp=c=>Math.min(255,Math.max(0,Math.round(c)));
  function shade(color,n){
    const diffuse=.51+.56*Math.max(0,dot(light,n))+.11*(1-Math.max(0,n[2]));
    const gloss=95*Math.max(0,dot(n,half))**32;
    return color.map(c=>clamp(c*diffuse+gloss));
  }
  const stepX=ny*nz;
  for(let py=0;py<height;py++)for(let px=0;px<width;px++){
    const a=(left+right)/2+(px-width/2+.5)*scale;
    const b=(bottom+top)/2-(py-height/2+.5)*scale;
    let z=-Infinity,color=null;
    for(const ball of balls){
      const dx=a-ball.a,dy=b-ball.b,q=ball.r**2-dx*dx-dy*dy;
      if(q<0||ball.c+Math.sqrt(q)<=z)continue;
      z=ball.c+Math.sqrt(q);color=shade(ball.color,unit([dx,dy,z-ball.c]));
    }
    for(const {a:p,v,length2} of links){
      // Intersection with a finite circular cylinder along the bond.
      const dx=a-p[0],dy=b-p[1],l=v[0]**2+v[1]**2;
      if(l<1e-12)continue;
      const d=dx*v[0]+dy*v[1],q=length2*(.055**2*l-(dx*v[1]-dy*v[0])**2);
      if(q<0)continue;
      const dz=(v[2]*d+Math.sqrt(q))/l,t=(d+dz*v[2])/length2;
      if(t<0||t>1||p[2]+dz<=z)continue;
      z=p[2]+dz;color=shade([145,148,157],unit([dx-t*v[0],dy-t*v[1],dz-t*v[2]]));
    }
    const u=(a-origin[0])/spacing,v=(b-origin[1])/spacing,i=Math.floor(u),j=Math.floor(v);
    let alpha=color?255:0;
    if(i>=0&&i<nx-1&&j>=0&&j<ny-1){
      const dx=u-i,dy=v-j;
      const w0=(1-dx)*(1-dy),w1=dx*(1-dy),w2=(1-dx)*dy,w3=dx*dy;
      let prev=0;
      for(let k=nz-1;k>=0;k--){
        const idx=i*stepX+j*nz+k;
        const val=w0*field[idx]+w1*field[idx+stepX]+w2*field[idx+nz]+w3*field[idx+stepX+nz];
        if(Math.abs(val)<edge){prev=val;continue}
        const sign=Math.sign(val),f=(val-sign*edge)/(val-prev);
        if(origin[2]+(k+f)*spacing>z){
          // Interpolate centered gradients at the eight adjacent grid points.
          const gradient=step=>{
            const d=h=>field[h+step]-field[h-step];
            const g=h=>w0*d(h)+w1*d(h+stepX)+w2*d(h+nz)+w3*d(h+stepX+nz);
            return -sign*((1-f)*g(idx)+f*g(idx+1));
          };
          const n=unit([gradient(stepX),gradient(nz),gradient(1)]);
          const shell=shade(sign>0?[69,194,182]:[208,83,149],n);
          if(color)color=color.map((c,k)=>clamp(.75*c+.25*shell[k]));
          else{color=shell;alpha=clamp(147+97*(1-Math.max(0,n[2]))**2)}
        }
        break;
      }
    }
    if(color){
      const offset=(width*4+1)*py+1+px*4;
      pixels[offset]=color[0];pixels[offset+1]=color[1];pixels[offset+2]=color[2];pixels[offset+3]=alpha;
    }
  }
  return {png:encode(width,height,pixels),settings:{width,height,phase:'positive teal, negative magenta',
    orbital:'HOMO',spin:mo.spin||null,orbitalEnergyHa:mo.energy,isovalueBohrMinus3Over2:edge,spacingAngstrom:spacing,
    axes:{right:x,up:y,towardViewer:view},projection:'orthographic',field:'signed orbital amplitude, front isosurface'}};
}
module.exports=renderHomo;
