// Generate the guide thumbnail with the workspace isosurface code. This
// avoids shipping the complete CUBE grid or rendering a flat preview.
import {readFileSync} from 'node:fs';
import '../src/fields.js';
import '../src/render.js';

export function humanRing(){
  const src=readFileSync(new URL('../src/dyson-grid.js',import.meta.url),'utf8');
  const grid=JSON.parse(src.split('const attachmentGrid=')[1].trim().slice(0,-1));
  const bytes=Buffer.from(grid.base64,'base64');
  if(bytes.length!==4*grid.counts.reduce((size,n)=>size*n,1))throw Error('Incomplete C₁₃Cl₂ grid');
  const field=new Float32Array(bytes.length/4);
  for(let i=0;i<field.length;i++)field[i]=bytes.readFloatLE(i*4);
  const origin=['x','y','z'].map(axis=>{
    const positions=grid.atoms.map(a=>a[axis]);
    return (Math.min(...positions)+Math.max(...positions))/2;
  });
  // Use the attachment contour from reference-fields.js. Only change the
  // viewing orientation so the ring is face-on and the chlorines align.
  const mesh=Fields.isoSurface({...grid,field},origin,.012);
  const {v,faces}=Renderer.net(mesh,grid.atoms,origin);
  const [p,q]=grid.atoms.filter(a=>a.el==='Cl');
  const angle=Math.atan2(q.y-p.y,q.z-p.z),s=Math.sin(angle),c=Math.cos(angle);
  const rotate=(x,y,z)=>[c*z+s*y,c*y-s*z,-x];
  const atoms=grid.atoms.map(a=>{
    const [x,y,z]=rotate(a.x-origin[0],a.y-origin[1],a.z-origin[2]);
    return {el:a.el,x,y,z};
  });
  // Pack just the preview in display precision. The original scalar field
  // and unrounded atom positions remain intact in the workspace.
  const n=v.length/8,packed=Buffer.alloc(n*10+faces.length*2);
  for(let i=0;i<n;i++){
    const j=i*8,pos=rotate(v[j],v[j+1],v[j+2]),normal=rotate(v[j+3],v[j+4],v[j+5]);
    for(let k=0;k<3;k++){
      packed.writeInt16LE(Math.round(pos[k]*4096),10*i+2*k);
      packed.writeInt8(Math.round(normal[k]*127),10*i+6+k);
    }
    packed[10*i+9]=Number(v[j+7]>0);
  }
  for(let j=0;j<faces.length;j++)packed.writeUInt16LE(faces[j]/8,n*10+2*j);
  return {atoms,n,mesh:packed.toString('base64')};
}
