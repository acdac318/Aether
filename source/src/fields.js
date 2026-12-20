'use strict';
// Grid in Å (x fastest in memory). Cube files use bohr and z fastest.
(()=>{
  const bohr=.529177210544;
  const axes=['x','y','z'];
  function read(text){
    const lines=text.replace(/\r/g,'').split('\n');
    const number=t=>{const v=Number(t?.replace(/[dD]/,'E'));if(!Number.isFinite(v))throw Error('Cube の数値を確認してください。');return v};
    const row=i=>lines[i]?.trim().split(/\s+/).map(number)||[];
    const [n,...v]=row(2);
    if(!Number.isInteger(n)||n<1||n>256||v.length<3||(v[3]??1)!==1)throw Error('1〜256 原子、1 成分の Cube のみ対応しています。');
    const origin=v.slice(0,3).map(x=>x*bohr),counts=[],delta=[];
    for(let i=0;i<3;i++){
      const [k,...d]=row(i+3);
      if(!Number.isInteger(k)||k<5||k>220||d.length!==3||d[i]<=0||d[i]>100||d.some((x,j)=>i!==j&&Math.abs(x)>1e-8))throw Error('正の直交軸で各辺 5〜220 点、単位 bohr の Cube が必要です。');
      counts.push(k);delta.push(d[i]*bohr);
    }
    const atoms=Array.from({length:n},(_,i)=>{
      const [z,,x,y,t]=row(6+i);
      if(!Molecule.elements[z])throw Error('Cube の元素は H〜Ar に対応しています。');
      return {el:Molecule.elements[z],x:x*bohr,y:y*bohr,z:t*bohr};
    });
    Molecule.parseXYZ(Molecule.toXYZ({name:'Cube',atoms}));
    const [nx,ny,nz]=counts,field=new Float32Array(nx*ny*nz);
    let k=0;
    for(let i=6+n;i<lines.length;i++)for(const t of lines[i].trim().split(/\s+/)){
      if(!t)continue;
      const point=number(t);if(Math.abs(point)>1e25)throw Error('Cube の値が範囲外です。');
      const z=k%nz,y=Math.floor(k/nz)%ny,x=Math.floor(k/(ny*nz));
      field[x+nx*(y+ny*z)]=point;k++;
    }
    if(k!==field.length)throw Error('Cube の格子点数が合いません。');
    return {field,counts,delta,origin,atoms,kind:'cube'};
  }
  function write(g){
    const {atoms,field,origin,counts,delta}=g,[nx,ny,nz]=counts;
    const f=x=>x.toExponential(9),xyz=v=>v.map(x=>f(x/bohr)).join(' ');
    const rows=['Aether '+g.kind,'XYZ in bohr, field in atomic units',atoms.length+' '+xyz(origin),...counts.map((n,i)=>n+' '+xyz(delta.map((x,j)=>i===j?x:0))),...atoms.map(a=>{
      const z=Molecule.elements.indexOf(a.el);return z+' '+z+'.0 '+xyz([a.x,a.y,a.z]);
    })];
    for(let x=0;x<nx;x++)for(let y=0;y<ny;y++){
      let line=[];
      for(let z=0;z<nz;z++){
        line.push(f(field[x+nx*(y+ny*z)]));
        if(line.length===6||z===nz-1){rows.push(line.join(' '));line=[]}
      }
    }
    if(g.credit)rows.splice(0,2,...g.credit);
    return rows.join('\n')+'\n';
  }
  // A Cartesian Gaussian on a rectilinear grid is an outer product. Keep
  // the full primitive list and accumulate in double precision. This is
  // also valid for imported spherical AOs expanded in Cartesian monomials.
  function orbitalField(field,counts,origin,step,basis,coefficients){
    const [nx,ny,nz]=counts,values=new Float64Array(field.length);
    for(let i=0;i<basis.length;i++){
      const c=coefficients[i],b=basis[i];
      if(Math.abs(c)<1e-14)continue; // same MO threshold as Chem.evaluate
      const terms=b.axis===-2?b.terms:[[1,+(b.axis===0),+(b.axis===1),+(b.axis===2)]];
      const xyz=counts.map((n,a)=>Float64Array.from({length:n},(_,k)=>(origin[a]+k*step)/bohr-b.r[a]));
      for(let j=0;j<b.alpha.length;j++){
        const exponent=b.alpha[j];
        const radial=xyz.map(row=>row.map(d=>Math.exp(-exponent*(d*d))));
        for(const term of terms){
          const weight=c*b.w[j]*term[0];
          const [X,Y,Z]=radial.map((row,a)=>term[a+1]?row.map((v,k)=>v*xyz[a][k]**term[a+1]):row);
          let k=0;
          for(let z=0;z<nz;z++){
            const wz=weight*Z[z];
            if(wz===0){k+=nx*ny;continue}
            for(let y=0;y<ny;y++){
              const yz=wz*Y[y];
              if(yz!==0)for(let x=0;x<nx;x++)values[k+x]+=yz*X[x];
              k+=nx;
            }
          }
        }
      }
    }
    field.set(values);
  }
  // Evaluate contracted Cartesian Gaussians as products of three line tables.
  // Keep the AO tile in cache and vectorize over x, without a grid × AO
  // allocation or a cutoff on the density, exponents, or occupied weights.
  function densityField(field,counts,origin,step,basis,orbitals,spin,firstZ){
    const [nx,ny,nz]=counts;
    const occupied=orbitals.filter(o=>o.occupation&&(!spin||o.spin)).map(o=>({
      c:Float64Array.from(o.coefficients),w:o.occupation*(spin&&o.spin==='beta'?-1:1)
    }));
    if(!occupied.length)return;
    const functions=basis.map(b=>{
      const terms=b.axis===-2?b.terms:[[1,+(b.axis===0),+(b.axis===1),+(b.axis===2)]];
      const coords=counts.map((n,a)=>Float64Array.from({length:n},(_,i)=>(origin[a]+(i+(a===2?firstZ:0))*step)/bohr-b.r[a]));
      const parts=[];
      for(let j=0;j<b.alpha.length;j++){
        const radial=coords.map(row=>row.map(d=>Math.exp(-b.alpha[j]*d*d)));
        for(const [weight,...powers] of terms){
          const [X,Y,Z]=radial.map((row,a)=>powers[a]?row.map((v,k)=>v*coords[a][k]**powers[a]):row);
          parts.push({X,Y,Z,scale:weight*b.w[j]});
        }
      }
      return parts;
    });
    const length=nx*basis.length,ao=new Float64Array(length);
    const psi=new Float64Array(nx),rho=new Float64Array(nx);
    let pos=0;
    for(let z=0;z<nz;z++)for(let y=0;y<ny;y++){
      ao.fill(0);
      for(let i=0,base=0;i<functions.length;i++,base+=nx){
        const terms=functions[i];
        for(let l=0;l<terms.length;l++){
          const {X,Y,Z,scale}=terms[l],yz=scale*Z[z]*Y[y];
          if(yz!==0)for(let k=0;k<nx;k++)ao[base+k]+=yz*X[k];
        }
      }
      rho.fill(0);
      for(let j=0;j<occupied.length;j++){
        const {c,w}=occupied[j];
        psi.fill(0);
        for(let i=0,base=0;i<functions.length;i++,base+=nx){
          const a=c[i];
          if(a!==0)for(let k=0;k<nx;k++)psi[k]+=a*ao[base+k];
        }
        for(let k=0;k<nx;k++)rho[k]+=w*psi[k]**2;
      }
      field.set(rho,pos);pos+=nx;
    }
  }
  function layout({atoms,kind,quality}){
    const bounds=axes.map(k=>[Math.min(...atoms.map(a=>a[k]))-2,Math.max(...atoms.map(a=>a[k]))+2]);
    const high=quality==='fine',fast=quality==='draft';
    const step=Math.max(high?.054:fast?.143:kind==='orbital'?.073:.097,...bounds.map(([l,r])=>(r-l)/(high?128:fast?56:94)));
    return {counts:bounds.map(([l,r])=>Math.ceil((r-l)/step)+1),origin:bounds.map(b=>b[0]),step};
  }
  // Divide z cells between workers. A one-plane left halo and a two-plane
  // right halo supply exactly the same central differences at every seam.
  function grid({atoms,basis,orbitals,kind,coefficients,quality,slab}){
    const {counts,origin,step}=layout({atoms,kind,quality});
    if(slab)counts[2]=slab.end-slab.start+3;
    const [nx,ny,nz]=counts;
    const field=new Float32Array(nx*ny*nz);
    if(kind==='orbital')orbitalField(field,counts,origin,step,basis,coefficients);
    else densityField(field,counts,origin,step,basis,orbitals,kind==='spin',slab?.start||0);
    return {field,counts,origin,...(slab?{slab}:{}),delta:[step,step,step],kind:kind==='esp'?'density':kind,atoms};
  }
  function isoSurface(g,center,iso,esp){
    const {counts:[nx,ny,nz],field,origin,delta}=g,offset=origin.map((x,i)=>x-center[i]);
    const out=[],plane=nx*ny,offsets=[1,nx,plane],potential=[];
    const [dx,dy,dz]=delta,[ox,oy,oz]=offset;
    for(let z=1;z<nz-2;z++)for(let y=1;y<ny-2;y++)for(let x=1;x<nx-2;x++){
      const p=x+nx*(y+ny*z),v=field[p];
      if(Math.abs(v)<iso&&Math.abs(field[p+1])<iso&&Math.abs(field[p+nx])<iso&&Math.abs(field[p+plane])<iso)continue;
      for(let j=0;j<3;j++){
        const q=p+offsets[j],u=field[q];
        for(let sign=-1;sign<=1;sign+=2){
          const a=iso*sign;
          if((v>=a)===(u>=a))continue;
          const t=(a-v)/(u-v);
          const gx=((1-t)*(field[p-1]-field[p+1])+t*(field[q-1]-field[q+1]))/dx;
          const gy=((1-t)*(field[p-nx]-field[p+nx])+t*(field[q-nx]-field[q+nx]))/dy;
          const gz=((1-t)*(field[p-plane]-field[p+plane])+t*(field[q-plane]-field[q+plane]))/dz;
          const scale=sign/(Math.hypot(gx,gy,gz)||1);
          const X=dx*(x+(j===0?t:0))+ox,Y=dy*(y+(j===1?t:0))+oy,Z=dz*(z+(g.slab?.start||0)+(j===2?t:0))+oz;
          out.push(X,Y,Z,gx*scale,gy*scale,gz*scale,sign);
          if(esp&&!esp.surface)potential.push(esp(X+center[0],Y+center[1],Z+center[2]));
          if(out.length>3500000)throw Error('等値面が大きすぎます。格子点を減らしてください。');
        }
      }
    }
    if(!out.length&&!g.slab)throw Error('この等値では面が見つかりません。値を小さくして再試行してください。');
    return {points:new Float32Array(out),step:Math.min(...delta),offset,delta,potential:esp?.surface?esp.surface(out,center):esp?new Float32Array(potential):undefined};
  }
  function join(parts,existing){
    const {slab:unused,...grid}=parts[0].grid;
    const [nx,ny]=grid.counts,nz=parts.at(-1).grid.slab.end+3;
    const length=parts.reduce((s,p)=>s+p.mesh.points.length,0);
    if(!length)throw Error('No surface at this isovalue.');
    if(length>3500000)throw Error('Surface too large.');
    const mesh={...parts[0].mesh,points:new Float32Array(length)};
    if(mesh.potential)mesh.potential=new Float32Array(length/7);
    if(!existing){grid.counts=[nx,ny,nz];grid.field=new Float32Array(nx*ny*nz)}
    let i=0;
    for(const part of parts){
      if(!existing)grid.field.set(part.grid.field,part.grid.slab.start*nx*ny);
      mesh.points.set(part.mesh.points,i);
      if(mesh.potential)mesh.potential.set(part.mesh.potential,i/7);
      i+=part.mesh.points.length;
    }
    return {mesh,grid:existing||grid};
  }
  globalThis.Fields={grid,layout,join,isoSurface,read,write};
})();
