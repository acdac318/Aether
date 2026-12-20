// Sample the occupied ethylene π orbital with the same solver as the workspace.
// Fixed C–H lengths and H–C–C angles, rigid translation of each CH2 group.
// This is an exaggerated coordinate scan for display, not a dynamics trajectory.
import '../src/chem.js';

export function orbitalScan(){
  const min=1.16,max=1.82,dx=.564,dy=.929,coeff=[],steps=16;
  let shell;
  for(let i=0;i<=steps;i++){
    const a=(min+(max-min)*i/steps)*.5;
    const atoms=[-1,1].map(side=>({el:'C',x:side*a,y:0,z:0}));
    for(const side of [-1,1])for(const sign of [-1,1])
      atoms.push({el:'H',x:side*(a+dx),y:sign*dy,z:0});
    const r=globalThis.Chem.run({atoms,method:'rhf',basisSet:'sto-3g',charge:0,multiplicity:1});
    const indices=r.basis.flatMap((orb,j)=>orb.label==='2pz'?[j]:[]);
    const c=r.orbitals.filter(o=>o.occupation===2).at(-1).coefficients;
    if(!r.converged||indices.length!==2||Math.abs(c[indices[0]]-c[indices[1]])>1e-8||
       c.some((x,j)=>!indices.includes(j)&&Math.abs(x)>1e-8))
      throw Error('Check the ethylene π orbital at '+(a*2)+' Å');
    // Fix the arbitrary sign of the eigenvector before interpolation.
    coeff.push(Number(Math.abs(c[indices[0]]).toFixed(10)));
    shell=r.basis[indices[0]];
  }
  const bohr=.529177210544;
  return {min,max,dx,dy,coeff,exponents:shell.alpha.map(x=>x/(bohr*bohr)),weights:shell.w.map(x=>x/bohr)};
}

