'use strict';
// One deliberately narrow, fresh, auditable cross-engine benchmark. Neither
// engine consumes integrals, orbitals, densities or energies from the other.
const {spawnSync}=require('node:child_process');
const fs=require('node:fs'),path=require('node:path'),crypto=require('node:crypto');
require('../src/chem.js');
const {Chem}=globalThis;
const hash=s=>crypto.createHash('sha256').update(s).digest('hex');
const bohr=0.529177210544;
const precision=Object.freeze({coordinatesBohr:2e-14,weight:3e-14,scfEnergyHa:1e-12,scfDensity:1e-11,
  energyHa:1e-10,aoMatrix:1e-10,orbitalHa:1e-10,density:1e-10,stabilityHa:1e-5});
const primitives=[[3.42525091,.15432897],[.62391373,.53532814],[.1688554,.44463454]];
const matrixSizes={overlap:4,kinetic:4,attraction:4,core:4,eri:16,density:4,orbitalHa:2};
function check(value,msg){if(!value)throw Error(msg)}
function bond(d){
  check(Number.isFinite(d)&&d>=1.2&&d<=1.6,'Expected H-H distance in [1.2, 1.6] bohr');return d;
}
function conventional(d){
  const atoms=[0,bond(d)].map(z=>({el:'H',x:0,y:0,z:z*bohr}));
  const r=Chem.run({atoms,charge:0,multiplicity:1,method:'rhf',basisSet:'sto-3g',includeIntegrals:true,
    tuning:{guess:'core',diis:false,energyTolerance:precision.scfEnergyHa,densityTolerance:precision.scfDensity,
      screening:0,symmetry:'off',maxIterations:80}});
  const a=r.diagnostics,t=r.tuning;
  check(a.integralCacheHit===false&&a.computedBlocks===a.totalBlocks&&a.screenedBlocks===0&&a.reusedBlocks===0&&
    r.frozenCore===0&&r.correlationEnergy===null&&r.electrons===2&&r.spinSquared===0&&r.nAlpha===1&&r.nBeta===1&&
    t.screening===0&&t.symmetry==='off'&&t.diis===false&&a.guess==='core'&&r.basisSet==='sto-3g','Unexpected Aether calculation');
  return {
    engine:'Aether',version:process.version,sourceSha256:hash(fs.readFileSync(require.resolve('../src/chem.js'))),
    basis:r.basis.map(b=>({atom:b.atom,angular:b.axis===-1?0:1,xyz:b.r,alpha:b.alpha,weight:b.w})),
    converged:r.converged,cycles:r.iterations,cacheHit:a.integralCacheHit,scfEnergyHa:t.energyTolerance,scfDensity:t.densityTolerance,
    residualEnergyHa:a.energyResidual,residualDensity:a.densityResidual,energyHa:r.energy,nuclearHa:r.nuclearEnergy,
    occupancy:r.orbitals.map(o=>o.occupation),orbitalHa:r.orbitals.map(o=>o.energy),mo:r.orbitals.map(o=>o.coefficients),
    density:r.restart.matrices[0],...Object.fromEntries(['overlap','kinetic','attraction','core','eri'].map(k=>[k,[...r.integrals[k]]]))
  };
}
const script=String.raw`
import json,os,sys,tempfile
from pathlib import Path
for name in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[name]='1'
with tempfile.TemporaryDirectory(prefix='aether-check-') as tmp:
    # A fresh empty config takes priority over cwd/home overrides.
    config=Path(tmp)/'config.py'
    config.write_text('',encoding='utf-8')
    os.environ['PYSCF_CONFIG_FILE']=str(config)
    os.environ.pop('PYSCF_ARGPARSE',None)
    os.environ['PYSCF_TMPDIR']=tempfile.gettempdir()
    import numpy as np
    import pyscf
    from pyscf import gto,scf,lib
    lib.num_threads(1)
    d=float(sys.argv[1])
    m=gto.M(atom=[('H',(0.,0.,0.)),('H',(0.,0.,d))],basis='sto-3g',unit='Bohr',
            charge=0,spin=0,cart=False,symmetry=False,verbose=0,max_memory=256)
    f=scf.RHF(m)
    f.conv_tol=1e-12
    f.max_cycle=80
    f.diis=False
    f.init_guess='1e'
    f.direct_scf=False
    f.chkfile=None
    if type(f) is not scf.hf.RHF or f._eri is not None or f.mo_coeff is not None:
        raise RuntimeError('Expected fresh conventional RHF')
    if (m.charge,m.spin,m.nelectron,m.nao,m.nbas)!=(0,0,2,2,2) or m.has_ecp() or m.symmetry or m.cart or any(m.atom_charge(i)!=1 for i in range(2)):
        raise RuntimeError('Unexpected PySCF molecule')
    residual={}
    def criteria(env):
        residual['residualEnergyHa']=abs(float(env['e_tot']-env['last_hf_e']))
        residual['residualDensity']=float(np.abs(env['dm']-env['dm_last']).max())
        return residual['residualEnergyHa'] < 1e-12 and residual['residualDensity'] < 1e-11
    f.check_convergence=criteria
    total=f.kernel()
    si,se=f.stability(internal=True,external=True,return_status=True)[2:]
    shells=[]
    for k in range(2):
        a=m.bas_exp(k)
        if m.bas_nctr(k)!=1:
            raise RuntimeError('Unexpected contraction count')
        w=m.bas_ctr_coeff(k)[:,0]*(2*a/np.pi)**.75
        shells.append(dict(atom=int(m.bas_atom(k)),angular=int(m.bas_angular(k)),xyz=m.atom_coord(k).tolist(),
                           alpha=a.tolist(),weight=w.tolist()))
    def flat(x):
        return np.asarray(x).ravel().tolist()
    if f._eri is None or f.chkfile is not None or f.direct_scf or f.diis or f.init_guess!='1e':
        raise RuntimeError('Unexpected PySCF integral path')
    from pyscf import ao2mo
    data=dict(engine='PySCF',version=pyscf.__version__,numpy=np.__version__,python=sys.version.split()[0],
              basis=shells,libraryBasis=m._basis['H'],cacheHit=False,scfEnergyHa=f.conv_tol,scfDensity=1e-11,
              stability=dict(internal=bool(si),external=bool(se)),cycles=int(f.cycles),converged=bool(f.converged),
              energyHa=float(total),nuclearHa=float(m.energy_nuc()),occupancy=flat(f.mo_occ),mo=f.mo_coeff.T.tolist(),
              density=flat(f.make_rdm1()),orbitalHa=flat(f.mo_energy),overlap=flat(f.get_ovlp()),
              kinetic=flat(m.intor('int1e_kin')),attraction=flat(m.intor('int1e_nuc')),core=flat(f.get_hcore()),
              eri=flat(ao2mo.restore(1,f._eri,2)),**residual)
    print(json.dumps(data,allow_nan=False))
`;
function pyscf(python,d){
  check(typeof python==='string'&&python.length<2048&&!/[\x00-\x1f]/.test(python),'Provide the absolute path to a trusted PySCF Python');
  const win=process.platform==='win32',wsl=win&&python.startsWith('/');
  check(win&&!wsl?/^[a-z]:\\.+\\python\.exe$/i.test(python):/^\/(?:[^/]+\/)*python(?:3(?:\.\d+)?)?$/.test(python),'Use an absolute Python interpreter path');
  const args=['-I','-B','-X','utf8','-c',script,String(bond(d))];
  if(wsl)args.unshift('--exec',python);
  const command=wsl?path.join(process.env.SystemRoot,'System32','wsl.exe'):python;
  const out=spawnSync(command,args,{shell:false,stdio:['ignore','pipe','pipe'],timeout:90000,windowsHide:true,maxBuffer:131072,encoding:'utf8'});
  if(out.error||out.status!==0)throw Error('Isolated local PySCF failed. '+(out.error?.code||out.stderr.trim().split('\n').at(-1)?.slice(0,160)||'Check the installation.'));
  return {...JSON.parse(out.stdout),sourceSha256:hash(script)};
}
function weights(){
  let norm2=0;
  for(const [x,c] of primitives)for(const [y,d] of primitives)norm2+=c*d*(2*Math.sqrt(x*y)/(x+y))**1.5;
  return primitives.map(([a,c])=>c*(2*a/Math.PI)**.75/Math.sqrt(norm2));
}
function delta(a,b){
  check(Array.isArray(a)&&Array.isArray(b)&&a.length===b.length&&a.length>0&&a.every(Number.isFinite)&&b.every(Number.isFinite),'Missing or non-finite values');
  return Math.max(...a.map((x,i)=>Math.abs(x-b[i])));
}
function verify(r,d,engine){
  const code=engine==='Aether'?fs.readFileSync(require.resolve('../src/chem.js')):script;
  check(r.engine===engine&&typeof r.version==='string'&&r.version&&r.sourceSha256===hash(code)&&r.cacheHit===false&&r.converged===true,'Missing fresh '+engine+' evidence');
  check(Number.isSafeInteger(r.cycles)&&r.cycles>0&&r.cycles<=80&&r.scfEnergyHa===precision.scfEnergyHa&&r.scfDensity===precision.scfDensity&&
        Number.isFinite(r.residualEnergyHa)&&r.residualEnergyHa>=0&&r.residualEnergyHa<precision.scfEnergyHa&&
        Number.isFinite(r.residualDensity)&&r.residualDensity>=0&&r.residualDensity<precision.scfDensity,'SCF convergence criteria not satisfied');
  check(Number.isFinite(r.energyHa)&&Number.isFinite(r.nuclearHa)&&Math.abs(r.nuclearHa-1/d)<precision.coordinatesBohr,'Nuclear or total energy invalid');
  if(engine==='PySCF'){
    check(JSON.stringify(r.libraryBasis)===JSON.stringify([[0,...primitives]]),'Library primitive specification mismatch');
    check(r.stability?.internal===true&&r.stability?.external===true,'PySCF stability not established');
  }
  check(r.basis?.length===2&&delta(r.occupancy,[2,0])===0&&r.mo?.length===2,'Unexpected RHF state');
  for(let i=0;i<2;i++){
    const b=r.basis[i];
    check(b.atom===i&&b.angular===0&&delta(b.xyz,[0,0,d*i])<precision.coordinatesBohr,'Geometry or AO order mismatch');
    check(delta(b.alpha,primitives.map(x=>x[0]))===0&&delta(b.weight,weights())<precision.weight,'Normalized contraction mismatch');
    check(delta(r.mo[i],[0,0])<5,'Invalid orbital');
  }
  for(const [k,n] of Object.entries(matrixSizes))check(r[k]?.length===n&&r[k].every(Number.isFinite),'Invalid matrix '+k);
  const eri=(i,j,k,l)=>r.eri[i*8+j*4+k*2+l];
  // Recover the RHF Fock matrix and check both occupied and virtual orbitals.
  const fock=r.core.map((h,n)=>{
    const i=n>>1,j=n%2;
    check(Math.abs(h-r.kinetic[n]-r.attraction[n])<=precision.aoMatrix,'Core Hamiltonian mismatch');
    return h+r.density.reduce((sum,p,m)=>{
      const k=m>>1,l=m%2;
      return sum+p*(eri(i,j,k,l)-0.5*eri(i,k,j,l));
    },0);
  });
  for(const [m,orbital] of r.mo.entries())for(let i=0;i<2;i++){
    const residual=orbital.reduce((v,c,j)=>v+c*(fock[i*2+j]-r.orbitalHa[m]*r.overlap[i*2+j]),0);
    check(Math.abs(residual)<precision.aoMatrix,'SCF eigenstate residual exceeds tolerance');
  }
  // Direct two-electron determinant energy. For one alpha and one beta
  // electron the only surviving two-electron term is their Coulomb integral.
  const rot=x=>r.mo[0].map((v,i)=>Math.cos(x)*v+Math.sin(x)*r.mo[1][i]);
  const e=(x,y)=>{
    const a=rot(x),b=rot(y);
    let value=r.nuclearHa;
    for(let i=0;i<2;i++)for(let j=0;j<2;j++){
      value+=(a[i]*a[j]+b[i]*b[j])*r.core[2*i+j];
      for(let k=0;k<2;k++)for(let l=0;l<2;l++)value+=a[i]*a[j]*b[k]*b[l]*r.eri[i*8+j*4+k*2+l];
    }
    return value;
  };
  for(let i=0;i<2;i++)for(let j=0;j<2;j++){
    const ij=i*2+j;
    check(Math.abs(r.density[ij]-2*r.mo[0][i]*r.mo[0][j])<precision.density,'Occupied state mismatch');
    const inner=r.overlap.reduce((v,s,k)=>v+s*r.mo[i][k>>1]*r.mo[j][k%2],0);
    check(Math.abs(inner-Number(i===j))<precision.density,'MO normalization mismatch');
  }
  const e0=e(0,0),h=1e-3;
  check(Math.abs(e0-r.energyHa)<=precision.energyHa&&r.orbitalHa[0]<r.orbitalHa[1],'Determinant energy or orbital ordering failure');
  const curve=sign=>(e(h,sign*h)+e(-h,-sign*h)-2*e0)/(h*h);
  const curvature={equalRotation:curve(1),oppositeRotation:curve(-1)};
  check(Math.min(...Object.values(curvature))>precision.stabilityHa,'Real spin rotation instability');
  return curvature;
}
function compare(a,b,d){
  bond(d);
  const curvature=[verify(a,d,'Aether'),verify(b,d,'PySCF')];
  const deviations={};
  for(const k of Object.keys(matrixSizes)){
    deviations[k]=delta(a[k],b[k]);
    check(deviations[k]<=(precision[k]??precision.aoMatrix),'Cross-engine mismatch · '+k);
  }
  const deltaHa=Math.abs(a.energyHa-b.energyHa);
  check(deltaHa<=precision.energyHa,'Total energies disagree');
  const conditions={molecule:'H2',unit:'bohr',distance:d,atoms:[[1,0,0,0],[1,0,0,d]],charge:0,multiplicity:1,
    task:'sp',reference:'RHF',state:'ground',basis:'STO-3G',angular:0,primitives,normalizedSWeights:weights(),
    hamiltonian:'nonrelativistic',integrals:'conventional',grid:'none',ecp:'none',frozenCore:0,solvent:'none',
    dispersion:'none',symmetry:false,diis:false,guess:'core',maxCycles:80,restart:false,reuse:false};
  return {format:'aether.independent.v1',independent_verification:'agreement',cross_engine_pair:true,
    conditions,conditionsSha256:hash(JSON.stringify(conditions)),precision,deltaHa,deviations,curvature,rows:[a,b]};
}
function run({python=process.env.AETHER_PYSCF,distance=1.4}={}){
  const started=new Date().toISOString();
  const report=compare(conventional(distance),pyscf(python,distance),distance);
  return {...report,runId:crypto.randomUUID(),started,finished:new Date().toISOString()};
}
function parse(args){
  const p={};
  for(let i=0;i<args.length;i+=2){
    const key=new Map([['--python','python'],['--distance-bohr','distance']]).get(args[i]);
    check(key&&args[i+1]&&!Object.hasOwn(p,key),'Usage: node bridge/independent.cjs --python ABSOLUTE [--distance-bohr 1.4]');
    p[key]=key==='distance'?bond(Number(args[i+1])):args[i+1];
  }
  return p;
}
if(require.main===module){
  try{console.log(JSON.stringify(run(parse(process.argv.slice(2))),null,2))}
  catch(e){console.error(JSON.stringify({independent_verification:'unverified',error:e.message}));process.exitCode=1}
}
// Only run() launches the engines and issues a new report. Numerical auditing
// of a supplied result pair is intentionally not an execution certificate.
function audit(a,b,d){const {deviations,curvature,deltaHa}=compare(a,b,d);return {deviations,curvature,deltaHa}}
module.exports={run,audit,parse};
