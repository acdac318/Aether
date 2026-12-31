'use strict';
const test=require('node:test'),assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
for(const name of ['formats','pyscf-options','migrate'])require('../src/'+name+'.js');
const geometry='* xyz 0 1\nH -0.37 0 0\nH 0.37 0 0\n*\n';
const input=(route,blocks='',xyz=geometry)=>'! '+route+'\n'+blocks+'\n'+xyz;
const map=(...args)=>Migration.map(input(...args),'C:\\folder\\H2.inp');
const checkBlocked=m=>{assert.equal(m.blocked,true);assert.equal(m.spec,null);assert.ok(m.features.some(f=>f.status==='blocked'))};
test('ORCA single point normalizes just the job schema',()=>{
  const m=map('RHF STO-3G SP # ignore D3BJ');
  assert.equal(m.blocked,false);assert.equal(m.spec.task,'sp');assert.equal(m.spec.basis,'sto-3g');
  assert.equal(m.spec.name,'H2');assert.equal(m.spec.method,'rhf');assert.equal(m.spec.engine,'pyscf');
  assert.equal(Object.hasOwn(m.spec.pyscf,'guess'),false);
  assert.deepEqual({guess:'minao',...m.spec.pyscf},PySCFOptions.defaults);
  assert.equal(m.spec.atoms[0].x,-0.37);assert(!JSON.stringify(m).includes('folder'));
  assert(!('autoRetry' in m.spec));assert(m.features.every(f=>f.status==='mapped'));
});
test('multi-line routes, blocks, tolerance and per-process memory',()=>{
  const m=map('PBE0 def2-TZVP\n! TightSCF Opt Freq','%pal\nnprocs 3\nend\n%maxcore 1024\n%scf MaxIter 170 end\n%geom MaxIter 90 end');
  assert.equal(m.blocked,false);assert.equal(m.spec.method,'pbe0');assert.equal(m.spec.task,'optfreq');
  assert.equal(m.spec.memoryMB,3072);assert.equal(m.spec.cores,3);
  assert.equal(m.spec.pyscf.maxCycle,170);assert.equal(m.spec.pyscf.optSteps,90);
  assert.equal(m.spec.pyscf.convTol,1e-8);assert.ok(m.warnings.length>=4);
  assert.equal(map('RHF STO-3G PAL2','%scf TolE 2D-9 end').spec.pyscf.convTol,2e-9);
  assert.equal(map('HF STO-3G SCFCONV9').spec.pyscf.convTol,1e-9);
});
test('Bohr conversion, high-spin reference, excited states, correlation',()=>{
  const radical=map('HF STO-3G','','* xyz 0 2\nH 0 0 0\n*');
  assert.equal(radical.spec.method,'uhf');
  assert.equal(map('UHF 6-31G').spec.method,'uhf');
  const c=map('B3LYP/G def2-SVP','','%coords\nCTyp xyz\nCharge 0 Mult 1\nUnits Bohrs\ncoords\nH 0 0 0\nH 1 0 0\nend\nend');
  assert.equal(c.spec.atoms[1].x,0.529177210544);assert.equal(c.spec.method,'b3lyp');
  for(const [k,v] of [['true','tda'],['false','tddft']]){
    const r=map('RKS CAM-B3LYP cc-pVDZ','%tddft nroots 2 TDA '+k+' end');
    assert.equal(r.spec.task,v);assert.equal(r.spec.pyscf.roots,2);
  }
  const heaviest='* xyz 0 1\nO 0 0 0\nH 1 0 0\nH 0 1 0\n*';
  assert.equal(map('MP2 cc-pVTZ','',heaviest).spec.pyscf.frozen,1);
  assert.equal(map('CCSD(T) NoFrozenCore cc-pVTZ','',heaviest).spec.pyscf.frozen,0);
});
test('ORCA 6.1 Table 2.69 core electron count to frozen orbitals, per-element boundaries',()=>{
  const pair=el=>'* xyz 0 1\n'+el+' 0 0 0\n'+el+' 0 0 2\n*';
  for(const [el,n] of Object.entries({H:0,He:0,Li:0,Be:0,B:1,C:1,N:1,O:1,F:1,Ne:1,Na:1,Mg:1,Al:5,Si:5,P:5,S:5,Cl:5,Ar:5})){
    const r=map('CCSD def2-SVP FrozenCore','',pair(el));
    assert.equal(r.spec.pyscf.frozen,n*2,el);
    assert.ok(r.features.some(f=>f.status==='review'&&f.target==='frozen = '+n*2));
  }
  const args=['MP2 def2-SVP','%method FrozenCore FC_ELECTRONS end',pair('C')];
  const r=map(...args);
  assert.equal(r.spec.pyscf.frozen,2);
  assert.equal(map('MP2 cc-pVDZ','%method FrozenCore FC_NONE end',pair('O')).spec.pyscf.frozen,0);
  checkBlocked(map('MP2 cc-pVDZ FrozenCore NoFrozenCore'));
  checkBlocked(map('MP2 cc-pVDZ','%method FrozenCore FC_EWIN end'));
  checkBlocked(map('MP2 cc-pVDZ','%method NewNCore O 4 end end'));
  checkBlocked(map('MP2 cc-pVDZ','','* xyz 4 1\nC 0 0 0\n*'));
  const ref={compatible:true,warnings:[],energy:-75,optimized:false};
  const candidate={...r.spec,method:'PySCF 2 · MP2 / def2-svp · SP · frozen=2',energy:-75.5,energyUnit:'Ha',converged:true,frozen:2};
  assert.equal(Migration.compareResult(r,ref,candidate).deltaHa,-.5);
  assert.equal(Migration.compareResult(r,ref,{...candidate,frozen:1}).deltaHa,null);
  assert.equal(Migration.compareResult(r,ref,{...candidate,frozen:undefined}).deltaHa,null);
});
test('rejects unknown syntax, conflicting and out-of-range controls, unsupported science',()=>{
  for(const s of ['PBE0 def2-SVP def2/J RIJCOSX','PBE0 def2-SVP CPCM(Water)','PBE0 def2-SVP D3BJ',
    'B3LYP def2-SVP DefGrid2','RHF STO-3G !oops','HF','STO-3G','RHF MP2 STO-3G Opt Freq',
    'RHF STO-3G cc-pVDZ','RHF UHF STO-3G','DLPNO-CCSD(T) cc-pVDZ','RHF STO-3G PAL0',
    'RHF STO-3G SP Freq','RHF STO-3G OptTS','RHF STO-3G TightSCF VeryTightSCF'])checkBlocked(map(s));
  for(const block of ['%pal nprocs -1 end','%scf MaxIter 10001 end','%scf MaxIter 90','%scf TolE 1e-18 end',
    '%maxcore 120','%tddft NRoots 161 TDA true end','%tddft NRoots 2 end','%geom Constraints { B 0 1 C } end end',
    '%basis NewGTO H "other" end end','%moinp "outside.gbw"','%scf MaxIter xx end','%scf __proto__ ctor end'])
    checkBlocked(map('RHF STO-3G',block));
  checkBlocked(map('RHF STO-3G','',geometry+'$new_job\n'+input('RHF STO-3G')));
  checkBlocked(map('RHF STO-3G','',geometry+geometry));
  checkBlocked(map('RHF STO-3G','',geometry.replace('H -','H(1) -')));
  checkBlocked(map('RHF STO-3G','',geometry.replace('xyz 0 1','xyz 0 2')));
  assert.throws(()=>Migration.map('! HF STO-3G\n* xyzfile 0 1 other.xyz'));
  assert.throws(()=>Migration.map('x'.repeat(1048577)));
});
function output(src){
  return 'INPUT FILE\n'+src.trim().split('\n').map((l,i)=>'| '+(i+1)+'> '+l).join('\n')+
    '\nCARTESIAN COORDINATES (ANGSTROEM)\n-----------\nH -0.37 0 0\nH 0.37 0 0\n\n'+
    'Total Charge           Charge  ....  0\nMultiplicity           Mult    ....  1\n'+
    'FINAL SINGLE POINT ENERGY    -1.11\nORCA TERMINATED NORMALLY\n';
}
test('reference comparison requires complete and compatible input echo',()=>{
  const src=input('RHF STO-3G'),log=output(src),m=Migration.map(src);
  const r=Migration.compare(m,log,-1.12);
  assert.equal(r.compatible,true);assert.ok(Math.abs(r.deltaHa+.01)<1e-10);
  for(const bad of [log.replace('RHF','PBE0'),log.replace('TERMINATED','FAILED'),
    log.replace('H -0.37','H -0.47'),log+log,log.replace(/\|.*/g,'')]){
    const result=Migration.compare(m,bad,-1.12);assert.equal(result.compatible,false);assert.equal(result.deltaHa,null);
  }
  assert.equal(Migration.compare(m,log,{energy:-1,converged:false,energyUnit:'Ha',atoms:m.spec.atoms}).deltaHa,null);
  assert.throws(()=>Migration.compare(map('bad'),log));
});
for(const [name,energy] of [['h2',-1.116759307204],['vibration',-1.117505885115]]){
  const base=path.join(__dirname,'../work/reference/',name);
  test('ORCA 6.1 actual output · '+name,{skip:!fs.existsSync(base+'.out')||!fs.existsSync(base+'.inp')},()=>{
    const m=Migration.map(fs.readFileSync(base+'.inp','utf8')),r=Migration.compare(m,fs.readFileSync(base+'.out','utf8'),energy);
    assert.equal(r.compatible,true);assert.equal(r.deltaHa,0);assert.equal(r.optimized,name==='vibration');
  });
}
