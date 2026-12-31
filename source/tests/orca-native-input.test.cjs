'use strict';
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs'),path=require('node:path');
const native=require('../src/orca-native.js');
const {verifyBasis}=require('../bridge/orca-basis.cjs');
for(const name of ['formats','pyscf-options','migrate','orca-lab'])require('../src/'+name+'.js');
const geom='* xyz 0 1\nH -0.37 0 0\nH +0.37 0 0\n*\n';
const deck=(route,blocks='',xyz=geom)=>'! '+route+'\n'+blocks+'\n'+xyz;
const dft='RKS PBE0 ma-def2-TZVP def2/J RIJCOSX D3BJ DefGrid3 VeryTightSCF TRAH';
const stability='%scf MaxIter 180 ConvCheckMode 0 TolE 1D-10 TolG 1e-8\n'+
  ' STABPerform true STABRestartUHFifUnstable false STABNRoots 3 STABMaxIter 60 end';
const geometry='%geom Calc_Hess true\n Recalc_Hess 12 MaxStep 0.08 Trust 0.04 MaxIter 36 end';
const smd='%cpcm SMD true SMDsolvent "water" thresh_h 40 thresh_noth 40 end';
const method='%method Method DFT Functional hyb_gga_xc_bhandh end';
const custom='%basis NewGTO Li "def2-TZVPD" end\nNewGTO H\nS 2\n1 1.25 .45\n2 0.32 -.12\n'+
 'S 1\n1 .0032 1.0\nP 1\n1 .04 1\nend\nend';
function roundTrip(text){
  const parsed=OrcaLab.parseNative(text);
  assert.equal(parsed.safe,true,parsed.issues.join(' '));
  const generated=native.write(parsed);
  assert.equal(generated,text);
  assert.deepEqual(Migration.inspectNative(generated),parsed);
  return parsed;
}
test('Native is an explicit route, with an independent PySCF migration decision',()=>{
  for(const route of ['RHF STO-3G VeryTightSCF EnGrad','PBE0 def2-SVP VeryTightSCF EnGrad']){
    const s=deck(route,'%maxcore 300').replace(/\n/g,'\r\n');
    const r=roundTrip(s);
    assert.deepEqual([r.cores,r.maxcore,r.task,r.electrons],[1,300,'engrad',2]);
    const m=Migration.map(s);
    assert.equal(m.blocked,true);assert.equal(m.spec,null);
    assert.equal(m.nativeCandidate.engine,'orca-native');
    assert.ok(!Object.hasOwn(m.nativeCandidate,'source'));
    r.cores=4;assert.throws(()=>native.write(r));
  }
});
test('SMD geometry and SCF markers survive lossless save; CPCM stays distinct',()=>{
  const raw=deck(dft+' TightOpt Freq',['%pal nprocs 4 end','%maxcore 768',stability,geometry,smd].join('\n'));
  const a=roundTrip(raw);
  assert.deepEqual([a.task,a.cores,a.memoryMB,a.solvation,a.solvent],['optfreq',4,3072,'SMD','water']);
  assert.equal(a.blocks.scf.stabrestartuhfifunstable,false);
  assert.equal(a.blocks.scf.tole,1e-10);
  assert.equal(a.blocks.scf.tolg,1e-8);
  assert.equal(a.blocks.scf.stabnroots,3);
  assert.equal(a.blocks.scf.stabperform,true);
  assert.deepEqual(a.blocks.geom,{calc_hess:true,recalc_hess:12,maxstep:.08,trust:.04,maxiter:36});
  const b=roundTrip(deck('CPCM(water) '+dft+' EnGrad','%cpcm thresh_h 40 thresh_noth 40 end'));
  assert.equal(b.solvation,'CPCM');
  assert.deepEqual(b.blocks.cpcm,{thresh_h:40,thresh_noth:40});
  assert.equal(Migration.map(raw).spec,null);
});
test('Per-element, explicit contractions, atom overrides, auxiliary basis and open-shell seeds',()=>{
  const basis=custom.replace('%basis','%basis NewAuxJGTO Li "def2/J" end');
  const xyz='* xyz 0 2\nLi 0 0 0\nH 1 1 0\nH 0 1 1 NewGTO "def2-SVP" end\n*\n';
  for(const guess of ['MORead','PModel']){
    const moread=guess==='MORead';
    const raw=deck('UKS 6-31+G* NoRI EnGrad PrintBasis NoAutoStart '+guess,
      [method,stability.replace('false','true'),basis,moread?'%moinp "start.gbw"':''].join('\n'),xyz);
    const a=roundTrip(raw);
    assert.deepEqual(a.files,moread?[{name:'start.gbw',kind:'gbw'}]:[]);
    assert.equal(a.blocks.scf.stabrestartuhfifunstable,true);
    assert.equal(a.method,'hyb_gga_xc_bhandh');
    assert.equal(a.guess,guess);
    assert.equal(a.electrons,5);
    const [li,h,other]=a.basis.assignments;
    assert.equal(li.orbital.name,'def2-TZVPD');
    assert.equal(li.jfit.name,'def2/J');
    assert.deepEqual(h.orbital.shells.map(s=>s.angular),['S','S','P']);
    assert.deepEqual(h.orbital.shells[0].primitives[1],{exponent:.32,coefficient:-.12});
    assert.equal(other.orbital.name,'def2-SVP');
  }
});
test('Explicit Hessian, constraints and IRC options preserve order',()=>{
  const doc=roundTrip(deck('RHF STO-3G OptTS Freq',
    '%geom InHess Read InHessName "start.hess" Constraints { B 0 1 0.74 C } end end'));
  assert.deepEqual(doc.files,[{kind:'hess',name:'start.hess'}]);
  assert.deepEqual(doc.blocks.geom.constraints,[{kind:'B',ids:[0,1],target:.74}]);
  assert.equal(doc.task,'opttsfreq');
  assert.equal(roundTrip(deck('RHF STO-3G IRC','%irc Direction both MaxIter 20 end')).task,'irc');
});
test('PrintBasis compares explicit contractions at printed precision and checks spherical counts',()=>{
  const d=roundTrip(deck('RHF STO-3G PrintBasis','%basis NewGTO H S 1 1 .123456789012 1.0 D 1 1 .4 .9 end end'));
  const printed={H:[{type:'S',primitives:[[1,.123456789,1]]},{type:'D',primitives:[[1,.4,.9]]}]};
  const v=verifyBasis(d,printed,{basisCount:12,dropped:0});
  assert.deepEqual([v.verified,v.sphericalCount,v.cartesianCount,v.explicitAssignments,v.explicitPrimitives],[true,12,14,2,2]);
  assert.equal(v.normalizationVerified,null);
  assert.equal(verifyBasis(d,{}).verified,null);
  assert.equal(verifyBasis(roundTrip(deck('RHF STO-3G PrintBasis')),printed).verified,null);
  assert.equal(verifyBasis(d,printed,{basisCount:14}).verified,false);
  assert.equal(verifyBasis(d,printed,{dropped:1}).verified,false);
  assert.equal(verifyBasis(d,{H:printed.H.slice(1)}).verified,false);
  printed.H[0].primitives[0][1]=.1234567891;
  printed.H[1].primitives[0][2]=-.9;
  assert.deepEqual(verifyBasis(d,printed).issues,['exponent','contraction-coefficient']);
});
test('Migration UI saves reviewed native bytes and disables stale saves or transfers',()=>{
  const vm=require('node:vm'),nodes=new Map(),downloads=[];
  const node=id=>{
    if(!nodes.has(id))nodes.set(id,{
      style:{},isConnected:true,replaceChildren(){this.preview=null},prepend(el){this.preview=el},
      get value(){return this.v},set value(v){this.v=String(v).replace(/\r\n?/g,'\n')}
    });
    return nodes.get(id);
  };
  const env={document:{getElementById:node,createElement:()=>({})},Migration,OrcaNative:native,
    actions:{},show(){},bar:x=>x,field:()=>'',esc:v=>String(v),download:(...x)=>downloads.push(x),interfaceLanguage:'ja'};
  vm.runInNewContext(fs.readFileSync(path.resolve(__dirname,'../src/migrate-ui.js'),'utf8'),env);
  const src=deck('RHF STO-3G EnGrad','%maxcore 300').replace(/\n/g,'\r\n');
  env.openMigration(src,'original.inp');
  assert.match(node('migrationReport').preview.innerHTML,/ORCA Native/);
  assert.equal(node('migrationTransfer').disabled,true);
  node('migrationNativeSave').onclick();
  assert.equal(downloads[0][1],src);
  node('migrationInput').value+='invalid';
  node('migrationInput').oninput();
  node('migrationNativeSave').onclick();
  assert.equal(downloads.length,1);
  assert.equal(node('migrationReport').preview,null);
});
test('Native rejects hidden commands, unsupported directives, bad dimensions and path aliases',()=>{
  const basic=s=>deck('RHF STO-3G',s);
  const bad=['%base "other"','%scf tole 1D-999 end','%pal nprocs 3 nodes "x" end',
    '%pal nprocs 1 end\n%pal nprocs 2 end','%scf stabperform maybe end','%geom calc_hess true end',
    '%scf MaxIter 10 MaxIter 20 end','%scf MaxIter 20','%scf constructor true end','%__proto__ x end',
    '%moinp "hidden.gbw"','%basis NewGTO H "not-a-basis" end end',
    '%basis NewGTO H S 2 1 .3 1 end end','%basis NewGTO H S 1 1 -1 1 end end',
    '%basis NewGTO H S 1 2 .2 .9 end end','%method Method DFT end','%cpcm smd true end',
    '$new_job\n! HF STO-3G','%compound\nrun_job\nend','%scf MaxIter 10 end # # %base "x"'
  ].map(basic);
  for(const file of ['../a.gbw','C:\\foo.gbw','/tmp/a.gbw','bad.gbw.exe','NUL.gbw','con.GBW','a:stream.gbw','a.gbw;rm','x.gbw\n$next']){
    bad.push(deck('RHF STO-3G MORead','%moinp "'+file+'"'));
  }
  for(const raw of [...bad,deck('RHF STO-3G MORead'),deck('RHF STO-3G PModel MORead'),
    deck('RHF STO-3G CPCM(water)',smd),deck('RHF STO-3G EnGrad Opt'),deck('RHF STO-3G Unknown'),
    deck('RHF STO-3G','','* xyzfile 0 1 outside.xyz'),basic('')+geom,basic('').replace('xyz 0 1','xyz 0 2')]){
    const result=native.parse(raw);
    assert.equal(result.safe,false,raw);
    assert.equal(result.source,null);
    assert.throws(()=>native.write(result));
  }
});
