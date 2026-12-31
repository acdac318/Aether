'use strict';
const {test}=require('node:test');
const assert=require('node:assert/strict');
const parser=require('../src/orca-native.js');
const {review,compare,parseEngrad,parseXYZ}=require('../bridge/orca-results.cjs');
const api=require('../bridge/orca-native.cjs');
const {verifyBasis}=require('../bridge/orca-basis.cjs');
const make=(task='EnGrad',blocks='')=>{
  const d=parser.parse('! RHF STO-3G VeryTightSCF '+task+'\n%maxcore 300\n'+blocks+'\n* xyz 0 1\nH 0 0 0\nH 0 0 .529177210903\n*\n');
  assert.equal(d.safe,true,d.issues.join());
  return d;
};
const engrad='# test\n2\n-1.1D0\n0\n0\n.02\n0\n0\n-.02\n1 0 0 0\n1 0 0 1\n';
const log=(d,extra='')=>d.source.split('\n').map((s,i)=>'| '+i+'> '+s).join('\n')+
 '\nProgram Version 6.1.1\nNumber of basis functions ... 2\nTotal Charge Charge ... 0\nMultiplicity Mult ... 1\n'+
 'Number of Electrons NEL ... 2\n*** SCF CONVERGED AFTER 5 CYCLES ***\n'+
 'CARTESIAN GRADIENT\n----\n0 H : 0 0 .02\n1 H : 0 0 -.02\nFINAL SINGLE POINT ENERGY -1.1\n'+extra+
 '\n****ORCA TERMINATED NORMALLY****\nTOTAL RUN TIME: 0 days 0 hours 0 minutes 4 seconds 999 msec\n';
test('fixed geometry compares output, engrad and literal deck. Both ORCA index conventions work',()=>{
  const d=make(), a=review(d,log(d),{engrad});
  const win=parser.parse(d.source.replace(/\n/g,'\r\n'));
  const winLog=log(d).replace(/\n/g,'\r\r\n');
  const crlf=review(win,winLog,{engrad});
  assert.ok(crlf.inputMatched && crlf.verified);
  assert.notEqual(crlf.inputSHA256,a.inputSHA256);
  assert.deepEqual(a.rejected,[]);
  assert.equal(a.seconds.elapsed,4.999);
  assert.equal(a.coordinateDeltaA,0);
  assert.equal(a.targetStateVerified,null);
  const b=review(d,log(d).replace('1 H :','2 H :').replace('0 H :','1 H :'),{engrad});
  assert.equal(compare(a,b).numericalAgreement,true);
  assert.equal(compare(a,{...b,version:'7.0.0'}).numericalAgreement,false);
  assert.equal(compare(a,{...b,inputSHA256:'x'}).numericalAgreement,false);
  assert.equal(compare(a,{...b,energy:b.energy+1.1e-6}).numericalAgreement,false);
  assert.equal(review(d,log(d).replace('0 H :','2 H :'),{engrad}).verified,false);
  for(const [p,q,why] of [['0 0 1\n','0 0 1.000001\n','fixed-geometry'],['-.02','-.021','engrad-gradient'],['-1.1D0','-1.09D0','engrad-energy']]){
    assert.ok(review(d,log(d),{engrad:engrad.replace(p,q)}).rejected.includes(why));
  }
  assert.throws(()=>parseEngrad(engrad.replace('.02','NaN')));
  assert.throws(()=>parseXYZ('2\nframe\nH 0 0 0'));
});
test('termination alone does not validate the wavefunction or the geometry',()=>{
  const d=make(), text=log(d);
  for(const bad of ['SCF NOT CONVERGED','SCF DID NOT CONVERGE','SCF FAILED','SCF CONVERGENCE NOT ACHIEVED','ORCA finished by error termination in LEANSCF'])
    assert.equal(review(d,log(d,bad),{engrad}).verified,false,bad);
  for(const bad of [text.replace('STO-3G','6-31G'),text.replace('NEL ... 2','NEL ... 3'),text+'pending',text.replace('CONVERGED','FAILED')])
    assert.equal(review(d,bad,{engrad}).verified,false);
  const opt=make('TightOpt Freq','%geom maxiter 36 end');
  const freq='VIBRATIONAL FREQUENCIES\n'+Array.from({length:6},(_,i)=>i+': '+(i===5?-45:0)+' cm**-1\n').join('');
  const end='THE OPTIMIZATION HAS CONVERGED\n';
  const r=review(opt,log(opt,freq+'GEOMETRY OPTIMIZATION CYCLE 36\nThe optimization did not converge but reached the maximum'),{engrad,xyz:'2\ntrial\nH 0 0 0\nH 0 0 0.9'});
  assert.ok(r.terminated && r.scf && r.optLimit && !r.optimized && !r.verified);
  assert.ok(r.nextDeltaA>.3);
  assert.equal(api.summarize(r).finalNegativeModes,null);
  assert.equal(review(opt,log(opt,freq+end)).verified,false);
  assert.equal(review(opt,log(opt,end+freq.slice(0,-16))).verified,false);
  assert.equal(api.summarize(review(opt,log(opt,end+freq))).finalNegativeModes,1);
});
test('stability requires a verdict and the requested scope and never proves state identity',()=>{
  const d=make('EnGrad','%scf STABPerform true STABNRoots 3 end');
  const legacy='The eigenvalues of the stability matrix\nE(0) = .14 Eh\nE(1) = .19 Eh\nE(2) = .30 Eh\nThe stability analysis shows that the wavefunction is stable';
  const modern='WAVEFUNCTION STABILITY ANALYSIS (RHF/UHF)\nNumber of roots to be determined ... 3\nCONVERGENCE OF RESIDUAL NORM REACHED\nDAVIDSON DONE\nThe lowest eigenvalue of the stability matrix of 1.4e-01 indicates that the wavefunction is stable';
  for(const output of [legacy,modern]){
    const r=review(d,log(d,output),{engrad});
    assert.ok(r.verified);
    assert.equal(r.targetStateVerified,null);
    assert.equal(review(d,log(d,output.replace(' is stable',' is unstable')),{engrad}).verified,false);
    assert.equal(review(d,log(d,output.replace('E(2) = .30 Eh','').replace('... 3','... 1')),{engrad}).verified,false);
  }
  assert.equal(review(d,log(d,modern.replace('DAVIDSON DONE','')),{engrad}).verified,false);
});
test('MORead must be observed and its checked seed must match the comparator',()=>{
  const d=make('EnGrad MORead','%moinp "seed.gbw"');
  const out=log(d,'INITIAL GUESS: MOREAD\nGuess MOs are being read from file: seed.gbw\nINITIAL GUESS DONE');
  const seed=c=>({engrad,verified:{'seed.gbw':c.repeat(64)}});
  assert.equal(review(d,out,{engrad}).verified,false);
  assert.equal(review(d,out.replace('MOREAD','PMODEL'),seed('a')).verified,false);
  const r=review(d,out,seed('a'));
  assert.ok(r.verified);
  assert.equal(compare(r,review(d,out,seed('b'))).numericalAgreement,false);
});
test('PrintBasis normalization is computed from input Gaussian overlap without fitting',()=>{
  const d=make('EnGrad PrintBasis','%basis NewGTO H S 2 1 1.25 .45 2 .32 .12 end end');
  const check=c=>verifyBasis(d,{H:[{type:'S',primitives:[[1,1.25,.8285138151],[2,.32,c]]}]},{basisCount:2});
  assert.ok(check(.2209370174).verified);
  assert.equal(check(.2209370174).normalizedShells,1);
  assert.ok(!check(.2209370176).verified);
});
test('execution requires explicit operator authorization',()=>{
  assert.throws(()=>api.run('test.inp'),/confirmation/);
});
test('offline seed audit checks the adjacent bytes before accepting a read marker',t=>{
  const fs=require('node:fs'),path=require('node:path'),os=require('node:os');
  const dir=fs.mkdtempSync(path.join(os.tmpdir(),'aether-orca-marker-'));
  const file=x=>path.join(dir,x);
  t.after(()=>{
    for(const name of ['trial.inp','trial.out','trial.engrad','seed.gbw']){
      if(fs.existsSync(file(name)))fs.unlinkSync(file(name));
    }
    fs.rmdirSync(dir);
  });
  const d=make('EnGrad MORead','%moinp "seed.gbw"');
  const out=log(d,'INITIAL GUESS: MOREAD\nGuess MOs are being read from file: seed.gbw\nINITIAL GUESS DONE');
  for(const [name,str] of Object.entries({'trial.inp':d.source,'trial.out':out,'trial.engrad':engrad,'seed.gbw':'synthetic-bytes'}))
    fs.writeFileSync(file(name),str,{flag:'wx'});
  const hashes={'seed.gbw':api.digest(file('seed.gbw'))};
  assert.equal(api.reviewPinned(file('trial.inp'),{}).verified,false);
  assert.equal(api.reviewPinned(file('trial.inp'),hashes).verified,true);
  fs.appendFileSync(file('seed.gbw'),'changed');
  assert.throws(()=>api.reviewPinned(file('trial.inp'),hashes),/changed sidecar/);
});
