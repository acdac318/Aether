// Finite excited manifold, conditional on a single absorbed photon.
// Runs in the browser worker and the Python research adapter (Node).
;(()=>{
'use strict';
const hbar=.6582119569,hc=1239.841984332,kB=8.617333262145e-5;
const check=(x,msg)=>{if(!x)throw Error(msg)};
const number=(x,name,lo=0,hi=Infinity)=>{check(Number.isFinite(x)&&x>=lo&&x<=hi,'Check '+name);return x};
const sum=xs=>xs.reduce((a,b)=>a+b,0);
const vector=(v,n,key,lo=0,hi=Infinity)=>{
  check(Array.isArray(v)&&v.length===n,'Check '+key+' length');
  return v.map(t=>number(t,key,lo,hi));
};
function formula(s){
  const count={};
  if(Array.isArray(s)){
    for(const a of s){
      check(a&&/^[A-Z][a-z]?$/.test(a.el)&&[a.x,a.y,a.z].every(Number.isFinite),'Check atom coordinates');
      count[a.el]=(count[a.el]||0)+1;
    }
  }else{
    check(typeof s==='string'&&/^(?:[A-Z][a-z]?(?:[1-9]\d*)?)+$/.test(s),'Use simple molecular formulas');
    for(const [,el,n]of s.matchAll(/([A-Z][a-z]?)(\d*)/g))count[el]=(count[el]||0)+Number(n||1);
  }
  check(Object.values(count).every(Number.isSafeInteger),'Check atom counts');
  return count;
}
function validate(job){
  const {sample:s,light:l,model:m,instrument:i}=job;
  check(job.kind==='quantumObservation'&&(job.engine??'reduced')==='reduced'&&s&&m&&l&&i,'Expected quantumObservation');
  check(['gas','liquid','solid'].includes(s.phase),'Check phase');
  number(s.temperature,'temperature (K)',1e-8);
  number(s.moleFraction??1,'moleFraction',0,1);
  if(s.concentrationM!=null)number(s.concentrationM,'concentrationM');
  else {check(s.phase==='gas','Specify concentrationM');number(s.pressurePa,'pressurePa')}
  check(typeof m.source==='string'&&m.source.trim(),'Supply the source of the model');
  const atoms=formula(s.atoms||s.formula);
  if(s.formula&&s.atoms){
    const expected=formula(s.formula);
    check(Object.keys(expected).length===Object.keys(atoms).length&&Object.keys(atoms).every(k=>atoms[k]===expected[k]),'Formula and coordinates disagree');
  }
  check(Object.keys(atoms).length&&Number.isInteger(s.charge??0),'Check sample');
  check(Array.isArray(l.wavelengthsNm)&&l.wavelengthsNm.length,'Enter wavelengths');
  for(const w of l.wavelengthsNm)number(w,'wavelength (nm)',1e-5);
  for(const k of ['bandwidthEV','photonFlux','durationS'])number(l[k]??0,k);
  if(l.polarization){
    vector(l.polarization,3,'polarization',-1,1);
    check(Math.abs(Math.hypot(...l.polarization)-1)<1e-8,'Normalize polarization');
  }
  const n=m.states?.length;
  check(n&&Array.isArray(m.states)&&Array.isArray(m.channels)&&m.channels.length,'Supply excited states and competing channels');
  check(new Set(l.wavelengthsNm).size===l.wavelengthsNm.length,'Enter each wavelength once');
  for(const t of m.states){
    number(t.energyEV,'energyEV',1e-9);number(t.sigmaEV,'sigmaEV',1e-9);
    number(t.strength,'relative absorption');number(t.lowerEV??0,'lowerEV');
    number(t.degeneracy??1,'degeneracy',1);
    if(t.dipole)vector(t.dipole,3,'dipole',-Infinity);
  }
  for(const [a,b,v]of m.couplings||[]){
    check(Number.isInteger(a)&&Number.isInteger(b)&&a>=0&&a<b&&b<n,'Couplings require two ordered state indices');
    number(v,'coupling eV',-Infinity);
  }
  const names=new Set();
  for(const c of m.channels){
    check(typeof c.name==='string'&&c.name.trim()&&!names.has(c.name),'Unique channel names required');names.add(c.name);
    number(c.thresholdEV,'thresholdEV');vector(c.rates,n,'rates (fs⁻¹)');
    check(Array.isArray(c.products)&&c.products.length,'Provide all products, including the parent after relaxation');
    const balance={};let q=0;
    for(const p of c.products){
      const f=typeof p==='string'?p:p.formula;
      const charge=typeof p==='string'?0:p.charge??0;
      check(Number.isInteger(charge),'Check product charge');q+=charge;
      for(const [el,k] of Object.entries(formula(f)))balance[el]=(balance[el]||0)+k;
    }
    check(Object.keys(balance).length===Object.keys(atoms).length&&Object.keys(atoms).every(el=>balance[el]===atoms[el])&&q===(s.charge??0),'Atom or charge imbalance in '+c.name);
    if(c.relaxation!=null)check(typeof c.relaxation==='boolean','Set relaxation to true or false');
    if(c.quenchPerM)vector(c.quenchPerM,n,'quench rate');
  }
  check(typeof job.observe==='string'&&job.observe.length,'Choose product formula');
  check(m.channels.some(c=>multiplicity(c,job.observe)>0),'No channel produces '+job.observe);
  number(m.dtFs,'dtFs',1e-8);number(m.endFs,'endFs',m.dtFs);
  number(i.efficiency,'efficiency',0,1);
  for(const key of ['background','pathCm','areaCm2','resolutionFs'])number(i[key]??0,key);
  if(i.saturation!=null)number(i.saturation,'saturation',1e-9);
  if(i.sensitivity)validateCurve(i.sensitivity,'detector',1);
  if(m.crossSectionCm2)validateCurve(m.crossSectionCm2,'cross section',Infinity);
}
function validateCurve(curve,name,hi){
  check(Array.isArray(curve)&&curve.length>=2,name+' requires a wavelength table');
  let last=0;
  for(const [x,y] of curve){
    check(Number.isFinite(x)&&x>last,'Sort '+name+' by wavelength');last=x;number(y,name,0,hi);
  }
}
function interpolate(curve,x){
  check(x>=curve[0][0]&&x<=curve.at(-1)[0],'Outside source table at '+x+' nm');
  const i=curve.findIndex(([u])=>x<=u);
  if(!i)return curve[0][1];
  const [a,y]=curve[i-1],[b,z]=curve[i];return y+(z-y)*(x-a)/(b-a);
}
function multiplicity(c,target){return c.products.filter(p=>(typeof p==='string'?p:p.formula)===target).length}
function initial(model,l,s,energy){
  // Incoherent preparation. Thermal factors refer to the populated lower
  // levels. A supplied linewidth and laser bandwidth are Gaussian sigmas.
  const log=model.states.map(t=>{
    let weight=t.strength*(t.degeneracy??1);
    if(l.polarization&&t.dipole){
      const norm=Math.hypot(...t.dipole);
      weight*=norm?3*(sum(t.dipole.map((v,k)=>v*l.polarization[k]))/norm)**2:0;
    }
    const width=Math.hypot(t.sigmaEV,l.bandwidthEV||0);
    return Math.log(weight*t.sigmaEV/width)-(t.lowerEV||0)/(kB*s.temperature)-.5*((t.energyEV-energy)/width)**2;
  });
  const a=Math.max(...log);check(Number.isFinite(a)&&a>-700,'No resolved absorption at this wavelength');
  const p=log.map(x=>Math.exp(x-a)),norm=sum(p);
  return p.map(x=>x/norm);
}
function propagate(model,rates,root,steps,records,erase){
  const dt=model.endFs/steps,n=model.states.length,k=rates.length;
  const r=new Float64Array(n),im=new Float64Array(n),f=new Float64Array(k),z=new Float64Array(n);
  r[root]=1;
  const gamma=z.map((_,j)=>sum(rates.map(v=>v[j])));
  const lost=gamma.map(x=>-Math.expm1(-x*dt/2)),scale=gamma.map(x=>Math.exp(-x*dt/4));
  const angles=model.states.map(s=>-.5*dt*(s.energyEV-model.states[0].energyEV)/hbar);
  const c=angles.map(Math.cos),sn=angles.map(Math.sin);
  const pairs=(erase?[]:model.couplings||[]).map(([a,b,v])=>[a,b,Math.cos(v*dt/(2*hbar)),Math.sin(v*dt/(2*hbar))]);
  let first=0;
  function half(time){
    for(let j=0;j<n;j++){
      const x=r[j],y=im[j],d=gamma[j]?(x*x+y*y)*lost[j]/gamma[j]:0;
      for(let h=0;h<k;h++){
        const w=rates[h][j]*d;
        f[h]+=w;if(!model.channels[h].relaxation)first+=time*w;
      }
      r[j]=(x*c[j]-y*sn[j])*scale[j];im[j]=(y*c[j]+x*sn[j])*scale[j];
    }
  }
  function rotate([a,b,u,v]){
    const x=r[a],y=im[a],xx=r[b],yy=im[b];
    r[a]=u*x+v*yy;im[a]=u*y-v*xx;r[b]=u*xx+v*y;im[b]=u*yy-v*x;
  }
  let err=0;
  const points=[];
  function save(t){
    const pops=Array.from(r,(x,i)=>x*x+im[i]*im[i]);
    err=Math.max(err,Math.abs(sum(pops)+sum(f)-1));
    points.push({timeFs:t,states:pops,flux:Array.from(f)});
  }
  save(0);
  for(let i=0;i<steps;i++){
    half((i+.25)*dt);
    for(const p of pairs)rotate(p);
    for(let j=pairs.length-1;j>=0;j--)rotate(pairs[j]);
    half((i+.75)*dt);
    if((i+1)%(steps/records)===0)save((i+1)*dt);
  }
  check(Number.isFinite(err)&&err<1e-8,'Probability balance failed');
  return {points,err,first};
}
function calculate(job,progress=()=>{}){
  validate(job);
  const started=Date.now(),{model:m,sample:s,light:l,instrument:i,observe}=job;
  const density=(s.concentrationM??s.pressurePa/(8314.462618*s.temperature))*(s.moleFraction??1);
  number(density,'density');
  const records=Math.min(160,Math.ceil(m.endFs/m.dtFs));
  const coarse=records*Math.ceil(m.endFs/(m.dtFs*records));
  const maxSteps=Math.ceil(2*m.endFs/m.dtFs)+2*records;
  check(Number.isSafeInteger(maxSteps)&&maxSteps<=(job.maxSteps??2e6),'Check the time-step budget');
  const cache=new Map(),nu=m.channels.map(c=>multiplicity(c,observe));
  const warnings=['Reduced single-photon model. Thresholds, widths and escape rates are model inputs. No automatic proof of experimental equivalence.'];
  if(m.illustrative)warnings.push('Illustrative parameters. Do not use these numbers as molecular predictions.');
  if(!m.crossSectionCm2)warnings.push('No absolute absorption cross section supplied. Counts and absorbed photons omitted.');
  if(s.phase!=='gas')warnings.push('Condensed-phase effects require phase-specific rates and energies.');
  let calls=0;
  const rows=l.wavelengthsNm.map((nm,index)=>{
    const hv=hc/nm,p=initial(m,l,s,hv);
    const allowed=m.channels.map(c=>hv>=c.thresholdEV);
    const rates=m.channels.map((c,h)=>c.rates.map((r,j)=>allowed[h]?r+density*(c.quenchPerM?.[j]||0):0));
    const key=allowed.map(Number).join('');
    if(!cache.has(key)){
      const solve=(steps,off)=>p.map((_,j)=>{calls++;return propagate(m,rates,j,steps,records,off)});
      if(cache.size>=8)cache.delete(cache.keys().next().value);
      cache.set(key,{fine:solve(2*coarse,false),rough:solve(coarse,false),noMix:m.couplings?.length?solve(2*coarse,true):null});
    }
    const {fine,rough,noMix}=cache.get(key);
    const weighted=(source,read)=>sum(p.map((weight,j)=>weight*read(source[j])));
    const products=flux=>sum(nu.map((v,j)=>v*flux[j]));
    const trace=fine[0].points.map(({timeFs},t)=>{
      const states=p.map((_,j)=>weighted(fine,o=>o.points[t].states[j]));
      const flux=rates.map((_,h)=>weighted(fine,o=>o.points[t].flux[h]));
      return {timeFs,states,flux,yield:products(flux),survival:sum(states)};
    });
    const last=trace.at(-1),dissociated=sum(last.flux.map((v,h)=>m.channels[h].relaxation?0:v));
    const sigma=m.crossSectionCm2?interpolate(m.crossSectionCm2,nm):null;
    check(sigma!==0,'No absorption at '+nm+' nm. Yield per absorbed photon is undefined.');
    const absorbedFraction=sigma===null||i.pathCm==null?null:-Math.expm1(-density*6.02214076e20*i.pathCm*sigma);
    const photons=absorbedFraction==null||[l.photonFlux,l.durationS,i.areaCm2].some(x=>x==null)?null:absorbedFraction*l.photonFlux*l.durationS*i.areaCm2;
    if(photons!=null)number(photons,'absorbed photons');
    const gain=i.efficiency*(i.sensitivity?interpolate(i.sensitivity,nm):1);
    // Gaussian instrument response on cumulative product. Hold the final
    // value beyond the last point and use zero before the pump at t=0.
    const ds=m.endFs/records,w=i.resolutionFs||0;
    const response=trace.map((point,t)=>{
      if(!w)return point.yield;
      const radius=Math.min(records,Math.ceil(5*w/ds));
      check(radius<=5000,'Detector response is too wide for this time window');
      let a=0,b=0;
      for(let d=-radius;d<=radius;d++){
        const g=Math.exp(-.5*(d*ds/w)**2);
        b+=g;if(t+d>=0)a+=g*trace[Math.min(records,t+d)].yield;
      }
      return a/b;
    });
    const signal=y=>photons==null?null:Math.min(i.saturation??Infinity,(i.background||0)+gain*y*photons);
    for(const [j,t] of trace.entries()){t.response=response[j];t.expectedCounts=signal(response[j])}
    const dtError=Math.max(...last.flux.map((v,k)=>Math.abs(v-weighted(rough,x=>x.points.at(-1).flux[k]))));
    const residual=Math.abs(last.survival+sum(last.flux)-1);
    check(residual<1e-8,'Lost probability');
    progress({done:index+1,total:l.wavelengthsNm.length,label:nm+' nm'});
    return {nm,energyEV:hv,initialPopulations:p,open:allowed,yield:last.yield,unit:observe+'/absorbed photon',
      withoutCoupling:noMix?weighted(noMix,a=>products(a.points.at(-1).flux)):last.yield,
      channelProbabilities:last.flux,dissociationBranches:last.flux.map((v,h)=>!dissociated||m.channels[h].relaxation?null:v/dissociated),
      survival:last.survival,dissociated,meanDissociationFs:dissociated?weighted(fine,a=>a.first)/dissociated:null,
      maxBalanceError:Math.max(residual,...fine.map(x=>x.err)),maxDtChange:dtError,
      yieldDtChange:Math.abs(last.yield-weighted(rough,a=>products(a.points.at(-1).flux))),absorbedFraction,photons,
      expectedCounts:last.expectedCounts,trace};
  });
  const tolerance=number(job.tolerance??1e-4,'tolerance',1e-14);
  const converged=rows.every(r=>Math.max(r.yieldDtChange,r.maxDtChange)<=tolerance);
  if(!converged)warnings.push('Halve dtFs again. Time-step sensitivity exceeds tolerance.');
  if(rows.some(r=>r.survival>tolerance))warnings.push('Finite-time population remains. Increase endFs to test the asymptotic yield.');
  if(rows.some(r=>r.photons!=null&&l.photonFlux*l.durationS*interpolate(m.crossSectionCm2,r.nm)>.05))
    warnings.push('Single-photon exposure may saturate the sample. Counts assume an undepleted target.');
  return {format:'aether.observation.v1',kind:job.kind,engine:'cpu-reduced',converged,
    claim:'experiment-replacement-not-approved',timeStepFs:m.endFs/(2*coarse),densityM:density,tolerance,
    modelSource:m.source,channels:m.channels.map(v=>v.name),observe,rows,warnings,propagations:calls,elapsedSeconds:(Date.now()-started)/1000};
}
globalThis.AetherObservation=Object.freeze({calculate,validate});
if(typeof module!=='undefined'&&module.exports){
  module.exports=globalThis.AetherObservation;
  if(require.main===module){
    const job=JSON.parse(require('node:fs').readFileSync(0,'utf8'));
    process.stdout.write(JSON.stringify(calculate(job),(k,value)=>{
      if(typeof value==='number'&&!Number.isFinite(value))throw Error('Nonfinite result');
      return value;
    }));
  }
}
})();
