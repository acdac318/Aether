'use strict';
;(()=>{
  if(!globalThis.AetherCitation&&typeof require==='function')require('./aether-citation.js');
  const C=globalThis.AetherCitation,{text:citation,bib,ris,cff}=C;
  const refs={
    vqe:['A. Peruzzo et al. A variational eigenvalue solver on a photonic quantum processor. Nature Communications 5, 4213 (2014).','10.1038/ncomms5213'],
    sqd:['J. Robledo-Moreno et al. Chemistry beyond the scale of exact diagonalization on a quantum-centric supercomputer. Science Advances (2025).','10.1126/sciadv.adu9991']
  };
  const clean=x=>String(x).replace(/[<>&]/g,c=>({'<':'&lt;','>':'&gt;','&':'&amp;'}[c]));
  const formatNumber=x=>Number(x).toFixed(10);
  function draft(study,graph){
    const {plan,rows,formula}=study,spec=r=>plan.steps[r.step-1];
    const valid=rows.filter(x=>x.ok),failed=rows.find(x=>!x.ok);
    const curve=valid.find(r=>r.task==='scan'),vqe=valid.find(r=>r.task==='vqe'&&!spec(r).shots),sqd=valid.find(r=>r.task==='sqd');
    const comparable=vqe&&sqd&&spec(sqd).basisSet==='sto-3g'&&JSON.stringify(vqe.inputAtoms)===JSON.stringify(sqd.inputAtoms);
    const title=comparable?'Two routes to the H₂ ground-state energy in a minimal basis':formula+' · a reproducible computational study';
    const abstract=['We performed '+valid.length+' of '+plan.steps.length+' planned calculations on '+formula+' in a local simulation.'];
    if(curve){
      const min=curve.points.reduce((a,b)=>a.energyHa<b.energyHa?a:b);
      abstract.push('Of '+curve.points.length+' fixed geometries in the '+spec(curve).method.toUpperCase()+' scan, the lowest sampled energy was '+formatNumber(min.energyHa)+' Ha at '+min.distance.toFixed(4)+' Å. This is a grid minimum.');
    }
    if(comparable){
      abstract.push('At '+vqe.distance.toFixed(4)+' Å, ideal variational quantum eigensolver (VQE) and sample-based quantum diagonalization (SQD) estimates differed by '+Math.abs(vqe.energyHa-sqd.energyHa).toExponential(3)+' Ha with STO-3G.');
    }else if(!curve&&valid.length){
      const item=valid[0],x=Research.results(item)[0];if(x)abstract.push('The first reported quantity was '+x[0]+' = '+Number(x[1]).toPrecision(8)+' '+x[2]+'.');
    }
    const notes=[],methods=['The system had charge '+plan.charge+' and multiplicity '+plan.multiplicity+'. All calculations used '+study.software+' ['+C.parts.map((_,i)=>i+1).join(', ')+'] on the local CPU. Coordinates are in ångströms. Converged optimizations determine the coordinates of subsequent steps. Other steps preserve their starting structure.'];
    for(const r of rows){
      const s=spec(r);
      if(!r.ok){notes.push('Step '+r.step+' failed. Subsequent steps were skipped. '+r.error);continue}
      const content=['Step '+r.step+' used '+Research.title(s)+'.'];
      if(s.tuning)content.push('Energy and density thresholds were '+s.tuning.energyTolerance+' Ha and '+s.tuning.densityTolerance+', respectively.');
      if(s.task==='scan')content.push('Only atom '+s.pair[1]+' moved along the axis from atom '+s.pair[0]+' to atom '+s.pair[1]+'.');
      if(s.task==='sqd'){
        content.push('The CPU simulator sampled a number-conserving trial state in '+s.repeats+' batches of '+s.shots+' shots using seed '+s.seed+'. Each subspace included the Hartree–Fock reference. The reported energy was the lowest batch energy.');
        notes.push('The sampled subspace dimensions were '+r.batches.map(x=>x.dimension).join(', ')+'. The active-space exact reference was '+formatNumber(r.exactHa)+' Ha. A small active space may be covered by very few configurations.');
      }
      if(s.task==='vqe'){
        content.push('A reduced one-qubit model of H₂ was evaluated '+(s.shots?'with '+s.steps+' parameter updates, seed '+s.seed+' and '+r.totalShots+' total simulated shots.':'using ideal expectation values.'));
        if(s.shots)notes.push('The final sampled VQE estimate was '+formatNumber(r.energyHa)+' Ha with an estimated standard error of '+formatNumber(r.standardErrorHa)+' Ha. This uncertainty covers the final measurement only.');
      }
      if(s.task==='md'||s.task==='bomd')content.push('NVE integration used an initial temperature of '+s.temperature+' K and seed '+s.seed+'.');
      if(s.field==='network')notes.push('The elastic network illustrates collective motion and is unsuitable for quantitative thermodynamics.');
      if(s.task==='photo')content.push('The '+s.spin+' vertical excitation calculation requested '+s.roots+' CIS roots.');
      if(s.method==='lda')notes.push('The local-density functional includes exchange only.');
      if(r.stationary===false)notes.push('The residual gradient is too large to treat step '+r.step+' as stationary.');
      if(r.frequenciesCm?.some(v=>v<=0))notes.push('Nonpositive frequencies were obtained in step '+r.step+'.');
      if(r.warnings?.length)notes.push(...r.warnings.map(x=>'Step '+r.step+' · '+x));
      methods.push(content.join(' '));
    }
    if(comparable)notes.push('Agreement within this two-electron model tests numerical consistency. It cannot establish hardware performance, chemical accuracy at the complete basis set limit, or generalization to larger systems.');
    notes.push('This is a numerical demonstration. No measurements were acquired on quantum hardware. Before publication, verify starting geometries and electronic states, test larger basis sets, compare against independent software and review primary references.');
    if(comparable){
      const same=method=>valid.find(r=>r.task==='sp'&&spec(r).method===method&&spec(r).basisSet==='sto-3g'&&JSON.stringify(vqe.inputAtoms)===JSON.stringify(r.inputAtoms));
      const hf=same('rhf'),mp=same('mp2');
      if(hf&&mp)notes.unshift('At '+vqe.distance.toFixed(4)+' Å, MP2 changed the RHF energy by '+formatNumber(mp.energyHa-hf.energyHa)+' Ha. The MP2 result differed from the exact energy in this basis by '+formatNumber(Math.abs(mp.energyHa-vqe.exactHa))+' Ha.');
    }
    const labels=['Step','Calculation','Quantity','Value','Unit'];
    const values=valid.flatMap(r=>{
      if(r.points){
        const p=r.points.reduce((a,b)=>a.energyHa<b.energyHa?a:b);
        return [[r.step,spec(r).method.toUpperCase()+' grid minimum',p.distance.toFixed(4)+' Å',p.energyHa.toPrecision(11),'Ha']];
      }
      return Research.results(r).map(([k,x,u])=>[r.step,Research.title(spec(r)),k,Number(x).toPrecision(11),u]);
    });
    const lines=Object.keys(refs).filter(k=>valid.some(r=>r.task===k)).map(k=>refs[k][0]+' https://doi.org/'+refs[k][1]);
    const sections=[['Abstract',abstract.join(' ')],['Methods',methods.join('\n\n')],['Results',''],['Interpretation and limitations',notes.join('\n\n')],['Reproducibility','The accompanying archive contains plan.json, initial.xyz, study.json, results.csv and the generated figures, where applicable. Open plan.json in Aether to repeat the workflow. Calculated on '+study.started.slice(0,10)+' UTC.'+(study.planSHA256?'\n\nPlan SHA-256 · '+study.planSHA256:'')],['Software and method references',[...C.parts,...lines].map((x,i)=>'['+(i+1)+'] '+x).join('\n\n')]];
    const caption=r=>'Figure '+r.step+'. '+(r.points?'Energy at fixed geometries as a function of distance. Lines connect sampled points.':'Recorded total energy versus time.')+' '+Research.title(spec(r))+'. Full data are included in the archive.';
    const figures=valid.filter(r=>r.points||r.series);
    const flag=(failed?'INCOMPLETE RUN':'COMPUTATIONAL NOTE')+'   /   DRAFT FOR REVIEW';
    const md=['# '+title,flag,...sections.flatMap(([label,body])=>['## '+label,body||['| '+labels.join(' | ')+' |','| --- | --- | --- | ---: | --- |',...values.map(row=>'| '+row.join(' | ')+' |'),...figures.map(r=>'\n!['+caption(r)+'](figure-'+r.step+'.svg)\n\n'+caption(r))].join('\n')])].join('\n\n');
    const html='<!doctype html><html lang="en" translate="no"><meta charset="utf-8"><meta name="google" content="notranslate"><meta name="viewport" content="width=device-width, initial-scale=1"><title>'+clean(title)+'</title><style>@page{size:A4;margin:18mm}body{max-width:740px;margin:42px auto;padding:0 6%;font:16px/1.53 Georgia,serif;color:#18202a;overflow-wrap:anywhere}header{font:600 11px system-ui;letter-spacing:1.75px;color:#2457a9}h1{font-size:38px;letter-spacing:-.7px;line-height:1.1}h2{font:650 18px system-ui;break-after:avoid;margin:28px 0 8px}p{margin:8px 0}figure{break-inside:avoid;margin:16px 0}table{width:100%;border-collapse:collapse;font:12px/1.4 system-ui;font-variant-numeric:tabular-nums}tr{break-inside:avoid}td,th{text-align:left;padding:5px}tr:nth-child(even),thead{background:#eff3f9}figcaption{font-size:13px;font-style:italic}@media print{body{margin:0;padding:0;font-size:10pt}h1{font-size:25pt}h2{font-size:14pt}table{font-size:8pt}figure svg{width:100%;height:auto;max-height:63mm}p{orphans:3;widows:3}figure+table{break-before:page}h2{margin-top:14px}td,th{padding:3px}}</style><header>AETHER　 /　'+flag+'</header><h1>'+clean(title)+'</h1>'+
      sections.map(([label,body])=>'<h2>'+label+'</h2>'+(body?body.split('\n\n').map(x=>'<p>'+clean(x)+'</p>').join(''):figures.map(r=>'<figure>'+graph(r)+'<figcaption>'+clean(caption(r))+'</figcaption></figure>').join('')+'<table><thead><tr>'+labels.map(v=>'<th>'+v+'</th>').join('')+'</tr></thead><tbody>'+values.map(row=>'<tr>'+row.map(v=>'<td>'+clean(v)+'</td>').join('')+'</tr>').join('')+'</tbody></table>')).join('')+'</html>';
    return {html,md};
  }
  globalThis.Manuscript=Object.freeze({draft,citation,bib,ris,cff,keys:C.keys});
  if(typeof actions!=='undefined'){
    const paper=C.homeReference||C.manuscript||C;
    actions.cite=()=>show(globalThis.interfaceLanguage==='ja'?'引用情報':'Cite Aether','', '<div class="note">'+clean(paper.text).replace(/\n/g,'<br>')+'</div><p>'+(globalThis.interfaceLanguage==='ja'?'使用したソフトウェアの版と、手法・外部エンジン・参照データの出典も併記してください。':'State the software version and credit the methods, external engines and data used.')+'</p>'+bar(btn('copyCitation','Copy')+btn('risCitation','RIS')+btn('cffCitation','CFF')+primary('bibtex','BibTeX')));
    actions.risCitation=()=>download('Aether.ris',paper.ris,'application/x-research-info-systems');
    actions.cffCitation=()=>download('CITATION.cff',paper.cff,'text/plain');
    actions.copyCitation=()=>copyText(paper.text);
    actions.bibtex=()=>download('Aether.bib',paper.bib,'application/x-bibtex');
  }
})();
