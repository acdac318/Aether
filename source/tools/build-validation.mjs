// Static report. A saved validation record always retains its measured version.
import fs from 'node:fs';
import {resolve} from 'node:path';
import {fileURLToPath,pathToFileURL} from 'node:url';
import {createHash} from 'node:crypto';
import {buildCore} from './build-core.mjs';
const root=fileURLToPath(new URL('../',import.meta.url));
const read=file=>fs.readFileSync(resolve(root,file),'utf8').replace(/\r\n?/g,'\n');
const dataRoot=fs.existsSync(resolve(root,'docs/VALIDATION.json'))?'docs/':'../docs/';
const sha=s=>createHash('sha256').update(s).digest('hex');
const esc=x=>String(x).replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;').replaceAll('"','&quot;');
const literal=x=>JSON.stringify(x).replaceAll('<','\\u003c');
const methodNames=['rhf','uhf','rohf','mp2'];
const count=(rows,p)=>rows.filter(p).length;
const size=rows=>new Set(rows.map(r=>r.id)).size;
const status=r=>r.status==='passed';
function table(rows){
  return methodNames.map(method=>{
    const a=rows.filter(r=>r.input.method===method),err=a.flatMap(r=>Number.isFinite(r.errors.energy)?[r.errors.energy]:[]);
    const mean=err.reduce((s,x)=>s+x,0)/err.length;
    const sd=Math.sqrt(err.reduce((s,x)=>s+(x-mean)**2,0)/err.length);
    return `<tr><th>${method.toUpperCase()}</th><td>${size(a)}</td><td>${count(a,status)} / ${a.length}</td><td>${mean.toExponential(2)}</td><td>${sd.toExponential(2)}</td><td>${err.length?Math.max(...err).toExponential(3):'—'}</td><td>${count(a,r=>r.aether.validation?.spinContamination==='review')}</td></tr>`;
  }).join('');
}
function properties(report){
  const names={energy:'Total energy (Ha)',scfEnergy:'SCF energy (Ha)',correlationEnergy:'MP2 correlation (Ha)',
    electrons:'Electron count',nuclearEnergy:'Nuclear repulsion (Ha)',dipole:'Dipole components (D)',
    spinSquared:'⟨S²⟩',charges:'Mulliken charges (e)',homo:'HOMO (Ha)',lumo:'LUMO (Ha)',
    kinetic:'Kinetic energy (Ha)',attraction:'Electron–nucleus attraction (Ha)'};
  return Object.entries(report.tolerance).map(([name,limit])=>{
    const rows=report.rows.filter(r=>Number.isFinite(r.errors[name]));
    const max=Math.max(...rows.map(r=>r.errors[name]));
    const allowed=name==='energy'?limit.toExponential()+' / '+report.mp2EnergyTolerance.toExponential():limit.toExponential();
    return `<tr><th>${esc(names[name]||name)}</th><td>${count(rows,r=>!r.failed.includes(name))} / ${rows.length}</td><td>${allowed}</td><td>${rows.length?max.toExponential(3):'—'}</td></tr>`;
  }).join('');
}

function exception(r){
  const j=r.input;
  const label=esc(r.id)+' · '+j.method.toUpperCase()+' · '+esc(j.basisSet.toUpperCase());
  const gap=r.errors.energy!=null?' |ΔE| '+r.errors.energy.toExponential(2)+' Ha.':'';
  let note='';
  // Only diagnose symmetry. Never fit a transformation to turn a failed check into a pass.
  if(j.atoms.length===2&&r.failed.every(k=>k==='dipole'||k==='charges')){
    const [a,b]=j.atoms;
    const xyz=['x','y','z'],axis=xyz.map(k=>b[k]-a[k]),norm=Math.hypot(...axis);
    const components=(value,sign)=>{
      const dip=xyz.map((k,i)=>value.dipole[i]-j.charge*(a[k]+b[k])*.5*2.54174647/.529177210544);
      const along=dip.reduce((v,d,i)=>v+d*axis[i]/norm,0);
      const perp=Math.hypot(...dip.map((d,i)=>d-along*axis[i]/norm));
      return [sign*along,perp,...(sign<0?[...value.charges].reverse():value.charges)];
    };
    const left=components(r.aether.values,1);
    const signs=a.el===b.el?[1,-1]:[1];
    for(const s of signs){
      const right=components(r.reference.values,s);
      if(left.every((v,i)=>Math.abs(v-right[i])<=(i<2?1e-5:1e-6))){
        note=' The axial component and transverse magnitude about the bond midpoint agree within tolerance'+
          (s<0?' after exchanging the equivalent ends, as do the permuted charges.':' after allowing rotation about the bond.');
        break;
      }
    }
  }
  return `<p><b>${label}</b> · ${esc(r.failed.join(', ')||r.status)}.${gap}${note}</p>`;
}
function stateTable(rows){
  const body=rows.filter(r=>r.id==='ONO').map(r=>{
    const {stateSearch:s,values:v}=r.aether;
    const td=[r.input.method.toUpperCase(),r.input.basisSet,s.first.energy.toFixed(9),v.energy.toFixed(9),
      s.checks[0].curvatureHa.toFixed(5),s.checks.at(-1).curvatureHa.toFixed(5),v.spinSquared.toFixed(6),r.errors.energy.toExponential(2)];
    return '<tr>'+td.map(x=>'<td>'+esc(x)+'</td>').join('')+'</tr>';
  }).join('');
  return `<h2 id="radicals">NO₂ · same geometry, different solutions</h2>
<p>The initial UHF densities satisfied the SCF residual tests. A negative orbital curvature revealed a downhill direction. The solver rotated occupied and virtual orbitals in both directions, reconverged and checked the lower-energy determinant again.</p>
<div class="scroll"><table><thead><tr><th>Method</th><th>Basis</th><th>First E</th><th>Final E</th><th>First λ</th><th>Final λ</th><th>Final ⟨S²⟩</th><th>|ΔE| vs PySCF</th></tr></thead><tbody>${body}</tbody></table></div>
<p>Energies and orbital curvatures λ in Ha. The unrestricted solutions break spin symmetry. ROHF enforces a common spatial orbital set and retains the doublet value 0.75. These are distinct variational problems. The search covers real internal rotations only.</p>`;
}
function gallery(g){
  const study=g.records.electronic, paper=study.paper;
  const millis=xs=>([...xs].sort((a,b)=>a-b)[Math.floor(xs.length/2)]*1000).toPrecision(4);
  const levels={'External NEO-HF':2,'Independent TDA':2,'PySCF FCI':2,'Published theory':3,'Gas experiment':4};
  const fmt=x=>x==null?'—':x===0?'0':Math.abs(x)<.0001?x.toExponential(3):Number(x.toPrecision(9)).toString();
  const cells=g.entries.map((e,i)=>`<tr><th><a href="#record-${i}">${esc(e.title)}</a></th><td>${levels[e.comparison]??1} · ${esc(e.comparison)}</td><td>${esc(e.quantity)} (${esc(e.unit)})</td><td>${fmt(e.calculated)}</td><td>${fmt(e.reference)}</td><td>${fmt(e.difference)}</td><td>${e.seconds==null?'—':e.seconds.toPrecision(3)}</td></tr>`).join('');
  const detail=g.entries.map((e,i)=>`<details id="record-${i}"><summary>${esc(e.title)} · ${esc(e.quantity)}</summary><p>${esc(e.scope)}</p>
    ${e.sources.map((url,j)=>`<a href="${esc(url)}" rel="noopener noreferrer">Reference ${j+1} ↗</a>`).join(' · ')}
    <p>JSON record <code>records.${esc(e.id)}</code></p></details>`).join('');
  return `<h2 id="gallery">Beyond single points</h2>
<p>Follow a result from its inputs to a reference calculation, an experiment or a numerical check. Select a system for conditions and sources.</p>
<p class="sub">Evidence by observable · 0 untested · 1 numerical or analytic check · 2 another implementation · 3 published theory · 4 experiment. The number identifies the evidence available, independent of the size of the error.</p>
<div class="scroll"><table><thead><tr><th>System</th><th>Evidence</th><th>Observable</th><th>Calculated</th><th>Reference</th><th>Δ</th><th>Local time (s)</th></tr></thead><tbody>${cells}</tbody></table></div>
<p>Δ is calculated minus reference. A dash means no comparator or a shared time. The local wall times cover the operations stated in each entry. They cannot be divided by published timings to rank software.</p>
<p><a href="./REPRODUCTIONS.json" download>Raw studies (JSON)</a> · <a href="./water-replay.json" download>Water inputs and external outputs</a> · <a href="./validation-protocol.md">Methods, limits and replay</a></p>
${detail}
<h3>Matching a published energy · H₂ at 0.735 Å</h3>
<p>The <a href="https://doi.org/${esc(paper.doi)}">published benchmark</a> uses the electronic Hamiltonian. Aether returns the total energy. Subtracting nuclear repulsion gives ${study.result.energy.toFixed(11)} − ${study.nuclearRepulsionHa.toFixed(11)} = ${study.electronicHa.toFixed(11)} Ha, which rounds to the reference ${paper.referenceElectronicHa} Ha.</p>
<div class="scroll"><table><thead><tr><th>Run</th><th>Scope</th><th>Elapsed time</th></tr></thead><tbody>
<tr><th>Aether</th><td>Geometry through ideal one-qubit VQE</td><td>${millis(study.times)} ms</td></tr>
<tr><th>PySCF and NumPy</th><td>Geometry through exact four-qubit spectrum</td><td>${millis(study.direct.fromGeometrySeconds)} ms</td></tr>
<tr><th>NumPy subset</th><td>Diagonalization only, included above</td><td>${millis(study.direct.diagonalizationSeconds)} ms</td></tr>
<tr><th>Paper · Figure 11</th><td>IBM devices, 1024 shots, session / single jobs</td><td>≈${paper.approximateMeanWallMinutes.session} / ${paper.approximateMeanWallMinutes.singleJob} min</td></tr>
</tbody></table></div>
<p>Local CPU medians of 15 warm measurements include no network calls. The independent electronic energy is ${study.direct.electronicHa.toFixed(11)} Ha. The last row reports published averages for a noisy hardware workflow. We reproduced the reference energy locally. We did not execute hardware jobs.</p>
<pre>python -I -B tools/validation-study.py new-study
node tools/verify-studies.cjs new-study/REPRODUCTIONS.json</pre>`;
}
function render(report,methods,commit,g){
  const {rows,archive,reference}=report;
  const total=Object.values(archive.groups).reduce((a,r)=>a+r.cases,0);
  const oldPass=Object.values(archive.groups).reduce((a,r)=>a+r.passed,0);
  const oldMax=Math.max(...Object.values(archive.groups).map(r=>r.maxReferenceDifference));
  const failed=rows.filter(r=>!status(r));
  const url='https://github.com/acdac318/Aether/tree/'+(commit||'main');
  const controls=`<div class="filter"><input type="search" id="query" aria-label="Find a case" placeholder="Find water, NO₂, 6-31G…">
<select aria-label="Method" id="method"><option value="">All methods</option><option>RHF</option><option>UHF</option><option>ROHF</option><option>MP2</option></select>
<select aria-label="Case type" id="kind"><option value="">All cases</option><option value="review">Needs review</option><option value="oriented">Diatomic spin frame</option><option value="spin">Spin flag</option><option value="ion">Charged</option><option value="open">Open shell</option><option value="poly">3+ atoms</option><option value="retry">Retried</option><option value="lower">Lower state found</option></select></div>`;
  return `<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Aether</title>
<style>
*{box-sizing:border-box}html{font:16px/1.53 -apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;color:#13151a;background:#fff;--line:#dedfe4;--sub:#505462;--sheet:#f5f6f8;--accent:#6046a7}body{max-width:970px;margin:auto;padding:26px 26px 88px}a{color:inherit;text-underline-offset:4px}nav,header,.filter,summary{display:flex;align-items:center;gap:14px;flex-wrap:wrap}nav{justify-content:space-between;font-size:.95rem}nav strong{font-size:1.55rem;letter-spacing:-.05em}nav strong{display:flex;align-items:center;gap:6px}header{margin:54px 0 15px}h1{font-size:clamp(2rem,6vw,4rem);line-height:1.1;letter-spacing:-.06em;margin:0}h2{font-size:1.65rem;letter-spacing:-.04em;margin:44px 0 10px}p{max-width:78ch;margin:10px 0 18px}small,.sub{color:var(--sub)}.stats{display:grid;grid-template-columns:repeat(3,1fr);margin:32px 0 20px;border-block:1px solid var(--line);padding:24px 0;gap:10px}.stats b{font-size:clamp(1.45rem,4vw,2.7rem);font-weight:600;display:block;letter-spacing:-.05em}.stats span{font-size:14px}.stats div:last-child b,.flag{color:var(--accent)}table{border-collapse:collapse;width:100%;font-size:.92rem}td,th{text-align:right;font-variant-numeric:tabular-nums;padding:.7rem .45rem;border-bottom:1px solid var(--line)}th:first-child{text-align:left;padding-left:0}details{border-bottom:1px solid var(--line);padding:.8rem 0}summary{cursor:pointer;line-height:1.4;font-variant-numeric:tabular-nums;gap:8px}summary:before{content:'+';color:var(--sub)}details[open] summary:before{content:'−'}summary strong{flex:1;min-width:132px}summary span{min-width:125px}input,select,button{background:var(--sheet);color:inherit;border:1px solid var(--line);padding:.65rem .85rem;font:inherit;border-radius:10px;max-width:100%}input{flex:1;min-width:190px}button{cursor:pointer}pre,code{font:13px/1.5 ui-monospace,Consolas,monospace;white-space:pre-wrap;overflow-wrap:anywhere}pre{max-height:440px;overflow:auto;background:var(--sheet);padding:14px;border-radius:10px}article{padding:10px 20px;background:var(--sheet);border-radius:14px}.scroll{max-width:100%;overflow:auto}#more{margin-top:16px}footer{margin-top:42px;border-top:1px solid var(--line);padding-top:16px}small{overflow-wrap:anywhere}dt{font-weight:600}dd{margin:0 0 12px}.bar{height:6px;border-radius:6px;background:var(--line);margin:5px 0 10px}.bar i{display:block;height:100%;background:#8679d9;border-radius:inherit}
@media(max-width:600px){body{padding:18px 16px 70px}.filter{gap:7px}.filter input{flex-basis:100%}select{font-size:14px}td,th{font-size:.79rem;padding:.65rem .25rem}summary span{min-width:auto;font-size:13px}header{margin-top:36px}.stats span{font-size:12px}.stats{padding:16px 0}nav{gap:9px}#summary{font-size:14px}}
@media(prefers-color-scheme:dark){html{color:#f6f6f9;background:#141519;--sheet:#202127;--line:#363740;--sub:#bcc0cf;--accent:#c5b7ff;color-scheme:dark}}
</style>
<nav><strong><img alt="" width="24" height="22" src="data:image/svg+xml;base64,${Buffer.from(read('art/logo.svg')).toString('base64')}">Aether</strong><a href="#gallery">Studies</a><a href="#radicals">NO₂</a><a href="#cases">Cases</a><a href="#methods">Methods</a><a href="#replay">Reproduce</a><a href="./VALIDATION.json" download>JSON ↓</a></nav>
<header><h1>Validation Center</h1><small>${esc(report.version)} · ${esc(report.generatedUTC.slice(0,10))} UTC</small></header>
<p>How closely do two implementations agree on the same geometry? We ran the Aether JavaScript engine and ${esc(reference.engine)} ${esc(reference.version)} separately.</p>
<div class="stats"><div><b>${size(rows)}</b><span>Test systems</span></div><div><b>${count(rows,status)} / ${rows.length}</b><span>Within all tolerances</span></div><div><b>${failed.length}</b><span>Need review</span></div></div>
<p class="sub">${size(rows.filter(r=>r.input.atoms.length>1))} molecular systems and ${size(rows.filter(r=>r.input.atoms.length===1))} single-atom systems. The fixed, unrelaxed geometries include radicals, ions, clusters and organic molecules. Spin warnings are tracked separately.</p>
<div class="scroll"><table><thead><tr><th>Method</th><th>Systems</th><th>Passed</th><th>Mean |ΔE|</th><th>SD |ΔE|</th><th>Max |ΔE| (Ha)</th><th>Spin flags</th></tr></thead><tbody>${table(rows)}</tbody></table></div>
<p>${count(rows,r=>r.aether.initialFailure)} Aether and ${count(rows,r=>r.reference.attempts?.length)} reference cases used a retry. The error column includes every comparable result. For open shells, each solver independently checks orbital stability and can move to a lower stationary point. Every case keeps the initial result and the accepted result. Cartesian components are compared in the original input frame.</p>
<details id="properties"><summary>Compare individual properties</summary>
<p>Largest absolute differences over all comparable runs, including outliers. Total energy uses separate HF and MP2 tolerances, in that order. For vectors we use the largest component error. Fully occupied spaces have no LUMO.</p>
<div class="scroll"><table><thead><tr><th>Property</th><th>In tolerance</th><th>Tolerance</th><th>Maximum</th></tr></thead><tbody>${properties(report)}</tbody></table></div></details>
<article><h3>Why inspect multiple solutions?</h3><p>We checked real internal orbital rotations in ${count(rows,r=>r.stateCheck)} open-shell cases. In ${count(rows,r=>r.stateCheck?.lowerFound)} of them, following a downhill direction led to a lower energy.</p>${failed.map(exception).join('')}<a href="#cases" id="inspect">${failed.length?'Show review cases':'Inspect oriented solutions'} ↓</a></article>
${stateTable(rows)}<p>For an isolated diatomic, an electron can localize on either equivalent end or select any angle around the bond. Both programs use their own spin density to orient a new starting guess, then solve the unmodified equations again. The comparison uses the resulting Cartesian dipoles and atom-by-atom charges directly. <a href="./validation-free-frame.json">Earlier run without an orientation convention (385/390)</a> · <a href="./validation-protocol.md">Protocol</a></p><p><a href="./no2-before.json">Original NO₂ comparison</a></p>
${gallery(g)}
<h2>Energy differences</h2><p class="sub">Absolute differences in hartree, including the outliers.</p>
${[[0,1e-10,'Below 10⁻¹⁰'],[1e-10,1e-8,'10⁻¹⁰ to below 10⁻⁸'],[1e-8,1e-6,'10⁻⁸ to below 10⁻⁶'],[1e-6,Infinity,'10⁻⁶ or more']].map(([lo,hi,label])=>{
  const n=count(rows,r=>r.errors.energy>=lo&&r.errors.energy<hi);
  return `<small>${label} · ${n}</small><div class="bar"><i style="width:${n*100/rows.length}%"></i></div>`;
}).join('')}
<h2 id="cases">Inspect a calculation</h2>${controls}<p id="summary" aria-live="polite"></p><section id="results"></section><button id="more" type="button">Show more</button>
<h2>What each comparison measures</h2>
<dl><dt>Independent implementation</dt><dd>Aether and PySCF solved the same molecular problems independently. MP2 densities, orbital energies and dipoles refer to the RHF reference. Charge and dipole use the same origin and Mulliken definition. See the <a href="./VALIDATION.json">raw comparisons</a>.</dd>
<dt>Archived implementation check</dt><dd>${oldPass} of ${total} reruns of the H₂, LiH and HF curves passed against archived ${esc(archive.reference)} values, with maximum |ΔE| of ${oldMax.toExponential(4)} Ha. The archive is separate from the new comparison. <a href="${url}/docs/reference-check.json">Reference data</a>.</dd>
<dt>Backend integration</dt><dd>Calling PySCF through Aether and directly tests input translation and output handling. These routes share the numerical engine.</dd>
<dt>Internal consistency</dt><dd>Checks include CᵀSC, Tr(PS), FPS − SPF (summed over spins for ROHF), Fock and integral symmetry, net charge and energy closure. A finite search for a lower UHF solution cannot prove stability.</dd>
<dt>Physical prediction</dt><dd>Matching an experimental observable also requires converged basis, geometry and physical model. This fixed-geometry comparison does not establish experimental accuracy.</dd></dl>
<h2 id="methods">Engine coverage</h2>
<p>Native single points · ${esc(methods.standardMethods.join(', '))}. This comparison covers RHF, UHF, ROHF and MP2 only. The other entries have no score here.</p>
<details><summary>External and Python research methods</summary><p>${esc(methods.pyscfMethods.map(m=>m.label).join(' · '))}</p></details>
<details><summary>All ${methods.jobs.length} research job types and observed dependencies</summary>${methods.jobs.map(j=>`<p><b>${esc(j.kind)}</b> · ${esc(j.execution)}<br><small>${esc(j.description)} Dependencies observed in code · ${esc(j.observedImports?.join(', ')||'none recorded')}</small></p>`).join('')}</details>
<h2 id="replay">Reproduce these results</h2>
<p>In the extracted offline kit, use Node.js 22 or later. The first command checks the installation. The second runs the whole molecular set against the saved reference. To check a single case, download its input above and run the third command in Bash.</p>
<pre>node check-kit.cjs
node check-kit.cjs --all
node aether-core.cjs validate &lt; input.json</pre>
<details><summary>Generate a fresh PySCF reference</summary>
<p>With Python, NumPy and PySCF installed, use the unmodified case list in the offline kit. The independent solver reads geometry and method choices only.</p>
<pre>python -I -B -X utf8 validation-pyscf.py &lt; cases.json &gt; comparison.json
node check-kit.cjs --reference &lt; comparison.json</pre>
<p>In the full source directory use <code>node tools/validate-molecules.cjs new-report.json</code> to repeat both engines, the additional state checks and the archived energy comparison.</p></details>
<details><summary>Review protocol, versions and source digests</summary><pre>${esc(JSON.stringify({...report,rows:undefined},null,2))}</pre></details>
<footer><small>${esc(report.node)} · ${esc(report.platform)} ${esc(report.arch)} · Python ${esc(reference.python)} · NumPy ${esc(reference.numpy)} · PySCF ${esc(reference.version)} · ${commit?'Source '+esc(commit):'Local validation run'}</small></footer>
<script>
'use strict';
const data=${literal(rows)},sel=id=>document.getElementById(id);
let limit=12;
function node(type,text,parent){
  const n=document.createElement(type);n.textContent=text;parent.appendChild(n);return n;
}
function draw(){
 const q=sel('query').value.toLowerCase().replace(/₂/g,'2').trim(),method=sel('method').value.toLowerCase(),kind=sel('kind').value;
 const found=data.filter(r=>{
    const j=r.input;
    if(method&&j.method!==method)return false;
    const label=[r.id,r.id==='ONO'?'no2 nitrogen dioxide':'',r.group,j.method,j.basisSet,j.atoms.map(a=>a.el).join('')].join(' ');
    if(!label.toLowerCase().includes(q))return false;
    return !kind||({review:r.status!=='passed',oriented:r.aether.stateSearch?.frame?.accepted,spin:r.aether.validation?.spinContamination==='review',
      open:j.multiplicity>1,poly:j.atoms.length>=3,ion:!!j.charge,retry:r.aether.initialFailure||r.reference.attempts?.length,lower:r.stateCheck?.lowerFound})[kind];
 });
 sel('summary').textContent=found.length+' cases · '+found.filter(r=>r.status==='passed').length+' passed';
 const parent=sel('results');parent.replaceChildren();
 for(const r of found.slice(0,limit)){
   const d=node('details','',parent),s=node('summary','',d);
   node('strong',r.id==='ONO'?'NO₂ (ONO)':r.id,s);node('span',r.input.method.toUpperCase()+' · '+r.input.basisSet.toUpperCase(),s);
   node('span',r.errors.energy!=null?r.errors.energy.toExponential(3)+' Ha':'Unavailable',s);
   const ok=r.status==='passed';
   node('b',ok?'Pass':'Review',s).className=ok?'':'flag';
   d.addEventListener('toggle',()=>{
     if(!d.open||d.children.length>1)return;
     const pre=(label,v)=>{node('h4',label,d);node('pre',typeof v==='string'?v:JSON.stringify(v,null,2),d)};
     if(r.failed.length)node('p','Outside tolerance · '+r.failed.join(', '),d);
     if(r.aether.validation?.warnings.length)node('p',r.aether.validation.warnings.join(' '),d);
     if(r.stateCheck?.lowerFound)node('p','A lower stationary point was found. Check spin and state assignment.',d).className='flag';
     const input={...r.input,...(r.aether.retry?{tuning:r.aether.retry}:{})};
     const a=node('a','Download input.json',d);
     a.href='data:application/json;charset=utf-8,'+encodeURIComponent(JSON.stringify(input));a.download='input.json';
     pre('Run in Bash','node aether-core.cjs validate < input.json'+(r.stateCheck?'\\nnode aether-core.cjs validate --states < input.json':''));
     pre('Absolute differences',r.errors);pre('Input',input);pre('Aether',r.aether);pre('PySCF',r.reference);
     if(r.stateCheck)pre('Stability summary',r.stateCheck);
   });
 }
 sel('more').hidden=limit>=found.length;
}
for(const id of ['query','method','kind'])sel(id).addEventListener('input',()=>{limit=12;draw()});
sel('more').onclick=()=>{limit+=24;draw()};
sel('inspect').onclick=()=>{sel('kind').value=data.some(r=>r.status!=='passed')?'review':'oriented';sel('method').value='';sel('query').value='';limit=12;draw()};
for(const link of document.querySelectorAll('a[href^="#record-"]'))link.onclick=()=>{sel(link.hash.slice(1)).open=true};
if(location.hash.startsWith('#record-')&&sel(location.hash.slice(1)))sel(location.hash.slice(1)).open=true;
draw();
</script></html>`;
}
export function generateValidation(dir,commit=null){
  const body=read(dataRoot+'VALIDATION.json');
  const r=JSON.parse(body);
  if(r.schema!=='aether.validation.v1'||!r.rows.length)throw Error('Missing molecular validation record.');
  if(commit&&!/^[0-9a-f]{40}$/.test(commit))throw Error('Expected Git commit');
  const actual=Object.entries(r.sources).every(([file,hash])=>sha(read(file))===hash);
  if(!actual&&r.version===read('bridge/VERSION').trim())throw Error('Recompute the molecular validation record after changes to the measured code.');
  const m=JSON.parse(read(dataRoot+'METHODS.json'));
  const g=JSON.parse(read(dataRoot+'REPRODUCTIONS.json'));
  if(g.schema!=='aether.reproductions.v1'||!g.entries.length||g.waterSHA256!==sha(read(dataRoot+'water-replay.json')))throw Error('Invalid study inputs.');
  if(g.version===read('bridge/VERSION').trim())for(const [file,h] of Object.entries(g.sourceSHA256)){
    if(sha(read(file))!==h)throw Error('Re-run study after changes to '+file);
  }
  const dest=resolve(dir);
  fs.mkdirSync(dest,{recursive:true});
  for(const name of ['REPRODUCTIONS.json','water-replay.json','no2-before.json','validation-free-frame.json','validation-protocol.md'])
    fs.writeFileSync(resolve(dest,name),read(dataRoot+name));
  fs.writeFileSync(resolve(dest,'VALIDATION.json'),body);
  fs.writeFileSync(resolve(dest,'validation.html'),render(r,m,actual?commit:null,g));
  buildCore(resolve(dest,'aether-core.cjs'));
}
if(process.argv[1]&&pathToFileURL(resolve(process.argv[1])).href===import.meta.url)
  generateValidation(process.argv[2]||resolve(root,'dist/pages'));
