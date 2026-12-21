export function linkGuide(app,esc,skills){
 const input={format:'aether.plan.v1',xyz:'O 0 0 0\nH .757 0 .586\nH -.757 0 .586',charge:0,multiplicity:1,steps:[{task:'sp',method:'rhf',basisSet:'3-21g',tuning:{maxIterations:90}}]};
 const href='./'+app+'#run=plan/'+encodeURIComponent(JSON.stringify(input));
 return `<section class="setup" id="plans">
<h2>Run a molecule from a chat</h2>
<p><a id="waterRun" href="${href}">Run water · RHF/3-21G</a> · <a href="#skills">Study skills</a></p>
<p>Use the user's XYZ coordinates in Å, charge, multiplicity and requested steps. In a new tab open <code>${app}#run=plan/</code> followed by <code>encodeURIComponent(JSON.stringify(plan))</code>. In Markdown also escape parentheses as %28 and %29. In a source checkout use <code>node tools/plan-url.cjs plan.json</code>. The structure is readable in the URL and may enter history. Use local JSON for private inputs.</p>
<details><summary>Build a link from an explicit plan</summary>
<label>Calculation plan<textarea id="runPlan" spellcheck="false" rows="14" style="width:100%;box-sizing:border-box;background:inherit;color:inherit;font:inherit;font-family:monospace">${esc(JSON.stringify(input,null,2))}</textarea></label>
<p><a id="customRun" target="_blank" rel="noopener">Open in Aether</a> · <button type="button" id="copyRun">Copy URL</button></p>
<output id="planState" aria-live="polite"></output></details>
<p>The workspace validates the settings before execution. A single local sp step with at most 12 atoms and 100 SCF iterations starts automatically. Larger jobs or multiple steps require review. No remote submission. Use H–Ar and up to 64 atoms, subject to the solver's basis limit. Do not silently change unsupported methods. Use local plan files for long links.</p>
<p>For a converged single point choose an orbital and save Transparent PNG and SCF · SVG directly from Research record. For MP2 the orbital and SCF series describe the HF reference. A flat trace can be correct.</p>
<script>
(()=>{
 const input=document.getElementById('runPlan'),a=document.getElementById('customRun'),copy=document.getElementById('copyRun'),state=document.getElementById('planState');
 function refresh(){
   try{
     const q=JSON.parse(input.value);
     if(q.format!=='aether.plan.v1'||!(q.xyz||q.sample)||!Number.isInteger(q.charge)||!Number.isInteger(q.multiplicity)||!Array.isArray(q.steps)||!q.steps.length)throw Error('Check geometry, charge, multiplicity and steps.');
     const data=encodeURIComponent(JSON.stringify(q)).replace(/[!'()*]/g,c=>'%'+c.charCodeAt(0).toString(16));
     if(data.length>60000)throw Error('Import the plan as a local file.');
     a.href=new URL('./${app}#run=plan/'+data,location.href).href;copy.disabled=false;state.textContent='Open to validate and run.';
   }catch(e){a.removeAttribute('href');copy.disabled=true;state.textContent=e.message}
 }
 input.oninput=refresh;refresh();
 copy.onclick=async()=>{try{await navigator.clipboard.writeText(a.href);state.textContent='URL copied'}catch{state.textContent=a.href}};
})();
</script>
<h2 id="skills">Choose a scientific task</h2>
<details id="skillFinder"><summary>Find a Study skill</summary>
<label>Method or research topic <input type="search" id="skillQuery" placeholder="e.g. isotope" autocomplete="off"></label>
<output id="skillCount" aria-live="polite"></output>
<ul style="max-height:16rem;overflow:auto" id="skillMatches">${skills.map(({id,title})=>'<li><button type="button" data-skill="'+esc(id)+'">'+esc(id)+'</button> '+esc(title)+'</li>').join('')}</ul>
<pre id="skillCommand" aria-live="polite"></pre>
</details>
<script>
(()=>{
 const q=document.getElementById('skillQuery'),list=document.getElementById('skillMatches'),out=document.getElementById('skillCommand');
 function filter(){
   const term=q.value.toLowerCase().trim();
   let count=0;out.textContent='';
   for(const li of list.children){
     li.hidden=!li.textContent.toLowerCase().includes(term);
     if(!li.hidden)count++;
   }
   document.getElementById('skillCount').textContent=count+' matches';
 }
 q.oninput=filter;filter();
 list.onclick=e=>{
   const id=e.target.dataset.skill;
   if(id)out.textContent='python tools/research.py skill "'+id+'"\\n'+JSON.stringify({name:'aether_skills',arguments:{id}},null,2);
 };
})();
</script>
<h3>Nuclear quantum effects</h3>
<p>For photoinduced proton transfer, <a href="https://acdac318.github.io/Aether/hbq.html">inspect the HBQ and DBQ trajectories</a> or <a href="https://github.com/acdac318/Aether/blob/main/docs/photoinduced-transfer.md">replay the example</a> with <code>aether_run</code>, <code>kind=quantumObservation</code> and <code>engine=esipt</code>. Report the crossing definition and the time window. Absolute transfer yields remain unresolved. In the GitHub source edition, run the following examples from <code>source/</code>. Older desktop releases may lack these tools.</p>
<p>Use <code>aether_solve</code> with a study name, <code>spec.goal</code> and a matching <code>spec.job</code>. Preview with <code>maxNew=0</code>. Check the observable, methodFacts and units before committing local CPU time. An optional proposal never overrides an explicit condition. Repeat the same solve request to resume. Keep job IDs, digests and the scope with each result.</p>
<p>For an isotope-dependent light response, compare an H/D oscillator-strength centroid in an explicit window with <code>examples/hd-spectrum.json</code>. For a driven open system, use <code>examples/hd-pulse.json</code> with a field and bath rates. For proton tunnelling use <code>examples/hd-splitting.json</code> to check the semiclassical model against a two-dimensional eigenproblem. Static energies, linear response, nonequilibrium populations, splittings and thermal rates require different evidence. Use Python or a local research installation.</p>
<p>For a small model, first run <code>Study.solve(spec)</code> with no execution budget. Give the model just <code>action</code>, <code>unit</code> and <code>reason</code> from that preview. Use the action identifier directly. Keep the full request with the study. For a second pulse on the same electronic curve, change only the field settings and run solve again.</p>
<p>Search by goal with <code>python tools/research.py search "proton transfer"</code> or <code>aether_skills</code> with text, then request an id for one example. To check a submitted external reference against a completed job use <code>aether_reference</code> with study, spec and matched input conditions. Keep the original source and uncertainty. In Python call <code>Study.skills(key="periodic-neo")</code>. <a href="./SKILLS.json">Read the skill index</a>.</p>
<p>For independent energy checks, preview <code>python tools/research.py crosscheck examples/crosscheck-water.json</code> or use <code>aether_crosscheck</code> with a study and spec. Set maxNew only after checking available installations. The local adapters use operator-configured PySCF, ORCA and Psi4. For reviewed offline analysis, use <code>aether_run</code> with kind <code>isolatedSkill</code>, skill <code>voltage</code> or <code>orca-output</code> and a structured input. Use <code>aether_observable</code> with study, id and spec containing one goal and unit to verify a scalar before quoting it. A withheld result cannot support the requested claim. Use <code>aether_reparse</code> with a saved ORCA id to compare both readers without repeating the calculation. Requires an approved archive and Linux isolation. Never paste commands or executable paths into jobs.</p>
<p>Preview <code>python tools/research.py workflow examples/research-pair.json</code>. Set <code>--max-new 1</code> to run one local job. Resume with <code>python tools/research.py resume WORKFLOW_ID --max-new 1</code>. In Study MCP use <code>aether_workflow</code> with study, spec and maxNew. Explicit after lists gate children on completion. They do not transfer coordinates. With only a goal you get suggestions, never a fabricated experiment.</p>
</section>`;
}
