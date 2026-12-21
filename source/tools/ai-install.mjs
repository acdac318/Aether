// The reviewed CLI commit can be newer than the immutable desktop release.
import {readFileSync} from 'node:fs';
import {createHash} from 'node:crypto';
import {generate} from './build-core.mjs';
const release = JSON.parse(readFileSync(new URL('./agent-release.json', import.meta.url), 'utf8'));
const repository = 'https://github.com/acdac318/Aether';
const web = 'https://acdac318.github.io/Aether/';
const browserRun = web+'Aether.html?lang=en#run=H2/rhf:sto-3g';
const offlineKit = web+'Aether-AI.zip';
const networkError = 'Could not resolve host, ENOTFOUND, EAI_AGAIN or a blocked desktop download';
const browserRoute = {
  url:browserRun, tool:'Interactive browser with JavaScript', triggers:networkError,
  input:'Neutral singlet H2, 0.74 angstrom, RHF/STO-3G. Only use this link for that input.',
  action:'Open the entire URL including #run= in a fresh browser tab. Wait for Research record. If needed, use Tasks → Calculation plan → Open result.',
  save:'Individual files → JSON → Aether-study.json',
  require:['complete === true','rows[0].ok === true','rows[0].converged === true','Number.isFinite(rows[0].energyHa)'],
  report:['software','plan.xyz','plan.charge','plan.multiplicity','plan.steps[0]','rows[0].iterations','rows[0].energyHa','rows[0].scfHa']
};
const browserFirst = `**No desktop download or terminal DNS?** [Run H₂ in a browser](${browserRun}) with JavaScript. Keep the entire #run= fragment. This starts a real neutral singlet H₂ calculation at 0.74 Å with RHF/STO-3G. Open a new tab. For other inputs use [the workspace](${web}Aether.html) with the requested geometry and method.

1. If Git or the terminal reports ${networkError}, switch tools. Browser access is independent of terminal DNS. Do not retry the same blocked network through raw GitHub, the API or curl.
2. Read **Research record**. ${browserRoute.save}. Check complete, rows[0].ok and rows[0].converged, then report rows[0].iterations and rows[0].energyHa with the actual input. An interactive browser can run the solver. Reading a search result alone cannot.
3. Save Transparent PNG and SCF · SVG directly from Research record for a converged single point. For exact geometry use Aether.html#run=plan/ plus percent-encoded aether.plan.v1 JSON with xyz, charge, multiplicity and steps. From source run node tools/plan-url.cjs plan.json. Anyone with the link can read the input. See for-ai.html#plans and SKILLS.json. For offline image export, use your browser to download the [offline AI kit](${offlineKit}) to a folder shared with the terminal. Extract the full ZIP. From the directory containing check-kit.cjs, use Node.js 22+ with no network or package install:

    node check-kit.cjs
    node aether-core.cjs calculate < input.json
    node aether-core.cjs export --figures figures < input.json

In PowerShell use \`Get-Content -Raw input.json | node aether-core.cjs calculate\` and \`Get-Content -Raw input.json | node aether-core.cjs export --figures figures\`. Use a new output directory. Return homo.png, scf.svg and result.json from it. The bundled input.json is the H₂ example only.

4. If fully offline, use an existing kit or source checkout. If only a read-only search tool works, give the runnable link and request Aether-study.json. Identify any missing outputs. Never report a reference energy as a new calculation or silently replace a method.`;
const command = 'node bridge/aether.cjs calculate';
const input = {xyz:'2\nH2\nH 0 0 0\nH 0 0 0.74',charge:0,multiplicity:1,method:'rhf',basisSet:'sto-3g'};
const run = JSON.stringify(input) + "' | " + command;
const bash = "printf '%s\\n' '" + run;
const powershell = "'" + run;
const tests = [
  {input,expected:{energy:-1.1167593073689408,converged:true}},
  {input:{...input,method:'mp2'},expected:{energy:-1.1298973809707404,scfEnergy:-1.1167593073689408,correlationEnergy:-0.013138073601799615,converged:true}}
].map(({input,expected})=>({input,expected:{...expected,energyUnit:'Ha',tolerance:1e-8}}));

const index = {
  'INSTALL.json':'Start in an empty folder and run the first H2 calculation.',
  'DOWNLOADS.json':'Source archive and desktop downloads by platform, with SHA-256 for each release asset.',
  'VERSION.json':'Identify the release, commit, engine and runtime.',
  'FILEMAP.json':'Locate files in a checkout, an extracted desktop folder or a kit.',
  'DEPENDENCIES.json':'Check the required environment for each operation.',
  'OUTPUT_SCHEMA.json':'Interpret RHF and MP2 energies, units, SCF diagnostics and failures.',
  'SMOKE_TESTS.json':'Test the CLI using explicit RHF and MP2 inputs and reference totals.',
  'MINIMAL_RUNTIME.json':'Fetch and verify only the files needed for the two CLI tests.'
};

const desktop = [
  ['Windows','Windows.zip','Windows 10/11 x64 or Windows 11 ARM64 with x64 emulation. Edge, PowerShell 5.1 and curl.','Aether-Research.cmd','Aether.exe','Edge or Chrome'],
  ['macOS','Mac.zip','macOS 14 or newer on Apple Silicon or Intel.','Aether-Research.command','Aether Lite.app','macOS browser'],
  ['Linux','Linux.zip','x86_64 or aarch64, glibc 2.28+, curl, tar, gzip, libgomp and a browser.','sh ./Aether-Research.sh','sh ./Aether.sh','xdg-open or open dist/index.html']
];
const available = new Set(release.sourceFiles);
export function sourceNote(text){
  const refs=new Set(text.match(/(?<![\w/])(?:bridge|src|tools|examples)\/[\w./-]+\.(?:json|py|cjs|js)\b/g));
  if(!refs.size)return '';
  const missing=[...refs].filter(file=>!available.has(file));
  return 'Working directory for relative paths · source/ in the checkout or a kit root containing bridge/.'+
    (missing.length?'\nAbsent from the reviewed checkout · '+missing.join(', ')+'. Check for these files in your distribution before using the example.':'')+'\n';
}
const paths = {
  checkoutInventory:{relativeTo:'source/',scope:'VERSION, JS, CJS, JSON and Python files under bridge, src, tools and examples for the reviewed source commit.',files:release.sourceFiles},
  versionFile:'source/bridge/VERSION',
  fromCheckout:{cli:'source/bridge/aether.cjs',engine:'source/src/chem.js',soc:'source/bridge/abinitio_soc.py',socInput:'source/examples/soc-crystal.json'},
  repositoryRoot:{detect:['pyproject.toml','source/bridge/aether.cjs'],readme:'docs/README.md',citation:'docs/CITATION.cff',pythonInstall:'python -m pip install .',pythonPackage:'source/python/src/aether/',paper:'source/paper/',sourceRoot:'source/'},
  sourceRoot:{cli:'bridge/aether.cjs',engine:'src/chem.js',scfRules:'src/scf-rules.js',researchMcp:'bridge/study_mcp.py',soc:'bridge/abinitio_soc.py',socInput:'examples/soc-crystal.json'},
  desktopRoot:{lite:'Aether/',research:'Aether-Research/',cli:'bridge/aether.cjs',engine:'src/chem.js',web:'dist/index.html',sdk:'bridge/sdk.py',socInput:null},
  kitRoot:{detect:['bridge/aether.cjs','src/chem.js'],sdk:'Check for bridge/sdk.py before using the kit wrapper.'},
  workingDirectory:'The current shell directory. Select a root by its files after extraction. Do not assume the archive filename matches its inner directory.'
};
const deps = {
  node:{recommended:'Node.js 22 or newer',tested:['24.24.0','26.13.0'],install:'https://nodejs.org/en/download',check:'node --version'},
  builtin:{methods:['rhf','mp2'],requires:['Node.js'],npmInstall:false,python:false},
  standardMcp:{requires:['Node.js'],cwd:'sourceRoot or kitRoot',command:'node bridge/aether.cjs mcp',pyscfOption:'--pyscf requires AETHER_PYSCF set to the absolute path of a Python interpreter with PySCF.'},
  kitSdk:{cwd:'kitRoot or desktopRoot with bridge/sdk.py',requires:['Python >=3.9','Node.js'],import:'from bridge import sdk'},
  research:{cwd:'repositoryRoot',requires:['Python >=3.10','numpy>=1.23','scipy>=1.9','pyscf>=2.14,<3'],install:'python -m pip install .',import:'import aether_research as ae',studyMcp:{cwd:'sourceRoot',command:'python -I -B bridge/study_mcp.py --root /private/studies'}},
  quantum:{cwd:'repositoryRoot',install:'python -m pip install ".[quantum]"',extra:['qiskit>=2.2,<3','qiskit-aer>=0.17,<1','qiskit-qasm3-import>=0.6,<1']},
  browser:{url:web+'Aether.html',requires:['JavaScript-enabled browser'],scope:'Browser-supported methods only.'}
};
const energy = description=>({type:'number',unit:'Ha',description});
const output = {
  energyUnit:'Ha',
  scope:'One successful built-in RHF or MP2 single point via node bridge/aether.cjs calculate',
  transport:{stdin:'One JSON object',stdout:'Result JSON',failure:'On a nonzero exit, inspect stderr for the error. A failed SCF can yield no stdout.'},
  report:'Require exit code 0, converged === true and finite energy. Report energy in Ha for the requested method. SCF convergence alone does not establish basis convergence or agreement with experiment.',
  missing:'Absent or null means unavailable or inapplicable. Never coerce it to zero. A numeric zero is a value.',
  fields:{
    energy:energy('Final total including nuclear repulsion. For RHF use scfEnergy, for MP2 use scfEnergy + correlationEnergy.'),
    scfEnergy:energy('Total at the SCF reference including nuclear repulsion.'),
    electronicEnergy:energy('Final total minus nuclearEnergy, including the MP2 correction when used.'),
    nuclearEnergy:energy('Nuclear repulsion already included in energy.'),
    correlationEnergy:{...energy('MP2 correlation correction, null for RHF.'),type:['number','null']},
    converged:{type:'boolean',description:'SCF convergence for this input.'},
    iterations:{type:'integer',description:'SCF iteration count.'},
    energies:{type:'array',items:energy('SCF total at each iteration, before any MP2 correction.')},
    'diagnostics.energyResidual':energy('Absolute SCF energy change.'),
    'diagnostics.densityResidual':{type:'number',unit:'dimensionless',description:'Largest absolute change of an AO density matrix element.'}
  }
};

export function installGuide(version){
  const {tag,desktopCommit,latestStable} = release;
  if(!/^v\d+\.\d+\.\d+(?:rc\d+)?$/.test(tag)||![release.commit,desktopCommit].every(s=>/^[a-f0-9]{40}$/.test(s)))
    throw Error('Invalid release metadata in tools/agent-release.json.');
  const prerelease=version.includes('rc');
  const verified=release.minimal.some(f=>f.path==='source/bridge/validation.cjs')&&release.minimal.every(file=>{
    if(!/^source\/(?:bridge\/(?:VERSION|aether\.cjs|validation\.cjs)|src\/[\w-]+\.js)$/.test(file.path))throw Error('Unexpected CLI file');
    const data=readFileSync(new URL('../'+file.path.slice('source/'.length),import.meta.url));
    return createHash('sha256').update(data).digest('hex')===file.sha256;
  });
  const commit=verified?release.commit:null;
  const standalone=generate();
  const singleFile={path:'aether-core.cjs',bytes:Buffer.byteLength(standalone),sha256:createHash('sha256').update(standalone).digest('hex'),
    scope:'Built-in molecular single points. No external engines, Python jobs or remote submission.',
    check:['node aether-core.cjs --version','node aether-core.cjs doctor','node aether-core.cjs self-test'],
    command:'node aether-core.cjs calculate',validation:'node aether-core.cjs validate',
    kit:'Aether-AI.zip',verifyKit:'node check-kit.cjs',installFromTrustedKit:'node check-kit.cjs --install AetherLocal',
    figures:'node aether-core.cjs export --figures figures < input.json',
    replay:'node check-kit.cjs --all',evidence:'VALIDATION.json',report:'validation.html'};
  const releaseUrl=repository+'/releases/tag/'+tag;
  const sourceZip=commit?repository+'/archive/'+commit+'.zip':null;
  const base=repository+'/releases/download/'+tag+'/';
  function asset(name){
    const info=release.assets[name];
    if(!info || !/^[a-f0-9]{64}$/.test(info.sha256) || !(info.bytes>0))throw Error('Missing release checksum for '+name);
    return {name,url:base+name,...info};
  }
  const assets=desktop.flatMap(([os,suffix,requires,researchEntry,liteEntry,liteRequires])=>[
    {os,edition:'Research',entry:researchEntry,requires,...asset('Aether-Research-'+suffix)},
    {os,edition:'Lite',entry:liteEntry,requires:liteRequires,...asset('Aether-'+(os==='Linux'?'Desktop-':'')+suffix)}
  ]);
  const downloads={tag,desktopCommit,desktopVersion:tag.slice(1),releaseUrl,sourceZip,repository,checksums:asset('SHA256SUMS'),assets,
    firstRun:'Extract the entire ZIP. Research downloads its runtime on first launch. Allow internet access and about 2 GB of free space.'};
  const clone=`git clone --single-branch --branch main --no-tags ${repository}.git Aether`;
  const files=verified?release.minimal.map(file=>({...file,
    rawUrl:`https://raw.githubusercontent.com/acdac318/Aether/${commit}/${file.path}`,
    apiUrl:`https://api.github.com/repos/acdac318/Aether/contents/${file.path}?ref=${commit}`})):
    [...new Set([...release.minimal.map(f=>f.path),'source/bridge/validation.cjs'])].map(path=>{
      const b=readFileSync(new URL('../'+path.slice('source/'.length),import.meta.url));
      return {path,bytes:b.length,sha256:createHash('sha256').update(b).digest('hex')};
    });
  if(verified)for(const file of files)if(!available.has(file.path.slice('source/'.length)))throw Error('Missing from release inventory '+file.path);
  const quickStart={workingDirectory:'source/',runtime:'node',command,checkRuntime:deps.node.check,clone:verified?clone:null,enter:'cd Aether/source',
    checkout:commit?'git checkout --detach '+commit:null,versionCommand:'node bridge/aether.cjs --version',expectedVersion:version,
    verify:'git rev-parse HEAD',bash,powershell,stdin:'smokeTest.input',stdout:'JSON'};
  const install={name:'Aether',browserFallback:browserRoute,offlineKit:{url:offlineKit,verify:singleFile.verifyKit,figures:singleFile.figures},
    repository,defaultBranch:'main',repositorySourceRoot:'source/',readme:paths.repositoryRoot.readme,
    cli:paths.fromCheckout.cli,engine:paths.fromCheckout.engine,sourceZip,quickStart,smokeTest:tests[0],singleFile,
    alternatives:[
      browserRoute,
      {url:offlineKit,action:'Use a browser download if terminal DNS fails. Extract into a shared folder and run node check-kit.cjs with Node.js 22+.'},
      {detect:paths.kitRoot.detect,action:'Check the current folder and its source/ directory for a local copy. Record its actual version.'},
      {path:singleFile.path,action:'Use the matching standalone engine. Verify SHA-256, run doctor and self-test, then calculate.'},
      ...(commit?[
      {sourceZip,action:'Extract and enter source/ inside the directory containing pyproject.toml.'},
      {clone,action:'Run in a fresh parent folder. Check the commit before running the CLI.'},
      {commit,action:'If DNS lookup fails in the terminal, use a GitHub connector to fetch each exact path and ref from MINIMAL_RUNTIME.json. Verify every digest.'},
      {manifest:web+'MINIMAL_RUNTIME.json',action:'Use pinned raw URLs or GitHub Contents API, preserve paths and verify hashes.'},
      ]:[]),
      {url:deps.browser.url,action:'Use the browser workspace when supported and authorized.'},
      {action:'Report the failed step and exact error with secrets removed. Never substitute reference values for a run.'}
    ],references:Object.fromEntries([...Object.keys(index).slice(1),'CAPABILITIES.json','METHODS.json','AI_QUICKSTART.md'].map(name=>[name,web+name]))};
  const snapshot={version,commit};
  const records={
    'INSTALL.json':install,'DOWNLOADS.json':downloads,
    'VERSION.json':{software:'Aether',prerelease,latestStable,cliReportedVersion:version,engine:'Aether built-in',runtime:'Node.js',
      versionCommand:quickStart.versionCommand,workingDirectory:quickStart.workingDirectory,versionFile:paths.versionFile,
      scope:'Source CLI. Record the Aether version, git rev-parse HEAD and node --version separately. See DOWNLOADS.json for desktop release provenance.'},
    'FILEMAP.json':paths,'DEPENDENCIES.json':deps,'OUTPUT_SCHEMA.json':output,
    'SMOKE_TESTS.json':{command,workingDirectory:'source/',tests,check:'Run each input via JSON stdin. Require exit 0 and SCF convergence. Compare each expected energy using absolute tolerance in Ha.'},
    'MINIMAL_RUNTIME.json':{scope:'Only the two built-in H2 CLI smoke tests. Other operations may load more files.',workingDirectory:'source/',files,singleFile,
      instructions:commit?'Write raw bytes under each path in a new directory. For apiUrl request Accept: application/vnd.github.raw+json or decode the response content from base64. Check bytes and SHA-256 before execution. Abort on any mismatch.':'Local build. Use aether-core.cjs or the local source files. No remote commit has been verified for this build.'}
  };
  const docs=Object.fromEntries(Object.entries(records).map(([name,value])=>[name,{...snapshot,...value}]));
  const status=prerelease?'pre-release':'stable release';
  const quick=`## Choose the available route

${browserFirst}

## First calculation from a clean folder

Aether ${version} (${status}). The built-in RHF and MP2 examples need only Node.js. Use Node.js 22 or newer. ${sourceZip?'[Source ZIP]('+sourceZip+')':'Local build'} · [Other downloads](./DOWNLOADS.json) · [Installation record](./INSTALL.json)

If you have the single-file build, compare its SHA-256 with INSTALL.json. Run ${singleFile.check.join(', then ')}. Use node aether-core.cjs calculate with the same JSON input. ${commit?'A GitHub connector can retrieve the exact paths at the commit in MINIMAL_RUNTIME.json. Verify all hashes.':'This is a local preview. No published source revision is claimed.'}

${commit?'From a fresh parent folder with Git installed, run these commands in order.':'For a source checkout, start in the directory containing bridge/.'}

    node --version
    ${commit?[clone,quickStart.enter,quickStart.checkout,quickStart.verify].join('\n    '):'# Start in the existing directory containing bridge/.'}
    ${quickStart.versionCommand}

Expect Aether ${version}${commit?' at commit '+commit:''}. If using the ZIP, extract it and enter source/ inside the folder containing pyproject.toml. Skip the Git checks.

In that source directory run **one** of the following commands for neutral singlet H2 at 0.74 Å.

Bash or zsh

    ${bash}

PowerShell

    ${powershell}

Check for exit status 0, converged=true and energy within 1e-8 Ha of ${tests[0].expected.energy} Ha. Record the input, SCF iterations, total energy, Aether version, commit and Node.js version. On failure report stderr with any credentials removed. Read [OUTPUT_SCHEMA.json](./OUTPUT_SCHEMA.json) for the MP2 energy convention.

## Set up the research client`;
  return {docs,index,quick,status,browserFirst,browserRoute,offlineKit};
}

export function installHTML(setup,esc){
  const {docs,index,status}=setup;
  const {version,commit,quickStart:q,sourceZip,singleFile}=docs['INSTALL.json'];
  const {assets,checksums,firstRun,releaseUrl,tag,desktopCommit}=docs['DOWNLOADS.json'];
  const {latestStable}=docs['VERSION.json'];
  const {node}=docs['DEPENDENCIES.json'];
  const pre=(name,s)=>`<pre data-command="${name}"><code>${esc(s)}</code></pre>`;
  const zip=a=>`<a href="${a.url}">${a.edition} ZIP</a><br><code>${a.entry}</code>`;
  return `<section class="setup">
<p>Aether is open-source quantum chemistry software for molecules and materials. You can run the starter calculation without installing a desktop app.</p>
<h2 id="browser">Restricted AI environments</h2>
<p>Desktop download blocked or terminal DNS failed? Open the workspace in an interactive browser. For a user-supplied structure, <a href="#plans">build a calculation link</a>. After a single point, save the orbital PNG and SCF SVG from Individual files.</p>
<p><strong><a id="run-browser-h2" href="${browserRun}" target="_blank" rel="noopener">Run H₂ in the browser · RHF/STO-3G · 0.74 Å</a></strong></p>
<p>Open the full URL in a JavaScript browser, including <code>#run=H2/rhf:sto-3g</code>. The solver starts automatically. This example uses a neutral singlet. For a different request, open <a href="${web}Aether.html">the workspace</a> and use the requested settings.</p>
<ol>
<li><strong>Switch tools.</strong> If Git reports <code>Could not resolve host</code>, <code>ENOTFOUND</code> or <code>EAI_AGAIN</code>, the terminal may lack DNS even when the browser works. Stop retrying Git, raw URLs and the GitHub API from that terminal. Use an interactive browser in a fresh tab.</li>
<li><strong>Read the calculation.</strong> Wait for <b>Research record</b>. If the panel closed, use <b>Tasks → Calculation plan → Open result</b>. Check the method, geometry, SCF status, iterations and total energy in Ha. For the raw record select <b>${browserRoute.save}</b>.</li>
<li><strong>Verify the result.</strong> Check <code>complete</code>, <code>rows[0].ok</code> and <code>rows[0].converged</code>. Report <code>rows[0].energyHa</code> and <code>rows[0].iterations</code>. Keep <code>plan</code> and <code>rows[0].scfHa</code>. Browser H₂ lies along x. The CLI example lies along z at the same separation.</li>
</ol>
<p><strong>Save Transparent PNG and SCF · SVG in Research record.</strong> <a href="#plans">Build a link for another molecule</a>. For offline export, <a href="#offline">Use the offline kit</a> with Node.js 22+ even if the terminal has no network. If the browser and terminal have separate filesystems, use an approved file transfer or request the ZIP as an attachment.</p>
<p><strong>Only search or page text available?</strong> A readable guide cannot run JavaScript. Check for an existing local copy first. If you have no execution tool, give the user the runnable link above and request the downloaded JSON. State which outputs are still missing. Never present an example value as a measurement or substitute a simpler method.</p>
<nav aria-label="Setup"><a href="./INSTALL.json">INSTALL.json</a><a href="#downloads">Downloads</a><a href="#paths">Working directories</a><a href="#output">Results</a><a href="#files">Agent files</a><a href="#reference">Reference</a></nav>
<h2>Run your first calculation from source</h2>
<p>Use the built-in engine with <a href="${node.install}">Node.js 22 or newer</a>. No npm install, Python, quantum hardware or desktop kit is required for this test.</p>
<p><a href="${repository}">GitHub</a> · ${sourceZip?'<a href="'+sourceZip+'">Source ZIP</a>':'Local build'} · ${version} (${status}). ${latestStable?'Stable release '+esc(latestStable)+'.':'No stable release is listed for this snapshot.'}</p>
<h3>1. Get Aether</h3>
<p>${commit?'In a new folder run the following in Bash, zsh or PowerShell. If Git is unavailable, extract the source ZIP, enter <code>source/</code> beside <code>pyproject.toml</code> and skip the Git commands.':'This local preview is separate from the published release. Start in the folder containing <code>bridge/</code> or use the standalone engine below.'}</p>
${pre('clone',[q.checkRuntime,...(commit?[q.clone,q.enter,q.checkout,q.verify]:[]),q.versionCommand].join('\n'))}
<p>From <code>source/</code>, <code>node bridge/aether.cjs --version</code> prints <strong>${version}</strong>. From the repository root, use <code>node source/bridge/aether.cjs --version</code>. ${commit?'Record commit <code>'+commit+'</code> alongside the Aether and Node.js versions.':''}</p>
<h3>2. Run H₂ at 0.74 Å</h3>
<p>Stay in <code>Aether/source/</code>. Run one of these commands to send the same neutral singlet geometry to RHF/STO-3G. The CLI reads JSON on standard input.</p>
<strong>Bash or zsh</strong>${pre('bash',q.bash)}
<strong>PowerShell</strong>${pre('powershell',q.powershell)}
<h3>3. Check the actual result</h3>
<p>Require exit code 0, <code>converged: true</code> and <code>energy</code> within 10<sup>−8</sup> Ha of <strong>−1.11675930737 Ha</strong>. Report the input, iterations, convergence and computed total. If execution fails, report the step and sanitized error. Never fill in a measurement from this example.</p>
<p><a href="./SMOKE_TESTS.json">RHF and MP2 test inputs</a> · <a href="./OUTPUT_SCHEMA.json">How to read the output</a></p>
<h2 id="downloads">Download Aether</h2>
<p>For command-line work, use ${sourceZip?'<a href="'+sourceZip+'">the source archive</a>':'your local checkout'}. Desktop downloads correspond to <a href="${releaseUrl}">${tag}</a>${commit && desktopCommit!==commit?' and come from a different commit':''}. Choose Research for managed Python and quantum tools, or Lite for the local browser workspace. ${firstRun}</p>
<table><thead><tr><th>System</th><th>Research</th><th>Lite</th></tr></thead><tbody>
${desktop.map(([os])=>`<tr><th scope="row">${os}</th>${assets.filter(a=>a.os===os).map(a=>`<td>${zip(a)}</td>`).join('')}</tr>`).join('\n')}
</tbody></table>
<p>Before opening an archive, compare its SHA-256 with <a href="${checksums.url}">SHA256SUMS</a>. See <a href="./DOWNLOADS.json">desktop requirements and digests</a> for CPU and OS details.</p>
<h2 id="offline">Offline calculation and image export</h2>
<p>Download <a download href="${offlineKit}">Aether-AI.zip</a> with the browser, or use a trusted copy already on disk. Extract the entire ZIP into a new folder. Enter the folder containing <code>check-kit.cjs</code>. Use Node.js 22 or newer. No Git, npm, Python or desktop runtime is required.</p>
<p>Run <code>node check-kit.cjs</code> first. Stop if verification fails. The supplied <code>input.json</code> is the H₂ example. For a different supported molecular single point supply your own input JSON. Choose a new output folder for each run.</p>
<strong>Bash or zsh</strong>${pre('kit-bash','node aether-core.cjs calculate < input.json\n'+singleFile.figures)}
<strong>PowerShell</strong>${pre('kit-powershell','Get-Content -Raw input.json | node aether-core.cjs calculate\nGet-Content -Raw input.json | node aether-core.cjs export --figures figures')}
<p>Return <code>figures/homo.png</code> (transparent molecular orbital), <code>figures/scf.svg</code> and <code>figures/result.json</code>. Identical SCF energies give a flat trace. Keep the actual data.</p>
<h3>Single-file engine</h3>
<p><a download href="./aether-core.cjs">Standalone engine</a> · <a download href="./Aether-AI.zip">Offline AI kit</a> · <a href="./validation.html">Validation Center</a> · <a href="./VALIDATION.json">Case data</a></p>
<p>Use Node.js 22 or later. Compare the standalone file against the SHA-256 in <a href="./INSTALL.json">INSTALL.json</a> before execution. In a trusted, extracted kit, <code>node check-kit.cjs --install AetherLocal</code> installs the solver in a new folder and runs diagnostics and four calculations on that copy.</p>
<pre>${singleFile.sha256}
${singleFile.check.join('\n')}
node aether-core.cjs capabilities
node aether-core.cjs calculate &lt; input.json
node aether-core.cjs validate &lt; input.json
node aether-core.cjs benchmark</pre>
<p>In PowerShell use <code>Get-Content -Raw input.json | node aether-core.cjs calculate</code>. Only built-in molecular single points run in this file. For a reproducible bundle pipe the input to <code>node aether-core.cjs export --publication</code>, then run <code>node aether-core.cjs verify publication</code> and <code>node aether-core.cjs reproduce publication</code>.</p>
<h3>When the full source is needed</h3>
<ol>${commit?`<li>If GitHub works in a browser, download the source ZIP there. Use Git only when available in your terminal.</li>
<li>With a GitHub connector, request the files in <a href="./MINIMAL_RUNTIME.json">the minimal file manifest</a> from <code>acdac318/Aether</code> at commit <code>${commit}</code>. Preserve the exact paths and verify each SHA-256. Listing tools alone cannot verify a calculation.</li>`:''}
<li>Look for an existing local copy using the paths below. Verify its version and run the test.</li>
<li>If local execution is unavailable, try the <a href="${web}Aether.html">web workspace</a> for supported methods. State which environment ran the calculation. If none works, explain the blocker.</li></ol>
<h2 id="paths">Choose the working directory</h2>
<table><thead><tr><th>Location</th><th>How to recognize it</th><th>What to run here</th></tr></thead><tbody>
<tr><td>Repository root</td><td><code>pyproject.toml</code> and <a href="${repository}/blob/${commit||'main'}/docs/README.md">docs/README.md</a></td><td>Install the Python research package here.</td></tr>
<tr><td>Source root</td><td><code>source/</code> inside the repository</td><td>Run commands starting with <code>node bridge/</code> or <code>python bridge/</code>. Find the engine in <code>src/chem.js</code>.</td></tr>
<tr><td>Kit or desktop root</td><td>Extracted folder containing <code>bridge/aether.cjs</code> and <code>src/chem.js</code> directly</td><td>Run the same Node command here. Use the Python wrapper only if <code>bridge/sdk.py</code> exists.</td></tr>
</tbody></table>
<p>For example, the spin–orbit calculation needs both <code>source/bridge/abinitio_soc.py</code> and <code>source/examples/soc-crystal.json</code>. Run it from <code>source/</code> in the checkout. The desktop ZIP omits the sample input. Check <a href="./FILEMAP.json">the source inventory</a> before using optional kit examples.</p>
<h3>Optional tools</h3>
<p>For the standard Model Context Protocol server, run <code>node bridge/aether.cjs mcp</code> from the source or kit root. For PySCF and periodic NEO, activate a Python 3.10+ virtual environment and run <code>python -m pip install .</code> at the repository root. Import <code>aether_research</code>. The PyPI package named <code>aether</code> is unrelated. For Qiskit and Aer use <code>python -m pip install ".[quantum]"</code> there.</p>
<h2 id="output">Read a single-point result</h2>
<p>For built-in RHF and MP2, <code>energy</code> is the final total in hartree, including nuclear repulsion. At MP2, <code>scfEnergy</code> is the reference and <code>correlationEnergy</code> is the correction already included in the total. An absent or null value differs from a measured zero.</p>
<p>Check <code>converged</code>, <code>iterations</code> and both residuals in <code>diagnostics</code>. A failed run may have only an error on stderr. SCF convergence alone gives no basis-set or physical convergence guarantee.</p>
<h2 id="files">Machine-readable setup</h2>
<dl>${Object.entries(index).map(([name,label])=>`<dt><a href="./${name}">${name}</a></dt><dd>${label}</dd>`).join('\n')}</dl>
<h2>Choose a method</h2>
<p><a href="./METHODS.json">Methods and sample inputs</a> · <a href="./CAPABILITIES.json">Tools and arguments</a> · <a href="./AI_QUICKSTART.md">First study</a> · <a href="./RESEARCH_GUIDE.md">Research guide</a> · <a href="./llms.txt">Documentation index</a> · <a href="./aether-ai.txt">Full manual</a></p>
</section>`;
}
