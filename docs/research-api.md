# Research log and the shared queue

Run checkout commands from `source/` unless specified otherwise.

For paired H/D calculations, local CPU budgets, SCF recovery and time profiles, see [Local calculations and shared Study records](study-runtime.md).

Use **Aether Research → Research → Research log**. The browser, MCP and Python clients connect to the same local Job Center. A standalone HTML tab can draw and export but has no Job Center session. The private URL grants control of the configured engines. Keep it out of prompts, shared files, repositories and screenshots. Open a fresh session to rotate it.

## Connect

Start `Aether-Research.cmd` or `node bridge/research.cjs`. Select the optional licensed local ORCA with `--orca`. For Gaussian and manually configured interpreters use `node bridge/jobs.cjs --gaussian --orca --pyscf <absolute-python>`. Choose engines you own and want to enable. The larger Windows Complete download prepares Psi4 locally. In the normal Research launcher, PySCF and configured Psi4 appear in the same queue. Direct jobs.cjs uses a temporary folder unless AETHER_PROJECT is set.

Set `AETHER_PROJECT` before launch to a private folder dedicated to the current study. Research defaults to the workspace subdirectory of AETHER_CACHE, or ~/.aether/workspace. Keep one server per project. Inputs, results and notes are local, unencrypted files. AETHER_MAX_HOURS sets the operator ceiling on cumulative local job wall time for a new project, default 168. The client can lower it. Hardware limits and the 75% installed-memory rule also apply. Memory values are requests to the engine, not OS-enforced limits. No external submission method is available in this session.

Use the same machine for the client and set `AETHER_SESSION` in its environment to the private URL from the server terminal. The following PowerShell 7 commands prompt for the URL without echoing it.

```powershell
$env:AETHER_SESSION = Read-Host 'Private Aether URL' -MaskInput
'{"op":"inspect"}' | node bridge/aether.cjs session
'{"op":"snapshot"}' | node bridge/aether.cjs session
```

Configure the local MCP client with `node` and the absolute path of `bridge/aether.cjs` followed by `mcp` and `--project`. Pass the environment variable privately to the MCP process. The tool `aether_session` takes the same JSON as the CLI. The default stateless tools remain available. The optional standalone `mcp --pyscf` retains its smaller sandbox limits. The paired API follows Job Center validation, including its 512-atom input ceiling, hardware checks and tighter method-specific limits. Python SDK and example

## Operations

Inspect the operation manifest first. Use `preflight` before `submit`. These use the same spec as Job Center. The estimate includes basis size, suggested memory and scratch, comparison with memory requested, and median time only if prior uncached jobs have the same elements in order, engine, method, task, basis and CPU count. Geometry and detailed settings can change timing, so treat this as a rough estimate.

```json
{"op":"preflight","spec":{"name":"Hydrogen","engine":"pyscf","task":"sp","method":"rhf","basis":"sto-3g","atoms":[{"el":"H","x":0,"y":0,"z":0},{"el":"H","x":0,"y":0,"z":0.74}],"charge":0,"multiplicity":1,"cores":1,"memoryMB":1024}}
```

* `submit` returns the ID immediately. Inspect `snapshot`, `tail`, `log`, `result` or `validate` by ID. `compare` accepts an array of ids and an optional reference energy in Hartree. It checks geometry, atom order, charge and spin. Its cross-engine flag identifies comparable labels. Verify grid, basis definitions, Hamiltonian, solvent and frozen core yourself. The range is a sensitivity measure, not a confidence interval.
* `workflow` takes a name and a list of nodes with key, spec, after (keys), when, and useGeometry. Dependencies are acyclic. The first parent supplies coordinates and frequencies. Conditions are success, failed, minimum, imaginary and always. Unknown frequencies do not pass either frequency test. A sign test does not establish stationarity or a particular transition state. The reaction check offers a separate test.
* `revise` takes a workflow id, key and spec. It resets that node and downstream consumers. `retryFailed` requeues failed or interrupted steps, along with branches skipped because of failure. Submitted work runs in a single local queue with at most 12 pending items. Very large plans are also limited by request size (8 MiB on the Job Center and 2 MiB over the CLI). For approved Python and ASE adapters, use `packageLimits` to match key, SHA-256 and kind before `packageRun`. That operation uses the operator’s per-version limits over HTTP, paired MCP and CLI.
* `note` takes kind, title and text. `search` finds matching notes and job summaries. `export` and the GUI study ZIP preserve typed inputs, results and the plan. The replay script resubmits the recorded inputs only when called with --run. It does not install engines or recreate original binary checkpoints.
* `figure` accepts a molecule, numeric rendering options and format svg, pdf or png. Session PNG previews are bounded to 8 million pixel samples. `sketch` returns the graph, SVG and MOL for a formula. `adaptive`, `propose` and `dispatch` prepare scans, rank candidate coordinates and assess compute sites. No generated scripts run automatically.

The UI refreshes roughly every 1.2 seconds while open. Reopen the server with the same project to inspect saved work. Interrupted jobs require explicit resumption under a new ID. A generic resume recomputes the job. For stateful restart, use an available verified ORCA checkpoint or the separate adaptive scan ledger. Keep project folders and engine scratch private. A SHA-256 check detects result file changes but is not an authentication mechanism.
## Independent reviews

Ask each reviewer to request `blindCase` with the same completed job ID. It returns the input, result, checks and a digest. The reviewers can use separate clients and models. Each calls `review` with id, the supplied digest, reviewer name, text and a verdict of accept, revise or reject. `reviews` reports only the count until there are two distinct names. It then shows both reviews and flags disagreement. The result hash prevents accidentally comparing different versions. Names are self-declared. This is a blind collection workflow, not proof of independence or authentication. The local files remain accessible to the machine owner. No requests are sent to model providers by this feature.
