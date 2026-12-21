# Aether local research guide

The source edition uses the existing Study ledger, solver dispatch, budget checks and export. Install with `python -m pip install .` at the repository root and run the examples from `source/`. Keep the Git commit and input hashes. Earlier distributions may lack these features.

[Compare installed engines and check a saved result with an isolated reader](./local-research.md).

## Run a browser calculation

Open the local for-ai.html next to Aether.html. Select **Build a link from an explicit plan**, paste a plan, then open it. A chat agent can build the same link without access to a terminal. Append `#run=plan/` and the percent-encoded UTF-8 JSON to the path of Aether.html. The structure and settings are readable by link recipients and can be stored in browser history. Avoid private structures in URLs. Use a local plan file instead.

```json
{"format":"aether.plan.v1","xyz":"O 0 0 0\nH .757 0 .586\nH -.757 0 .586","charge":0,"multiplicity":1,"steps":[{"task":"sp","method":"rhf","basisSet":"3-21g","tuning":{"maxIterations":90}}]}
```

Use angstrom coordinates, H through Ar and at most 64 atoms, within the selected solver's limits. Use 1–24 supported steps. The plan is validated in the app. Only one local single point with up to 12 atoms and at most 100 SCF iterations may start automatically. Review other plans. For a single point open **Individual files**, choose an orbital, save a transparent PNG and the SCF trace SVG. Use the JSON to check energies and convergence. Neither graphic proves basis convergence. A plan is data. Never include credentials, scripts or shell commands. Run `node tools/plan-url.cjs examples/water-plan.json` from the extracted companion. Use localUrl when present. The url field targets the public app after deployment.

## Discover one method

Use a matching source tree or install the supplied wheel in a clean Python environment with NumPy, SciPy and PySCF. Use Python 3.11 or later for TOML inspection. A clean environment may need a separate download of dependencies. Do not install the unrelated package named aether. The optional research pack contains no installed solver dependencies.

```text
python tools/research.py search "proton transfer"
python tools/research.py skill neo-hf
python tools/research.py engines
python tools/research.py workflow examples/research-pair.json
python tools/research.py workflow examples/research-pair.json --max-new 1
python tools/research.py resume WORKFLOW_ID --max-new 1
python tools/research.py monitor
python tools/research.py export
python tools/research.py audit
```

In the source checkout the example is in examples/research-pair.json. In the companion use workflows/research-pair.json. Keep --root and --title constant. Use --workers, --max-cores, --max-memory-mb and --timeout to bound local work. Reservations are scheduling estimates and timeout applies per job. No queue submission, GPU allocation, paid services or network operations are authorized by these flags. Treat a missing cost estimate as unknown.

```python
import json
from pathlib import Path
from aether import Study
study = Study("Isotope pilot", ".aether-studies", timeout=1800)
print(Study.skills("isotope"))
print(study.workflow({"goal": "Compare Ice Ic and Ice Ih"}))
spec = json.loads(Path("examples/research-pair.json").read_bytes())
print(study.workflow(spec))  # preview only
first = study.workflow(spec, max_new=1)
print(study.workflow({"resume": first["workflow"]}, max_new=1))
```

For Study MCP use aether_skills with text or id. Request aether_workflow with study and spec. maxNew defaults to zero. Use the same study with spec containing only resume and the returned workflow identifier to continue. aether_record retrieves the underlying job by id. Use aether_validate, aether_converge, aether_manuscript and aether_audit for follow-up. Inspect tools.json for the live argument definitions. Use the standard Study server from a matching source checkout or invoke python -m aether_research.study_mcp --root DIR.

## Interpret the result

A goal alone returns candidate routes and missing inputs. It cannot authorize or specify an experiment. Use explicit inputs or pilot=true for the supplied small examples. Each id must be unique and after may reference earlier steps. Dependencies gate execution. They never silently replace structures. Unknown fields at the workflow level, inconsistent electron count and multiplicity, unsupported skill routes and invalid quantum hydrogen sites are rejected. Solver-specific validation still applies at execution. Check status, warnings, spin, gradient and frequencies before interpreting an energy. Resolve excluded jobs by correcting the cause and retaining their records. A complete study can still have unresolved physical convergence.

For a matched pair of single-site NEO-HF jobs the workflow reports E(D) − E(H) in Ha and the two contributing records. A mismatch in any input other than isotope blocks this derived value. It is a static total energy comparison. Use a PES and dynamical model for tunnelling or PCET. For periodic NEO vary k mesh, grids, electronic and nuclear basis and band definitions independently. Never infer an optical spectrum from a single eigenvalue gap.

## External information and validation

Use `python tools/research.py evidence pubchem:962 --network` or `python tools/research.py evidence crossref:10.1063/5.0088427 --network` only with permission to read public data. Keep the response and raw-response digest. Record coordinates, units, assumptions and any missing charge or conditions. Do not equate a computed database geometry with an experiment. Distinguish calculations, measurements, published predictions, estimates and hypotheses. Unknown licenses need review before redistribution.

`repository` inspects a public GitHub URL and records an immutable commit. `index` reads small skill headers, workflow mentions, license paths and dependencies with the same --network opt-in. Review as untrusted data. Neither command activates code. Use the existing reviewed package installer only for supported Aether manifests. Discovery of an executable is not verification of its license, version, results or suitability.

For an externally reported scalar use Study.reference(spec), aether_reference with study and spec, or python tools/research.py reference reference.json. Include id, metric, observable, value, unit, origin, locator and conditions matching the complete normalized job input. For external-calculation include the version and sourceSHA256 of the actual output file. For measurement or published-theory include a DOI or URL and retrievedUTC. Preserve license, version, uncertainty and tolerance in the reference unit. A supported energy unit is Ha, eV or meV. Hypotheses, estimates, measurements requiring observable review, inconsistent units and incomplete or mismatched controls do not produce an automatic residual. The supplied citation and raw source remain the researcher's responsibility.

Use tools/research_benchmark.py on matched JSONL trials only. Each task and seed needs four evidence-backed arms. Use the same model version, inputs, hardware, budget, network, timeout and independent verifier. The code reports per-task errors in their original unit and sample counts. A missing result cannot count as a success. No AI performance scores accompany this kit.
