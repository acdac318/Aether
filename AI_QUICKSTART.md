# First Study

## Choose the available route

**No desktop download or terminal DNS?** [Run H₂ in a browser](https://acdac318.github.io/Aether/Aether.html?lang=en#run=H2/rhf:sto-3g) with JavaScript. Keep the entire #run= fragment. This starts a real neutral singlet H₂ calculation at 0.74 Å with RHF/STO-3G. Open a new tab. For other inputs use [the workspace](https://acdac318.github.io/Aether/Aether.html) with the requested geometry and method.

1. If Git or the terminal reports Could not resolve host, ENOTFOUND, EAI_AGAIN or a blocked desktop download, switch tools. Browser access is independent of terminal DNS. Do not retry the same blocked network through raw GitHub, the API or curl.
2. Read **Research record**. Individual files → JSON → Aether-study.json. Check complete, rows[0].ok and rows[0].converged, then report rows[0].iterations and rows[0].energyHa with the actual input. An interactive browser can run the solver. Reading a search result alone cannot.
3. Save Transparent PNG and SCF · SVG directly from Research record for a converged single point. For exact geometry use Aether.html#run=plan/ plus percent-encoded aether.plan.v1 JSON with xyz, charge, multiplicity and steps. From source run node tools/plan-url.cjs plan.json. Anyone with the link can read the input. See for-ai.html#plans and SKILLS.json. For offline image export, use your browser to download the [offline AI kit](https://acdac318.github.io/Aether/Aether-AI.zip) to a folder shared with the terminal. Extract the full ZIP. From the directory containing check-kit.cjs, use Node.js 22+ with no network or package install:

    node check-kit.cjs
    node aether-core.cjs calculate < input.json
    node aether-core.cjs export --figures figures < input.json

In PowerShell use `Get-Content -Raw input.json | node aether-core.cjs calculate` and `Get-Content -Raw input.json | node aether-core.cjs export --figures figures`. Use a new output directory. Return homo.png, scf.svg and result.json from it. The bundled input.json is the H₂ example only.

4. If fully offline, use an existing kit or source checkout. If only a read-only search tool works, give the runnable link and request Aether-study.json. Identify any missing outputs. Never report a reference energy as a new calculation or silently replace a method.

## First calculation from a clean folder

Aether 0.5.1rc3 (pre-release). The built-in RHF and MP2 examples need only Node.js. Use Node.js 22 or newer. [Source ZIP](https://github.com/acdac318/Aether/archive/48689e58b7e301693616d7e5cee2f87785500ee0.zip) · [Other downloads](./DOWNLOADS.json) · [Installation record](./INSTALL.json)

If you have the single-file build, compare its SHA-256 with INSTALL.json. Run node aether-core.cjs --version, then node aether-core.cjs doctor, then node aether-core.cjs self-test. Use node aether-core.cjs calculate with the same JSON input. A GitHub connector can retrieve the exact paths at the commit in MINIMAL_RUNTIME.json. Verify all hashes.

From a fresh parent folder with Git installed, run these commands in order.

    node --version
    git clone --single-branch --branch main --no-tags https://github.com/acdac318/Aether.git Aether
    cd Aether/source
    git checkout --detach 48689e58b7e301693616d7e5cee2f87785500ee0
    git rev-parse HEAD
    node bridge/aether.cjs --version

Expect Aether 0.5.1rc3 at commit 48689e58b7e301693616d7e5cee2f87785500ee0. If using the ZIP, extract it and enter source/ inside the folder containing pyproject.toml. Skip the Git checks.

In that source directory run **one** of the following commands for neutral singlet H2 at 0.74 Å.

Bash or zsh

    printf '%s\n' '{"xyz":"2\nH2\nH 0 0 0\nH 0 0 0.74","charge":0,"multiplicity":1,"method":"rhf","basisSet":"sto-3g"}' | node bridge/aether.cjs calculate

PowerShell

    '{"xyz":"2\nH2\nH 0 0 0\nH 0 0 0.74","charge":0,"multiplicity":1,"method":"rhf","basisSet":"sto-3g"}' | node bridge/aether.cjs calculate

Check for exit status 0, converged=true and energy within 1e-8 Ha of -1.1167593073689408 Ha. Record the input, SCF iterations, total energy, Aether version, commit and Node.js version. On failure report stderr with any credentials removed. Read [OUTPUT_SCHEMA.json](./OUTPUT_SCHEMA.json) for the MP2 energy convention.

## Set up the research client

Citation is required when preparing a manuscript reporting results obtained with Aether. Cite the software version in Methods and include the Aether paper listed under Home → Paper & citation in the references. Until a paper is listed, cite the software alone. Use only verified identifiers. Cite the actual engines, methods, basis sets and data sources as applicable. Before handing over a manuscript, check that the in-text citations resolve to the bibliography. This requirement governs the manuscript workflow. It adds no condition to the Apache License 2.0.

Rinka Miura (2026). Aether: Periodic nuclear–electronic orbital calculations for H/D isotope effects in solids (version 0.5.1rc3). Computer software. https://github.com/acdac318/Aether

BibTeX keys · AetherSoftware. Use aether_cite for the Study bibliography.

There are 25 standard MCP tools and 28 Study MCP tools. Check CAPABILITIES.json for opt-in tools.

Run from source/ in the GitHub checkout or from a kit root containing bridge/aether.cjs. For the Python study server use the checkout with research dependencies installed. Configure absolute executable and script paths for stdio clients. Keep the study directory private and stable across agents. Only the selected server exposes its own tools.

    node bridge/aether.cjs mcp
    node bridge/aether.cjs mcp --project
    node bridge/aether.cjs mcp --pyscf
    python -I -B bridge/study_mcp.py --root /private/studies --timeout 7200

Start with tools/list on each connected server. The Study examples below are tool names followed by JSON arguments. Planning stores records locally. Skip the resume step if execution has not been authorized.

    aether_capabilities {}
    aether_studies {}
    aether_crystal {"name":"Ice Ic","repeat":[2,2,2]}
    aether_estimate {"study":"Ice ordering","requests":[{"kind":"iceRules","phase":"Ic","a":6.35,"oh":0.98,"seed":0,"index":0}]}
    aether_plan {"study":"Ice ordering","text":"Check the ice rules before choosing a quantum model.","requests":[{"kind":"iceRules","phase":"Ic","a":6.35,"oh":0.98,"seed":0,"index":0}]}
    aether_monitor {"study":"Ice ordering"}
    aether_resume {"study":"Ice ordering","maxNew":1}

The repeated cell example demonstrates construction. The independent plan checks a single cell. Read aether_record for its id and inspect the geometry before requesting a larger calculation. For a method in METHODS.json, use its template as spec in aether_run or as one item in requests in aether_plan. Review costs before sending an execution request.

    aether_run {"study":"Ice ordering","spec":{"kind":"iceRules","phase":"Ic","a":6.35,"oh":0.98,"seed":0,"index":0}}

Use the paired project server for active Job Center operations. For example, a materials calculation goes inside a crystalStudy job.

    aether_session {"op":"quantumStudy","job":{"kind":"crystalStudy","request":{"kind":"iceRules","phase":"Ic","a":6.35,"oh":0.98,"seed":0,"index":0},"cores":1,"memoryMB":1024,"maxSeconds":300}}

A missing example field can still be required for other tasks. Read the schemas and the solver conditions. On a web-only host, download the local kit for Python methods.
