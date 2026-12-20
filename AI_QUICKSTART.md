# First Study

Citation is required when preparing a manuscript reporting results obtained with Aether. Cite the software version in Methods and include the Aether paper listed under Home → Paper & citation in the references. Until a paper is listed, cite the software alone. Use only verified identifiers. Cite the actual engines, methods, basis sets and data sources as applicable. Before handing over a manuscript, check that the in-text citations resolve to the bibliography. This requirement governs the manuscript workflow. It adds no condition to the Apache License 2.0.

Rinka Miura (2026). Aether: Periodic nuclear–electronic orbital calculations for H/D isotope effects in solids (version 0.5.1rc3). Computer software. https://github.com/acdac318/Aether

BibTeX keys · AetherSoftware. Use aether_cite for the Study bibliography.

There are 25 standard MCP tools and 21 Study MCP tools. Check CAPABILITIES.json for opt-in tools.

Run from the kit root. Configure absolute executable and script paths for stdio clients. Keep the study directory private and stable across agents. Only the selected server exposes its own tools.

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
