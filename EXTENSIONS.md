# Install and call external methods

Use a full Python 3.12+ installation with pip, venv, ensurepip and Tk and Node.js 22+. If detection fails, set AETHER_PACKAGE_PYTHON to the interpreter path before starting Research. Review docs/package-install.md for platform requirements.

Open Packages in a local Research session. Paste a public GitHub URL. Review the exact revision, license, paper, code, memory, requirements and permissions. Install only after local approval. A compatible Python or ASE package supplies aether.json, adapter.py and sample.json. A general GitHub repository may need a packaging adapter. Dependencies need compatible pinned distributions.

    python -I -B -X utf8 bridge/install_package.py github https://github.com/OWNER/REPO --review-only
    python -I -B -X utf8 bridge/install_package.py github https://github.com/OWNER/REPO
    node bridge/packages.cjs methods

For a reproducible GitHub source, use https://github.com/OWNER/REPO/tree/COMMIT with the full 40-character commit SHA and optional subdirectory. Unpinned URLs require GitHub API quota. If exhausted, wait for reset or supply an already reviewed immutable revision.

Use the paired project server after installation. Read the installed key, digest, parameters and limits from that host. Replace the placeholders and example geometry with inputs accepted by the chosen method.

    aether_session {"op":"packageMethods"}
    aether_session {"op":"packageLimits"}
    aether_session {"op":"packageCalculate","key":"APPROVED_KEY","sha256":"REVIEWED_SHA256","molecule":{"atoms":[{"el":"H","x":0,"y":0,"z":0},{"el":"H","x":0,"y":0,"z":0.74}],"charge":0,"multiplicity":1},"options":{"parameters":{}}}

Only ASE allows task, device, steps and fmax in addition to parameters. Keep the method key, code digest, dependency lock, settings and output with the research record. A virtual environment separates dependencies. It does not isolate native code from the local account. Untrusted code requires independent isolation. An MCP call cannot approve installation.
