# Source map

Aether keeps the physically expensive solve separate from the interpretation of saved results. Start with one path through the source and use the associated checks to inspect the numbers.

| Entry point | Implementation | Check |
| --- | --- | --- |
| Python | [Public API](../source/bridge/__init__.py) installed as `aether_research` | [LiH smoke test](../source/tests/check_readme_periodic.py) |
| Periodic isotope pair | [Periodic solver](../source/bridge/periodic_neo.py) and [density projection](../source/bridge/separable_ao.py) | [Energy and gap evidence](../source/paper/README.md) |
| Molecular NEO | [Input validation](../source/bridge/theory.py), [electronic and nuclear steps](../source/bridge/multicomponent.py), [paired studies](../source/bridge/isotope_pcet.py) | [Convergence and rollback](../source/tests/neo_hf101.py) |
| Browser | [Molecular engine](../source/src/chem.js), [NEO](../source/src/browser-neo.js), [interface](../source/src/app.js) | [Browser reference tests](../source/tests/browser-neo.test.cjs) |
| Native acceleration | [Rust source](../source/rust) and [build notes](rust-kernels.md) | [Kernel comparisons](rust-benchmark.json) |
| Agent | [Study server](../source/bridge/study_mcp.py) and [study storage](../source/bridge/study_api.py) | [Numerical validation](validation.md) |

The installed molecular drivers use ordinary relative imports for the calculation modules. Standalone bridge scripts also support loading trusted siblings by filename. The [module map](module-map.md) lists the remaining dynamic calls so a reviewer can trace them without executing any inputs. The cache for these imports holds code, never a previous molecule or scientific result.

## Build the browser workspace

With a recent Node.js release, run the following from the repository root. No npm dependencies, web server, account or API key are needed for the offline build.

~~~sh
node source/build.mjs
node --test source/tests/browser-neo.test.cjs
~~~

Open `source/dist/index.html`. The workspace source includes the interface, workers, translations, generated WebAssembly loaders and the JavaScript fallback. The build uses the bundled Home and package-guide snapshots. Edit the numerical code under `source/src` or `source/rust` and rebuild. See the [third-party notices](THIRD_PARTY_NOTICES.md) for fonts and other assets.

The [evidence checker](../source/tools/verify_evidence.py) is independent of the application. The numerical workflow runs from a clean checkout. Tags, deployments and package publication are outside the validation workflow.
