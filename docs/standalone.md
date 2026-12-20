# Aether · Offline molecular calculations

If you have the GitHub source tree, run `node source/build.mjs` from the repository root to generate `source/dist/aether-core.cjs` and `source/dist/pages/validation.html`. Use the engine file by itself or open the HTML report locally. The downloadable kit also includes the installation checker and example inputs below.

Use Node.js 22 or later. A single `aether-core.cjs` runs local molecular single points. No network, npm, account or Python installation is needed for the JavaScript commands. The ZIP also contains data, a report and optional Python wrapper.

Check the engine's SHA-256 against a trusted copy of `INSTALL.json` before running it. The included checksums detect accidental changes. They cannot authenticate the publisher.

From the extracted ZIP, run `node check-kit.cjs` to check the kit in place. To install just the solver in a new directory, run `node check-kit.cjs --install AetherLocal`. This verifies the checksums, copies the single file and automatically runs runtime diagnostics and four calculations on the installed copy. It refuses to overwrite an existing directory. The JSON result should show `"passed": true`. Run the examples below from the extracted kit where the inputs are available.

```sh
node aether-core.cjs --version
node aether-core.cjs doctor
node aether-core.cjs self-test
node aether-core.cjs capabilities
node aether-core.cjs calculate < input.json
node aether-core.cjs validate < input.json
node aether-core.cjs validate --states < no2.json
node aether-core.cjs benchmark
node aether-core.cjs export --figures figures < input.json
```

PowerShell uses a pipeline. For example, `Get-Content -Raw input.json | node aether-core.cjs calculate`. Use UTF-8 for saving JSON. In Python 3.10 or later use `from aether_core import run` and `run({"xyz": "H 0 0 0\nH 0 0 .74", "method": "rhf"})`. This wrapper needs Node.js and the two adjacent files `INSTALL.json` and `aether-core.cjs`. It runs the same engine.

The figures command saves a transparent 3D orbital projection in `figures/homo.png`, a plot of the SCF iteration energies in `figures/scf.svg` and a record of the calculation and viewing parameters in `figures/result.json`. Choose a new output directory. For a diatomic the orbital may have only one phase and the energy may be constant from the first iteration. Teal and magenta distinguish the two signs of the orbital amplitude. The overall sign is arbitrary. For UHF the highest occupied spin orbital is shown. For MP2 the orbitals are those of the underlying RHF calculation.

## How to read a calculation

Coordinates are in angstrom. The final `energy` includes nuclear repulsion and any MP2 correction. Energies are in hartree and dipoles in debye. `validate` recomputes the single point with dense AO integrals and checks the density, orbitals, stationarity, symmetry and energy sum. It supports RHF, UHF, ROHF, MP2 and SCS-MP2 up to 64 basis functions. `capabilities` gives the different limits for ordinary calculations. It lists the scope of the standalone engine. The full platform's `CAPABILITIES.json` and `METHODS.json` include external research methods which require separate installations.

For open shells the native solver automatically checks real orbital rotations and reconverges along downhill directions. Inspect `stateSearch` and the accepted energy. Use `validate --states` for more detail. Set `{"tuning":{"stateSearch":"first"}}` only to diagnose the first stationary point. A lower UHF energy can still have substantial spin contamination. A separate `spinPureReference` may be included. Select `"method":"rohf"` to calculate the restricted open-shell solution directly. See [the NO₂ protocol](validation-protocol.md) for the limits of the search.

Use `self-test --quick` for four smoke tests, `self-test --standard` for eight including NO₂ and `self-test --full` with the adjacent VALIDATION.json for the entire molecular energy suite. Run `node check-kit.cjs --all` for the kit comparison including dipoles and charges. Review recorded discrepancies separately from execution failures.

Open [Validation Center](https://acdac318.github.io/Aether/validation.html) offline to see both successful and failed comparisons. Interpret numerical checks separately from basis convergence or agreement with experiment. MP2 properties use the RHF reference. `benchmark` reports five timed calls after one warm-up, without result caching. CPU and elapsed times have different resolutions.

## Repeat the comparisons

Run `node verify-studies.cjs` to check the saved study arithmetic and water data digest. After [repeating the studies](validation-protocol.md) in a full source tree, pass the fresh `REPRODUCTIONS.json` as the only argument to compare the calculated observables against the archive. Timings are excluded from the equality check.

Run `node check-kit.cjs --all` to recalculate every molecular input locally against the stored PySCF output. A successful replay must reproduce the recorded exceptions as well as the matches. Check `withinTolerance` and `review` for the scientific comparison.

To generate new independent reference values, use a Python environment with NumPy and PySCF. Run the following in Bash from the extracted kit. Use the original order of the cases. The script reads only the inputs. The checker compares each reference row with a new Aether calculation, keeps the original files unchanged and flags any changed outcomes.

~~~sh
python -I -B -X utf8 validation-pyscf.py < cases.json > comparison.json
node check-kit.cjs --reference < comparison.json
~~~

The report records the engine and Python versions. The molecular comparison uses identical unit conversions and fixed geometries. One-electron cases use the full UHF Fock operator in both programs. No energies are fitted to experiments.

## Share a reproducible single point

From a clean parent folder run

```sh
node aether-core.cjs export --publication < input.json
node aether-core.cjs verify publication
node aether-core.cjs reproduce publication
```

Export creates a new directory and refuses to overwrite an existing one. Verify checks the recorded bytes. Reproduce also recalculates the total energy and compares it within 10⁻⁸ Ha. Check the original engine digest before interpreting differences. Only run trusted software, never scripts from an unverified archive. For a full independent comparison, run `node tools/validate-molecules.cjs new-report.json` in the full source directory with NumPy and PySCF installed. Set `AETHER_DOCS_PYTHON` to the desired Python executable.

If a terminal cannot resolve a host, check the execution environment. A GitHub connector can transfer a reviewed source revision. Verify its digest. Record which route worked and report failures without substituting saved results.
