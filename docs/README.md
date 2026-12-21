<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="aether-dark.svg">
    <img src="aether-light.svg" width="640" alt="Aether">
  </picture>
</p>

<p align="center"><a href="https://acdac318.github.io/Aether/"><strong>Official website</strong></a> · <a href="https://acdac318.github.io/Aether/Aether.html">Open workspace</a> · <a href="#run-your-first-calculation">Quick start</a> · <a href="#check-the-evidence-in-a-few-minutes">Validation</a> · <a href="https://acdac318.github.io/Aether/for-ai.html">For AI</a> · <a href="#cite-aether">Cite Aether</a></p>

# Open-source computational chemistry

**Aether connects chemical experiments, electronic structure theory and quantum computing.** Start with a measured spectrum, a molecular structure or a research question. Use the same workspace to inspect orbitals, simulate how a molecule responds to light, or compare a quantum circuit with a classical calculation.

Aether is fully open source under the [Apache License 2.0](../LICENSE). [Open it in a browser](https://acdac318.github.io/Aether/Aether.html) to try a calculation, use Python to run a series, or [connect an AI agent](#connect-an-ai-agent) to plan, run and review a study. You can trace a result back to its inputs and check what changes when you choose a different model.

## What would you like to find out?

| Start with a question | Try it in Aether |
| --- | --- |
| **Which structure fits my data?** | [Compare candidate structures](experiment-fusion.md) against several spectra from the same sample and inspect the peaks behind the ranking. |
| **What happens when a molecule absorbs light?** | [Follow an electronic excitation](photophysics.md) and [model how reaction products appear in a detector](quantum-observation.md). |
| **Does a heavier hydrogen nucleus move more slowly after photoexcitation?** | [Explore HBQ and its deuterated form](https://acdac318.github.io/Aether/hbq.html), [replay the wavepackets](photoinduced-transfer.md) and compare the calculated times with fluorescence measurements. |
| **Where is the hydrogen nucleus in a water molecule?** | [Calculate nuclear wavefunctions](molecules.md) and compare the spread of hydrogen and deuterium at the same geometry. |
| **How much energy does a crystal need to excite an electron?** | [Inspect electronic bands](bands.md) and [test how an isotope changes the gap](#isotope-effects-in-crystals) with the same settings for both isotopes. |
| **How accurate is my quantum algorithm?** | [Compare CASCI, VQE and SQD](method-comparison.md) on the same orbitals and Hamiltonian. Change the active space to separate model error from solver error. |
| **Can I test a new algorithm?** | [Trace the solver](architecture.md), [inspect reference cases](VALIDATION.json) and use the [Study API](../source/bridge/study_api.py) to compare runs and resume a project. |

[Explore the calculation database](https://acdac318.github.io/Aether/#database) by molecule. You can also [share a result from your own GitHub repository](calculation-database.md).

For research in the source edition, [select an observable](nuclear-research.md), [search the available workflows](research-agent.md) or [check a result with another installed engine](local-research.md). From the repository root, run `python source/tools/research.py search "proton transfer"`.

## Run your first calculation

**In the browser** · [Open the workspace](https://acdac318.github.io/Aether/Aether.html), enter `O` as a SMILES string for water, and run a single-point calculation. Look at the orbitals and the charges on the three atoms.

**On your computer** · From the repository root in Bash or zsh, use Node.js 22 or later. These two commands calculate the RHF/STO-3G energy and dipole of water with the built-in engine. They need no npm packages or Python environment.

~~~sh
node source/bridge/aether.cjs self-test
node source/bridge/aether.cjs calculate < source/examples/water-rhf.json
~~~

In PowerShell, use `Get-Content -Raw source/examples/water-rhf.json | node source/bridge/aether.cjs calculate` for the second command.

For this fixed geometry, look for `converged: true`, an energy of **−74.962992 Ha** and a dipole of **1.725410 D**. Change one O–H distance and check how the dipole responds. The [offline guide](standalone.md) covers single-file use, internal checks and export for independent replay.

**For research workflows** · The browser and local CLI include a JavaScript molecular solver. The Python research package uses PySCF for molecular integrals and reference states. Other methods may need separate packages such as Qiskit for quantum circuit simulation. See [methods and dependencies](methods.md) and [build the workspace](architecture.md#build-the-browser-workspace).

### Install the Python package

Use Python 3.10 or later with PySCF. On Linux or macOS, run these commands from the repository root. To work with just the code and avoid downloading earlier website releases, use `git clone --depth 1 --single-branch https://github.com/acdac318/Aether.git`.

~~~sh
python -m venv .venv
. .venv/bin/activate
python -m pip install .
~~~

The distribution is `aether-research`. Use the explicit Python name `aether_research`. Installing a package named `aether` from PyPI would fetch a different project.

## Connect an AI agent

Give a coding agent access to the local repository and try this task.

> Run the water example with RHF and MP2 using the same geometry and STO-3G basis. Check convergence, report both total energies and their difference in hartree, and save both inputs. Which electronic density was used for the MP2 dipole?

Check the CLI version from the repository root with `node source/bridge/aether.cjs --version`. If you are already in `source/`, use `node bridge/aether.cjs --version`. Both commands print the version on one line and exit without starting a calculation.

The [AI guide](https://acdac318.github.io/Aether/for-ai.html) includes prompts for starting a study. For persistent studies, [install the Python package](#install-the-python-package) and connect a Model Context Protocol (MCP) client. MCP lets an agent call Aether’s tools and read structured results. Start the server from the repository root and use a private study directory outside the checkout.

~~~sh
python -I -B source/bridge/study_mcp.py --root /path/to/private-studies
~~~

Ask the client to list `aether_capabilities`. The [Study API](../source/bridge/study_api.py) records inputs, outcomes and decisions for later review.

## Isotope effects in crystals

Replacing hydrogen with deuterium can change a crystal’s electronic band gap. Aether’s periodic **nuclear–electronic orbital (NEO)** solver treats electrons and selected light nuclei quantum mechanically on a CPU workstation. Run a fixed-nucleus reference and matched H and D calculations, then revisit the band edges from saved spectra without repeating the electronic calculation.

| What you can check | Evidence |
| --- | --- |
| Agreement with an independent implementation | For the matched cases in the manuscript, the largest difference from CP2K in the **H/D total-energy difference** was below 0.635 meV per quantum site. [Inspect the comparison](../source/paper/README.md). |
| Workstation scale | The ice Ic calculation treated **128 quantum nuclei in 192 atoms**. [Inspect the input, timing and memory record](periodic-speed-83.json). |
| When a converged calculation can mislead | In LiH, the computed gap shift changes sign as the sampling grid changes. [Inspect the mesh sequence](validation.md#why-the-sign-changes). |

<details>
<summary>Run the LiH/LiD example with Python</summary>

Run this example from the repository root after [installing the Python package](#install-the-python-package).

~~~python
import json
from pathlib import Path
import aether_research as ae

job = json.loads(Path("source/examples/periodic-neo.json").read_text(encoding="utf-8"))
result = ae.crystal_study(job)
for isotope in ("clamped", "H", "D"):
    print(isotope, result[isotope]["gapEV"], "eV")
print(f"D minus H = {result['deltaGapMeV']:+.1f} meV")
print("SCF convergence", result["converged"])
print("Physical convergence", result["physicalConvergence"])
~~~

Expect about **+74.6 meV**, `True` and `unresolved`. The self-consistent field (SCF) equations converged for this input. The gap shift still changes with sampling, basis and physical model. Use this example to test your installation. See the [periodic NEO guide](periodic-neo.md) before interpreting a material property.

</details>

## Check the evidence in a few minutes

The [molecular validation data](VALIDATION.json) cover 159 systems. All **390 of 390 calculations** agree with independently converged PySCF results within the original tolerances, including Cartesian dipoles and Mulliken charges. For free diatomics, both solvers choose symmetry-equivalent initial densities using a common spin-frame convention, then reconverge. The [comparison protocol](validation-protocol.md) explains how we test open-shell states, including NO₂. Explore the [additional studies](REPRODUCTIONS.json) for water isotopes, hydrogen spectra, solid-state gaps and reaction dynamics. Build the [Validation Center](standalone.md) with `node source/build.mjs` and open `source/dist/pages/validation.html` to inspect each input, energy, dipole and charge. Matching a reference implementation tests numerical agreement. Experimental predictions also depend on the physical model.

Read the saved LiH results with the Python standard library. The [paper archive](../source/paper/README.md) explains the inputs and sign convention.

~~~sh
(cd source/paper && python -I -B read_gap.py)
python -I source/tests/check_readme_periodic.py
~~~

Browse the [manuscript with supporting information](Aether-manuscript.pdf), [benchmark index with checksums](BENCHMARKS.json), [source map](architecture.md) and [validation workflow](../.github/workflows/validate.yml). The [test instructions](validation.md#run-the-tests) separate optional Qiskit simulations from the numerical core.

<details>
<summary>Case study · Molecular dipoles on Windows ARM64</summary>

All three programs agreed within 0.000003 D on three fixed-geometry RHF/6-31G calculations. Aether 0.5.1rc1 finished each job in under one second on average.

**Runtime context.** Aether ran natively on ARM64. ORCA and PySCF ran under x64 emulation. Times include startup and imports on a shared PC, so the ratios describe this setup only. These tests cover single-point dipoles, not NEO or H/D scans.

| Molecule | Program | Mean time | Speedup | Agreement with experiment | File size relative to largest |
|---|---|---:|---:|---:|---:|
| Malonaldehyde | **Aether** | **0.981 s** | **8.52×** | 67.66% | 0.000149% |
| | ORCA | 8.356 s | 1.00× | 67.66% | 100% |
| | PySCF | 5.507 s | 1.52× | 67.66% | 0.374% |
| Water | **Aether** | **0.258 s** | **16.83×** | 58.34% | 0.000470% |
| | ORCA | 2.623 s | 1.66× | 58.34% | 100% |
| | PySCF | 4.349 s | 1.00× | 58.34% | 0.330% |
| Formaldehyde | **Aether** | **0.340 s** | **16.81×** | 71.47% | 0.000339% |
| | ORCA | 3.036 s | 1.88× | 71.47% | 100% |
| | PySCF | 5.711 s | 1.00× | 71.47% | 0.413% |

<details>
<summary>Versions, measurements and experimental references</summary>

- Aether 0.5.1rc1 ([fa8d4de](https://github.com/acdac318/Aether/commit/fa8d4de2c021f8185e794c4a7861ec8b14a96a74), Node.js 26.13.0), [ORCA](https://doi.org/10.1002/wcms.70019) 7.0.0 and [PySCF](https://pyscf.org/) 2.15.1 (Python 3.13.12).
- Each program used the same coordinates per molecule, with one numerical thread requested. We rotated execution order and averaged ten fresh processes after one warm-up per combination. Speedup divides the slowest mean time per molecule by each mean time.
- Agreement is 100% minus absolute percentage error. It reflects the model and geometry. The static calculations omit vibrational averaging and tunnelling. References are the magnitude of the b component for [malonaldehyde](https://doi.org/10.1021/ja00411a005) (2.59 D, Table IV) and total dipoles for [water and formaldehyde](https://cccbdb.nist.gov/diplistx.asp) (1.857 and 2.332 D).
- We summed the largest observed size of each generated file, including temporary files and a shared 15-byte result format. We excluded inputs and console logs. Polling every ~10 ms can miss short-lived files. Aether returned results in memory with no observed scratch files. Programs save different restart data. Percentages use the largest mean per molecule as 100%.

</details>

</details>

## Cite Aether

Record the [software version](../source/bridge/VERSION) and the exact revision with `git rev-parse HEAD`. The manuscript reports results for the earlier **0.5.0** study. Its archived inputs and outputs are in [source/paper](../source/paper/README.md). Cite the relevant methods, data and external engines alongside the software.

[Citation (CFF)](CITATION.cff) · [BibTeX](CITATION.bib) · [RIS](CITATION.ris) · [Change log](changes.md)

For maintainers, change only `source/bridge/VERSION` to set the release number. Run `node source/build.mjs` to refresh generated files and `node --test source/tests/version.test.cjs` to check them. Record the generated changes with the version change. Keep the original versions of archived research and previously released downloads.

Maintainer · [Rinka Miura](https://orcid.org/0009-0003-6502-2243) · [Questions and reproducible issues](https://github.com/acdac318/Aether/issues)

[Apache License 2.0](../LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Privacy and cookies](privacy.md)
