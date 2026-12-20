<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="aether-dark.svg">
    <img src="aether-light.svg" width="640" alt="Aether">
  </picture>
</p>

<p align="center"><a href="https://acdac318.github.io/Aether/"><strong>Official website</strong></a> · <a href="validation.md">Validation data</a> · <a href="../source/paper/README.md">Reproduce the paper</a> · <a href="#cite-aether">Cite Aether</a></p>

# H/D isotope effects in solids on a CPU workstation

Replacing hydrogen with deuterium can change a crystal’s electronic band gap. How much of that change comes from the nuclear mass, and how much depends on the way you sampled the crystal?

Aether is fully open-source computational chemistry software for answering that question. Its **periodic nuclear–electronic orbital (NEO)** solver treats electrons and selected light nuclei quantum mechanically. One input gives you a fixed-nucleus reference and matched H and D calculations. You can inspect the band edges again from the saved spectra without repeating the electronic calculation.

| What you can check | Evidence |
| --- | --- |
| Agreement with an independent implementation | For the matched cases in the manuscript, the largest difference from CP2K in the **H/D total-energy difference** was below 0.635 meV per quantum site. [Inspect the comparison](../source/paper/README.md). |
| Workstation scale | The ice Ic calculation treated **128 quantum nuclei in 192 atoms**. [Inspect the input, timing and memory record](periodic-speed-83.json). |
| When a converged calculation can mislead | In LiH, the computed gap shift changes sign as the sampling grid changes. [Inspect the mesh sequence](validation.md#why-the-sign-changes). |

## Run your first calculation

Use Python 3.10 or later with PySCF. On Linux or macOS, run these commands from the repository root. To work with just the code and avoid downloading earlier website releases, use `git clone --depth 1 --single-branch https://github.com/acdac318/Aether.git`.

~~~sh
python -m venv .venv
. .venv/bin/activate
python -m pip install .
~~~

The distribution is `aether-research`. Use the explicit Python name `aether_research`. Installing a package named `aether` from PyPI would fetch a different project.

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

## Check the evidence in a few minutes

Read the saved LiH results with the Python standard library. The [paper archive](../source/paper/README.md) explains the inputs and sign convention.

~~~sh
(cd source/paper && python -I -B read_gap.py)
python -I source/tests/check_readme_periodic.py
~~~

Browse the [manuscript with supporting information](Aether-manuscript.pdf), [benchmark index with checksums](BENCHMARKS.json), [source map](architecture.md) and [validation workflow](../.github/workflows/validate.yml). The [test instructions](validation.md#run-the-tests) separate optional Qiskit simulations from the numerical core.

## Beyond crystals

- [Molecular calculations](molecules.md) · Calculate energies and spectra, or compare the nuclear distributions in water and heavy water. PySCF provides the molecular electronic structure backend.
- [Compare classical and quantum methods](method-comparison.md) · Compare a shared active-space Hamiltonian using CASCI, VQE and SQD.
- [Photochemistry](photophysics.md) and [Quantum Observation](observation-coverage.md) · Follow an excitation through a reaction model to a simulated observable.
- [Methods and dependencies](methods.md) · Choose a solver and check where external programs are required.
- [Build the browser workspace](architecture.md#build-the-browser-workspace) · Inspect the [interface and calculation source](../source/src) and rebuild the offline application locally.

### Molecular dipoles on Windows ARM64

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

## Connect an AI agent

Check the CLI version from the repository root with `node source/bridge/aether.cjs --version`. If you are already in `source/`, use `node bridge/aether.cjs --version`. Both commands print the version on one line and exit without starting a calculation.

The [AI guide](https://acdac318.github.io/Aether/for-ai.html) includes prompts for starting a study. Point a Model Context Protocol (MCP) client at the installed environment’s Python interpreter and start the server from the repository root. Use a private study directory outside the checkout.

~~~sh
python -I -B source/bridge/study_mcp.py --root /path/to/private-studies
~~~

Ask the client to list `aether_capabilities`. The [Study API](../source/bridge/study_api.py) records inputs, outcomes and decisions for later review.

## Cite Aether

Record the [software version](../source/bridge/VERSION) and the exact revision with `git rev-parse HEAD`. The manuscript reports results for the earlier **0.5.0** study. Its archived inputs and outputs are in [source/paper](../source/paper/README.md). Cite the relevant methods, data and external engines alongside the software.

[Citation (CFF)](CITATION.cff) · [BibTeX](CITATION.bib) · [RIS](CITATION.ris) · [Change log](changes.md)

For maintainers, change only `source/bridge/VERSION` to set the release number. Run `node source/build.mjs` to refresh generated files and `node --test source/tests/version.test.cjs` to check them. Record the generated changes with the version change. Keep the original versions of archived research and previously released downloads.

Maintainer · [Rinka Miura](https://orcid.org/0009-0003-6502-2243) · [Questions and reproducible issues](https://github.com/acdac318/Aether/issues)

[Apache License 2.0](../LICENSE) · [Third-party notices](THIRD_PARTY_NOTICES.md) · [Privacy and cookies](privacy.md)
