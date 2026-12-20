# Evidence for periodic isotope calculations

Two tests answer different questions. The first asks why the sign of a LiH/LiD gap shift changes. The second asks how closely two implementations agree on an isotope **total-energy difference** under matched model conditions.

## Check the records offline

Run these commands from the repository root with Python 3.10 or later. They use the standard library and read saved spectra, energies and log extracts. They make no network calls and run no electronic calculations.

```sh
python -I -B source/paper/read_gap.py
python -I -B source/paper/verify.py
```

[read_gap.py](read_gap.py) searches the same saved 4 × 4 × 4 calculation twice. Restricting the search to the Brillouin-zone centre (Γ) gives −199.6 meV. Searching the entire mesh gives +106.4 meV. For this four-electron cell the gap is the lowest third-band energy minus the highest second-band energy. The isotope shift is the gap for LiD minus that for LiH.

[verify.py](verify.py) checks the [SHA-256 manifest](SHA256SUMS), reconstructs the gaps, and independently checks the records below. The hashes allow LF or CRLF line endings. A separate self-consistent field (SCF) calculation on **each** mesh gives the following shifts.

| Mesh | LiD − LiH gap shift (meV) | Spectra |
| --- | ---: | --- |
| Γ only | −250.122 | [1³](data/LiH1-out.json) |
| 2 × 2 × 2 | +74.597 | [2³](data/LiH2-out.json) |
| 3 × 3 × 3 | +88.173 | [3³](data/LiH3-out.json) |
| 4 × 4 × 4 | +106.399 | [4³](data/LiH4-out.json) |

The Γ-only SCF solution uses a different density from the 4³ solution. This explains why its shift differs from the Γ restriction of the latter. Every SCF converged. The reported `physicalConvergence` remains `unresolved`. The electronic basis, sampling and screening model still matter.

## Compare total energies with CP2K

Each code starts the H and D calculations from its own clamped-nuclei calculation. For each pair, the script subtracts the H total energy from the D total energy, converts hartree to meV and divides by the number of substituted sites. For CP2K it also checks the restart, SCF convergence and energy lines in the saved log excerpts.

| System | Sites | Paired runs | Aether (meV/site) | CP2K (meV/site) | Absolute difference (meV/site) |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Water](results/water-BCACABABC.json) | 2 | 3 | −252.7770 | −252.2370 | 0.540046 |
| [LiH](results/restart/LiH) | 1 | 2 | −241.1672 | −241.1435 | 0.023657 |
| [Ice Ic](results/restart/ice) | 128 | 2 | −240.8882 | −240.2541 | 0.634066 |

These are repeated calculations of three systems. The largest discrepancy, 0.634066 meV per site, measures agreement on the isotope energy change for these inputs. It gives no accuracy bound on a band gap or an experimental measurement.

The water record uses blocks of three runs. The comparison pairs B with C in each block. For LiH and ice the [inputs](data/restart) include Aether JSON and CP2K decks. The corresponding records use `A` for Aether, `C` for CP2K and `solution` for the detailed Aether output. The suffix `2` marks the second run. Verification reanalyses recorded runs. A new comparison requires an external CP2K installation and its basis and potential data. CP2K was faster for ice in these runs.

## Repeat the LiH nuclear-basis check

The [study solver](solver/engine) preserves the periodic calculation subset from the Aether 0.5.0 program archive, separate from the current development solver. Its [dependencies](solver/requirements.txt), [license](solver/LICENSE) and [third-party notices](solver/THIRD_PARTY_NOTICES.md) accompany it. The original program ZIP has SHA-256 `58255519066a8b4639d62bdf632b148839a6fd01019c7cd39bf71471a58df976`.

The following command performs new H/D calculations. Use a fresh output directory and a Python environment with the solver dependencies installed. The saved control used PySCF 2.15.1 and one CPU thread.

```sh
cd source/paper
python -I -B angular_check.py --engine solver/engine/bridge/periodic_neo.py --mesh 2 4 --out new-angular
```

The original calculation used seven s functions centred at the crystallographic H or D position. A radial density can change its width but cannot polarize in a particular direction. [The control](angular) adds one p, d and f shell with exponents 10, 15 and 20 bohr⁻² respectively. Both calculations use the same electronic basis, 53³ FFT grid and SCF tolerance. Both 4³ runs use a 2048 MiB memory budget.

The shift changed by less than 10⁻⁶ meV on both meshes at this cubic site. This check covers the selected angular functions at a fixed centre. It leaves higher angular momenta, displaced centres, lower symmetry and other electronic models open.
