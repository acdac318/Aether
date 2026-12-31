# Local calculations and shared Study records

Aether runs calculations with or without an agent. A researcher or their chosen client specifies the question, physical model, isotope sites, convergence tests and resources. Aether checks supported inputs, schedules local calculations, records solver evidence and returns measured observables. The client interprets that evidence and chooses the next experiment. No model credentials or model runtime are needed.

## A molecular isotope pair

Install with `python -m pip install .` at the repository root. Change to `source/` and run a preview and then authorize three local paired calculations. Use a writable directory for your records.

```shell
python -I tools/research.py compare-isotopes examples/static-hd.json --title Hydrogen
python -I tools/research.py compare-isotopes examples/static-hd.json --title Hydrogen --max-new 3
python -I tools/research.py timing --title Hydrogen --trace
```

The included example has one quantum site and one clamped H at a fixed separation of 0.74 Å. Basis labels illustrate a sensitivity test. They do not constitute a systematic complete-basis extrapolation. Equivalent Python usage with the local SDK:

```python
import json
from pathlib import Path
from aether_research import Study

request = json.loads(Path("examples/static-hd.json").read_text(encoding="utf-8"))
s = Study("Hydrogen", root="local-studies")
with s.phase("paired-energy"):
    report = s.compare_isotopes(**request, max_new=3)
for point in report["samples"]:
    print(point["basis"], point["energyHa"], point["deltaMeV"], point["id"])
print(report["sampledControlsPass"], report["physicalConvergence"])
```

Python also accepts `molecule="one-frame.xyz"` with an XYZ comment line and coordinates in Å. Coordinates are stored in the request. The JSON CLI and MCP interfaces accept only the explicit atom array. In an existing Study MCP connection, call `aether_compare_isotopes` with `study`, `spec` containing the same JSON object, and `maxNew`. The default is zero new runs. Repeating a request resumes a partial series using verified records in that environment. A preview may plan a pending job. Keep the same root, implementation and title. A change in source identity creates a separate cache key.

- Select one or more distinct one-based H sites. Keep an anchor clamped. Use a closed-shell molecule with at least one virtual orbital. The molecular NEO solver supports H through Ar, up to 48 atoms, 320 electronic basis functions and up to eight NEO-HF sites or four NEO-DFT sites, subject to memory.
- For a DFT comparison, set `method="NEO-DFT"`, `functional="pbe0"` or `"b3lyp"` and explicitly select `epc="none"` or the experimental `"mass-epc17-2"`. Aether will not silently substitute a different correlation model for D.
- One job computes the static energy of both isotopologues. Read `deltaEnergyMeV` as 27211.386245981 times the difference in hartree, D minus H. The shifted quantity is the total energy at a fixed geometry. Do not add harmonic zero-point energy or interpret the shift as a gap, free energy, rate or tunnelling splitting. Inspect each nuclear density, its normalization, energy decomposition and solver trace via `s.get(id)["result"]["H"]` or `["D"]`.
- With `reuse=True` the pair shares one clamped electronic solution and mass-independent data at that geometry. Each isotope rebuilds its nuclear integrals and solves its coupled state. With multiple bases the call also reuses a bounded private process. Set `reuse_worker=False` to isolate the effect of process startup. Set `reuse=False` to prepare separate references. Omitting `reuse` selects sharing for a series and independent references for a single basis. Completed jobs with identical input and environment remain reusable. For a fresh timing run use a new study.
- `basis` is one name or an explicit ordered list. `target_accuracy` accepts a positive value with meV, eV or Ha. At least two completed, distinct basis inputs and a tolerance are needed for a sampled pass. The maximum minus minimum shift over the entire list must meet the tolerance. The last change is also reported. Neither quantity bounds errors from the fixed PB4-D nuclear basis, electronic structure model or geometry. The physical convergence status stays unresolved.
- `auto_recovery=True` allows one retry of an explicit coupled-density iteration-limit failure with twice the outer iteration cap, up to 200. The cap defaults to 100. The energy tolerance, model, nuclear sites and basis do not change. A failed pair yields no shift. `max_new` counts attempts, including retries, across the call. `max_seconds` limits new solver work across the call. Shutdown and local recording can add time. Pending work can be resumed. A Study budget is shared across calls and clients.

## Other calculations and scheduling

For a source checkout, use `tools/research.py`, `bridge/study_mcp.py` and Python's `bridge.study_api.Study` together. For SDK records in the same checkout, use `tools/research.py --sdk`, `python -I -m aether_research.study_mcp` and `aether_research.Study`. Keep the same study directory, title, software version and runtime. Different builds can have different source fingerprints. Switching roots or builds can require recalculation.

In timing summaries, `scfSamples` counts jobs with recorded electronic SCF counters. With no samples, zero recorded cycles convey no information about the number of electronic iterations. Use `completedNeoPairs`, `clampedReferences` and `neoOuterSteps` separately for molecular pairs. The last count sums outer trace entries for both isotopes.

Use `Study.preflight([request])`, `Study.estimate([request], forecast=True)` and `Study.workflow(plan, max_new=4, workers=2)`. The CLI commands are `preflight`, `estimate --forecast` and `workflow`. The MCP tools are `aether_preflight`, `aether_estimate` and `aether_workflow`. Unassessed inputs have no static checker. A forecast uses nearby verified fresh PySCF records with matching solver settings in this study. Inspect sample support, censoring and uncertainty before setting limits. An unavailable forecast is not zero cost.

A workflow releases a dependent step after its required predecessors finish. A serial workflow can opt into `reuse_worker=True` (CLI `--reuse-worker`, MCP `reuseWorker`) for eligible local molecular jobs. A change of worker key, failure, excessive process peak or 32 requests retires the process. Parallel scheduling requires explicit worker counts. RAM reservations cover selected solver budgets. Leave room for Python, libraries, the OS and other applications.

```python
s = Study("Local pilot", root="local-studies", timeout=120)
s.budget(dict(maxNew=8, maxRetries=2, wallSeconds=600, reserveSeconds=30,
              cpuCoreSeconds=480, maxWorkers=2, maxCores=2, memoryMB=1024))
print(s.budget())
```

Set these limits once before launch. A budget reserves elapsed seconds times cores and settles on job completion. This differs from measured CPU time. A confirmed interrupted worker can cost its entire reservation. Remote resources and billing are outside this local budget. `Study.recover_scf(id, max_new=1)` can try compatible solver controls for an ordinary failed CPU PySCF SCF, retaining the original and its warnings. A spin or stability warning requires a state review even after numerical convergence. No automatic change of spin or reference is authorized.

## Harmonic isotope series

Run one local optimization and one Cartesian Hessian for several isotope assignments.

```shell
python -I tools/research.py workflow examples/isotope-vibrations.json --title "Water modes" --max-new 1
```

The same file works with `Study.workflow(plan, max_new=1)`. For a single `Study.run` or research MCP `aether_run`, pass the first step's `input` as the job specification. Supply `pyscf.masses` for the reference and `pyscf.massSets` for the alternatives. Each row specifies all atoms in order in u. Zero always selects that atom's natural average, even if the reference overrides it. Use explicit masses for pure isotopes. A job accepts up to 256 additional arrays and 65,536 additional mass entries.

In `freq` and `optfreq`, every distinct mass vector gets its own centre of mass, rotational projection and vibrational diagonalization. `massSeries.variants` preserves request order and reports frequencies in cm⁻¹, resolved masses and imaginary counts. Only the primary spectrum includes displacement vectors. Sorted frequency indices do not establish a mode assignment. For two strictly positive spectra after optimization, `deltaZpeCm` is half the difference of their frequency sums, variant minus reference. Otherwise it is null. Study metrics use one-based names such as `massSet2.deltaZpeCm`.

The model assumes a mass-independent Born–Oppenheimer surface. Do not apply this reuse to mass-dependent NEO states or interpret the results as anharmonic fundamentals. For soft modes, tighten `pyscf.optGradientTol` from the default 3×10⁻⁵ down to 10⁻⁷ Ha/bohr and test SCF and basis convergence separately. A mode changing sign warrants further investigation even if the final frequency is positive.

## Optimization and audit

The default initial BFGS metric for eligible small connected closed-shell molecular RHF/MP2 optimizations uses bond stretches with an isotropic floor. The same preconditioner covers ordinary gas-phase CPU UHF doublets and triplets with one C, N or O and two or three hydrogens. It requires a converged MINAO-started reference, a gap of at least 10⁻⁵ Ha in each spin channel and an initial spin-square deviation of at most 0.1. Restarts, orbital targeting, special Hamiltonians, recovery controls and combined optimization and frequency calculations retain their previous path. The initial checks cannot establish final stability. Inspect the resulting geometry, occupation, spin and forces before use. Set `AETHER_OPT_METRIC=identity` before execution for the reference path and benchmark in separate ledgers. The optimizer still uses the original energy and force calculations.

For neutral gas-phase CPU RHF dimers with one nearly aligned O–H or F–H contact, the optimizer can precondition the relative motion of the two fragments. It recognizes water and hydrogen fluoride with standard STO-3G or 6-31G, a converged MINAO start and a positive orbital gap of at least 10⁻⁵ Ha. SciPy 1.12 or newer is required. The initial matrix separates rigid translations and rotations from internal stretches. Every trial still evaluates the full molecular energy and analytical gradient. `execution.optimization.metric` reports `dimer` when selected. `evaluations` includes the initial point, `accepted` counts subsequent steps and `rejected` counts discarded evaluations. The 3×10⁻⁵ Ha/bohr force threshold does not tightly constrain soft intermolecular angles. Check the vibrational Hessian and tighten the geometry independently before interpreting small energy differences.

For a supported radial, CPU, Γ-only periodic NEO relaxation, add `"trialIsotopeOnly":true` inside `optimization` in a copy of `examples/periodic-opt.json`. Trial steps still solve the clamped reference. They evaluate the selected isotope and omit the spectator. The final geometry requires a complete paired solve, a check of the selected energy and all force components, and inspection of `geometry.converged`. The cell stays fixed. This example does not test stress or lattice convergence.

For a two-site cell near a centrosymmetric configuration, `"initialMetric":"inversion"` in `optimization` opts into a scalar BFGS curvature estimate. Use a single moving atom, CPU, Γ, time reversal, radial nuclei and no EPC. SciPy 1.12 or later can use this estimate. A nearby half translation and an aligned restoring force are required. The line search evaluates actual energies and gradients even at the suggested site. The default is `"initialMetric":"identity"`. Do not infer stability from zero force at an inversion centre. Test displaced structures and curvatures separately. `geometry.scfCycles` counts each of the three states including any full replay. `geometry.rejectedTrials` excludes the initial evaluation and the final paired check. In short relaxations the extra replay can cost more than solving both isotopes throughout.

Eligible serial CPU radial gradients with one to four quantum sites can combine the nuclear correction and Hartree field before the inverse FFT, including time-reversal k meshes. The automatic route checks reciprocal symmetry, grid shape and memory. Forces still use full reciprocal arrays. Compare with `"radialMode":"dense"` on the same mesh and inspect `acceleration.jointInverseSteps`.

For a residual stress check, add `"stressStep":0.001` inside `optimization` (dimensionless engineering strain, allowed range 0.00001 to 0.01). Use CPU radial time-reversal NEO with reciprocal AOs, auto/full solver, default kernel and no EPC. After geometry convergence, Aether runs 24 additional paired calculations at fixed fractional coordinates for six strain components, both signs and two step sizes. Reserve time in the same job budget. Use a common top-level `fftMesh` large enough for every strained cell.

`stress.tensorGPa` is tensile positive at the finer step. Pressure is minus one third of its trace. `stress.estimates` retains the strain energies. Inspect `stress.scfCycles` separately from the optimization counts. `stress.maxStepDifferenceGPa` measures step sensitivity only. Check basis, FFT and k meshes independently. The lattice stays fixed and `stressConvergence` remains unresolved.

Use `s.timing(trace=True)` for intervals and optional Chrome trace events. Study wall time includes elapsed gaps up to the last recorded work or the current time if work is pending. Summed job time, overlap-corrected time and the longest recorded dependency path are different measurements. Worker CPU and peak memory can be unavailable. Peaks are per process. Molecular jobs retain details for the last 24 SCF stages. When present, `execution.priorStages` counts earlier stages, cycles and seconds. Study timing includes these totals once. Older truncated records lack these counters and remain lower bounds. `Study(..., profile=True)` enables selected inclusive Python call timings, which can overlap. Use unprofiled repetitions for final speed claims. `s.phase("label")` can record additional client intervals without storing prompts. Uninstrumented external thinking or waiting is not inferred.

Pre-register metric-specific absolute replay limits with `s.export(replay_tolerances={"energyHa":1e-9})`, or pass `--replay-tolerances` as JSON to `export`. Verify observations against the original input, digest and units. A successful replay checks numerical reproducibility under these settings. Deciding whether a model explains an experiment remains a separate research judgment.
