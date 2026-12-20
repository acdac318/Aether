# Comparing predictions with reference data

The [diatomic benchmark](../source/examples/comparison-benchmark.json) includes six gas-phase spectroscopic constants and twelve predictions. Open its [saved report](../source/examples/comparison-benchmark-result.json) to inspect the errors, timing ranges and reasons for missing statistics. Replaying a report reads local records and runs no electronic calculations.

## What changed when we included electron correlation?

For these three closed-shell molecules, MP2 reduced the mean absolute error in the harmonic vibrational constant by 72.1%. Bond lengths showed a smaller, mixed effect. RHF gave the closer bond length in nitrogen and carbon monoxide. MP2 did better in hydrogen fluoride.

The first link in each row opens the NIST Chemistry WebBook compilation by Huber and Herzberg. We used the ground-state X row for the indicated isotopologue. The equilibrium distance `re` is in Å and the harmonic constant `omega_e` is in cm⁻¹. A measured fundamental band includes anharmonicity and would require a different comparison.

| Species | NIST `re` | RHF `re` | MP2 `re` | NIST `omega_e` | RHF `omega_e` | MP2 `omega_e` |
|---|---:|---:|---:|---:|---:|---:|
| [¹⁴N₂](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7727379&Mask=1000) | 1.097685 | 1.077301 | 1.129300 | 2358.57 | 2758.28 | 2176.23 |
| [¹²C¹⁶O](https://webbook.nist.gov/cgi/cbook.cgi?ID=C630080&Mask=1000) | 1.128323 | 1.110143 | 1.146674 | 2169.81358 | 2431.58 | 2116.75 |
| [¹H¹⁹F](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7664393&Mask=1000) | 0.916808 | 0.901486 | 0.919347 | 4138.32 | 4440.83 | 4171.63 |
| Mean absolute error | | 0.01796 | 0.01750 | | 321.33 | 89.57 |

These are unscaled, all-electron cc-pVDZ calculations. The basis and the Born–Oppenheimer approximation limit accuracy. Numerical stationarity alone cannot establish physical convergence. No measurement uncertainty was inferred from the number of printed digits.

## Reproduce the comparison

Run this from the source directory with the research Python package installed. The same JSON can be submitted as a `comparisonBenchmark` Study job.

```python
import json
from pathlib import Path
from aether_research import comparison_benchmark as benchmark

job = json.loads(Path("source/examples/comparison-benchmark.json").read_bytes())
report = benchmark.calculate(job)
print(report["comparisons"])
```

For a fresh calculation in a dedicated Python process, set OMP, MKL, OpenBLAS and BLIS thread counts to one before starting Python. Add the following lines to the example.

```python
fresh = benchmark.run_diatomics(job, repeats=3)
report = benchmark.calculate(fresh)
print(report["summary"])
```

The optional runner uses PySCF and Aether's relaxed MP2 gradient implementation. It brackets a bond minimum between 0.8 and 1.35 Å using analytic gradients. All new geometries start an independent self-consistent field calculation with energy and orbital-gradient thresholds of 10⁻¹² Ha and 10⁻⁸. The MP2 response residual must be at most 10⁻⁹. At the minimum, the bond force must be below 10⁻⁷ Ha/bohr. Central gradient differences at 0.02, 0.01 and 0.005 bohr give the curvatures. Common-isotope reduced masses convert them to harmonic wavenumbers. Successive Richardson extrapolations must agree within 0.1 cm⁻¹. The largest observed difference was 0.000018 cm⁻¹ after rounding up.

The example records 18 runs with PySCF 2.15.1 on one CPU thread. The two methods alternate order between repetitions. Elapsed time covers the joint optimization and harmonic calculation inside an existing Python process. The median of three runs per molecule, averaged across molecules, was 2.937 s for RHF and 4.476 s for MP2. Times for the two observables share a `runId` and must be counted only once. The sample contains no billing data.

## Use your own data

* Keep `format` set to `aether.comparison-benchmark.v1` and `kind` set to `comparisonBenchmark`. Set `baselineId` to an entry in `methods`. Each method needs an `id`, `label` and `engine` chosen from `classical`, `quantum-simulator` and `quantum-hardware`.
* Give each reference a unique `id`, `molecule`, `property`, `unit`, `value`, nonempty `conditions`, `source` and `sourceType` of `experiment` or `reference`. Include the isotope, state, phase and all other necessary conditions, with explicit units in condition keys. Assign distinct property names to distinct observables. The report separates experimental and computed reference groups.
* Link results with `methodId` and `referenceId`. Supply `converged`, `value`, `unit` and matching `molecule`, `property` and `conditions`. Keep the conditions independent of prediction settings such as the electronic basis. The engine converts supported length, energy, frequency, angle, time and fraction units. Other units must match exactly. It reports errors in the first reference unit for that observable.
* Optional `sigma` values are standard uncertainties in the value's own unit. When both are present the engine assumes independent errors and combines them in quadrature. A zero combined uncertainty has no standard score. `tolerance` belongs to the reference and sets a positive absolute target in the same unit.
* Optional `wallSeconds` holds one time or the raw repetition array. Give all comparable timings the same `timingScope`. Include `cost` per run and `currency` for monetary comparisons. Matching cost definitions and hardware conditions are the caller's responsibility. The API never assigns a price to a missing value.
* Omit missing results or supply `excludeReason`. Incompatible, unconverged and excluded rows stay visible. A duplicate method/reference pair is an error. `converged` at the top level means the requested matrix was complete and passed the row checks. It says nothing about agreement with nature.

`summary` reports signed bias (prediction minus reference), mean absolute error, root mean square error and the largest absolute error for each method and observable. `comparisons` uses only the common included references. `speedup` divides the sum of baseline median times by the sum of alternative median times. `costRatio` uses the same direction. Values greater than one favor the alternative. Inconsistent scopes or currencies leave the respective ratio unavailable.

## Quantum workflow checks

The report lists reasons for each quantum workflow separately. A candidate must document the hardware `backend` and `evidence`, cover the same complete problem set as a classical baseline, and meet the prescribed accuracy with absolute error plus twice the combined uncertainty. Each row needs at least three `end-to-end` timings per method, with every hardware time below every classical time and no higher cost in the same currency. This conservative screen assumes the supplied metadata are accurate. Independent review must still verify the raw records, hardware attribution, classical baseline, resource accounting and statistical significance. `proven` always remains false.
