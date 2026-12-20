# Selected CI timing on stretched nitrogen

On 2026-12-17 the median time for a complete call to `calculate` fell from 54.58 s to 4.91 s for CIPSI and from 29.78 s to 7.23 s for SHCI. The calculation includes reference SCF, the active-space integral transformation, selection, diagonalization, PT2 and spin diagnostics. Python process startup and JSON serialization are excluded.

| Method | Before, seconds | After, seconds | Ratio of medians |
|---|---|---|---|
| CIPSI | 34.967, 54.579, 61.052 | 5.312, 4.905, 4.745 | 11.13× |
| SHCI | 30.958, 29.782, 29.359 | 7.885, 7.233, 6.518 | 4.12× |

These are local wall times on a shared Windows machine. The three baseline calls and three accelerated calls ran in separate groups. Concurrent load varied appreciably. A second check in one Python process using the streaming and cached paths gave 64.19 s and 4.61 s for CIPSI and 32.15 s and 7.07 s for SHCI. The ratios depend on the machine, determinant count, number of selection passes and memory available.

## What changed

In a separate profiled CIPSI run, external score construction accounted for 132.05 of 156.27 profiled seconds. The profiler recorded 18,725,376 entries and resumptions of the link generator. The Slater–Condon couplings stay fixed while CI coefficients change.

The accelerated path stores connected columns once as sparse target IDs and FP64 values, recalculates products with the current coefficients in source order and filters newly selected targets. It evaluates new external diagonals in blocks. NumPy 2 can evaluate double-excitation phase signs with a vector population count for up to 64 spin orbitals. Other cases retain the scalar link generator. Replica PT2 uses a vector update per source and preserves replica draws and the exact large-term boundary.

The cache lasts for one solve. A conservative estimate reserves storage for the variational matrix and bounds the cache to a third of the remaining budget after model setup. Insufficient workspace falls back to streaming. Dense full-space Hamiltonians are never allocated. The cost of the cache can outweigh the saving for short runs.

## Accuracy checks and scope

Both runs used N₂ at 1.60 Å, RHF/6-31G, CAS(10,10) with 63,504 possible determinants, 128 additions per batch, at most 24 iterations, 1,024 MiB and one thread. The CI residual check and solver tolerance were unchanged. CIPSI used a selection threshold of 10⁻⁸ Ha and deterministic EN-PT2. SHCI used 10⁻⁴ Ha selection, 10⁻³ Ha PT2 threshold, 12 replica pairs, 2,000 draws and seed 42. The Python environment was Python 3.13.12, NumPy 2.4.4, SciPy 1.17.1 and PySCF 2.15.1.

| Method | Variational energy (Ha) | PT2 (Ha) | CI residual (Ha) |
|---|---|---|---|
| CIPSI | −108.84642490891918 | −0.0001804395957623287 | 2.16 × 10⁻¹¹ |
| SHCI | −108.84626647902596 | −0.00033151802516064266 | 1.98 × 10⁻¹¹ |

The final JSON results matched exactly after removing elapsed time, including the iteration history, spin and stochastic error. Both methods reached the 2,000-determinant budget in 17 iterations with candidates still eligible. This checks equivalence at fixed cost. The selected expansions still have truncation error and the SHCI PT2 standard error is 4.93 × 10⁻⁶ Ha. No full-CI comparison was included in these timings.

## Reproduce

Run from the Aether directory. The benchmark alternates the order of the two implementations and verifies every output field except elapsed time. Each call creates a fresh molecular model.

```sh
python -I -B tests/selected_ci_test.py
python -I -B tests/selected_ci_cache_test.py
python -I -B tests/selected_ci_benchmark.py --repeats 3 > selected-ci-timing.json
```

The [solver tests](../source/tests/selected_ci_test.py) check small active spaces against PySCF. The [cache tests](../source/tests/selected_ci_cache_test.py) compare scalar and accelerated columns, diagonals, PT2, threshold ties, zero coefficients, open shells and memory fallback. See [Selected CI](selected-ci.md) for the estimator and its limitations.
