# Selected configuration interaction

Aether builds a sparse Hamiltonian for selected electronic configurations. The calculation starts from the Hartree–Fock determinant. Each iteration solves the current Hamiltonian, examines the external single and double excitations and adds a batch of the most important determinants. A separate second-order Epstein–Nesbet (EN) correction estimates the effect of omitted configurations.

## Run a calculation

Use [the nitrogen example](../source/examples/selected-ci.json) from the project directory with Python, NumPy, SciPy and PySCF.

```sh
python -I -B bridge/selected_ci.py < examples/selected-ci.json > n2.json
python -I -B tests/selected_ci_test.py
```

The Python and MCP study interfaces accept the same JSON object as the `spec` of `Study.run` or `aether_run`. For example, to check a sequence of decreasing SHCI thresholds using deterministic PT2, run

```python
import json
from pathlib import Path
from bridge.study_api import Study

study = Study("N2 active-space check")
spec = json.loads(Path("examples/selected-ci.json").read_text())
for threshold in (0.005, 0.001, 0.0005):
    record = study.run(dict(spec, selectionThresholdHa=threshold, pt2ThresholdHa=0))
    print(threshold, record["status"], record["metrics"])
```

| Input | Meaning |
| --- | --- |
| `kind`, `variant` | `selectedCI` with `cipsi` (default) or `shci` |
| `atoms`, `basis` | Array of `{el, x, y, z}` in Å and a PySCF molecular basis alias. Default STO-3G. |
| `charge`, `multiplicity` | Defaults 0 and 1. Multiplicity sets the spin projection. |
| `activeElectrons`, `activeOrbitals` | Required electron and spatial-orbital counts. Other occupied orbitals must be doubly occupied. |
| `activeMOIndices` | Optional ordered, distinct, one-based orbital numbers. Default starts after the frozen core. |
| `selectionThresholdHa` | Minimum selection score in hartree. Default 0.0001. The two variants use different scores. |
| `batchSize`, `maxDeterminants`, `maxIterations` | Up to 256 additions at a time, 5000 determinants and 12 solves by default. A budget stop leaves `selectionConverged=false` when candidates remain. |
| `pt2ThresholdHa` | SHCI deterministic partition cutoff in hartree. Default 0.001. Set 0 for fully deterministic EN. CIPSI always uses deterministic EN. |
| `samples`, `replicas`, `seed` | SHCI uses 2000 draws for each of two replicas in each of 12 independent pairs by default, seed 42. Minimum two pairs. |
| `compareCASCI` | Optional independent PySCF FCI solver on identical integrals, default false. Full-space vectors can be very large. |
| `cores`, `memoryMB`, `maxSeconds` | Defaults 1 PySCF thread, 1024 MiB estimated memory budget and 120 s. Resource checks occur between operations. They cannot interrupt a native library call or enforce process-wide peak memory. |

## How to read the output

PySCF supplies the RHF or ROHF solution and frozen-core molecular integrals. Aether applies the Slater–Condon rules in the fixed spin-projection sector, with all alpha orbitals followed by all beta orbitals. It stores each selected determinant pair once, reuses matrix elements from prior iterations and sorts double-excitation integrals for early termination of the heat-bath scan. The selected ground-state solve switches from dense diagonalization to a sparse iterative eigensolver above 48 determinants. `residualHa` measures the eigen-equation error **inside the selected space**.

For an external determinant a, define the source contributions tᵢ = Hₐᵢ cᵢ, their sum Vₐ and the denominator Δₐ = E − Hₐₐ.

* The [CIPSI](https://quantum-package.readthedocs.io/en/master/intro/selected_ci.html) score is |Vₐ² / Δₐ|. A coupled degeneracy receives priority.
* The [heat-bath CI](https://doi.org/10.1021/acs.jctc.6b00407) score is maxᵢ |tᵢ|. The algorithm can discard small individual contributions while selecting configurations.
* Deterministic EN adds Σₐ Vₐ² / Δₐ to the variational energy. `correctedEnergyHa` may fall below the exact active-space ground state. A detected coupled denominator smaller than 10⁻¹² Ha in magnitude suppresses the correction. Positive and small sampled denominators trigger warnings.

Aether implements a paired-replica variant of [semistochastic HCI](https://doi.org/10.1021/acs.jctc.6b01028). For each target, D is the sum of terms with |tᵢ| at or above the PT2 cutoff. Independent draws with probabilities pᵢ proportional to |cᵢ| produce two estimates X and Y of the remaining sum, each averaging tᵢ / pᵢ for the small terms and zero for the large terms. The estimator (D² + D(X+Y) + XY) / Δₐ has the desired expectation for nonzero denominators because the two draws are independent. The cross terms also handle targets with contributions on both sides of the cutoff.

`pt2StdErrHa` describes variation between independent pair estimates. Rare contributions can be missed. Repeat with other seeds, increase samples or use deterministic EN. A small standard error says little about orbital choice, spin contamination or omitted higher-order terms. Verify `spinSquared`, compare thresholds, inspect active orbitals and repeat in larger spaces before interpreting energy differences. The reported leading occupations index the ordered active list.

## Sparse workspace and reproducibility

When the sparse columns fit the memory budget, the solver reuses their couplings for both parts of the replica estimate. Each target enters the reduction in order of its first accepted contribution. The solver keeps that order across blocks and retains the scalar path for limited memory. At a cutoff boundary the deterministic part includes equality. A target shared by both parts still contributes its cross terms exactly once per pair.

The estimator preserves the random seed, the determinant ordering and the degeneracy check. When squaring a very small deterministic amplitude would enter the subnormal range, the solver divides by the checked denominator before the second multiplication. This also applies to CIPSI scores.

## Numerical checks

One Windows CPU run with PySCF 2.15.1 used N₂ at 1.6 Å, RHF/STO-3G and 6 electrons in 6 orbitals. PySCF CASCI gave −107.51339505095328 Ha over the 400-determinant sector. Differences below are signed relative to that calculation, in microhartree.

| Selection | Threshold (Ha) | EN | Determinants | Variational error | Corrected error |
| --- | ---: | --- | ---: | ---: | ---: |
| SHCI | 0.005 | Example seed and draws | 88 | +158.093 | −28.100 |
| SHCI | 0.005 | Deterministic | 88 | +158.093 | −29.772 |
| SHCI | 0.0005 | Deterministic | 104 | <0.001 absolute | <0.001 absolute |
| CIPSI | 0.00002 | Deterministic | 92 | +38.841 | +1.513 |
| CIPSI | 0 | Deterministic | 400 | <0.001 absolute | <0.001 absolute |

The example's sampling standard error was 4.851 μHa. Its spin diagnostic flagged ⟨S²⟩ = 0.000542 for the singlet. Tightening selection reduced that value below 10⁻¹⁰ in this run. Degenerate orbitals may rotate across numerical libraries, changing determinant counts and the selected-space error. These are checks on the active-space calculation only. They provide no experimental accuracy or speed guarantee.

The tests also compare every entry of an asymmetric random four-orbital Hamiltonian with PySCF, check both selection rankings and the EN sum against the reference matrix, verify stochastic reproducibility, reject a singular denominator, and test a reordered open-shell H₃ calculation.

## Scope

Fixed real spatial orbitals, one variational ground state and fixed spin projection. A selected space may mix total spins or miss disconnected symmetry sectors. Threshold convergence certifies only that no connected candidate reaches the requested score. Selection does not require full-CI vectors, but four-index integrals and sorted double lists still scale quartically in the active orbital count. CIPSI enumerates the connected external space. Semistochastic EN stores sampled target contributions across replica pairs. Current determinant loops run on the CPU. No GPU, distributed-memory or orbital-optimization performance is implied.
