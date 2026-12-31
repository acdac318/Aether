# Fixed-endpoint instanton paths

[Example job](../source/examples/instanton.json) · [Implementation](../source/bridge/instanton.py) · [Tests](../source/tests/instanton_test.py)

Use this calculation to ask how isotope masses, coupling between transfers and relaxation of other coordinates affect the Euclidean action on an assumed potential. The example is a synthetic two-transfer model with two moving harmonic modes. Its parameters do not represent a measured molecule. The job takes no temperature, experimental rates or fitted Bell–Limbach coefficients.

Run from the Aether directory in Python with NumPy and SciPy.

```python
import json, runpy
from pathlib import Path

calculate = runpy.run_path("bridge/instanton.py")["calculate"]
job = json.loads(Path("examples/instanton.json").read_text(encoding="utf8"))
result = calculate(job)
for name in ("H", "D"):
    state = result[name]
    print(name, state["actionOverHbar"], state["synchronicity"], state["converged"])
    print(state["groupKineticFractions"])
```

## Specify the model

Use `kind: "instanton"`. Supply at least two independent coordinates in `coordinates`. The diagonal kinetic metric assumes orthogonal coordinates in Å with constant masses. For internal coordinates, supply effective masses consistent with this approximation. Coupled mass tensors, explicit electronic structure, rotations and constraints are outside this model.

| Coordinate field | Meaning |
| --- | --- |
| `label`, optional `group` | Unique coordinate name and optional shared name for summing kinetic fractions, e.g. an atom or framework |
| `startA`, `endA`, `massU` | Fixed endpoint values in Å and reference mass in u |
| `deuterate` | Optional boolean. With any marked H masses, repeat the optimization replacing all marked masses with 2.014102 u on the same surface |
| `barrierEV` | Assign a transfer coordinate with distinct endpoints and positive double-well height in eV. At least one transfer is required |
| `forceEVPerA2`, optional `shiftsA` | Assign a harmonic coordinate with force constant in eV/Å² and a map from transfer labels to displacements in Å |

Transfer coordinate i has midpoint cᵢ, signed half-displacement aᵢ and reduced coordinate xᵢ = (qᵢ − cᵢ)/aᵢ. Every transfer runs from −1 to +1, even for decreasing physical coordinates. For harmonic mode j the center is

    rⱼ(x) = cⱼ + aⱼ mean(x) + Σᵢ shiftsAᵢⱼ (1 − xᵢ²).

The potential in eV is

    V(q) = Σᵢ barrierEVᵢ (1 − xᵢ²)²
           + ½ Σ₍ᵢ,ₖ₎ strengthEVᵢₖ (xᵢ − xₖ)²
           + ½ Σⱼ forceEVPerA2ⱼ (qⱼ − rⱼ(x))².

Optional `couplings` entries specify two distinct transfer labels `a`, `b` and positive `strengthEV`. A pair penalizes unequal progress. Each term vanishes at both endpoints. `barrierEV` applies to an isolated transfer. The highest sampled bead potential above the starting well, `sampledPathBarrierEV`, depends on the full path and may miss an intervening peak. A transition-state search is needed to establish a static saddle height.

## Optimize and check the path

`durationFs` sets the total imaginary time (default 60 fs). With N beads **including both fixed endpoints**, Δτ = durationFs/(N−1). The discretized objective is

    S/ħ = [Σₙ Σᵢ mᵢ (qₙ₊₁,ᵢ − qₙ,ᵢ)² / (2 Δτ) + Δτ Σₙ wₙ V(qₙ)] / ħ.

Endpoint weights are ½ and interior weights are 1. The code uses 1 u = 103.64269653 eV fs²/Å² and ħ = 0.6582119569 eV fs. The initial grid varies every interior coordinate using analytic gradients and L-BFGS in scaled sine modes. Banded Cholesky tests the interior Hessian and permits up to two residual-reducing Newton corrections.

After a stationary grid with resolved transfer steps, a finer grid can use up to five banded Newton steps from the interpolated path. This applies to at most 36 coordinates with an iteration budget of at least 32. Proposals must stay within 0.02 Å of the interpolation and within 5% of each transfer half-span. The residual must decrease and the action must not increase beyond roundoff. A pivoted solve can propose a step for an indefinite interpolant with at most 16 coordinates. The final curvature check still tests the entire interior. Acceptance requires a residual at most the smaller of 10⁻¹⁰ eV/Å and one tenth of the requested tolerance. On failure the original L-BFGS procedure starts from the untouched interpolation. Only the accepted optimizer's iterations appear in the report. Tiny differences in the final action can change the selected seed among equivalent paths. Compare the paths and convergence diagnostics as well as the seed labels.

- `beadCounts` defaults to `[33,65,129]`. Provide 2–8 successively finer grids of 5–1025 beads, increasing the interval count at least 1.5-fold each time. Each finer grid starts from the preceding optimized path.
- `seedOffsetsFs` accepts a list of maps. Each entry starts a separate optimization with the named transfer centers offset from half the duration. Unspecified offsets are zero. The example compares simultaneous and two staggered starts. Offsets only initialize the path. Inspect `attempts` for each final action and crossing spread. Independent starts can coalesce.
- `initialPathA` supplies a custom starting path with evenly spaced rows, one column per coordinate in input order. Include both fixed endpoints and at most the initial bead count. This replaces the default centered seed unless explicit `seedOffsetsFs` are also present. Up to eight starts are allowed in total.
- `maxIterations` defaults to 600 per grid. `memoryMB` defaults to 1024 and bounds estimated numerical workspace. `maxSeconds` defaults to 300 and is checked between evaluations. Native calls can overrun this limit. `cores` is resource metadata. Set native thread limits through the launcher.

Each isotope reports the lowest numerically converged candidate if available. The final two grids must meet `gradientToleranceEVPerA` (default 10⁻⁶ eV/Å) for the maximum interior derivative of S divided by Δτ, with no Hessian curvature below −10⁻⁸ eV/Å² detected. Their absolute change in S/ħ must be within `actionTolerance` (default 0.01). The finest grid must resolve each transfer with a maximum step of 0.25 of its endpoint displacement. A materially lower unresolved candidate flags the result. Check `refinements` and `warnings` before interpreting any action.

**Numerical convergence is local.** Repeat for longer durations while maintaining or decreasing Δτ, compare additional initial paths and check surface sensitivity. The solver does not establish the global minimum or the infinite-time limit. A nearly free shift in the crossing time can make individual crossing times sensitive to the endpoints.

## Interpret the observables

- `imaginaryTimeFs`, `labels`, `pathA` and `potentialEV` give the finest selected path. `kineticActionOverHbar` and `potentialActionOverHbar` sum to `actionOverHbar`.
- `contributions[].kineticFraction` partitions the kinetic term by the mass-weighted sum of squared bead increments. `groupKineticFractions` sums these shares by group. The fractions depend on the coordinates and cannot assign the coupled potential energy to individual atoms.
- `synchronicity.firstHalfCrossingFs` interpolates the first midpoint crossing of each transfer. `spreadFs` is the latest minus earliest crossing. `maxProgressSpread` is the largest across-transfer range in progress from 0 to 1. Both spreads are null for one transfer. Check `recrossings` for repeated midpoint crossings. Imaginary times are not real-time delays.
- `logAmplitudeRatioHD` gives (Sᴰ − Sᴴ)/ħ, the natural log ratio of the exponential factors exp(−S/ħ), only when both paths pass the numerical checks. It omits fluctuation prefactors. An absolute tunnelling splitting requires additional wavefunction or fluctuation information. A thermal rate and its kinetic isotope effect require a rate model and thermal normalization. Do not use this value as a Bell–Limbach rate or as a measured splitting.

Run `python tests/instanton_test.py` to check gradients and curvature, the long-duration isolated quartic action 4|a|√(2mB)/(3ħ), isotope substitution, refinement, multi-start behavior and a synthetic 36-coordinate system with nonzero kinetic contributions from every coordinate.

## Ground-state splitting including fluctuations

Use the same Python example above with [instanton-splitting.json](../source/examples/instanton-splitting.json) or submit that job as `kind: "instanton"` in Study. Set `fluctuations: true` only for symmetry-related wells. Couplings must connect the transfer coordinates. Each harmonic spectator can have an endpoint displacement or even shifts along the path. Using both on the same mode breaks the supported symmetry.

For each isotope inspect `result[name]["fluctuations"]`. The single-path, one-loop estimate uses

$$
K = \frac{\det D_\mathrm{well}}{\det(D_\mathrm{path}|_{t^\perp})},
\qquad A=2\hbar\sqrt{\frac{S}{2\pi\hbar}K},
\qquad \Delta = A e^{-S/\hbar}.
$$

Here D is the fixed-endpoint, mass-weighted potential Hessian plus the discrete negative second derivative in imaginary time. The removed translation mode t is the normalized mass-weighted tangent. A banded Cholesky factorization of one principal minor and a Schur complement give the determinant on the tangent complement. This avoids dividing by the nearly zero eigenvalue. The well reference uses the harmonic normal frequencies on the identical time grid. [Ring-polymer instanton formulation](https://arxiv.org/abs/2304.10963) · [Quartic double-well comparison](https://doi.org/10.1103/PhysRevD.110.116023)

- Require a resolved path without recrossings and an isolated translation mode. The relaxation direction at the pinned coordinate must have squared tangent overlap above 0.999 and absolute curvature below 0.001 times the lowest well frequency squared. A shifted minor checks separation from other soft modes.
- Inspect `checks`, `beadLogChange` and `durationLogChange`. Compare the two finest grids, then independently relax a shorter path at about 80% of the duration with the finest time step. Both changes in ln Δ must be within `splittingLogTolerance` (default 0.01). Increase duration and bead count independently to verify the asymptotic regime.
- Each isotope has a separate `fluctuations.converged` flag. When both pass, the top-level numerical flag can pass. Report `prefactorEV` and `splittingEV` for A and Δ. `splittingHz` means Δ/h in cycles per second. For extreme values use `log10SplittingHz`. This frequency cannot be used as a thermal reaction rate. `logAmplitudeRatioHD` still compares just the exponentials.

### Independent check on a coupled two-coordinate model

Run `python -I -B -X utf8 tests/instanton_splitting_test.py -v`. The test independently constructs the two-coordinate Schrödinger Hamiltonian in bases of 48 × 8 and 64 × 12 oscillator functions and subtracts its two lowest eigenvalues. These numerical references use the same synthetic potential. The path includes a heavy harmonic mode displaced near the transfer midpoint.

| Isotope | Quantum Δ (eV), 48 × 8 | Quantum Δ (eV), 64 × 12 | One-loop Δ (eV) | One-loop deviation |
| --- | ---: | ---: | ---: | ---: |
| H | 0.0009623419612 | 0.0009623419614 | 0.001131459274 | +17.57% |
| D | 0.00003883884340 | 0.00003883884343 | 0.00004327010171 | +11.41% |

The splitting passed the path refinement checks for both masses. The deviation from the independent quantum solution remains substantial. This comparison measures the limitations of the semiclassical approximation without fitting any prefactor. The model includes one path and omits additional symmetry factors, higher-order fluctuations, thermal populations and environmental dissipation. Physical convergence remains unresolved. An experimental or ab initio molecular splitting requires an independently validated molecular potential.
