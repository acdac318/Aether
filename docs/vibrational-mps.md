# Vibrational ground states with matrix product states

Run checkout commands from `source/` unless specified otherwise.

This stand-alone Python solver computes a ground energy and one-coordinate marginal probabilities for a finite open chain. Each site is a one-dimensional displacement coordinate. Sites may have different effective masses and polynomial potentials. Adjacent sites interact through a bilinear term. This restricted model does not import arbitrary molecular potential surfaces, reverse-engineer normal modes, or compute spectra. It is not a general sparse-grid DVR implementation.

## Run

Install NumPy and SciPy in the chosen environment. In the source tree, run

```sh
python bridge/vibrational_mps.py examples/vibrational-mps.json
python tests/vibrational_mps_test.py -v
```

The CLI prints a JSON object to stdout. Without a filename it reads one JSON object from stdin. In Python, call `bridge.vibrational_mps.calculate(job)`. For timing comparisons set the BLAS and OpenMP thread counts to one before importing the Python module. Direct CLI execution already sets these limits.

[The example](../source/examples/vibrational-mps.json) uses eight coupled coordinates with alternating masses and a positive-definite harmonic force matrix. A small anharmonic exercise is

```json
{
  "kind": "vibrationalMPS",
  "gridPoints": 7,
  "extentA": 0.8,
  "bondDimensions": [1, 7],
  "sweeps": 2,
  "modes": [
    {"massU": 1.007825, "localEV": [0, 0, 2, 0, 0]},
    {"massU": 2.014102, "localEV": [0.01, 0.08, -0.2, 0.15, 4]},
    {"massU": 1.007825, "localEV": [0, 0, 2, 0, 0]}
  ],
  "couplingsEVPerA2": [-0.8, 0.5]
}
```

The seven-point grid is for comparison with a tiny full matrix only. Refine both grid and box before interpreting a physical model.

## Hamiltonian and implementation

Each site has kinetic energy −ℏ²∂²/(2mᵢ∂qᵢ²) and potential Σₚ cᵢₚ qᵢᵖ. `massU` is in atomic mass units and `localEV` supplies the five coefficients in increasing order p = 0…4, in eV/Åᵖ. The pair potential is Σᵢ gᵢ qᵢ qᵢ₊₁, with one `couplingsEVPerA2` entry per neighboring pair. There is no implicit ½ factor. For example, [0,0,2,0,0] corresponds to a spring constant of 4 eV/Å².

The grid contains d equally spaced interior points of the box [−L,L], with L=`extentA`. An orthonormal discrete sine transform maps the first d particle-in-a-box kinetic energies ℏ²π²k²/(8mL²) to the grid. The potential is diagonal in this discrete variable representation (DVR). An MPS represents the state. The matrix product operator uses three channels, identity, terminal position and accumulated block Hamiltonian. For each adjacent pair the effective matrix acts on a reshaped trial vector X through

```text
H(X) = A X + X Bᵀ + g diag(q_left) X diag(q_right)
```

Here A and B already include the sites being optimized and their coupling to their respective environments. Each two-site solution is split by SVD, truncated and normalized. A full sweep includes both directions. The reported energy is recomputed from the retained state. The production solver constructs neither a global Hamiltonian nor a dense two-site Hamiltonian. Full matrices appear only in independent tests with at most 512 product states. For broader background see [Baiardi et al., Vibrational Density Matrix Renormalization Group](https://arxiv.org/abs/1703.09313).

For blocks of at most 200 rows each, a preconditioned Rayleigh–Ritz search uses the eigenbases of A and B and retains the full coupling. Completing a square gives a lower bound on the local Hamiltonian, the Kronecker sum of A − |g|Qₗ²/2 and B − |g|Qᵣ²/2. Its second eigenvalue bounds the first excited energy from below. A candidate must lie below this bound by more than its residual and a numerical margin. Its residual is checked again with the original operator, including a gap-dependent limit and the requested local tolerance.

If the check fails, the solver uses matrix-free Lanczos for that bond. At a sweep reversal the same bond can reuse the verified, untruncated SVD while both environments remain unchanged. The split and truncation are repeated for the current direction and bond limit. The counters `pairTrials`, `verifiedPairs` and `reusedPairs` distinguish searches, accepted roots and repeated visits. Set `AETHER_MPS_PAIR=0` to force Lanczos for comparison.

## Interpreting a result

- `gridA` gives coordinates in Å. Each `marginals[i].probability` sums to one. Divide by the spacing to approximate a probability density. `edgeWeight` sums the probabilities on the two outer grid points. Increase the box when those probabilities matter, increasing grid size at the same time.
- `bondDimensions` is a strictly increasing list. `sweeps` applies to every bond limit. Inspect the energy trend, discarded weight and largest local residual. A small local residual alone cannot certify the global ground state. Repeat with larger bond limits and inspect competing minima.
- `converged` requires the final sweep change and maximum local residual to be below `toleranceEV` and the largest discarded weight to be below 10⁻⁹. This checks only the chosen finite grid. `physicalConvergence` remains `unresolved`. The finite-grid energy can fall below the continuum value.
- `harmonicReference` is available only for positive-definite quadratic forms. It uses a separate mass-weighted force-matrix diagonalization and includes the shifted minimum for linear terms. Quartic, cubic or unstable harmonic input has no such check.
- Limits are 2–100 coordinates, 5–65 grid points, maximum bond 64, at most 20 sweeps per bond limit. A conservative memory estimate and a wall-time guard apply. A single native linear algebra call can outlast the remaining time budget.

## Validation

The three-mode anharmonic example above has 343 product states. An independent dense Hamiltonian using SciPy DST-I and Kronecker products gave 0.14145865965267013 eV. Bond 1 gave 0.14331652276125448 eV after two sweeps. Bond 7 gave 0.1414586596526704 eV. All one-mode probability arrays agreed with the independent eigenvector within 2 × 10⁻⁹ absolute tolerance.

The eight-mode harmonic example uses two sweeps each at bond limits 1, 3 and 8. The continuum energy is 0.4322612325337272 eV. Two sample runs in Windows x64 Python 3.13.12 with one numerical thread yielded

| Interior points per coordinate | Product dimension | Final MPS elements | Largest local vector | Energy (eV) | Solver seconds |
|---:|---:|---:|---:|---:|---:|
| 15 | 2,562,890,625 | 6,000 | 14,400 | 0.4322608402133473 | 2.89 |
| 19 | 16,983,563,041 | 7,600 | 23,104 | 0.4322612324668829 | 3.59 |

The element counts refer only to the final MPS. Krylov vectors, environments and dense block factors require additional memory. These timings demonstrate tractability on a weakly coupled model. They do not measure speedup against a full solver, or predict the required rank for strongly entangled vibrational states.
