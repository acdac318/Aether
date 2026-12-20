# H₂ and D₂ vibrational fundamentals

[Rotational dependence for H₂, HD and D₂](rotation-study.md) uses an independent published electronic potential for a separate comparison.

Run from the project root using an environment with PySCF, NumPy and SciPy.

```sh
python -I -B tools/isotope_benchmark.py --output work/isotope-benchmark.json
```

This separate Born–Oppenheimer calculation predicts the J=0 vibrational interval from v=0 to v=1 for two isotopologues. The measured intervals are from [Dickenson et al., Physical Review Letters 110, 193601, Table II](https://doi.org/10.1103/PhysRevLett.110.193601). The code uses the experimental values only to report errors after solving for the levels.

| Molecule | Experiment (cm⁻¹) | cc-pVDZ (cm⁻¹) | Error | cc-pVTZ (cm⁻¹) | Error |
|---|---:|---:|---:|---:|---:|
| H₂ | 4161.16632(18) | 4145.52735 | −15.63897 | 4166.77366 | +5.60734 |
| D₂ | 2993.61713(17) | 2981.41326 | −12.20387 | 2996.97970 | +3.36257 |

The one-thread run used PySCF 2.15.1 and SciPy 1.17.1. The two basis calculations took 4.62 s and 12.93 s in this run. Timings depend on the machine and other workloads.

## Reproducing the calculation

1. At 161 separations between 0.4 and 4.4 bohr, form the nonrelativistic two-electron Hamiltonian in orthonormal orbitals. Use all symmetric spatial pairs for the singlet. Diagonalize the entire singlet configuration space for its lowest energy, then add 1/R. At 1.4 bohr an independent PySCF determinant solver agreed within 2.3 × 10⁻¹⁴ Ha using the same integrals.
2. Interpolate each electronic curve with a cubic spline. Solve the one-dimensional radial equation for each bare nuclear reduced mass with a sixth-order finite difference stencil and 0.0025 bohr spacing. The same potential is used for both isotopes. The interval is anharmonic because the nuclear calculation samples a full curve.
3. Double the radial step, then separately omit every other electronic point. Across the four results the largest changes were below 5 × 10⁻⁸ and 0.00055 cm⁻¹, respectively. These are sensitivity checks, not bounds on the total error. Both lowest states have less than 2 × 10⁻¹¹ probability near the edges in the reported runs.

Changing the electronic basis moves both intervals much more than changing the grids. Neither basis approaches the experimental uncertainties. The model omits finite-mass corrections to the electronic potential, nonadiabatic couplings, relativity and radiative effects. This benchmark tests vibrational isotope dependence in the Born–Oppenheimer model. The multicomponent [NEO solver](neo-extended.md), proton densities and EPC parameters require separate validation.
