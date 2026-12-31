# LiH and LiD with responding electrons

Run checkout commands from `source/` unless specified otherwise.

**The isotope dependence of the optical vibration is reproduced much more closely than the isotope dependence of the electronic gap.** The calculations below separate three effects.

- Allowing the electronic cloud to follow H softens the restoring force. At the 4³ k mesh and 32 Ha, a rigid-density Γ displacement costs 1.07891 Ha/bohr² in curvature. Relaxing the electrons at the same displacement gives 0.009067 Ha/bohr². The frozen quantity is a diagnostic of a fixed density at a point-ion equilibrium. It is not the curvature of an optimized NEO nuclear orbital.
- A long-wavelength electric field splits longitudinal and transverse optical modes. Treating the long-range coupling to carriers dynamically gives a **positive** D minus H contribution of **38.49 meV** in a continuum model.
- The trace of the three folded X-valley gaps under short-period displacements is strongly mode dependent. Its coarse 2³ q adiabatic estimate even has the **wrong sign** for the measured bulk isotope shift.

These are separate diagnostics. Do not combine their shifts or add them to [periodic NEO](periodic-neo.md). The measured gap difference near +103 meV at low temperature, inferred from [optical spectra](https://doi.org/10.1070/PU1997v040n06ABEH000244), involves a different observable than either partial contribution. No measured gap, charge, frequency or dielectric constant enters the solver. Each output carries physical convergence **unresolved**.

## Checks against independent calculations and experiment

All values below use cubic rock salt at a common conventional lattice parameter of 4.08 Å unless specified. The Li, H and D masses are 7.016004, 1.007825 and 2.014102 u. The static electronic solver uses LDA/VWN, local GTH-PADE with the Li 1s electrons included, and GTH-DZVP Bloch orbitals projected on a kinetic-energy sphere. The electronic mesh is Γ centered. The cutoff truncates the Fourier representation of the Gaussians. It does not imply a complete plane-wave variational space.

| Electronic k mesh at 32 Ha | Z* of H (e) | ε∞ | H TO (THz) | D TO (THz) | H LO (THz) | D LO (THz) | Polar gap contribution D−H (meV) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 4³ | −1.34114 | 6.84591 | 15.632 | 11.731 | 31.952 | 23.977 | +29.627 |
| 6³ | −1.08451 | 5.17161 | 17.046 | 12.792 | 31.028 | 23.284 | +35.549 |
| 8³ | −1.04265 | 4.84117 | 17.015 | 12.768 | 30.874 | 23.169 | +37.788 |
| 10³ | −1.03391 | 4.75444 | 17.030 | 12.780 | 30.896 | 23.185 | +38.486 |

- [Ambient infrared values](https://doi.org/10.1088/0953-8984/24/43/435402) are 17.7 and 13.4 THz. D minus H is −4.30 THz, compared with −4.2502 THz at 10³. Individual frequencies are too low by 0.670 and 0.620 THz. The small error of the difference partly reflects cancellation. The calculation excludes thermal expansion, isotope-dependent cell relaxation and anharmonicity.
- [Independent VASP DFPT](https://doi.org/10.1103/PhysRevB.95.014307) gives Z* of H of −1.02 e. The 10³ value differs by 0.014 e. These calculations have different electronic approximations. This is a scale check, not a matched implementation test.
- At a = 4.084 Å, 4³ k, 60 Ha, 0.003 Å displacement, the separate plane-wave program used for the original comparison gives 13.91490 THz. The Gaussian projection gives 14.05091 THz. Both are well below experiment at this coarse k mesh.
- At 4³ k and 32 Ha, halving both the H step from 0.01 to 0.005 Å and the electronic stencil from 0.002 to 0.001 bohr⁻¹ changes the polar term by +0.00172 meV. At these smaller steps, switching from DZVP to TZV2P changes it by +0.4785 meV. At the original steps, raising the cutoff from 14 to 32 Ha changes it by +6.75 meV. Convergence of one stencil does not resolve the basis or cutoff error.

## How the models work

The polar route differentiates the occupied projector at fixed plane-wave indices with respect to k and the H coordinate. This removes arbitrary phases and rotations within the occupied space. Z* includes the ionic term and the electronic polarization derivative. The electric field response iterates the Hartree and VWN kernel in the projected occupied–virtual space. The reported independent-particle dielectric constant is the first iteration. The self-consistent one determines the longitudinal force constant.

In atomic units for this cubic binary insulator, K_LO = K_TO + 4π Z*²/(Ω ε∞). The model uses ε₀ = ε∞ K_LO/K_TO, a single longitudinal branch and ω_LO = √(K_LO/μ). The curvature of each X-edge band along the valley axis and perpendicular to it gives an ellipsoidal mass. The zero-point gap contribution is −√(ω_LO/2) (1/ε∞ − 1/ε₀) times the angular average of the sum of the square roots of the electron and hole directional masses. A 48-node Gauss–Legendre rule evaluates the average. This is a lowest-order [generalized Fröhlich continuum approximation](https://doi.org/10.1038/s41524-020-00434-z). It omits finite-q short-range effects and strong-coupling corrections. Its dynamic phonon denominator matters in a polar crystal.

The separate frozen-displacement route uses the Γ, X and L stars covering the 2³ q mesh. Two-primitive-cell supercells represent the signs at X and L. The total energy and the gap are recomputed for the independent Li and H displacements. At X a simultaneous displacement determines their mixed derivative. At L inversion about Li rules out this cross term. Γ uses the relative displacement and explicitly removes the three translations. Each wavevector folds the same electronic k grid, and the calculation takes the trace within the set of coincident X valleys. The trace avoids selecting a cusp but does not yield the minimum gap of a disordered crystal.

For a mass-normalized displacement u and harmonic frequency ω, the contribution is g uᵀ D u / (4 Nq ω), where D is the Hessian of the X trace, g the star and polarization multiplicity, and Nq = 8. The 45 non-translational modes include both sublattices. A nonpositive retained frequency suppresses the aggregate shift. There is no nonanalytic LO field in this route.

| 4³ k, 2³ q | H displacement step (Å) | D−H trace estimate (meV) |
|---|---:|---:|
| 14 Ha | 0.010 | −43.32813 |
| 14 Ha | 0.005 | −43.37008 |
| 32 Ha | 0.010 | −40.07448 |

At 32 Ha the H gap curvature at X is −2.028 eV/bohr² longitudinally and +3.572 eV/bohr² transversely. At L it is −1.601 and +0.025 eV/bohr². A single local displacement cannot represent all these responses. A bulk prediction still needs converged q integration, a consistent nonadiabatic treatment of the small-q sector and remaining couplings without double counting, and a matched optical observable.

## Performance and reproduction

Single thread on the same host, Python 3.13.12, PySCF 2.15.1. At 4³ k and 14 Ha the complex time-reversal-pair reference took **13.790 s median**, and the accelerated route **3.124 s median** (4.41×). Each timed call includes SCFs, field response, masses and quadrature after imports. The six-run order was fast, reference, reference, fast, fast, reference. The largest change in the polar isotope term was 8.33 × 10⁻⁸ meV or less. This is an implementation comparison on a small case, not a general speed claim.

The accelerated solver uses little groups of the distorted lattice, reciprocal-space phase factors, real arithmetic at time-reversal invariant k, inversion of the positive Γ solution, and a reusable electronic potential as an SCF guess. Both paths keep FP64 and the same 10⁻¹⁰ Ha SCF potential-residual test. The additional electric-field residual threshold is 10⁻⁸. In the 14 Ha phonon sweep, reusing the potential lowered the total iterations from 168 to 117, changing the trace shift by 0.000475 meV. Explicit negative displacements with the full complex path agreed with the reduced positive Γ, X and L controls within 8.73 × 10⁻⁸ eV in the trace gap.

### Occupied states and finite differences

The current implementation also reuses the converged occupied space of the positively displaced crystal for the polar calculation. At a time-reversal-invariant k point it first removes the phase used to make the SCF orbitals real. In this nonmagnetic scalar calculation, inversion through Li followed by time reversal gives the negative-displacement periodic orbitals as the complex conjugates of the positive-displacement orbitals at the inverted grid point, up to a unitary rotation. The occupied projector cancels that rotation. The saved states are local to a single call and limited to 64 MiB. Above that limit the solver rebuilds the positive-displacement orbitals from the converged potential.

For a complex orbital block A = R + iI and real local potential V, the fast SCF path evaluates A†VA from RᵀVR, IᵀVI and RᵀVI. The remaining cross term is the transpose of RᵀVI. This identity preserves every orbital and grid point. Both signs of the k derivative still use independent solves at fixed reciprocal indices. Effective masses require eigenvalues only, and the polarization derivative uses just the occupied columns of the displaced states. The undisplaced field response retains the full virtual space.

Use `--no-reuse` to check both displacement signs explicitly. Use `--reference` for direct complex matrix products and both signs without spatial symmetry reduction. The benchmark above records an earlier implementation. For a new timing comparison, match the mesh, cutoff, basis, steps and thread count, then compare the force curvature, effective charge, dielectric response, masses and H/D frequencies alongside the final shift.

Run from the source directory with Python, PySCF, NumPy and SciPy installed.

```sh
python bridge/lih_vibronic.py polar --mesh 10 --cutoff 32
python bridge/lih_vibronic.py polar --mesh 4 --cutoff 14 --reference
python bridge/lih_vibronic.py polar --mesh 4 --cutoff 14
python bridge/lih_vibronic.py polar --mesh 4 --basis gth-tzv2p --step 0.005 --dk 0.001 --no-reuse
python bridge/lih_vibronic.py phonon --mesh 4 --cutoff 32 --no-reuse
python tests/lih_vibronic_test.py -v
```

The option --mesh selects the electronic mesh only. The phonon q mesh stays 2³. Use --no-reuse to repeat cold starts with symmetry and --reference to disable spatial reduction and real blocks as well. A memory precheck limits orbital storage.
