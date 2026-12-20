# What each Aether comparison tests

A converged iteration, a stable electronic state and a converged observable answer separate questions. Read the case input and the observable together. The accompanying files contain local measurements. There has been no third-party certification.

## Reproduce locally

From the full source directory, use Node.js 22 or newer and Python with NumPy, SciPy and PySCF. Use an empty destination for each run. Set AETHER_DOCS_PYTHON to the Python executable when running the Node comparison.

```sh
node tools/validate-molecules.cjs my-molecules.json
python -I -B tools/validation-study.py new-study
node tools/verify-studies.cjs new-study/REPRODUCTIONS.json
```

Compare the resulting rows with [VALIDATION.json](VALIDATION.json) and [REPRODUCTIONS.json](REPRODUCTIONS.json). Check the source hashes and water input digest before comparing releases. Compare by system, method, basis, observable and units. Raw times, machine information and timestamps may change. The offline kit includes the molecular replay and the study results. The Python study requires the source tree. It recalculates nuclear spectra using saved electronic grids. See [water-replay.json](water-replay.json) for the water data. The independent NEO energies in that file were obtained previously.

### Evidence key for individual observables

| Level | Evidence | Example |
| --- | --- | --- |
| 0 | A value with no validation of that observable | A single optical-gap estimate |
| 1 | Numerical refinement, a conservation law or comparison to an analytic limit | LiH mesh series, PCET detailed balance |
| 2 | A second implementation using matched inputs | PySCF electronic energies, stored external NEO-HF energies |
| 3 | Published comparison with an identifiable table, observable and model | Seven hydrogen isotopologue transitions |
| 4 | Experiment with a documented measurement definition | Gas-phase fundamentals |

These levels classify the comparator. An experimental comparison can reveal a large discrepancy. No level establishes agreement for another property, convergence of the physical model or an advantage in speed.

## NO₂ and other open shells

The [original two cases](no2-before.json) reached stationary points. A zero first derivative does not preclude a direction of negative curvature. Both original UHF solutions had negative curvature under real orbital rotations. In STO-3G the energy fell by 15.913 mHa and in 6-31G it fell by 3.028 mHa after reoptimization. Geometry, electron count, multiplicity and basis were unchanged.

Aether applies a matrix-free curvature operator and searches for a negative mode using a Davidson subspace. It rotates orbitals along both signs of that mode and repeats SCF. A new state must converge and lower the energy. Inspect stateSearch.first, attempts, checks and status. A small residual alone cannot certify a ground state. The search covers internal real rotations. It does not test complex rotations, all broken symmetries or every spin sector. For a specific excited state retain an explicit occupation or a separate state-tracking protocol. The diagnostic option tuning.stateSearch = "first" retains the first stationary point.

The reference calculation independently forms the PySCF orbital Hessian and diagonalizes it. It uses its own starting guess and iterations. See [PySCF stability analysis](https://pyscf.org/user/scf.html#stability-analysis) and [ROHF](https://pyscf.org/_modules/pyscf/scf/rohf.html). The largest final difference in lowest curvature among 109 paired checks was below 4.3 × 10⁻⁹ Ha. Both doublet UHF determinants remain spin contaminated. The separate high-spin ROHF solution constrains paired spatial orbitals and has ⟨S²⟩ = 0.75. Its energy belongs to that restricted model.

The molecular suite uses the same Cartesian coordinates in both programs. It tests energies, dipoles and Mulliken charges as specified in each record. Open-shell CH and N₂⁺ can select different symmetry-related orientations or equivalent ends. The [free-orientation archive](validation-free-frame.json) preserves the original 385/390 run. For charged systems the origin matters. For closed-shell MP2 the energy correction uses canonical occupied–virtual pairs with denominator εᵢ + εⱼ − εₐ − εᵦ and direct and exchange integrals. The optional frozen orbitals are excluded from this sum. MP2 entries use the reference SCF density for one-electron properties. The dense integral storage grows as the fourth power of basis size and conventional transformation work as the fifth.

### Recovering an oscillating open-shell calculation

In automatic UHF runs with the default atomic guess and mixing controls, the solver checks for oscillation at iteration 32. The last eight energies must show both increases and decreases and span more than the larger of 10⁻⁶ Ha and 100 times the energy tolerance. With at least 80 iterations budgeted, the solver can restart once from the same guess, clear the extrapolation history and apply 24 damped updates (weight 0.55 on the previous Fock matrix) with an initial 0.5 Ha virtual shift. Direct inversion in the iterative subspace (DIIS) then resumes with fresh residuals. The physical Fock matrix still determines convergence within the original iteration budget. The validation record includes the recovery parameters. A separate retry after exhaustion also waits until damping has ended before collecting DIIS history.

### Choosing a reproducible member of a degenerate family

The original two UHF CH calculations agreed on the bond-parallel dipole and the magnitude of the perpendicular component (0.117929 and 0.139237 D). A rotation about the bond changes its x and y components. In three N₂⁺ cases (UHF with STO-3G and 6-31G, ROHF with STO-3G), exchanging the two equivalent ends exchanges the charges and reverses the dipole **about the midpoint**. For a charged molecule a dipole at the coordinate origin includes the total charge times the midpoint displacement. Negating the entire laboratory dipole would be incorrect.

In automatic open-shell mode, an isolated diatomic with s and p functions can use a spin frame. Take the first spatial moment of the alpha minus beta density about the midpoint. For identical atoms, orient the bond with its largest absolute Cartesian projection positive (last index wins a tie). If the axial spin moment is negative, invert the seed through the midpoint, including odd parity of p functions. Rotate any resolved transverse spin moment toward the projection of the least parallel Cartesian axis (first index wins a tie). Components below 10⁻⁷ bohr do not define an orientation. External point charges disable this operation.

Aether and PySCF each construct this seed from their own stationary density, rebuild the Fock matrices and converge again with no orienting field. Accept it only if the energy changes by at most 10⁻⁹ Ha and every density matrix element changes from the transported seed by at most 10⁻⁶. Recheck internal orbital stability. The six accepted seeds include the ROHF/6-31G N₂⁺ case that already agreed. The comparison uses unmodified atom order, input geometry, origin, raw dipole components (10⁻⁵ D), and Mulliken charges (10⁻⁶ e). No output fitting, sorting or charge averaging is used. This defines a repeatable broken-symmetry representative, not a physical preference for an end or a direction. Spin contamination is monitored separately.

## Nuclear motion, spectroscopy and light

- The water study compares eight NEO-HF energies against stored external results. The anharmonic H₂O and D₂O spectra solve a separate nuclear problem on a shared electronic surface. Compare with the gas data for [H₂O](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Mask=800) and [D₂O](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7789200&Mask=800).
- For H₂, HD and D₂, use the Born–Oppenheimer column in Tables 3 and 4 of [Niu et al.](https://doi.org/10.1016/j.jms.2014.03.011) with [the published curve](https://doi.org/10.1063/1.2173250). The rotational test subtracts the change in the fundamental between J = 0 and 1 for D₂ from the corresponding change for H₂. Its small residual does not measure the absolute fundamental error. See also [Dickenson et al.](https://doi.org/10.1103/PhysRevLett.110.193601).
- Gas-phase [LiH harmonic constants](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7580678&Mask=1000) and periodic LiH/LiD electronic gaps are different quantities. The solid isotope shift changes sign with mesh and remains physically unresolved. The formaldehyde excitation comparison tests a common TDA model.
- The Hubbard ring, instanton, PCET, open-system decay and avoided crossing are model tests. Inspect each record for the independent solver, analytic limit or refinement used. A detailed-balance check cannot establish an experimental rate.

## Reproducing the electronic reference at 0.735 Å

The [published H₂ hardware benchmark](https://doi.org/10.1088/2058-9565/aeb4e8) specifies neutral singlet H₂ at 0.735 Å in STO-3G. We compared against its exact diagonalization reference. The independent path constructs one- and two-electron integrals with PySCF, applies Jordan–Wigner occupation signs and diagonalizes a 16 × 16 Hamiltonian with NumPy. It verifies that the lowest eigenvector is in the two-electron sector. The second path uses the Aether one-qubit simulation of the singlet pair subspace. Subtract the proton repulsion, 0.529177210544 / 0.735 Ha, from the Aether total to obtain the electronic energy. Both round to −1.85727503 Ha. The last printed digit of the paper limits the comparison.

Each local path was timed in-process after one warmup. The raw samples, orbital ordering, matrix and optimized angle are in `records.electronic`. The direct route computes a full spectrum. The Aether route optimizes one state. The Figure 11 hardware timings include runtime effects separate from the ideal calculation. No IBM hardware was used here.

## Timing boundaries

Compare elapsed time only after matching hardware, threads, initial state, convergence tolerances, treatment of setup and timing region. The local records expose their scope. Saved surfaces exclude electronic generation. A shared duration must be counted once. In sections 5.3.1 and 6.1.1 of the [H₂ preprint](https://doi.org/10.26434/chemrxiv-2025-bnp0l), a four-qubit UCCSD simulation at 0.741 Å reports about −1.137 Ha and about six seconds on a Ryzen 9 9950X. Aether uses a symmetry-reduced calculation and checks it against local full CI. The protocols and timing regions differ. No speed ratio or quantum advantage follows.

To report a discrepancy, include the source hashes, exact input, reference URL and table, solver status, timings and the raw observable. Preserve both the old and corrected results.
