# Isotope-dependent screened exchange at X in cubic lithium hydride

Use the experimental Python solver to ask how much the predicted LiD minus LiH direct-gap difference changes when the two crystals screen the exchange interaction differently. The code only takes a structure, basis, numerical controls and a switch for microscopic fields. No experimental magnitude, fitted gap or measured dielectric constant enters a calculation.

## Running the calculation

From the repository root with Python, PySCF, NumPy and SciPy:

```python
from runpy import run_path

solve = run_path("source/bridge/lih_screened.py")["calculate"]
at_common_volume = solve(mesh=8, basis="gth-tzvp", fft_grid=48,
                         lattice=4.08, memory_mib=3000, local_fields=True)
print(at_common_volume["differencesMeV"])

h = solve(mesh=8, basis="gth-tzvp", lattice=4.062)["states"]["H"]
d = solve(mesh=8, basis="gth-tzvp", lattice=4.046)["states"]["D"]
for key in ("pbeGapEV", "diagonalPBE0EV", "initialScreenedEV", "gapEV"):
    print(key, h[key], d[key], 1000 * (d[key]-h[key]))
```

The last pair uses **calculated** 0 K lattice lengths of ⁷LiH and ⁷LiD from [Table VI of Phys. Rev. B 80, 165109](https://www.homepages.ucl.ac.uk/~ucfbdxa/pubblicazioni/prb09_2.pdf#page=5). Each call solves both isotopes at one fixed length. Keep H at the first length and D at the second to include the structural isotope effect. The two lattices come from independent theory and are not optimized by this routine. Use the companion function `isotope_pair(lattice_h, lattice_d, **settings)` for both counterfactual paths. It changes the mass first in one path and the lattice first in the other, reporting their common net shift and the difference between the two fixed-lattice mass effects. A common lattice takes one solve.

## Equations and controls

Use the Aether [cubic solver](../source/bridge/gap_response.py) for restricted PBE with local Li-q3 and H-q1 GTH-PBE potentials. The electronic density and the localized radial H or D orbital are optimized together. Lithium stays fixed. The calculation requires an even Γ-centred mesh that samples the three X points. Refuse a sampled band edge away from X. Evaluate the valence and conduction expectations of exact Fock exchange with Ewald treatment of the zero-momentum term. The averaged X star and the irreducible k mesh have a full-mesh check through `full_star=True`. The check recomputes the exchange and response over all momenta, keeping the same symmetry-adapted PBE solution.

In atomic units define

```text
C = <c|Σx - vx(PBE)|c> - <v|Σx - vx(PBE)|v>
g(α) = g(PBE) + α C
d = εc,k - εv,k
ε(s) = 1 + 16π/(3Ω) Σkvc wk |<c,k|p|v,k>|² / (d² (d+s))
```

Here Ω is primitive-cell volume. The momentum matrix elements give length-gauge dipoles for the local Hamiltonian in the basis limit. The three-axis trace includes spin and both excitation directions. The static independent-particle calculation retains all available virtual bands. It freezes the dipoles during a rigid displacement of the virtual spectrum. There are three post-SCF choices, all using the same PBE solution.

- `diagonalPBE0EV` uses α = 1/4.
- `initialScreenedEV` uses α = 1/ε(0).
- `gapEV` uses the root of α ε(α C) = 1 with α in [0,1].

This is a diagonal, orbital-frozen approximation inspired by [dielectric-dependent hybrid theory](https://doi.org/10.1103/PhysRevB.89.195112). The calculation does not relax hybrid orbitals. Do not combine its exchange increment with a GLLB discontinuity.

For `local_fields=True`, the code augments the optical dipole column by static [microscopic dielectric](https://doi.org/10.1103/PhysRev.129.62) matrix elements. Group reciprocal lattice vectors by signed permutations, with one vector field per distinct nonzero absolute component in each star. Use the component sign, normalize each Cartesian column to unit norm and divide by |G|. Project the Fourier coefficients of each occupied to virtual transition density onto these columns. For the weighted transition matrix T that also contains the optical dipole, form

```text
E(s) = I + 16π/(3Ω) T† diag[1/(d+s)] T
εM(s) = E00 - E0b Ebb⁻¹ Eb0
```

The body indices b span the retained fields. The head alone recovers the original result. The code repeats the root calculation with shells through |G|²/(2π/a)² = 0, 4, 8, 12, 16 and 24. The last value is `lfGapEV`.

The nuclear density is held fixed during the electronic response. Vary k mesh, electronic basis, FFT grid and dielectric basis. This static electronic estimate omits an exciton calculation, full vibrational band renormalization and explicit dynamical screening. Record both gaps alongside their difference. Agreement of a difference can mask a common offset.

## Preserving oscillator strengths

Keeping a dipole matrix element fixed while shifting its transition from d to d+s changes the spectral weight. An alternative retains the oscillator strength of each transition in the computed basis. It scales the squared dipole by d/(d+s), as in the [supplementary material on optical absorption, p. 11](https://arxiv.org/pdf/1510.06352#page=11). This is a modification of the screening model. All shifts s come from the current exchange response, with no measured value as input.

```text
εf(s) = 1 + 16π/(3Ω) Σkvc wk |<c,k|p|v,k>|² / [d (d+s)²]
s = α C,    α εf(α C) = 1
```

The microscopic variant preserves the complete rank-one weight matrix of each transition. It replaces 1/(d+s) by d/(d+s)² in the matrix E(s) above, then takes the same Schur complement. The relation conserves the finite-space strength. Missing bands and momentum sampling errors are not repaired by renormalizing to four electrons. The retained effective electron count is reported for this reason.

For the macroscopic head, the derivative of α εf(α C) is bounded below by 1 − [εf(0) − 1]/27. This follows from the minimum of (1 − z)/(1 + z)³ at z = 2 for z = α C/d ≥ 0. Consequently, when εf(0) < 28 the physical root is unique. All TZVP head calculations in the table below satisfy this test. A coarse mesh can violate the sufficient condition, so it is important to test the root and absolute gaps as the mesh increases.

```python
from runpy import run_path
api = run_path("source/bridge/lih_screened.py")
pair = api["isotope_pair"](4.062, 4.046, mesh=8, basis="gth-tzvp",
                           oscillator=True, local_fields=True)
print(pair["componentsMeV"]["oscillatorGapEV"])
print(pair["componentsMeV"]["oscillatorLocalFieldGapEV"])
for length, iso in [("atHydrideLength", "H"), ("atDeuterideLength", "D")]:
    state = pair[length]["states"][iso]
    print(iso, state["oscillatorGapEV"], state["oscillator"]["0"])
```

For a single required isotope, `calculate(isotope="H", oscillator=True, ...)` solves only the clamped seed and H state and evaluates exchange and response only for H. Omitting `isotope` gives the original three-state workflow. Use `isotope="clamped"` only as a control. The `gapEV` key retains its original meaning. The alternative is returned under `oscillatorGapEV` (macroscopic head) and `oscillatorLocalFieldGapEV` (when requested).

The specialist Python call accepts even meshes above 14 subject to the k-point index range, memory and time budgets. The general-purpose `gapResponse` schema retains its original range.
