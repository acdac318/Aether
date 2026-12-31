# Frozen phonons and temperature-dependent crystal gaps

Use this CPU workflow to ask how a phonon changes sampled Kohn–Sham band edges, how the quadratic response varies with temperature and how isotope substitution changes the harmonic result. The driver also generates force constants from first-principles periodic gradients. It requires PySCF with periodic gradients, NumPy and SciPy.

The SCF and analytic gradient for each displacement share [fixed-cell AO evaluations](bands.md#fixed-cell-orbital-reuse). All positive and negative displacements are still evaluated. Neither density nor forces from one displaced geometry are returned as the result for another. The existing ground-state initial guess and uniform-mass displacement reuse are unchanged.

## Run two local examples

Start in the Kit's Aether folder. Set `python` to an interpreter containing PySCF. Windows Complete includes one at `runtime/python/python.exe`. PowerShell 7 accepts these commands.

```powershell
Get-Content examples/vibronic.json -Raw | python -I -B -X utf8 bridge/vibronic.py > result.json
python -I -B -X utf8 tools/phonon.py result.json --csv > gamma.csv
Get-Content examples/vibronic-chain.json -Raw | python -I -B -X utf8 bridge/vibronic.py > chain.json
python -I -B -X utf8 tools/phonon.py chain.json --csv > chain.csv
```

For shells with standard input redirection use `python -I -B -X utf8 bridge/vibronic.py < examples/vibronic.json > result.json`. Python callers can use `calculate(job)` with a dictionary. The command returns a nonzero exit code and an error object if an SCF fails. A successful force calculation can still yield a withheld gap correction. Inspect `withheld`, `isotope.withheld`, `warnings` and `diagnostics`.

The first example uses a periodic H₂ array in a 3.25 Å cube. The H–H distance of 0.98092008 Å was selected by finding a root of the axial gradient for that fixed cell with the example's numerical settings. Its large electronic gap and soft transverse vibrations make it useful for finding unit, normalization and sign errors. The second example uses one H per primitive cell doubled along x. Its zone-boundary instability exercises the refusal to assign harmonic thermal amplitudes to imaginary modes. Both are regression fixtures.

## Build a study

1. Optimize the cell and internal coordinates with a consistent model. Use Cartesian atom positions and three direct lattice rows in Å. In `bands`, use the [periodic electronic settings](bands.md) with `path: []`, `pdos: false`, FFT integration, LDA with GTH-PADE or PBE with GTH-PBE. Available bases are GTH-SZV and GTH-DZVP. Electronic SCF tolerance is 10⁻¹⁰ Ha. This route uses neutral, even-electron, spin-restricted cells with virtual orbitals. Use a gapped spectrum for corrections.
2. Choose the integer diagonal `repeat` vector. The electronic `bands.mesh` is applied **after** expansion. A doubled lattice vector halves reciprocal-space extent in the same direction. Keep electronic sampling comparable across supercell sizes. Use `[1,1,1]` only for Γ phonons. Use separate studies to refine both the electronic k mesh and phonon q sampling.
3. Enter one `massesU` value per primitive site in u. The optional `isotopeMassesU` replaces this array and repeats the same isotope pattern across the supercell. The electronic surface and force constants are shared. Uniform mass scaling reuses Cartesian displacements.
4. Choose `stepA` from 0.001 to 0.04 Å. It sets the Cartesian force difference step and the maximum displacement of a single atom in each normal-mode sample. Repeat with a smaller and a larger step. Optional `fftMesh` fixes the three odd FFT grid sizes (15–255). Omit it for PySCF's estimate. Refine the FFT grid to control errors from translating atoms relative to real-space quadrature.
5. Supply increasing `temperaturesK` from 0 to 5000 K, up to 128 entries. Zero-point shifts are calculated even when the temperature list starts above zero. Set `forceConstantsOnly` to true to skip the second set of displacements.

A supercell must have 2–32 atoms, at most 240 AOs and at most 192 atom × k pairs. The smallest supercell lattice singular value must reach 1.5 Å. Each repeat count is 1–8. Force constants cost 1 + 6N SCFs for N primitive sites. Gap response uses up to 2(3M−3) extra solves per mass set for M supercell sites. The driver caps requests at 16 threads and 16,384 MB. The memory setting guides PySCF and array checks, with no operating-system enforcement. The top-level `maxSeconds` is the overall budget, default 1800, maximum 7200. The nested `bands.maxSeconds` is per displacement. Checks occur at SCF callbacks and calculation boundaries. A long integral or gradient operation can overshoot the requested interval.

## Inspect the force constants

The analytic KRKS gradients at ±step for each primitive coordinate give the central-difference energy Hessian in eV/Å². Translation permutations reconstruct equivalent supercell rows. A symmetric projection removes violations of the acoustic sum rule. `diagnostics` reports raw asymmetry, the row-sum residual before and after projection, and the fractional Frobenius correction. Inspect these before interpreting a low frequency.

The [phonon tool](phonon.md) reads either the complete result or `phononInput`. This object carries primitive indices, cell translations, signed force-constant blocks and exactly the q grid commensurate with the supercell. At even half-box offsets the export splits the block equally across equivalent image choices. This reproduces the discrete Fourier transform on the sampled grid. Interpolation between samples depends on the finite real-space range and choice of images. A single cell gives only Γ. The default q order enumerates grid points, so specify an appropriate path separately for a publication figure.

The normal-coordinate eigenvectors are obtained after removing the three rigid translations in the mass metric. `modes` contains 3M−3 real supercell modes. Finite q pairs can appear as standing waves and degenerate subspaces can rotate. Compare the sum within degenerate mode groups. The signed frequencies are in THz. Negative values denote imaginary modes.

## Read the electronic response

For a mass-weighted coordinate Q in Å√u, a Cartesian displacement is Q times the reported `direction`. With angular frequency ω, the harmonic variance in Å² u is

```text
s²(T) = ħ / (2ω) · coth[ħω/(2 kB T)] · 10²⁰ / (1 u in kg)
δEg(T) = ½ Σν gapCurvature(ν) · s²ν(T)
```

The zero-temperature factor coth equals one. Supercell mode normalization includes the full supercell mass, so the sum needs no second division by the number of copies. `gapSlope` and `gapCurvature` are the first and second central derivatives in eV per Q and eV per Q². `gapCouplingMeV` is the signed slope scaled by the zero-temperature standard deviation. Reversing the mode changes this sign and preserves the quadratic response. A zero slope can coexist with a large zero-point shift.

For each k point the code computes overlaps between reference and displaced complete finite-basis MO spaces, obtains the closest unitary by polar decomposition, and rotates the displaced eigenvalue matrices into the reference frame. The first central difference scaled by s(0) is reported in `gRealMeV` and `gImagMeV` with shape [k point, 2, 2]. The two bands straddle nominal filling at each k. Indirect edge indices in `edgeIndices` identify the zero-based sampled VBM and CBM points respectively. Cross-cell overlap and finite basis affect the matrix. It is an adiabatic estimate in the folded band representation. Fully resolved primitive k→k+q scattering rates, phonon lifetimes and nonadiabatic self-energies are outside this model.

The `curve` reports gaps in eV and shifts from the clamped value in meV. `isotopeShift` gives the second mass set minus the first in meV at each temperature. This calculation holds the structure fixed and omits thermal expansion, anharmonicity, long-range nonanalytic corrections and changes to the potential from quantum nuclei.

## When to withhold a result

A correction is withheld for a requested force-only study, unresolved force residuals above 0.05 eV/Å, projection changes above 3%, nontranslational frequencies at or below 0.1 THz, metallic or degenerate reference edges within 0.1 meV, a change in the edge k-point sets within the 0.01 meV tie window, singular values below 0.8 between orbital spaces, or nonpositive extrapolated gaps on the temperature list. These checks are screening thresholds and cannot guarantee state continuity. Check for nearby crossings and repeat the study at independent grids and displacements.

## Validation

On Windows CPU with PySCF 2.15.1, the H₂ array used 19 SCFs and about 105 seconds on two threads. The static sampled gap was 14.895201 eV and the maximum force 3.36 × 10⁻⁵ eV/Å. Frequencies were 14.41344, 14.41344 and 78.39397 THz. The 0.01 Å step gave −1156.526 meV at 0 K and −1455.586 meV at 300 K. Halving the displacement to 0.005 Å gave −1157.427 meV at 0 K, a change of 0.901 meV. The largest single-mode zero-point RMS amplitude was 0.132 Å, far beyond either finite-difference step. A converged derivative alone cannot validate a quadratic extrapolation that far. Do not use this coarse Γ calculation as a quantitative material prediction.

The H chain used seven SCFs in 45 seconds. All three Γ acoustic modes returned zero. At q=(½,0,0), the signed frequencies exported through the phonon tool were −46.805, 30.470 and 30.470 THz. The Γ supercell eigenvalues reproduced the corresponding zone-boundary frequencies. The negative value flags an instability in this model.

Run `python -I -B -X utf8 tests/vibronic_test.py` for six numerical checks covering commensurate folding, projection, orbital gauge, mass scaling, thermal limits, exact derivative recovery, band switches and input checks. Set `AETHER_VIBRONIC_SMOKE=1` to also run both periodic calculations. Run `tests/phonon_test.py` for the independent Fourier-transform tests.

### Further reading

- [Phonopy harmonic formulation and thermal displacements](https://phonopy.github.io/phonopy/formulation.html)
- [Quantum Vibronic Effects on the Electronic Properties of Molecular Crystals](https://pmc.ncbi.nlm.nih.gov/articles/PMC10339675/) covers the frozen-phonon approximation, including the difficulties caused by band crossings.
- [PySCF density fitting for crystals](https://pyscf.org/user/pbc/df.html)
- [ABINIT electron–phonon renormalization tutorial](https://docs.abinit.org/tutorial/eph4zpr/) describes a more extensive self-energy approach.
