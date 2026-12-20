# Crystal phonon dispersion and harmonic isotope effects

Run from the Aether directory with NumPy and SciPy installed.

```text
python -I -B -X utf8 tools/phonon.py examples/phonon.json
python -I -B -X utf8 tools/phonon.py examples/phonon.json --csv > bands.csv
```

The Python entry point `analyze(spec)` takes the same JSON-compatible dictionary. Without a file argument, the CLI reads stdin. The example is an idealized alternating-mass chain for checking the calculation. Its springs and rounded masses do not describe the measured spectrum of LiF.

## Prepare a calculation

1. Generate force constants with the [periodic frozen-phonon workflow](vibronic.md) and pass its complete result JSON directly to `tools/phonon.py`. Alternatively supply force constants from an independent converged finite-displacement or perturbation calculation. Keep the same primitive cell, atom order, units and translation convention throughout.
2. Enter the three direct lattice vectors as **rows** in `latticeA` (Å), atom labels in `atoms`, fractional positions in `fractional` and positive atomic masses in `massesU` (u). Labels are descriptive. No mass table overrides your choices.
3. Enter each item of `forceConstants` as `[i, j, [n1,n2,n3], block]`. Atom indices start at one. Each 3×3 real block is the second derivative of total energy with respect to the Cartesian displacements of atom i in cell 0 and atom j in translated cell n, in eV/Å². This is the **negative** force derivative. Include both (i, j, n) and (j, i, −n) with transposed blocks. Missing interactions are zero. Duplicate keys are rejected.
4. Either include every on-site (i, i, 0) block or omit them all and set `completeOnsite` to true to construct them by the translational sum rule. Check the returned maximum residual. A reciprocal-block or sum-rule error above 10⁻⁸ of the largest block component stops the run. The completion option cannot repair an incomplete set of interactions.
5. Give a single q point as `"path":[[0,0,0]]` or a connected path of fractional reciprocal vertices and the number of equal `intervals` per segment. The reciprocal lattice includes 2π. Supply a complete optional `isotopeMassesU` vector in the same atom order to compare two periodically repeated mass patterns. Use separate calculations for disconnected segments. Force constants generated with a finite supercell give exact Fourier reconstruction only at commensurate q points. Check convergence in all three repeat counts before interpolating a path.

## Results

The tool Fourier-transforms each block with phase exp[2πi q·(n + τⱼ − τᵢ)], divides by √(mᵢmⱼ), and diagonalizes the Hermitian matrix at every q. The phase convention and units follow the [Phonopy formulation](https://phonopy.github.io/phonopy/formulation.html). Frequencies are signed square roots of the eigenvalues, scaled to THz. A negative entry indicates an imaginary mode. Eigenvalues below 10⁻¹² of the local maximum magnitude are treated as zero.

Plot `frequencyTHz` against `distanceInvA` by sorted index. JSON also includes wavenumbers in cm⁻¹. Sorted lines can exchange mode character at crossings. The isotope frequencies are separately sorted. For a fixed q, the tool maximizes summed squared overlaps of mass-weighted eigenvectors across the two calculations. `matchedIndex` uses one-based indices. `shiftTHz` is substituted minus original. Values are omitted for overlaps below 0.75 or frequency neighbors within 10⁻⁵ THz in either spectrum. These thresholds flag assignment ambiguity. They do not measure theoretical error.

The model holds force constants fixed. It omits anharmonicity, structural relaxation from isotope substitution, disorder scattering and nonanalytic long-range corrections near Γ in polar crystals. A path is insufficient to certify stability over the full Brillouin zone or obtain thermodynamic observables.

## Check the result

Run `python -I -B tests/phonon_test.py`. The alternating chain gives three zero acoustic frequencies at Γ. Its highest optical frequency shifts from 9.775222 to 10.353409 THz when the first mass changes from 7 to 6 u. Tests also cover all 33 q points against the analytical dispersion, uniform mass doubling, complex time-reversal symmetry, unstable springs and malformed force constants.
