# Water isotope shifts and molecular NEO-HF

Two tests address different questions. A three-coordinate anharmonic calculation predicts the gas-phase fundamentals of H₂¹⁶O and D₂¹⁶O. The separate NEO-HF comparison tests paired quantum nuclear densities and total energies at one fixed input geometry. Neither calculation takes experimental frequencies as inputs.

Run the commands from the directory containing `bridge/` and `tools/`. On GitHub, change into `source/` first. Use a fresh output folder for each numerical environment. Use a CPU PySCF installation with NumPy and SciPy. The reference surface used PySCF 2.15.1, NumPy 2.5.5 and SciPy 1.18.1 on Linux with one numerical thread per worker.

## Three-dimensional anharmonic spectrum

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B tools/water_surface.py water/pes --workers 1
python -B tools/water_surface.py water/refined --refine water/pes --workers 1
python -B tools/water_variational.py water/refined
python -B tests/water_variational_test.py
```

On Linux, increase the worker count if memory permits. One worker runs serially. Interruptions leave complete individual points in the requested folder. A repeat with the same software and point design reuses them. The electronic calculations use 184 structures. A weighted, exchange-symmetric eighth-degree expansion in two Morse coordinates and one angle uses 160 points. The 24 held-out points test interpolation only.

The energy is frozen-core CCSD(T)/cc-pVTZ plus the difference of frozen-core DF-MP2 total energies between the larger basis and cc-pVTZ. One oxygen 1s orbital is frozen. The refined series uses common cc-pV5Z-JKFIT and cc-pV5Z-RI auxiliary bases. Both isotope calculations use the same surface. The nuclear solver uses atomic isotope masses and solves the J = 0 internal Hamiltonian on a sine grid. Transition-coordinate overlaps distinguish the two stretches from the bending overtone.

In `water/variational5.json`, compare `cc`, `q` and `five` for the TZ reference and the QZ and 5Z corrections. `composite` and `limit` extrapolate the MP2 correlation term with inverse cardinal number cubed using T/Q and Q/5, respectively. They retain the higher-basis HF contribution. Check the box, grid and polynomial degree independently. Each record contains harmonic estimates, assigned fundamentals and signed D₂O minus H₂O shifts in cm⁻¹, ordered bend, symmetric stretch, antisymmetric stretch.

Compare to the gas-phase values only after solving. [NIST H₂O](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Mask=800) · [NIST D₂O](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7789200&Mask=800). This is a Born–Oppenheimer composite approximation. Residual basis and correlation errors, core correlation, adiabatic and nonadiabatic effects require separate assessment.

## Two NEO-HF solvers

For the external comparison set `PYSCF_NEO_SOURCE` to the root of a trusted [PySCF-NEO checkout](https://github.com/theorychemyang/pyscf/tree/9e656a3125c9d3e2f6d887189a13cab092c31612). Use the same PySCF installation and shared libraries throughout each comparison. The timing environment used the fork's Python code (2.14.0) with PySCF 2.15.1 native libraries. The external calculation uses its direct intercomponent Coulomb implementation because the installed shared library lacks the fork-specific mixed-size in-core driver. The input adapter supplies the same PB4-D exponents and proton and deuteron masses to both implementations.

```sh
export PYTHONPATH="$PYSCF_NEO_SOURCE"
for run in fast1 external1 original1 original2 external2 fast2 external3 fast3 original3
do
  python -B tools/water_neo_compare.py "${run%?}" water/matched "$run" 6-31g cc-pvdz cc-pvtz def2-tzvp
done
python -B tools/water_neo_compare.py fast water final cc-pvqz cc-pv5z
```

`fast` uses projected Pulay mixing of nuclear Hamiltonians and reuses available electronic repulsion integrals. The mixer regularizes excessive affine weights, diagonalizes each predicted field and falls back to damped updates if the residual grows. `original` uses the damped iteration. In molecular NEO-HF jobs the corresponding `nuclearMixer` settings are `projected` (default) and `damped`. Use `external` for the independent NEO iteration. Oxygen is clamped at the origin and both light nuclei are quantized at basis centers (0, ±0.757, 0.586) Å. PB4-D exponents for D scale with the square root of the deuteron to proton mass ratio.

The runs use one CPU thread and a 3072 MB memory setting. A process warms up on STO-3G, then times input construction, the solve and nuclear moments. Exclude interpreter startup and report medians of three elapsed times. Both use energy and gradient settings of 10⁻¹¹ and 10⁻⁷. The external coupled solver and Aether's nested electronic and nuclear solvers use different stopping tests. Aether also requires the outer energy change below 10⁻⁹ Ha and the nuclear residual below 10⁻⁷. Set `WATER_EXTERNAL_GRAD=1e-8` to tighten the external check. Compare energies, centroids and principal widths before interpreting timings. These solvers share underlying PySCF libraries.

The directional nuclear width is the square root of the covariance projected onto the unit vector from oxygen to the nuclear centroid. Inspect the individual widths and their D minus H difference across the basis series. This comparison tests the chosen PB4-D nuclear basis and mean-field model only.
