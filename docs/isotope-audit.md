# Comparing H and D in molecules

The local Python API `aether.isotope_density` runs the same NEO job for H and D. Site and anchor indices start at one. A setting of `anchor=1` measures the spread along the vector from the first classical nucleus to each nuclear centroid. The original input is never mutated.

```python
from aether import isotope_density

water = dict(kind="NEO-HF", basis="sto-3g", nuclearBasis="PB4-D",
    atoms=[dict(el="O",x=0,y=0,z=0),dict(el="H",x=0,y=.757,z=.586),
           dict(el="H",x=0,y=-.757,z=.586)],
    nuclei=[dict(atom=i,isotope="H") for i in (2,3)], cores=1, memoryMB=1024)
result = isotope_density(water, anchor=1, target_a=.0001, levels=[
    {"basis":"6-31g"},
    {"nuclearBasis":{"s":[1.957,8.734,16.010,31.997,55.0],
                     "p":[9.438,13.795,24.028,42.0],"d":[10.524,19.016,35.0]}}])
print(result["pairs"][-1]["DminusH"])
print(result["sensitivity"])
```

* Use `neoOptimize=True` for separate stationary point searches. A stationary point needs a further curvature check. `centroidDistanceA` is the distance from an anchor to the mean nuclear position. It differs from the expectation of the interatomic distance.
* Each `sites` record contains the centroid, Cartesian covariance, and three descending standard deviations in Å. The corresponding unit vectors are the rows of `principalAxes.directionsXYZ`. Signs are conventional. Nearly equal widths leave directions in that subspace indeterminate. The field `bondSigmaA` is the square root of the covariance projected along the bond.
* Every density is integrated again with a four-node Gauss–Hermite rule per axis for every pair of spherical s/p/d Gaussians. This tests the AO moments using the exported coefficients. It cannot validate a physical model.
* The same exponent recipe is used with the existing square-root nuclear mass scaling. Specify `epc="none"` or explicitly request experimental `mass-epc17-2` for paired NEO-DFT. No parameters are fitted here. To test explicit correlation, use `kind="NEO-CASCI",activeElectrons=2,activeOrbitals=2,roots=1` and expand the active space in separate studies. MP2 and coupled-cluster energy calculations currently return reference HF nuclear densities.
* Each level changes one basis. The latest changes in H, D and D−H must all meet the threshold across all sites for both axes before the scan stops early. This is a sensitivity diagnostic along the specified path. Check cross effects, other model choices and physical convergence separately. Accepted fields are `rmsA`, `bondSigmaA` and `centroidDistanceA`.

## Reproduce the local checks

Run from the project root with NumPy, SciPy and PySCF. Set OMP_NUM_THREADS, MKL_NUM_THREADS and OPENBLAS_NUM_THREADS to 1 for replication. The explicit PySCF worker test assigns two cores.

```text
python -I -B tests/isotope_audit_test.py
python -I -B tools/verify_isotopes.py
python -I -B tools/check_isotope_ci.py
```

Results are in `work/isotope-validation`. The four electronic and nuclear test settings use water at y = ±0.757 Å and z = 0.586 Å relative to O, and linear F–H–F⁻ with a 2.28 Å F–F distance. Both water hydrogen sites are quantum mechanical. There is one quantum site in bifluoride.

### Same-model numerical checks

The separate reference implementation starts with the same NEO-HF orbitals. It uses ghost atoms for quantum sites, PySCF CASCI core reduction, Cholesky nuclear orbitals, an explicit opposite-spin product matrix, and a sparse eigenvalue solver. For the four CAS(2,2)/STO-3G/PB4-D ground states the largest energy difference was 5.69 × 10⁻¹⁴ Ha and the largest nuclear density matrix element difference was 2.67 × 10⁻¹⁰. Both implementations share the integrals and reference orbitals. Independent validation with another NEO package is still needed.

For fixed structures, changing the electronic basis from cc-pVDZ to def2-TZVP changed the predicted D−H bond width by 0.000162 Å in water and 0.000251 Å in bifluoride. Both exceed the requested 0.0001 Å. The final extra nuclear s function changed the shifts by less than 0.000002 Å. In separate NEO-HF/6-31G/PB4-D optimizations, the centroid distances changed by −0.00578 and −0.00456 Å respectively. These are model outputs.

### Independent experimental observable

`harmonic_series` takes a converged restricted clamped-nuclei solution at a stationary geometry. It reuses one analytic Hessian for all mass sets and checks mass-weighted vibrational projection against PySCF. One common electronic minimum is assumed, so this test does not measure NEO geometry shifts. The example uses B3LYP, quadrature level 3, unscaled harmonic frequencies, and the gas-phase fundamentals from NIST [H₂O](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Mask=800) and [D₂O](https://webbook.nist.gov/cgi/cbook.cgi?ID=C7789200&Mask=800). The D−H shifts for the bend, symmetric and antisymmetric stretches in cm⁻¹ were −433.08, −1057.88 and −1039.08 with def2-TZVP. Measured shifts were −416.26, −985.19 and −967.74. Anharmonicity and electronic structure errors remain. Experimental frequencies enter only after the calculation.

### Performance checks

Windows x64, PySCF 2.15.1, one thread. The gradient test alternates full, symmetry, symmetry, full at identical tolerances. The time includes the reference SCF and every displaced solve. Two wall times per mode provide a short diagnostic, not a throughput guarantee.

| NEO-MP2 gradient | Energy calls | Mean full time (s) | Mean reduced time (s) |
|---|---:|---:|---:|
| H₂O | 19 → 7 | 4.954 | 2.103 |
| D₂O | 19 → 7 | 4.421 | 1.737 |
| FHF⁻ | 19 → 3 | 4.355 | 0.817 |
| FDF⁻ | 19 → 3 | 3.978 | 0.809 |

The largest Cartesian change was below 7.11 × 10⁻¹¹ Ha/bohr. The four-bead PBE/STO-3G water smoke test used two total cores, identical initial data and cold-start checks. Mean wall time was 5.82 s with one worker and 5.31 s with two. The maximum running energy difference was below 3.5 × 10⁻¹⁰ meV/atom. This short trajectory tests execution only. It is too short to estimate a thermodynamic property.
