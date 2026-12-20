# Reducing MP2 evaluations for symmetry-related displacements

Run the commands below from the `source/` directory of the research source archive.

The optional `reuseSymmetryPoints` setting computes a representative displaced geometry once and verifies that the same electronic state maps to an equivalent geometry. For tetrahedral methane, the full Cartesian Hessian required seven MP2 calculations instead of 61. The older symmetry path already reduced the number of relaxed gradients to seven.

## Run a calculation

Use the ordinary `mp2Derivatives` job. This example calculates the complete unweighted Hessian of methane at a fixed geometry. Coordinates are in Å. The input describes an isolated closed-shell singlet.

```python
import aether as ae

atoms = [dict(el="C", x=0, y=0, z=0)]
atoms += [dict(el="H", x=.63*s, y=.63*t, z=.63*s*t)
          for s in (-1, 1) for t in (-1, 1)]
job = dict(kind="mp2Derivatives", molecule=dict(atoms=atoms, basis="sto-3g"),
           threads=1, cartesianSymmetry=True, reuseSymmetryPoints=True)
result = ae.crystal_study(job)
print(result["work"]["mp2Evaluations"], result["work"]["symmetryPoints"])
print(result["converged"], result["convergence"])
```

The default keeps point reuse off. Enabling it implies `cartesianSymmetry=true` and requires `reuseDensity=true`. To check each displaced energy independently, disable point reuse and retain Cartesian symmetry. To run independent gradients as well, disable both symmetry settings. Use separate Python processes for concurrent jobs because the underlying gradient driver temporarily replaces the orbital response solver.

## Conditions for reuse

1. The original filter requires an exact mapping of the centered coordinates by a signed permutation of x, y and z. It compares binary rational coordinates without rounding the geometry, matches nuclear charges and basis contractions, then checks the central overlap, density and gradient. Actual floating-point increments must map exactly between displaced structures. Each step size has its own cache.
2. The representative receives a full RHF and MP2 solve with the usual relaxed gradient. For an equivalent target, rotate and permute the orbitals, then check orthonormality in the newly computed target overlap matrix. Rebuild the target Coulomb and exchange potentials to evaluate the RHF energy and orbital gradient at the mapped density.
3. Compare the updated occupied projectors after one fresh Fock build on each side in the corresponding molecular orbital bases. This compares subspaces, so orbital phases or rotations within a degenerate occupied space have no effect. The projector and gap differences must each be at most `min(1e-9, 0.001 * stepBohr * toleranceHaBohr2)` in atomic units. Both updated gaps must exceed 10⁻⁸ Ha. Maximum orthogonality error, RHF energy difference and orbital gradient norm must be at most 10⁻¹⁰, 10⁻¹² Ha and 10⁻⁸ respectively.
4. A passing image uses the representative MP2 energy and its rotated, reordered analytic gradient. If the check fails, the target gets its own RHF, MP2 and gradient calculation. The `symmetryPoints` counters report checked, reused and fallback images and maximum discrepancies for accepted images. The `cartesianSymmetry.images` list identifies the source, target, rotation and permutation.

The physical assumption is a symmetry-related continuation of the same stable RHF solution. These checks do not prove global stability. For near-degenerate or symmetry-broken references, repeat with symmetry settings disabled. Energy differences used for diagonal verification share the same representative for equivalent images. This reduces the number of independent checks.

## Matched measurement

The methane input above uses STO-3G and 15 coordinates, each at ±0.01 and ±0.005 bohr. Both paths use the same self-consistency and response tolerances, seed density and Richardson extrapolation. Each elapsed time covers the complete `calculate` call from geometry setup through final Hessian checks, with Python and the solver modules loaded. The reference was the previous research source at `9dbc17c561e10800f65b5dbd4a827dfd099e3a97` with `cartesianSymmetry=true`. Windows, PySCF 2.15.1, one numerical thread. The two paths alternated order on three runs each.

| Quantity | Gradient reuse | Point reuse |
|---|---:|---:|
| MP2 energy evaluations | 61 | 7 |
| Relaxed gradients | 7 | 7 |
| RHF iterations | 450 | 50 |
| Time in seconds, runs 1 / 2 / 3 | 9.789 / 4.995 / 8.271 | 1.581 / 2.006 / 5.795 |
| Median time in seconds | 8.271 | 2.006 |

The median ratio was 4.12× on this shared machine. All 54 equivalent targets passed. The largest mapped RHF energy difference was 5.69 × 10⁻¹⁴ Ha. The central MP2 energy (−39.78332718049221 Ha), central gradient and all 225 returned Hessian elements agreed exactly in these runs. The separate energy-difference check on the Hessian diagonal changed by up to 5.45 × 10⁻⁹ Ha/bohr². Both runs passed the 10⁻⁴ Ha/bohr² numerical checks.

A second test used H₂O with O at the origin and H at (±0.76, 0, 0.59) Å. The full nine-coordinate job evaluated 19 MP2 energies with 18 accepted images. These small symmetric systems check numerical equivalence. Less symmetric structures can offer little or no reuse, and these tests establish no basis-set or spectroscopic accuracy.

## Repeat

From the folder containing `bridge` and `tests`, run the test suite or the optional three-pair methane timing. The timing command uses the two modes of the current code.

```sh
python -IB tests/mp2_symmetry_points_test.py
python -IB tests/mp2_symmetry_points_test.py --benchmark
```
