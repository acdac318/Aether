# Fit a short-range potential and relax a structure

The local `mlpSearch` task fits a species-pair radial model to labeled geometries and runs constrained, reproducible multi-start relaxation. It needs NumPy and SciPy. The [example](../source/examples/mlp-search.json) uses synthetic dimer data and arbitrary Ar labels. Its energies do not describe actual argon.

```powershell
Get-Content examples/mlp-search.json -Raw | python -I -B -X utf8 bridge/mlp_search.py > relaxed.json
python -I -B -X utf8 tests/mlp_search_test.py
```

## Input

- Provide separate `training` and `validation` arrays. Each record contains `atoms` with `el,x,y,z` in Å, a total `energyEV`, and `forcesEVPerA` with one Cartesian force row per atom. Remove isolated-atom reference energies consistently. Use the same electronic method and units throughout. For a periodic structure supply three orthorhombic lengths in `boxA`. Every final length must exceed twice `cutoffA`.
- `structure` uses the same geometry fields without labels. Optional `repeat` gives three integer repetition counts within the supplied memory budget. The ordered list is cell-major with z cells varying fastest. `fixedAtoms` lists one-based indices after expansion. `fixedAxes` contains [index, "x" | "y" | "z"] pairs. Positions in the output remain unwrapped during minimization.
- `features` equally spaced radial Gaussians of width `widthA` multiply a cosine switching function at `cutoffA`. Each unordered species pair has separate coefficients. Ridge regression minimizes per-atom energy errors and Cartesian force errors scaled by `forceWeightA` with a coefficient penalty `ridge`. The output gives zero-based pair indices into the sorted `species` array.
- The search stops before relaxation if held-out per-atom energy or force-component RMSE exceeds `energyToleranceEVPerAtom` or `forceToleranceEVPerA`. Identical ordered training and validation geometries are rejected. Related frames can leak information. Hold out entire trajectories or compositions when appropriate. See the [practical MLIP guide](https://ceder.berkeley.edu/publications/2025_Ryan_MLP-guide.pdf) for additional validation considerations.
- The model checks each interacting distance against the training range for its pair and rejects trials farther than `maxGapA` from the closest sample. Images use a periodic minimum-image neighbor tree with at most 300,000 interacting pairs. There is no density or coordination uncertainty model. The guard cannot detect a change of environment at known distances.
- Start 1 uses the supplied structure. Other `starts` apply independent seeded uniform displacements in ±`jitterA` to free coordinates. Each walk uses projected steepest descent and an Armijo backtracking check. `maxSteps` and `stopForceEVPerA` control termination. Converged candidates rank first by energy. Check `converged` before using a returned geometry.

## Measured example

The 61 synthetic dimer labels use 0.3(z²−2z) eV with z=exp[−1.6(r−2.8)] and a cubic switch from 3.1 to 3.6 Å. Twelve interleaved validation points gave energy RMSE 0.000248 eV/atom and force RMSE 0.00606 eV/Å. A perturbed 7³ conventional FCC cell contained 1,372 atoms and 8,232 pairs. All three starts met 0.005 eV/Å in 3, 12 and 14 steps. A local one-thread run took 1.19 seconds inside the solver, including fitting.

These tests exercise periodic images, force derivatives, constraints, validation failures and a large pair list. They do not establish electronic-structure accuracy, global optimality or transfer from dimers to a crystal. Long-range electrostatics, angular bonding, charge transfer, spin and cell optimization are outside this model.

## Repeat-aware relaxation

The periodic pair search uses a Verlet list and checks maximum displacement since the last rebuild. Set `foldRepeats: true` explicitly for an exactly repeated motif with `starts: 1` and no fixed coordinates. The smaller calculation retains enough copies for the cutoff. The energy and expanded coordinates describe the requested supercell. Set `compact: true` to keep the smaller representation instead. Disable folding and test perturbed starts for defects, local disorder or possible symmetry breaking.

`python tests/mlp_scale.py --large` uses a 30³ repeat of a four-atom Ar motif with a displacement inside every motif, and synthetic training labels. In a one-thread paired comparison including training, nine iterations and full coordinate output for 108,000 atoms, average elapsed time decreased from 25.376 s to 0.1882 s. The largest position difference was 1.42 × 10⁻¹⁴ Å and the energy difference per atom 3.37 × 10⁻¹⁴ eV. The stopping threshold was 10⁻⁵ eV/Å. The result relies on exact translation symmetry. A separate 10-million-site check produced compact output only. No general first-principles or disordered-material speedup follows from this test.
