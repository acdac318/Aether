# Material response analysis

Each section in [the example](../source/examples/material-response.json) is an independent, synthetic exercise. Set `task` to one of the four section names. Only that section is evaluated. Supply the actual stress calculations, trajectory, phonon data or coupling spectrum for a real material. This module does not derive them from a structure.

~~~python
from bridge.material_response import calculate
from pathlib import Path
import json

job = json.loads(Path("examples/material-response.json").read_text())
for name in ["elastic", "ionic", "thermal", "superconducting"]:
    result = calculate(dict(job, task=name))
    print(name, result["summary"], result["details"])
~~~

## Elastic stiffness

Use at least seven independent `samples` and include positive and negative strains. Use the same Cartesian axes for all stress tensors. Each dimensionless `strain` contains [εxx, εyy, εzz, 2εyz, 2εxz, 2εxy]. Each tensile-positive `stressGPa` contains [σxx, σyy, σzz, σyz, σxz, σxy]. Convert compression-positive conventions before fitting.

A single least-squares fit recovers the six stress offsets and 21 independent entries of a symmetric stiffness matrix. The result includes residuals, eigenvalues, Voigt and Reuss bounds, and Hill averages. It withholds isotropic averages for a nonpositive or numerically singular stiffness. A positive strain curvature does not establish thermodynamic stability. Check linearity by varying the applied strains and ensure consistent internal-coordinate relaxation and pressure. The isotropic example gives bulk modulus 133.33 GPa and shear modulus 50 GPa. See [Materials Project elasticity](https://docs.materialsproject.org/methodology/materials-methodology/elasticity).

## Ionic transport

Use `msd` rows [lag in ps, total tracer mean squared displacement in Å²]. Alternatively, remove `msd` and supply uniformly spaced `timesPs` and unwrapped `unwrappedA` coordinates of shape frames × mobile ions × 3. Use a stationary reference frame and remove host drift first. Provide the total number of identical carriers, their charge in units of e, cell volume in Å³ and temperature in K.

Choose `windowPs` within the linear diffusion regime. A straight-line fit with intercept gives D = slope / 6 for three dimensions. Conductivity in S/m follows σ = N q² D / (V kBT). With coordinates, the solver also fits the mean squared displacement of the **sum** of the ionic displacements divided by N, retaining like-ion cross correlations. It omits other species. Inspect the window and trajectory convergence independently. Correlations between time origins invalidate naive regression error bars. See [Einstein transport analysis](https://doi.org/10.1039/D1SC04265C).

## Lattice thermal conductivity

Each mode carries ordinary `frequencyTHz`, a Cartesian group velocity `velocityMS` in m/s, a `lifetimePs` scalar or one value per temperature and a normalized q-point `weight`. Repeat the weight for each branch. The sum must equal three times the number of primitive-cell atoms. Use the matching primitive cell volume. Expand symmetry partners with the appropriate velocities for tensor properties.

The solver sums w C(T) τ v⊗v/V, with harmonic heat capacity and a single-mode relaxation time. The chart displays diagonal and mean thermal conductivities. The full 3×3 tensors are in `details`. Verify acoustic modes and lifetimes on converged meshes. The [phonon transport approximation](https://doi.org/10.1103/PhysRevB.91.094306) omits some collective scattering contributions. The example yields 7.2 W/(m K) at 400 K.

## Conventional superconductivity

Supply `spectrum` as ascending [phonon energy in meV, dimensionless α²F] pairs, all energies positive. `muStar` gives the increasing Coulomb pseudopotentials to test. The trapezoidal integral of 2α²F(E)/E gives λ. Its normalized weights yield the geometric and root-mean-square phonon energies. The [Allen–Dynes estimate](https://doi.org/10.1103/PhysRevB.12.905) includes strong-coupling and spectrum-shape factors. A nonpositive exponent denominator stops the calculation. Check spectral normalization, low-energy behavior, truncation and the choice of μ*. This empirical relation cannot establish superconductivity. The example gives λ ≈ 0.773 and Tc between 3.92 and 9.06 K.

## Verification

Run `python tests/material_response_test.py -v` in a NumPy environment. Set `AETHER_MSD_TIMING=1` for the additional trajectory benchmark. Checks include exact isotropic elasticity, random anisotropic stiffness with a stress offset, a negative eigenvalue, an analytical diffusion slope, a classical heat-capacity limit and a single-frequency coupling spectrum. No experimental values are used to adjust the examples.

The timing test compares explicit displacement sums at all 4,095 positive lags with zero-padded FFT autocorrelation and endpoint-square sums. The same 16-ion, 4,096-frame random walk is used for both tracer and collective displacements. In one Windows run with a single numerical thread, times in order were 7.081 s direct, 0.08845 s FFT, 0.08793 s FFT and 6.563 s direct. The ratio of mean times was 77.4. The largest absolute difference was 3.80 × 10⁻⁹ Å². The FFT measurement includes fit and response construction. The direct measurement only computes the two MSD curves. Both exclude trajectory generation and file reading. This result applies to trajectory analysis alone. It does not accelerate the MD or SCF trajectory generation.
