# Ground-state NEO gradients and geometry optimization

Run checkout commands from `source/` unless specified otherwise.

Use the desktop Python runtime with PySCF, NumPy and SciPy. From the source directory, submit this JSON on stdin to `python -I -B -X utf8 bridge/theory.py --quantum`.

```json
{
  "kind":"NEO-HF",
  "basis":"sto-3g",
  "atoms":[{"el":"H","x":0,"y":0,"z":0},{"el":"H","x":0,"y":0,"z":0.85}],
  "nuclei":[{"atom":2,"isotope":"H"}],
  "neoOptimize":true,
  "steps":30
}
```

Coordinates are in Å. Atom indices start at one. For a single gradient, remove `steps` and `neoOptimize` and set `gradient` to true. The separate `optimize` option preoptimizes the clamped reference before the NEO calculation. Leave it off to start at the submitted geometry. Choose a fixed nuclear basis before requesting derivatives. The bridge rejects simultaneous exponent optimization and geometry derivatives.

| Ground state | Gradient | Conditions |
|---|---|---|
| NEO-HF | Analytic | Closed shell, spherical all-electron AOs, one fixed basis per distinguishable H/D |
| NEO-DFT | Analytic | Electronic XC grid response and site-centred EPC grid response included. The mass-scaled EPC option is experimental. |
| NEO-MP2, NEO-CCSD, NEO-CCSD(T), NEO-FCI, NEO-CASSCF | Central differences | Up to 6 atoms and 20 electronic AOs, subject to tighter solver limits. A full gradient needs 6N additional converged energies at ±0.001 bohr. Check state continuity and step sensitivity. |

Excited-state NEO-TDDFT derivatives are unavailable. All methods inherit the corresponding solver's orbital, isotope, memory and particle limits.

## Coupled SCF in analytic NEO-HF gradients

With the projected nuclear mixer, the bridge can predict electronic and nuclear densities together at each geometry. This path supports PB4-D, up to four quantum nuclei, up to 40 electronic AOs, a cycle budget of at least 24 and a converged all-electron RHF reference with in-core integrals. Requests with clamped preoptimization retain the nested solver. The starting state comes from the current geometry. Fourfold packing stores the symmetry-equivalent mixed integrals once.

An accepted prediction has `joint-predictor` and `full-verification` entries in `trace`. Read `jointSteps` for the prediction cost. The verification uses the ordinary electronic SCF and fresh nuclear fields, checks the energy and density changes and the electronic and nuclear residuals, and falls back to the original nested iteration if any check fails. The analytic derivative still includes all differentiated integrals. Set `AETHER_NEO_JOINT_GEOMETRY=0` to compare with the original nested solver. The separate `AETHER_PACKED_MIXED=0` disables mixed-integral packing.

## What the coordinates mean

The method follows a clamped centre and each electronic AO on it. A quantum H/D coordinate moves its electronic and nuclear basis functions together. Its density centroid can move relative to this position. Inspect `nuclei[].centroidA` before interpreting bond lengths. The nuclear overlap and kinetic matrices are translation invariant for a single rigid site.

The analytic derivative starts with the electronic gradient using the coupled state’s energy-weighted density for the overlap derivative. It removes quantum-site point attractions, differentiates electron–nucleus and nucleus–nucleus Coulomb terms with contracted integral derivatives, and adds classical repulsion. For the site-additive EPC term, weights and nuclear AO values stay fixed in each moving integration frame. The derivative of the electronic density in that frame gives equal and opposite contributions on the moving site and electronic basis centres. `gradientTermsHaBohr` lists additive derivative terms for auditing. The individual entries depend on this choice of decomposition.

## Symmetry of numerical derivatives

NEO-MP2, NEO-FCI and untruncated NEO-CC gradients check exact Cartesian reflections of the input. The atom permutation must preserve elements and quantum isotope labels. Broken electronic reference symmetry or incompatible nuclear moments restore the full difference plan. The returned `differencePlan` counts independent components and displaced solves. Set `gradientSymmetry:false` for a full check. CAS calculations retain all components because a selected orbital subspace may break the symmetry. See [the H/D regression](isotope-audit.md).

## Interpreting results

- `gradientHaBohr` contains one xyz energy derivative per centre. Force has the opposite sign. Check `gradientType` and `maxGradientHaBohr`.
- `neoGeometry.frames` includes the initial structure and accepted BFGS steps. The line search limits each initial trial displacement to 0.18 bohr per centre. The maximum gradient component must reach 0.00003 Ha/bohr within 1–60 steps (default 30). Failure raises an error.
- `neoGeometry.evaluations` counts total NEO energy solves, including line search and finite differences. `neoOptimized` denotes a successful NEO optimization. A stationary point requires a separate curvature test to establish a minimum.

## Reproducibility

Run `python -I -B -X utf8 tests/neo_geometry_test.py`. Independent displaced single points use ±0.00015 bohr and fresh JSON inputs. Tests cover all nine HDO components, H₂ with a polarized split-valence basis, proton and deuteron EPC models, a post-HF step-size check and optimization. With PySCF 2.15.1, the example above reached −1.078631020 Ha after five accepted steps with maximum component 7.26 × 10⁻⁸ Ha/bohr using the verified joint prediction. This is a finite-basis software check. It does not establish experimental accuracy.

For theoretical background see [Webb, Iordanov and Hammes-Schiffer on NEO gradients](https://doi.org/10.1063/1.1494980) and [the epc17 functional](https://doi.org/10.1063/1.4996038). The distinguishable-particle product and the optional mass scaling are specific implementation choices here.
