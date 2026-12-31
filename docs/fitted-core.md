# Fitted integrals for molecular HF and DFT

Set `"integrals":"fitted"` in a PySCF job to run RHF, UHF, RKS, UKS and MP2 on one shared set of three-index integrals. Energies, gradients, geometry optimization, harmonic frequencies and TDA or TDDFT states use the same arrays. The default stays `"conventional"`, so existing jobs keep their integrals and results.

## Historical measurements

The following table and the comparisons below were recorded before the rc4 integration. The optimizer and stopping tests have changed. These timings are not rc4 measurements.

| Molecule | Calculation | Conventional, s | Fitted, s | Ratio | Energy difference, µHa | Largest difference in frequencies or excitation energies |
|---|---|---:|---:|---:|---:|---:|
| Ethanol | PBE0/def2-SVP, geometry optimization | 202 | 4.5 | 45× | −5.1 |  |
| Ethanol | RHF/cc-pVDZ, geometry optimization | 67.3 | 2.3 | 29× | −0.1 |  |
| Phenol | PBE0/def2-SVP, geometry optimization | 390 | 11.2 | 35× | −7.4 |  |
| Ethanol | PBE0/def2-SVP, frequencies | 59.5 | 3.3 | 18× | −5.4 | 0.7 cm⁻¹ |
| Glycine | PBE0/def2-SVP, frequencies | 117 | 5.7 | 21× | −6.6 | 0.5 cm⁻¹ |
| Phenol | PBE0/def2-SVP, frequencies | 285 | 13.0 | 22× | −7.5 | 0.4 cm⁻¹ |
| Ethanol | PBE0/def2-SVP, TDDFT, 5 states | 41.7 | 2.3 | 18× | −5.4 | 0.5 meV |
| Ethanol | RHF/def2-QZVP, energy | 174 | 3.3 | 53× | +2.7 |  |
| Aspirin | PBE0/def2-SVP, energy | 50.2 | 6.8 | 7× | −11.1 |  |
| Aspirin | RHF/def2-TZVP, energy | 408 | 12.0 | 34× | +28.4 |  |

Each row divides the shortest of two or three runs with conventional integrals (revision `61fca75`) by the median of at least three runs of the fitted route. All used four threads. A time covers the whole job in a new process, including the import of PySCF. The virtual machine shares its CPUs with other users, and repeated conventional runs of one job differed by up to a factor of two. [All runs, input coordinates and settings](fitted-core.json).

An optimization gains twice. Each structure costs less, and internal coordinates need fewer of them, 8 SCF calculations instead of 47 for ethanol with PBE0. Single energies gain least in small basis sets, and jobs of a second or two gain nothing. For aspirin in def2-TZVP the four-index integrals no longer fit in the requested 5 GB, so PySCF recomputes them in every cycle.

## Run it

```json
{"atoms":[{"el":"O","x":0,"y":0,"z":0.1173},{"el":"H","x":0,"y":0.7572,"z":-0.4692},{"el":"H","x":0,"y":-0.7572,"z":-0.4692}],"charge":0,"multiplicity":1,"cores":4,"memoryMB":4000,"method":"pbe0","basis":"def2-tzvp","task":"optfreq","pyscf":{"integrals":"fitted"}}
```

Pass this to `python -I -B bridge/jobs.py` in `source/`, or choose **Electron repulsion → Fitted core** in the PySCF options of the job manager. The reply states the route in `electronicSettings.integrals` and describes it in `execution.fitted`.

In Python, give the core a PySCF solver.

```python
from pyscf import dft, gto
from aether_research import fitted

mol = gto.M(atom="O 0 0 .1173; H 0 .7572 -.4692; H 0 -.7572 -.4692", basis="def2-tzvp", verbose=0)
mf, field = fitted.solve(dft.RKS(mol, xc="pbe0"))     # replaces mf.kernel()
gradient = fitted.gradient(mf, field)                 # Ha/bohr
hessian = fitted.hessian(mf, field)                   # atom, atom, 3, 3
states = fitted.excite(mf, field, roots=5, tda=False)
best, energy, force, surface, path = fitted.optimise(dft.RKS(mol, xc="pbe0"))
```

`mf` is still an ordinary PySCF object with converged orbitals. Dipole moments, populations and other PySCF analyses work as before.

## What is calculated

1. **One tensor.** (μν|λσ) becomes Σ_Q B(μν,Q) B(λσ,Q). Rows are the significant pairs of basis functions. J, K, orbital transformations and derivatives are matrix products with this array. It uses FP64, or FP32 when FP64 would exceed 30% of the requested memory.
2. **Iterate cheaply, correct once.** The iterations use def2-universal-JKFIT and the smallest DFT grid. Near convergence the driver evaluates J, K and the exchange–correlation matrix once with a larger fitting set and the requested grid, keeps the difference fixed and finishes. The remaining error is quadratic in the later density change and proportional to the difference between the two operators. If the density moves too far, the grid correction is repeated. For meta-GGAs it always belongs to the final density.
3. **The larger fitting set** joins an even-tempered s, p, d series of ratio 1.8, which fits the density, with the f and higher shells of cc-pVQZ-JKFIT, which fit exchange.
4. **Optimization** uses the same geometry driver as conventional jobs. Each fitted trial uses the corrected energy and its large-set gradient. Only accepted geometries enter the trajectory. The requested force tolerance applies at the endpoint. The lower-level Python surface API can also use a predictor and an accurate endpoint correction with the shared internal-coordinate solver.
5. **Response.** Excited states and the orbital response of the Hessian share one routine with (ia|Q), (ij|Q) and (ab|Q). Iterations use a coarse grid. The final eigenvalues use the requested grid. The Hessian uses a stationary expression whose error is second order in the response orbitals.

## Agreement with conventional integrals

Single points with analytic gradients, both routes of the same driver, grid level 3.

| System | Method | Energy difference, µHa | Largest gradient difference, Ha/bohr |
|---|---|---:|---:|
| OH radical | UPBE0/def2-TZVP | −1.2 | 7 × 10⁻⁸ |
| O₂ triplet | UB3LYP/def2-SVP | −19.9 | 2 × 10⁻⁵ |
| CN radical | UHF/cc-pVDZ | +1.8 | 1 × 10⁻⁵ |
| Acetate anion | PBE0/def2-TZVPD | +0.6 | 2 × 10⁻⁶ |
| CH₃I with def2-ECP | PBE0/def2-TZVP | −0.1 | 2 × 10⁻⁶ |
| CF₄ | PBE0/6-31+G* | −0.4 | 5 × 10⁻⁷ |
| Water dimer | ωB97X/def2-SVP | −14.5 | 1 × 10⁻⁵ |
| Fe(CO)₅ | PBE/def2-SVP | −14.2 | 2 × 10⁻⁵ |
| C₂H₄ | M06-L/def2-SVP | −3.4 | 3 × 10⁻⁶ |
| CH₂O | M06-2X/def2-SVP | −0.9 | 7 × 10⁻⁶ |

The job manager's functionals were also compared on H₂O, CH₂O, CH₃, NO₂ and HCl.

| Property | Largest difference |
|---|---:|
| Energy of H₂O, CH₂O, CH₃ and NO₂ | 10 µHa |
| Energy of HCl with RHF and PBE0 | 14 µHa, 73 µHa in STO-3G |
| Energy of HCl with MP2 and SCS-MP2, all electrons correlated | 29 and 100 µHa |
| Gradient components at single points | 3 × 10⁻⁵ Ha/bohr |
| Interatomic distances after optimization, HF, GGA and hybrids | 1 × 10⁻⁴ Å |
| Conventional gradient within the molecule at fitted minima, meta-GGAs and radicals | 3 × 10⁻⁵ Ha/bohr |
| Frequencies with HF, GGA and hybrids | 1.1 cm⁻¹ |
| Excitation energies, TDA and TDDFT | 0.9 meV |

**Meta-GGA frequencies** come from differences of analytic gradients. At grid level 3 they differ from PySCF's analytic Hessian by up to 10 cm⁻¹, and by 270 cm⁻¹ for SCAN. The conventional value is then the more grid-dependent one. The SCAN bending mode of water is 1352 cm⁻¹ at level 3 and 1604 cm⁻¹ at level 9 with the conventional Hessian, 1618 and 1613 cm⁻¹ with the fitted route. For a few atoms this way is also slower, 9.5 s instead of 3.3 s for water with M06-L. Use a finer grid when meta-GGA frequencies matter.

These comparisons measure the integral approximation. They do not test a functional, basis set or electronic state against experiment.

## Optional native kernels

The route needs only NumPy, SciPy and PySCF. A small Rust library speeds up three-centre integrals and their derivatives, orbital values and grid work. It has no external crates. In `source/`, run

```sh
python tools/build_fitted.py                     # this computer
python tools/build_fitted.py --target aarch64-pc-windows-msvc
```

The timings above use it. `execution.fitted.nativeKernels` records whether it was loaded. Set `AETHER_FITTED=off` to compare with the NumPy route, or `AETHER_FITTED_LIBRARY` to an absolute library path. Only Linux on x86-64 has been tested.

## When conventional integrals still run

ROHF, GHF, coupled cluster, active spaces, double hybrids, functionals with nonlocal correlation, RPA, solvent, X2C, Newton and adaptive SCF, manual level shift or damping, spin seeds, orbital swaps, stability analysis, GPU and restarted wavefunctions keep PySCF's route even with this setting. So do systems without β electrons and molecules whose arrays would exceed the requested memory. MP2 uses the core for single points. When the response arrays of a larger molecule exceed that memory, its frequencies come from differences of gradients and its excited states from PySCF. On a fitted SCF or gradient runtime failure the driver starts again with conventional integrals from the input geometry, unless a checkpoint session owns the trajectory. It records the fallback. The optimizer step limit remains binding. Numerical Hessians and explicitly strict Hessian orbital tests use conventional integrals.

`"integrals":"fitted"` cannot be combined with `ri`, `sgx` or `autoRI`.

## Repeat the checks

In `source/`, run

```sh
python tests/fitted_core_test.py -v
node --test tests/fitted-route.test.cjs
python -I -B tools/fitted_bench.py --threads 4 --repeats 3 --out repeat.json
```
