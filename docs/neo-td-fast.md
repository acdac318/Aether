# Molecular-orbital response for NEO-TDDFT

For a molecule with many electronic transitions and a few requested roots, reuse the ground-state electron repulsion integrals and evaluate the response in molecular orbitals. This optional CPU path runs after the coupled ground state has converged. The response includes both excitation and de-excitation amplitudes.

**When to try it.** Start with `auto`. If it selects the iterative solver, try `mo` and compare times on your computer. Keep the standard direct solver for small problems. The single water molecule below provides a short numerical cross-check of the two direct implementations.

In the desktop workspace choose **NEO-TDDFT → Nuclear basis & solver → Response → Reuse molecular orbitals · experimental**. A standalone browser can save the job for a local calculation. In Python, set `responseSolver="mo"`.

```python
from aether_research.theory import calculate

atoms = [
    dict(el="O", x=0, y=0, z=0),
    dict(el="H", x=0, y=0.757, z=0.586),
    dict(el="H", x=0, y=-0.757, z=0.586),
]
job = dict(kind="NEO-TDDFT", atoms=atoms, basis="6-31g", method="pbe0",
           nuclei=[dict(atom=i, isotope="H") for i in (2, 3)],
           epc="epc17-2", roots=3, cores=1, memoryMB=3072,
           responseSolver="mo", maxCycle=150)
result = calculate(job, advanced=True)
print(result["responseSolver"], result.get("responseKernel"), result.get("responseFallback"))
for root in result["states"]:
    print(root["excitationEV"], root["oscillatorStrength"], root["protonMetric"])
```

The optional `neoDftSolver="semi"` ground-state predictor can be selected independently. Compare with `responseSolver="auto"` using the same ground-state settings. The existing `auto`, `direct` and `iterative` options keep their original implementations.

## What changes during the response

The calculation transforms the occupied–virtual and occupied–occupied/virtual–virtual integral blocks once. It assembles the exchange and Coulomb response, the mixed electron–nuclear couplings and the nuclear terms. The GGA evaluation forms occupied and virtual values and gradients in the same pass over the original quadrature. No grid thinning, density fitting or orbital truncation is used.

For M = A − B and P = A + B, factor M = L Lᵀ and solve Lᵀ P L u = ω² u. The reported `responseKernel` identifies the route.

- **in-core-mo** assembles P in tiles and diagonalizes the transformed matrix directly for up to 156 electronic transitions.
- **mo-davidson** stores the orbital tiles and computes the electronic XC and EPC contributions as products. An eigensystem that omits these two grid contributions provides starting vectors and a shifted inverse for preconditioning. Both contributions enter every physical product and the final residual.

The solver checks the positive definiteness of M above 10⁻¹⁰ Ha, positive sampled squared frequencies above 10⁻¹² Ha², normalization to 10⁻⁸ and the original two response equations to a residual below 2 × 10⁻⁹ Ha. An iterative search tests stability only in the sampled space. Increase the root count and compare the state character across solvers near degeneracies.

The in-memory route needs stored AO integrals, a real restricted reference, supported GGA or global hybrid, and adequate memory for the orbital blocks and scratch arrays. It returns to the original automatic solver above 64 AOs or 640 total transitions, or if work arrays exceed the estimated budget or numerical checks fail. `responseFallback` records the reason. These routing thresholds do not restrict the standard solver.

## Response measurements

Linux ARM64, Python 3.12, PySCF 2.15.1, one CPU thread, shared host. Times are medians for the response stage in seconds. The ratio divides the original median by the orbital median. The inputs have two quantum H sites in water and one in the dimer. Both use the PB4-D nuclear basis.

| Input | Response dimension | Standard | Orbital | Ratio | Max excitation difference (eV) | Max oscillator strength difference |
|---|---:|---:|---:|---:|---:|---:|
| Water, 6-31G, five trials | 84 | 0.337 | 0.440 | 0.76× | 1.89 × 10⁻¹¹ | 2.57 × 10⁻¹⁷ |
| Water dimer, cc-pVDZ, three trials | 402 | 21.155 | 2.441 | 8.67× | 7.22 × 10⁻¹² | 4.99 × 10⁻¹⁴ |

The direct orbital path lost time on the small water case and remains outside automatic selection. In the dimer, the standard response took 10.758, 24.006 and 21.155 s. The orbital calculation took 2.477, 2.441 and 2.121 s. The model-preconditioned eigensolver took seven iterations and 26 products, including three for verification. The largest difference in sign-aligned dipole components was 3.91 × 10⁻¹¹ a.u. and the largest difference in nuclear response weights was 2.01 × 10⁻¹³. These measurements exclude the time to converge the ground state. They give no speed ratio for the complete calculation.

## Combined ground state and response

The water dimer with cc-pVDZ, PBE0, EPC17-2 and one quantum H was also run from scratch. Setting `neoDftSolver="semi"` and `responseSolver="mo"` together reduced the median for the complete three-root job from 84.628 to 4.507 s (18.78×). This comparison includes the clamped solve, coupled ground state, nuclear profiles, three roots and final checks. Both paths used one thread and 3072 MB per job. The order alternated between runs.

| Trial | Standard (s) | Combined (s) |
| --- | ---: | ---: |
| 1 | 127.095 | 4.507 |
| 2 | 48.383 | 4.505 |
| 3 | 84.628 | 9.336 |

The shared host was busy. Use the individual runs when interpreting this ratio. Both paths returned the same ground-state energy at the recorded precision. Maximum absolute differences were 1.41 × 10⁻⁹ eV in excitation energy and 1.26 × 10⁻¹² in oscillator strength. These are differences between numerical implementations of the same model.

Run `python tests/neo_pipeline103.py --output combined.json` in the directory containing `tests` after installing the package. The [archived inputs and timings](neo103.json) include both the complete pipeline and the isolated response.

## Reproduce the response measurements

Run these commands from the directory containing `bridge` and `tests`. The process builds a fresh PBE0/epc17-2 ground state in memory and requests three roots. Each trial alternates the order of the original automatic response and the orbital response on identical inputs. The timing includes response setup, the eigensolver, verification and state analysis. The initial ground state is outside the repeated timings.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python tests/neo_td_fast_test.py
python tests/neo_td_fast_test.py --benchmark water --basis 6-31g --repeats 5
python tests/neo_td_fast_test.py --benchmark dimer --basis cc-pvdz --repeats 3
```

The test reconstructs both water geometries from coordinates. No serialized ground state is needed. It checks ordered excitation energies, oscillator strengths, site weights and transition dipoles after aligning the overall sign. The agreement tests the response implementation at a fixed Hamiltonian. Experimental accuracy requires a separate study.
