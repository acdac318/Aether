# Small-system SCF and periodic NEO measurements

Run the commands below from the `source/` directory of the research source archive.

The final validation ran on a Windows ARM64 host with x64 Python 3.13, PySCF 2.15.1, one BLAS and OpenMP thread, and Rust 1.100.1. The comparison uses the preceding local implementation described in [SCF 99](scf-speed-99.md) and [periodic 99](periodic-speed-99.md). Each timed solve recomputes the orbitals. Timings exclude process launch and imports. The HF timer starts with an initialized molecule, the periodic timer starts at the input job. These intervals measure different workloads.

## Paired validation after integration

[Individual wall times, process CPU times and deviations](validation-speed-100.json). Each version had a warm-up before alternating measured runs. HF uses six pairs, periodic NEO three pairs. Ratios divide wall-time medians. Speedups depend on machine load. Independent earlier runs, ablations and limitations are in the [molecular](hf-speed-100.md), [periodic](periodic-speed-100.md) and [Web](web-speed-100.md) reports.

| Job | Median before | Median after | Ratio |
|---|---:|---:|---:|
| H₂O RHF STO-3G | 37.44 ms | 12.36 ms | 3.03× |
| LiH RHF STO-3G | 33.32 ms | 10.00 ms | 3.33× |
| H₂O RHF cc-pVDZ | 46.22 ms | 21.64 ms | 2.14× |
| N₂ RHF cc-pVDZ | 47.30 ms | 31.92 ms | 1.48× |
| NO UHF cc-pVDZ | 85.01 ms | 59.25 ms | 1.43× |
| O₂ UHF cc-pVDZ | 67.36 ms | 48.88 ms | 1.38× |
| H₂O three charge states | 181.17 ms | 80.31 ms | 2.26× |
| N₂ three charge states | 170.98 ms | 88.49 ms | 1.93× |
| Γ H₄ 35 × 67 × 35, one core | 0.386 s | 0.095 s | 4.07× |
| Γ H₄ displaced, same grid | 0.643 s | 0.262 s | 2.46× |
| Γ H₄ 81³, four cores | 1.263 s | 0.302 s | 4.19× |
| Γ LiH 81³, one core, four quantum nuclei | 9.655 s | 5.206 s | 1.85× |

Every periodic row includes clamped nuclei, H and D. The H₄ runs have 2/2/2 SCF cycles for the symmetric input and 4/3/3 for the asymmetric input. For LiH the CPU medians were 9.406 and 5.172 s with 9/7/6 cycles. The largest LiH change in total energy was 3.20 × 10⁻¹⁴ Ha, in individual band energies 5.41 × 10⁻⁹ eV and in the gap 6.64 × 10⁻¹² eV. Eight strict comparisons, including three k meshes, matched complete state digests with the two floating-point changes disabled. Inputs and tolerances remained fixed. Experimental agreement and a 128-nucleus ice speedup require separate measurements.

## Which step benefits?

[37 input and operation pairs](step-speed-100.json) include 148 alternatives to their respective baselines, nine rounds per operation after warm-up. The trial rotates and reverses the order. It records batch lengths, raw times in microseconds per call, the numerical checks and the winner. Matrix formats and fixed operands are prepared before timing. Floating-point tests use a common scale per result and include an exact check of exchange-map coefficients. The trial uses three actual HF densities, sampled molecular planes, radial grids and irregular synthetic grids. A trial winner is not automatically enabled.

| Technique | Faster use | Counterexample or limitation |
|---|---|---|
| Compressed sparse column matrix | N₂ Coulomb matrix, six right-hand sides, 4.80× | One right-hand side 0.92×. Conversion and exchange are outside this trial. |
| Incremental residual Gram matrix | NO 2.95×, N₂ 2.13× | Water with seven AOs 0.62×. |
| Group equal inputs | Radial 35³ XC versus LibXC 3.47× | Irregular 35³ XC 0.94×. Row grouping for the radial projection was about 0.01×. |
| Occupied orbitals for density | Molecular planes 2.10–2.89× | Requires the occupied factors. Arbitrary mixed densities need a general contraction. |
| Rust packed exchange | Faster assembly without a full tensor | SCF still has to generate electron repulsion integrals. |
| Verified reuse of occupied space | Five field evaluations avoided on symmetric H₄ | Zero hits with displacement. A fresh eigensolve and residual checks are always required. |

[Finite-field follow-up](response-speed-100.json) includes map conversion and nonlinear field iterations, after preparing the reference state and its curvature. Five measurements per layout cover one, six and nineteen fields for N₂ and water. A single field took 12.30 → 8.58 ms and 11.30 → 6.79 ms respectively with Rust assembly and a dense product. This case is used for displaced response calculations when the extra packed buffer fits. The six-field N₂ case took 52.33 → 59.39 ms. Results with sparse maps varied across runs. Multiple fields therefore retain the dense backend. This experiment is not an entire Raman spectrum timing.

## Numerical safeguards

The new unpolarized LDA routine implements analytical Dirac exchange and VWN5 correlation for the energy per particle and its density derivative. Rust combines the arithmetic around vectorized FP64 cube root, square root, logarithm and arctangent. The runtime checks sample densities and both cutoff neighborhoods against the installed LibXC implementation before enabling the route. A mismatched library, unsupported input or missing native module falls back to the library. The selected correlation model follows [Vosko, Wilk and Nusair](https://escholarship.org/uc/item/23j4q7zm). Functional identifiers are listed in the [LibXC catalogue](https://libxc.gitlab.io/functionals/). Batching was also considered in light of [Efficient Evaluation of the Exchange Correlation Potential](https://arxiv.org/abs/2007.03143). All measurements here are local CPU timings.

Set `AETHER_RUST_XC=off` and `AETHER_STATIONARY_GAMMA=off` to disable the two periodic changes that can affect rounding. For standalone use, configure the verified native libraries as in [Rust setup](rust-kernels.md). To reproduce the validation, point previous/bridge at a trusted copy of the preceding implementation.

```sh
python tests/xc_speed_100.py
python tests/step_speed_100.py --repeats 9 --output steps.json
python tests/response_speed_100.py --repeats 5 --output response.json
python tests/hf_speed_100.py --previous previous/bridge --repeats 6 --output hf.json
python tests/periodic_speed_100.py --previous previous/bridge --repeats 3 --wide --lih --kmesh
python tests/periodic_speed_100.py --previous previous/bridge --repeats 1 --wide --kmesh --strict
```
