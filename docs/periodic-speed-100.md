# Faster periodic H/D calculations at fixed SCF settings

Run the commands below from the `source/` directory of the research source archive.

At a single Γ point the four-site periodic hydrogen example on an 81³ grid ran in **0.296 s**, versus **1.210 s** on the preceding implementation. A displaced four-site example on a smaller grid required a different electronic density on each step. It still showed a **2.40×** improvement without occupied-space reuse.

## What the timer includes

A Windows ARM64 host ran x64 Python and PySCF 2.15.1. The reference was the local implementation described in [the preceding benchmark](periodic-speed-99.md). The two arms used the same hardware, basis, pseudopotential, precision, Γ point, real-space mesh, maximum core count, SCF tolerance of 10⁻⁸ Ha and FP64 arrays. Both loaded the same axial and radial native kernels. Only the new solver requests the Rust unpolarized LDA/VWN kernel. OpenMP and BLAS used one thread. The 81³ hydrogen job requested four grid workers in both arms.

Each call starts a new crystal calculation, builds the fields and electronic orbitals, solves the clamped, H and D states, and returns a structured result. One warm-up for each version preceded three alternating pairs. The table reports median elapsed seconds inside `calculate`, excluding interpreter startup, loading the two solver files and post-run serialization. The process CPU column helps distinguish work from variability in background load. The version 99 times below were measured again on this host.

| Cell | FFT grid | Cores | SCF cycles | Map hits | Wall time before → after, s | Ratio | Process CPU before → after, s |
|---|---|---:|---|---:|---|---:|---|
| H₂ | 35³ | 1 | 2/2/2 | 5 | 0.3385 → 0.0678 | 5.00× | 0.219 → 0.047 |
| H₄ | 35 × 67 × 35 | 1 | 2/2/2 | 5 | 0.3862 → 0.1002 | 3.85× | 0.344 → 0.109 |
| H₄ displaced | 35 × 67 × 35 | 1 | 4/3/3 | 0 | 0.6769 → 0.2825 | 2.40× | 0.500 → 0.219 |
| H₆ | 35 × 99 × 35 | 1 | 2/2/2 | 5 | 0.5292 → 0.1426 | 3.71× | 0.469 → 0.125 |
| H₄ | 81³ | 4 | 2/2/2 | 5 | 1.2105 → 0.2961 | 4.09× | 1.453 → 0.297 |

The GTH-SZV hydrogen fixtures have two atoms per repeated unit. The asymmetric case moves the second H by 0.08 Å along z. For these five fixtures the largest changes were 1.78 × 10⁻¹⁵ Ha in energy and below 4 × 10⁻¹⁴ eV in band energies. The 81³ pairs in order were 1.219 → 0.335, 1.166 → 0.296 and 1.210 → 0.274 s. All state digests were reproducible within a route. The two routes can differ at roundoff. The test compares every SCF energy, residual, band, H/D shift, electron count, density-change norm and nuclear moment. This is a numerical test of small model cells. It does not establish physical convergence or performance at 128 quantum sites.

## A larger and less favorable case

The LiH/LiD test used eight atoms, four quantum nuclei, 76 GTH-DZVP orbitals, the 81³ grid and one core. The larger basis precludes reuse of the occupied projector and raw AO tiles. The median process CPU time dropped from **9.438 to 5.469 s** (1.73×). The elapsed pairs were 19.357 → 8.939, 34.206 → 8.772 and 14.915 → 181.836 s. The median was 19.357 → 8.939 s, but the third new run spent only 5.656 s on CPU. The wall-time variability limits any conclusion about end-user latency.

The SCF stages retained 9, 7 and 6 cycles. Maximum absolute changes were 3.20 × 10⁻¹⁴ Ha in energy, 5.41 × 10⁻⁹ eV over all bands, 6.64 × 10⁻¹² eV in the gap and 1.28 × 10⁻⁸ meV in its isotope shift. A separate strict run reproduced the complete clamped, H and D state digests of the five hydrogen fixtures including the 81³ case.

## Where reuse helps

1. **Electronic field.** At Γ, a unitary rotation within the occupied sector leaves its density invariant. The implementation retains the first clamped electronic density, potential, energy and electron–nucleus projection within the solve. Every visit performs a fresh full diagonalization. Reuse requires a gap above 10⁻⁸ Ha, a Frobenius difference of at most 32 FP64 machine epsilons between the spin-summed projectors and a commutator norm bounded by 32 epsilons times the lesser of the gap and 1 Ha. The comparison always uses the original anchor, never a moving chain of close densities. A single rejection discards the entry. The H and D nuclear solves, nuclear potentials, Fock builds and SCF acceptance checks continue on every step. The older H-to-D seed reuse can overlap one of these hits.
2. **Scope.** The anchor requires a local full diagonalization in the compact or factored Γ solver, at most 16 orbitals and sufficient memory. It is disabled for tight tolerances below 10⁻¹⁰ Ha, distributed calculations, orbital screening, edge meshes and electron–proton correlation. A near-degenerate gap, changed filling or broken symmetry forces fresh integration. The small-cell AO cache separately retains complete unmodified tiles only on non-axial single-rank routes with room in the memory budget and at most 24 MiB of tile data. Larger cases continue streaming.
3. **Nuclear lattice terms.** The ordered image sum pools identical Gaussian widths and memoizes up to 256 recent distance rows where the width count allows. No tolerance bins are used. The original order of the images is retained. For a 16-site cell with seven exponents, eight alternating measurements of dense construction gave 99.01 → 19.68 ms. The same table applied to sparse construction gave 89.97 → 17.22 ms. Both matrices and constant terms were bitwise identical. Repeated image distances are common in these examples.
4. **Local exchange and correlation.** The pointwise LDA/VWN kernel is shared by streamed, projected-pair and ordinary CPU grids. The runtime checks the numerical kernel against the selected LibXC implementation before use. The explicit reference operator, gradients and distributed grids keep the library path. The host may disable the kernel and invariant reuse independently.

## Turning optimizations on and off

The following separate run used four counterbalanced trials per configuration after one warm-up. It toggled only the new occupied-space reuse and accelerated XC kernel in the current solver, keeping the image tables and AO blocks enabled. Values are median elapsed seconds.

| 35 × 67 × 35 H₄ | Both off | Occupied map only | Rust XC only | Both on |
|---|---:|---:|---:|---:|
| Symmetry preserved | 0.555 | 0.208 | 0.298 | 0.152 |
| Displaced by 0.08 Å | 0.971 | 0.796 | 0.376 | 0.350 |

The displaced molecule registered zero occupied-map hits. The time variation between configurations with and without the attempted reuse cannot be counted as a gain from that optimization. In this case the acceleration came mainly from faster field evaluation.

Outside Γ-only calculations, the same XC implementation also applies to ordinary CPU k meshes. Three paired single-thread H₂ trials with streamed radial fields yielded median elapsed times of 0.572 → 0.270 s on 1 × 1 × 2, 0.989 → 0.562 s on 1 × 2 × 2, and 1.398 → 0.925 s on 2 × 2 × 2. All had 3/3/3 cycles. The maximum energy difference was 2.23 × 10⁻¹⁶ Ha or smaller, with band differences below 1.43 × 10⁻¹⁴ eV.

## Reproduction

Use the directory containing `tests` and `bridge`. The end-to-end comparison requires a trusted previous bridge directory. Configure the native paths as in [Rust setup](rust-kernels.md). The new DLL must export the VWN routines for the accelerated XC timings. Missing optional kernels fall back to LibXC. Set `AETHER_RUST_XC=off` and `AETHER_STATIONARY_GAMMA=off` together to reproduce the old floating-point path. The strict test sets these two values and additionally requires matching state digests.

```sh
python tests/periodic_speed_100.py
python tests/periodic_neo_test.py
python tests/periodic_gamma_test.py
python tests/periodic_speed_100.py --previous previous/bridge --repeats 3 --wide --lih --kmesh
python tests/periodic_speed_100.py --previous previous/bridge --repeats 1 --wide --strict
python tests/periodic_speed_100.py --previous previous/bridge --repeats 8 --stages
```

