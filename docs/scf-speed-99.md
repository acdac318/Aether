# Molecular RHF and UHF with compact pair matrices

Run the commands below from the `source/` directory of the research source archive.

The molecular Hartree–Fock solver now builds only one triangle of each symmetric matrix used to form the Fock potential. The stored maps were about half as large on four small molecules. With the original integrals included, the reduction was 33% for RHF and 40% for UHF. Full SCF elapsed times improved by 1.03–1.26× on this host.

## What changed

For $n$ real AO functions let $p=n(n+1)/2$. The prior scalar-density path expanded the Coulomb integrals into a $p\times p$ charge matrix. UHF also stored a square magnetic matrix. Both paths retain the original eightfold-symmetric integrals for subsequent stability checks and correlated methods.

For $a\ge b$ and $i\ge j$, the symmetric half-exchange matrix is

$$M_{ab,ij}=\tfrac14[(ai|bj)+(aj|bi)].$$

For each leading AO $a$, the new implementation gathers $(ai|bj)$ into a single panel with $b,i,j\le a$. The two boundary faces with $b=a$ or $j=a$ use the same symmetric $(ai|aj)$ submatrix. It combines the two exchange permutations and writes only the lower triangle in AO-pair order. The extra panel workspace scales as $O(n^3)$. Each map now retains $p(p+1)/2$ doubles. The scaling of the retained maps is still $O(n^4)$.

BLAS DSPMV contracts the packed matrix with the density, weighting off-diagonal density entries twice. RHF uses $J-M$. For UHF, the common part is $(J-M)(D_\alpha+D_\beta)$ and the two spin potentials subtract or add $M(D_\alpha-D_\beta)$. The first UHF Fock build continues to use the original backend summation order to preserve orbital selection in degenerate cases. Multiple right-hand sides in the separate response solver retain their dense layout. No integral screening threshold or convergence test changed.

## Full SCF measurements

Each entry uses a fresh neutral molecule, cc-pVDZ, the default initial guess, an energy tolerance of $10^{-12}$ Ha, an orbital-gradient tolerance of $10^{-7}$ and the unshifted final check. The timer wraps `aether_scf.solve`, including integral generation, map preparation, all iterations and the final checks. It excludes molecule construction, imports, warm-up, gradients, post-HF calculations and process startup. A single thread ran six measurements per path after one warm-up per path, alternating the execution order. Speeds are ratios of median elapsed times.

| System | Method | AO count | Cycles, both | Previous ms | Compact ms | Speedup | Maximum energy difference, Ha |
|---|---|---:|---:|---:|---:|---:|---:|
| H₂O | RHF | 24 | 11 | 62.00 | 55.26 | 1.122× | 1.14×10⁻¹³ |
| NO doublet | UHF | 28 | 20 | 102.71 | 95.91 | 1.071× | 0 |
| O₂ triplet | UHF | 28 | 12 | 75.25 | 72.72 | 1.035× | 2.84×10⁻¹⁴ |
| N₂ | RHF | 28 | 10 | 75.29 | 59.83 | 1.258× | 1.99×10⁻¹³ |

| System | Previous times, ms | Compact times, ms |
|---|---|---|
| H₂O | 65.14, 57.18, 59.26, 60.91, 63.08, 65.86 | 51.85, 55.25, 56.89, 53.99, 55.28, 60.40 |
| NO | 98.23, 98.96, 102.91, 105.82, 106.83, 102.52 | 93.18, 96.83, 98.17, 94.99, 98.40, 93.69 |
| O₂ | 84.83, 74.54, 70.50, 75.97, 76.83, 68.91 | 73.29, 72.15, 68.58, 70.76, 75.82, 73.85 |
| N₂ | 76.93, 73.64, 67.24, 120.83, 79.90, 63.92 | 58.01, 58.59, 61.08, 66.10, 53.58, 64.77 |

All 48 timed runs converged with the same iteration counts and warnings for a given system. The largest absolute changes were $2.62\times10^{-13}$ in an AO density entry and $2.67\times10^{-15}$ in $\langle S^2\rangle$. Synthetic integral tests also matched the dense map entries exactly before contraction. Different BLAS summation orders can produce small floating-point changes in SCF. Elapsed times overlap for some systems, especially O₂. These results cover a single host.

## Memory

The first two columns of byte counts use the array payloads. The final column measures peak allocation during map construction only, with the original integrals already present and timing disabled. It includes allocations visible to Python's `tracemalloc` and the NumPy allocator. Native library scratch space and process-wide resident memory are outside that measurement.

| System | Pair maps, previous → compact, bytes | Integrals + maps, bytes | Traced peak during map build, bytes |
|---|---:|---:|---:|
| H₂O | 720,000 → 361,200 | 1,081,200 → 722,400 | 1,160,136 → 669,312 |
| NO | 2,637,376 → 1,321,936 | 3,298,344 → 1,982,904 | 3,241,096 → 1,342,440 |
| O₂ | 2,637,376 → 1,321,936 | 3,298,344 → 1,982,904 | 3,241,288 → 1,342,440 |
| N₂ | 1,318,688 → 660,968 | 1,979,656 → 1,321,936 | 1,922,072 → 1,134,088 |

## Reproduce

Run `python tests/scf_speed_99.py --repeats 6`. The script includes the former matrix path, compares read-only random integrals, checks the memory fallback and prints timing and numerical data. The measured environment used Windows, Python 3.13.12, NumPy 2.4.4, SciPy 1.17.1 and PySCF 2.15.1. The input coordinates are in Å. Water uses O at the origin and H at $(0,\pm0.756,0.586)$. Bond lengths are 1.15 for NO, 1.21 for O₂ and 1.098 for N₂.
