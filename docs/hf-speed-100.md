# Faster startup and iterations for small molecules

Run the commands below from the `source/` directory of the research source archive.

All six molecules in the comparison retained their SCF iteration counts, warnings, final energies, densities and spin diagnostics. The largest speedup came from avoiding repeated work in initial density construction. For N₂ the exchange-map build alone became over twenty times faster, but the entire solve improved by 1.35×. Computing the original two-electron integrals still takes substantial time.

## End-to-end comparison

One Windows ARM64 computer with x64 Python 3.13, PySCF 2.15.1, one computational thread, FP64, no checkpoint I/O. The reference was the prior compact-pair implementation documented in [SCF speed 99](scf-speed-99.md). Each version solved each input once for warm-up, then eight times in alternating order. Times are median elapsed milliseconds including integral preparation, initial density, all iterations, unshifted verification and the Aether state and electron-count checks. Molecule construction and imports precede the timer. Each single solve uses a fresh PySCF instance, with no previous orbitals or ERIs. Shared host activity varied substantially.

| Molecule | Basis | Type | Cycles | Previous ms | Updated ms | Ratio |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| H₂O | STO-3G | RHF | 9 | 57.08 | 22.56 | 2.53× |
| LiH | STO-3G | RHF | 8 | 66.01 | 25.70 | 2.57× |
| H₂O | cc-pVDZ | RHF | 11 | 81.00 | 32.30 | 2.51× |
| N₂ | cc-pVDZ | RHF | 10 | 61.59 | 45.61 | 1.35× |
| NO | cc-pVDZ | UHF doublet | 20 | 110.03 | 71.02 | 1.55× |
| O₂ | cc-pVDZ | UHF triplet | 12 | 92.91 | 67.14 | 1.38× |

A pair of three-state workflows also evaluated the neutral singlet, cation doublet and dication triplet at the fixed neutral geometry. Each timed series starts with an empty workspace. Each state starts from its own projected atomic density. Water took 219.28 → 92.61 ms (2.37×) for the three states, with 11, 13 and 13 iterations. Nitrogen took 201.10 → 111.32 ms (1.81×), with 10, 11 and 11 iterations. These speedups include all changes. The test checks numerical equivalence of specified states and does not establish their stability or experimental ionization energies.

The convergence targets were 10⁻¹² Ha for energy and 10⁻⁷ for the orbital gradient. The largest final absolute differences in total energy, AO density and spin squared were all zero in these runs. Input geometries in Å use O at the origin and H at (0, ±0.756, 0.586) for water. Bond lengths are 1.6, 1.098, 1.15 and 1.21 for LiH, N₂, NO and O₂.

## What helped at each stage

Eight alternating pairs. The water seed and N₂ matrix tests use cc-pVDZ. Individual calls are averaged inside a batch, followed by a median across batches. DIIS uses eight synthetic residuals of length 784. The raw array comparisons are exact except for the alternate BLAS contraction, where the maximum element difference was 5.33 × 10⁻¹⁵.

| Stage | Compared change | Calls per batch | Ratio |
| --- | --- | ---: | ---: |
| Water MINAO projection | Read the needed ANO blocks, clearing atomic templates before each call | 1 | 3.07× |
| Water MINAO projection | Same index with memoized atomic templates | 1 | 4.16× |
| N₂ exchange map | FP64 Rust direct packed assembly vs NumPy panel expansion | 3 | 22.71× |
| N₂ RHF density contraction | Compact BLAS vs dense BLAS | 40 | 1.45× |
| N₂ full eigenproblem | Direct DSYEVR call with cached workspace sizes | 25 | 1.70× |
| DIIS with independent directions | Whole-history Cholesky test | 3 | 1.57× |
| DIIS with collinear directions | Same test, followed by ordered fallback | 3 | 1.01× |

The dense-vs-compact test is a control. The baseline already used compact BLAS. On collinear DIIS inputs, the bulk test offers no convincing benefit. Keeping the ordered rank filter handles those cases. A projection always runs with the current coordinates and basis. Only atomic templates are shared, keyed by element, raw table record and contraction setting. Custom providers, ECPs, ghosts, nonstandard ANO layouts and elements beyond argon retain the backend guess. Missing Rust kernels use the NumPy route.

## Optional reuse across charge and spin states

```python
from pyscf import gto, scf
from aether_research.aether_scf import PairWorkspace, solve

workspace = PairWorkspace(max_bytes=64 * 1024**2)
for q in (0, 1, 2):
    mol = gto.M(atom="N 0 0 0; N 0 0 1.098", basis="cc-pvdz",
                charge=q, spin=q, verbose=0)
    mf = scf.UHF(mol) if q else scf.RHF(mol)
    mf.chkfile = None
    mf.max_cycle = 100
    solved, history, report = solve(mf, target="reference", pair_workspace=workspace)
    print(q, report["converged"], report["energyHa"], report["reusedPairWorkspace"])
workspace.clear()
```

Use a separate workspace per caller. Exact array keys for the atom table, basis table, numerical environment and Cartesian flag prevent reuse across differing integrals. The cache holds one private copy of the original ERIs plus the two packed maps. Reuse is opt-in, subject to both the user byte budget and the SCF memory allowance.

## Repeat

Set `AETHER_RUST_LIBRARY` to an absolute path to the current Aether native library or use the packaged desktop build. The optional previous directory should contain the earlier trusted bridge code. Run from the directory containing bridge and tests.

```sh
python tests/hf_speed_100.py
python tests/hf_speed_100.py --previous previous/bridge --repeats 8 --output hf-times.json
python tests/hf_speed_100.py --previous previous/bridge --repeats 8 --stages --output hf-stages.json
```

## Molecular LDA exchange and correlation

For standard closed-shell CPU RKS with explicit `lda,vwn` or `lda,vwn5`, the worker can also use the guarded Rust VWN kernel from periodic NEO. It requires LibXC components 1 and 7 with unit weights. It runs only for the first density derivative, on contiguous FP64 blocks with at least 4,096 points. A startup comparison with the local LibXC implementation checks densities near the cutoff and across the regular range. The original integrator handles other spin channels, gradients, higher derivatives, hybrids, custom functionals and unsupported inputs. Inspect `rustVwnBlocks` in the SCF report. Set `AETHER_RUST_XC=off` for a LibXC control.

Two batches of six alternating pairs with one warm-up per batch used the same updated solver at normal priority, toggling only Rust XC. Times cover the full `solve` call, including the grid, all SCF iterations and final verification. Each accelerated run used nine native calls. The numbers below pool both batches.

| Molecule | Basis | Grid level | Points | LibXC ms | Rust XC ms | Ratio | Batch ratios |
| --- | --- | ---: | ---: | ---: | ---: | ---: | --- |
| Water | STO-3G | 1 | 10,128 | 136.16 | 70.86 | 1.92× | 2.57×, 1.63× |
| LiH | STO-3G | 1 | 7,560 | 111.50 | 77.60 | 1.44× | 1.90×, 1.32× |
| Water | STO-3G | 2 | 21,952 | 230.92 | 153.76 | 1.50× | 1.61×, 1.77× |
| N₂ | cc-pVDZ | 1 | 10,240 | 229.07 | 165.86 | 1.38× | 1.19×, 1.51× |

All calculations converged in eight cycles with the same warnings. Maximum differences were 8.53 × 10⁻¹⁴ Ha in energy and 2.91 × 10⁻¹² in AO density. A pilot allowing 2,328-point water grids returned 0.93×, so these small blocks remain with LibXC. On this bypassed case the pooled ratio still varied from unity (1.16×) due to background activity. Small timing differences on this host are inconclusive.

Run twice with distinct output filenames to reproduce the test design.

```sh
python tests/hf_speed_100.py --vwn --repeats 6 --output hf-vwn.json
```
