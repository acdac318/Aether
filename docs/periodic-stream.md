# Periodic NEO performance and verification at Γ

[Ice Ic H/D maps and molecular response series](periodic-speed-91.md) checks the x86-64 radial kernels against both isotope densities and reports separate end-to-end molecular timings.

[Ice Ic reciprocal mesh and LiH checks](periodic-speed-90.md) covers sign folding with FP64 shell lookup, the four Ice Ic slabs measured serially and a separate LiH/LiD calculation.

[Field SCF and Ice Ic grid tests](periodic-speed-89.md) reports complete molecular response times and separate checks of four periodic kernels.

[Ice Ic panel trials and molecular response](periodic-speed-88.md) separates kernel timings from total elapsed time.

[Ice Ic panels and isotope spectroscopy](periodic-speed-87.md) compares three tile variants and checks an independent nuclear solver.

[MP2 derivatives and Ice Ic kernel checks](periodic-speed-86.md) reports a 24-coordinate water tetramer Hessian comparison and a rejected ARM64 optimization for the 128-nucleus Ice Ic case.

[Ice Ic integration tables and direct AO checks](periodic-speed-85.md) covers the single-allocation forward pack, reversible full-table storage during tight trials and an independent calculation at 16,620 grid points. The measured speedup applies to packing. Full strict SCF timings and occupied-state comparisons remain pending.

[Ice Ic strict SCF trials and rejected response acceleration](periodic-speed-84.md) records the two failed isotope-transfer controls. The experimental option `strictPanels: true` keeps distinct FP64 factors at tolerances below 1e-10 Ha while allowing bounded spatial screening during trial updates. The initial clamped step and both final energy samples use the complete table. This option requires a supported native streamed kernel and remains off pending full-cell verification.

[Ice Ic, 128 quantum sites, full SCF verification](periodic-speed-83.md) covers the Arm64 two-site projection and distributed FFT buffer reuse. Rebuild the native library with FP contraction disabled. A build exporting `aether_radial_sites_v1` processes adjacent sites in independent FP64 lanes when the shape and scratch budget fit. Odd site counts, short z rows, large phase tables and older libraries retain the original projection. The paired scalar reduction remains opt-in. The two mechanisms work independently.

The CPU solver now uses a bounded-memory path when a real, orthogonal-cell calculation cannot keep all orbitals in RAM. The grid and SCF criteria come from the request. The dispatcher does not coarsen the mesh or reduce the number of quantum sites to fit. This is still a localized-nucleus Hartree model. Convergence on one finite grid cannot establish an experimental isotope shift.

## Reproducing the Ice Ic tests

Run from the Aether directory. Use an environment with PySCF, NumPy, SciPy, mpi4py and a matching MPI launcher. These runs used WSL Linux ARM64, Python 3.12, PySCF 2.15.1, NumPy 2.5.5 and SciPy 1.18.1. On this host the WSL OpenBLAS setting was `OPENBLAS_CORETYPE=ARMV8` and `NPY_DISABLE_CPU_FEATURES=SVE` was set. BLAS and OpenMP each used one thread per rank. Use native defaults appropriate to other CPUs.

```sh
mkdir -p work
python -I -B tests/ice_ic_speed.py --repeat 1 --output work/ic16.json
python -I -B tests/ice_ic_speed.py --repeat 2 --output work/ic128.json

# Optional Linux native contraction. Omit both lines for NumPy.
cc -O3 -ffp-contract=off -fPIC -shared bridge/gamma_radial.c -o work/gamma_radial.so
export AETHER_RADIAL_LIBRARY="$PWD/work/gamma_radial.so"

export AETHER_NEO_TRACE=1
for n in 1 4
do
  mpiexec -np "$n" python -I -B tools/periodic_mpi.py work/ic16.json > "work/ic16-$n.json" || exit 1
done
python -I -B tests/ice_ic_audit.py work/ic16.json work/ic16-1.json work/ic16-4.json
mpiexec -np 4 python -I -B tools/periodic_mpi.py work/ic128.json > work/ic128-4.json
python -I -B tests/ice_ic_audit.py work/ic128.json work/ic128-4.json
```

The optional C kernel accepts an absolute library path from the process environment only. Use a library compiled from the trusted source on each machine. Leave the variable unset when no matching binary is installed. The wheel ships source and the NumPy fallback. The trace goes to stderr. Do not mix it into result JSON.

Both fixtures use a cubic 6.35 Å oxygen lattice, O–H distances of 0.98 Å, seed 190, loop reversals preserving the ice rules, GTH-SZV, GTH-PADE, LDA/VWN, Γ only, radial exponents 2 through 128 bohr⁻² in powers of two, cell precision 10⁻⁴ and SCF energy tolerance 10⁻⁸ Ha. Nuclear exchange and explicit EPC are absent. The structure is an idealized test configuration, without geometric relaxation or configurational averaging. The 2×2×2 input has no exact nontrivial translation of the full hydrogen arrangement. Its 128 quantum sites are updated separately. The audit reconstructs the hydrogen-bond graph, verifies all three SCF endpoints, electron counts, nuclear normalization, radii, band filling and the isotope subtraction. It does not independently solve the electronic problem.

## Where the time and memory went

* In a one-rank profile of the earlier 128-site hydrogen layer, seven weighted matrix contractions took 2.04 s and six density transforms took 1.20 s. With four ranks these fell to 0.74 and 0.40 s. Rank processes still replicated density grids and FFTs. WSL file metadata and module loading were particularly costly with the environment on a mounted Windows volume. Report setup and solver times separately. Use `tools/periodic_mpi.py --batch first.json second.json` to amortize startup over a series. Each result gets a separate JSON line. No density from an unrelated job is reused.
* At Γ, products of one-dimensional Gaussian moments reproduce real s, p and d orbitals, including lattice images. In the streaming path only row blocks are expanded. Repeated passes retain the axis factors. The weighted operator is integrated in the original basis before the change of basis. A symmetric rank update restores offsets using the actual grid Gram matrix. When virtual states are fewer, the full eigensolver can obtain the density from the complete basis minus the virtual space. Rows susceptible to cancellation are recomputed from occupied states.
* The local pseudopotential uses radial form factors and factored structure phases. A real FFT stores each conjugate pair once. The nonlocal projector matrix is integrated separately with PySCF's analytic Gaussian projector integrals. The old 247³ × 384 real-orbital table alone requires 43.1 GiB. A single block of the new raw-orbital generator is at most 24 MiB. Other memory includes reciprocal buffers, core matrices, LIBXC, sparse nuclear pairs, SCF history and MPI.
* Real-space x slabs and reciprocal-space y slabs are exchanged with variable-length MPI all-to-all calls. On the distributed FFT path each rank owns only a portion of the mesh. The nuclear projection reduces the site × primitive-pair coefficients. H and D share the first electron-only update only when the two occupied density matrices are identical on every rank. Each isotope minimizes its own nuclear state and converges independently.
* `gammaKernel="auto"` uses available memory to decide between resident and streamed orbitals. Use `gammaKernel="stream"` for a forced orthogonal CPU Γ single point with radial fields. `gammaKernel="reference"` is the legacy contraction for small comparisons. Full grid decomposition currently requires an odd mesh, no EPC, no gradient or edge mesh, and at least one x and y plane per rank. Other cases retain the compatible path. This change does not implement GPU-resident SCF or distributed dense diagonalization.

## Precision controls

On a periodic water test with a 59 × 61 × 63 grid, the largest difference from the default FFTDF pseudopotential matrix at cell precision 10⁻⁴ was 1.56 × 10⁻⁸ Ha. The nonlocal part alone agreed to 6.7 × 10⁻¹⁶ Ha. Keeping the same grid and tightening the independent AO image sum to 10⁻¹² reduced the total matrix discrepancy to 1.51 × 10⁻¹⁴ Ha. This isolates an image cutoff effect. The original loose calculation differed in total energy by up to 1.33 × 10⁻⁸ Ha. At cell precision 10⁻⁸ the clamped/H/D calculation agreed within 5.7 × 10⁻¹² Ha in energy and 6.1 × 10⁻¹¹ eV over all electronic eigenvalues. The test retains both the loose-grid diagnostic and tight-grid comparison.

```sh
python -I -B tests/periodic_stream_test.py
python -I -B tests/separable_ao_test.py --lih
python -I -B tests/periodic_gamma_mpi.py work/input --prepare
mpiexec -np 4 python -I -B tests/periodic_speed_compare.py path/to/previous/bridge work/input-lih.json work/input-layer.json
```

The comparison script runs the previous and current solvers in the same process group, in A–B–B–A order. It times each complete calculation after imports, including preparation and the two isotopes. It compares all bands, total energies, electron counts, RMS radii and integrated density changes. The layer is a synthetic array of hydrogen molecules with an experimental FFT grid. Its timing cannot be substituted for an ice calculation.

## Local measurements on 2026-12-17

The single-node tests used an ARM64 CPU under WSL. The timings are observations on this workstation. The two available OpenCL platforms did not expose FP64 on the local GPU, so the timings here are CPU FP64. No mixed precision, frozen isotope orbitals or mesh reduction was used.

### Previous and updated Γ implementations

Each rank count used one warmed MPI group. The arithmetic means include both isotopes, clamped nuclei and all preparation after imports. Two trials per implementation used A–B–B–A order between the two large ice calculations. The native reciprocal contraction was enabled for the new version. Run the above comparison script against `previous/bridge` in the evidence archive. The archived results use the version in `eight-rank-snapshot`. Neither comparison below used the later streamed Gram shortcut.

| Input | MPI ranks | Previous (s) | Updated (s) | Previous / updated | Max abs. ΔE (Ha) |
| --- | ---: | ---: | ---: | ---: | ---: |
| LiH, GTH-DZVP | 1 | 5.788 | 4.013 | 1.44× | 2.49e-14 |
| LiH, GTH-DZVP | 4 | 3.370 | 1.381 | 2.44× | 3.20e-14 |
| Synthetic hydrogen layer, 128 sites | 1 | 5.985 | 4.914 | 1.22× | 1.42e-14 |
| Synthetic hydrogen layer, 128 sites | 4 | 2.607 | 2.262 | 1.15× | 5.69e-14 |

Going from one to four ranks with the updated implementation gave 2.91× on LiH and 2.17× on the layer. The largest electronic eigenvalue change in these controls was 2.11e-12 eV and the largest shift difference was 6.07e-11 meV. The four-rank AO preparation alone took 1.662 → 0.079 s on LiH and 0.416 → 0.336 s on the layer. Cold-start figures in earlier reports include loading the Python environment. Keep these timing scopes separate.

See the [molecular SCF comparison](aether-scf.md), [moving-geometry study](predictive-scf.md) and [stretched N₂ selected-CI comparison](selected-ci-performance.md) for other solvers. The selected-CI timings compare equal determinant budgets. Both selections stopped at the budget while eligible candidates remained.

### Selecting an MPI rank count

Use a set of trusted standalone outputs from this computer and library environment. Aether records a timing key on new single-job MPI runs. It covers the full input, code, optional native library, Python version, OS, CPU architecture and logical CPU count. Do not mix machines or dependency environments. The key cannot detect thermal throttling or background load. The tool rejects incompatible endpoints and ranks candidates by median `wallSeconds`. This interval includes solver imports and excludes launch of MPI itself. The memory filter multiplies the solver estimate per rank by the rank count. Allow extra system and MPI headroom. It cannot guarantee peak RSS.

```sh
python tools/periodic_rank.py work/ic16.json work/ic16-1.json work/ic16-4.json --cores 4 --ram-mib 8192
```

Add `--execute` to run the selected configuration once. The plan goes to stderr, the new result to stdout. Only CPU radial Γ single points without folding, EPC, edge grids or derivatives are supported. Every candidate must match the input. No expensive calibration is performed automatically. A new input requires new measurements.

To choose a native build and a rank count together, list the absolute paths to trusted builds of the same kernel. Include standalone logs from each build. For example, with a 20,000 MiB budget available to the calculation,

```sh
python tools/periodic_rank.py work/ice-ic-128.json work/performance79/steady.json work/performance80/steady.json \
    --cores 4 --ram-mib 20000 --library "$PWD/work/performance79/release.so" --library "$PWD/work/performance80/release.so"
```

Only builds explicitly listed are eligible in this mode. The planner hashes each file without loading it and groups identical builds by content. A log cannot supply an executable path. Before starting MPI, `--execute` rechecks the input, selected digest and timing key. All matching standalone observations must agree on the band assignment and numerical endpoints. Inspect residual histories and occupied states separately before accepting a new build for research. One sample can be misleading. Prefer repeated measurements under comparable load. The [128-site run](periodic-speed-80.md) illustrates the difference between a local kernel timing and a full calculation.

### Optional paired density build

For large Γ-point calculations, try a second local build with `-DAETHER_PAIRED_ADJOINT=1`. It coalesces two ordered density updates that touch the same z row and y interval. On Arm64 it also adds a complete one-block projection directly to the destination. Both builds use the same ABI. The default remains the original path. The [Ice Ic measurements](periodic-speed-81.md) include a faster partial update and slower complete jobs. Time both builds on the actual machine and keep the one with the lower end-to-end time.

```sh
cc -O3 -ffp-contract=off -fPIC -shared -DAETHER_PAIRED_ADJOINT=1 bridge/gamma_radial.c -o work/gamma_pair.so
AETHER_PREVIOUS_RADIAL_LIBRARY="$PWD/work/gamma_radial.so" AETHER_RADIAL_LIBRARY="$PWD/work/gamma_pair.so" python -I -B tests/axial_pairs_test.py -v
```

Use the two trusted absolute paths as separate `--library` options in the planner above. Only matching measurements are eligible. The native comparison uses the previous library for the Arm64 projection and also checks the density against two unpaired implementations.

Distributed Γ-point FFT runs reuse the verified electron count at the final density. The default `gridReductions: "separate"` retains independent count and energy sums within each step. For screened CPU panels with a distributed FFT, `"gridReductions": "paired"` combines the two scalar sums on trial steps. The first pair must match both separate sums exactly. Confirmation and replay still use separate sums. Compare the full trace, occupied states and elapsed time before adopting this experimental option. Set `AETHER_MPI_PROFILE_ALL=1` with the Ice Ic profiling scripts to inspect collective time on every rank. See the [archived Ice Ic replay](periodic-speed-82.md).

### Sampled overlap and radial field checks

For complete planes a separable AO is a sum of products of x, y and z factors. The grid overlap can therefore be formed from three one-dimensional dot products per term pair. The code dispatches to this operation when the work and workspace estimates favor it, and fuses the complete-basis density evaluation with the local potential pass. Partial planes retain the streamed symmetric rank update. Both routes use the original sampled overlap.

```sh
mpiexec -np 8 python -I -B tests/ice_ic_overlap.py work/ic128.json
mpiexec -np 8 python -I -B tests/ice_ic_field_profile.py work/ic128-4.json
```

The field profile takes the recorded nuclear coefficients and applies each radial map to test their adjoint relation. Its test vector is the radial potential. The isolated timings do not include solving the SCF or measuring an experimental observable.

## Ice Ic with 128 independent quantum nuclei

The local run contains 192 atoms, 512 valence electrons, 384 electronic orbitals at Γ, 128 quantum H or D sites and 15,069,223 quadrature points (247³). The previous resident-orbital implementation alone exceeded the host memory limit for this test, so there is no timing for that baseline. Both measurements below used streamed orbitals and the native radial kernel. Each is one full run of the same input. No translational folding was applied.

| Experiment | MPI ranks | Core ready (s) | Clamped endpoint (s) | H endpoint (s) | All states (s) | With module load (s) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Initial streaming code | 4 | 80.04 | 576.35 | 975.46 | 1258.73 | 1265.53 |
| Distributed FFT, shared initial isotope map | 8 | 46.93 | 334.61 | 743.63 | 1112.61 | 1116.05 |

Times are cumulative from solver entry except the last column, which starts inside the MPI launcher script. The ratio for the complete solver was 1.13×. The clamped phase including setup improved by 241.75 s. Combined H and D updates took 682.38 s on the first run and 778.01 s on the second. They **slowed down**. Replicated FFT work was removed, but this was insufficient to improve both phases on the workstation. These runs differ in rank count, implementation and other workstation activity. Neither isolates parallel scaling. No inference about the cause of the slowdown is justified from the two traces alone.

The audit checked 12 clamped, 8 H and 7 D iterations in each run, the final electronic residuals below 10⁻⁷ Ha and energy differences below 10⁻⁸ Ha. Between runs the maximum absolute difference in energy was 2.342e-11 Ha, in any band 1.756e-12 eV, in nuclear RMS radius 3.664e-15 Å and in the H/D shift 3.908e-11 meV. The agreement tests numerical consistency under a single fixed model. The gap shift remains classified as `unresolved`. No k-point, electronic or nuclear basis, finite-size or experimental convergence is inferred.

Use `four-rank-snapshot/tools/periodic_mpi.py` and `eight-rank-snapshot/tools/periodic_mpi.py` from the verification archive to reproduce the respective code paths. The later one-dimensional overlap contraction is timed separately. To check saved results without rerunning the solver, use

```sh
python -I -B tests/ice_ic_audit.py work/ice-ic-128.json work/ice-full65.json work/ice-full65-8.json
```

### What the last overlap change saves

On the exact same 247³ grid of the 192-atom input, a separate one-shot timing after factor preparation measured only the sampled AO overlap and its MPI reduction. At four ranks this step fell from 19.8165 s to 0.09639 s (205.6×, maximum matrix difference 3.16e-14). At eight ranks the times were 11.8131 and 0.09892 s (119.4×, maximum difference 1.43e-14). The measurements omit density evaluation, the weighted potential and SCF iterations. The new overlap step took slightly longer at eight ranks than at four. A [later four-rank run](periodic-speed-66.md) repeats the complete 128-site job with this change, the distributed FFT, initial isotope reuse and a faster native nuclear field kernel.

### Identical-code parallel scaling

A separate 24-atom Ice Ic control with 16 quantum nuclei and a 125³ grid ran after the large tests. Each rank count was timed once, with one thread per rank. Automatic dispatch used the resident real Γ path. One and four ranks both converged in 11 + 7 + 7 SCF evaluations. Solver time dropped from 23.256 to 6.468 s (3.60×). With input and solver module loading inside the MPI group, time dropped from 26.749 to 9.420 s (2.84×). Maximum energy, band and isotope-shift differences were 9.38e-13 Ha, 1.36e-12 eV and 8.18e-11 meV. A four-rank run forcing streamed orbitals and the new overlap method took 6.713 s and agreed with the automatic four-rank result to within 2e-13 Ha. This is a separate, smaller system.
