# Coupled molecular NEO-HF and isotope scans

The [moving-centre follow-up](neo-moving.md) tests reuse of individual integrals and the RHF operator across scan points. See also the [NEO-DFT ground state](neo-dft-fast.md) and [time-dependent response](neo-td-fast.md) for separate checks on electronic excitation energies.

The [worked example](molecules.md#what-changes-along-a-proton-coordinate) uses the public Python interface. It compares H and D at each geometry. The isotope difference is **E(D) − E(H)**, in hartrees. All nuclei outside the selected sites remain fixed.

## What changes in the solver

The reference calculation places the selected hydrogens at fixed positions. The coupled calculation represents each of them by a quantum wavefunction. Updating all electrons to full convergence after every small change to a nuclear wavefunction can be costly.

1. The predictor uses one direct inversion in the iterative subspace (DIIS) step for the electronic and nuclear Fock matrices together. The error vector concatenates their commutators with the density and overlap matrices.
2. The electron–nucleus block stores one value for each pair of triangular basis indices. Packed matrix products count off-diagonal terms twice for symmetric densities. This uses integral symmetry without a density-fitting approximation.
3. The ordinary electronic solver checks the proposed state. To accept it, the change in energy must be below 10⁻¹¹ Ha. The electronic gradient, density change and unmixed nuclear residual must each be below 10⁻⁸. A rejected proposal restarts from the original reference. An SCF solution can still belong to a different electronic branch.
4. An isotope pair shares its geometry, clamped reference and eligible electronic operator. A verified H density can seed the D predictor. Nuclear functions and mass-dependent integrals are rebuilt. Each scan worker can also project the occupied clamped orbitals onto the next geometry. Displacements of 0.5 bohr or more and poorly projected occupied spaces use a fresh guess. `reuse=False` disables the cross-geometry projection. H/D sharing within a point remains enabled.
5. The usual clamped reference energy is part of the output. It is fully converged even when only a few SCF iterations would suffice to initialize the coupled solve. The accelerated predictor targets closed-shell, fixed-geometry NEO-HF with up to four PB4-D H/D sites and enough memory. This comparison does not extend to NEO-DFT, correlation or gradients.

## Complete calls on one CPU thread

The comparator is the [public source revision](https://github.com/acdac318/Aether/tree/9dbc17c561e10800f65b5dbd4a827dfd099e3a97) with `nuclearMixer="damped"`. The candidate uses `projected`. After a warm-up per solver, the order alternates across three timed trials. Each call includes geometry setup, integral generation, clamped and coupled SCF, final checks and nuclear profiles. Cached modules are reused. The timer excludes interpreter launch, environment import and serialization to disk.

Linux on ARM64, Python 3.12.15 and PySCF 2.15.1. Median wall times in milliseconds. This shared workstation was busy, so the ratios describe this run only.

| System | Basis | Damped | Candidate | Ratio |
| --- | --- | ---: | ---: | ---: |
| H₂O | STO-3G | 303.3 | 102.9 | 2.95× |
| H₂O | 6-31G | 384.0 | 101.7 | 3.77× |
| H₂O | cc-pVDZ | 671.7 | 211.8 | 3.17× |
| D₂O | cc-pVDZ | 620.3 | 184.6 | 3.36× |
| LiH | 6-31G | 240.9 | 92.1 | 2.61× |
| LiD | 6-31G | 292.2 | 95.3 | 3.07× |
| HF | 6-31G | 543.3 | 175.0 | 3.11× |
| Water dimer · one quantum H | cc-pVDZ | 3871.6 | 1024.9 | 3.78× |
| Malonaldehyde · one quantum H | 6-31G | 5246.3 | 1442.1 | 3.64× |

[All nine Linux cases](neo102-linux.json) include raw times, energies, coordinates, quantum sites, residuals and solver traces. All nine used the full verification step. The largest total-energy difference was 5.83 × 10⁻¹³ Ha. The four entries per solver in `maxAbsErrors` measure the total energy (Ha), clamped energy (Ha), nuclear RMS width (Å) and absolute normalization error. A separate [Windows run](neo102.json) includes a development version as an additional comparator. The Windows STO-3G water candidate was stopped after one slow trial. Its time is unsuitable for a median comparison.

## Scan tests

The [eight-point malonaldehyde scan](neo102-enol.json) moves one quantum hydrogen between the two oxygen atoms at fixed heavy-atom coordinates. All 16 calculations use 6-31G. Times include returning the H and D results and the isotope difference at every geometry.

| Linux ARM64, 6-31G | Elapsed seconds | Ratio to independent calls | Largest error in E(D) − E(H), Ha |
| --- | ---: | ---: | ---: |
| Independent damped calculations | 123.92 | 1.00× | Reference |
| H/D pair per structure | 9.81 | 12.63× | 7.39 × 10⁻¹³ |
| Pair plus orbital projection between structures | 4.89 | 25.35× | 6.26 × 10⁻¹³ |
| Pair plus projection, four processes | 10.18 | 12.18× | 3.98 × 10⁻¹³ |

This is a workflow comparison. Both sharing and the solver change contribute. A four-process run starts four separate workers and divides the path into chunks. The first point in each chunk needs its own starting state. On a shared machine, CPU contention and startup time can outweigh the benefit of concurrency.

The [four-point water scan](neo102-scan.json) took 53.79 s for eight independent damped calls on Windows and 14.61 s for four isotope pairs on one worker. Adding projection took 19.00 s. Four workers took 25.04 s including process launch. Use one worker for small scans and benchmark projection on your own path.

The [cc-pVDZ check](neo102-cc.json) uses the **two endpoints** of the malonaldehyde path, four isotope calculations in all. This is a separate check of the larger, 90-electronic-function solver. The independent calls took 279.86 s. The paired run with one worker and cross-geometry projection disabled took 13.67 s (20.47×). Its largest isotope-difference error was 5.12 × 10⁻¹³ Ha. The endpoints are 0.48 Å apart, beyond the projection safeguard. Enabling projection therefore still starts a fresh reference at the second point. The small timing difference between those two runs measures variability.

## Energy-only check

The [energy-only example](molecules.md#when-only-the-energy-matters) uses a separate path for fixed-geometry NEO-HF. A fresh start takes four electronic steps with clamped nuclei. This intermediate density is a guess. No clamped energy or density profile is reported. The solver mixes orthonormal electronic and nuclear residuals, then checks the unshifted product with the original eightfold-symmetric electronic integrals. An unsuccessful predictor restarts with a full clamped solve. Inspect `solver` for `joint-verified` or `full-restart`.

Neighboring frames can share the previous H occupied subspace after projection and the nuclear coefficients in the translated H basis. D starts from the electronic solution of H at its own geometry. Its nuclear basis, nuclear density and mixed integrals are rebuilt. The overlap check protects continuity with the starting state. On a near-degenerate path compare cold starts and alternative occupations before assigning a state.

Use [the supplied reference inputs](../source/tests/neo_lab102.json) for this separate test. These include different LiH and HF distances and a different malonaldehyde geometry from the timing tables above. The comparison uses 13 single points and two eight-geometry H/D scans. Each reference value comes from a damped Aether calculation, so the test measures numerical agreement within one theory. Its elapsed times must not be divided by timings recorded on another computer.

~~~sh
python source/tests/neo_lab102.py --output verification.json
~~~

All 45 calculated energies passed the independent final product check without a restart. The largest deviation from the supplied energies was 2.39 × 10⁻¹² Ha. The largest deviation in a D minus H difference over the 16 isotope pairs was 6.83 × 10⁻¹³ Ha. This includes a four-site water tetramer and all eight proton positions in each of the 6-31G and cc-pVDZ malonaldehyde scans.

[Calculated energies and residuals](neo-lab-results.json) · [Verification script](../source/tests/neo_lab102.py)

### Same-host comparison on the supplied geometries

The [timing driver](../source/tests/neo_lab_timing.py) rotates three solvers on one Linux ARM64 CPU thread. Times in milliseconds are medians of three trials per solver after one warm-up. No previous molecule, integral table or energy was retained. The host was shared and busy. The [full record](neo-lab-timing.json) includes individual times, energies and errors.

| System | Basis | Public damped | Experimental energy | Verified energy | Public / verified |
| --- | --- | ---: | ---: | ---: | ---: |
| H₂O | STO-3G | 949.8 | 99.4 | 124.4 | 7.64× |
| H₂O | 6-31G | 1193.8 | 51.1 | 174.4 | 6.85× |
| H₂O | cc-pVDZ | 409.3 | 38.5 | 58.1 | 7.05× |
| D₂O | cc-pVDZ | 1788.7 | 247.8 | 286.1 | 6.25× |
| LiH | 6-31G | 770.2 | 64.5 | 95.5 | 8.06× |
| LiD | 6-31G | 782.7 | 63.4 | 78.8 | 9.93× |
| HF | 6-31G | 872.0 | 68.6 | 94.7 | 9.21× |

These are times to obtain the total energy. The public route also generates a clamped reference and spatial profiles. This ratio therefore combines fewer requested outputs with solver changes. The supplied experimental solver was faster than the verified energy path in all seven cases. Its small-system benchmark uses the original clamped guess and a different stopping rule. The Aether path includes the final unshifted checks described above.

Run `python source/tests/neo_lab_timing.py --public "$BASE" --output timing.json` for the two Aether versions. To include the external experimental solver, pass `--lab` with a trusted copy of lab.py (SHA-256 `9fa9816f0b3b2d730ffed83175efdc1e7e859d441ab10be968b3ce47e1bb8684`). That file is separate from the software distribution.

## Repeat the comparison

Install the candidate in a clean environment. Supply a separate trusted checkout of the public revision as `BASE`. The timing driver runs the Python files in that checkout. OpenBLAS on the tested ARM64 host used `OPENBLAS_CORETYPE=ARMV8`.

~~~sh
BASE=/path/to/old/Aether/source/bridge
python source/tests/neo102.py --public "$BASE" --output single.json
python source/tests/neo102.py --public "$BASE" --scan water --basis sto-3g --points 4 --output water.json
python source/tests/neo102.py --public "$BASE" --scan enol --basis 6-31g --points 8 --output enol.json
python source/tests/neo102.py --public "$BASE" --scan enol --basis cc-pvdz --scan-memory-mb 2048 --points 2 --output cc.json
~~~

The enol and water cluster coordinates are timing fixtures. They are not relaxed structures or evidence for a physical reaction barrier. The scan driver times each configuration once and includes worker startup. Its one-worker and multiprocess results are separate from the single-call medians.
