# Faster H/D scans with moving atoms

`neo_scan` identifies atoms whose Cartesian coordinates stay identical in a worker's part of a scan. It reuses their electronic repulsion integrals and the corresponding Coulomb and exchange matrix elements. Each isotope still has its own mass, nuclear basis and electron–nucleus integrals.

```python
import aether_research as ae

def water(x):
    return [dict(el="H",x=x,y=0,z=.58), dict(el="O",x=0,y=0,z=0),
            dict(el="H",x=-.76,y=0,z=.58)]

frames = [water(x) for x in (.76,.78,.80)]
scan = ae.neo_scan(frames, sites=[1], basis="cc-pvdz", energy_only=True,
                   predictor="relaxed", integral_reuse=True)
for p in scan["points"]:
    print(p["index"], p["neo"]["deltaEnergyHa"], p.get("integrals"))
```

Site numbers start at one. Use the same atom order, element labels, basis and charge throughout. The original atom order is restored before returning coordinates and nuclear profiles. Set `energy_only=False` and leave `predictor="auto"` for a converged clamped reference, nuclear densities and energy decomposition. For more than one process, call the scan inside a Python main guard. The memory budget and OpenMP thread count apply to each process.

## How to check reuse

The internal basis places fixed centres first. A sorted four-index integral and the three pairings needed for the closed-shell Fock map share their largest index. When an atom moves, the algorithm updates the suffix of both packed arrays by shell blocks. It retains all integrals, including small nonzero values. This uses double precision without density fitting. There is no global geometry cache. Two workers never share mutable integral arrays.

- The first point of each worker builds the complete packed arrays. Subsequent points report `integrals.reused` and `integrals.updated` as counts of packed entries. Changing the fixed coordinates or basis invalidates the reuse check. Scans with fewer than 14 electronic orbitals or less than 70% of orbitals on fixed centres use a full build.
- The desktop Rust kernel permutes and combines each group of electronic integrals in place. `packingBackend` reports `rust` or `numpy`. A standalone Python installation works without the native library. For an explicit comparison use the matching local build in `AETHER_RUST_LIBRARY` and set `AETHER_RUST=off` for the NumPy reference.
- `integral_reuse=False` disables the integral cache independently of the orbital predictor. `reuse=False` disables cross-geometry guesses and defaults to no integral cache. Orbital projection, nuclear seeds and inherited response differences are discarded for a displacement of at least 0.5 bohr or a poor occupied-subspace projection.
- For one quantum site the energy-only relaxed predictor minimizes the nuclear orbital for each electronic density. It extrapolates only the electronic operator, using up to 16 previous response differences in a symmetric orthogonal basis. A steep increase in the residual discards the transferred differences. The previous D minus H density rotates the occupied H orbitals to initialize D. Reorthogonalization preserves the electron count. `predictor="auto"` uses this route for eligible cached scans with at least 36 orbitals and one quantum site. `predictor="joint"` uses the simultaneous electronic and nuclear predictor.
- Both energy predictors finish with the unextrapolated Fock matrix from the original packed integrals, a new diagonalization and checks on the electronic gap, occupied subspace, density change, nuclear residual and energy change. A rejected proposal triggers a complete reference calculation. The result field `solver="joint-verified"` denotes the final coupled check. Each isotope records the predictor actually used. This test checks a stationary product state. Near a crossing, compare cold starts and alternative occupations before assigning an electronic state.

## Malonaldehyde timing study

The [input](../source/tests/neo_lab102.json) displaces hydrogen 6 along eight positions with the other eight atoms held fixed. Each timing includes all 16 H/D energies. These coordinates test the software and have no relaxed barrier interpretation. The machine was a shared Linux ARM64 host running Python 3.12.15 and PySCF 2.15.1. Each process used one thread and 3072 MB. Worker launch is included. Each candidate entry is the median of three complete scans. The public damped reference was measured once for each basis. Its output also includes clamped energies and nuclear profiles, so the ratios describe elapsed time to obtain H/D energies.

| Basis | Public damped (s) | Joint, one process (s) | Relaxed, one process (s) | Relaxed, four processes (s) | Public / four |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6-31G | 24.200 | 3.482 | 3.339 | 3.285 | 7.37× |
| cc-pVDZ | 362.669 | 15.446 | 13.001 | 7.379 | 49.15× |

For cc-pVDZ the single-worker relaxed run reused 6,681,340 of 8,386,560 packed entries after the first frame. Fock builds fell from 419 for joint prediction to 290 for relaxed prediction. Four workers performed 325 builds because each started its own segment. At 6-31G those counts were 354, 252 and 287. The cc-pVDZ relaxed single-process runs took 20.449, 11.550 and 13.001 s. The four-process runs took 7.651, 7.379 and 6.788 s. Host load varied substantially. Switching from one to four workers reduced median elapsed time by a factor of 1.76 on cc-pVDZ and 1.02 on 6-31G.

All 32 H and D energies per variant were checked against both the supplied reference and the locally rerun damped solver. Across the new runs, the maximum difference from the local reference was below 1.20 × 10⁻¹² Ha for an energy and 9.10 × 10⁻¹³ Ha for a D minus H difference. No energy correction was applied.

[Timings, residuals, raw energy comparisons and separate DFT and response tests](neo103.json)

## What changed since the experimental solver

The supplied v2 snapshot was also rerun on this host. Its `all` configuration used a MINAO guess, 16 transferred differences and a direct isotope density correction. On one process it took 3.228 s at 6-31G and 15.745 s at cc-pVDZ (one run each). Its four-process medians were 2.444 s and 6.727 s. The largest observed absolute deviation from the local damped energies was 1.63 × 10⁻¹⁰ Ha or less. The experimental four-process code was faster than the integrated route on this machine.

The experimental Linux code shares the initial fixed block by forking and stops at a maximum absolute commutator element of 3 × 10⁻⁶ and an energy change below 10⁻⁹ Ha. The integrated path measured here spawned independent workers for portability, kept the four-step clamped guess and checked the final product with a new Fock build. On cc-pVDZ the experimental four-process path used 150 Fock builds and the integrated path used 325. Timings from the two paths therefore include different work. The previous Aether energy-only solver on the same host took 14.753 s on cc-pVDZ in one process (one observation). The public damped baseline gives a larger speed ratio than this incremental change.

On Windows the Rust permutation step alone took 8.73 ms for 90 orbitals and 1.89 ms for the 85-fixed-orbital suffix, compared to 171.48 ms and 30.50 ms in NumPy. Both transformations were elementwise identical for all six tested sizes and offsets. These are isolated transformation timings on random double-precision arrays, separate from the Linux workflow timings.

## Shared fixed block, forked workers and energy acceptance

### Run a scan from the desktop

In the Research edition, open **Calculate → Isotope effects and proton transfer → Study → NEO-HF · H/D distance scan**. Another route is **Quantum nuclei & excited states → NEO-HF**. Choose your hydrogen sites, the atom pair and the distances in ångströms. Run locally and open the task for the results. The standard scan checks the converged state at every point. Keep this setting when comparing isotope shifts or inspecting a new system. Numerical convergence alone does not establish physical convergence.

### Automatic reuse and explicit controls

The default in 0.5.1rc3 uses the same state acceptance test as the previous release. Only scheduling and reuse have changed. For a portable first run, call `ae.neo_scan(frames, sites=[1], workers=2, energy_only=True)` inside a Python main guard. The result records `startMethod`, `sharedFixed`, `shareReason` and any `recovery`.

- Parallel energy scans with integral reuse automatically share the raw and packed fixed-centre blocks when every chunk preserves the same fixed atoms and ordering, the basis has at least 14 orbitals, at least 70% are fixed, and memory permits. Workers read those arrays and build their own moving rows. Set `share_fixed=False` for private arrays. Setting it to `True` requests the global fixed ordering even for short chunks, subject to the size and memory checks.
- Linux energy scans may use fork when the caller has a single thread and assigns one core per worker. Aether checks native threads before creating the pool. Set `start_method="spawn"` to disable this. Explicit fork requires a single-threaded Linux parent. On Linux with spawn, allow space in `/dev/shm` for two arrays, about 102 MiB for 85 fixed orbitals.
- Windows launches each worker in a fresh interpreter without running the calling script again. If a worker exits abnormally, only its chunk is retried once, with private integrals, one core and native Rust acceleration disabled. The scan records the exit code, stage and affected chunk. Invalid inputs, nonconvergence and repeated exits stop the scan.
- `energy_options=dict(accept="energy")` changes what the verification pass must show when only the energy is used. The predictor hands over once its residual is below 10⁻⁶. The pass still contracts the original integrals and diagonalizes afresh. It requires an energy change below 10⁻¹¹ Ha from the last predictor step, a residual below 10⁻⁵, and the gap and occupied-space overlap as before. If the energy has not settled, the pass counts as an ordinary step and the hand-over residual is tightened, at most three times. The energy error is second order in the residual. The density is converged to about 10⁻⁶ only. Keep the default for nuclear profiles and anything else derived from the density. Each result records `acceptance` and `verificationRetries`. `neo_energy` takes the same argument.

The [driver](../source/tests/neo_scan104.py) alternates the default call with every option inside each trial, on the eight malonaldehyde frames above. The table gives median seconds of five complete scans with four workers and the ratio to the default of the same run. The host was Linux x86-64 with four virtual CPUs, Python 3.12.3 and PySCF 2.15.1, one thread and 3072 MB per worker. Its speed drifted between trials, so the ratios describe these runs only.

| Basis | Default (s) | Shared block | Fork | Shared block and fork | With energy acceptance |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6-31G | 2.074 | 1.475 (1.41×) | 0.991 (2.09×) | 0.627 (3.31×) | 0.550 (3.77×) |
| cc-pVDZ | 3.386 | 3.149 (1.08×) | 2.921 (1.16×) | 2.398 (1.41×) | 1.911 (1.77×) |

With one worker only the acceptance applies. It changed the median from 1.463 s to 1.295 s for 6-31G (1.13×) and from 5.788 s to 5.018 s for cc-pVDZ (1.15×). Fock builds fell from 324 to 207 for cc-pVDZ with four workers and from 284 to 172 with one. At 6-31G the counts were 285 to 183 and 249 to 143.

Every H and D energy passed its verification pass without a retry. The largest deviation from the supplied reference was 2.67 × 10⁻¹² Ha for an energy and 1.02 × 10⁻¹² Ha for a D minus H difference. Against the default call of the same trial the largest deviations were 5.12 × 10⁻¹³ Ha and 6.82 × 10⁻¹³ Ha.

[Timings, Fock builds and energy comparisons](neo104.json)

## Reproduction

Run in the directory containing `tests` after installing the candidate. BASE points to the trusted public revision 9dbc17c561e10800f65b5dbd4a827dfd099e3a97. The reference script executes that revision. On the ARM64 host the benchmark used `OPENBLAS_CORETYPE=ARMV8`.

```sh
python tests/neo_rigid_test.py
python tests/neo_rust103.py
for b in 6-31g cc-pvdz; do
  python tests/neo_scan103.py --public "$BASE/source/bridge" --basis "$b" --output "ref-$b.json"
  for i in 1 2 3; do
    python tests/neo_scan103.py --reference "ref-$b.json" --basis "$b" --output "joint-$i-$b.json" --predictor joint
    python tests/neo_scan103.py --reference "ref-$b.json" --basis "$b" --output "one-$i-$b.json" --predictor auto
    python tests/neo_scan103.py --reference "ref-$b.json" --basis "$b" --output "four-$i-$b.json" --predictor auto --workers 4
  done
done
```

For the scan options run the checks and the paired timing on one host. The archived record lists the four reports under `runs`.

```sh
python tests/neo_scan_options_test.py
python tests/neo104_record_test.py
for b in 6-31g cc-pvdz; do
  for w in 4 1; do
    python tests/neo_scan104.py --basis "$b" --workers "$w" --trials 5 --output "options-$b-$w.json"
  done
done
```

The [NEO-DFT predictor](neo-dft-fast.md) and [NEO-TDDFT response](neo-td-fast.md) have separate controls and validation. Run `python tests/neo_pipeline103.py --output combined.json` for the complete water dimer NEO-TDDFT comparison.
