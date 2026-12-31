# Aether releases

## 0.5.1rc4 · molecular and periodic calculations

- Geometry optimization now uses a shared coordinate solver, accepted-step tracking and force checks. Browser calculations can use WebAssembly gradients. The research worker reuses checked electronic states across compatible geometries.
- Molecular NEO reuses accepted EPC evaluations. Periodic NEO reuses response information across compatible strains and supports explicit fractional occupations.
- The molecular job driver retries a failed fitted SCF or gradient from the original geometry with conventional integrals when no external checkpoint session is active. It records the actual integral method.

- Adds `"integrals":"fitted"` for RHF, UHF, RKS, UKS and MP2 jobs. Single points, gradients, geometry optimization, frequencies and excited states share one set of three-index integrals. See [timings, agreement and limits](fitted-core.md). The default keeps conventional integrals.
- Optional [Rust kernels](fitted-core.md#optional-native-kernels) speed up the integrals and the DFT grid. The route also runs with NumPy alone.

## 0.5.1rc3 · desktop H/D scans

- Run [NEO-HF distance scans](neo-moving.md#run-a-scan-from-the-desktop) from the Research desktop workspace. Compare H and D for each distance, save the calculation and reopen the task.
- Automatically reuse common fixed-centre integrals on eligible parallel energy scans. State verification remains the default. The less stringent energy acceptance criterion is opt-in.
- Isolate Windows workers from the calling script, report abnormal exits and retry an affected chunk once. Linux checks for native threads before using fork.

## 0.5.1rc2 · molecular isotope scans

- Adds three optional [NEO-HF scan settings](neo-moving.md#shared-fixed-block-forked-workers-and-energy-acceptance). Workers can share fixed-centre integrals. Single-threaded POSIX callers can also choose forked workers. The default still uses spawn and checks the converged state.
- Offers an energy-only acceptance criterion for scans that use only total energies. Keep the default state criterion for densities and derived properties.
- Includes [paired timings and numerical checks](neo104.json) for all three settings with one and four workers.

## 0.5.1rc1 · initial release candidate

- Exposes the offline workspace source and an auditable build, plus its English errors and translations.
- Ships the benchmark index, source measurements, numerical checks and the reproducibility files for the periodic isotope study.
- Separates optional Qiskit and Aer tests from the core installation.
- Rechecks the occupied state and the unshifted orbital gradient after a narrowly failed SCF verification. Preserves the original thresholds and iteration budget. See the [independent Psi4 comparison](validation.md#check-the-state-after-scf).
- Adds guarded coupled electronic and nuclear updates, packed electron–nucleus integrals, H/D reuse and ordered molecular NEO-HF scans. Includes the CPU and Rust paths described in the [numerical notes](hf101.md).
- Adds [energy-only calculations](neo-scan.md#energy-only-check) for repeated H/D scans when the clamped reference and spatial profiles are not required.
- Uses the unambiguous Python import `aether_research`. The short import remains a compatibility alias for existing scripts. Install from this repository.

## 0.5.0 · manuscript study

The publication measurements refer to the archived calculation code and records in [the paper directory](../source/paper/README.md). Their version labels are preserved. The public source tree has evolved since those runs. A matching version string alone cannot identify the original files.

For a new study, record the Git commit, solver configuration, environment and input hashes. If using a downloaded archive, retain the archive checksum.
