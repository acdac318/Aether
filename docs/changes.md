# Aether releases

## 0.5.1rc1 · local release candidate

- Exposes the offline workspace source and an auditable build, plus its English errors and translations.
- Ships the benchmark index, source measurements, numerical checks and the reproducibility files for the periodic isotope study.
- Separates optional Qiskit and Aer tests from the core installation.
- Rechecks the occupied state and the unshifted orbital gradient after a narrowly failed SCF verification. Preserves the original thresholds and iteration budget. See the [independent Psi4 comparison](validation.md#check-the-state-after-scf).
- Adds guarded coupled electronic and nuclear updates, packed electron–nucleus integrals, H/D reuse and ordered molecular NEO-HF scans. Includes the CPU and Rust paths described in the [numerical notes](hf101.md).
- Adds [energy-only calculations](neo-scan.md#energy-only-check) for repeated H/D scans when the clamped reference and spatial profiles are not required.
- Adds opt-in [scan options](neo-moving.md#shared-fixed-block-forked-workers-and-energy-acceptance): a fixed-centre integral block shared by all workers, forked workers on POSIX and an energy acceptance for energy-only scans. Defaults are unchanged.
- Uses the unambiguous Python import `aether_research`. The short import remains a compatibility alias for existing scripts. Install from this repository.

## 0.5.0 · manuscript study

The publication measurements refer to the archived calculation code and records in [the paper directory](../source/paper/README.md). Their version labels are preserved. The public source tree has evolved since those runs. A matching version string alone cannot identify the original files.

For a new study, record the Git commit, solver configuration, environment and input hashes. If using a downloaded archive, retain the archive checksum.
