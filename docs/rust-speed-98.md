# FP64 Rust kernels for molecular SCF and periodic NEO

Run the commands below from the `source/` directory of the research source archive.

The browser and offline calculation worker use the same embedded WebAssembly module. The desktop Research build uses native Rust for streamed periodic NEO projections. The activation rules, 12-function molecular threshold, CPU thread request, integral screening, basis, grid and convergence criteria are unchanged. See [Rust setup](rust-kernels.md).

## Changes

- Dense Fock construction updates four independent output elements at a time. They share reads of the spin densities. Each individual sum still visits the same integral indices in the same order. This applies to RHF, UHF, the Coulomb part of local exchange, and the molecular NEO electronic step.
- For eightfold-packed integrals, a single pair row is expanded into the existing unused exchange-potential buffer. It feeds both the Coulomb and exchange contractions. The expanded workspace remains quadratic in basis size. There is no second four-index tensor.
- At the periodic Γ point, two adjacent atomic orbitals with the same four axial indices share loads in the potential kernel. Density accumulation combines four such columns only when the four slots inside a column are distinct. Repeated slots take the ordinary path to preserve the addition order. Each output keeps its original eight partial sums and scalar tail.

## Measurements

One Snapdragon X2 Elite X2E88100 Windows machine, Rust 1.100.1, Node 26.13.0 ARM64 and x64 Python. The previous Rust source SHA-256 was `b81ee5a9a4f0829acdccb6141be1707934f21ae8215f07f9370c02f26a405277`. The updated source SHA-256 is `22f5eebfa6583926b4fbd1aedae9b975cb43565bcd1f925c918c524eecb82fe3`. Both versions use FP64 throughout.

Synthetic periodic tiles used matching order-four axial tuples, two warm-up rounds, alternating order and 13 measured batches. Elapsed times below are medians per call, including clearing the output. Each array was bitwise identical to the previous native kernel. A separate dense NumPy contraction also checked the potential and its adjoint, including short tails and duplicate indices.

| Atomic orbitals × rows | Potential before → after (ms) | Density before → after (ms) |
| --- | ---: | ---: |
| 32 × 64 | 0.0812 → 0.0736 | 0.1143 → 0.1078 |
| 64 × 121 | 0.3681 → 0.3381 | 0.5790 → 0.4844 |
| 96 × 128 | 0.8047 → 0.7249 | 1.1106 → 0.9858 |

The molecular test compares every Fock element with the JavaScript fallback using deterministic, nonsymmetric trial matrices. It covers both spins, local exchange, packed integrals and row remainders. Seven paired rounds compared the previous and current WebAssembly versions. For example, 36-function dense RHF took 1.269 → 0.788 ms per Fock build and UHF took 1.422 → 1.071 ms. The 65-function packed RHF and UHF kernels both measured 1.30× in this run.

Full RHF calculations with an energy tolerance of 10⁻¹¹ Ha reproduced the total energy, all SCF energies, orbital coefficients, charges, dipole magnitude and restart densities exactly. The elapsed medians include integral construction and analysis within `Chem.run`.

| Molecule | Basis | Before (ms) | After (ms) |
| --- | --- | ---: | ---: |
| Water | 6-31G | 8.38 | 7.79 |
| Ammonia | 6-31G | 17.94 | 12.21 |
| Carbon dioxide | 3-21G | 36.19 | 29.33 |
| Benzene | STO-3G | 279.03 | 662.77 |

Background load varied substantially. These timings describe one session. Benzene was slower and the tile improvements cannot be extrapolated to an entire crystal job.

### Periodic LiH and LiD

The full `tests/rust-lih.json` job uses an eight-atom cell, four quantum sites, GTH-DZVP, an 81³ mesh, one Γ point, one worker and a 10⁻⁸ Ha SCF tolerance. Each job completed the clamped, H and D stages in 9, 7 and 6 cycles with 23 Rust tile calls. The gap difference was 58.75402958699305 meV for both builds. The complete three-state records had the same SHA-256 digest, `c51d6b9b2b062dcdf4d2292c241d0f23a2337bc5000e8505a13fb3ad80fb9b20`.

## Reproduction

Use a trusted copy of the previous binding and native library built for the same host. Omitting the previous build compares the Fock results with JavaScript and the periodic kernels with NumPy. Set `OPENBLAS_NUM_THREADS=1` and `OMP_NUM_THREADS=1` for the native checks.

```sh
python tools/build_rust.py --wasm
node tests/rust-speed-98.cjs previous/rust-kernels.js --scf
python tests/rust-speed-98.py current/aether.dll --previous previous/aether.dll --repeats 13
```

For the full periodic comparison use the same C radial library and one worker for both runs. Follow the [periodic reproduction procedure](rust-kernels.md#reproduction), setting `AETHER_RUST_LIBRARY` to each version in turn and comparing with `--compare`. The state digest includes the clamped, H and D traces. Numerical agreement here measures implementation consistency. Model accuracy and convergence with respect to the physical inputs require separate tests.
