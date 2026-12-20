# Molecular SCF in the Web and offline workers

Run the commands below from the `source/` directory of the research source archive.

The shared worker now uses Rust compiled to WebAssembly for shell-pair electron repulsion integrals, orbital rotations and density reconstruction, DIIS residuals, and local exchange on a molecular grid. Each calculation still prepares its own integrals and converges from the usual atomic guess. The quick tests below use real molecular geometries. No saved SCF solution or cached result enters a timing.

## Complete calculation

All times are elapsed milliseconds. The baseline used the preceding Web worker, including its existing Rust Fock kernel. Each timed call to `Chem.run` starts from coordinates and includes AO assembly, symmetry, SCF, electronic checks, orbitals, dipole and populations. It excludes startup, script loading, JIT warm-up, queueing, rendering, file I/O and the additional test assertions. These results concern one Windows ARM64 machine with Node v26.13.0. They do not measure a separate Python or periodic engine.

| System | Method | Basis | AO | Cycles | Previous | Current | Ratio |
|---|---|---|---:|---:|---:|---:|---:|
| LiH | RHF | STO-3G | 6 | 9 | 1.769 | 0.671 | 2.63× |
| H₂O | RHF | STO-3G | 7 | 7 | 1.944 | 0.751 | 2.59× |
| N₂ | RHF | STO-3G | 10 | 5 | 3.414 | 1.354 | 2.52× |
| O₂ triplet | UHF | STO-3G | 10 | 8 | 3.589 | 1.961 | 1.83× |
| NO doublet | UHF | STO-3G | 10 | 32 | 7.307 | 3.397 | 2.15× |
| H₂O | RHF | 6-31G | 13 | 12 | 5.825 | 2.796 | 2.08× |
| CO₂ | RHF | STO-3G | 15 | 9 | 9.502 | 5.157 | 1.84× |
| Ethanol | RHF | STO-3G | 21 | 13 | 55.557 | 25.982 | 2.14× |
| H₂O | LDA-X | STO-3G | 7 | 7 | 285.307 | 181.948 | 1.57× |
| H₂O | LDA-X | 6-31G | 13 | 10 | 961.581 | 447.535 | 2.15× |

The seven measured rounds rotated the order of the variants. RHF and UHF used three warm-up rounds, LDA-X one. For HF inputs below 12 AOs each sample averaged three full calls. All other samples used one call each. The ratios divide the two medians. Some times varied considerably with system load. No approximation, screening threshold, basis, iteration limit or convergence tolerance changed.

## Which stages benefit?

Each column below reports the full runtime with a subset of the changes. The JavaScript changes include lazy evaluation of Schwarz bounds, reuse of Gaussian moments, reuse of atomic p-shell radial factors, and an incremental DIIS Gram matrix. The existing Rust Fock selection remains enabled throughout. The ERI column adds only Rust shell contractions. The SCF column instead adds Rust orbital solutions and DIIS commutators. The final column uses both.

| Input | JavaScript changes | Plus ERI | Plus SCF | Both |
|---|---:|---:|---:|---:|
| LiH | 1.109 | 0.810 | 0.973 | 0.671 |
| H₂O | 1.474 | 0.834 | 1.154 | 0.751 |
| N₂ | 2.448 | 1.367 | 2.114 | 1.354 |
| O₂ | 2.965 | 2.074 | 3.364 | 1.961 |
| NO | 5.747 | 3.959 | 4.999 | 3.397 |
| H₂O, 6-31G | 4.336 | 2.802 | 4.014 | 2.796 |
| CO₂ | 9.036 | 5.539 | 8.660 | 5.157 |
| Ethanol | 56.571 | 27.760 | 54.234 | 25.982 |

Ethanol illustrates why a whole-call comparison matters. The JavaScript changes alone gave no time benefit. The integral stage fell from 50.137 to 22.241 ms with all changes, while SCF fell from 5.365 to 3.519 ms. For NO, the 32 iterations made SCF itself significant. Its SCF time fell from 3.793 to 2.062 ms. O₂ with only the Rust orbital and commutator changes showed a slower full call despite a shorter SCF stage. The median of a sum can differ from the sum of the medians.

The LDA-X cases used three variants. The JavaScript changes alone took 282.165 and 934.245 ms, respectively. With all changes the grid and SCF stage fell from 283.837 to 181.118 ms on STO-3G and from 957.819 to 445.332 ms on 6-31G. The LDA-X test did not separately isolate the grid from the other Rust changes.

## Numerical safeguards

* The first member of a shell-pair group supplies a lower bound on its largest Schwarz factor. If the smallest lower bound squared clears the threshold, every block would pass. Otherwise the original full maxima are evaluated before screening. The diagonal of a single-member group is reused directly.
* The recurrence for each primitive quartet uses the existing Boys table, derivative order and FP64 summation order. Sparse Hermite columns are packed once per build and shared across blocks. No second four-index tensor is stored.
* Jacobi rotations retain pivot order, stopping test, eigenvalue tie order, spin-dependent mixing and density accumulation order. The DIIS ring updates only the correlations involving the newest residual. The residuals in retained slots are unchanged after a restart or a singular prefix removal.
* The grid resides in private Wasm memory throughout the SCF. An early experiment with the compiler's cube root changed a nitrogen energy by 2.84 × 10⁻¹⁴ Ha. The selected path imports the host's `Math.cbrt` explicitly. Fewer than five AOs, unavailable Wasm or unsuccessful allocation use the JavaScript implementations.
* In 22 inputs the test checked byte identity of ERI, overlap, core, kinetic and attraction arrays and exact agreement of the dipole matrices, energy trace, returned orbitals, density matrices, charges and spin populations. Additional cases covered broken-symmetry UHF, non-axis-aligned nitrogen, p-shell rotations, distant screened blocks and an embedding with damping, level shift and a short DIIS history. This validates numerical preservation in the tested environment. It does not establish experimental accuracy.

## Reproduce

Run these commands in the folder containing `src` and `tests`. The previous directory must be trusted and contain its own `chem.js` and embedded `rust-kernels.js`. The archived comparison used the local batch 98 source with the prior generation's numerical improvements. Omitting the directory instead tests the current JavaScript fallback against the current Wasm code.

```sh
node tests/web-speed-100.cjs --check
node tests/web-speed-100.cjs --previous /path/to/previous/src --stages --repeats 7 --output web-scfs.json
```

The JSON includes every timed call group, its coordinates, SCF method, multiplicity, basis, energy, AO count, and the elapsed, integral and SCF timings. The shipped module runs without a compiler. To rebuild the embedded payload from `rust/lib.rs` and `rust/web_scf.rs`, use `python tools/build_rust.py --wasm` with the wasm32-unknown-unknown target installed.
