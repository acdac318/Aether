# How the local molecular comparison runs

Run the commands below from the `source/` directory of the research source archive.

The web and desktop workspaces share a calculation worker. Open a molecule, choose **Workflows → Compare classical and quantum methods**, then select a basis and a closed-shell active space. The reported difference from RHF is a correlation energy. The difference from CASCI tests the active-space solver. To check a truncation, select **Expand and check** and enter nested pairs of electron and orbital counts. For LiH in STO-3G, try 2/2 initially and add 2/4, 2/5, 4/6. The last space includes all electrons and orbitals. This comparison still uses a finite basis.

## Where the time went

* Build the AO integrals and reference orbitals once. Reuse them for MP2, all active transformations and both quantum algorithms.
* The Rust worker builds a dense determinant matrix and performs symmetric tridiagonalization followed by a Sturm search. JavaScript handles matrices below dimension 16 and browsers that block WebAssembly.
* For dimension 64 and above, the Rust path diagonalizes a singlet block. Construct the null space of the spin raising operator within each spatial occupation pattern. Cache only the spin basis for an identical ordered determinant sector. Rust contracts the sparse change of basis with the current Hamiltonian. For six electrons in six orbitals, this reduces the dimension from 400 to 175. The sampled subspace must contain the complete spin partners of each retained configuration.
* Fit the exact one-parameter VQE energy curve using its first two Fourier harmonics. Use three settings for a single pair gate. Check the accepted angle against the quadratic form. Build a histogram before formatting SQD bit strings. The number of samples stays fixed.

## End-to-end local worker measurements

These are comparisons with the first JavaScript version of this workflow. The benchmark ran in Node 26.13.0 on Windows ARM64 and excludes UI startup, network and queue time. The shared SCF used the JavaScript engine in both arms to isolate the CI and sampling changes. Each call recomputed RHF, all-electron MP2, CASCI, paired ideal VQE and 4,096-shot simulated SQD in STO-3G. The seed was 27. The research Python circuit uses a different ansatz and optimizer.

| System | CAS | Before (ms) | After (ms) | Ratio | VQE evaluations before → after |
|---|---|---:|---:|---:|---:|
| LiH | 2,2 | 4.179 | 4.596 | 0.91× | 193 → 4 |
| LiH | 2,4 | 4.756 | 3.936 | 1.21× | 1153 → 73 |
| H₂O | 4,4 | 8.293 | 7.180 | 1.15× | 1537 → 97 |
| H₂O | 6,5 | 14.739 | 8.314 | 1.77× | 2305 → 145 |
| N₂ | 6,6 | 174.720 | 25.309 | 6.90× | 3457 → 217 |

Medians over 16 alternating pairs after three warm-ups. Each timed observation averages five calls for dimension ≤36 and one call otherwise. Host load varied. LiH in CAS(2,2) showed no reliable speed gain. A second run under concurrent load gave 3.24× on nitrogen. The maximum absolute energy change was below 1.0 × 10⁻¹³ Ha and count histograms agreed. No experimental values enter these optimizations.

[Time series](ci-speed.json) · [Independent PySCF checks](method-comparison-check.json) · [Local Qiskit comparison](method-comparison-speed.md)

From the directory containing src and tests, run the following commands. Rebuilding the embedded module requires rustc with wasm32-unknown-unknown. Running the distributed module requires no compiler.

```sh
node tools/build_ci.mjs
node tests/ci-speed.cjs --before tests/fixtures/ci-before
python tests/method_comparison_cross.py
```
