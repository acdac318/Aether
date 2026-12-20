# Comparing closed-shell methods with one orbital reference

Run the commands below from the `source/` directory of the research source archive.

Use the [LiH input](../source/examples/method-comparison.json) to separate **how accurately a solver treats a chosen active space** from **how much the active space leaves out**. The first comparison uses the same Hamiltonian for CASCI, VQE and SQD. The second enlarges the set of orbitals available to the electrons.

## Run locally

The Python environment needs NumPy, SciPy and PySCF. VQE uses Qiskit Statevector. SQD also requires Qiskit Aer. A missing optional dependency produces a failed row and preserves results from the other solvers. There is no hardware or network execution path.

```python
import json
from pathlib import Path
from aether_research.method_comparison import calculate

job = json.loads(Path("source/examples/method-comparison.json").read_text())
report = calculate(job)
for r in report["rows"]:
    print(r["method"], r["status"], r["energyHa"], r["referenceMethod"],
          r["deltaMilliHa"], r["deltaFullCIMilliHa"])
print(report["activeSweep"])
```

The example specifies LiH at 1.6 Å, charge zero, multiplicity one, STO-3G and 4,096 local SQD shots. All energies include nuclear repulsion. `atoms` uses element symbols and Cartesian coordinates in Å. `methods` accepts any nonempty subset of RHF, MP2, CCSD, CASCI, VQE and SQD. Rows retain request order. Prerequisites run once even when their rows are omitted.

## Reading the comparison

| Method | Scope | Approximation | Reference for `deltaMilliHa` |
| --- | --- | --- | --- |
| RHF | Entire supplied basis | Single restricted determinant | RHF |
| MP2 | Entire supplied basis | Canonical second-order perturbation theory, all electrons | RHF |
| CCSD | Entire supplied basis | Restricted coupled cluster, single and double excitations | RHF |
| CASCI | Selected orbitals | Complete singlet configuration interaction in a fixed orbital space | CASCI |
| VQE | Same active integrals | Optimized, number- and spin-preserving circuit | CASCI |
| SQD | Same active integrals | Spin-completed determinant space from measurements | CASCI |

Each difference is $1000(E_{\rm row}-E_{\rm reference})$ in mHa. A negative MP2 or CCSD difference from RHF measures a correlation contribution. A VQE or SQD difference from CASCI measures solver error in that active space. Comparing the magnitude of these two kinds of difference would mix distinct questions.

The report includes `reference.fullCI` and `rows[].deltaFullCIMilliHa` only when a converged singlet calculation actually includes every electron and every orbital. Otherwise the differences are null. Full CI is an internal finite-basis reference. Basis incompleteness, the electronic Hamiltonian, the assumed spin state and the geometry still affect physical accuracy.

## Choosing an active space

- **Frontier selection** is the default. `activeElectrons` gives the even number of active electrons. `activeOrbitals` gives the total number of spatial orbitals including both occupied and empty orbitals. The highest occupied and lowest empty orbitals enter first.
- **Manual selection** uses `orbitalIndices`, a list of distinct one-based canonical RHF indices. Supply exactly the requested number of occupied and virtual orbitals. The code sorts them before preparing the determinant. An optional `activeSweep` lists additional choices for CASCI. Each entry supplies both sizes and optionally its indices.
- **Energy-window selection** uses `activeWindowEV` in eV. It includes occupied orbitals within the specified energy below the HOMO and virtual orbitals within the same energy above the LUMO. The resulting sizes supersede the fixed sizes. Remove manual indices and sweep entries when using this mode. The solver includes degenerate frontier orbitals together even for a zero-width window. It groups orbital offsets within $10^{-8}$ eV. `selection` records included and excluded indices, energies, exclusion reasons and limitations.

```python
auto = dict(job, activeSweep=[], activeWindowEV=0., activeExpansionSteps=3)
check = calculate(auto)
print(check["selection"]["excluded"])
for p in check["activeSweep"]["points"]:
    print(p.get("orbitalIndices"), p.get("deltaMilliHa"), p.get("reason"))
```

For the automatic check, each step adds the next nearest complete shell in energy-offset order. `activeExpansionSteps` defaults to two. The initial window defines the Hamiltonian for VQE and SQD. Enlargements run CASCI only. To compare circuits in a larger space, supply that space in a new job. If an enlargement exceeds memory, inspect its failure reason before drawing a conclusion.

`activeSweep.withinTolerance` tests the last energy increment for nested spaces. `twoStepPlateau` also requires the preceding increment to fall within `toleranceMilliHa` (default 1 mHa). An unavailable test returns null. Neither check guarantees convergence at larger sizes. RHF orbital energies can miss important correlating orbitals, especially in systems with competing configurations. Inspect natural occupations, compare chemically motivated choices and vary the one-electron basis separately.

## What runs and what it costs

PySCF prepares the AO two-electron integral tensor and the converged RHF reference once per job. MP2 and CCSD use the same reference. A CAS transformation produces one set of one- and two-electron integrals plus the inactive core and nuclear energy for the three active solvers. Every enlargement requires its own transformation. `fullHamiltonianId` fingerprints geometry, nuclear charges, electron count, one-electron matrices and AO repulsion integrals. The active `hamiltonianId` additionally fingerprints the chosen indices and active integrals. These exact floating-point fingerprints can change under orbital phase conventions, rotations within degeneracies or different numerical libraries.

The circuit starts at the RHF occupation. Pair rotations transfer electrons in pairs while the alpha and beta registers agree. Adjacent orbital rotations then act equally on both spin sectors. `vqeLayers` controls the number of pair blocks. Each BFGS evaluation simulates the circuit and contracts its statevector with the active Hamiltonian. This is a noiseless expectation with zero measurement shots. CASCI amplitudes and energies never initialize or guide the optimizer.

The same optimized circuit is compiled to U and CX gates and checked against the original statevector. Aer samples its occupations using `shots` and `seed`. SQD includes every spin assignment for each measured spatial occupation pattern, projects onto the singlet kernel of the spin-raising operator and diagonalizes that subspace. The count digest identifies the sample. Unmeasured spatial occupations can remain absent. Repeat across seeds and shot counts to assess sampling sensitivity. `selectedResidualHa` checks the reduced eigenproblem, while `residualHa` measures the residual against the entire active Hamiltonian.

`seconds` per row measures incremental elapsed time. `sharedSeconds` includes the shared integral and orbital preparation required by the row. For SQD this also includes the VQE preparation. `standaloneSeconds` adds these terms and is an accounting estimate, not a separately timed cold run. Top-level `seconds` measures the complete call including reference and enlargement work. Circuit metadata reports the number of qubits, gates, CX gates, depth, angles and shot count. Statevector memory grows as $16\times4^n$ bytes for $n$ active spatial orbitals before scratch buffers. The selected-space solver also uses dense matrices.

`maxIterations` controls iterative solvers. `maxSeconds` is checked between stages and during VQE evaluations. A running native solver may finish after that interval in direct Python execution. `memoryMB` informs PySCF and allocation estimates. Neither setting guarantees a hard process resource limit in direct Python. `cores` selects PySCF and Aer thread counts. Set BLAS thread limits before launching Python for reproducible single-thread measurements.

Statuses are `ok`, `unconverged`, `failed` and `skipped`. Reasons and warnings preserve incomplete comparisons. Convergence is solver-specific. For canonical MP2 it means completion of the direct summation. The top-level flag summarizes the requested solver rows only. `physicalAccuracy` remains `unverified`.

## LiH demonstration

The supplied example was run locally with PySCF 2.15.1, Qiskit 2.6.3 and Aer 0.18.4. The CAS contains two electrons in orbitals 2 and 3. The compiled preparation used four qubits and ten CX gates. Measured determinants depend on the simulator and seed.

| Method | Energy (Ha) | Difference from full CI (mHa) |
| --- | ---: | ---: |
| RHF | −7.861864770 | 20.459609 |
| MP2 | −7.874768866 | 7.555513 |
| CCSD | −7.882313820 | 0.010559 |
| CASCI(2,2) | −7.862128833 | 20.195545 |
| VQE(2,2) | −7.862128833 | 20.195545 |
| SQD(2,2) | −7.861864770 | 20.459609 |
| Full CI(4,6) | −7.882324379 | 0 |

VQE matched CASCI within $10^{-8}$ Ha. With seed 27 the 4,096-shot sample contained three out of four determinants and gave a 0.264064 mHa SQD error relative to CASCI. The larger effect was the 20.195545 mHa restriction of the original active space. The successive CASCI changes for (2,4), (2,5) and (4,6) were −1.552791, −18.414975 and −0.227779 mHa. Only the last change fell below 1 mHa.

Run `python tests/method_comparison_test.py` for the real circuit, singlet, selection, partial-result and regression checks.

## Independent check of the Web solvers

Run `python tests/method_comparison_cross.py --output docs/method-comparison-check.json` with Node.js, NumPy and PySCF. The [recorded checks](method-comparison-check.json) cover 13 active spaces across H₂, LiH, H₂O, N₂, HF and stretched N₂. All comparisons use STO-3G and singlet states. Web VQE rotates pairs only. Web SQD samples a separate perturbative state. The Python research circuits described above are more general.

The check first compares independent RHF, MP2 and canonical CASCI calculations. It then uses the Web orbital coefficients with PySCF integrals, replays the reported VQE angles and diagonalizes the measured SQD subspace after explicit projection onto singlets. This second check isolates implementation error from the choice of orbitals. It does not assess the accuracy of the trial state or sampling procedure.

When an active space includes only part of a group of degenerate orbitals, different orientations of those orbitals can change its energy. At 2.20 Å, N₂ CAS(2,2) cuts both the occupied and the virtual π pairs. The independent canonical energies differed by 0.0348 Ha in this run. The CAS(6,6) difference was below $10^{-9}$ Ha. Across all cases, matched energies agreed within $2\times10^{-9}$ Ha. Agreement within a basis gives no bound on errors relative to experiment.

The Python report flags such boundaries in `splitDegeneracies` for orbital gaps up to $10^{-6}$ Ha, including manual choices and sweep points. A split suppresses the sweep tolerance and plateau verdicts. Use a complete group, such as CAS(6,6) here, to compare independent solvers.
