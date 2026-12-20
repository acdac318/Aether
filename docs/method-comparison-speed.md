# Exact gradients for small molecular VQE comparisons

Run the commands below from the `source/` directory of the research source archive.

The Python research comparison can now optimize the same real, particle-conserving circuit with one energy and gradient call per BFGS evaluation. This removes the two additional statevector calculations per parameter previously used for central differences. The change applies to the local VQE stage and the state preparation shared with SQD.

## Measured times

Four elapsed-time measurements per method and molecule on one Windows CPU host gave the following medians. Each full call includes input checks, AO integrals, RHF, MP2, the active-space transformation, singlet CASCI, VQE, circuit verification, transpilation, 4,096 Aer shots and spin-complete SQD. All times are seconds. The VQE stage includes the final Qiskit Statevector checks and transpilation.

| System | Full call, prior → adjoint | Full speedup | VQE, prior → adjoint | VQE speedup | Objective calls |
|---|---:|---:|---:|---:|---:|
| LiH CAS(2,4) | 1.17657 → 0.19270 | 6.11× | 1.04748 → 0.05389 | 19.44× | 250 → 10 |
| H₂O CAS(4,4) | 4.60462 → 0.36300 | 12.68× | 4.25823 → 0.07923 | 53.75× | 348 → 12 |

| System | Old full-call times | New full-call times |
|---|---|---|
| LiH | 1.17184, 1.18130, 1.19014, 1.16708 | 0.20127, 0.21424, 0.17745, 0.18414 |
| H₂O | 1.78993, 4.39699, 5.10885, 4.81226 | 0.20352, 0.22208, 0.89689, 0.50392 |

The timing order alternated prior/adjoint and adjoint/prior. Host load varied substantially during the water measurements. Treat each speedup as a ratio of these two medians. The evaluation counts are more transferable. The timings exclude Python startup, imports and one H₂ warm-up for each implementation. No molecular integrals, states or results are carried across calls.

## What changed

The circuit starts at the closed-shell RHF determinant. Pair-transfer gates rotate amplitudes on the diagonal of the CI coefficient matrix. The following adjacent orbital rotations act on its rows and columns for the two spin registers. This represents every amplitude of the original circuit within the fixed electron counts. No determinant is screened by amplitude.

For the electronic objective $E = c^T H c$, the output derivative is $2Hc$. Each real two-level rotation $R$ has derivative $JR$ with $J(u,v)=(-v,u)$. Starting at the final state, applying each gate inverse to the state and its adjoint recovers the inputs for the next derivative. This avoids saving one full state per parameter. A shared angle receives contributions from both spins.

Qiskit independently evaluates the final circuit, checks the energy within $10^{-10}$ Ha and verifies state overlap after transpilation. The reported VQE energy comes from that Qiskit state. All tested circuits used two pair layers followed by a spin-restricted orbital rotation block and compiled to 24 CX gates each. Both optimizers started from zero angles with BFGS, maximum gradient $10^{-7}$ and at most 100 iterations.

## Numerical checks

The maximum difference in any of the five total energies across runs was $1.78\times10^{-15}$ Ha for LiH and zero at returned precision for H₂O. Every seeded Aer count digest matched. The minimum squared state overlap was 0.9999999999999996. For four off-optimum test circuits with one to three layers, the largest component difference against independent central differences of Qiskit statevectors was $1.23\times10^{-10}$ or smaller.

These are consistency checks for the same circuit. For example, H₂O VQE remained 0.101101 mHa above CASCI, and SQD remained 0.371641 mHa above CASCI. Neither this test nor the timings establish accuracy relative to experiment. The circuit, optimizer and sample size still limit the solver results.

## Reproduce

Run `python tests/method_comparison_speed.py --repeats 4`. The test restores the previous full-statevector three-point objective in memory for the baseline. Both branches call the same public Python calculation with the same final checks and measurement procedure. It prints per-run times, versions and numerical differences. Optional `--systems N2` exercises a larger CAS(6,6) outside the reported series.

The inputs are neutral singlets with STO-3G. LiH has a 1.60 Å bond. Water has oxygen at the origin and H at $(\pm0.75716,-0.58626,0)$ Å. Each call uses a 512 MB solver budget, one thread and seed 27. The measured environment used Python 3.13.12, NumPy 2.4.4, SciPy 1.17.1, PySCF 2.15.1, Qiskit 2.6.3 and Aer 0.18.4.
