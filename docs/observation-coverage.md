# Quantum Observation coverage

Numbers refer to the original 230 research questions. A working calculation can still depend on a supplied physical model or measured parameters. The scope below applies to each operation separately.

| Items | Operation | What runs locally | What still requires evidence or external input |
| --- | --- | --- | --- |
| 1–12 | Sample | [Mixtures and thermal populations](observation-sample.md), isotope fractions, orientation, initial density matrices and first-order propagation of specified uncertainties | Energy levels and component cross sections come from the user. No automatic cluster ensemble follows from a sample name. |
| 13–30 | Light | [Pulse-driven electronic propagation](observation-open.md), fields, specified transition dipoles and time sequences | Calibrated absorption and multiphoton signals require a suitable Hamiltonian and field model. |
| 31–53 | Molecular model | [Potential surfaces](observation-pes.md) and checks on supplied energies, coupled states and coordinates | A table alone cannot certify diabatic continuity, branch completeness or accuracy at a conical intersection. |
| 54–76 | Nuclear dynamics | [Multistate wave packets](observation-wave.md), time steps, absorbing boundaries and probability accounting | Grid and time convergence must be tested for each surface. General high-dimensional condensed-phase dynamics remain outside this path. |
| 77–95 | Products | Channel-specific flux and yields for the model supplied | Missing competing products can bias yields even when the propagation is exact. |
| 96–115 | Observation | [Quantum observations](quantum-observation.md) and time-dependent model signals | Operator definitions and mappings to the laboratory observable must be supplied and justified. |
| 116–135 | Instrument | [Detector response](observation-instrument.md), resolution, calibration and simulated signals | A response function alone cannot connect a population to a fluorescence measurement. |
| 136–163 | Quantum device | [Circuit preparation and local checks](observation-quantum.md), optional explicit hardware submission and retrieval. [QFT propagation](observation-qft.md) covers a single coordinate and state in simulation. | Hardware requires credentials and an approved allocation. Offline tests never submit jobs. No general multidimensional QFT solver or automatic error mitigation. |
| 164–189 | Validation | [Freeze and replay](../source/tools/observation_replay.py), [measurement rules](../source/bridge/observation_validation.py), absolute and squared errors, distribution distances, equivalence intervals under declared assumptions | Independent blinding and applicability to a new experimental setting require additional evidence. |
| 190–209 | Performance | [Classical and circuit checks](../source/tests/observation_quantum_test.py) with preparation, sampling and timing records | The tests do not establish end-to-end quantum advantage at equal accuracy. |
| 210–230 | Environment | [Finite-state open systems](observation-open.md), supplied relaxation rates and mass- or temperature-dependent wave packet inputs | Explicit solvent, cage effects, non-Markovian baths and first-principles environment couplings require other models. |

## Verify the scope

Run `python -m pytest -q source/tests` after the [test installation](validation.md#run-the-tests). The local quantum extra enables circuit tests. See [the numerical checks](../source/tests) for the actual inputs, tolerances and observables.
