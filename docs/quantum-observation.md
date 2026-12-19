# Quantum Observation

How many product molecules appear per absorbed photon? Start with a sample and wavelength, specify possible exits, and compare the predicted signal with what the instrument records. When two exits both give two OH fragments, a model with nearly complete dissociation has very little freedom to predict a yield far from two. A more precise circuit cannot supply a missing pathway.

## Run a first comparison

1. Open a molecule. Choose **Workflows → Quantum Observation**. **Sample** uses the active geometry. The separate H₂O₂ example uses invented rates and cross sections to teach the workflow.
2. In **Light**, enter wavelengths in nm. For an oriented sample, enter a unit polarization vector. In **Reaction**, review channels, thresholds and rates. A single cut of a bond can suggest fragment formulas. These candidates require physical inputs. For closed-shell geometries the CIS option computes excitation energies, oscillator strengths and transition dipoles with STO-3G. It does not determine the escape rates.
3. In **Observation**, choose a product formula, then run. Look at both the time curve and the wavelength dependence. The count of two OH molecules is twice the probability of the OH + OH channel. Branch fractions exclude relaxation and divide only by the dissociated fraction. A finite-time residue can change the eventual yield.
4. **Instrument** estimates detected counts if you provide a cross section, photon flux, illuminated area, duration, path length and number density. Missing absolute calibration leaves counts blank. A wavelength outside a supplied table raises an error.
5. Under **Quantum → Research calculations**, export a Study request, or execute it in a connected Research workspace. The matrix exponential checks the propagation against another integration method. The Aer counter measures classically computed channel probabilities. The closed evolution example starts in state zero. Neither calculation automatically sends anything to IBM.
6. **Validation** compares with measurements in the same wavelength order after a run. This calculator is descriptive. Use a prospective protocol for a blind test.
7. Save a JSON record under **Research**. It contains the actual electronic parameters used, the trace and a checksum. The CSV and SVG or PNG exports present individual observables.

## Research jobs

From the source directory, with Aether installed, use Python 3.10 or later. The reduced engine uses the same JavaScript as the workspace and requires Node.js on PATH for Python. The other CPU engines use NumPy and SciPy. A new molecular surface needs PySCF. Local circuits require Qiskit and Qiskit Aer.

```python
import json
from pathlib import Path
from aether_research.quantum_observation import calculate

job = json.loads(Path("examples/quantum-observation.json").read_text())
result = calculate(dict(job, reference=True))
print(result["reference"]["maxAbsDelta"])
for row in result["rows"]:
    print(row["nm"], row["yield"], row["survival"], row["expectedCounts"])
```

For persistent work use `aether.Study("Photochemistry").run(job)` or pass the same object as `spec` to Study MCP's `aether_run`. The top-level kind is `quantumObservation`. Save inputs and results in your own research directory. Never place tokens or credentials in a job.

| Engine | Inputs and output | Important check |
|---|---|---|
| reduced | sample, light, model, instrument, observe. One record per wavelength | Time step, residual population, atom and charge balance, channel completeness |
| [ensemble](observation-sample.md) | request containing a reduced job and constituents | Weight by absorption and propagate supplied uncertainties |
| [pes](observation-pes.md) | request containing atoms, axes, method, active space and roots | Track states, inspect near degeneracies and check the active space |
| [wave](observation-wave.md) | model, optional sample, light, refined and detector | Supply a physical diabatic model, validate grid, edge flux, time and mass metric |
| [open](observation-open.md) | model, light, sample, optional refineTime | Test density evolution, relaxation and measurement back action |
| [instrument](observation-instrument.md) | request containing a signal kind, source and detector parameters | Supply the actual response function and calibration |
| [qft](observation-qft.md) | model, optional sample. One nuclear coordinate on a periodic grid | Compare a Qiskit statevector with classical FFT propagation |
| [local-quantum](observation-quantum.md) | request containing a local circuit specification | Separate state preparation, propagation and shots |
| [count-products](observation-quantum.md) | request containing a reduced job. Optional shots and seed | Assess sampling error separately from model uncertainty |

The reduced solver prepares an incoherent mixture from line strengths, Gaussian overlap, lower-state thermal weights and optional linear polarization. Each short time step splits the diagonal energy and exponential loss from pairwise rotations due to real electronic coupling. The reverse sequence of half rotations makes the step symmetric. Each open sink receives its share of the lost norm. Rotations and losses are reused across wavelengths only when the enabled channels coincide. A second solution at half the time step tests the channel probabilities and selected yield. With `reference=True`, Python also exponentiates an independent density-matrix generator including the sinks, starting with the same populations. This comparison checks the integrator given the model. It does not test the underlying chemistry.

For a grid, `productCounts` must specify how many observed molecules each absorbing channel produces. Output defaults to yield per prepared ensemble. To report a yield per absorbed photon supply an already normalized conditional preparation, set `preparation` to `one-absorbed-photon`, supply `preparationSource` and omit further light fields. The grid calculation cannot infer the photon denominator from loss of norm.

## Test a prediction without fitting the reference

Determine the measured quantity, units, sample conditions, observation window and margin before viewing held-out values. Reserve separate cases for calibration. A one-product test can freeze a documented reduced model as follows.

```python
from aether_research.quantum_observation import freeze_yields
from aether_research.observation_validation import unblind

receipt = freeze_yields(research_job, "prediction-001", scope="prospective", margin=0.20)
print(receipt)
# Save the receipt independently before acquiring the measurements.
report = unblind("prediction-001", measured_rows, expected_digest=receipt["digest"])
```

Each measured row repeats the frozen id, observable, unit and conditions exactly, with a measurement object containing value and, if justified, se. For the independent normal standard-error model, supply measured standard errors and pass a corresponding `standard_errors` list when freezing. A sensitivity range cannot supply a standard error. The full protocol also supports binary outcomes and distributions, case roles, MAE, RMSE, total variation and family-adjusted testing. A local digest detects changes against an independently held receipt. It cannot certify who knew the answers or at what time. Keep validation data with an independent custodian for a true blind test.

Inspect [coverage and limitations](observation-coverage.md). No result automatically authorizes replacement of an experiment or establishes quantum advantage.
