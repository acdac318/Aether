# Quantum Observation circuits

Use a small, time-independent model to check how quantum amplitudes interfere and how sampling affects an observable. A local run uses Qiskit Aer on a CPU. Only an explicitly authorized IBM job uses a physical processor. The classical control and the circuits use the same physical model.

## Start with a two-state example

Run from the source checkout or import `run` from `aether_research.observation_quantum` in the Python package. Local execution needs NumPy, SciPy, Qiskit and Qiskit Aer. The offline checks used Qiskit 2.6.3 and Aer 0.18.4.

```python
from bridge.observation_quantum import run

model = {
    "experiment": "evolution",
    "hamiltonianEV": [[0, [0, -0.5]], [[0, 0.5], 0]],
    "initial": [1, 0],
    "observable": [[0, 0], [0, 1]],
    "timesFs": [0, 0.5, 1, 1.5, 2],
    "labels": ["initial", "product"],
    "shots": 8192,
    "seed": 27
}
result = run(model)
for row in result["rows"]:
    print(row["timeFs"], row["referenceValue"], row["value"], row["standardError"])
```

Here the observable projects onto the second state. Its exact occupation is
\(\sin^2(0.5t/\hbar)\), with \(t\) in fs and \(\hbar\) in eV fs. Occupation can decrease as the system evolves. It is not a cumulative photochemical yield. A closed Hermitian model cannot by itself represent irreversible loss, absorption cross sections or dissipation.

A real scalar is a number. A complex scalar is a two-element list `[real, imaginary]`. Use normalized initial amplitudes, for example `[[0,0.6],0.8]`. The initial state defaults to basis state zero. The Hamiltonian and optional observable must be Hermitian. Labels refer to the input basis only.

## What the circuit computes

| Experiment | Classical work | Circuit work | Output |
|---|---|---|---|
| `evolution` | Diagonalize the Hamiltonian and optional observable, synthesize gates, independently propagate with SciPy's matrix exponential | Prepare the input state, change to the energy basis, apply energy-dependent phases, recombine, and measure at each time | Populations or the specified observable |
| `interference` | Normalize supplied complex amplitudes and compute the direct coherent sum for comparison | Apply a Hadamard to each qubit and measure interference | Squared magnitude of the sum |
| `probability` | Supply already known probabilities and prepare their square roots | Measure samples of that distribution | Sampling test only |

For \(H=V\operatorname{diag}(E)V^\dagger\), the evolution circuit applies \(V^\dagger\), then \(\operatorname{diag}(\exp[-iEt/\hbar])\), then \(V\). An optional final rotation measures the observable in its eigenbasis. The circuit never receives the final CPU prediction as its input state. Every logical circuit is checked against the CPU probabilities before sampling. The maximum absolute probability discrepancy must be below \(10^{-8}\). This is an implementation check. Physical accuracy still depends on the model, basis and initial state.

```python
dark = run({"experiment": "interference", "amplitudes": [1, -1]})
bright = run({"experiment": "interference", "amplitudes": [1, 1]})
sample = run({"experiment": "probability", "probabilities": [0.25, 0.75]})
```

For amplitudes \(z\) padded to register dimension \(D\), the zero-bitstring probability is \(|\sum_j z_j|^2/(D\lVert z\rVert^2)\). The returned `value` restores this scale. The coherent sum can exceed one. The `probability` input must sum to one.

## Count products from a reduced observation job

The following example requires Node.js and the local Python libraries above. It uses the repository's illustrative peroxide model. Its invented reaction rates must not be used as experimental or first-principles evidence.

```python
import json
from pathlib import Path
import subprocess
from bridge.observation_quantum import measure_products, product_circuits, run

job = json.loads(Path("examples/quantum-observation.json").read_text(encoding="utf-8-sig"))
cpu = json.loads(subprocess.check_output(
    ["node", "bridge/observation_core.cjs"], input=json.dumps(job).encode()
))
observed = measure_products(job, cpu, shots=4096, seed=27)
for row in observed["rows"]:
    print(row["nm"], row["yield"], row["standardError"], row["exactYield"])
inputs = product_circuits(job, cpu, shots=4096, seed=27)
replayed = run(inputs[0])
assert replayed["rows"][0]["counts"] == observed["rows"][0]["counts"]
```

The two helpers accept the original job and the full `cpu-reduced` result. `product_circuits` returns the input dictionaries in wavelength order. Each uses local probability encoding. The seed increases by one per wavelength and wraps at 32 bits. To export the first circuit, pass `dict(inputs[0], mode="export")` to `run` with a fresh `output_dir`. The product helpers have no network or submission option.

The classical propagation predicts the channel probabilities. The circuit samples one channel or survival at the end of the observation per shot. State indices follow the input channel order, with survival last. Use 1–31 channels. Probability sums within \(10^{-8}\) of unity are normalized for preparation. Invalid balance, a different channel order, or a yield inconsistent with the requested product multiplicities stops the calculation.

For channel counts \(n_i\), product multiplicities \(m_i\) and \(N\) total shots, the sampled yield is \(\hat y=\sum_i n_i m_i/N\). Two copies of OH count twice. A surviving initial excitation counts zero but stays in the denominator. The estimator can exceed one product per absorbed photon. Its sample standard error is \(\sqrt{\sum_i n_i(m_i-\hat y)^2/[N(N-1)]}\), undefined for one shot. `modelStandardError` uses the supplied probabilities instead. `exactYield` is the normalized model expectation, and `cpuYield` retains the original result. The shot count represents conditional draws, not physical photons incident on a detector. This check isolates sampling error from the chemical prediction and from instrumental noise.

## Reading the record

- Each row holds CPU `reference`, simulated ideal circuit `ideal`, and, after measurement, raw `counts` and sampled `probabilities`. Bit zero is the least significant bit. Arrays follow integer order. With an observable the order follows its ascending eigenvalues, recorded in `outcomeValues`. Within degenerate eigenspaces the basis can vary.
- Registers are padded to the next power of two. Unused outcomes receive zero observable weight. `paddingProbability` reports sample leakage without renormalizing remaining outcomes. A Hadamard transform makes every register outcome relevant in interference mode.
- `value` and `referenceValue` are the sampled and CPU expectations. The reported `standardError` uses sample variance divided by shot count and is null for one shot. It quantifies shot noise only. A zero estimate after identical shots does not rule out rare events, readout bias or systematic errors.
- `cost.totalShots` is the plan and `cost.measuredShots` counts returned samples. `totalTwoQ` sums logical two-qubit gates once per circuit, before repetition. `isaTotalTwoQ` counts gates after device mapping. Rows give depths and gate counts. `wallSeconds` times this call, including preparation. `samplingSeconds` is local Aer runtime. `reportedQpuSeconds` is provider-reported usage when available. Model times in fs are independent of all runtime fields.
- Dense synthesis supports 2–32 states, up to 128 times per batch, at most 32,768 matrix entries summed over times and 2,000,000 planned shots. Use small models and split time grids. Diagonalization, basis rotation synthesis and classical checking can dominate. The implementation establishes no quantum speed advantage.

## Reuse the circuits

```python
exported = run(dict(model, mode="export"), output_dir="fresh-observation")
print(exported["files"])
```

An export writes `observations.qpy` and one named OpenQASM 3 file per time point. They contain measured logical circuits over RZ, SX, X and CX gates. Keep both the input and returned JSON with the files for times, shot budgets and checksums. Existing output files are protected. Passing `output_dir` on a local run also exports its circuits.

## Optional IBM Runtime

The bridge accepts no credentials, filesystem paths or network opt-ins in JSON. A trusted Python host must provide `allow_network=True` separately. The optional IBM Runtime client reads an explicit token and instance via the host's `AETHER_IBM_TOKEN` and `AETHER_IBM_OPEN_CRN` environment variables. Keep them out of source, notebooks, command lines, shared logs and result files.

1. For a live check, set `mode="preflight"`, an explicit `backend`, and `maxSeconds` (1–300, default 60). The service must confirm the exact Open instance, adequate available seconds, an unreached limit and an operational physical device. Inaccessible or ambiguous plan and usage data block submission. Compilation checks each instruction against the target and verifies the mapped readout against the CPU prediction on at most 16 active wires.
2. Review the preflight `approval`, mapped gate counts, budget, terms and remaining free allocation with the account owner. A preflight makes no reservation. Do not proceed when charges or authorization are uncertain.
3. Submission requires `mode="submit"`, the same model, a stable private `ledger_dir` argument, `confirm_fingerprint` equal to the returned approval, `confirm_shots` equal to the reviewed total, and `confirm_free=True`. The bridge repeats plan and circuit checks. A changed mapping requires fresh approval. The ledger records an exclusive attempt before calling the sampler, then saves the job identifier. It stores neither tokens nor raw instance identifiers.
4. Use `mode="collect"` with the same model, backend and ledger directory. This returns the current status without polling in a loop. A completed job must match its tag, device, instance, result count and shot totals. If the original connection failed after acceptance, recovery requires one unique tag match. Missing or ambiguous matches require manual reconciliation with the provider. Keep the attempt file intact. Duplicate protection depends on using the same ledger across callers.

The offline tests use an in-memory provider double for authorization, duplicate prevention, disconnection and recovery. Hardware performance and live account behavior require a separate authorized trial. Run `python tests/observation_quantum_test.py` to repeat the offline tests. Installing the optional OpenQASM 3 importer additionally checks the exported text by round trip.
