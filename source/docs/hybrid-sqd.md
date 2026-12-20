# Aether · Quantum + HPC

Open a molecule in Aether and choose Calculate → Quantum algorithms → AS-SQD → Quantum + HPC · Python. Set the basis, distance range, shot count, frozen occupied orbitals and active orbitals. Save and extract the ZIP. The export does not submit jobs. It uses a pair-transfer circuit and Epstein–Nesbet selection independent of the in-browser circuit editor, formula, seed and device.

## Local run

Use a fresh output directory. In a Python environment with NumPy, PySCF, Qiskit and Qiskit Aer, run

```sh
python -I hybrid_run.py run01 --job input.json
```

Use `--chem-python PATH` for a separate Python with PySCF. Without `--job`, the example is N₂ with 2 frozen orbitals, CAS(10,8), STO-3G and 8192 samples at each of seven distances. For saved results with model.json and samples.json, `python -I hybrid_run.py check --replay .` repeats the selected-CI calculation on your CPU using only NumPy. A replay uses saved integrals and references. Open report.html and energies.csv in the output directory. Compare the residuals and energy deviations at every point.

## Optional devices and cluster

* Add `--ibm-readout ibm_fez` to a new run for IBM target compilation and a **local** Aer simulation with symmetric, independent readout errors. Requires qiskit-ibm-runtime and existing IBM_QUANTUM_API_KEY and IBM_QUANTUM_CRN environment variables. Keep them in a local secret manager. Never paste credentials into a job, notebook, chat, ZIP or SSH command. Calibration can change. This option does not execute on a QPU or model gate errors or relaxation.
* For previously obtained shots, keep the original run directory including measurement.json. Add a counts dictionary to each circuit in a copy, retaining exact QASM, order, model digest and shot count. Use `python -I hybrid_run.py imported --measurement-dir run01 --counts measured.json`. Keys are binary strings in Qiskit order (beta, alpha), values are positive counts. Provenance and device permissions remain the operator's responsibility. The kit contains no QPU submitter.
* Only under an authorized allocation, add `--roquo` to submit **one** Slurm work job (4 CPU cores, 3 GiB, 5 min). ROQUO requires Python 3 and NumPy. The client uses Linux SSH (WSL on Windows) with the existing roquo alias, verified host key and the unique account of active work jobs. Inputs sent include the numeric Hamiltonian, distances and counts. Only use data permitted on the cluster. No IBM token, reference energy or key forwarding is required. Never retry with a fresh submission while a job is pending. Resume retrieval via `python -I hybrid_run.py run01 --collect`. The same packet cannot be submitted twice to its existing directory.

## Interpretation

The local RHF calculation supplies integrals and a same-space PySCF singlet CASCI reference. Only neutral closed-shell inputs are supported. The fixed and moving atoms define a straight scan in Å, with other atoms held fixed. Choose an available basis with enough orbitals. This validation workflow accepts up to 10 active orbitals and 20,000 determinants in the fixed spin population sector. These limits protect the dense reference and projected matrices.

Aether filters samples by electron counts and retains up to 64 frequent configurations and their spin swaps, plus every paired determinant. The solver grows the space by residual-based selection, up to six expansions. The target is the lowest projected energy in the equal-spin-population sector. This is not a spin-adapted guarantee. Check the singlet benchmark and the residual even after numerical convergence. A single stretched-bond RHF determinant can give poor relative energies. Agreement with the reference measures solver accuracy at this basis and active space only. The classical selection step can recover the same solution without samples. Times in the report cover postprocessing only.
