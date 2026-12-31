# Nuclear quantum effects with Aether Study

Choose an observable before choosing a solver. A lower static energy, an optical transition, a tunnel doublet and a rate describe different experiments. This local development kit uses Python, NumPy and SciPy. PySCF is also required for electronic structure. A browser alone cannot run these examples.

For electronic excitation followed by H/D transfer, see [Photoinduced proton transfer](photoinduced-transfer.md). The ESIPT engine uses electronic energies and gradients plus a vibrational Hessian. It reports a time-dependent population and emission signal, with absolute transfer yield left unresolved.

## Start with one question

From the repository root, install with `python -m pip install .` and move into `source/`. Preview a calculation without starting a worker. Read the proposed method, assumptions, units and budget. Run only with appropriate local resources.

```sh
python tools/research.py solve examples/hd-splitting.json
python tools/research.py solve examples/hd-splitting.json --max-new 1
python tools/research.py solve examples/hd-spectrum.json --max-new 2
python tools/research.py solve examples/hd-pulse.json --max-new 50 --workers 2 --max-cores 2 --max-memory-mb 2048
```

The Study MCP operation is `aether_solve`. Supply `study`, `spec` containing the JSON file's **contents**, and `maxNew` (zero for preview). Optional `workers`, `maxCores` and `maxMemoryMB` bound local scheduling reservations. Allow additional memory for the host, Python and the operating system. A reservation does not enforce a physical process memory limit.

```python
import json
from pathlib import Path
from aether import Study

s = Study("Pulse comparison")
request = json.loads(Path("examples/hd-pulse.json").read_bytes())
plan = s.solve(request)
print(plan["action"], plan["totalJobs"])
r = s.solve(request, max_new=50)
if r["state"] == "complete":
    print(r["measurement"]["deltaDminusH"], r["id"], r["digest"])
    series = s.get(r["id"])["result"]["H"]["trace"]
```

Repeat the same solve request in the same study to resume a paused run. On identical inputs, completed jobs are reused. Verify the software fingerprint. A source change invalidates prior cached jobs. Use a new study to test a cold start. The ordinary workflow ID of a bond scan covers the electronic points only. Reissue the original solve request to include propagation.

Use the operator's supplied geometry, isotope sites, masses, method and measurement units. A `proposal` is optional advice from an agent. Study can correct an incompatible proposed route before starting a solver. It does not silently substitute a different explicit model. For ambiguous requests give one measurable quantity and compatible inputs. This is a bounded English/Japanese intent selector. It does not infer a laboratory protocol from arbitrary prose. Inspect `methodFacts`, `corrected`, warnings, state and the actual measurement. Include the units, scope, source job IDs and digests with quoted results. A completed job can still have unresolved physical convergence.

For a compact agent handoff, pass the action name directly. Avoid asking the next model to map a long list of descriptions to letters again. Keep the complete request in the study.

```python
if plan["state"] == "preview":
    brief = {k: plan[k] for k in ("action", "unit", "reason")}
    print(json.dumps(brief, ensure_ascii=False))
```

## What to calculate

| Target | Input and computation | What can be reported |
|---|---|---|
| Static isotope energy | `Study.skills(key="neo-hf")["example"]` as job, goal `H/D total energy difference E(D) minus E(H)`, two jobs | D minus H in Ha at one geometry and a single labeled site |
| Crystal | `periodic-neo` example and goal `H/D band gap shift` | Sampled D minus H gap in meV. Vary the k mesh, basis, nuclear model and screening before physical interpretation. |
| Linear response | `neo-tddft` example and goal `NEO-TDDFT excitation energies` | Finite-basis singlet response, oscillator strengths, proton weights and residuals |
| Spectral moment | [Water isotope pair](../source/examples/hd-spectrum.json) | First oscillator-strength moment divided by total oscillator strength in a fixed interval, in eV |
| Nonequilibrium vibration | [HF/DF pulse](../source/examples/hd-pulse.json) | Excited vibrational population at the final time for each mass and a time trace |
| Specified open system | `engine=open`, goal `Lindblad populations`, explicit initial state, Hamiltonian, jumps, dt and duration | State occupations in the chosen basis. Time refinement is compulsory. |
| Imaginary time | `instanton` example with goal `H/D tunnelling action` | Dimensionless action only |
| Ground doublet | [Symmetric transfer](../source/examples/hd-splitting.json) | Semiclassical splitting in eV with a fluctuation prefactor. Optional variational reference. |
| PCET | `pcet-anharmonic` input, goal `PCET rate constants` or `PCET KIE` | Conditional rates in inverse seconds or dimensionless k(H)/k(D). The supplied synthetic wells, coupling, driving force and reorganization energy do not describe measured kinetics. |

## Reading the controls

**Spectral moment.** Change the mass labels on all listed quantum H sites. Keep geometry, both bases, electronic method, EPC convention, number of roots and interval fixed. Specify `epc: none` or explicitly opt into experimental `mass-epc17-2`. In the example EPC is omitted from the Hamiltonian. For each isotope, sum fᵢEᵢ and divide by the sum of fᵢ over the interval. Require a computed root above the upper boundary, positive resolved intensity, response residuals below 10⁻⁸ Ha and no line within 10⁻⁶ eV of either boundary. Review state character. Increasing roots may recover a truncated interval. Repeat with different intervals and bases. The example interval was selected after inspecting pilot lines. It is exploratory. A shift of this centroid does not identify an individual transition, absorption onset or color.

**Pulse.** A fixed partner at the origin and H on +z give signed axial dipoles in Debye. The partner mass and H/D masses are in u. The neutral, singlet RHF scan provides one Born–Oppenheimer potential and dipole curve. Use an odd point count for the nested coarser scan. This model assumes an aligned diatomic, a single stretching coordinate, a ground vibrational initial state and no rotational motion. Use distances within a trustworthy single-reference region. RHF can fail physically on stretching even when SCF converges.

The radial Hamiltonian uses reduced masses, cubic interpolation inside the scan and second differences with zero endpoint amplitudes. Project the dipole onto low eigenstates. Drive with a linearly polarized Gaussian electric field along the bond. Energy is in eV, amplitude in V/Å, center and field-envelope FWHM in fs. Downward jumps v→v−1 have rates v times the specified relaxation rate. A number-operator jump with rate twice the dephasing setting gives that adjacent-level coherence decay rate. Both settings are illustrative inverse-fs rates for a zero-temperature bath. Real bath parameters require independent evidence. No NEO correction is added.

Compare 1−ρ₀₀(t) with and without light, and with jumps removed. The result uses half the requested time step. Check the maximum population change at recorded times when halving dt, doubling the radial intervals, dropping alternate electronic points or dropping the top two levels separately. Compare low vibrational spacings in cm⁻¹. Inspect boundary occupation, trace, positivity and Hermiticity. Increase the appropriate grid, time resolution, scan range or basis when controls fail. These tests probe discretization only. Change the electronic basis and model separately. This probability is not a photon yield or a transfer rate.

**Splitting.** The input defines a quartic transfer coordinate coupled to a harmonic spectator. The optional `spectralCheck` independently constructs the two-dimensional Hamiltonian in oscillator product bases, resolves the lowest even and odd states, checks their ordering and residuals and refines from 32×8 to 80×20. It requires one transfer and one even spectator with no drift. Compare Δ from the instanton with the odd minus even energy, reporting (Δinst/Δref)−1. For small gaps verify cancellation and basis sensitivity. Convergence of either numerical solver cannot remove the error of a semiclassical approximation or validate a model potential for a real compound.

Each parity sector uses symmetric bands built from exact oscillator matrix elements. The squared potential retains transitions through the first omitted levels. The coupled solver factors a shifted band matrix and checks residuals against the unshifted Hamiltonian. Energies are evaluated as sums of squared norms to limit cancellation. With zero displacement coupling the oscillator separates exactly. Its first excitation can fall below the odd transfer state. In that case a positive odd–even gap alone is insufficient and the doublet remains unresolved.

See the local Study examples and source tests `nuclear_goals_test.py`, `instanton_splitting_test.py` and `instanton_parity_test.py` for regression controls. Keep the supplied examples labeled as model calculations when reusing them.
