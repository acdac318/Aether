# Multi-atom equilibrium path integrals

Use `kind: "atomPimd"` for Cartesian nuclei with explicit masses. [Run the example](../source/examples/atom-pimd.json) for a short periodic fcc test in a 10.8 Å cubic cell. The 32 atoms use an illustrative, short-cutoff pair potential. Do not treat its energy as a prediction for crystalline argon. The older `nuclearPath` route still supplies the one-coordinate Schrödinger grid and PCET scans.

The one-coordinate example [nuclear-path.json](../source/examples/nuclear-path.json) reports the thermal energy and first level spacing from 1,201 interior points. The two raw mesh changes are `gridEnergyChangeEV` and `gridSplittingChangeMeV`. The separate `reference.gridExtrapolation` estimate uses the 600 and 1,201 point grids in the same box. It assumes second-order error and adds one third of the fine-minus-coarse difference to the fine value. A single pair of grids cannot verify that order. A nonpositive or poorly resolved gap can return null. Repeat with a larger box and finer grids before interpreting a small splitting. Harmonic inputs also return the analytic infinite-domain energy and spacing in `harmonicLimitEV` and `harmonicSpacingMeV`. None of these estimates alters a trajectory, a convergence decision or the raw table.

For a two-atom `probe`, `pairStdA` is the population standard deviation over all sampled replicas and beads. The running calculation merges centered moments to preserve small fluctuations around a large mean. This quantity measures the spread of distances. Estimating a standard error of the mean also requires accounting for correlated samples.

For moderate batches of 48–512 sites, the contact monitor can retain eight possible partners per site. The reference separation of the ninth neighbor and the maximum Cartesian displacement bound whether any omitted partner could set a new record. If the bound fails or a winning contact is tied, the monitor uses the full search. The bound controls only site diagnostics. It never screens forces. Spatial trees load on demand, including for Lennard-Jones lists and unresolved ties.

For one-coordinate `nuclearPath` runs, each `states[].pimd.blocking.withinReplica` row gives an energy and centroid standard error using successive nonoverlapping blocks of saved frames. One frame spans four integration steps. Each replica is blocked separately. Row estimates use the average within-replica variance of the block means divided by the total number of blocks, followed by a square root. At least eight full blocks per replica are required. Consult `excludedFramesPerReplica` for diagnostic tails. All samples enter the original estimates. The original `energySE` uses independent replica means. An increase across block sizes suggests temporal correlations. Small errors within replicas can still hide trapping in different wells.

For harmonic potentials, `states[].harmonicBeads` reports the analytic equilibrium energy, mean and RMS for the selected finite ring. The signed `discretizationEV` compares it with the infinite-bead limit. The separate `sampledMinusFiniteEV` includes sampling, equilibration and timestep effects. These are diagnostics only. No correction is applied to the reported energies.

In one Python process, repeated calls through the same materials study driver can reuse the last twelve fixed-grid eigensystems for identical mass, potential, extent and grid size. Each call recomputes the thermal weights and checks, and draws the requested trajectory. No data is cached across processes.

## First run

From the repository root in an environment containing NumPy and SciPy, run the following Python.

```python
import json
from pathlib import Path
from bridge.atom_pimd import calculate

job = json.loads(Path("examples/atom-pimd.json").read_text())
job["safety"] = dict(minContactA=2.8, maxForceEVPerA=0.8)
with Path("atom-trace.jsonl").open("x", encoding="utf-8") as trace:
    def record(event):
        trace.write(json.dumps(event, allow_nan=False) + "\n")
        trace.flush()
    result = calculate(job, on_sample=record)
print(result["statistics"]["sites"])
```

The example thresholds are illustrative for this job only. Set them for the potential, temperature and chemistry of the system. The solver checks every atom in every bead and replica at initialization, equilibration and production. The nearest contact uses minimum-image coordinates in a periodic cell. The maximum force uses the physical potential alone. The ring springs do not count as chemical forces. A violation stops the run and reports the worst site, partner for contacts, step, replica, bead and value. The guard covers the entire structure regardless of `probe`. It cannot establish that a neural potential is in its training domain.

The optional Python callback streams one record per production sample with energy, running average and worst events accumulated so far. The code keeps per-site extrema, the current ring and up to 240 plot samples plus neighbor buffers. No full trajectory is retained. The trace is an observation stream and cannot restart the integrator. Each returned atom has `largestForceEVPerA`, `nearestDistanceA`, `gyrationA` and the unwrapped `lastCentroidA` of replica zero. All atom, bead and replica indices start at zero. Step 0 is the initial force evaluation. Event steps include burn-in, while plot steps start at 1 in production.

## Inputs and units

- Each `atoms` entry contains exactly `el,x,y,z,massU`. Coordinates use Å and the isotope mass uses u. All supplied nuclei move. There is no exchange of identical particles.
- Omit `boxA` for a nonperiodic cluster. A positive triple selects orthorhombic periodic forces in every direction. Optional `repeat` tiles that initial cell, with z varying fastest and the listed atom order within each copy. The springs follow unwrapped paths in the zero-winding sector. Check cell-size effects independently.
- `potential` selects one model. `{"type":"harmonic","springEVPerA2":6}` confines each atom independently around its initial position in three dimensions. It requires a nonperiodic job. `{"type":"morse","depthEV":4,"alphaInvA":2,"reA":1,"bonds":[[0,1]]}` uses only the listed bonds and a common potential D(1−exp(−α(r−rₑ)))². Supply the entire structure without tiling. `lj` uses the same ε and σ for all pairs. Both energy and force go to zero at the cutoff by subtracting the tangent of U(r) at the cutoff. The neighbor list rebuilds after a displacement of half the skin. Require σ < cutoff < half the shortest cell edge for periodic calculations.
- `probe:[0,1]` tracks one pair's bead distance, mean and population standard deviation. This is separate from all-site monitoring.
- `temperatureK`, `beads`, `replicas`, `burnIn`, `steps`, `stride`, `dtFs`, `frictionFs` and `seed` control sampling. The centroid friction time is in fs. A single bead is the classical limit. More beads improve the imaginary-time discretization. Multiple replicas use separate random draws from one seeded generator, starting at the same geometry.
- The solver caps atoms at 20,000, beads at 512, and the product atoms × beads × replicas at 1,000,000. Work and memory estimates can impose lower limits. `cores` sets a resource ceiling, with no MPI scheduling. Native thread counts should be limited by the caller. `memoryMB` estimates built-in ring and pair buffers, excluding third-party model allocations. `maxSeconds` is checked between evaluations and at the end. Use an outer watchdog for a slow or hanging external calculator.

## Theory and interpretation

The sampler uses a [BCOCB splitting](https://authors.library.caltech.edu/records/fd2yg-1pp18) and a [normal-mode Langevin thermostat](https://pubmed.ncbi.nlm.nih.gov/20886921/). Each step consists of a physical-force half kick, a square root of the Cayley free-ring propagator, thermalization, the second square root and the final half kick. For P beads the thermal energy in the ring Hamiltonian is P kBT. The noncentroid damping constant is twice the mode frequency. The centroid-virial kinetic estimator is 3N kBT/2 minus the bead average of the dot product between displacement from each atom's centroid and physical force divided by two.

The chart gives running means in meV per atom. The statistics give total energies in eV per cell or molecule. `energySEEV` is the standard error across replica means, absent as a number for one replica. This estimate excludes finite-bead bias, model bias and shared preparation effects. A completed calculation sets `converged` for execution only. `physicalConvergence` remains `unresolved`. Sampled time is fictitious. Assess rates, spectra and coherent dynamics separately.

## Electronic forces at every bead

Open **PIMD → H₂O · ab initio PIMD**. The browser shows a saved [water run](../source/examples/pimd-water-preview.json). The desktop can recompute it or take the current molecule. Check masses in the complete input. The button copies explicit isotope masses, defaulting to one common isotope per element. Check the probe pair, safety thresholds and charge after changing molecules. A bare [JSON request](../source/examples/pimd-water.json) also works with `calculate`.

With `potential.type="pyscf"`, each distinct configuration gets a restricted Born–Oppenheimer SCF energy and analytical nuclear gradient. DFT includes grid response. Choose RHF, PBE, PBE0 or B3LYP with sto-3g, 3-21g, 6-31g, 6-31g*, def2-svp, def2-tzvp or cc-pvdz. This path accepts isolated, closed-shell singlets of 1–32 H–Ar atoms, up to 180 basis functions, 256 bead states across replicas, 16 CPU threads and at least 512 MiB. More demanding levels can exceed the watchdog or memory limit. Optional settings under `potential` include `charge` (0), DFT `gridLevel` (2), `toleranceHa` (1e−10) and `maxCycles` (80). The orbital gradient threshold is max(1e−9, 0.01 √toleranceHa). Set `reuseDensity=false` to start every SCF independently.

The default reuses each bead's last density only as an initial guess and coalesces identical coordinates in a force batch. A failed warm start gets one cold retry. If SCF still fails, sampling stops before applying the force. Set `auditEvery=N` to recompute every Nth warm start independently at the same geometry (0 disables checks). A discrepancy above max(1e−7, 100 × 27.211386245981 × toleranceHa) eV or 1e−4 eV/Å per force component stops sampling. The statistics record calls, cycles, retries, checks and maxima. Agreement between starts cannot exclude competing states, basis errors or insufficient sampling.

For neutral DFT runs and neutral RHF runs with `reuseDensity=false`, cold starts can reuse the atomic records for the PySCF MINAO guess. The solver projects these records onto the current geometry each time. At DFT grid levels 1–5, the solver can also keep basis values and derivatives for repeated integrations within one SCF, subject to the worker's memory budget. It releases these arrays before the analytical gradient, including the grid response. Level 0 uses ordinary integration. Cold retries and audits always use PySCF's original initial guess and integration path, independently of both optimizations.

The water example has two beads, one burn-in step and three production steps. The saved PBE/STO-3G run used 11 SCF calls including two independent checks. Maximum energy and force differences were 1.59e−12 eV and 5.53e−7 eV/Å. A separate central difference of the energy at ±10⁻⁴ Å along the first H atom's x axis agreed with analytical forces to within 2.68e−7 eV/Å for RHF, PBE, PBE0 and B3LYP with independent starts. This is a software check. The basis, grid and run length are deliberately small.

## Parallel bead evaluation

For PySCF, set `potential.beadWorkers` (default 1) up to the smaller of the number of frames and `cores`. Reserve at least 512 MiB per worker. The worker pool lasts for the entire trajectory. Each electronic calculation owns its molecule and SCF state. The coordinator schedules cold checks, collapses exact duplicates when reuse is enabled and merges in bead order. Worker threads use floor(cores/workers) PySCF threads. Set the BLAS thread count explicitly on systems with a separate BLAS pool. Check force and energy agreement and measure elapsed time on the target machine.

Local `trusted_ase(..., bead_workers=2)` loads one independent CPU calculator per worker. Account for replicated model memory and limit backend threads separately. Use one worker for a CUDA model. The dispatch test uses ASE Lennard-Jones. Real neural model speed and agreement need separate validation.

## Optional ASE models from trusted local Python

There is no model download. GUI and JSON jobs reject arbitrary paths, calculators, callbacks and `type: "ase"`. Only a local Python caller can select an installed model backend and supply a local file with an independently verified SHA-256. A digest checks identity. It cannot make untrusted serialized code safe. Use trusted installations and files on a local disk. Check eV and Å units, model species, cutoff, precision and domain before production. Model setup and training time are outside the reported simulation timer.

```python
from bridge.atom_pimd import trusted_ase

# Use a job whose atoms and cell are appropriate for the model.
job["potential"] = {"type":"ase"}
result = trusted_ase(job, "mace", local_model_path, sha256=expected_digest)
```

The available loaders are [MACE](https://github.com/ACEsuit/mace/blob/develop/mace/calculators/mace.py) with a single local model, [NequIP](https://nequip.readthedocs.io/en/latest/integrations/ase.html) with an ASE-compiled file and [DeePMD-kit](https://docs.deepmodeling.com/projects/deepmd/en/latest/third-party/ase.html) with a compatible local frozen model. Install ASE and the selected backend separately. Each configuration calls the same ASE calculator serially. MACE and NequIP accept `device="cuda"` for compatible models and stop if CUDA is unavailable. DeePMD uses the backend default. No vendor weights are bundled. CUDA, DeePMD and third-party pretrained weights were not exercised in this test.

A reproducible, genuinely fitted ASE calculation runs with ASE, NumPy and SciPy alone. The bundled training set uses synthetic two-atom labels. Its held-out errors cover those labels only. The distance-domain guard rejects extrapolation during propagation. It does not test transfer to new coordination environments.

```python
from bridge.atom_pimd import local_pair_ase

train = json.loads(Path("examples/mlp-search.json").read_text())
g = train["structure"]
trial = json.loads(Path("examples/atom-pimd.json").read_text())
trial.update(atoms=[dict(a,massU=39.948) for a in g["atoms"]],boxA=g["boxA"],
             repeat=[7,7,7],beads=4,replicas=1,temperatureK=20,burnIn=10,
             steps=40,potential={"type":"ase"})
result = local_pair_ase(trial,train)
print(result["model"],result["statistics"]["sites"])
```

## Validation record

Windows x64 Python 3.13.12 with native numerical thread counts limited to one. Measured local run times vary with machine load. No cluster, external model downloads or paid service was used. Run `python tests/atom_pimd_test.py -v` with ASE and PySCF installed for all 14 tests. Two tests skip without ASE and two without PySCF.

### Same-seed CPU comparison

Each row compares two reference runs with two optimized runs in A–B–B–A order using the solver timer. Setup of the Python environment is excluded. On dense Lennard-Jones systems the Verlet list contains every pair inside the force cutoff. If every site has such a neighbor, each site's global minimum must occur on this list. Otherwise a separate all-site search still runs. This preserves the contact guard even outside the interaction radius. The control builds independent nearest-neighbor trees. Water compares independent SCF starts with bead-specific reuse at the same convergence thresholds. Both timing paths disable extra audit calls.

| Case | Reference mean s | Reuse mean s | Ratio | Max running energy change (meV/atom) |
|---|---:|---:|---:|---:|
| Ar 32, periodic | 4.804 | 1.761 | 2.73× | 0 |
| Ar 1,372, periodic | 3.633 | 1.529 | 2.38× | 0 |
| H₂O, isolated PBE | 4.474 | 4.146 | 1.08× | 2.66e−7 |

Ar timings cover the entire short path, including every site check. The largest nearest-contact difference was 4.45e−15 Å. Water required 55 SCF cycles with reuse and 70 without. Timings on unrelated potentials need separate measurements.

### Locally trained MACE and NequIP

The labels used PySCF 2.15.1. Both training environments used Python 3.12, CPU Torch 2.8.0 and ASE 3.30.0. Use mace-torch 0.3.17 with e3nn 0.4.4 for MACE and NequIP 0.12.1 with e3nn 0.5.8 for NequIP. The two packages need different e3nn versions.


The 25 H₂ points span 0.56–1.04 Å at RHF/6-31G. Use the 13 even indices for fitting and the 12 odd indices for interpolation diagnostics. These diagnostics informed model development. They cannot establish generalization beyond this H₂ curve. Each two-layer network uses seed 711, 300 Adam updates and an L-BFGS refinement. We reload its temporary checkpoint through ASE, compare reported forces to central differences (10⁻⁵ Å), then invoke Aether's hash-checked loader for a 4-bead, 44-configuration trial. A checkpoint hash identifies that serialization. Retraining can change it.

| Backend | Interpolation energy RMSE (eV) | Axial force RMSE (eV/Å) | Largest numerical derivative difference (eV/Å) |
|---|---:|---:|---:|
| MACE | 5.820e−5 | 0.00719 | 1.25e−8 |
| NequIP | 1.407e−4 | 0.01131 | 1.28e−8 |

The independent-start H₂ electronic path required 440 SCF iterations, compared with 169 using density reuse. Recomputing all 40 warm starts gave maximum differences of 4.62e−14 eV and 1.13e−8 eV/Å. These checks cover implementation, interpolation and short sampling. They do not validate experimental accuracy or transfer to solids.

**Two independent 3D traps.** H and D masses 1.007825 and 2.014102 u, 6 eV/Å² per Cartesian direction, 300 K. The exact thermal sum of 3ℏΩ coth(ℏΩ/2kBT)/2 over nuclei is 0.40960762 eV. The separate finite-difference Schrödinger solver in `nuclear_path.reference` on 1,601 interior points spanning ±2.5 Å gives 0.40959795 eV after summing all six coordinates. The difference is 0.00967 meV. This validates a solvable model against an independent numerical discretization, without an experimental reference.

The finite-P prediction sums 3 kBT Ω²/(Ω²+ωₖ²) over all beads and nuclei. The `traps()` fixture in the test file supplies the inputs. Each row uses 12 replicas, 150 fs burn-in and 1,000 fs production, stride 4, centroid friction time 6 fs and seed 218. Adjust step counts inversely with the timestep. All energies in this table are eV for the two nuclei together.

| Beads | Step (fs) | Finite-P reference | Sampled | Replica SE |
|---:|---:|---:|---:|---:|
| 1 | 0.25 | 0.155112 | 0.154021 | 0.001435 |
| 8 | 0.25 | 0.388448 | 0.386528 | 0.002091 |
| 16 | 0.25 | 0.403955 | 0.400609 | 0.001541 |
| 32 | 0.25 | 0.408170 | 0.408732 | 0.001724 |
| 32 | 0.125 | 0.408170 | 0.408739 | 0.001215 |
| 32 | 0.5 | 0.408170 | 0.407084 | 0.001566 |

The P=32 analytic discretization bias is still −1.438 meV. No claim of sub-meV sampling accuracy follows. At P=16, H and D radii of gyration were 0.1610 and 0.1240 Å.

**Periodic tests with all-site checks enabled.** The 32-atom example completed 8,976 configuration evaluations and 287,232 site checks in 2.76 s. Replacing repeat with [7,7,7], beads with 4, replicas with 1, burn-in with 10 and steps with 40 yielded 1,372 atoms, 204 configurations and 279,888 site checks in 2.58 s. The largest buffered list had 49,392 pairs across four beads. These are execution checks with short trajectories.

**ASE tests.** ASE 3.30.0 LennardJones completed 42 evaluations. The separately trained local radial model above ran 1,372 atoms through 204 configurations in 6.87 s. The peak force was 0.93004 eV/Å at atom 330 on step 32, bead 2. The closest pair was 29 and 30 at 2.60979 Å on step 32, bead 1. Held-out dimer RMSE was 0.000248 eV/atom and 0.00606 eV/Å per force component. The two periodic benchmarks use different potentials and geometries, so these timings cannot establish a relative speed advantage.
