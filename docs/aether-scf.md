# Aether SCF

The local CPU worker loads molecular methods as needed. With PySCF 2.15.1, checking an absent option on an SCF reference can import unrelated periodic and post-HF modules. For a new unmodified reference the worker declares the library's automatic gCP default explicitly and preserves any existing setting. It uses the ordinary restricted or unrestricted MP2 class directly for plain HF references. Density fitting and other decorated references retain the library's factory selection. A parallel search restores the caller's OpenMP thread count when it ends, including on failure.

In Desktop, open Jobs, select PySCF and expand its settings. Keep the CPU selected. Choose **Aether SCF** and save the job JSON with the results. The integrated controller changes orbital updates. PySCF still supplies integrals, XC, orbital diagonalization, stability probes and post-HF solvers. [PySCF SCF methods](https://pyscf.org/user/scf.html) describes its reference workflow.

| Mode | Work | What to check |
| --- | --- | --- |
| off | Existing driver, default for prior projects | Original settings |
| auto | Residual-based DIIS and level shifting, followed by an unshifted check | No Hessian stability test |
| verify | Also probe orbital stability | Internal for RHF/UHF/RKS/UKS, additionally external for RHF |
| search | Start from the requested guess and the core Hamiltonian or MINAO | Compare both energies, spin and occupied subspaces. Two threads are used if the CPU allowance permits. |

`search` requires a single point with at least 512 MiB. The two branches share the total memory and thread budget. A single core runs them in sequence. Unconverged, unstable, spin-contaminated and competing states need inspection. An untested channel stays null. The sign of a local stability eigenvalue alone cannot identify a user's intended state or guarantee a global minimum. Spin and occupation constraints must be reviewed independently. Broken-symmetry guesses cannot be overwritten by search.

### Small open-shell stability checks

For ordinary real open-shell UHF with packed integrals, at most 20 atomic orbitals
and 192 occupied-to-virtual rotations, `verify` and `search` can build the full
internal orbital Hessian from the existing charge and spin response matrices.
The lowest eigenvalue appears as `lowestInternalCurvatureHa`. The backend still
handles larger systems, custom stability hooks, insufficient memory and values
close to its instability threshold. This curvature describes electronic orbital
rotations at fixed nuclei. It is unrelated to a vibrational imaginary frequency.

If the converged initial branches are internally unstable, `search` can test
both signs of the lowest mode from the selected branch. Without a supplied
density it may then run one more SCF from a downhill rotation. Inspect the
`negative-curvature` branch and `instabilitySearch.selected`. Changing the
selected determinant requires lower energy, convergence, internal stability,
no branch warnings (including the spin check) and an independent Fock rebuild
at the requested tolerances. A rejected branch remains visible. Distinct
competing solutions still trigger review even after a successful switch.
`verify` only checks the original determinant. Neither mode establishes spin
purity or a global minimum.

## Running from Python

~~~python
from aether_research import jobs
job = dict(engine='pyscf', name='Stretch', method='rhf', basis='sto-3g',
           charge=0, multiplicity=1, task='sp', cores=2, memoryMB=1024,
           atoms=[dict(el='H', x=0, y=0, z=z) for z in (0., 2.)],
           pyscf=dict(aetherSCF='verify', convTol=1e-10))
result = jobs.run(job, verbose=0)
a = result['execution']['aether']
print(a['converged'], a['state'], a['warnings'])
print(a['trace'][-1])
~~~

The stretched H₂ demonstration converges with an external instability. For an MCP PySCF job put the same `aetherSCF` key under `pyscf`. The report carries the last 200 updates, branch summaries and the applied thresholds. A state flagged for review stops optimization, response and post-HF work. Export includes stability and warnings. Review the electronic state before interpreting any energy.

## Algorithm and validation

- At each update the solver forms the AO commutator FDS − SDF. Consecutive norms, their median contraction and the residual angle classify oscillation, growth or a plateau. The cycle forecast assumes that local rate persists. Risk is a heuristic score, not a probability.
- A normalized Gram matrix selects linearly independent residuals. The newest update is retained. The mixer bounds extrapolation coefficients and refreshes the subspace on stalls. Small gaps or a sharp reversal can increase the virtual shift. Shifts decay and vanish at the verification step.
- The energy tolerance is the smaller of the user limit and 10⁻⁸, 10⁻¹⁰ or 10⁻¹² Ha for energy, response or correlated references. Residual ceilings are 10⁻⁵, 10⁻⁶ and 10⁻⁷. Both tests must pass after removal of all shifting. These floors cannot guarantee an accuracy for a physical observable.
- Conventional RHF and UHF jobs can precontract the symmetric Coulomb and exchange maps once per geometry. DFT can reuse AO values at unchanged integration nodes within one SCF, subject to a memory ceiling. No grid thinning or lowered arithmetic precision is requested.
- With `PathMemory`, nearby restricted geometries fit the changes in the occupied projector by local kernel ridge regression. A gap below 0.01 Ha, displacement above 0.12 Å, changed model or unsafe extrapolation blocks learning or resets history. The singular values of the occupied subspace overlap detect branch changes. Geometry optimization reuses this path. Arbitrary unrelated jobs never share a model.
- The controller supports real CPU molecular calculations with no imposed spatial irreps. A manually imposed shift, MOM, solvent, SGX, X2C, automatic retry or a second converger cannot silently override it. The standalone periodic NEO and GPU solvers keep their own update algorithms.

## Repeat the comparisons

### Molecular Fock builds, 2026-12-17

Profiling a 60-AO cc-pVTZ N₂ calculation at 1.32 Å found 0.43 s of 0.72 s in pair-index construction and permutation. The same setup for triplet O₂ spent 0.41 s of 0.79 s inside the PySCF in-core J/K routine. These individual profiled runs locate costs. The timings below use fresh, unprofiled solves.

The new setup expands one triangular integral panel at a time and mirrors its off-diagonal blocks. It retains J−K/2 for total density and K/2 for the UHF spin difference, keeping the original eightfold ERIs available to the backend. The pair maps remain quartic in storage. The dispatcher estimates storage from the basis and uses the backend when the estimated footprint exceeds 25% of the memory setting. A two-start HF search shares these geometry-only maps while keeping the guesses, DIIS histories and stability checks separate. Check `packedPairs` and `sharedPairs` in the report.

NO exposed an important state check. Reordering every UHF contraction preserved the energy but rotated the singly occupied π orbital (minimum occupied-space cosine 0.953). The first UHF Fock build now uses the backend's summation order. Later updates use the pair maps. The final NO density changed by less than 10⁻¹³ in any entry in this run.

| cc-pVTZ, one CPU thread | Previous median (s) | New median (s) | Ratio |
|---|---:|---:|---:|
| N₂, 1.65 Å, restricted | 0.515 | 0.366 | 1.41× |
| O₂, 1.21 Å, triplet | 0.702 | 0.503 | 1.40× |
| NO, 1.15 Å, doublet | 1.264 | 0.597 | 2.12× |
| N₂, 1.10 Å, two guesses and stability checks | 4.012 | 3.018 | 1.33× |

[Recorded trials and source hashes](scf-pair-bench.json) cover four runs of each version per case with alternating order, 1024 MB, 10⁻¹² Ha energy change and 10⁻⁷ orbital gradient tolerance. Timings include molecule creation, integral setup and solver work after import warm-up. No timings include the separate full PySCF Fock rebuild used to check each new result. Maximum absolute differences were 2.28 × 10⁻¹³ Ha in energy and 3.11 × 10⁻⁸ in density entries. Minimum occupied-space cosine exceeded 0.9999999999997. Only the two-start case tested stability. In particular, a converged stretched restricted solution can be unstable. [Independent Psi4 comparison](molecular-crosscheck.md) uses other structures and cc-pVDZ. Local load affects timings, and these small molecules do not establish large-system scaling.

To compare against another checkout, pass the old file to [the benchmark](../source/tools/scf_pair_bench.py).

~~~sh
python -I -B tools/scf_pair_bench.py --previous ../previous/source/bridge/aether_scf.py --out new-comparison.json
~~~

### Earlier comparisons

~~~sh
python tests/aether_scf_test.py -v
~~~

[Single-point data](scf-study.json) compare 10 cases, one thread, backend–Aether–Aether–backend. Each pair includes molecule construction. The aggregate time uses the sum of the case means. All pairs converged to matching occupied spaces with maximum absolute energy difference 1.51 × 10⁻¹¹ Ha. The summed means were 0.782 and 0.720 s. Seven of the ten cases ran slower with the new controller. This timing excludes explicit stability tests in both arms. The repository test also compares MP2, CCSD, H₂ instability, UHF NO and O₂, and cached PBE/PBE0 grids.

[Path data](scf-path.json) compare 16 serial LiH distances from 1.47 to 1.77 Å at PBE0/6-31G, grid level 1. The reverse-order repeat used the same starting conditions. Every path used a 10⁻¹⁰ Ha threshold and a 10⁻⁶ gradient threshold. Cold PySCF required 112 cycles, previous-density PySCF 82 and Aether with history 44. Mean times were 5.88, 4.29 and 2.81 s. Maximum difference was 1.43 × 10⁻¹³ Ha. This comparison checks the same model at each geometry. It does not measure experimental accuracy, GPU scaling or an ORCA speed ratio.
