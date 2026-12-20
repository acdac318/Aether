# SALMON 2.3 · ground states and real-time optical response

Aether prepares text inputs and reads results. SALMON is an external solver. Local execution requires an explicit CLI command or a configured Desktop profile. Obtain the engine, pseudopotentials and applicable licenses separately. See the [official release](https://salmon-tddft.jp/download/), [build instructions](https://salmon-tddft.jp/webmanual/current/html/install_and_run.html), [exercises](https://salmon-tddft.jp/webmanual/current/html/exercises.html) and [input keywords](https://salmon-tddft.jp/webmanual/current/html/input_keyword_list.html).

## From structure to spectrum

The [acetylene example](../source/examples/salmon.json) follows the 2.3 sample geometry, real-space grid and longitudinal impulse of exercises 1–2. Start from the Aether directory. Each write requires a new directory.

```sh
python bridge/salmon.py examples/salmon.json --write c2h2-decks
```

Check the values, insert the matching C_rps.dat and H_rps.dat from your own SALMON installation and run the external steps in that folder. Use a converged ground state. Only after checking stdout for `#GS converged at`, copy `data_for_restart` to `restart` before the second step. Keep cell, grid, XC, pseudopotentials, electron count and states unchanged.

```sh
cd c2h2-decks
salmon < gs.inp > gs.out
# Check convergence here before continuing.
cp -R data_for_restart restart
salmon < rt.inp > rt.out
cd ..
python bridge/salmon.py --read c2h2-decks/gs.out c2h2-decks/C2H2_info.data c2h2-decks/C2H2_response.data c2h2-decks/C2H2_rt.data
```

To automate both steps on a local machine, explicitly name a trusted executable and each local pseudopotential. The runner uses one process, an overall wall-time limit in seconds and a default of one OpenMP thread. It preserves stdout, files and SHA-256 pseudopotential hashes. A failed GS, missing results or a missing restart directory stops the workflow.

```sh
python bridge/salmon.py examples/salmon.json --write c2h2-run --run /opt/salmon/bin/salmon \
  --pseudo /path/to/C_rps.dat --pseudo /path/to/H_rps.dat --threads 2 --timeout 3600
```

A raw `.inp` may replace the JSON input for lossless UTF-8 review. Raw execution also requires `--trust-raw`. Review the entire deck and referenced files yourself. This option is not a sandbox. The staging helper only copies explicit simple pseudopotential filenames. Use native SALMON for custom folder layouts, pre-existing restart data, MPI launchers, schedulers and multi-stage workflows beyond the generated pair.

## Desktop execution

Set `AETHER_SALMON_PROFILE` to an absolute path to a local JSON file before starting the Desktop worker. The worker must be able to run the binary directly, with its shared libraries available. Paths must be absolute in that worker's operating system. There is no automatic Windows-to-WSL path conversion. Use a private, existing writable work folder. Keep the profile, binary and potential files under the administrator's control. For example, compute the lowercase hash with `sha256sum /opt/salmon/Si_rps.dat` and replace the placeholder.

```json
{
  "executable": "/opt/salmon/bin/salmon",
  "workRoot": "/home/researcher/salmon-runs",
  "pseudos": {
    "Si_rps.dat": {"path": "/opt/salmon/Si_rps.dat", "sha256": "<64 lowercase hex characters>"}
  }
}
```

Register every required potential the same way. Using the local run action sends a `crystalStudy` request with `runSalmon: true`, `cores`, `memoryMB`, `maxSeconds` and a generated SALMON job under `request`. Raw decks and imported results are excluded. The profile supplies the executable and approved files. A separate folder per run holds input, logs, restart data and results. The reply includes a run identifier and file hashes. The local launcher limits time, threads and the size of the reply. Plan RAM and disk separately for the solver.

## Divide and conquer on periodic cells

Choose **Load Si₁₆ · DC-LCFO** in the SALMON form or use the active orthogonal crystal and open **Divide & conquer · Γ**. Aether converts fractional sites to Cartesian coordinates for DC. The [SALMON DC input manual](https://salmon-tddft.jp/webmanual/current/html/input_keyword_list.html#dc) describes the decomposition and solvers. This route uses one local MPI rank per fragment. Download the ZIP for a scheduler-managed run. No remote submission is performed.

The Si₁₆ example uses a 2 × 1 × 1 conventional silicon supercell, 10.86 × 5.43 × 5.43 Å, 24 × 12 × 12 real-space grid, Γ only, 34 global states and a 10⁻⁷ SCF threshold. These fields go under the `dc` key of a structured periodic job.

```json
{
  "fragments": [2,1,1],
  "buffer": [6,0,0],
  "fragmentStates": 48,
  "temperatureK": 300,
  "lcfo": true,
  "solver": "lapack",
  "lambdaCut": 1e-7,
  "energyCutEV": 100,
  "refine": true
}
```

- **DC-DFT** uses only `dc.inp`. Choose `task: "dft"`, `lcfo: false`, `refine: false` and omit solver and cutoff keys. Grid sizes must divide evenly by the fragment counts. The buffer in each direction counts additional real-space grid points on each side, up to one core length. Account for all periodic image atoms in buffered fragments. Increase the fragment state count beyond the automatic minimum until observables stabilize.
- **DC-LCFO** also reconstructs global orbitals using linear combinations of fragment orbitals. Use `lcfo: true`. The two cutoffs control overlap eigenvalues and energy relative to chemical potential. Choose `lapack`, `eigenexa` (requires EigenExa) or `chefsi` (requires ScaLAPACK). CheFSI accepts `degree`, `chunk` (zero selects automatically), `maxCycles` and `residualTolerance`. Keep the density threshold separate from the eigensolver threshold. An optional positive `xi` enables the density template potential.
- **Refine** runs conventional DFT initialized from the reconstructed orbitals. Use `refine: true` for this path and for any subsequent real-time step. Run `dc.inp` first and keep `data_dcdft` in place. Check the last DC residual against the threshold before `gs.inp`. Check the conventional GS convergence marker before staging its restart for `rt.inp`. To test the same electron temperature without fragmentation, remove `dc` and specify top-level `temperatureK`.

The Desktop profile must point to an MPI-enabled SALMON binary and include an absolute `"mpiexec": "/usr/bin/mpiexec"` launcher path. Provide a total core count divisible by the number of ranks. The CLI equivalent adds `--mpiexec /usr/bin/mpiexec` to the earlier run command and sets threads **per rank**. This local launcher uses Open MPI host syntax and requires a compatible environment. Inspect all logs on failures. The CLI checks total DC residuals, reconstruction output, CheFSI residuals when applicable and conventional GS convergence separately. A manually imported DC log alone leaves convergence unverified. Only the aggregate iteration energy and global LCFO eigenvalues should be used for whole-cell analysis. Never sum overlapping fragment energies.

### What was tested

On local ARM64 Linux with SALMON 2.3.0, Open MPI and ScaLAPACK, the upstream four-rank `129_Si_dcdft_lcfo_chefsi` check passed. The largest error across its three reference eigenvalues was 1.63 × 10⁻¹³ Ha or less, with final CheFSI residual 8.59 × 10⁻⁸. This one-iteration regression checks the eigensolver only. On the Si₁₆ setup a separate CheFSI attempt failed to converge. Use the validated LAPACK path as a small-system reference. Do not ignore a failure or switch solvers silently.

The Si₁₆ two-rank LAPACK path reached a DC density residual of 4.35 × 10⁻⁸ at iteration 123. The conventional step reported convergence at iteration 9, followed by 32 time steps and 80 spectral samples. The complete run took 9.22 s. The Desktop profile reproduced the CLI result. Independent initialization of conventional DFT on the same cell, Γ, PZ and 300 K reported convergence at iteration 184. Its total energy differed by 0.000785 eV per cell and the KS gaps differed by 0.00815 eV (0.48656 vs 0.47841 eV). This discrepancy needs further convergence and occupation checks. The reduced conventional iteration count alone does not demonstrate faster end-to-end execution. No physical accuracy, optical convergence or large-scale speed claim follows from this smoke test.

## Request fields

- `kind: "salmon"`. Choose `task` from `dft`, `tddft_response` (impulse), `tddft_pulse` (Acos2 pulse).
- `atoms` lists [symbol, x, y, z] in Å. Isolated boxes are centered at zero. For periodic orthorhombic solids use `periodic: true`, positive `cellA`, `grid` and `kgrid` triples. For fractional sites in [0,1) set `coordinates: "fractional"`. Use raw input for oblique cells or non-neutral or spin-polarized calculations.
- `pseudos` maps each element to its file name, integer valence and local channel `lloc`. Optional `lmax` limits the angular momentum. Ensure every value agrees with the actual file. PZ with the exercise potentials is the reference setup. An XC name alone does not establish support or numerical accuracy.
- `nstates`, `nscf`, `threshold` set the orbital count, maximum iterations and GS convergence threshold. Real-time tasks use `steps`, `dtFs` and unit vector `polarization`. For an impulse use `deEV` and `nenergy`. For a pulse set `photonEV`, `intensityWcm2` and `durationFs`.

## Local execution checks

SALMON 2.3.0 was compiled from the official source archive on ARM64 Ubuntu under WSL using GNU Fortran 15.2, CMake, BLAS and LAPACK. All four short jobs used a single process, two OpenMP threads, PZ and the supplied exercise pseudopotentials. The CLI ran ground-state DFT first and checked the convergence marker before propagating. Times include both solver steps and restart staging.

| Test | Grid / k points | Real-time steps | Total energy (eV) | KS gap (eV) | Seconds |
|---|---|---:|---:|---:|---:|
| C₂H₂ impulse, 9 × 9 × 10 Å | 32 × 32 × 36, isolated | 64 | −340.52617639 | 6.80011526 | 12.72 |
| Si impulse, 5.43 Å cubic | 12³ / Γ | 32 | −840.62648781 | 0.38393869 | 0.82 |
| Si impulse, 5.43 Å cubic | 12³ / 4³ | 32 | −850.76385253 | 1.06020364 | 46.92 |
| Si pulse, 5.43 Å cubic | 12³ / Γ | 512 | −840.62648781 | 0.38393869 | 2.62 |

Acetylene used the geometry and 0.00125 fs step in the example, with the smaller cell and grid above. Silicon used the eight fractional sites in SALMON exercise 4, 32 states and a 0.002 fs step. Impulses generated 80 energy samples at 0.01 eV spacing. The pulse used a 1 fs envelope, 6 eV and 10¹¹ W/cm². The Desktop bridge also reproduced the Γ-point Si impulse with one thread, rejected a raw deck and rejected an unrelated request. These are execution checks. The Γ versus 4³ gap difference illustrates k-point sensitivity. The short propagation windows cannot establish quantitative optical spectra. Neither these timings nor the band gaps imply a speed or accuracy advantage.

## Output and quality checks

`calculate(spec)` returns `format: "aether.salmon.v1"`, `status`, `warnings`, `files`, `requiredFiles`, `table`, `plots` and `results`. For offline import provide `outputs` mapping filenames to text. Include ground-state stdout for convergence. A GS energy or a zero exit code alone is insufficient. Supply files from a single calculation. Raw source text can also be supplied as `input`.

Read the oscillator-strength distribution for a molecule or the imaginary dielectric response for a crystal. Compare polarization components on the same axis. Preserve the reported units, particularly eV versus atomic units. A Kohn–Sham gap is distinct from an optical absorption onset. Check cell, spatial mesh, k points, time step, unoccupied states and propagation length separately. The example's 6.25 fs window corresponds to h/T ≈ 0.66 eV even at a 0.01 eV output spacing.

Offline tests use `python tests/salmon_test.py`. Optional archive checks use `SALMON_EXERCISES` pointing to a folder containing the [molecule GS](https://salmon-tddft.jp/webmanual/v_2_0_1/exercise_zip_files/01_C2H2_gs.zip), [molecule response](https://salmon-tddft.jp/webmanual/v_2_0_1/exercise_zip_files/02_C2H2_lr.zip), [Si GS](https://salmon-tddft.jp/webmanual/v_2_0_1/exercise_zip_files/04_bulkSi_gs.zip) and [Si response](https://salmon-tddft.jp/webmanual/v_2_0_1/exercise_zip_files/05_bulkSi_lr.zip) archives with `sal-` prepended to each filename. The logs identify release 2.0.0. These archives verify format compatibility and are not independent physical benchmarks for 2.3.
