# Streamed periodic density, Hartree projection and LDA

Run the commands below from the `source/` directory of the research source archive.

The periodic Γ-point solver now projects the unweighted electronic spectrum into nuclear fields before applying the Coulomb multiplier in place. The original FP64 grid, FFT worker count, normalization, factors for positive frequencies, radial order and SCF tests are preserved. The change is limited to factored single-rank streamed isotope steps. MPI and other layouts retain their own FFT ownership rules.

## Working memory

For an odd grid with dimensions Nx, Ny, Nz, the old isotope step made a second complex half-spectrum of Nx × Ny × (Nz + 1)/2 elements. The new path uses at most 1,024 reciprocal rows of scratch for the conjugated projection. A paired-site kernel may need more space for restoring site order, up to 131,072 complex elements. The original array then holds the weighted Hartree spectrum.

| Grid | Previous second spectrum | New projection scratch upper bound |
| --- | ---: | ---: |
| 81³ | 4.10 MiB | 2 MiB |
| 247³ | 115.43 MiB | 2 MiB |

These figures count the FP64 complex array only. They are calculated storage requirements, not peak resident memory measurements. The solver still needs the original spectrum, real grids, atomic orbitals, nuclear shell data and FFT working memory.

The phase builder selects the requested sites on each one-dimensional axis before expanding rows of the two-dimensional product. It broadcasts one contiguous run of y coordinates at a time. This avoids intermediate gathers of every atom for each subset. Dense occupied-density evaluation also writes directly into its result and scales it in place.

## Exchange and correlation

On the single-rank native route, blocked LDA/VWN can use independent workers if `OMP_NUM_THREADS=1`. The worker count is bounded by the job's core count, `AETHER_RUST_THREADS` and the number of remaining blocks. The first 131,072 values initialize the functional on the calling thread. Subsequent workers evaluate disjoint blocks and write disjoint output slices. The energy uses the same full-length dot product after all workers finish. Small grids retain the serial path. Inspect `acceleration.xcWorkers` and `acceleration.streamedIsotopeFFT` for the selected route.

## Local validation

Windows ARM64 host, x64 Python, PySCF 2.15.1, the [same Rust build](rust-speed-98.md) and C radial library for both solver versions. The driver warms each path once, alternates order and checks all three states after each run. Background activity varied considerably, so a change in a single wall time is weak evidence.

| Test | Repeats per version | Median wall time before → after | Median process CPU time before → after |
| --- | ---: | ---: | ---: |
| LDA/VWN on 917,517 points, 1 → 4 workers | 5 | 2.194 → 0.801 s | 0.500 → 0.422 s |
| Periodic H₄, GTH-SZV, 35 × 67 × 35, 1 core | 5 | 1.088 → 1.104 s | 0.484 → 0.500 s |
| Periodic H₄, GTH-SZV, 81³, 4 cores for both versions | 3 | 3.814 → 2.584 s | 2.453 → 2.297 s |

LDA/VWN produced bitwise identical potential arrays and field energies, with a 2.74× median wall-time ratio for this operation. The small serial H₄ job showed no speed gain. It returned identical clamped, H and D results and traces. The asymmetrically displaced periodic hydrogen fixture exercises the numerical path only.

At 81³ the four-core H₄ comparison measured a 1.48× median ratio across the entire clamped, H and D job. The three paired wall times were 3.814 → 2.584, 2.892 → 2.304 and 8.073 → 4.892 seconds. Every run had state digest `4fb7b30424216fd49565329514467f053f81872113d7a0d387e8fe2674f8bd87`. This compares implementations at the same core count. The one-core row uses a different grid, so the two rows cannot be used to estimate parallel scaling.

The eight-atom LiH/LiD regression used four quantum nuclei, GTH-DZVP and an 81³ grid. The updated solver retained the three stages' 9, 7 and 6 cycles and their complete state digest `c51d6b9b2b062dcdf4d2292c241d0f23a2337bc5000e8505a13fb3ad80fb9b20`. This checks numerical consistency at fixed settings. The physical convergence of these models is a separate question.

## Reproduction

Configure the native paths as described in [Rust kernels](rust-kernels.md). Supply a trusted previous bridge directory to repeat full paired calculations. Without it, the script tests the density, projectors and XC independently.

```sh
python tests/periodic-speed-99.py --previous previous/bridge --workers 4 --repeats 5
python tests/periodic-speed-99.py --previous previous/bridge --workers 4 --repeats 3 --parallel-cell
python tests/rust_memory.py
```

The optional parallel-cell run requires both native libraries. Each timing includes the Python calculation, trace serialization and consistency digest. Interpreter launch and loading of the solver file are outside the timed interval.
