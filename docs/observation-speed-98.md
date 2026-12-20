# Faster propagation and optical readout for small models

Run the commands below from the `source/` directory of the research source archive.

The largest measured gain was in the two-state open-system calculation. A driven 2,000-step trajectory took 79 ms compared with 358 ms in the previous research source. The largest absolute change anywhere in its returned data was 1.91 × 10⁻¹⁴. These are synthetic inputs with prescribed Hamiltonians, dipoles and rates. Electronic structure generation and hardware jobs are outside the timing.

## What changed

* **Open systems.** Profiling showed repeated matrix exponentials, trace checks and eigensolver calls at almost every step. For an exactly Hermitian two-state Hamiltonian, subtracting its mean energy leaves a matrix whose square is proportional to the identity. Its exponential follows directly from a sine and a cosine, including the continuous zero-gap limit. Evaluate independent midpoint rotations in groups of up to 256, then advance the density matrix in time order. Other systems retain the general exponential. Check normalization, Hermiticity and positivity for every state in bounded batches. Flush the checks on both sides of each scheduled measurement.
* **Coupled nuclear motion.** Compute the four entries of the local doublet rotation directly and batch spatially uniform pulse rotations. Reuse work arrays for absorber loss, precompute grid indices for boundary and momentum checks, dispatch one-dimensional grids to the one-axis FFT and skip exact identity rotations. The step size, absorber overlap rule, kinetic operator and trace sampling remain unchanged.
* **Detector response.** Evaluate Gaussian bin integrals in bounded blocks across unequal delays. Keep the existing eight-standard-deviation window, causal or held boundary and per-row dot product. The absorption model still blurs photon counts before taking logarithms.

## Matched timings

Windows, Python 3.13, NumPy 2.4.4 and SciPy 1.17.1, one numerical thread. The baseline uses the research source at commit `9dbc17c561e10800f65b5dbd4a827dfd099e3a97`. Both implementations receive identical inputs, run once for comparison, then run seven times each in alternating order. Times below are medians of wall time for the complete Python calculation and construction of its returned records, excluding imports, input preparation, file I/O and JSON encoding. The ratio divides the two medians. Execution times varied on the shared machine, so the ratios describe this run.

| Model | Before (ms) | After (ms) | Ratio | Maximum absolute difference |
|---|---:|---:|---:|---:|
| Driven Lindblad doublet, 20 fs | 357.946 | 79.330 | 4.51× | 1.91 × 10⁻¹⁴ |
| Same bath without light | 135.866 | 49.175 | 2.76× | 0 |
| Nonadiabatic crossing, 256 points | 126.510 | 98.555 | 1.28× | 0 |
| Two-dimensional crossing, 64 × 16 | 163.260 | 127.000 | 1.29× | 0 |
| Same grid with a pulse | 297.048 | 227.429 | 1.31× | 0 |
| Transient absorption, 4,096 delays | 318.430 | 177.750 | 1.79× | 0 |
| Uniform driven doublet, 128 grid points | 157.103 | 72.487 | 2.17× | 0 |

The comparison traverses all returned numbers including time traces, diagnostics and the final populations. A zero means equality of the returned numerical values on this host. It does not bound physical model error. Both versions use double precision. Independent controls check the exact matrix exponential, off-grid pulse edges, measurement conditioning, every positivity inspection, spatially uniform and grid-resolved dipoles, and the original scalar response integral.

## Repeat the checks

From the folder containing `bridge`, `examples` and `tests`, run these commands. The last command imports the three Python modules from an explicitly selected trusted baseline checkout and emits all timing samples as JSON lines.

```sh
python -IB tests/observation_speed_98_test.py
python -IB tests/observation_open_test.py
python -IB tests/observation_wave_test.py
python -IB tests/observation_instrument_test.py
python -IB tests/observation_speed_98_test.py --benchmark /path/to/old/source/bridge
```
