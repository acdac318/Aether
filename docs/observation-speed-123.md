# Driven observations and paired isotope trajectories

Run checkout commands from `source/` unless specified otherwise.

The native path is optional. Run the following from the local source tree to build it with a trusted compiler for the active Python. Use the second command instead of the first on Windows x64.

```sh
python tools/build_observation.py --cc cc
python tools/build_observation.py --zig /path/to/zig.exe
```

The installed Python package includes both C sources and its own build helper. No automatic compiler downloads or binary installation occur on job submission. The default library loader checks the build record against both local sources and the binary. A missing or mismatched build falls back to the Python solver. Set `AETHER_OBSERVATION_NATIVE=0` to use the Python implementation for controls. Do not accept external library paths from job inputs.

### What changed

* Paired H/D trajectories share the original bath data and interpolant. Use the four locally nonzero weights of the same cubic B-spline, after checking the factorization. There is no mode truncation or low-rank cutoff. A complex orthogonal sine transform and trajectory propagation share buffers. The original native grids are 31, 63, 127 and 255 points. [Larger grids](observation-speed-126.md) of 511, 1023 and 2047 points use a separate native entry point in newer builds. The fallback keeps the requested grid.
* Independent replicas can run in a bounded thread pool. The model, mass dependence, random sample, trajectory order, time step, output spacing and acceptance criteria stay fixed. Use an explicit job `cores` budget. `AETHER_OBSERVATION_THREADS` may cap concurrency. The effective limit also considers CPU availability and the number of independent trajectories.
* Driven Lindblad trajectories keep the prescribed pulse edges, measurement times and selected outcomes. The small-matrix kernel processes the integration loop, jump counts and repeated measurements. Larger supported matrices retain a batched LAPACK check of positivity. Exact zeros can be separated from the decay matrix without dropping small nonzero rates. Above the configured size or workspace limits the Python path remains available.
* Repeated positive-operator measurements reuse roots only for matching operators. Spectral projectors are already their own positive square roots. Avoiding a second square root of roundoff in the null space prevents spurious coherence. Physical constants use the same binary64 values as the prior SciPy expressions. Matrix exponentiation imports SciPy only when required.
* Use `python -I -B bridge/observation_stream.py --cores 16` for multiple trusted local calculations. Write one complete JSON job per line to stdin. Read one response per line, including the index and success flag. Supported engines are `esipt` and `open`, with an 8 MiB input limit per line. EOF closes the process. Each job has independent input and output. The parent enforces memory and wall-time limits. No network listener is created.

### Measurement

The HBQ case starts in a photoexcited state with a prepared bath. The finite pulses with repeated observations are independent driven systems. These calculations do not establish an absolute photochemical quantum yield or equivalence to a full driven HBQ experiment.
