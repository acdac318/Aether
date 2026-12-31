# Coupled nuclear wavepackets in Quantum Observation

`aether_research.observation_wave.propagate(model, light=None, sample=None)` propagates a wavepacket or a thermal mixture on coupled electronic surfaces. A competing product accumulates only when probability enters its absorbing region. A calculation can retain substantial population in the interaction region when the run ends.

## Input and observable conventions

| Field | Physical meaning |
| --- | --- |
| `axes` | One entry per orthogonal coordinate with `min`, `max` in Å, `points` and effective `mass` in u. Use `np.linspace(min, max, points, endpoint=False)`. |
| `states`, `potential` | Number of electronic states and the Hermitian diabatic potential in eV. Shape is `(*grid, states, states)` or a constant `(states, states)`. A single final state index specifies diagonal surfaces. A single-state potential may be a scalar or an array on the grid. |
| `initial` | Gaussian with `center`, coordinate standard deviations `sigma`, optional wave numbers `momentum` in Å⁻¹ and a zero-based electronic `state` or coherent `amplitudes`. A full `wavefunction` of shape `(*grid, states)` can replace this preparation. |
| `sample` | Override axis masses with `masses`. `temperature` in K defaults to zero. A fixed pure preparation only changes through its supplied data and the kinetic operator. |
| `dipole`, `light.pulses` | Hermitian dipole matrix projected along the polarization in Debye. Every Gaussian pulse supplies `energy` in eV, `amplitude` in V/Å, `center` and field-amplitude `fwhm` in fs, optional `phase` in radians. |
| `products` | List of absorbing regions with unique `name`, zero-based `axis`, `side` equal to `left` or `right`, `start` in Å, `strength` in eV, optional `power` (default 2) and optional electronic `state`. |
| `detectors` | Each passive detector has a unique `name`, an `axis`, optional `state` and nonnegative `weights` sampled on that axis. Use weights between 0 and 1 for a population window. |
| `duration`, `dt`, `stride` | Final time in fs, maximum timestep in fs and output interval in steps. The solver shortens the step uniformly if needed to reach the final time. |

A pure packet is normalized once. Use `initial.components` for an incoherent mixture, with fixed `weight` values or energies in eV under `energy` plus optional degeneracy weights. In the latter case the code normalizes Boltzmann factors over the supplied preparations. An alternative is `initial.forceConstants` in eV/Å² for separable harmonic preparation. Each oscillator spacing and spatial width then varies with isotope mass. `thermalTolerance` controls the omitted weight of the harmonic product distribution. Truncation does not account for insufficient spatial resolution of high oscillator levels.

## Propagation, absorption and measurement

The solver uses a Cartesian FFT kinetic propagator and diagonalizes the local electronic matrix $V(q)-\mu(q)E(t)$ at the temporal midpoint. The off-diagonal entries of $V$ couple diabatic states. Pure adiabatic energies alone omit nonadiabatic transitions. The code assumes constant diagonal effective masses, with no derivative couplings, coordinate metric or thermal bath during propagation.

Each step applies a half absorber, half local evolution, full kinetic evolution, half local evolution and half absorber. Each absorber $W_j$ rises polynomially from its onset to the box edge. For a state and grid site with $W=\sum_j W_j>0$, loss attributed to channel $j$ in a half step is

$$
\delta P_j = |\psi|^2 \frac{W_j}{W} [1-\exp(-W\,\Delta t/\hbar)].
$$

This partitions overlapping losses without double counting. Physically distinct products still need distinguishable outgoing regions or states. The code does not infer asymptotic product labels.

- `products` gives cumulative loss per channel relative to the **initial sample**. `survival` gives the remaining population. `balanceError` is their sum minus one. Populations are never renormalized after propagation starts.
- `branches` conditions on total absorbed population and is undefined below the numerical floor `metadata.branchFloor`. The output is not normalized per absorbed photon. A molecular quantum yield would also need a justified absorption measurement.
- `trace[].flux` gives the change in each channel's accumulated loss divided by the reporting interval in fs. The first entry gives the instantaneous sink rate. This differs from a signed probability current through an internal surface.
- `trace[].detectors` integrates the surviving density against each response window relative to the initial sample. `meanPosition` and `positionStd` describe the surviving population. The windows are passive and do not collapse the wavefunction. See [finite-basis observations](observation-open.md) for conditional measurements.

Use `convergence(model, light, sample, refined)` with a second model evaluated independently at twice the number of grid points along every axis. The check compares both timesteps on both grids, verifies shared inputs and reports changes in endpoint populations and detector traces. Inspect `initialAbsorberPopulation`, `maxEdgePopulation` and `maxHighKPopulation` (above 80% of any axis's Nyquist wave number). FFT boundaries are periodic. Test box size, absorber onset, strength, propagation duration and model validity separately.

## Numerical implementation

For a single separable Gaussian or harmonic preparation with spatially constant electronic matrices and no absorbing boundaries, the kinetic evolution separates along the axes and commutes with the electronic rotations. The solver evaluates the one-dimensional Fourier phases in time blocks, retaining all midpoint rotations in order. This avoids allocating a full product grid. The edge diagnostic still considers every propagation step. The high-momentum probability is invariant in this case.

A coordinate-dependent surface, an arbitrary supplied wavefunction, competing products or a mixture of preparations uses the coupled grid. Spatial planes are contiguous for the FFTs. When the channel weights fit in 16 MiB, the two adjacent absorber losses share one density evaluation. The checkpoint between them includes only the first loss. Larger weight arrays use the individual half steps. The algorithm pools centered second moments across batches to keep a narrow packet's width stable when the coordinate origin is shifted.

## Reproducible two-coordinate H/D example

Run [examples/observation_packet.py](../source/examples/observation_packet.py) from a checkout with NumPy and SciPy installed. Install the Python package at the repository root, then run these PowerShell commands in the source directory.

```powershell
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
python examples/observation_packet.py
```

The example is an analytic model with two coupled states. Their forces point toward opposite ends of $x$. The transverse coordinate $y$ changes both the surface energies and the coupling. The initial state is the ground packet of a separate harmonic preparation on electronic state 0. No incident pulse is assumed. The only parameter changed between runs is the $x$ mass (1.007825 or 2.014102 u). The harmonic width changes accordingly. No isotope-specific fit or branching input is used.

The detector weights state 1 by $\exp[-(x+0.8)^2/(2\times0.18^2)]$ with $x$ in Å. Output includes all 45 samples at 1.6 fs intervals. Endpoint values below use 128 × 32 sites and a 0.16 fs step to 70.4 fs.

| Mass label | Left | Right | Remaining | Largest window population | Sample time (fs) |
| --- | ---: | ---: | ---: | ---: | ---: |
| H | 0.152365 | 0.512570 | 0.335066 | 0.048548 | 30.4 |
| D | 0.097021 | 0.343722 | 0.559257 | 0.049112 | 41.6 |

Each row required four propagations including refinements. The coarse calculation used 64 × 16 sites at 0.32 fs. The first three changes below are the largest absolute differences in any endpoint product, electronic population or remaining probability relative to that coarse calculation. The detector column takes the maximum over all shared times after both refinements.

| Mass label | Halve dt | Double both grid sizes | Refine both | Detector change | Fine balance error, max |
| --- | ---: | ---: | ---: | ---: | ---: |
| H | 3.04 × 10⁻⁵ | 1.47 × 10⁻⁵ | 2.53 × 10⁻⁵ | 1.54 × 10⁻⁶ | 7.51 × 10⁻¹⁴ |
| D | 2.62 × 10⁻⁵ | 1.68 × 10⁻⁵ | 1.02 × 10⁻⁵ | 1.27 × 10⁻⁶ | 9.57 × 10⁻¹⁴ |

The heavier packet reaches its sampled maximum 11.2 fs later in this constructed example. The sampled maximum depends on the window and time resolution. The substantial remaining population prevents an asymptotic interpretation of the endpoint branches. No experimental molecule, fluorescence efficiency or solvent environment is represented. The reported deltas measure sensitivity to the tested discretizations, with no bound on model error.
