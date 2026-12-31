# Quantum Observation with a finite electronic basis

Use `aether_research.observation_open.evolve(model, light, sample)` when the experiment prepares, drives or measures a density matrix. Use the [grid engine](observation-wave.md) for spatially resolved nuclear motion. Both require NumPy and SciPy.

## A three-state example

A pulse excites state 1 from state 0. Population can return to state 0 or leave the cage for state 2. A weak probe at 8 fs distinguishes the excited state imperfectly. This synthetic example supplies phenomenological rates to illustrate a detection record.

```python
from aether_research.observation_open import evolve, convergence

m = dict(
    hamiltonian=[[0, 0, 0], [0, .9, 0], [0, 0, .2]],
    initial={"state": 0}, duration=20, dt=.04, stride=100,
    dipoles={"x": [[0, 6, 0], [6, 0, 0], [0, 0, 0]]},
    jumps=[
        {"name": "return", "from": 1, "to": 0, "rate": .035},
        {"name": "escape", "from": 1, "to": 2, "perMolar": .2},
        {"name": "dephase", "from": 1, "to": 1, "rate": .04}
    ],
    observables={"excited": [[0, 0, 0], [0, 1, 0], [0, 0, 0]]},
    observations=[dict(time=8., name="probe", effects={
        "hit": [[.05, 0, 0], [0, .7, 0], [0, 0, .05]],
        "miss": [[.95, 0, 0], [0, .3, 0], [0, 0, .95]]
    })]
)
light = dict(pulses=[dict(amplitude=.3, energy=.9, center=4., fwhm=2.)])
sample = dict(concentrationM=.25)
result = evolve(m, light, sample)
for r in result["trace"]:
    print(r["time"], r["observables"]["excited"], r["jumpCounts"]["escape"])
print(result["observations"][0]["probabilities"])
print(convergence(m, light, sample)["finalTraceDistance"])
```

| Time (fs) | Excited population | Mean escape count |
| ---: | ---: | ---: |
| 0 | 0 | 0 |
| 4 | 0.112053 | 0.001397 |
| 8 | 0.246475 | 0.054068 |
| 12 | 0.175434 | 0.095857 |
| 16 | 0.124869 | 0.125601 |
| 20 | 0.088878 | 0.146773 |

The probe gives a hit probability of 0.210209. The example averages over hits and misses. To condition the subsequent propagation on a hit, set `m["observations"][0]["outcome"] = "hit"` before calling `evolve`. The chosen record's probability appears in `metadata.postselectionProbability`. For several probes this is the product of successive conditional probabilities. `logPostselectionProbability` retains the log likelihood. Conditioning cannot be applied to an outcome of zero or numerically unresolved probability.

## Model and units

- `hamiltonian` is a Hermitian matrix in eV. `initial` takes a zero-based `state` or a positive semidefinite `density` of trace one. Python accepts complex arrays. JSON represents a complex matrix with `{"real": [[...]], "imag": [[...]]}`.
- `dipoles` holds Hermitian Cartesian matrices in Debye. Omitted components vanish. In the length gauge the field contributes $-\boldsymbol{\mu}\cdot\mathbf E(t)$.
- `duration` and maximum `dt` use fs. The solver divides the interval into equal steps, then splits steps at probe times and rectangular pulse edges. `stride` controls the saved record. Every observation produces a checkpoint after the update. Coincident events execute in the order supplied.
- Each jump has a unique name and a dimensionless matrix $C_j$ supplied as `operator` or $|\mathrm{to}\rangle\langle\mathrm{from}|$. The Lindblad operator is $L_j=\sqrt{k_j} C_j$. The rate law is $k_j=k_{0j}+k_{1j}c$, using `rate` in fs⁻¹, `perMolar` in fs⁻¹ M⁻¹ and `sample.concentrationM` in mol/L. A jump with `species` reads `sample.concentrationsM[species]`. A projector onto state 1 (`from=to=1`) damps coherence with another state at $k_j/2$.
- `jumpCounts` integrates $\mathrm{tr}(L_j^\dagger L_j\rho)$ through the dissipative substeps. Counts can exceed one when a channel fires repeatedly. They are ensemble means. In a selected record, only subsequent intervals use the conditioned density. Earlier counts are not inferred retrospectively.
- `observables` maps names to Hermitian matrices. Trace rows give expectation values without disturbing the state. An event in `observations` supplies either an `observable` name for a spectral measurement or a complete `effects` map for a positive operator-valued measure (POVM). Spectral outcomes are indexed by strings `"0"`, `"1"`, … in increasing eigenvalue order, retaining coherences within degenerate eigenspaces. `observations` reports the eigenvalues, probabilities and populations before and after each event.

## Polarized light and delayed pulses

Fields from all `light.pulses` add coherently. For $s=t-\mathrm{center}-\mathrm{delay}$,

$$
\mathbf E(t) = A f(s) [\mathbf u\cos\theta + \eta\mathbf v\sin\theta],
\qquad \theta= E_\gamma s/\hbar + \mathrm{phase} + \tfrac12\mathrm{chirp}\,s^2.
$$

`amplitude` is the major-axis peak scale $A$ in V/Å. `energy` is the carrier photon energy in eV. Time parameters are in fs, phase in radians, chirp in rad/fs². `shape="gaussian"` uses $f=\exp[-4\ln(2)(s/\mathrm{fwhm})^2]$ for the **field amplitude**. `shape="rectangular"` uses a unit window of width `fwhm`. `axis` and `secondary` are normalized perpendicular real 3-vectors. The signed `ellipticity` $\eta$ controls handedness relative to these axes.

| polarization | Allowed ellipticity |
| --- | --- |
| linear | 0, the default |
| circular | +1 or −1 |
| elliptical | strictly between −1 and 1, excluding zero |

For a delayed circular pulse append the following entry to the pulse list. Supply both dipole components when both are physically active.

```python
light["pulses"].append(dict(amplitude=.08, energy=.9, center=4., delay=5.,
                            fwhm=2., phase=.4, chirp=.03, polarization="circular",
                            axis=[1, 0, 0], secondary=[0, 1, 0], ellipticity=-1))
```

## Validation and scope

Without pulses or measurement events, the solver can evaluate the evolution directly from the initial density at every time. The `field-free-exact` method covers isolated systems and diagonal Hamiltonians with diagonal dephasing operators and independent single-transition decays. A decay source must receive no population from another jump. The solver integrates the occupation of each level to count dephasing events, including events on newly populated levels. Here “exact” describes the solution of the supplied finite model up to floating-point error.

Driven systems, measurement events, cascades and more general couplings use `lindblad-strang-midpoint`. The midpoint Hamiltonian rotates the state before and after the matrix exponential of the Lindblad dissipator. This symmetric splitting is second order for smooth drives. Both methods check trace, Hermiticity and the smallest eigenvalue at every step. Neither projects an evolved density onto the positive cone. Measurement uses the Lüders instrument $K_j=\sqrt{E_j}$. The POVM alone does not determine the physical disturbance, so a detector with a different instrument requires another model.

`convergence` halves the step while retaining the same comparison times. It reports maximum changes separately for populations, observables, jump counts and event probabilities, as well as the final trace distance. The example above gave a trace distance of $4.31\times10^{-5}$. Resolve the shortest optical period, fastest relaxation and narrowest pulse. Grid agreement alone does not validate rate data.

`python tests/observation_open_test.py` checks analytic relaxation, pure dephasing, pulse areas, interference, polarization, a degenerate projector, conditional POVMs and time refinement against direct integration of the master equation.

The bath is Markovian. Rates and cage states are inputs. This calculation does not derive solvent interactions, first-principles rates, transport, photon statistics or a nuclear wavepacket. Dense dissipative propagation stores a matrix of dimension $n^2 + n_\mathrm{jumps}$ for $n$ states. Use a small physically motivated basis and test its adequacy separately.
