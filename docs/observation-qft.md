# A quantum Fourier circuit for nuclear motion

`observation_qft` propagates a single pure nuclear wavepacket on a one-dimensional periodic grid. It prepares the packet, applies position- and momentum-dependent phase gates and returns a final position distribution. The simulator is Qiskit Statevector on the local CPU. No backend account, submitted job or shot sampling is involved.

## Example

From the source checkout, use NumPy, SciPy and Qiskit. The wheel module is `aether_research.observation_qft`.

```python
import numpy as np
from bridge.observation_qft import calculate, build_circuit
from bridge.observation_wave import propagate

x = np.linspace(-3., 3., 32, endpoint=False)
model = dict(
    axes=[dict(min=-3., max=3., points=32, mass=1.)],
    states=1,
    potential=(.75*x*x + .06*x**3 + .035*x**4).tolist(),
    initial=dict(center=[-.35], sigma=[.29], momentum=[-2.7]),
    dt=.23, duration=1.,
    detectors=[dict(name="right", axis=0, weights=(x > 0).astype(float).tolist())]
)
for mass in [1., 2.]:
    sample = dict(masses=[mass])
    out = calculate(model, sample)
    baseline = propagate(model, sample=sample)["trace"][-1]
    print(mass, out["detectors"]["right"], baseline["detectors"]["right"],
          out["maxProbabilityError"], out["maxAmplitudeError"],
          out["twoQ"], out["twoQDepth"], out["timings"])
circuit = build_circuit(model, measure=True)
print(circuit.count_ops())
```

The example is a synthetic anharmonic potential. The detector sums occupation at positive positions. It does not record first arrival or irreversible product formation. The mass override changes nuclear motion while retaining the same preparation for this numerical comparison.

## Grid and phase conventions

Let \(N=2^n\) and \(x_j=x_{\min}+j\,\Delta x\), with \(j=0,\ldots,N-1\). The upper endpoint is excluded. Grid points and standard deviations are in Å. The input field `momentum` is the angular wave number in Å⁻¹, and the initial phase is \(+k(x-x_0)\). Position amplitudes include the square root of the cell width. Their squared moduli sum to one. The integer bitstring value identifies the position index, with qubit zero least significant.

Use eV for the real, static potential, u for the effective mass and fs for time. The solver uses \(\hbar\) in eV fs and \(C=\hbar^2/(2m_u)\) in eV Å², where \(m_u\) is the unified atomic mass constant. The time step is shortened if necessary to reach the final time in an integer number of steps. For one step of duration \(h\) the symmetric splitting is

\[
U_h \simeq D_V(h/2) F D_T(h) F^\dagger D_V(h/2),\qquad
F_{jk}=N^{-1/2}\exp(2\pi i jk/N).
\]

- The diagonal phase in position space is \(\exp[-ihV(x_j)/\hbar]\) for a full step. Adjacent potential half steps are combined.
- The inverse QFT \(F^\dagger\) uses the negative exponential sign of the forward CPU FFT.
- The signed Fourier index \(s\) runs through \(0,\ldots,N/2-1,-N/2,\ldots,-1\). Its kinetic energy is \((C/m)[2\pi s/(N\Delta x)]^2\) for mass \(m\) in u. The kinetic phase is \(\exp[-ihT_s/\hbar]\).
- Write \(s=\sum_j w_j b_j\) in two's complement. The most significant bit carries negative weight. Since \(b_j^2=b_j\), the square requires at most \(n\) phase gates and \(n(n-1)/2\) controlled phases. Reversing the wire weights compensates for omitted bit-reversal SWAPs in both Fourier transforms.

## What is checked

`calculate` compares the decomposed circuit with an independent NumPy FFT propagation at the same time step. Amplitude error removes one unobservable global phase. The output also includes the norm error, per-site probabilities, mean position, standard deviation and optional detector averages. `gateCounts`, `gates`, `depth`, `twoQ` and `twoQDepth` include preparation and propagation after decomposition to RZ, SX, X and CX at optimization level 1. No hardware connectivity is imposed. The two-qubit depth counts only layers of two-qubit operations. `build_circuit(..., measure=True)` additionally attaches position readout.

Run `python tests/observation_qft_test.py` for two mass settings checked against all 32 site weights from the existing SciPy FFT wave solver. The tests also compare a superposition of positive, negative and Nyquist Fourier modes to analytic free motion with a constant potential. These tests establish discrete propagation consistency. Physical applications still need domain, spatial grid, potential surface and time-step convergence checks. Periodic wraparound can affect both solvers equally.

The circuit builder limits \(N(\mathrm{steps}+1)\) to 16,384, with at least four grid points. Dense preparation and a general position potential can cost order \(N\) gates even though the kinetic phase uses order \(n^2\). Thermal ensembles, absorbing layers, time-dependent fields and coupled surfaces are outside this helper. The local timings separately record the FFT control, circuit construction and compilation, statevector simulation and full call. They establish no hardware speed advantage.
