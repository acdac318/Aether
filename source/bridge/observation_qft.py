"""Closed, one-dimensional nuclear wavepacket circuit with a CPU FFT control."""
import math
from pathlib import Path
import runpy
import time

import numpy as np

# Use the same unit conversion, sampling conventions and initial state as the
# coupled-grid solver. Neither the circuit nor the control uses its propagator.
if __package__:
    from . import observation_wave as _wave
    _wave = vars(_wave)
else:
    _wave = runpy.run_path(str(Path(__file__).with_name("observation_wave.py")))
HBAR = _wave["HBAR"]            # eV fs
KINETIC = _wave["KINETIC"]      # eV Å² for one u
_check = _wave["_require"]


def _prepare(model, sample):
    _check(isinstance(model, dict) and (sample is None or isinstance(sample, dict)), "Expected a wave model.")
    sample = sample or {}
    _check(set(model) <= {"axes", "states", "potential", "initial", "duration", "dt", "stride",
                          "detectors", "products"} and not model.get("products"),
           "Only a static, closed system is supported.")
    _check(set(sample) <= {"masses", "temperature"} and sample.get("temperature", 0) == 0,
           "Supply masses for a single prepared packet without thermal averaging.")
    _check(_wave["_int"](model["states"], 1, "states") == 1 and len(model["axes"]) == 1,
           "Use one nuclear axis and one electronic state.")
    initial = model["initial"]
    _check(isinstance(initial, dict) and set(initial) <= {"wavefunction", "center", "sigma",
           "momentum", "levels", "state", "amplitudes"}, "Prepare one pure packet.")
    points = int(_wave["_int"](model["axes"][0]["points"], 4, "points"))
    _check(points & (points-1) == 0, "Use a power-of-two grid.")
    duration = _wave["_real"](model["duration"], "duration")
    dt = _wave["_real"](model["dt"], "dt")
    _check(duration > 0 and dt > 0 and math.isfinite(duration/dt), "Require positive finite times.")
    steps = max(1, math.ceil(duration/dt-1e-12))
    # Guard circuit synthesis separately from the FFT wave solver.
    _check(points*(steps+1) <= 16384, "Reduce the number of grid points or time steps for this circuit.")
    axes, masses = _wave["_geometry"](model, sample)
    x, mass = axes[0], float(masses[0])
    dx = float(x[1]-x[0])
    _check(dx > 0 and np.isfinite(x).all(), "Invalid spatial sampling.")
    v = _wave["_matrix"](model["potential"], (points,), 1, "potential")[..., 0, 0]
    _check(not np.any(v.imag), "The potential must be real.")
    v = np.broadcast_to(v.real, (points,))
    psi = _wave["_packet"](initial, axes, 1)[:, 0]
    _check(np.isfinite(psi).all(), "Invalid input state.")
    windows = {name: weights for name, (_, _, weights) in _wave["_detectors"](model, axes, 1).items()}
    return x, dx, mass, v, psi, steps, duration/steps, windows


def _kinetic_phases(circuit, scale):
    # Signed Fourier index k = sum_j w_j b_j, with reversed QFT output wires.
    # Since b_j²=b_j, exp(-i scale k²) requires n phases and n(n-1)/2 CPs.
    weights = [1 << b for b in range(circuit.num_qubits)]
    weights[-1] *= -1
    weights.reverse()
    for j, a in enumerate(weights):
        circuit.p(-scale*a*a, j)
        for k in range(j):
            circuit.cp(-2*scale*a*weights[k], k, j)


def _compile(prepared, measure):
    from qiskit import QuantumCircuit, transpile
    from qiskit.circuit.library import DiagonalGate, StatePreparation
    from qiskit.synthesis import synth_qft_full

    x, dx, mass, v, psi, steps, dt, _ = prepared
    n = len(x).bit_length()-1
    wires = range(n)
    circuit = QuantumCircuit(n, n if measure else 0, name="nuclear_packet")
    circuit.append(StatePreparation(psi), wires)
    # F has the positive sign. Synthesis without swaps gives R F, R = bit reversal.
    # Rewiring gives F R, so the first transform is R F† and neither uses SWAPs.
    forward = synth_qft_full(n, do_swaps=False).reverse_bits()
    half = DiagonalGate(np.exp(-.5j*dt/HBAR*v))
    full = DiagonalGate(np.exp(-1j*dt/HBAR*v))
    scale = dt/HBAR * KINETIC/mass * (2*math.pi/(len(x)*dx))**2
    circuit.append(half, wires)
    for step in range(steps):
        circuit.compose(forward.inverse(), inplace=True)
        _kinetic_phases(circuit, scale)
        circuit.compose(forward, inplace=True)
        # Combine adjacent half-steps between time slices.
        circuit.append(half if step == steps-1 else full, wires)
    if measure:
        circuit.measure(wires, wires)
    # Decompose before simulation so Statevector never materializes a dense QFT.
    return transpile(circuit, basis_gates=["rz", "sx", "x", "cx"], optimization_level=1,
                     seed_transpiler=0, num_processes=1)


def build_circuit(model, sample=None, *, measure=False):
    """Build the complete circuit including preparation and optional position readout."""
    _check(type(measure) is bool, "Use a Boolean for measure.")
    return _compile(_prepare(model, sample), measure)


def _fft(prepared):
    x, dx, mass, v, psi, steps, dt, _ = prepared
    half = np.exp(-.5j*dt/HBAR*v)
    momentum = 2*np.pi*np.fft.fftfreq(len(x), d=dx)
    kinetic = np.exp(-1j*dt/HBAR*KINETIC/mass * momentum**2)
    for _ in range(steps):
        psi = np.fft.ifft(np.fft.fft(psi*half, norm="ortho")*kinetic, norm="ortho")*half
    return psi


def calculate(model, sample=None):
    """Compare final complex amplitudes and probabilities without finite-shot noise."""
    start = time.perf_counter()
    from qiskit.quantum_info import Statevector
    prepared = _prepare(model, sample)
    x, dx, mass, _, _, steps, dt, windows = prepared
    t0 = time.perf_counter()
    cpu = _fft(prepared)
    t1 = time.perf_counter()
    circuit = _compile(prepared, False)
    t2 = time.perf_counter()
    actual = Statevector.from_instruction(circuit).data
    t3 = time.perf_counter()
    overlap = np.vdot(cpu, actual)
    phase = float(np.angle(overlap))
    p = abs(actual)**2
    reference = abs(cpu)**2
    difference = abs(actual*np.exp(-1j*phase)-cpu)
    norm_error = float(abs(p.sum()-1))
    _check(np.isfinite(difference).all() and difference.max() < 1e-8 and norm_error < 1e-8,
           "QFT result disagrees with the FFT control.")
    def moments(dist):
        avg = float(x @ dist / dist.sum())
        return dict(meanPosition=avg, positionStd=math.sqrt(float((x-avg)**2 @ dist / dist.sum())),
                    detectors={name: float(dist @ w) for name, w in windows.items()})
    return dict(format="aether.observation-qft.v1", engine="Qiskit Statevector",
                hardwareSubmission=False, shots=0, gridAngstrom=x.tolist(), dxAngstrom=dx,
                massU=mass, timeFs=steps*dt, steps=steps, dtFs=dt,
                qubits=circuit.num_qubits, gateCounts=dict(circuit.count_ops()),
                gates=circuit.size(), depth=circuit.depth(), twoQ=circuit.count_ops().get("cx", 0),
                twoQDepth=circuit.depth(filter_function=lambda op: len(op.qubits) == 2),
                probabilities=p.tolist(), reference=reference.tolist(), **moments(p),
                cpu=moments(reference), normError=norm_error, globalPhaseRad=phase,
                maxAmplitudeError=float(difference.max()), maxProbabilityError=float(abs(p-reference).max()),
                timings=dict(fftSeconds=t1-t0, compileSeconds=t2-t1, statevectorSeconds=t3-t2,
                             wallSeconds=time.perf_counter()-start))
