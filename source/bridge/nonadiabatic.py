"""Coupled one-dimensional, two-state nuclear wave packets in a real diabatic basis.

Read JSON from stdin and write JSON to stdout. Only NumPy is required.
The calculation never invokes an electronic structure engine.
"""
from __future__ import annotations

import json
import math
import sys

import numpy as np

AU_FS = 0.024188843265864
AMU_ME = 1822.88848621
LIMIT_BYTES = 8 * 1024 * 1024


def example():
    """Smooth, synthetic avoided crossing on a periodic FFT grid."""
    x = np.linspace(-20, 20, 1024, endpoint=False)
    v = 0.010 * np.tanh(1.2 * x)
    w = 0.005 * np.exp(-x ** 2)
    return dict(table=np.column_stack([x, v, -v, w]).tolist(), mass_u=1.0,
                center_bohr=-5.0, sigma_bohr=0.55, momentum_au=18.0,
                state=1, dt_fs=0.02, steps=1200, stride=10, refine=True)


def number(value, name, low, high):
    if type(value) not in (float, int) or not low <= value <= high:
        raise ValueError(f"Expected {name} between {low} and {high}")
    return value


def integer(value, name, low, high):
    if type(value) is not int:
        raise ValueError(f"Expected integer {name}")
    return number(value, name, low, high)


def run(spec, *, fuse_kicks=True):
    """Propagate a normalized Gaussian and report populations in both bases."""
    allowed = {"table", "mass_u", "center_bohr", "sigma_bohr", "momentum_au",
               "state", "dt_fs", "steps", "stride", "refine", "snapshots"}
    if not isinstance(spec, dict) or set(spec) - allowed:
        raise ValueError("Expected a single input object with known keys")
    table = spec.get("table")
    if (not isinstance(table, list) or not 64 <= len(table) <= 16384 or
            any(not isinstance(row, list) or len(row) != 4 or
                any(type(t) not in (float, int) or not -1e6 <= t <= 1e6 for t in row)
                for row in table)):
        raise ValueError("Use 64–16384 rows [x_bohr, V11_Ha, V22_Ha, V12_Ha] of finite numbers")
    x, v1, v2, coupling = np.asarray(table, dtype=float).T
    n = len(x)
    dx = (x[-1] - x[0]) / (n - 1)
    if dx < 1e-6 or not np.allclose(np.diff(x), dx, rtol=1e-8, atol=1e-12):
        raise ValueError("Use a strictly increasing uniform grid, dx >= 1e-6 bohr")
    mass = number(spec.get("mass_u"), "mass_u", 1e-4, 1e6) * AMU_ME
    center = number(spec.get("center_bohr"), "center_bohr", x[0], x[-1])
    sigma = number(spec.get("sigma_bohr"), "sigma_bohr", 2 * dx, n * dx / 8)
    if min(center - x[0], x[-1] + dx - center) < 4 * sigma:
        raise ValueError("Move the wave packet at least four sigma from both boundaries")
    nyquist = math.pi / dx
    momentum = number(spec.get("momentum_au", 0), "momentum_au", -nyquist, nyquist)
    if abs(momentum) + 3 / sigma >= nyquist:
        raise ValueError("Initial momentum support exceeds Nyquist limit. Reduce dx")
    state = integer(spec.get("state", 1), "state", 1, 2) - 1
    dt = number(spec.get("dt_fs"), "dt_fs", 1e-9, 10)
    steps = integer(spec.get("steps"), "steps", 1, 100000)
    stride = integer(spec.get("stride", 1), "stride", 1, steps)
    refine, snapshots = spec.get("refine", True), spec.get("snapshots", False)
    if type(refine) is not bool or type(snapshots) is not bool:
        raise ValueError("refine and snapshots must be booleans")
    samples = math.ceil(steps / stride) + 1
    if n * steps * (3 if refine else 1) > 80_000_000 or samples > 5001:
        raise ValueError("Reduce grid, steps or output samples (maximum 5001 samples)")
    if snapshots and samples * n > 250_000:
        raise ValueError("Snapshots exceed 250000 grid samples. Increase stride")
    k = 2 * np.pi * np.fft.fftfreq(n, dx)
    kinetic = k ** 2 / (2 * mass)
    mean, split = (v1 + v2) / 2, (v1 - v2) / 2
    gap_half = np.hypot(split, coupling)
    resolved = gap_half > 1e-13
    edge = (x < x[0] + .05 * n * dx) | (x >= x[0] + .95 * n * dx)
    tail = np.abs(k) > .85 * nyquist
    initial = np.zeros((2, n), dtype=complex)
    initial[state] = np.exp(-.25 * ((x - center) / sigma) ** 2 + 1j * momentum * (x - center))
    initial /= np.sqrt(np.sum(np.abs(initial) ** 2) * dx)

    def measure(psi, step):
        rho = np.abs(psi) ** 2
        populations = np.sum(rho, axis=1) * dx
        total = rho[0] + rho[1]
        norm = float(np.sum(populations))
        # Projectors (I ± D / |D|) / 2; keep true degeneracies unassigned.
        contrast = split * (rho[0] - rho[1]) + 2 * coupling * (psi[0].conj() * psi[1]).real
        projection = np.sum(contrast[resolved] / gap_half[resolved]) * dx
        unresolved = np.sum(total[~resolved]) * dx
        lower = .5 * (norm - unresolved - projection)
        upper = .5 * (norm - unresolved + projection)
        momentum_density = np.sum(np.abs(np.fft.fft(psi, axis=1)) ** 2, axis=0) * (dx / n)
        energy = np.sum(momentum_density * kinetic) + dx * np.sum(mean * total + contrast)
        sample = dict(step=step, time_fs=step * dt, norm=norm, p1=float(populations[0]),
                      p2=float(populations[1]), p_lower=float(lower), p_upper=float(upper),
                      p_degenerate=float(unresolved), energy_Ha=float(energy),
                      mean_x_bohr=float(dx * np.sum(x * total) / norm),
                      edge_probability=float(dx * np.sum(total[edge])),
                      high_k_probability=float(np.sum(momentum_density[tail])))
        if snapshots:
            sample["density_per_bohr"] = rho.tolist()
        return sample

    def propagate(factor):
        h = dt / AU_FS / factor
        # Exact local exp(-i V h/2) via V = mean I + D, D² = gap_half² I.
        scalar = np.exp(-.5j * h * mean)
        cosine = scalar * np.cos(.5 * h * gap_half)
        sine = -.5j * h * scalar * np.sinc(.5 * h * gap_half / np.pi)
        u11, u22, u12 = cosine + sine * split, cosine - sine * split, sine * coupling
        drift = np.exp(-1j * h * kinetic)

        def kick(psi):
            return np.array([u11 * psi[0] + u12 * psi[1], u12 * psi[0] + u22 * psi[1]])

        psi = initial.copy()
        rows = [measure(psi, 0)]
        # Adjacent Strang half-kicks commute because V is static. Sample
        # only after the second half of a completed step. Keep the older
        # path as a convergence and performance control.
        if fuse_kicks:
            a = u11*u11 + u12*u12
            b = u12*(u11+u22)
            d = u22*u22 + u12*u12
            psi = kick(psi)
            for i in range(1,steps*factor+1):
                freq = np.fft.fft(psi, axis=1)
                freq *= drift
                left, right = np.fft.ifft(freq, axis=1)
                sample = i==steps*factor or i%(stride*factor)==0
                if sample:
                    observed=kick((left,right))
                    rows.append(measure(observed,i//factor))
                    if i==steps*factor:return rows,observed
                psi[0] = a*left + b*right
                psi[1] = b*left + d*right
        else:
            for step in range(1, steps + 1):
                for _ in range(factor):
                    psi = kick(np.fft.ifft(np.fft.fft(kick(psi), axis=1) * drift, axis=1))
                if step % stride == 0 or step == steps:
                    rows.append(measure(psi, step))
        return rows, psi

    rows, final = propagate(1)
    comparison = None
    if refine:
        coarse, coarse_final = rows, final
        rows, final = propagate(2)
        delta = lambda key: max(abs(a[key] - b[key]) for a, b in zip(coarse, rows))
        comparison = dict(coarse_dt_fs=dt, fine_dt_fs=dt / 2,
                          max_abs_p2_change=delta("p2"),
                          max_abs_p_upper_change=delta("p_upper"),
                          max_abs_energy_change_Ha=delta("energy_Ha"),
                          final_L2_difference=float(np.sqrt(dx * np.sum(np.abs(final - coarse_final) ** 2))))
    diagnostics = dict(max_abs_norm_error=max(abs(s["norm"] - 1) for s in rows),
                       max_abs_energy_drift_Ha=max(abs(s["energy_Ha"] - rows[0]["energy_Ha"]) for s in rows),
                       max_edge_probability=max(s["edge_probability"] for s in rows),
                       max_high_k_probability=max(s["high_k_probability"] for s in rows))
    warnings = []
    if diagnostics["max_edge_probability"] > 1e-5:
        warnings.append("Wave packet near periodic boundary. Enlarge the box or shorten the run.")
    if diagnostics["max_high_k_probability"] > 1e-5:
        warnings.append("Momentum near Nyquist cutoff. Reduce grid spacing.")
    if diagnostics["max_abs_energy_drift_Ha"] > 1e-5:
        warnings.append("Energy drift exceeds 1e-5 Ha. Check time step and spatial discretization.")
    if comparison is None:
        warnings.append("No time step refinement performed.")
    elif max(comparison["max_abs_p2_change"], comparison["max_abs_p_upper_change"]) > 1e-4:
        warnings.append("Population change exceeds 1e-4 under time step halving. Refine further.")
    if any(s["p_degenerate"] > 1e-8 for s in rows):
        warnings.append("Population at vanishing electronic gaps is not assigned to an adiabatic state.")
    result = dict(format="aether.diabatic1d.v1", grid_points=n, dx_bohr=float(dx),
                  propagated_dt_fs=dt / (2 if refine else 1), diagnostics=diagnostics,
                  refinement=comparison, warnings=warnings, samples=rows)
    if snapshots:
        result["x_bohr"] = x.tolist()
    return result


def main():
    if sys.argv[1:] == ["--example"]:
        result = example()
    elif sys.argv[1:] == ["--demo"]:
        result = run(example())
    elif len(sys.argv) == 1:
        raw = sys.stdin.buffer.read(LIMIT_BYTES + 1)
        if len(raw) > LIMIT_BYTES:
            raise ValueError("Input exceeds 8 MiB")
        result = run(json.loads(raw.decode("utf-8-sig")))
    else:
        raise ValueError("Use --example, --demo, or pass an input object on stdin")
    print(json.dumps(result, allow_nan=False, separators=(",", ":")))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OverflowError, RecursionError) as exc:
        print("Invalid model:", exc, file=sys.stderr)
        sys.exit(2)
