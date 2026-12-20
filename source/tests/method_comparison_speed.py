"""Reproduce the local finite-difference and adjoint comparison, one CPU thread.

python tests/method_comparison_speed.py --repeats 3
"""
import argparse
import json
import os
from pathlib import Path
import statistics
import sys
import time
from unittest.mock import patch

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "MKL_NUM_THREADS", "BLIS_NUM_THREADS",
            "RAYON_NUM_THREADS", "QISKIT_NUM_PROCS"):
    os.environ[key] = "1"

import numpy as np
import pyscf
import qiskit
import qiskit_aer
from qiskit.quantum_info import Statevector
import scipy
from scipy import optimize

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"bridge"))
import method_comparison as cmp

SYSTEMS = {
    "LiH": ([("Li",0,0,0), ("H",0,0,1.60)], 2, 4),
    "H2O": ([("O",0,0,0), ("H",-.75716,-.58626,0), ("H",.75716,-.58626,0)], 4, 4),
    "N2": ([("N",-.549,0,0), ("N",.549,0,0)], 6, 6),
}


def verify(ok, reason):
    if not ok:
        raise ValueError(reason)


def amplitudes(q, angles, sector):
    vec = np.asarray(Statevector.from_instruction(q.assign_parameters(angles)))[sector]
    verify(np.max(abs(vec.imag)) < 1.e-10 and abs(np.linalg.norm(vec)-1) < 1.e-10, "Invalid Qiskit sector")
    return np.ascontiguousarray(vec.real.ravel())


def prior_optimizer(q, a, options, sector, action, deadline):
    """Original Qiskit Statevector objective and central three-point BFGS."""
    def objective(x):
        deadline()
        c = amplitudes(q, x, sector)
        return float(c @ action(c))
    return optimize.minimize(objective, np.zeros(q.num_parameters), method="BFGS", jac="3-point",
                             options=dict(maxiter=options["maxIterations"], gtol=1e-7))


def verify_derivatives():
    # Independent state preparation checks the parameter order, the pair
    # prefix, both spin rotations and angle sharing, away from stationary points.
    rng = np.random.default_rng(42)
    errors = []
    for n, p, layers in ((2,1,1), (4,1,2), (4,2,3), (4,3,2)):
        q = cmp._circuit(n, p, layers)
        sector = cmp._sector(dict(n=n, p=p))
        mat = rng.normal(size=(sector.size, sector.size))
        h = (mat + mat.T)/2
        x = rng.uniform(-.75, .75, q.num_parameters)

        def direct(angles):
            c = amplitudes(q, angles, sector)
            return c @ h @ c

        energy, gradient = cmp._sector_objective(n, p, layers, sector, h.__matmul__, lambda: None)(x)
        step = 5.e-6
        ref = np.array([(direct(x+d)-direct(x-d))/(2*step) for d in step*np.eye(len(x))])
        errors.append(float(np.max(abs(gradient-ref))))
        verify(abs(energy-direct(x)) < 1.e-12, "Energy differs from Qiskit")
        verify(errors[-1] < 2.e-8, "Adjoint differs from Qiskit central differences")
    return max(errors)


def run(job, optimizer):
    # Everything from atom validation through measurement and final CI is
    # measured in both cases. The patched function is the only difference.
    with patch.object(cmp, "_optimize_vqe", optimizer):
        start = time.perf_counter()
        report = cmp.calculate(job)
        elapsed = time.perf_counter()-start
    rows = {r["method"]: r for r in report["rows"]}
    verify(report["converged"], str(report["warnings"]))
    vqe, sqd = rows["VQE"], rows["SQD"]
    verify(vqe["gradientMax"] <= 1.e-7, "BFGS tolerance")
    verify(sqd["selectedResidualHa"] < 1.e-9, "SQD residual")
    return dict(seconds=elapsed, vqeSeconds=vqe["seconds"], evaluations=vqe["evaluations"],
                gradientMax=vqe["gradientMax"], energies={k:r["energyHa"] for k,r in rows.items()},
                hamiltonian=report["hamiltonianId"], counts=sqd["countDigest"],
                maxSpinSquared=max(abs(r["spinSquared"]) for r in rows.values()),
                angles=vqe["circuit"]["anglesRad"], cx=vqe["circuit"]["twoQubitGates"])


def benchmark(name, repeats):
    atoms, electrons, n = SYSTEMS[name]
    job = dict(kind="methodComparison", basis="sto-3g", methods=["RHF","MP2","CASCI","VQE","SQD"],
               atoms=[dict(el=e, x=x, y=y, z=z) for e,x,y,z in atoms], charge=0, multiplicity=1,
               activeElectrons=electrons, activeOrbitals=n, vqeLayers=2, seed=27, shots=4096,
               memoryMB=512, maxSeconds=300, cores=1, maxIterations=100)
    engines = [("prior", prior_optimizer), ("adjoint", cmp._optimize_vqe)]
    measurements = {key: [] for key,_ in engines}
    for i in range(repeats):
        for key, optimizer in (engines[::-1] if i % 2 else engines):
            measurements[key].append(run(job, optimizer))
    records = measurements["prior"] + measurements["adjoint"]
    first = records[0]
    verify(all(r["hamiltonian"] == first["hamiltonian"] for r in records), "Hamiltonian changed")
    verify(max(r["maxSpinSquared"] for r in records) < 1.e-7, "Spin mismatch")
    deltas = {m: max(abs(r["energies"][m]-first["energies"][m]) for r in records) for m in job["methods"]}
    verify(max(deltas.values()) < 1.e-9, f"Energy discrepancy {deltas}")
    q, sector = cmp._circuit(n, electrons//2, 2), cmp._sector(dict(n=n,p=electrons//2))
    psi = amplitudes(q, first["angles"], sector)
    fidelity = min(float((psi @ amplitudes(q, r.pop("angles"), sector))**2) for r in records)
    verify(fidelity > 1-1.e-9, "Optimized states differ")
    summary = {}
    for key in measurements:
        runs = measurements[key]
        summary[key] = {field: [r[field] for r in runs] for field in ("seconds","vqeSeconds","evaluations","gradientMax","cx")}
        summary[key]["medianSeconds"] = statistics.median(summary[key]["seconds"])
        summary[key]["medianVqeSeconds"] = statistics.median(summary[key]["vqeSeconds"])
    return dict(input=job, timing=summary, maxDifferenceHa=deltas, priorEnergyHa=first["energies"],
                sameCounts=all(r["counts"] == first["counts"] for r in records), minFidelity=fidelity,
                speedup=summary["prior"]["medianSeconds"]/summary["adjoint"]["medianSeconds"],
                vqeSpeedup=summary["prior"]["medianVqeSeconds"]/summary["adjoint"]["medianVqeSeconds"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--systems", nargs="+", choices=list(SYSTEMS), default=["LiH", "H2O"])
    args = parser.parse_args()
    verify(args.repeats > 0, "Positive repeats required")
    print(json.dumps(dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                          pyscf=pyscf.__version__, qiskit=qiskit.__version__, aer=qiskit_aer.__version__,
                          maxGradientError=verify_derivatives())), flush=True)
    warmup = dict(kind="methodComparison", methods=["RHF","MP2","CASCI","VQE","SQD"],
                  atoms=[dict(el="H",x=0,y=0,z=z) for z in (0.,.74)])
    for optimizer in (prior_optimizer, cmp._optimize_vqe):
        run(warmup, optimizer)
    for name in args.systems:
        print(json.dumps({name:benchmark(name, args.repeats)}, allow_nan=False), flush=True)


if __name__ == "__main__":
    main()
