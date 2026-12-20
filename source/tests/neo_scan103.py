"""Reproduce the v2 malonaldehyde timing path in a clean Python process.

Pass --public /path/to/old/source/bridge to benchmark a trusted reference
checkout, or install the version to be tested and use --reference <report>.
Run both modes on the same host. Single-thread BLAS per worker. A damped
calculation also returns clamped energies and profiles, so ratios describe
the time to obtain H/D energies, not identical workloads.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import os
import platform
import runpy
import time

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pyscf
import scipy


def errors(values, reference):
    diff = np.array(values) - np.array(reference)
    if diff.shape != (8, 2) or not np.isfinite(diff).all():
        raise ValueError("Missing or nonfinite isotope energies")
    return dict(maxEnergyErrorHa=float(np.abs(diff).max()),
                maxShiftErrorHa=float(np.abs(diff[:, 1] - diff[:, 0]).max()))


def baseline(job, bridge, settings):
    calculate = runpy.run_path(str(bridge / "theory.py"))["calculate"]
    values, detail = [], []
    start = time.perf_counter()
    for i, frame in enumerate(job["frames"]):
        pair = []
        for j, isotope in enumerate(("H", "D")):
            spec = dict(kind="NEO-HF", atoms=frame, basis=job["basis"],
                        nuclei=[dict(atom=a, isotope=isotope) for a in job["sites"]],
                        nuclearMixer="damped", **settings)
            t = time.perf_counter()
            result = calculate(spec, advanced=True)
            dt = time.perf_counter() - t
            energy = result["energyHa"]
            err = abs(energy - job["referenceEnergiesHa"][i][j])
            residual = result["trace"][-1]["nuclearResidual"]
            print(i, isotope, round(dt, 3), energy, err, residual, flush=True)
            if not (result["converged"] and err <= 2e-10 and residual < 1e-7):
                raise ValueError("Unverified damped reference")
            pair.append(energy)
            detail.append(dict(index=i, isotope=isotope, seconds=dt,
                               cycles=len(result["trace"]), nuclearResidual=residual))
        values.append(pair)
    return time.perf_counter() - start, values, detail


def candidate(job, settings, args):
    import aether_research as ae
    options = dict(energy_only=True, workers=args.workers, reuse=True, **settings)
    if args.predictor:
        options.update(integral_reuse=args.integral_reuse, predictor=args.predictor)
    t = time.perf_counter()
    result = ae.neo_scan(job["frames"], job["sites"], basis=job["basis"], **options)
    elapsed = time.perf_counter() - t
    points = result["points"]
    if [p["index"] for p in points] != list(range(8)):
        raise ValueError("Unexpected frame ordering")
    values, detail = [], []
    for row in points:
        pair, indicators = [], {}
        for isotope in ("H", "D"):
            obs = row["neo"][isotope]
            if not obs["converged"]:
                raise ValueError("Unconverged NEO-HF result")
            pair.append(obs["energyHa"])
            keys = ("iterations", "fockBuilds", "predictor", "inheritedPairs",
                    "jointResidual", "nuclearResidual", "deltaDensity")
            indicators[isotope] = {k: obs[k] for k in keys if k in obs}
        if abs(row["neo"]["deltaEnergyHa"] - (pair[1]-pair[0])) > 2e-10:
            raise ValueError("Inconsistent D-H difference")
        values.append(pair)
        detail.append(dict(index=row["index"], solver=row["solver"],
                           warm=row["projectedInitialGuess"], seconds=row["elapsedSeconds"],
                           warnings=row["warnings"], integrals=row.get("integrals"), **indicators))
    return elapsed, values, detail, ae.__version__


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--basis", choices=("cc-pvdz", "6-31g"), required=True)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--predictor", choices=("auto", "joint", "relaxed"),
                        help="Omit to run the pre-v2 energy-only API")
    parser.add_argument("--integral-reuse", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--output", type=Path, required=True)
    comparison = parser.add_mutually_exclusive_group(required=True)
    comparison.add_argument("--public", type=Path)
    comparison.add_argument("--reference", type=Path)
    args = parser.parse_args()
    data = json.loads(Path(__file__).with_name("neo_lab102.json").read_bytes())
    job = next(item for item in data["scans"] if item["basis"] == args.basis)
    settings = dict(cores=1, maxCycle=150, memoryMB=3072)
    meta = dict(basis=args.basis, host=platform.system(), machine=platform.machine(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                pyscf=pyscf.__version__, settings=settings,
                fixtureSha256=hashlib.sha256(json.dumps(job, sort_keys=True).encode()).hexdigest())
    record = dict(**meta, startedUtc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  workers=args.workers, load=os.getloadavg() if hasattr(os,"getloadavg") else None)
    if not args.integral_reuse and not args.predictor:
        parser.error("--no-integral-reuse requires --predictor")
    if args.public:
        if args.workers != 1 or args.predictor:
            parser.error("Use a single worker without --predictor for the damped reference")
        elapsed, values, details = baseline(job, args.public, settings)
        record["mode"] = "damped"
    else:
        ref = json.loads(args.reference.read_bytes())
        if ref["mode"] != "damped" or any(ref[k] != v for k, v in meta.items()):
            raise ValueError("Reference must use the same environment, settings and geometries")
        if not (0 < ref["seconds"] < float("inf") and
                max(errors(ref["energiesHa"], job["referenceEnergiesHa"]).values()) <= 2e-10):
            raise ValueError("Invalid damped reference")
        elapsed, values, details, version = candidate(job, settings, args)
        mismatch = errors(values, ref["energiesHa"])
        record.update(mode="energy_only", version=version, predictor=args.predictor,
                      integralReuse=args.integral_reuse if args.predictor else None,
                      vsDamped=mismatch, referenceSeconds=ref["seconds"],
                      speedup=ref["seconds"]/elapsed)
        print("vs. damped:", record["speedup"], mismatch, flush=True)
    check = errors(values, job["referenceEnergiesHa"])
    record.update(seconds=elapsed, energiesHa=values, details=details, fixtureErrors=check)
    args.output.write_text(json.dumps(record, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(args.basis, elapsed, check, flush=True)
    if max(check.values()) > 2e-10 or max(record.get("vsDamped", check).values()) > 2e-10:
        raise SystemExit("Numerical tolerance exceeded")
    if record.get("speedup", 1.0) < 1:
        raise SystemExit("Slower than the public damped reference")


if __name__ == "__main__":
    main()
