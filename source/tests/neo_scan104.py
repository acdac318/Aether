"""Time the opt-in scan options against the default energy-only scan on one host.

Each trial runs the default call first and then every option, so the comparator
and the candidates see the same phase of a shared machine. All use the supplied
malonaldehyde frames, one thread per worker and the same memory allowance.
Energies are checked against the supplied reference and against the default of
the same trial. The driver exits with a nonzero status if a tolerance is
exceeded or if the median of an option is slower than the default.
"""
from pathlib import Path
import argparse
import datetime
import hashlib
import json
import multiprocessing as mp
import os
import platform
import statistics
import time

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pyscf
import scipy


def variants(workers):
    energy = dict(energy_options=dict(accept="energy"))
    if workers == 1:
        return {"default": {}, "energy": energy}
    # Pin the pre-automatic baseline used for this recorded comparison.
    table = {"default": dict(share_fixed=False, start_method="spawn"),
             "share": dict(share_fixed=True, start_method="spawn")}
    if "fork" in mp.get_all_start_methods():
        table.update({"fork": dict(share_fixed=False, start_method="fork"),
                      "share+fork": dict(share_fixed=True, start_method="fork"),
                      "energy+share+fork": dict(share_fixed=True, start_method="fork", **energy)})
    else:
        table["energy+share"] = dict(share_fixed=True, **energy)
    return table


def scan(job, settings, workers, options):
    import aether_research as ae
    start = time.perf_counter()
    result = ae.neo_scan(job["frames"], job["sites"], basis=job["basis"], energy_only=True,
                         predictor="auto", integral_reuse=True, workers=workers, **settings, **options)
    elapsed = time.perf_counter() - start
    rows = sorted(result["points"], key=lambda p: p["index"])
    if [p["index"] for p in rows] != list(range(len(job["frames"]))):
        raise ValueError("Unexpected frame ordering")
    expected = options.get("energy_options", {}).get("accept", "state")
    values, builds, retries = [], 0, 0
    for row in rows:
        pair = []
        for isotope in ("H", "D"):
            obs = row["neo"][isotope]
            if not (obs["converged"] and row["solver"] == "joint-verified" and obs["acceptance"] == expected
                    and obs["verificationDeltaHa"] < 1e-11 and obs["occupiedOverlap"] >= .98):
                raise ValueError("Unverified NEO-HF result")
            if expected == "state" and not max(obs["jointResidual"], obs["nuclearResidual"], obs["deltaDensity"]) < 1e-8:
                raise ValueError("Default acceptance thresholds were not met")
            if expected == "energy" and not obs["jointResidual"] < 1e-5:
                raise ValueError("Energy acceptance residual bound was not met")
            pair.append(obs["energyHa"])
            builds += obs["fockBuilds"]
            retries += obs["verificationRetries"]
        values.append(pair)
    return elapsed, np.array(values), builds, retries, ae.__version__


def errors(values, reference):
    diff = values - np.array(reference)
    return dict(maxEnergyErrorHa=float(np.abs(diff).max()),
                maxShiftErrorHa=float(np.abs(diff[:, 1] - diff[:, 0]).max()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--basis", choices=("cc-pvdz", "6-31g"), required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--trials", type=int, default=3)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    data = json.loads(Path(__file__).with_name("neo_lab102.json").read_bytes())
    job = next(item for item in data["scans"] if item["basis"] == args.basis)
    settings = dict(cores=1, maxCycle=150, memoryMB=3072)
    table = variants(args.workers)
    record = dict(basis=args.basis, workers=args.workers, host=platform.system(), machine=platform.machine(),
                  cpus=os.cpu_count(), python=platform.python_version(), numpy=np.__version__,
                  scipy=scipy.__version__, pyscf=pyscf.__version__, settings=settings,
                  fixtureSha256=hashlib.sha256(json.dumps(job, sort_keys=True).encode()).hexdigest(),
                  startedUtc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
                  load=os.getloadavg() if hasattr(os, "getloadavg") else None,
                  options={k: v for k, v in table.items()}, results={})
    scan(dict(job, frames=job["frames"][:2]), settings, 1, {})          # imports and caches, not timed
    rows = {name: dict(seconds=[], fockBuilds=None, verificationRetries=0, fixture=None, vsDefault=None)
            for name in table}
    for _ in range(args.trials):
        baseline = None
        for name, options in table.items():
            elapsed, values, builds, retries, version = scan(job, settings, args.workers, options)
            if baseline is None:
                baseline = values
            row = rows[name]
            row["seconds"].append(elapsed)
            row["fockBuilds"] = builds
            row["verificationRetries"] += retries
            for key, reference in (("fixture", job["referenceEnergiesHa"]), ("vsDefault", baseline)):
                found = errors(values, reference)
                row[key] = found if row[key] is None else {k: max(v, row[key][k]) for k, v in found.items()}
            print(name, round(elapsed, 3), builds, row["vsDefault"], flush=True)
    reference = statistics.median(rows["default"]["seconds"])
    failed = []
    for name, row in rows.items():
        row["medianSeconds"] = statistics.median(row["seconds"])
        row["ratioToDefault"] = reference / row["medianSeconds"]
        if max(*row["fixture"].values(), *row["vsDefault"].values()) > 2e-10:
            failed.append(name + ": numerical tolerance exceeded")
        if row["ratioToDefault"] < 1:
            failed.append(name + ": slower than the default")
    record.update(version=version, results=rows, rejected=failed)
    args.output.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    for name, row in rows.items():
        print(f"{name:18s} {row['medianSeconds']:8.3f} s  x{row['ratioToDefault']:.2f}  builds {row['fockBuilds']}")
    if failed:
        raise SystemExit("; ".join(failed))


if __name__ == "__main__":
    main()
