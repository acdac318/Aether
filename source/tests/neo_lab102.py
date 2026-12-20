"""Cross-check the light NEO-HF energy path against supplied damped energies."""
from pathlib import Path
import argparse
import json
import math
import platform
import time

import aether_research as ae
import numpy as np
import pyscf
import scipy


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    data = json.loads(Path(__file__).with_suffix('.json').read_bytes())
    report = dict(platform=platform.machine(), python=platform.python_version(), pyscf=pyscf.__version__,
                  numpy=np.__version__, scipy=scipy.__version__, version=ae.__version__, workers=args.workers,
                  single=[], scans=[])
    def save():
        args.output.write_text(json.dumps(report,indent=2) + "\n", encoding="utf-8")
    settings = dict(cores=1, maxCycle=150, memoryMB=3072)
    if len(data["single"]) != 13 or len(data["scans"]) != 2:
        raise ValueError("Incomplete set of fixtures")
    for job in data["single"]:
        t0 = time.perf_counter()
        r = ae.neo_energy(job["atoms"], job["sites"], isotope=job["isotope"], basis=job["basis"], **settings)
        dt = time.perf_counter()-t0
        err = abs(job["energyHa"]-r["energyHa"])
        print(job["name"],job["basis"],job["isotope"],r["solver"],dt,err,flush=True)
        report["single"].append({k:v for k,v in r.items() if k not in ("atoms","trace")})
        save()
        if not (r["converged"] and math.isfinite(err) and err <= 2e-10):
            raise ValueError("Inconsistent energy")
    if not any(row["solver"] == "joint-verified" for row in report["single"]):
        raise ValueError("No verified single-point fast path")
    for scan in data["scans"]:
        t0 = time.perf_counter()
        r = ae.neo_scan(scan["frames"], scan["sites"], basis=scan["basis"], workers=args.workers,
                        energy_only=True, **settings)
        dt = time.perf_counter()-t0
        points = r["points"]
        if ([p["index"] for p in points] != list(range(8))
                or not any(p["solver"] == "joint-verified" for p in points)):
            raise ValueError("Missing or reordered points, or no fast path for this scan")
        actual = np.asarray([[p["neo"][s]["energyHa"] for s in ("H","D")] for p in points])
        err = actual - np.asarray(scan["referenceEnergiesHa"])
        peak = float(np.abs(err).max())
        shift = float(np.abs(np.diff(err,axis=1)).max())
        print(scan["basis"],dt,peak,shift,[p["solver"] for p in points],flush=True)
        report["scans"].append(dict(basis=scan["basis"],seconds=dt,energiesHa=actual.tolist(),
            maxAbsErrorHa=peak,maxAbsShiftErrorHa=shift,projected=[p["projectedInitialGuess"] for p in points],
            solver=[p["solver"] for p in points],diagnostics=[[{k:v for k,v in p["neo"][s].items() if k!="trace"}
              for s in ("H","D")] for p in points]))
        save()
        if not (peak <= 2e-10 and shift <= 2e-10 and
                all(p["neo"][s]["converged"] for p in points for s in ("H","D"))):
            raise ValueError("Inconsistent isotope scan")


if __name__ == "__main__":
    main()
