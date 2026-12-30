"""Time the fitted integral route of bridge/jobs.py against conventional integrals.

    python -I -B tools/fitted_bench.py --out repeat.json                      small cases
    python -I -B tools/fitted_bench.py --all --threads 4 --repeats 3 --out repeat.json
    python -I -B tools/fitted_bench.py --previous OTHER/source/bridge/jobs.py --out repeat.json

Inputs come from docs/fitted-core.json. Every run is a new process and its time includes the import of PySCF.
"""
import argparse, json, os, platform, subprocess, sys, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RECORD = ROOT.parent/"docs/fitted-core.json"
SMALL = {("ethanol", "opt"), ("ethanol", "freq"), ("ethanol", "tddft"), ("ethanol", "sp")}


def child(driver, spec):
    """Run one job in this process and print its summary."""
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[name] = str(spec["cores"])
    import runpy
    start, cpu = time.perf_counter(), time.process_time()
    r = runpy.run_path(driver)["run"](spec, verbose=0)
    out = dict(seconds=time.perf_counter()-start, processCpuSeconds=time.process_time()-cpu, energyHa=r["energy"], integrals=r["electronicSettings"]["integrals"],
               scfCalls=r["execution"]["scfCalls"], structures=len(r.get("trajectory", [])), maxGradientHaBohr=r.get("maxGradientHaBohr"),
               frequencies=r.get("frequencies"), excitationsEV=[e["energyEV"] for e in r.get("excitations", [])] or None)
    print("RESULT "+json.dumps({k: v for k, v in out.items() if v is not None}))


def run(driver, spec):
    p = subprocess.run([sys.executable, "-B", str(Path(__file__).resolve()), "--child", str(driver)], input=json.dumps(spec), capture_output=True, text=True)
    line = next((l for l in p.stdout.splitlines() if l.startswith("RESULT ")), None)
    if line is None:
        raise RuntimeError(p.stderr[-2000:])
    return json.loads(line[7:])


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--child", help=argparse.SUPPRESS)
    p.add_argument("--previous", type=Path, default=ROOT/"bridge/jobs.py", help="driver of the conventional arm")
    p.add_argument("--all", action="store_true", help="include the longer runs")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--repeats", type=int, default=1)
    p.add_argument("--out", type=Path)
    a = p.parse_args()
    if a.child:
        return child(a.child, json.load(sys.stdin))
    record, rows = json.loads(RECORD.read_text(encoding="utf8")), []
    for case in record["cases"]:
        if not a.all and (case["molecule"], case["task"]) not in SMALL:
            continue
        atoms = [dict(el=el, x=x, y=y, z=z) for el, x, y, z in record["molecules"][case["molecule"]]]
        spec = dict(atoms=atoms, charge=0, multiplicity=1, method=case["method"], basis=case["basis"], task=case["task"], cores=a.threads, memoryMB=5000)
        runs = []
        for _ in range(a.repeats):
            for driver, route in ((a.previous, {}), (ROOT/"bridge/jobs.py", dict(integrals="fitted"))):
                runs.append(run(driver, dict(spec, pyscf=dict(case.get("pyscf", {}), **route))))
        slow, fast = (min((r for r in runs if (r["integrals"] == "fitted") == f), key=lambda r: r["seconds"]) for f in (False, True))
        rows.append(dict(case, runs=runs))
        print(f"{case['molecule']:10s} {case['method']:6s} {case['basis']:10s} {case['task']:6s} {slow['seconds']:9.2f} -> {fast['seconds']:7.2f} s  {slow['seconds']/fast['seconds']:6.1f}x"
              f"  energy {1e6*(fast['energyHa']-slow['energyHa']):+.2f} uHa", flush=True)
    if a.out:
        a.out.write_text(json.dumps(dict(platform=platform.platform(), machine=platform.machine(), python=platform.python_version(), threads=a.threads, cases=rows), indent=1), encoding="utf8")


if __name__ == "__main__":
    main()
