"""Time the same geometry, basis and isotope in each engine in a rotating order."""
from argparse import ArgumentParser
import json
from pathlib import Path
import platform
import runpy
from statistics import median
import time

import aether_research as ae
from pyscf import lib

def main():
    parser = ArgumentParser()
    parser.add_argument("--public", type=Path, required=True, help="Trusted earlier source/bridge directory")
    parser.add_argument("--lab", type=Path, help="Optional trusted experimental energy solver")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    calc = runpy.run_path(str(args.public / "theory.py"))["calculate"]
    lab = runpy.run_path(str(args.lab))["solve"] if args.lab else None
    lib.num_threads(1)
    jobs = json.loads(Path(__file__).with_name("neo_lab102.json").read_bytes())["single"]
    report = dict(platform=platform.machine(), python=platform.python_version(), version=ae.__version__,
                  threads=1, trials=3, rows=[])
    for job in jobs[:7]:
        atoms = job["atoms"]
        sites = job["sites"]
        iso = job["isotope"]
        basis = job["basis"]
        atom_rows = [(p["el"],p["x"],p["y"],p["z"]) for p in atoms]
        settings = dict(basis=basis, cores=1, memoryMB=3072, maxCycle=150)
        spec = dict(settings, kind="NEO-HF", atoms=atoms, nuclearMixer="damped",
                    nuclei=[dict(atom=i,isotope=iso) for i in sites])
        def fast():
            result = ae.neo_energy(atoms, sites, isotope=iso, **settings)
            if result["solver"] != "joint-verified":
                raise ValueError("Unexpected fallback")
            return result["energyHa"]
        def standard():
            result = calc(spec, advanced=True)
            if not result["converged"]:
                raise ValueError("Standard did not converge")
            return result["energyHa"]
        paths = {"damped": standard, "verifiedEnergy": fast}
        if lab:
            paths["experimental"] = lambda: lab(atom_rows, sites, iso, basis,
                                                joint=True, sym="s4", cache=False)
        row = dict(name=job["name"], basis=basis, isotope=iso, timesMs={k:[] for k in paths},
                   energyHa={}, errorsHa={k:0. for k in paths})
        order = list(paths)
        for rep in range(4):
            for name in order:
                start = time.perf_counter()
                value = paths[name]()
                dt = (time.perf_counter()-start)*1000
                error = abs(value-job["energyHa"])
                if not error < 2e-10:
                    raise ValueError((job["name"],name,error))
                row["errorsHa"][name] = max(error,row["errorsHa"][name])
                row["energyHa"][name] = value
                if rep:
                    row["timesMs"][name].append(dt)
            order = order[1:]+order[:1]
        ms = {k:median(t) for k,t in row["timesMs"].items()}
        row.update(medianMs=ms,ratio=ms["damped"]/ms["verifiedEnergy"])
        print(row["name"],iso,basis,ms,row["ratio"],flush=True)
        report["rows"].append(row)
        args.output.write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


if __name__ == "__main__":
    main()
