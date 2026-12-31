"""Time complete NEO-TDDFT water dimer solves including ground state and checks."""
from pathlib import Path
import argparse
import json
import os
import platform
import statistics
import time

for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
import pyscf
from aether_research.theory import calculate


def compare(reference, candidate):
    assert candidate["neoDftSolver"] == "semi-verified"
    assert candidate.get("responseKernel") == "mo-davidson"
    if len(reference["states"]) != 3 or len(candidate["states"]) != 3:
        raise ValueError("Missing roots")
    diffs = {"energyHa":abs(candidate["energyHa"]-reference["energyHa"])}
    for old,new in zip(reference["states"],candidate["states"]):
        if new["root"] != old["root"]:
            raise ValueError("Unexpected root ordering")
        for field in ("excitationEV","oscillatorStrength","transitionDipoleAU","nuclearMetrics"):
            a,b = np.asarray(old[field]),np.asarray(new[field])
            if field == "transitionDipoleAU" and a@b < 0:
                b = -b
            error = float(np.max(np.abs(a-b)))
            if not np.isfinite(error):
                raise ValueError(field)
            diffs[field] = max(error,diffs.get(field,0.))
    if not (diffs["energyHa"]<2.e-10 and max(diffs.values())<1.e-7):
        raise ValueError(diffs)
    return diffs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--repeats",type=int,default=3)
    args = parser.parse_args()
    atoms=[("O",0,0,0),("H",.957,0,0),("H",-.240,.927,0),
           ("O",2.91,0,0),("H",3.38,.50,.67),("H",3.38,.50,-.67)]
    spec=dict(kind="NEO-TDDFT", method="pbe0",basis="cc-pvdz",epc="epc17-2",
              atoms=[dict(el=z,x=x,y=y,z=r) for z,x,y,r in atoms],
              nuclei=[dict(atom=2,isotope="H")],roots=3,cores=1,memoryMB=3072,maxCycle=150)
    settings = dict(standard=dict(neoDftSolver="standard"),combined=dict(neoDftSolver="semi",responseSolver="mo"))
    trials=[]
    report=dict(machine=platform.machine(),python=platform.python_version(),pyscf=pyscf.__version__,
                inputs=spec,options=settings,trials=trials)
    for i in range(args.repeats):
        rows={}
        for name in (list(settings) if not i%2 else reversed(settings)):
            cpu = time.process_time()
            start = time.perf_counter()
            result = calculate(dict(spec,**settings[name]),advanced=True)
            seconds = time.perf_counter()-start
            if not (result["converged"] and result["residualHa"] < 2.e-9):
                raise ValueError("Unconverged ground state or response")
            rows[name] = dict(seconds=seconds,cpu=time.process_time()-cpu,
                              **{k:result[k] for k in ("states","responseKernel","responseSolver",
                                 "energyHa","residualHa","neoDftSolver") if k in result})
            print(name,seconds,rows[name]['energyHa'],flush=True)
        trials.append(dict(rows,errors=compare(rows["standard"],rows["combined"])))
        report["medianSeconds"]={k:statistics.median(r[k]["seconds"] for r in trials) for k in settings}
        med=report["medianSeconds"]
        report["speedup"]=med["standard"]/med["combined"]
        args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
        if rows["combined"]["seconds"]>rows["standard"]["seconds"]:
            raise SystemExit("Stopped at slower trial")


if __name__=="__main__":
    main()
