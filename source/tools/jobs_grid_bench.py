"""Paired CPU DFT comparisons with the unmodified molecular worker."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import runpy
from statistics import median
import time
from unittest.mock import patch

for name in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[name]="1"
os.environ["PYSCF_CONFIG_FILE"]=os.devnull
import numpy as np
import pyscf
from pyscf.dft import numint

ROOT=Path(__file__).resolve().parents[1]


def cases():
    spec=runpy.run_path(str(ROOT/"tools/jobs_scf_io_bench.py"))["spec"]
    return {
        "O2 triplet RI":spec("pbe0","cc-pvdz",[("O",0.,0.),("O",0.,1.21)],spin=2,ri=True),
        "H2CO":spec("pbe0","6-31g*",[("C",0.,0.),("O",0.,1.21),("H",.94,-.58),("H",-.94,-.58)]),
        "NO radical":spec("b3lyp","cc-pvdz",[("N",0.,0.),("O",0.,1.15)],spin=1)
    }


def digest(path):
    return hashlib.sha256(path.read_text(encoding="utf-8").encode()).hexdigest()


def measure(paths,job):
    engines={k:runpy.run_path(str(v))["run"] for k,v in paths.items()}
    item=dict(input=job,gridCalls={},seconds={k:[] for k in paths},maxDifference={})
    reference=None

    def compare(result):
        nonlocal reference
        if not result["converged"]:
            raise RuntimeError("Unconverged solution")
        orbitals=result["orbitals"]
        record={k:result[k] for k in ("energy","energies","scfEnergy","charges","dipole",
                                      "spinSquare","spinPopulations","effectiveSCFTolerance") if k in result}
        record["orbitalEnergies"]=[row["energy"] for row in orbitals]
        occupation=[(row.get("spin","R"),row["occupation"]) for row in orbitals]
        cycles=[row["cycles"] for row in result["execution"]["stages"]]
        if reference is None:
            reference=record
            item.update(occupations=occupation,cycles=cycles,energyHa=record["energy"],spinSquare=record["spinSquare"])
        if item["occupations"]!=occupation or item["cycles"]!=cycles or set(record)!=set(reference):
            raise RuntimeError("State, cycles or available observables changed")
        for key,v in record.items():
            diff=float(np.max(np.abs(np.asarray(v)-np.asarray(reference[key]))))
            if not (diff<=(1e-10 if key in ("energy","scfEnergy") else 1e-8)):
                raise RuntimeError(f"Different {key} by {diff}")
            item["maxDifference"][key]=max(item["maxDifference"].get(key,0.),diff)

    # Count without saving AO buffers, which would change available memory.
    original=numint.NumInt.eval_ao
    for k,engine in engines.items():
        count=0
        def eval_ao(*args,**kwargs):
            nonlocal count
            count+=1
            return original(*args,**kwargs)
        with patch.object(numint.NumInt,"eval_ao",staticmethod(eval_ao)):
            result=engine(job,verbose=0)
        compare(result)
        item["gridCalls"][k]=count
        if k=="new":
            row=result["execution"]["stages"][0]
            item.update(cachedAOBytes=row["cachedAOBytes"],reusedGridPasses=row["reusedGridPasses"])

    item["order"]=["old","new","new","old"]*2
    for k in item["order"]:
        start=time.perf_counter()
        result=engines[k](job,verbose=0)
        item["seconds"][k].append(time.perf_counter()-start)
        compare(result)
    item["medianSeconds"]={k:median(v) for k,v in item["seconds"].items()}
    item["speedup"]=item["medianSeconds"]["old"]/item["medianSeconds"]["new"]
    return item


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--previous",required=True,type=Path,help="Folder containing previous jobs.py and aether_scf.py")
    parser.add_argument("--out",required=True,type=Path)
    opt=parser.parse_args()
    if opt.out.exists():
        parser.error("Choose a new report name.")
    paths={"old":opt.previous/"jobs.py","new":ROOT/"bridge/jobs.py"}
    report=dict(pyscf=pyscf.__version__,numpy=np.__version__,os=platform.system(),machine=platform.machine(),
                sourceSHA256={k:{f:digest(p.with_name(f)) for f in ("jobs.py","aether_scf.py")}
                              for k,p in paths.items()},cases={})
    for name,job in cases().items():
        row=measure(paths,job)
        print(name,row["medianSeconds"],row["speedup"],row["gridCalls"],row["maxDifference"],flush=True)
        report["cases"][name]=row
    opt.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
