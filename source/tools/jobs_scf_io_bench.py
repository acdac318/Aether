"""Measure complete jobs.run before and after the temporary checkpoint change."""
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
from pyscf.scf import hf

ROOT=Path(__file__).resolve().parents[1]
CURRENT=ROOT/"bridge/jobs.py"


def spec(method,basis,coords,spin=0,task="sp",**options):
    return dict(method=method,basis=basis,charge=0,multiplicity=spin+1,cores=1,memoryMB=1024,task=task,
                atoms=[dict(el=el,x=0.,y=y,z=z) for el,y,z in coords],
                pyscf=dict(convTol=1e-10,**options))


def cases():
    return {
        "NO radical":spec("uhf","cc-pvdz",[("N",0.,0.),("O",0.,1.15)],spin=1),
        "N2 stretch":spec("rhf","cc-pvdz",[("N",0.,0.),("N",0.,1.65)],aetherSCF="auto"),
        "H2CO":spec("pbe0","6-31g*",[("C",0.,0.),("O",0.,1.21),("H",.94,-.58),("H",-.94,-.58)],grid=0),
        "H2O optimization":spec("rhf","3-21g",[("O",0.,0.),("H",.756,.586),("H",-.756,.586)],task="opt")
    }


def observations(r):
    if not r["converged"] or not r.get("optimizationConverged",True):
        raise RuntimeError("Calculation did not converge")
    return {k:r[k] for k in ("energy","energies","scfEnergy","charges","dipole","orbitals","spinSquare",
                              "maxGradientHaBohr","trajectory","spinPopulations","effectiveSCFTolerance") if k in r}


def compare(paths):
    methods={k:runpy.run_path(str(p))["run"] for k,p in paths.items()}
    report=dict(pyscf=pyscf.__version__,numpy=np.__version__,os=platform.system(),machine=platform.machine(),
                sourceSHA256={k:hashlib.sha256(p.read_text(encoding="utf-8").encode()).hexdigest()
                              for k,p in paths.items()},cases={})
    for label,job in cases().items():
        counts={}
        reference=None
        # Warm imports and count real HDF5 iteration dumps outside timed runs.
        original=hf.SCF.dump_chk
        for side,run in methods.items():
            with patch.object(hf.SCF,"dump_chk",autospec=True,side_effect=original) as spy:
                check=observations(run(job,verbose=0))
                counts[side]=spy.call_count
            if reference is None:
                reference=check
            if check!=reference:
                raise RuntimeError(f"Different warm-up output for {label}")
        if not counts["old"] or counts["new"]:
            raise RuntimeError(f"Unexpected checkpoint counts {counts}")
        runs={k:[] for k in paths}
        order=["old","new","new","old"]*2
        for side in order:
            t=time.perf_counter()
            result=methods[side](job,verbose=0)
            runs[side].append(time.perf_counter()-t)
            if observations(result)!=reference:
                raise RuntimeError(f"Different electronic or geometric results for {label} ({side})")
        medians={k:median(row) for k,row in runs.items()}
        ratio=medians["old"]/medians["new"]
        report["cases"][label]=dict(input=job,checkpointDumps=counts,seconds=runs,order=order,
                                     medianSeconds=medians,speedup=ratio,energyHa=reference["energy"],
                                     scfCalls=result["execution"]["scfCalls"],identicalObservations=list(reference),
                                     observationsSHA256=hashlib.sha256(json.dumps(reference,sort_keys=True,
                                                            allow_nan=False).encode()).hexdigest())
        print(label,counts,medians,ratio,flush=True)
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--previous",required=True,type=Path,help="Previous jobs.py beside the same aether_scf.py")
    parser.add_argument("--out",required=True,type=Path)
    opt=parser.parse_args()
    if opt.out.exists():
        parser.error("Choose a new report path.")
    if opt.previous.with_name("aether_scf.py").read_bytes()!=CURRENT.with_name("aether_scf.py").read_bytes():
        parser.error("Use the same aether_scf.py beside each jobs.py.")
    result=compare(dict(old=opt.previous,new=CURRENT))
    opt.out.write_text(json.dumps(result,allow_nan=False,indent=2)+"\n",encoding="utf-8")
