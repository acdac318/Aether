"""Time cold full finite-field responses and compare all numerical outputs."""
import argparse
import gc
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
from pyscf import gto,lib


def cases():
    def job(atoms,basis,raman):
        return dict(atoms=[dict(el=el,x=0.,y=y,z=z) for el,y,z in atoms],
                    basis=basis,raman=raman,cores=1,memoryMB=1024,field=.001,
                    wavelengthsNM=[450.,488.,514.,532.,633.,785.,980.,1064.])
    return {
        "H2CO":job([("C",0.,0.),("O",0.,1.21),("H",.94,-.58),("H",-.94,-.58)],"cc-pvdz",False),
        "H2O Raman":job([("O",0.,0.),("H",.75695,.58588),("H",-.75695,.58588)],"6-31g**",True)}


def compare(paths):
    lib.num_threads(1)
    engines={k:runpy.run_path(str(p))["run"] for k,p in paths.items()}
    report=dict(pyscf=pyscf.__version__,numpy=np.__version__,threads=lib.num_threads(),
                os=platform.system(),machine=platform.machine(),
                sourceSHA256={k:hashlib.sha256(p.read_text(encoding="utf-8").encode()).hexdigest()
                              for k,p in paths.items()},cases={})
    for label,job in cases().items():
        row=dict(input=job,seconds={k:[] for k in paths},setup={},order=["old","new","new","old"]*2)
        reference=None
        for key in ["old","new"]+row["order"]:
            gc.collect()
            if key not in row["setup"]:
                counts=dict(fullERIBuilds=0,positionBuilds=0)
                original=gto.Mole.intor
                def counted(mol,name,*args,**kwargs):
                    if name=="int2e" and kwargs.get("aosym")=="s8" and mol.natm==len(job["atoms"]):
                        counts["fullERIBuilds"]+=1
                    if name=="int1e_r" and mol.natm==len(job["atoms"]):
                        counts["positionBuilds"]+=1
                    return original(mol,name,*args,**kwargs)
                with patch.object(gto.Mole,"intor",counted):
                    result=engines[key](job)
                row["setup"][key]=counts
            else:
                start=time.perf_counter()
                result=engines[key](job)
                row["seconds"][key].append(time.perf_counter()-start)
            if reference is None:
                reference=result
            if reference!=result:
                raise RuntimeError(f"Different response for {label}, {key}")
            print(label,key,row["seconds"][key],row["setup"][key],flush=True)
        row["identicalOutputs"]=True
        row["reference"]=reference
        row["medianSeconds"]={k:median(v) for k,v in row["seconds"].items()}
        row["speedup"]=row["medianSeconds"]["old"]/row["medianSeconds"]["new"]
        report["cases"][label]=row
        print(label,row["medianSeconds"],row["speedup"],flush=True)
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--previous",required=True,type=Path,help="Previous response.py")
    parser.add_argument("--out",required=True,type=Path)
    opt=parser.parse_args()
    if opt.out.exists():
        parser.error("Choose a new report name.")
    report=compare({"old":opt.previous,"new":Path(__file__).resolve().parents[1]/"bridge"/"response.py"})
    opt.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
