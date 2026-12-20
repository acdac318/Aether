"""Cold, complete molecular state searches with and without shared ERIs."""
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

SOURCE=Path(__file__).resolve().parents[1]/"bridge"/"electronic.py"


def cases():
    def job(elements,distance,basis,spins,stability):
        return dict(molecule=dict(atoms=[dict(el=el,x=0.,y=0.,z=i*distance)
                                         for i,el in enumerate(elements)],basis=basis),
                    search=dict(multiplicities=spins,initial_guesses=["minao","atom"],stability=stability))
    return {"N2 stretched":job("NN",1.65,"cc-pvtz",[1,3],False),
            "O2 triplet":job("OO",1.21,"cc-pvdz",[3],True)}


def compare(paths):
    lib.num_threads(1)
    classes={k:runpy.run_path(str(p))["Molecule"] for k,p in paths.items()}
    report=dict(pyscf=pyscf.__version__,numpy=np.__version__,threads=lib.num_threads(),
                os=platform.system(),machine=platform.machine(),
                sourceSHA256={k:hashlib.sha256(p.read_text(encoding="utf-8").encode()).hexdigest()
                              for k,p in paths.items()},cases={})
    for label,job in cases().items():
        row=dict(input=job,seconds={k:[] for k in paths},setup={},order=["old","new","new","old"]*2)
        reference=None
        physical=None
        for key in ["old","new"]+row["order"]:
            gc.collect()
            def search():
                return classes[key](**job["molecule"]).search_electronic_states(**job["search"])
            if key not in row["setup"]:
                calls=0
                original=gto.Mole.intor
                def counted(mol,name,*args,**kwargs):
                    nonlocal calls
                    if name=="int2e" and kwargs.get("aosym")=="s8" and mol.natm==len(job["molecule"]["atoms"]):
                        calls+=1
                    return original(mol,name,*args,**kwargs)
                with patch.object(gto.Mole,"intor",counted):
                    states=search()
                arrays={id(m._eri):m._eri.nbytes for m in states.scfs.values() if m._eri is not None}
                row["setup"][key]=dict(fullERIBuilds=calls,retainedERIBytes=sum(arrays.values()))
            else:
                start=time.perf_counter()
                states=search()
                row["seconds"][key].append(time.perf_counter()-start)
            diagnostics=states.diagnose()
            for record in diagnostics["states"]:
                record.pop("seconds")
                if not record["converged"] or "stabilityError" in record:
                    raise RuntimeError(f"Unresolved {label} {record}")
            densities=[mf.make_rdm1().copy() for mf in states.scfs.values()]
            if reference is None:
                reference,physical=diagnostics,densities
                row["states"]=[{k:s[k] for k in ("multiplicity","initialGuess","energyHa","cycles",
                               "spinSquare","internallyStable","externallyStable") if k in s}
                               for s in diagnostics["states"]]
            if diagnostics!=reference or any(not np.array_equal(a,b) for a,b in zip(physical,densities)):
                raise RuntimeError(f"Different SCF result for {label} ({key})")
            del states
        row["identicalDiagnosticsAndDensities"]=True
        row["medianSeconds"]={k:median(v) for k,v in row["seconds"].items()}
        row["speedup"]=row["medianSeconds"]["old"]/row["medianSeconds"]["new"]
        report["cases"][label]=row
        print(label,row["setup"],row["medianSeconds"],row["speedup"],flush=True)
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--previous",required=True,type=Path,help="Previous electronic.py")
    parser.add_argument("--out",required=True,type=Path)
    opt=parser.parse_args()
    if opt.out.exists():
        parser.error("Choose a new report name.")
    report=compare({"old":opt.previous,"new":SOURCE})
    opt.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
