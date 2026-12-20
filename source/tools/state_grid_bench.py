"""Time the entire multi-start DFT search. Count grid work only during warmup."""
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
from pyscf import lib
from pyscf.dft import gen_grid,numint


def compare(paths,case="nitrogen"):
    lib.num_threads(1)
    classes={k:runpy.run_path(str(p/"electronic.py"))["Molecule"] for k,p in paths.items()}
    molecule=dict(atoms=[dict(el="N",x=0.,y=0.,z=z) for z in (0.,1.4)],basis="cc-pvdz")
    search=dict(multiplicities=[1],initial_guesses=["minao","atom","1e"],stability=False,xc="PBE0")
    if case=="oxygen":
        molecule=dict(atoms=[dict(el="O",x=0.,y=0.,z=z) for z in (0.,1.35)],basis="cc-pvdz")
        search.update(multiplicities=[3],initial_guesses=["minao","atom"])
    elif case!="nitrogen":
        raise ValueError("Unknown molecular benchmark")
    def digest(path):
        return hashlib.sha256(path.read_text(encoding="utf-8").encode()).hexdigest()
    report=dict(pyscf=pyscf.__version__,numpy=np.__version__,threads=lib.num_threads(),
                os=platform.system(),machine=platform.machine(),
                sourceSHA256={k:{f:digest(p/f) for f in ("aether_scf.py","electronic.py")}
                              for k,p in paths.items()},molecule=molecule,search=search,
                seconds={k:[] for k in paths},setup={},order=["old","new","new","old"]*2)
    reference=None
    errors=dict(energyHa=0.,spinSquare=0.,density=0.)
    for key in ["old","new"]+report["order"]:
        gc.collect()
        def run():
            return classes[key](**molecule).search_electronic_states(**search)
        if key not in report["setup"]:
            stats=dict(aoCalls=0,gridBuilds=0,aoSeconds=0.,buildSeconds=0.)
            evaluate=numint.NumInt.eval_ao
            build=gen_grid.Grids.build
            def timed(fn,seconds,count):
                def call(*args,**kwargs):
                    start=time.perf_counter()
                    result=fn(*args,**kwargs)
                    stats[seconds]+=time.perf_counter()-start
                    stats[count]+=1
                    return result
                return call
            with patch.object(numint.NumInt,"eval_ao",staticmethod(timed(evaluate,"aoSeconds","aoCalls"))), \
                    patch.object(gen_grid.Grids,"build",timed(build,"buildSeconds","gridBuilds")):
                states=run()
            report["setup"][key]=stats
        else:
            start=time.perf_counter()
            states=run()
            report["seconds"][key].append(time.perf_counter()-start)
        rows=states.rows
        for row in rows:
            row.pop("seconds")
            if not row["converged"]:
                raise RuntimeError(f"Unconverged state {row}")
        if len(states.scfs)!=len(rows) or len(rows)!=len(search["initial_guesses"]):
            raise RuntimeError("Missing state in multi-start benchmark")
        values=[states.scfs[i].make_rdm1().copy() for i in range(len(rows))]
        if reference is None:
            reference,densities=rows,values
            report["states"]=[{k:r[k] for k in ("initialGuess","energyHa","cycles","spinSquare")} for r in rows]
            for entry,dm in zip(report["states"],values,strict=True):
                entry.update(densityShape=dm.shape,densitySHA256=hashlib.sha256(
                    np.ascontiguousarray(dm,dtype="<f8").tobytes()).hexdigest())
        for a,b in zip(rows,reference,strict=True):
            for label in ("energyHa","spinSquare"):
                errors[label]=max(errors[label],abs(a[label]-b[label]))
        for a,b in zip(values,densities,strict=True):
            errors["density"]=max(errors["density"],float(np.max(abs(a-b))))
        if rows!=reference or any(not np.array_equal(a,b) for a,b in zip(values,densities,strict=True)):
            raise RuntimeError(f"Different diagnostics or density matrices ({key})")
        print(key,report["seconds"][key],report["setup"][key],flush=True)
        del states
    report["identicalDiagnosticsAndDensities"]=True
    report["maxAbsDifference"]=errors
    report["medianSeconds"]={k:median(v) for k,v in report["seconds"].items()}
    report["speedup"]=report["medianSeconds"]["old"]/report["medianSeconds"]["new"]
    return report


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--previous",required=True,type=Path,help="Folder with prior electronic.py and aether_scf.py")
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--case",choices=("nitrogen","oxygen"),default="nitrogen")
    opt=parser.parse_args()
    if opt.out.exists():
        parser.error("Choose a new report name.")
    report=compare({"old":opt.previous,"new":Path(__file__).resolve().parents[1]/"bridge"},opt.case)
    print(report["medianSeconds"],report["speedup"])
    opt.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n",encoding="utf-8")
