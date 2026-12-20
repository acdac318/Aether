"""Reproduce finite-field SCF timing with a trusted previous response.py."""
import argparse
import gc
import hashlib
import json
import os
from pathlib import Path
import runpy
from statistics import median
import sys
import time
from unittest.mock import patch

for variable in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","BLIS_NUM_THREADS"):
    os.environ[variable]="1"
os.environ["PYSCF_CONFIG_FILE"]=os.devnull

import numpy as np
import pyscf
import scipy
from pyscf.scf import hf


def checked_run(method,job):
    states=[]
    original=hf.SCF.dip_moment
    def capture(mf,*args,**kwargs):
        states.append(mf)
        return original(mf,*args,**kwargs)
    with patch.object(hf.SCF,"dip_moment",capture):
        result=method(job)
    if len(states)!=19 or not all(m.converged for m in states):
        raise ValueError("Expected 19 converged dipole calculations")
    return result,states


def compare(old,new):
    a,reference=old
    b,current=new
    if b["fieldSCF"]["method"]!="batchedRHF":
        raise ValueError("Batched SCF was unavailable or failed verification")
    for key in ("energyHa","alphaTDHFAU","dynamic","lines","warnings","scfCalls"):
        if a.get(key)!=b.get(key):
            raise ValueError("Different "+key)
    differences={}
    def check(key,x,y,limit):
        delta=float(np.max(np.abs(np.asarray(x)-y)))
        if not delta<=limit:
            raise ValueError(f"{key} exceeded the regression tolerance ({delta} > {limit})")
        differences[key]=max(delta,differences.get(key,0.))
    for key,limit in (("dipoleAU",1.e-8),("alphaAU",1.e-6),("betaAU",.001)):
        check(key,a[key],b[key],limit)
    for x,y in zip(reference,current):
        check("oneElectron",x.get_hcore(),y.get_hcore(),0.)
        check("occupation",x.mo_occ,y.mo_occ,0.)
        check("energyHa",x.e_tot,y.e_tot,5.e-12)
        check("spectrumHa",x.mo_energy,y.mo_energy,1.e-8)
        dm=y.make_rdm1()
        check("density",x.make_rdm1(),dm,1.e-8)
        v=hf.RHF.get_veff(y,y.mol,dm)
        h=y.get_hcore()
        check("rebuiltEnergyHa",y.energy_tot(dm,h,v),y.e_tot,1.e-13)
        check("gradient",np.linalg.norm(y.get_grad(y.mo_coeff,y.mo_occ,h+v)),0.,1.e-10)
    return differences


def dense_check(states):
    """Recheck converged densities with uncompressed integrals outside timing."""
    mol=states[0].mol
    s=mol.intor("int1e_ovlp_sph")
    eps,vec=np.linalg.eigh(s)
    x=vec/np.sqrt(eps)
    sx=s@x
    k=mol.nelectron//2
    eri=mol.intor("int2e_sph",aosym="s1")
    points=[]
    for mf in states:
        dm=mf.make_rdm1()
        h=mf.get_hcore()
        f=h+np.einsum("ijkl,kl->ij",eri,dm)-.5*np.einsum("ikjl,kl->ij",eri,dm)
        energy=mol.energy_nuc()+.5*np.einsum("ij,ji",f+h,dm)
        p=sx.T@dm@sx*.5
        occupation,u=np.linalg.eigh(p)
        if max(np.max(abs(occupation[:-k])),np.max(abs(occupation[-k:]-1)))>=1.e-10:
            raise ValueError("Non-idempotent density")
        c=u[:,-k:]
        if not points:
            c0=c
        fock=x.T@f@x
        energies,a=np.linalg.eigh(fock)
        points.append(dict(
            energyErrorHa=abs(energy-mf.e_tot),
            gradient=2*np.linalg.norm(u[:,:-k].T@fock@c),
            gapHa=energies[k]-energies[k-1],
            projectorNorm=np.linalg.norm(a[:,:k]@a[:,:k].T-p),
            minSingularValue=np.min(np.linalg.svd(c0.T@c,compute_uv=False))))
    return points


def bench(paths,job,check_stability=False):
    functions={key:runpy.run_path(str(path))["run"] for key,path in paths.items()}
    # Isolate the finite-field algorithm tested in round 89. Compare the
    # displaced Raman states separately with raman_scf_bench.py.
    for fn in functions.values():
        if "_displaced_state" in fn.__globals__:
            fn.__globals__["_displaced_state"]=lambda *args:None
    warm={key:checked_run(fn,job) for key,fn in reversed(list(functions.items()))}
    differences=compare(warm["before"],warm["after"])
    results={key:value[0] for key,value in warm.items()}
    stability={}
    if check_stability:
        for key,(_,states) in warm.items():
            _,_,internal,external=states[0].stability(internal=True,external=True,return_status=True)
            stability[key]=dict(internal=bool(internal),external=bool(external))
        if stability["before"]!=stability["after"]:
            raise ValueError("Different RHF stability classification")
    dense={key:dense_check(states) for key,(_,states) in warm.items()}
    for p in dense["after"]:
        if not (p["energyErrorHa"]<5.e-11 and p["gradient"]<1.e-10 and p["gapHa"]>.05
                and p["projectorNorm"]<1.e-8 and p["minSingularValue"]>.995):
            raise ValueError("Explicit four-index check failed")
    del warm
    samples=[]
    for key in ("before","after","after","before","after","before","before","after"):
        gc.collect()
        t,c=time.perf_counter(),time.process_time()
        result=functions[key](job)
        wall,cpu=time.perf_counter()-t,time.process_time()-c
        if results[key]!=result:
            raise ValueError("Non-repeatable result for "+key)
        samples.append(dict(variant=key,wall=wall,cpu=cpu))
        time.sleep(.15)
    medians={key:{q:median(x[q] for x in samples if key==x["variant"])
                  for q in ("wall","cpu")} for key in paths}
    return dict(job=job,samples=samples,medians=medians,maximumDifference=differences,
                zeroFieldStability=stability,denseAudit=dense,results=results)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--previous",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    cli.add_argument("--case",choices=("co2","h2co","water","n2"),action="append")
    args=cli.parse_args()
    if args.out.exists():
        cli.error("Specify a new report path")
    pyscf.lib.num_threads(1)
    root=Path(__file__).resolve().parents[1]
    paths={"before":args.previous,"after":root/"bridge"/"response.py"}
    inputs=json.loads((root/"docs"/"periodic-speed-89.json").read_text("utf8"))["response"]
    report=dict(versions=[sys.version,pyscf.__version__,np.__version__,scipy.__version__],
                sources={k:hashlib.sha256(p.read_bytes()).hexdigest() for k,p in paths.items()},
                cases={})
    for name in dict.fromkeys(args.case or ["h2co","co2","water","n2"]):
        report["cases"][name]=bench(paths,inputs[name]["job"],check_stability=name=="n2")
        print(name,report["cases"][name]["medians"],flush=True)
    with args.out.open("x",encoding="utf8") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
