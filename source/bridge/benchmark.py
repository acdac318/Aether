"""Local Aether benchmark runner; needs the accompanying accuracy.py and PySCF."""
import argparse
from importlib.util import module_from_spec, spec_from_file_location
import json
import math
import platform
from pathlib import Path
import statistics
import subprocess
import sys
import time

module=spec_from_file_location("accuracy", Path(__file__).resolve().with_name("accuracy.py"))
accuracy=module_from_spec(module)
module.loader.exec_module(accuracy)
check, finite, integer=accuracy.check,accuracy.finite,accuracy.integer
UNITS={"Ha":1., "kcal/mol":627.5094740631, "kJ/mol":2625.49963948, "eV":27.211386245988}
METHODS=(*accuracy.METHODS,"hf","ccsd(t)","mp2","fci")
BASES=(*accuracy.BASES,"def2-tzvp","cc-pvtz","6-31g*","aug-cc-pvdz")


def validate(dataset):
    d=dataset
    check(type(d) is dict and d.keys() <= {"format","name","source","purpose","unit","method","basis","cases"} and
          d.get("format")=="aether.benchmark-set.v1","Expected aether.benchmark-set.v1")
    check(d.get("unit") in UNITS and d.get("method") in METHODS and d.get("basis") in BASES,"Unknown unit, method or basis")
    check(d.get("purpose") in ("implementation","theory","performance"),"Label benchmark purpose")
    check(all(isinstance(d.get(k),str) and 0<len(d[k].strip())<=2048 for k in ("name","source")),"Missing provenance")
    check(isinstance(d.get("cases"),list) and 1<=len(d["cases"])<=10000,"Invalid case count")
    ids=set()
    for c in d["cases"]:
        check(type(c) is dict and c.keys()<={"id","terms","reference","referenceMethod","source"} and
              isinstance(c.get("id"),str) and 0<len(c["id"].strip())<=192 and c["id"] not in ids,"Invalid/duplicate case ID")
        ids.add(c["id"])
        check("source" not in c or isinstance(c["source"],str) and c["source"].strip(),"Missing source")
        check(("reference" not in c or finite(c["reference"])) and
              ("referenceMethod" not in c or c["referenceMethod"]=="fci") and
              len(c.keys() & {"reference","referenceMethod"})==int(d["purpose"]!="performance"),"Check reference attribution")
        check(isinstance(c.get("terms"),list) and 1<=len(c["terms"])<=64,"Invalid term count")
        for t in c["terms"]:
            check(type(t) is dict and t.keys()<={"atoms","charge","multiplicity","coefficient","ecp","x2c","root"} and
                  finite(t.get("coefficient")) and t["coefficient"]!=0 and type(t.get("x2c",False)) is bool and
                  t.get("ecp") in (None,"def2-svp","def2-tzvp") and integer(t.get("root",0),0,20),"Invalid term")
            if t.get("root"):
                check(d["method"] in accuracy.METHODS[1:] and "referenceMethod" not in c,"TDA unsupported for requested method")
            accuracy.validate_atoms(t,True)
    return d


def run(dataset, cores=2, seconds=240, memory=1024, worker=accuracy.launch):
    d=validate(dataset)
    check(integer(cores,1,4) and integer(seconds,1,3600) and integer(memory,256,4096),"Invalid resources")
    start=time.perf_counter()
    rows=[]
    measurements={}
    errors=[]
    factors=UNITS[d["unit"]]
    trial=accuracy.profile(cores,1e-11,3)
    for case in d["cases"]:
        row={"id":case["id"],"status":"failed","calculations":[]}
        begin=time.perf_counter()
        def quantity(method):
            total=[]
            for term in case["terms"]:
                spec={k:v for k,v in term.items() if k!="coefficient"}
                spec.update(method=method,basis=d["basis"],maxCycles=80,memoryMB=memory)
                key=accuracy.digest([spec,trial])
                row["calculations"].append(dict(job=key,coefficient=term["coefficient"],method=method))
                if key not in measurements:
                    left=seconds-(time.perf_counter()-start)
                    if left<=0:
                        raise TimeoutError("time budget exhausted")
                    try:
                        result=worker(dict(spec=spec,trial=trial),left)
                    except subprocess.TimeoutExpired:
                        result={"error":"time budget exhausted","wallSeconds":left}
                    except (RuntimeError,ValueError,IndexError,OSError) as ex:
                        result={"error":str(ex)[:200]}
                    measurements[key]={"method":method,**result}
                calc=measurements[key]
                if not calc.get("converged"):
                    raise ValueError(calc.get("error","SCF did not converge"))
                total.append(calc["energyHa"]*term["coefficient"])
            return math.fsum(total)*factors
        try:
            row["value"]=quantity(d["method"])
            if d["purpose"]!="performance":
                ref=quantity("fci") if "referenceMethod" in case else case["reference"]
                row.update(reference=ref,error=row["value"]-ref)
                errors.append(row["error"])
            row["status"]="ok"
        except (ValueError,TimeoutError) as ex:
            row["errorMessage"]=str(ex)[:256]
        row["wallSeconds"]=time.perf_counter()-begin
        rows.append(row)
    scfs=[m["scfConverged"] for m in measurements.values() if "scfConverged" in m]
    failed=[r["id"] for r in rows if r["status"]!="ok"]
    mem=[m["peakMemoryMiB"] for m in measurements.values() if m.get("peakMemoryMiB")]
    return dict(format="aether.benchmark-report.v1", purpose=d["purpose"], unit=d["unit"], name=d["name"],
                input=d,inputSHA256=accuracy.digest(d),inputParameters=dict(cores=cores,seconds=seconds,memoryMB=memory,
                    maxCycles=80,profile=trial,unit="Angstrom",hartreeToReport=factors),
                versions=dict(python=platform.python_version(),os=platform.system(),machine=platform.machine()),
                attemptedSCFs=len(measurements),knownSCFStatuses=len(scfs),
                scfConvergenceRate=sum(scfs)/len(scfs) if scfs else None,
                calculationSuccessRate=(len(rows)-len(failed))/len(rows),failedCases=failed,
                elapsedSeconds=time.perf_counter()-start,peakMemoryMiB=max(mem,default=None),gpuUsage="CPU only",
                metrics=dict(n=len(errors),mae=statistics.fmean(map(abs,errors)) if errors else None,
                    maxAbsoluteError=max(map(abs,errors),default=None),
                    rmse=math.sqrt(statistics.fmean([e*e for e in errors])) if errors else None),
                measurements=measurements,cases=rows,
                replay="python -I -B -X utf8 benchmark.py report.json --cores %d --seconds %d --memory %d"%(cores,seconds,memory))


def own(name):
    def pair(a,b,d,q=0,**kw):
        return dict(atoms=[dict(el=a,x=0,y=0,z=0),dict(el=b,x=0,y=0,z=d)],charge=q,multiplicity=1,
                    coefficient=1,**kw)
    d=dict(format="aether.benchmark-set.v1",name=name,source="Aether analytic test coordinates, in angstrom",
           purpose="performance",unit="Ha",basis="cc-pvdz",method="hf",cases=[])
    if name in ("two-electron","dissociation"):
        d.update(method="ccsd(t)" if name=="two-electron" else "mp2",
                 purpose="implementation" if name=="two-electron" else "theory",
                 source="Aether fixed geometries with on-the-fly PySCF FCI in identical Gaussian basis")
        distances=[.74,1.4] if name=="two-electron" else [.50,.74,1.,1.4,2.,3.]
        d["cases"]=[dict(id="H2_%.2f"%x,terms=[pair("H","H",x)],referenceMethod="fci") for x in distances]
        if name=="two-electron":
            d["cases"].append(dict(id="HeH+",terms=[pair("He","H",.77,1)],referenceMethod="fci"))
    elif name=="heavy":
        d.update(basis="def2-svp")
        d["cases"]=[dict(id=s+"H",terms=[pair(s,"H",x,ecp="def2-svp")]) for s,x in [("Au",1.52),("Ag",1.62),("I",1.61)]]
        d["cases"].append(dict(id="BrH_X2C",terms=[pair("Br","H",1.41,x2c=True)]))
    else:
        raise ValueError("Unknown internal set")
    return d


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("dataset",help="Dataset, prior report, or two-electron / dissociation / heavy")
    p.add_argument("--cores",type=int,default=2)
    p.add_argument("--seconds",type=int,default=240)
    p.add_argument("--memory",type=int,default=1024)
    a=p.parse_args()
    if a.dataset in ("two-electron","dissociation","heavy"):
        d=own(a.dataset)
    else:
        file=Path(a.dataset)
        check(file.is_file() and file.stat().st_size<=64*1024**2,"Use JSON up to 64 MiB")
        d=json.loads(file.read_text(encoding="utf-8-sig"))
        if d.get("format")=="aether.benchmark-report.v1":
            check(accuracy.digest(d["input"])==d["inputSHA256"],"Changed report input")
            d=d["input"]
    out=run(d,a.cores,a.seconds,a.memory)
    print(json.dumps(out,allow_nan=False,indent=2))
    return int(bool(out["failedCases"]))


if __name__=="__main__":
    try:
        raise SystemExit(main())
    except (ValueError,TypeError,KeyError,OSError) as exc:
        print(str(exc),file=sys.stderr)
        raise SystemExit(2)
