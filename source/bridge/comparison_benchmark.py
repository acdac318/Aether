"""Offline evidence comparison. Only run_diatomics starts electronic calculations."""
from collections import defaultdict
from copy import deepcopy
from pathlib import Path
import math
import runpy
import statistics
import time


_FORMAT = "aether.comparison-benchmark.v1"
_DIATOMICS = {"N2":(["N","N"],"14N2"),"CO":(["C","O"],"12C16O"),"HF":(["H","F"],"1H19F")}
_UNITS = {}
for _dimension, _scales in {
        "length":{"Å":1.,"angstrom":1.,"pm":.01,"nm":10.,"bohr":.529177210544},
        "frequency":{"cm⁻¹":1.,"cm-1":1.,"cm^-1":1.,"THz":1e12/29979245800.,"GHz":1e9/29979245800.},
        "energy":{"eV":1.,"meV":1e-3,"Ha":27.211386245981,"kJ/mol":1/96.48533212331,
                  "kcal/mol":4.184/96.48533212331},
        "fraction":{"1":1.,"%":.01}, "time":{"s":1.,"ms":.001,"ps":1e-12,"fs":1e-15},
        "angle":{"deg":1.,"°":1.,"rad":180/math.pi}}.items():
    for _unit, _scale in _scales.items():
        _UNITS[_unit]=(_dimension,_scale)


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _number(x):
    return type(x) in (float,int) and math.isfinite(x)


def _text(x):
    return isinstance(x,str) and bool(x.strip())


def _scale(source, target):
    if source==target:
        return 1.
    if source not in _UNITS or target not in _UNITS or _UNITS[source][0]!=_UNITS[target][0]:
        return None
    return _UNITS[source][1]/_UNITS[target][1]


def _index(items):
    _check(isinstance(items,list) and items,"Expected a nonempty array")
    result={}
    for item in items:
        _check(isinstance(item,dict) and _text(item.get("id")) and item["id"] not in result,
               "Supply distinct nonempty ids")
        result[item["id"]]=item
    return result


def _validate(job):
    _check(isinstance(job,dict) and job.get("kind")=="comparisonBenchmark" and job.get("format")==_FORMAT,
           "Invalid benchmark format")
    refs, methods=_index(job.get("references")),_index(job.get("methods"))
    baseline=job.get("baselineId")
    _check(_text(baseline) and baseline in methods,"Specify the baselineId")
    for m in methods.values():
        _check(_text(m.get("label")) and m.get("engine") in
               ("classical","quantum-hardware","quantum-simulator"),"Identify method label and engine")
    unit={}
    for r in refs.values():
        _check(all(_text(r.get(k)) for k in ("molecule","unit","property","source"))
               and r.get("sourceType") in ("experiment","reference") and _number(r.get("value"))
               and isinstance(r.get("conditions"),dict) and r["conditions"],"Invalid reference or provenance")
        _check(r.get("sigma") is None or (_number(r["sigma"]) and r["sigma"]>=0),"Invalid reference sigma")
        _check(r.get("tolerance") is None or (_number(r["tolerance"]) and r["tolerance"]>0),
               "Invalid accuracy threshold")
        target=unit.setdefault(r["property"],r["unit"])
        _check(_scale(r["unit"],target) is not None,"Incompatible reference units for one property")
        if r["property"] in ("re","omega_e"):
            expected="length" if r["property"]=="re" else "frequency"
            _check(_UNITS.get(r["unit"],(None,))[0]==expected,"Incorrect spectroscopic unit")
    data={}
    _check(isinstance(job.get("results",[]),list),"Expected a results array")
    for result in job.get("results",[]):
        _check(isinstance(result,dict) and _text(result.get("referenceId")) and _text(result.get("methodId")),
               "Specify result referenceId and methodId")
        key=result["referenceId"],result["methodId"]
        _check(key[0] in refs and key[1] in methods and key not in data,
               "Unknown reference/method or duplicate result. Store timings in one array.")
        data[key]=result
    return refs,methods,baseline,unit,data


def _compare(ref, method, result, unit):
    factor=_scale(ref["unit"],unit)
    reference=ref["value"]*factor
    sigma=None if ref.get("sigma") is None else ref["sigma"]*factor
    tolerance=None if ref.get("tolerance") is None else ref["tolerance"]*factor
    row=dict(referenceId=ref["id"],methodId=method,molecule=ref["molecule"],property=ref["property"],
             unit=unit,reference=reference,referenceSigma=sigma,referenceType=ref["sourceType"],
             value=None,error=None,absoluteError=None,combinedSigma=None,zScore=None,tolerance=tolerance,
             wallSeconds=None,timingScope=None,runs=0,cost=None,currency=None,notes=[])
    def rejected(reason, status="excluded"):
        return dict(row,status=status,reason=reason)
    if result is None:
        return rejected("No result supplied","missing")
    if _text(result.get("excludeReason")):
        return rejected(result["excludeReason"])
    if result.get("converged") is not True:
        return rejected("Convergence failed or unverified")
    for field in ("molecule","property","conditions"):
        if result.get(field)!=ref[field]:
            return rejected(field+" mismatch")
    if not _number(result.get("value")):
        return rejected("Missing or non-finite result")
    conversion=_scale(result.get("unit"),unit) if _text(result.get("unit")) else None
    if conversion is None:
        return rejected("Missing or incompatible units")
    value=result["value"]*conversion
    err=value-reference
    if not math.isfinite(err):
        return rejected("Unrepresentable difference")
    s=result.get("sigma")
    if s is not None and not (_number(s) and s>=0):
        return rejected("Invalid result sigma")
    row.update(status="included",reason=None,value=value,error=err,absoluteError=abs(err))
    if s is not None and sigma is not None:
        width=math.hypot(sigma,s*conversion)
        row.update(combinedSigma=width,zScore=err/width if width else None)
    else:
        row["notes"].append("Combined standard uncertainty unavailable")
    wall=result.get("wallSeconds")
    times=wall if isinstance(wall,list) else [wall]
    if times and all(_number(t) and t>0 for t in times) and _text(result.get("timingScope")):
        row.update(wallSeconds=statistics.median(times),runs=len(times),timingScope=result["timingScope"],
                   minSeconds=min(times),maxSeconds=max(times))
    else:
        row["notes"].append("Wall times or timing scope unavailable")
    cost,currency=result.get("cost"),result.get("currency")
    if _number(cost) and cost>=0 and _text(currency):
        row.update(cost=cost,currency=currency)
    else:
        row["notes"].append("Cost or currency unavailable")
    return row


def _mean(values):
    return statistics.fmean(values) if values else None


def _summary(method, prop, unit, rows):
    included=[r for r in rows if r["status"]=="included"]
    errors=[r["error"] for r in included]
    currencies={r["currency"] for r in included}
    currency=next(iter(currencies)) if len(currencies)==1 else None
    times=[r["wallSeconds"] for r in included]
    comparable=len({r["timingScope"] for r in included})==1 and None not in times
    return dict(methodId=method["id"],label=method["label"],engine=method["engine"],
                property=prop,unit=unit,n=len(errors),total=len(rows),
                mae=_mean(list(map(abs,errors))),bias=_mean(errors),
                rmse=math.hypot(*errors)/math.sqrt(len(errors)) if errors else None,
                maxAbsError=max(map(abs,errors),default=None),
                meanWallSeconds=_mean(times) if comparable else None,
                totalCost=math.fsum(r["cost"] for r in included) if currency else None,currency=currency)


def _paired(baseline, method, prop, unit, group, source):
    pairs=[(a,b) for a,b in zip(group[source,baseline,prop],group[source,method,prop],strict=True)
           if a["status"]==b["status"]=="included"]
    notes=[]
    speedup=cost_ratio=currency=None
    scopes={r["timingScope"] for pair in pairs for r in pair}
    if pairs and len(scopes)==1 and None not in scopes:
        speedup=math.fsum(a["wallSeconds"] for a,_ in pairs)/math.fsum(b["wallSeconds"] for _,b in pairs)
    else:
        notes.append("Missing or inconsistent timing scope")
    currencies={r["currency"] for pair in pairs for r in pair}
    if pairs and len(currencies)==1 and None not in currencies:
        currency=next(iter(currencies))
        total=math.fsum(b["cost"] for _,b in pairs)
        if total:
            cost_ratio=math.fsum(a["cost"] for a,_ in pairs)/total
        else:
            notes.append("Zero denominator in cost ratio")
    else:
        notes.append("Missing or inconsistent currency")
    return dict(baselineId=baseline,methodId=method,property=prop,unit=unit,n=len(pairs),
                referenceIds=[a["referenceId"] for a,_ in pairs],
                baselineMAE=_mean([a["absoluteError"] for a,_ in pairs]),
                mae=_mean([b["absoluteError"] for _,b in pairs]),speedup=speedup,
                costRatio=cost_ratio,currency=currency,notes=notes)


def _quantum(methods,baseline,rows):
    rows_by_key={(r["methodId"],r["referenceId"]):r for r in rows}
    alternatives=[m for m in methods.values() if m["engine"]!="classical"]
    assessments=[]
    for method in alternatives:
        reasons=set()
        if method["engine"]!="quantum-hardware":
            reasons.add("Simulation is not hardware evidence")
        if methods[baseline]["engine"]!="classical":
            reasons.add("A classical baseline is required")
        if not _text(method.get("backend")) or not _text(method.get("evidence")):
            reasons.add("Hardware identity and independent evidence required")
        for r in rows:
            if r["methodId"]!=method["id"]:
                continue
            a=rows_by_key[baseline,r["referenceId"]]
            if a["status"]!="included" or r["status"]!="included":
                reasons.add("Incomplete matched set")
                continue
            if any(x["combinedSigma"] is None or x["tolerance"] is None or
                   x["absoluteError"]+2*x["combinedSigma"]>x["tolerance"] for x in (a,r)):
                reasons.add("Common accuracy target with uncertainties not verified")
            if any(x["runs"]<3 or x["timingScope"]!="end-to-end" for x in (a,r)):
                reasons.add("Require repeated end-to-end wall times")
            elif r["maxSeconds"]>=a["minSeconds"]:
                reasons.add("Timing ranges overlap or the hardware workflow is slower")
            if r["currency"] is None or r["currency"]!=a["currency"] or r["cost"]>a["cost"]:
                reasons.add("Cost parity or savings not documented")
        assessments.append(dict(methodId=method["id"],reasons=sorted(reasons),
                                status="not-established" if reasons else "candidate"))
    status="not-applicable" if not assessments else (
        "candidate" if any(a["status"]=="candidate" for a in assessments) else "not-established")
    reasons=sorted({r for a in assessments for r in a["reasons"]}) or (
        ["No quantum workflow in this comparison"] if not assessments else ["Independent review required"])
    return dict(status=status,reasons=reasons,assessments=assessments,proven=False)


def calculate(job):
    """Compare saved values. Never run an external engine or retrieve data."""
    refs,methods,baseline,units,data=_validate(job)
    groups=defaultdict(list)
    rows=[]
    for key,ref in refs.items():
        prop=ref["property"]
        for method in methods:
            row=_compare(ref,method,data.get((key,method)),units[prop])
            rows.append(row)
            groups[ref["sourceType"],method,prop].append(row)
    # Keep errors against experiments distinct from errors against computed references.
    classes=dict.fromkeys((ref["sourceType"],ref["property"]) for ref in refs.values())
    summary=[dict(_summary(m,prop,units[prop],groups[src,k,prop]),referenceType=src)
             for k,m in methods.items() for src,prop in classes]
    comparisons=[dict(_paired(baseline,k,prop,units[prop],groups,src),referenceType=src)
                 for k in methods if k!=baseline for src,prop in classes]
    missing=sum(r["status"]=="missing" for r in rows)
    excluded=sum(r["status"]=="excluded" for r in rows)
    return dict(format=_FORMAT,kind="comparisonBenchmark",references=list(refs.values()),methods=list(methods.values()),
                environment=job.get("environment"),rows=rows,summary=summary,comparisons=comparisons,
                quantumAdvantage=_quantum(methods,baseline,rows),converged=not (missing or excluded),
                missingCount=missing,excludedCount=excluded)


def _molecule_run(name, method, derivative):
    from scipy import constants, optimize
    from pyscf import gto, scf
    from pyscf.data import elements
    elements2, _ = _DIATOMICS[name]
    bohr = constants.physical_constants["Bohr radius"][0]
    hartree = constants.physical_constants["Hartree energy"][0]
    work = defaultdict(int)
    cache = {}
    def gradient(r):
        if r in cache:
            return cache[r]
        mol = gto.M(atom=[(elements2[0],(0,0,0)),(elements2[1],(0,0,r))],unit="Bohr",
                    charge=0,spin=0,basis="cc-pvdz",verbose=0,max_memory=512)
        if method=="MP2":
            _, g, _, _ = derivative["_point"](mol,None,"diatomic",work)
        else:
            mf = scf.RHF(mol)
            mf.chkfile = None
            mf.conv_tol = derivative["SCF_TOL"]
            mf.conv_tol_grad = derivative["GRAD_TOL"]
            mf.check_convergence = derivative["_scf_converged"]
            mf.max_cycle = 100
            mf.kernel()
            _check(mf.converged and math.isfinite(mf.e_tot),"RHF convergence failed")
            work["scfCycles"] += int(mf.cycles)
            work["gradientEvaluations"] += 1
            g = mf.nuc_grad_method().kernel()
        _check(math.isfinite(g[1,2]) and abs(g[1,2]+g[0,2])<1e-7,"Invalid bond force")
        cache[r] = float(g[1,2])
        return cache[r]

    # Common geometry bracket and step sizes independent of all reference values.
    r = optimize.brentq(gradient,.8e-10/bohr,1.35e-10/bohr,xtol=1e-8)
    residual = abs(gradient(r))
    _check(residual<1e-7,"Bond stationarity failed")
    masses = [elements.COMMON_ISOTOPE_MASSES[elements.charge(el)] for el in elements2]
    mu = constants.atomic_mass/(1/masses[0]+1/masses[1])
    def frequency(h):
        k = (gradient(r+h)-gradient(r-h))/(2*h)
        _check(k>0,"Stationary point is not a bond minimum")
        return math.sqrt(k*hartree/(bohr**2*mu))/(2*math.pi*constants.c*100)
    first, second, third = (frequency(h) for h in (.02,.01,.005))
    coarse, fine = (4*second-first)/3,(4*third-second)/3
    _check(abs(fine-coarse)<.1,"Refine bond curvature before comparing")
    return {"re":r*bohr*1e10, "omega_e":fine}, dict(work, massesU=masses,
            forceResidualHaBohr=residual, refinementCm1=abs(fine-coarse))


def run_diatomics(job, *, repeats=3):
    """Run the fixed RHF/MP2 cc-pVDZ workflow and return a new comparison job."""
    import pyscf
    from pyscf import lib
    import numpy as np
    import scipy
    _check(type(repeats) is int and repeats>=1,"Give a positive repeat count")
    derivative = runpy.run_path(str(Path(__file__).with_name("mp2_derivatives.py")))
    result = deepcopy(job)
    _validate(job)
    _check([m["id"] for m in job["methods"]]==["RHF","MP2"] and
           all(m["engine"]=="classical" and m["label"]==m["id"]+"/cc-pVDZ" for m in job["methods"]),
           "Use the bundled diatomic plan")
    references = {(r["molecule"],r["property"]):r for r in job["references"]}
    _check(len(references)==len(job["references"])==6,"Use the complete diatomic reference set")
    runs = {}
    with lib.with_omp_threads(1):
        for repeat in range(repeats):
            for name, (_, isotope) in _DIATOMICS.items():
                for method in (("MP2","RHF") if repeat%2 else ("RHF","MP2")):
                    started = time.perf_counter()
                    values, diagnostics = _molecule_run(name,method,derivative)
                    elapsed = time.perf_counter()-started
                    for prop, unit in (("re","Å"),("omega_e","cm⁻¹")):
                        ref = references[name,prop]
                        cond = dict(phase="gas",isotopologue=isotope,state="X",charge=0,multiplicity=1)
                        _check(ref["conditions"]==cond and ref["unit"]==unit,"Unexpected reference conditions")
                        record = runs.setdefault((name,method,prop),dict(
                            referenceId=ref["id"],methodId=method,molecule=name,property=prop,unit=unit,
                            conditions=cond,value=values[prop],converged=True,wallSeconds=[],
                            timingScope="joint distance and harmonic frequency, warm process",
                            runId=name+"-"+method,diagnostics=diagnostics))
                        _check(abs(values[prop]-record["value"]) < (1e-7 if prop=="re" else .01),
                               "Inconsistent repeated predictions")
                        record["wallSeconds"].append(elapsed)
    result["results"]=list(runs.values())
    result["environment"]=dict(pyscf=pyscf.__version__,numpy=np.__version__,scipy=scipy.__version__,
                               threads=1,basis="cc-pVDZ",correlation="all-electron",repeats=repeats)
    return result
