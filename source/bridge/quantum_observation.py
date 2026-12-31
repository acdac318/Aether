"""Local-first research jobs. Remote execution and blind data have separate entry points."""
import json
from functools import lru_cache
import math
from pathlib import Path
import runpy
import shutil
import subprocess
from time import perf_counter


@lru_cache(maxsize=2)
def _propagator(path):
    # Long-running research sessions should only compile the Python driver once.
    return runpy.run_path(str(path))


def _module(name):
    if name in ("open", "esipt"):
        return _propagator(Path(__file__).with_name("observation_" + name + ".py"))
    return runpy.run_path(str(Path(__file__).with_name("observation_" + name + ".py")))


def _reduced(job):
    node = shutil.which("node")
    if not node:
        raise RuntimeError("Install Node.js for the shared reduced engine, or use the browser workspace.")
    worker = Path(__file__).resolve().with_name("observation_core.cjs")
    proc = subprocess.run([node, str(worker)], input=json.dumps(job, allow_nan=False),
                          capture_output=True, text=True, encoding="utf-8", timeout=job.get("maxSeconds", 300))
    if proc.returncode:
        reason = next((s for s in proc.stderr.splitlines() if s.startswith("Error: ")), "Invalid observation job")
        raise ValueError(reason[:400])
    return json.loads(proc.stdout)


def _reference(job, result):
    """Classical control. Integrate the density and every sink in a single matrix exponential."""
    import numpy as np
    from scipy.linalg import expm
    model = job["model"]
    h = np.diag([float(s["energyEV"]) for s in model["states"]])
    for i, j, v in model.get("couplings", []):
        h[i,j] += v
        h[j,i] += v
    n, m = len(h), len(model["channels"])
    # Row-major vectorization of A rho + rho A†. Bound dense scratch before allocation.
    k = n*n+m
    if 16*k*k*16 > job.get("memoryMB", 512)*1024**2:
        raise ValueError("Dense reference needs a larger memoryMB budget")
    error = 0.
    started = perf_counter()
    last_mask = matrix = None
    for row in result["rows"]:
        mask = row["open"]
        if mask != last_mask:
            rates = np.array([c["rates"] for c in model["channels"]], dtype=float)
            for i, c in enumerate(model["channels"]):
                if not mask[i]:
                    rates[i] = 0
                elif "quenchPerM" in c:
                    rates[i] += np.asarray(c["quenchPerM"]) * result["densityM"]
            a = -1j*h/.6582119569 - np.diag(rates.sum(axis=0)/2)
            gen = np.zeros((k,k), dtype=complex)
            gen[:n*n,:n*n] = np.kron(a,np.eye(n))+np.kron(np.eye(n),a.conj())
            gen[n*n:,np.arange(n)*(n+1)] = rates
            matrix = expm(gen*model["endFs"])[:,np.arange(n)*(n+1)]
            last_mask = mask
        final = matrix @ row["initialPopulations"]
        pops = final[:n*n:n+1].real
        flux = final[n*n:].real
        if not np.isfinite(final).all() or abs(pops.sum()+flux.sum()-1)>1.e-8:
            raise ArithmeticError("Dense reference lost probability")
        diff = max(abs(flux-row["channelProbabilities"]).max(),
                   abs(pops-row["trace"][-1]["states"]).max())
        error = max(error,float(diff))
        row["reference"] = dict(populations=pops.tolist(), channels=flux.tolist(), maxAbsDelta=float(diff))
    result["reference"] = dict(method="Liouville matrix exponential", maxAbsDelta=error,
                               elapsedSeconds=perf_counter()-started, scope="given populations and open channels")
    if error > result["tolerance"]:
        result["converged"] = False
        result["warnings"].append("Refine dtFs. The dense reference exceeds the population tolerance.")


def _packet_yield(job, out):
    counts = job["productCounts"]
    if not isinstance(counts,dict) or counts.keys()!=out["products"].keys() or any(
            type(v) is not int or v<0 for v in counts.values()):
        raise ValueError("Supply the nonnegative product count in every exit channel")
    per_photon = job.get("preparation") == "one-absorbed-photon"
    if per_photon and (job.get("light") or not job.get("preparationSource")):
        raise ValueError("Document single-photon preparation and remove subsequent driving fields")
    out["productYield"] = dict(value=math.fsum(p*counts[c] for c,p in out["products"].items()),
                               observable=job["observe"], multiplicities=counts,
                               unit="per absorbed photon" if per_photon else "per prepared ensemble")


def calculate(job):
    if job.get("kind") != "quantumObservation":
        raise ValueError("Expected kind quantumObservation")
    started = perf_counter()
    engine = job.get("engine", "reduced")
    if engine=="esipt":
        out = _module("esipt")["compute"](job)
    elif engine=="isotope-pulse":
        out = runpy.run_path(str(Path(__file__).with_name("isotope_pulse.py")))["compute"](job)
    elif engine=="reduced":
        out = _reduced(job)
        if job.get("reference") is True:
            _reference(job, out)
    elif engine in ("wave", "open"):
        module = _module(engine)
        args = (job["model"],job.get("light"),job.get("sample"))
        test = None
        if engine=="wave" and "refined" in job:
            test = module["convergence"](*args,job["refined"])
            delta = max(v["maxAbsDelta"] for k,v in test.items() if k!="refined")
        elif engine=="open" and job.get("refineTime") is True:
            test = module["convergence"](*args)
            delta = max(test["finalTraceDistance"], *test["maxAbsDelta"].values())
        if test is None:
            out = module["propagate" if engine=="wave" else "evolve"](*args)
            out["converged"] = None
        else:
            out = test.pop("refined")
            tol = job.get("tolerance",1e-4)
            if not math.isfinite(tol) or tol<=0:
                raise ValueError("Choose a positive tolerance")
            out.update(convergence=test, maxAbsDelta=delta, tolerance=tol, converged=delta<=tol)
        if "productCounts" in job:
            if engine!="wave":
                raise ValueError("Exit channel counts require the wave engine")
            _packet_yield(job,out)
        if "detector" in job:
            if "source" in job["detector"]:
                raise ValueError("The propagated trajectory is already the detector source")
            out["signal"] = _module("instrument")["calculate"](dict(job["detector"],source=out))
    elif engine in ("instrument", "pes"):
        out = _module(engine)["calculate"](job["request"])
    elif engine == "ensemble":
        if job["request"]["job"].get("engine","reduced")!="reduced":
            raise ValueError("An ensemble needs a reduced input")
        out = _module("sample")["calculate"](job["request"], runner=calculate)
    elif engine == "count-products":
        spec = job["request"]
        if spec.get("engine","reduced")!="reduced" or spec.get("kind")!="quantumObservation":
            raise ValueError("Product measurement requires a reduced input")
        outcome = _reduced(spec)
        if not outcome["converged"]:
            raise ValueError("Resolve the time-step warning before sampling")
        out = _module("quantum")["measure_products"](spec, outcome, shots=job.get("shots",4096),seed=job.get("seed",27))
        out["warnings"]=outcome["warnings"]
    elif engine == "qft":
        if job.get('light'):
            raise ValueError('This QFT control requires a time-independent model')
        out = _module('qft')['calculate'](job['model'],job.get('sample'))
    elif engine == "local-quantum":
        if job["request"].get("mode", "local")!="local":
            raise ValueError("Study allows only local Aer simulations")
        out = _module("quantum")["run"](job["request"])
    else:
        raise ValueError("Choose esipt, isotope-pulse, reduced, wave, open, pes, instrument, ensemble, count-products, qft or local-quantum")
    if "format" in out and engine!="reduced":
        out["engineFormat"]=out["format"]
    if "kind" in out and engine!="reduced":
        out["engineKind"]=out["kind"]
    out.update(kind="quantumObservation", format="aether.observation.v1", observationEngine=engine,
               claim="experiment-replacement-not-approved", wallSeconds=perf_counter()-started)
    return out


def freeze_yields(job, directory, *, scope, margin, alpha=.05, standard_errors=None):
    """Run before accessing measurements. Keep the receipt outside the study folder."""
    if job.get("engine","reduced")!="reduced" or job["model"].get("illustrative"):
        raise ValueError("Use a documented, non-teaching reduced model for this yield protocol")
    out=calculate(job)
    if not out["converged"]:
        raise ValueError("Resolve the numerical convergence warning before freezing yields")
    plan=dict(scope=scope,alpha=alpha,cases=[],input=job)
    if standard_errors is not None:
        if len(standard_errors)!=len(out["rows"]):
            raise ValueError("Supply one standard error per wavelength")
        plan["uncertaintyModel"]="independent-normal"
    predictions=[]
    for i,row in enumerate(out["rows"]):
        light=dict(job["light"])
        del light["wavelengthsNm"]
        cond=dict(sample=job["sample"],light=light,wavelengthNm=row["nm"],timeFs=job["model"]["endFs"])
        fields=dict(id="point-"+str(i+1),observable=job["observe"],unit=row["unit"],conditions=cond)
        plan["cases"].append(dict(fields,role="validation",kind="scalar",margin=margin))
        ideal=dict(value=row["yield"])
        if standard_errors is not None:
            ideal["se"]=standard_errors[i]
        predictions.append(dict(fields, ideal=ideal))
    return _module("validation")["freeze"](plan,predictions,directory)
