"""Absorption-weighted incoherent mixtures for the reduced single-photon engine."""
from copy import deepcopy
import json
import math
from pathlib import Path
import runpy

import numpy as np

# Use the constants and units of observation_core.cjs.
_KB = 8.617333262145e-5
_HC = 1239.841984332
_FIELDS = ("yield", "absorbedFraction", "photons", "expectedCounts", "crossSectionCm2")
_PARAMETERS = {"sample.temperature", "sample.pressurePa", "sample.concentrationM",
               "sample.moleFraction", "light.photonFlux", "light.durationS", "light.bandwidthEV",
               "instrument.pathCm", "instrument.areaCm2", "instrument.efficiency"}


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _number(x, minimum=0, maximum=math.inf):
    _check(type(x) in (float,int) and math.isfinite(x) and minimum <= x <= maximum,
           f"Expected a finite value between {minimum} and {maximum}")
    return x


def _orientation(orientations, light):
    if "polarization" in light:
        _check(orientations is None, "Set orientations or light.polarization, not both")
        orientations = [dict(polarization=light["polarization"], weight=1.)]
    if orientations is None or orientations == "isotropic":
        return None
    _check(isinstance(orientations,list) and orientations, "Supply a polarization quadrature")
    moment = np.zeros((3,3))
    for row in orientations:
        direction = np.asarray(row["polarization"],dtype=float)
        _check(direction.shape==(3,) and abs(np.linalg.norm(direction)-1) <= 1e-10,
               "Each polarization must be a molecular-frame unit vector")
        moment += _number(row["weight"])*np.outer(direction,direction)
    _check(0 < np.trace(moment) < math.inf,"Invalid orientation weights")
    return moment / np.trace(moment)


def _levels(components, temperature, default_model):
    _check(isinstance(components,list) and components, "Supply at least one mixture component")
    fractions = [_number(c["fraction"],0,1) for c in components]
    total = math.fsum(fractions)
    _check(abs(total-1.)<1e-12, "Fixed component fractions must sum to one")
    names = set()
    for c, fraction in zip(components, fractions):
        _check(set(c)<= {"name","fraction","levels","model"} and isinstance(c["name"],str)
               and c["name"] and c["name"] not in names,"Use unique component names and supported fields")
        names.add(c["name"])
        levels = c.get("levels",[{"name":"base"}])
        _check(isinstance(levels,list) and levels, "Supply a nonempty level list")
        seen, energies, weights = set(), [], []
        for level in levels:
            _check(set(level)<= {"name","energyEV","J","weight","degeneracy","model"}
                   and isinstance(level["name"],str) and level["name"] and level["name"] not in seen,
                   "Use unique level names and supported fields")
            seen.add(level["name"])
            angular = level.get("J",0)
            _check(type(angular) is int and angular>=0,"J must be a nonnegative integer")
            energies.append(_number(level.get("energyEV",0),-math.inf))
            degeneracy = level.get("degeneracy",1)
            _check(type(degeneracy) is int and degeneracy>=1,"Positive integer degeneracy required")
            weights.append(_number(level.get("weight",1))*degeneracy*(2*angular+1))
        _check(any(weights),"At least one level must have positive weight")
        floor = min(e for e,w in zip(energies,weights) if w)
        logs = [math.log(w)-(e-floor)/(_KB*temperature) if w else -math.inf
                for e,w in zip(energies,weights)]
        peak = max(logs)
        factors = [math.exp(log-peak) for log in logs]
        partition = math.fsum(factors)
        for level, factor in zip(levels, factors):
            population = (fraction/total)*(factor/partition)
            model = level.get("model",c.get("model",default_model))
            _check(isinstance(model,dict) and model.get("crossSectionCm2"),
                   "Supply an absolute isotropic cross section for each level")
            yield dict(component=c["name"],level=level["name"],population=population,
                       modelSource=model["source"]), model


def _curve(curve, wavelengths, upper=math.inf):
    data = np.asarray(curve)
    _check(data.dtype.kind in "iuf" and data.ndim==2 and data.shape[1]==2 and len(data)>=2
           and np.isfinite(data).all() and (np.diff(data[:,0])>0).all() and data[0,0]>0
           and (data[:,1]>=0).all() and (data[:,1]<=upper).all()
           and min(wavelengths)>=data[0,0] and max(wavelengths)<=data[-1,0],
           "Use finite ordered wavelength tables covering the full scan")
    return np.interp(wavelengths,data[:,0],data[:,1])


def _polarize(model, moment, temperature, light):
    # The unnormalized response is linear in the prepared populations. Fold
    # the orientational integral into strengths before normalizing the states.
    nms = light["wavelengthsNm"]
    sigma = _curve(model["crossSectionCm2"],nms)
    if moment is None:
        return model,sigma
    logs, factors, states = [], [], []
    for state in model["states"]:
        strength = _number(state["strength"])
        d = np.asarray(state.get("dipole",[]),float)
        if strength:
            _check(d.shape==(3,) and 0 < np.linalg.norm(d) < math.inf,
                   "Polarization averaging requires a transition dipole for each bright state")
            d = d/np.linalg.norm(d)
            factor = max(0.,3*float(d@moment@d))
        else:
            factor = 0.
        factors.append(factor)
        states.append(dict(state,strength=strength*factor))
        width = math.hypot(state["sigmaEV"],light.get("bandwidthEV",0))
        _check(state["sigmaEV"]>0 and width>0, "Positive linewidth required")
        base = strength*state.get("degeneracy",1)*state["sigmaEV"]/width
        peak = (math.log(base) if base>0 else -math.inf) - state.get("lowerEV",0)/(_KB*temperature)
        logs.append(peak-.5*((_HC/np.asarray(nms)-state["energyEV"])/width)**2)
    logs = np.asarray(logs)
    _check(np.isfinite(logs.max(axis=0)).all(),"No resolvable isotropic line")
    line = np.exp(logs-logs.max(axis=0))
    return dict(model,states=states), sigma*(np.asarray(factors)@line)/line.sum(axis=0)


def _mixture(request, job, evaluate):
    sample, light, inst = job["sample"], job["light"], job["instrument"]
    temperature = _number(sample["temperature"],1e-8)
    _check(("concentrationM" in sample) != ("pressurePa" in sample),
           "Choose exactly one of pressurePa and concentrationM")
    if "pressurePa" in sample:
        _check(sample["phase"]=="gas","Pressure conversion requires an ideal gas")
        density = _number(sample["pressurePa"])/(8314.462618*temperature)
    else:
        density = _number(sample["concentrationM"])
    density *= _number(sample.get("moleFraction",1),0,1)
    nms = [_number(w,1e-5) for w in light["wavelengthsNm"]]
    _check(nms and len(set(nms))==len(nms),"Use distinct wavelengths")
    moment = _orientation(request.get("orientations"),light)
    exposure = None
    if all(k in light for k in ("photonFlux","durationS")) and "areaCm2" in inst:
        exposure = _number(light["photonFlux"])*_number(light["durationS"])*_number(inst["areaCm2"])
    path = _number(inst["pathCm"]) if "pathCm" in inst else None
    response = _curve(inst["sensitivity"],nms,1) if "sensitivity" in inst else [1]*len(nms)
    efficiency = _number(inst["efficiency"],0,1)
    components, contributions = [], [[] for _ in nms]
    end = None
    warnings = set()
    converged = True
    for record, model in _levels(request["components"],temperature,job.get("model")):
        if end is None:
            end = _number(model["endFs"],1e-8)
        _check(model["endFs"]==end,"All yields must refer to the same observation time")
        index = len(components)
        components.append(record)
        model,sigma = _polarize(model,moment,temperature,light)
        active = [i for i,v in enumerate(sigma) if record["population"]*v>0]
        if not active:
            continue
        # All components see the same bath. The detector acts once, after
        # mixing. Never add backgrounds or Beer-Lambert losses per species.
        drive = {k:v for k,v in light.items() if k not in ("polarization","photonFlux","durationS")}
        drive["wavelengthsNm"] = [nms[i] for i in active]
        detector = dict(efficiency=1.,resolutionFs=inst.get("resolutionFs",0.))
        out = evaluate(dict(job,model=model,light=drive,instrument=detector))
        converged &= out.get("converged") is True
        warnings.update(out.get("warnings",[]))
        for i,row in zip(active,out["rows"],strict=True):
            _check(row["nm"]==nms[i] and row["unit"]==job["observe"]+"/absorbed photon",
                   "Reduced result does not match the product or wavelength")
            y = _number(row["yield"])
            signal = _number(row["trace"][-1]["response"]) if detector["resolutionFs"] else y
            contributions[i].append((index,float(sigma[i])*record["population"],y,signal))
            if exposure is not None and light["photonFlux"]*light["durationS"]*sigma[i]>.05:
                warnings.add("Check sample depletion. Single-photon response may saturate.")
    rows = []
    for i,parts in enumerate(contributions):
        cross = math.fsum(p[1] for p in parts)
        _check(cross>0, f"No absorption at {nms[i]} nm. Conditional yield is undefined.")
        shares = [0.]*len(components)
        for j,weight,_,_ in parts:
            shares[j] = weight/cross
        amount = math.fsum(shares[j]*y for j,_,y,_ in parts)
        observed = math.fsum(shares[j]*s for j,_,_,s in parts)
        absorbed = None if path is None else -math.expm1(-density*6.02214076e20*path*cross)
        photons = None if absorbed is None or exposure is None else exposure*absorbed
        count = None
        if photons is not None:
            count = _number(inst.get("background",0))+efficiency*response[i]*observed*photons
            if "saturation" in inst and count >= _number(inst["saturation"],1e-9):
                count = inst["saturation"]
                warnings.add("Detector saturated. Counts are clipped.")
        rows.append(dict(nm=nms[i],unit=job["observe"]+"/absorbed photon",absorptionWeights=shares,
                         crossSectionCm2=cross,absorbedFraction=absorbed,photons=photons,
                         expectedCounts=None if count is None else float(count),**{"yield":amount}))
    return dict(rows=rows,populations=components,warnings=sorted(warnings),densityM=density,endFs=end,
                converged=converged,orientationMoment=(np.eye(3)/3 if moment is None else moment).tolist())


def _propagate(spec, job, baseline, evaluate):
    _check(set(spec)<={"parameters","sigma","covariance","returnCovariance"},
           "Unknown uncertainty parameter")
    params = spec["parameters"]
    _check(isinstance(params,list) and params and len(set(params))==len(params)
           and set(params)<=_PARAMETERS,"Select distinct supported uncertainty parameters")
    n = len(params)
    _check(("sigma" in spec) != ("covariance" in spec),"Supply independent sigma or covariance")
    if "sigma" in spec:
        sigma = [_number(v) for v in spec["sigma"]]
        _check(len(sigma)==n,"One standard deviation per parameter")
        cov = np.diag(np.square(np.asarray(sigma,dtype=float)))
    else:
        cov = np.asarray(spec["covariance"])
        _check(cov.dtype.kind in "fiu" and cov.shape==(n,n) and np.isfinite(cov).all()
               and np.allclose(cov,cov.T,rtol=1e-12,atol=0) and np.all(np.diag(cov)>=0),
               "Use a finite symmetric covariance matrix in parameter order")
        cov = cov.astype(float)
        sd = np.sqrt(np.diag(cov))
        zero = sd==0
        _check(not np.any(cov[zero]),"A constant parameter cannot covary")
        # Scale away disparate units before checking positive semidefiniteness.
        scale = np.where(zero,1.,sd)
        _check(np.linalg.eigvalsh(cov/scale[:,None]/scale[None,:]).min()>=-1e-12,
               "Covariance must be positive semidefinite")
    _check(np.isfinite(cov).all(),"Unrepresentable input covariance")
    fields = [k for k in _FIELDS if baseline["rows"][0][k] is not None]
    values = lambda result: np.array([[r[k] for r in result["rows"]] for k in fields],float)
    slopes = np.zeros((*values(baseline).shape,n))
    error = np.zeros_like(slopes)
    steps = []
    _check(not any("Detector saturated" in s for s in baseline["warnings"]),
           "Detector clipping invalidates a local linear uncertainty estimate")
    for j,param in enumerate(params):
        section,key = param.split(".")
        _check(key in job[section],"Specify the nominal value of "+param)
        x = _number(job[section][key])
        if cov[j,j]==0:
            steps.append(0.)
            continue
        distance = min(x,1.-x) if key in ("moleFraction","efficiency") else x
        _check(distance>0, "Use an interior point for central differences: "+param)
        h = min(np.finfo(float).eps**.2*x,distance*.25)
        _check(h>0 and x+h*.5!=x,"Insufficient precision for "+param)
        steps.append(float(h))
        def point(dx):
            perturbed = dict(job)
            perturbed[section] = dict(job[section], **{key:float(x+dx)})
            result = evaluate(perturbed)
            _check(result["converged"] and not any("Detector saturated" in s for s in result["warnings"]),
                   "Refine time or remove detector clipping before error propagation")
            return values(result)
        coarse = (point(h)-point(-h))/(2*h)
        fine = (point(h/2)-point(-h/2))/h
        slopes[...,j] = (4*fine-coarse)/3
        error[...,j] = abs(fine-coarse)/3
    results = {}
    for name,jac,err in zip(fields,slopes,error):
        variance = np.einsum("ij,ij->i",jac@cov,jac)
        data = dict(sigma=np.sqrt(np.maximum(0.,variance)).tolist(),jacobian=jac.tolist(),
                    derivativeChange=err.tolist())
        if spec.get("returnCovariance") is True:
            data["covariance"] = (jac@cov@jac.T).tolist()
        results[name] = data
    return dict(method="first-order delta method",parameters=params,inputCovariance=cov.tolist(),
                steps=steps,outputs=results)


def calculate(request, runner=None):
    """Run a local reduced ensemble. No sampling, provider or external input code is required."""
    _check(set(request)<={"job","components","orientations","uncertainty"},"Unexpected sample option")
    job = deepcopy(request["job"])
    _check(job.get("kind")=="quantumObservation" and job.get("engine","reduced")=="reduced",
           "The mixture runner accepts reduced jobs only")
    if runner is None:
        runner = runpy.run_path(str(Path(__file__).with_name("quantum_observation.py")))["calculate"]
    cache = {}
    def cached(item):
        key = json.dumps(item,sort_keys=True,allow_nan=False)
        if key not in cache:
            out = runner(item)
            # Keep only the final reading for each channel and wavelength.
            rows = []
            for row in out["rows"]:
                kept = {k:row[k] for k in ("nm","unit","yield")}
                if item["instrument"]["resolutionFs"]:
                    kept["trace"] = [row["trace"][-1]]
                rows.append(kept)
            cache[key] = dict(rows=rows,converged=out.get("converged"),warnings=out.get("warnings",[]))
        return cache[key]
    def evaluate(j):
        return _mixture(request,j,cached)
    result = evaluate(job)
    if "uncertainty" in request:
        _check(result["converged"],"Converge the reduced calculation before error propagation")
        result["uncertainty"] = _propagate(request["uncertainty"],job,result,evaluate)
    result.update(format="aether.observation.sample.v1",runnerCalls=len(cache),observe=job["observe"],
                  claim="experiment-replacement-not-approved")
    json.dumps(result,allow_nan=False)
    return result
