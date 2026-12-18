"""Plan PES energy evaluations for the H/D exponential amplitude ratio."""
import math
from pathlib import Path
import runpy
import time

import numpy as np
from scipy.spatial.distance import cdist

_path = runpy.run_path(str(Path(__file__).with_name("instanton.py")))
check = _path["check"]
HBAR = _path["HBAR"]


def _weights(times):
    """Trapezoidal quadrature of a potential perturbation, in inverse eV."""
    dt = np.diff(np.asarray(times, float))
    check(dt.ndim == 1 and dt.size and np.all(dt > 0), "Expected increasing imaginary times.")
    return (np.r_[0., dt] + np.r_[dt, 0.]) / (2 * HBAR)


def _sensitivity(result):
    # Stationarity eliminates the first-order variation through the path.
    # Both isotopes see the same PES error, with opposite signs in (SD-SH)/hbar.
    w = _weights(result["imaginaryTimeFs"])
    h, d = (np.asarray(result[k]["pathA"], float) for k in ("H", "D"))
    check(h.shape == d.shape and h.ndim == 2 and len(h) == len(w), "Inconsistent H/D paths.")
    nodes, ids = np.unique(np.vstack((h, d)), axis=0, return_inverse=True)
    ids = ids.ravel()
    signed = np.bincount(ids[len(w):], w, len(nodes)) - np.bincount(ids[:len(w)], w, len(nodes))
    keep = signed != 0
    return nodes[keep], signed[keep]


def _kernel(a, b, length, centered=False):
    # K - 1 is equivalent to K when contracted with signed weights of zero sum.
    # expm1 preserves small differences for long correlation lengths.
    value = cdist(a, b, "sqeuclidean")
    value *= -.5 / (length * length)
    return np.expm1(value, out=value) if centered else np.exp(value, out=value)


def _plan(result, candidates, gp, batch, deadline):
    def check_time():
        if time.perf_counter() > deadline:
            raise TimeoutError("PES sampling exceeded maxSeconds.")

    points = np.asarray([c["pointA"] for c in candidates], float)
    cost = np.array([c["cost"] for c in candidates], float)
    length, amplitude = gp["lengthScaleA"], gp["amplitudeEV"]
    noise = np.array([c["noiseEV"] for c in candidates], float) / amplitude
    nodes, w = _sensitivity(result)
    if not len(w):
        return 0., []
    check_time()
    # Work in units of the GP amplitude to avoid scaling the covariance matrix.
    initial = float(w @ (_kernel(nodes, nodes, length, centered=True) @ w))
    floor = 64 * np.finfo(float).eps
    check(math.isfinite(initial) and initial >= -floor * np.sum(np.abs(w))**2,
          "Numerically unstable GP variance.")
    if initial <= 0:
        return 0., []
    cross = np.empty(len(points))
    for start in range(0, len(points), 256):
        check_time()
        block = slice(start, start+256)
        cross[block] = _kernel(points[block], nodes, length, centered=True) @ w

    # Pivoted Cholesky columns for the selected observations. Never form the
    # full candidate-by-candidate matrix. Each point can be selected once.
    columns = np.empty((len(points), batch), order="F")
    available = np.ones(len(points), dtype=bool)
    diagonal = np.ones(len(points)) + noise**2
    check(np.isfinite(diagonal).all(), "Noise to amplitude ratio is too large.")
    variance, selected = initial, []
    for k in range(batch):
        check_time()
        usable = available & (diagonal > floor * (k+1))
        gain = np.divide(cross**2, diagonal, where=usable, out=np.zeros_like(cross))
        usable &= gain > floor * initial
        if not usable.any():
            break
        score = np.where(usable, gain/cost, -np.inf)
        i = int(np.argmax(score))
        pivot = np.sqrt(diagonal[i])
        column = _kernel(points, points[i:i+1], length).ravel()
        if k:
            column -= columns[:, :k] @ columns[i, :k]
        column /= pivot
        columns[:, k] = column
        available[i] = False
        cross -= column * (cross[i] / pivot)
        diagonal -= column**2
        check(gain[i] <= variance + floor * (k+1) * initial, "Unstable conditional GP variance.")
        reduction = min(variance, float(gain[i]))
        variance -= reduction
        selected.append(dict(candidates[i], varianceReduction=reduction * amplitude**2,
                             reductionPerCost=reduction * amplitude**2 / cost[i].item(),
                             posteriorStd=math.sqrt(variance) * amplitude))
    check_time()
    return math.sqrt(initial) * amplitude, selected


def _positive(value):
    return type(value) in (int, float) and math.isfinite(value) and value > 0


def calculate(job):
    start = time.perf_counter()
    limits = {"maxSeconds", "memoryMB", "cores"}
    check(type(job) is dict and job.get("kind") == "instantonSampling"
          and set(job) <= limits | {"kind", "surface", "gp", "candidates", "batchSize"}
          and type(job.get("surface")) is dict, "Expected instantonSampling with an instanton surface.")
    surface = {**job["surface"], **{k:job[k] for k in limits if k in job}}
    settings, model = _path["inputs"](surface)
    check(model.deuterate.any(), "Mark hydrogen coordinates with deuterate for the H/D comparison.")
    gp = job.get("gp")
    check(type(gp) is dict and set(gp) == {"lengthScaleA", "amplitudeEV"}
          and all(_positive(v) and 0 < v*v < math.inf for v in gp.values()),
          "Supply positive finite GP lengthScaleA and amplitudeEV.")
    raw = job.get("candidates")
    check(type(raw) is list and raw, "Supply candidate energy evaluations.")
    batch = job.get("batchSize", 1)
    check(type(batch) is int and 1 <= batch <= len(raw), "Invalid batchSize.")
    n = 2 * settings["beadCounts"][-1]
    d = len(model.labels)
    # Dense path kernel plus candidate vectors, cross-covariance blocks and pivots.
    estimate = 8 * (n*n + (256 + 8*d)*n + len(raw)*(batch + d + 96))
    check(estimate <= settings["memoryMB"] * 1024**2, "Sampling plan exceeds memoryMB.")
    deadline = start + settings["maxSeconds"]
    ids, candidates = set(), []
    for item in raw:
        check(type(item) is dict and set(item) <= {"id", "pointA", "cost", "noiseEV"},
              "Expected id, pointA and optional cost and noiseEV.")
        name, point = item.get("id"), item.get("pointA")
        check(type(name) is str and name.strip() and name not in ids, "Supply unique candidate ids.")
        check(type(point) is list and len(point) == d and
              all(type(x) in (int, float) and math.isfinite(x) for x in point),
              "pointA must have one finite value per surface coordinate.")
        cost, noise = item.get("cost", 1.), item.get("noiseEV", 0.)
        check(_positive(cost) and type(noise) in (int, float) and math.isfinite(noise) and noise >= 0,
              "Supply positive costs and nonnegative energy noise.")
        ids.add(name)
        candidates.append(dict(id=name, pointA=point, cost=cost, noiseEV=noise))
    result = _path["calculate"](surface)
    check(result["converged"] and result["logAmplitudeRatioHD"] is not None,
          "Resolve both stationary paths before planning PES samples.")
    prior, selected = _plan(result, candidates, gp, batch, deadline)
    posterior = selected[-1]["posteriorStd"] if selected else prior
    warnings = list(result["warnings"]) + [
        "Linearized shared PES uncertainty on fixed stationary H/D paths. GP parameters are supplied.",
        "Planning only. No candidate energies were evaluated. Refit the surface and reoptimize after sampling."]
    if len(selected) < batch:
        warnings.append("No further numerically resolved variance reduction among the supplied candidates.")
    rows = [[i, c["id"], c["cost"], c["varianceReduction"], c["reductionPerCost"], c["posteriorStd"]]
            for i, c in enumerate(selected, 1)]
    check(time.perf_counter() <= deadline, "Sampling deadline exceeded.")
    return dict(kind="instantonSampling", format="aether.instanton-sampling.v1", settings=job,
                engine="Aether · PES sampling", labels=result["labels"],
                summary=f"H/D · {len(selected)} of {len(raw)} points · predicted SD {prior:.5g} → {posterior:.5g}",
                logAmplitudeRatioHD=result["logAmplitudeRatioHD"], selected=selected,
                priorStd=prior, posteriorStd=posterior, converged=True, physicalConvergence="unresolved",
                table=dict(columns=["Rank", "Point", "Cost", "Variance decrease", "Decrease / cost", "Predicted SD"],
                           rows=rows),
                chart=dict(x=list(range(len(rows)+1)), xLabel="Points added", yLabel="Predicted SD",
                           series=[dict(label="(SD − SH) / ħ", values=[prior]+[r[-1] for r in rows])]),
                elapsedSeconds=time.perf_counter()-start, warnings=warnings)
