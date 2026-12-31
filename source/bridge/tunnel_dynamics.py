"""Local two-state Lindblad transients, strong-dephasing kinetics and a mock STM."""
import json
import math
import numpy as np


def _check(ok, why):
    if not ok:
        raise ValueError(why)


def _number(obj, key, low=0, high=1e20, default=None):
    value = obj.get(key, default)
    _check(type(value) in (int, float) and low <= value <= high, f"Invalid {key}")
    _check(value == 0 or abs(value) >= 1e-20, f"{key} too close to zero")
    return value


def _case(row):
    fields = {"id", "isotope", "splittingHz", "biasHz", "dephasingPerS",
              "forwardBathPerS", "reverseBathPerS", "holdout", "observation",
              "splittingErrorHz", "biasErrorHz", "dephasingErrorPerS"}
    _check(type(row) is dict and row.keys() <= fields, "Unknown case option")
    label, iso = row.get("id"), row.get("isotope")
    _check(type(label) is str and 1 <= len(label.strip()) <= 120, "Invalid case id")
    _check(type(iso) is str and 1 <= len(iso) <= 128 and set(iso) <= set("HD"),
           "Specify sites in a fixed order with H or D at each site")
    partial = len(set(iso)) == 2
    holdout = row.get("holdout", partial)
    _check(type(holdout) is bool and (holdout or not partial), "Mixed isotopes must be held out")
    item = dict(id=label, isotope=iso, holdout=holdout,
                splittingHz=_number(row, "splittingHz"), biasHz=_number(row, "biasHz", -1e20, default=0),
                dephasingPerS=_number(row, "dephasingPerS"))
    for field in ("forwardBathPerS", "reverseBathPerS", "splittingErrorHz",
                  "biasErrorHz", "dephasingErrorPerS"):
        item[field] = _number(row, field, default=0)
    _check(item["splittingErrorHz"] <= item["splittingHz"] and
           item["dephasingErrorPerS"] <= item["dephasingPerS"], "Negative lower bound")
    if "observation" in row:
        obs = row["observation"]
        _check(type(obs) is dict and set(obs) == {"forwardPerS", "reversePerS",
               "forwardSigmaLog", "reverseSigmaLog"}, "Supply both rates and log uncertainties")
        for d in ("forward", "reverse"):
            _number(obs, d + "PerS", 1e-20)
            _number(obs, d + "SigmaLog", 1e-6, 10)
        item["observation"] = dict(obs)
    return item


def _parameters(row, scale):
    a, b = row["forwardBathPerS"], row["reverseBathPerS"]
    return (math.tau * scale * row["splittingHz"], math.tau * row["biasHz"],
            row["dephasingPerS"] + (a+b)/2, a, b)


def _transients(params):
    """Batch independent Lindblad evolutions, keeping each physical time grid."""
    for start in range(0, len(params), 128):
        block = params[start:start+128]
        # An isotope label is not a kinetic parameter. Collapse only identical
        # augmented generators, and give each caller independent output lists.
        unique = list(dict.fromkeys(block))
        index = {row:i for i,row in enumerate(unique)}
        values = _propagate(unique)
        for row in block:
            t, p, gap, peak = values[index[row]]
            yield dict(timeS=t.tolist(), probabilityB=p.tolist(), levelGapHz=gap,
                       isolatedMaxProbabilityB=peak)


def _propagate(params):
    # z = pA - pB. The last component of the augmented vector stays 1.
    if len(params)==1 and not any(params[0]):
        return [(np.zeros(1),np.zeros(1),0.,0.)]
    generator = np.empty((len(params),4,4))
    step = np.zeros(len(params))
    levels = []
    for i,(delta,bias,gamma,a,b) in enumerate(params):
        generator[i] = [[-gamma,-bias,0,0], [bias,-gamma,-delta,0],
                        [0,delta,-a-b,b-a], [0,0,0,0]]
        gap = math.hypot(delta,bias)
        fastest = max(gap,gamma,a+b)
        if fastest:
            step[i] = math.tau / (64 * fastest)
        levels.append((gap/math.tau, (delta/gap)**2 if gap else 0.))
    # 64 steps per cycle of the fastest scale. ||G dt||inf <= 3 pi/32.
    # The same Horner polynomial handles critically damped generators.
    identity = np.eye(4)
    prop = identity
    for n in range(16, 0, -1):
        prop = identity + (step[:,None,None]/n) * (generator @ prop)
    states = np.empty((129,len(params),4))
    states[0] = [0.,0.,1.,1.]
    for i in range(128):
        np.matmul(prop, states[i,:,:,None], out=states[i+1,:,:,None])
    _check(np.all(np.linalg.norm(states[:,:,:3],axis=2) <= 1 + 1e-10),
           "Bloch vector lost positivity")
    prob = np.clip((1-states[:,:,2])/2, 0., 1.).T
    times = step[:,None]*np.arange(129)
    _check(np.isfinite(times).all() and all(math.isfinite(g) and math.isfinite(p)
                                           for g,p in levels), "Nonfinite transient")
    return [(t if dt else t[:1], p if dt else p[:1], gap, peak)
            for dt,t,p,(gap,peak) in zip(step,times,prob,levels)]


def _kinetics(row, scale):
    """Return the symmetric contribution and extrema over the input box."""
    delta, bias, gamma, a, b = _parameters(row, scale)
    ds = math.tau * scale * row["splittingErrorHz"]
    db = math.tau * row["biasErrorHz"]
    dg = row["dephasingErrorPerS"]
    if delta == 0:
        return (0., 0., 0.)
    # A conservative sufficient gate, including the whole uncertainty box.
    if delta + ds > .2*(gamma-dg) or a+b > .1*(gamma-dg):
        return None
    def rate(d, w, g):
        return .5 * d*d*g / (g*g + w*w)
    # g/(g²+w²) has its maximum at g=|w|, minimum at an endpoint.
    near, far = max(0., abs(bias)-db), abs(bias)+db
    peak_gamma = min(gamma+dg, max(gamma-dg, near))
    lo = min(rate(delta-ds, far, g) for g in (gamma-dg, gamma+dg))
    return rate(delta, bias, gamma), lo, rate(delta+ds, near, peak_gamma)


def _pole_check(params, k):
    """Slow population decay pole of the Bloch generator, in the gated regime."""
    delta, bias, gamma, a, b = params
    coarse = a+b+2*k
    pole = coarse
    # Substitution of exp(-r t) into the homogeneous equations gives a
    # contraction on 0 <= r <= .2 gamma when the separation checks hold.
    if delta:
        for _ in range(18):
            width = gamma-pole
            pole = a+b+delta*delta*width/(width*width + bias*bias)
    return dict(blochDecayPerS=pole, coarseDecayPerS=coarse,
                relativeError=abs(coarse-pole)/pole if pole else None)


def _choose_scale(rows, candidates):
    if candidates is None:
        return dict(splittingScale=1., trainingIds=[], scores=[])
    _check(type(candidates) is list and 2 <= len(candidates) <= 256, "Use 2–256 candidate scales")
    for scale in candidates:
        _check(type(scale) in (float, int) and 1e-6 <= scale <= 1e6, "Invalid splitting scale")
    _check(len(set(candidates)) == len(candidates), "Duplicate scales")
    train = [r for r in rows if not r["holdout"] and "observation" in r]
    _check({r["isotope"][0] for r in train} == {"H", "D"}, "Fit requires all-H and all-D observations")
    scores = []
    for scale in sorted(candidates):
        chi = 0.
        for r in train:
            rates = _kinetics(r, scale)
            if rates is None or rates[0] == 0:
                chi = None
                break
            obs = r["observation"]
            for d in ("forward", "reverse"):
                prediction = rates[0] + r[d+"BathPerS"]
                chi += (math.log(prediction/obs[d+"PerS"])/obs[d+"SigmaLog"])**2
        scores.append(dict(scale=scale, chiSquared=chi))
    valid = [s for s in scores if s["chiSquared"] is not None]
    _check(valid, "No candidate gives identifiable strong-dephasing rates on both endpoints")
    best = min(valid, key=lambda s: s["chiSquared"])
    return dict(splittingScale=best["scale"], trainingIds=[r["id"] for r in train], scores=scores)


def _compare(row, rates, threshold):
    obs = row["observation"]
    if rates is None:
        return dict(status="unscored", observation=obs)
    k, low, high = rates
    out = {}
    # A *single* symmetric contribution must explain both directions.
    lower, upper = 0., math.inf
    for d in ("forward", "reverse"):
        bath = row[d+"BathPerS"]
        measured, sigma = obs[d+"PerS"], obs[d+"SigmaLog"]
        factor = math.exp(threshold*sigma)
        lower = max(lower, measured/factor - bath)
        upper = min(upper, measured*factor - bath)
        prediction = bath+k
        out[d] = dict(measuredPerS=measured, predictedPerS=prediction, sigmaLog=sigma,
                      modelRangePerS=[bath+low, bath+high],
                      residualLogSigma=math.log(measured/prediction)/sigma if prediction else None,
                      excessPerS=measured-prediction)
    if lower > upper:
        status = "incompatibleWithSymmetricChannel"
    elif lower > high:
        status = "positiveExcess"
    elif upper < low:
        status = "overprediction"
    else:
        status = "compatible"
    out["status"] = status
    out["allowedExtraSymmetricPerS"] = ([max(0., lower-high), upper-low]
                                        if lower <= upper and upper >= low else None)
    return out


def _detector(stm, count):
    keys = {"durationS", "sampleHz", "bandwidthHz", "currentAPa", "currentBPa", "noisePa", "seed"}
    _check(type(stm) is dict and stm.keys() <= keys, "Unknown STM setting")
    seed = stm.get("seed", 0)
    _check(type(seed) is int and 0 <= seed < 2**32, "Invalid seed")
    setup = dict(seed=seed, durationS=_number(stm, "durationS", 1e-12, 1e12),
                 sampleHz=_number(stm, "sampleHz", 1e-12, 1e15),
                 bandwidthHz=_number(stm, "bandwidthHz", 1e-12, 1e15),
                 currentAPa=_number(stm, "currentAPa", -1e10, 1e10),
                 currentBPa=_number(stm, "currentBPa", -1e10, 1e10),
                 noisePa=_number(stm, "noisePa", 0, 1e10, 0))
    _check(setup["currentAPa"] != setup["currentBPa"], "STM contrast is zero")
    samples = setup["durationS"]*setup["sampleHz"]
    _check(2 <= samples and samples*count <= 1000000 and abs(samples-round(samples)) < 1e-6,
           "Require integral durationS × sampleHz ≥ 2, at most one million total intervals")
    return setup


def _sample_tail(hz, rc, jump, waiting, state, y, last, contrast, noise,
                 apparent, counts, exposure, true_counts):
    """Evaluate the continuous filter only at jumps and requested times.

    The raw preview is already complete. Beyond it only hysteresis decisions
    are observed. The one-pole map is contractive. If accumulating roundoff
    could affect either threshold, request a scalar replay from the same seed.
    """
    guard = 64*np.finfo(float).eps*(len(noise)+250000)
    intervals = [0,0]
    for start in range(256,len(noise),16384):
        stop = min(start+16384,len(noise))
        t = np.arange(start,stop,dtype=float)/hz
        jumps, states, initial = [last], [state], [y]
        while jump <= t[-1]:
            if len(jumps)>32768:
                return None
            y += (state-y)*(-math.expm1(-rc*(jump-last)))
            true_counts[state] += 1
            if sum(true_counts)>250000:
                return False
            state = 1-state
            last = jump
            jump += waiting(state)
            jumps.append(last)
            states.append(state)
            initial.append(y)
        # A jump at a sample time belongs to the new state. Anchor every
        # interval at the most recent physical jump, including across tiles.
        pos = np.searchsorted(jumps[1:],t,side='right')
        z = np.asarray(initial)[pos]
        dt = t-np.asarray(jumps)[pos]
        signal = z+(np.asarray(states)[pos]-z)*(-np.expm1(-rc*dt))
        signal += noise[start:stop]/contrast
        if np.any((abs(signal-.6)<=guard) | (abs(signal-.4)<=guard)):
            return None
        # Between thresholds the last forced detector state persists.
        forced = np.empty(len(t)+1,dtype=bool)
        forced[0] = apparent
        forced[1:] = signal>=.6
        idx = np.where(forced[1:] | (signal<=.4),np.arange(1,len(t)+1),0)
        np.maximum.accumulate(idx,out=idx)
        detected = forced[idx]
        flips = int(detected[0]!=apparent)+int(np.count_nonzero(detected[1:]!=detected[:-1]))
        counts[apparent] += (flips+1)//2
        counts[1-apparent] += flips//2
        # The interval *ending* in a flip belongs to the old state.
        b = apparent+int(np.count_nonzero(detected[:-1]))
        intervals[0] += len(t)-b
        intervals[1] += b
        apparent = int(detected[-1])
    # Retain the original left-to-right exposure sums down to the last bit.
    for i,n in enumerate(intervals):
        while n:
            length = min(16384,n)
            terms = np.full(length+1,1/hz)
            terms[0] = exposure[i]
            np.cumsum(terms,out=terms)
            exposure[i] = float(terms[-1])
            n -= length
    return True


def _alternating_waits(rng, first, second):
    """Block draws in the same state order, keeping jump times sequential."""
    scale = [1/first,1/second]
    while True:
        yield from rng.exponential(scale,size=(512,2)).ravel().tolist()


def _stm(s, forward, reverse, index, *, batch=True):
    """Sample a continuous-time jump chain through a continuous one-pole filter."""
    total = forward + reverse
    if not total:
        return dict(status="static")
    duration, hz = s["durationS"], s["sampleHz"]
    n = round(duration*hz)
    expected = duration * (2*forward*reverse/total)
    if expected > 200000:
        return dict(status="eventBudgetExceeded", expectedTransitions=expected)
    rng = np.random.default_rng([s["seed"], index, 0])
    readout = np.random.default_rng([s["seed"], index, 1])
    state = int(rng.random() < forward/total)
    jump_rates = [forward, reverse]
    waits = (_alternating_waits(rng,jump_rates[state],jump_rates[1-state])
             if batch and expected>=512 else None)
    def waiting(i):
        if waits is not None:
            return next(waits)
        return rng.exponential(1/jump_rates[i]) if jump_rates[i] else math.inf
    rc = math.tau*s["bandwidthHz"]
    y, last, jump = float(state), 0., waiting(state)
    baseline = s["currentAPa"]
    contrast = s["currentBPa"]-baseline
    noise = readout.normal(0., s["noisePa"], n+1)
    counts, exposure, true_counts = [0, 0], [0., 0.], [0, 0]
    apparent, preview = None, []
    use_tail = batch and n>=1024 and expected<=n
    for i in range(256 if use_tail else n+1):
        t = i/hz
        while jump <= t:
            y += (state-y)*(-math.expm1(-rc*(jump-last)))
            true_counts[state] += 1
            if sum(true_counts) > 250000:
                return dict(status="eventBudgetExceeded", expectedTransitions=expected)
            state = 1-state
            last = jump
            jump += waiting(state)
        y += (state-y)*(-math.expm1(-rc*(t-last)))
        last = t
        signal = y + float(noise[i])/contrast
        if apparent is None:
            apparent = int(signal >= .5)
        else:
            exposure[apparent] += 1/hz
            if (not apparent and signal >= .6) or (apparent and signal <= .4):
                counts[apparent] += 1
                apparent = 1-apparent
        if i < 256:
            preview.append([t, state, baseline+contrast*signal, apparent])
    if use_tail:
        complete = _sample_tail(hz,rc,jump,waiting,state,y,last,contrast,noise,
                                apparent,counts,exposure,true_counts)
        if complete is None:
            return _stm(s,forward,reverse,index,batch=False)
        if not complete:
            return dict(status="eventBudgetExceeded", expectedTransitions=expected)
    return dict(status="simulated", expectedTransitions=expected, trueCountsAB_BA=true_counts,
                detectedCountsAB_BA=counts, apparentExposureS=exposure,
                apparentForwardPerS=counts[0]/exposure[0] if exposure[0] else None,
                apparentReversePerS=counts[1]/exposure[1] if exposure[1] else None,
                previewColumns=["timeS", "trueB", "currentPa", "detectedB"], preview=preview)


def _challenge(job, rows, calibration, threshold):
    """Compare predeclared rate models on identical withheld directions.

    Observation values never enter the model-discrimination ranking. The
    intervals reflect parameter boxes, not a probabilistic confidence level.
    """
    options = job.get("alternatives", [])
    _check(type(options) is list, "alternatives must be a list")
    if not options:
        return None
    _check(len(options)*len(rows) <= 100000, "Split the model comparison into batches")
    available = {r["id"] for r in rows}
    models = [("base", rows, calibration)]
    permitted = {"biasHz", "dephasingPerS", "forwardBathPerS", "reverseBathPerS",
                 "splittingHz", "splittingErrorHz", "biasErrorHz", "dephasingErrorPerS"}
    for alt in options:
        _check(type(alt) is dict and set(alt) == {"name","changes"}, "Expected name and changes")
        name, changes = alt["name"], alt["changes"]
        _check(type(name) is str and 1<=len(name.strip())<=120 and
               all(name != a[0] for a in models), "Use unique model names")
        _check(type(changes) is dict and changes and changes.keys() <= available, "Unknown case to change")
        for values in changes.values():
            _check(type(values) is dict and values and values.keys() <= permitted,
                   "Change only physical input parameters")
        adjusted = [_case({**r, **changes.get(r["id"], {})}) for r in rows]
        try:
            fit = _choose_scale(adjusted, job.get("splittingScaleCandidates"))
        except ValueError:
            # The base job has already validated the observations and candidates.
            # An alternative can move endpoint rates outside the incoherent regime.
            fit = None
        models.append((name, adjusted, fit))
    held = [r["id"] for r in rows if r["holdout"] and "observation" in r]
    diagnostics, predictions = [], {}
    for name, variant, fit in models:
        failed, unscored = [], []
        for r in variant:
            if not r["holdout"]:
                continue
            rates = _kinetics(r, fit["splittingScale"]) if fit else None
            if "observation" in r:
                status = _compare(r, rates, threshold)["status"]
                if status == "unscored":
                    unscored.append(r["id"])
                elif status != "compatible":
                    failed.append(r["id"])
            if rates is not None and "observation" not in r:
                for direction in ("forward","reverse"):
                    offset = r[direction+"BathPerS"]
                    predictions.setdefault((r["id"],direction),[]).append(
                        dict(model=name, rangePerS=[offset+rates[1], offset+rates[2]]))
        verdict = ("unresolved" if not held or unscored or not fit else
                   "mismatch" if failed else "consistentOnHoldouts")
        diagnostics.append(dict(model=name, verdict=verdict, mismatchIds=failed,
                                unscoredIds=unscored, splittingScale=fit["splittingScale"] if fit else None))
    ranked = []
    for (label,direction), estimates in predictions.items():
        if len(estimates)!=len(models):
            continue
        # Smallest gap between any two intervals, zero if a pair overlaps.
        ordered = sorted(x["rangePerS"] for x in estimates)
        width = max(0., min(b[0]-a[1] for a,b in zip(ordered,ordered[1:])))
        ranked.append(dict(id=label, direction=direction, minGapPerS=width, predictions=estimates))
    ranked.sort(key=lambda x: (-x["minGapPerS"],x["id"],x["direction"]))
    return dict(heldOutObservedIds=held, models=diagnostics, tests=ranked,
                nextMeasurement=ranked[0] if ranked and ranked[0]["minGapPerS"]>0 else None)


def calculate(job):
    _check(type(job) is dict and job.get("kind", "tunnelDynamics") == "tunnelDynamics"
           and job.keys() <= {"kind", "cases", "name", "stm", "splittingScaleCandidates",
                              "thresholdSigma", "observationSource", "alternatives"}, "Unexpected dynamics option")
    _check(type(job.get("cases")) is list and 1 <= len(job["cases"]) <= 4096, "Use 1–4096 cases per batch")
    rows = [_case(r) for r in job["cases"]]
    _check(len({r["id"] for r in rows}) == len(rows), "Use unique case ids")
    _check(len({len(r["isotope"]) for r in rows}) == 1, "Use consistent isotope site count")
    source = job.get("observationSource", "")
    _check(type(source) is str and (source.strip() or not any("observation" in r for r in rows)),
           "Identify observationSource, explicitly marking synthetic data")
    threshold = _number(job, "thresholdSigma", .01, 10, 2)
    _check("splittingScaleCandidates" not in job or job["splittingScaleCandidates"] is not None,
           "Provide a candidate list or omit splittingScaleCandidates")
    calibration = _choose_scale(rows, job.get("splittingScaleCandidates"))
    scale = calibration["splittingScale"]
    stm = _detector(job["stm"], len(rows)) if "stm" in job else None
    warnings = ["Phenomenological localized-state model. No ab initio splitting, bath, or STM data were computed.",
                "Agreement cannot identify a mechanism. Rates use a strong-dephasing approximation."]
    if stm and stm["sampleHz"] < 2*stm["bandwidthHz"]:
        warnings.append("STM sampling below twice the detector bandwidth risks severe aliasing.")
    cases, mismatches, scored, unscored = [], [], [], []
    generators = [_parameters(r, scale) for r in rows]
    dynamics = _transients(generators)
    for index, r in enumerate(rows):
        delta, bias, gamma, a, b = params = generators[index]
        rates = _kinetics(r, scale)
        regime = ("bathOnly" if not delta else "incoherent" if rates is not None else
                  "coherent" if gamma == 0 else "dissipativeTransient")
        result = dict(id=r["id"], isotope=r["isotope"], holdout=r["holdout"],
                      parameters={k: v for k, v in r.items() if k.endswith(("PerS", "Hz"))},
                      regime=regime, scaledSplittingHz=delta/math.tau, gamma2PerS=gamma,
                      coherent=next(dynamics), forwardPerS=None, reversePerS=None)
        if rates is not None:
            forward, reverse = a+rates[0], b+rates[0]
            result.update(symmetricPerS=rates[0], symmetricRangePerS=list(rates[1:]),
                          rateApproximationCheck=_pole_check(params, rates[0]),
                          forwardPerS=forward, reversePerS=reverse,
                          stationaryB=forward/(forward+reverse) if forward+reverse else None)
            if stm:
                result["stm"] = _stm(stm, forward, reverse, index)
                if result["stm"]["status"] == "eventBudgetExceeded":
                    warnings.append(r["id"]+": shorten STM duration to stay within the event budget.")
        else:
            warnings.append(r["id"]+": no justified classical rate or telegraph simulation.")
        if "observation" in r:
            comp = result["comparison"] = _compare(r, rates, threshold)
            if comp["status"] == "unscored":
                unscored.append(r["id"])
            else:
                scored.append(r["id"])
                if comp["status"] != "compatible":
                    mismatches.append(r["id"])
        cases.append(result)
    held = [r["id"] for r in rows if r["holdout"]]
    validation = dict(observationSource=source, thresholdSigma=threshold, scoredIds=scored,
                      unscoredIds=unscored, mismatchIds=mismatches, holdoutIds=held,
                      holdoutMismatchIds=[i for i in mismatches if i in held])
    summary = (f"Two-state model, {len(cases)} cases, {len(scored)} rate comparisons, "
               f"{len(mismatches)} mismatches, {len(unscored)} unscored observations.")
    report = dict(format="aether-tunnel-dynamics-v1", kind="tunnelDynamics", summary=summary,
                  calibration=calibration, cases=cases, validation=validation, stmSettings=stm,
                  warnings=warnings)
    if "alternatives" in job:
        report["challenge"] = _challenge(job, rows, calibration, threshold)
    # The propagation block already checks all state norms, time axes and
    # level scalars. Validate the remaining fields without encoding every
    # trajectory a second time before the caller serializes the report.
    json.dumps({**report, "cases":[{k:v for k,v in case.items() if k!="coherent"}
                                   for case in cases]}, allow_nan=False)
    return report
