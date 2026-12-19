"""Frozen observation plans and offline comparisons, using only the standard library.

Keep the returned digest with an independent custodian before requesting results.
The digest checks integrity. Local files cannot establish who saw data, or when.
"""
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path
from statistics import NormalDist


_FORMAT = "aether.observation.freeze.v1"
_META = ("id", "observable", "unit", "conditions")
_SOURCES = ("hardware", "ideal")


def _encoded(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False, allow_nan=False,
                      separators=(",", ":")).encode("utf-8")


def _object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate JSON key {key}")
        result[key] = value
    return result


def _load(value):
    if isinstance(value, (str, Path)):
        value = Path(value).read_bytes()
    if not isinstance(value, bytes):
        value = _encoded(value)
    parsed = json.loads(value, object_pairs_hook=_object)
    _encoded(parsed)  # Reject NaNs and infinities, including in conditions.
    return parsed


def _number(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError("a finite number is required")
    return value


def _index(rows):
    if not isinstance(rows, list) or not rows:
        raise ValueError("expected a nonempty array of cases")
    result = {}
    for row in rows:
        if not isinstance(row, dict) or any(not isinstance(row.get(k), str)
                or not row[k].strip() for k in _META[:3]):
            raise ValueError("missing case id, observable or unit")
        if not isinstance(row.get("conditions"), dict) or not row["conditions"]:
            raise ValueError("experimental conditions are required")
        if row["id"] in result:
            raise ValueError("duplicate case id")
        result[row["id"]] = row
    return result


def _check_sample(sample, kind, bins):
    if not isinstance(sample, dict) or not set(sample) <= {"value", "se", "halfwidth"}:
        raise ValueError("expected value with optional se or halfwidth")
    value = sample.get("value")
    if kind == "distribution":
        if (not isinstance(value, list) or len(value) != len(bins) or len(sample) != 1
                or any(not 0 <= _number(v) <= 1 for v in value)
                or abs(math.fsum(value) - 1) > 1e-12):
            raise ValueError("expected normalized probabilities for the registered bins")
    else:
        _number(value)
        if kind == "binary" and not 0 <= value <= 1:
            raise ValueError("expected a fraction between 0 and 1")
        for key in ("se", "halfwidth"):
            if key in sample and _number(sample[key]) < 0:
                raise ValueError("uncertainty must be nonnegative")


def _match(cases, values, prediction):
    rows = _index(values)
    if cases.keys() != rows.keys():
        raise ValueError("coverage differs from the frozen plan")
    for key, case in cases.items():
        row = rows[key]
        fields = _META + (("bins",) if case["kind"] == "distribution" else ())
        if any(_encoded(row.get(k)) != _encoded(case[k]) for k in fields):
            raise ValueError(f"condition, observable, unit or bin mismatch for {key}")
        names = set(row) - set(fields)
        allowed = _SOURCES if prediction else ("measurement",)
        if not names or not names.issubset(allowed):
            raise ValueError(f"invalid data source for {key}")
        for name in names:
            _check_sample(row[name], case["kind"], case.get("bins"))
    return rows


def _validate(plan, predictions):
    if not isinstance(plan, dict) or plan.get("scope") not in ("prospective", "retrospective"):
        raise ValueError("set scope to prospective or retrospective")
    if not 0 < _number(plan.get("alpha")) < .5:
        raise ValueError("alpha must be between zero and one half")
    if plan.get("uncertaintyModel") not in (None, "independent-normal"):
        raise ValueError("unsupported standard-error model")
    cases = _index(plan.get("cases"))
    roles = {}
    for case in cases.values():
        if case.get("role") not in ("calibration", "validation"):
            raise ValueError("label each case calibration or validation")
        if case.get("kind") not in ("scalar", "binary", "distribution"):
            raise ValueError("invalid observable kind")
        margin = _number(case.get("margin"))
        if margin <= 0 or (case["kind"] != "scalar" and margin > 1):
            raise ValueError("invalid equivalence margin")
        if case["kind"] == "distribution":
            bins = case.get("bins")
            if (not isinstance(bins, list) or len(bins) < 2 or
                    any(not isinstance(b, str) or not b for b in bins) or len(set(bins)) != len(bins)):
                raise ValueError("distinct ordered distribution bins are required")
        key = _encoded([case[k] for k in ("observable", "conditions")])
        if key in roles and roles[key] != case["role"]:
            raise ValueError("a calibration condition was reused for validation")
        roles[key] = case["role"]
    return cases, _match(cases, predictions, True)


def freeze(plan, predictions, directory):
    """Write a new immutable-by-convention plan. No measurement argument is accepted."""
    plan, predictions = _load(plan), _load(predictions)
    cases, _ = _validate(plan, predictions)
    payload = _encoded(dict(format=_FORMAT, utc=datetime.now(timezone.utc).isoformat(),
                            plan=plan, predictions=predictions))
    target = Path(directory)
    target.mkdir(parents=True, exist_ok=False)
    with (target / "frozen.json").open("xb") as stream:
        stream.write(payload)
    return dict(digest=hashlib.sha256(payload).hexdigest(), cases=len(cases), scope=plan["scope"])


def _tost(case, a, b, delta, model, alpha, family):
    # Each hypothesis is the intersection of its two one-sided tests.
    # Bonferroni across the family remains conservative for dependent cases.
    if case["role"] != "validation":
        return {"status": "calibration"}
    if delta is None:
        return {"status": "distribution-descriptive-only"}
    if model != "independent-normal" or "se" not in a or "se" not in b:
        return {"status": "insufficient-uncertainty-information"}
    se = math.hypot(a["se"], b["se"])
    if not se:
        return {"status": "zero-combined-standard-error"}
    margin = case["margin"]
    cutoff = alpha / family
    # Survival probabilities from erfc avoid cancellation in the small tail.
    lower = .5 * math.erfc(((delta + margin) / se) / math.sqrt(2))
    upper = .5 * math.erfc(((margin - delta) / se) / math.sqrt(2))
    half = -NormalDist().inv_cdf(cutoff) * se
    passed = max(lower, upper) < cutoff
    return dict(status="equivalent" if passed else "equivalence-not-demonstrated",
                standardError=se, pLower=lower, pUpper=upper, alpha=cutoff,
                adjustedP=min(1., family * max(lower, upper)),
                confidence=1 - 2*cutoff, interval=[delta - half, delta + half])


def _compare(case, left, right, a, b, model, alpha, family):
    x, y = a["value"], b["value"]
    vector = case["kind"] == "distribution"
    differences = [u-v for u,v in zip(x,y)] if vector else [x-y]
    absolute = list(map(abs, differences))
    tvd = (.5 * math.fsum(absolute) if vector else
           absolute[0] if case["kind"] == "binary" else None)
    distance = tvd if vector else absolute[0]
    delta = None if vector else differences[0]
    screen = None
    if "halfwidth" in a and "halfwidth" in b:
        screen = distance + a["halfwidth"] + b["halfwidth"]
    return dict(id=case["id"], role=case["role"], kind=case["kind"],
                observable=case["observable"], unit=case["unit"], conditions=case["conditions"],
                comparison=f"{left}-vs-{right}", difference=delta, margin=case["margin"],
                mae=math.fsum(absolute)/len(absolute),
                rmse=math.hypot(*differences)/math.sqrt(len(differences)),
                tvd=tvd, pointInside=distance < case["margin"], sensitivityDistance=screen,
                sensitivityInside=None if screen is None else screen < case["margin"],
                tost=_tost(case, a, b, delta, model, alpha, family))


def _summaries(rows):
    groups = {}
    for row in rows:
        key = ("role", "observable", "unit", "kind", "comparison")
        groups.setdefault(tuple(row[k] for k in key), []).append(row)
    for group, items in groups.items():
        n = len(items)
        def mean(k):
            if any(row[k] is None for row in items):
                return None
            return math.fsum(row[k] for row in items)/n
        yield dict(zip(key, group), n=n, mae=mean("mae"), meanTVD=mean("tvd"),
                   rmse=math.hypot(*(r["rmse"] for r in items))/math.sqrt(n),
                   pointInside=sum(r["pointInside"] for r in items),
                   sensitivityEvaluable=sum(r["sensitivityInside"] is not None for r in items),
                   sensitivityInside=sum(r["sensitivityInside"] is True for r in items),
                   tostEquivalent=sum(r["tost"]["status"] == "equivalent" for r in items))


def unblind(directory, measurements, *, expected_digest):
    """Verify the externally held digest before loading the reference JSON file."""
    raw = (Path(directory) / "frozen.json").read_bytes()
    if hashlib.sha256(raw).hexdigest() != expected_digest:
        raise ValueError("frozen plan or predictions changed")
    frozen = _load(raw)
    if frozen.get("format") != _FORMAT:
        raise ValueError("unknown frozen format")
    plan = frozen["plan"]
    cases, forecasts = _validate(plan, frozen["predictions"])
    observations = _load(measurements)
    digest = hashlib.sha256(_encoded(observations)).hexdigest()
    if plan.get("measurementDigest", digest) != digest:
        raise ValueError("measurement digest mismatch")
    measured = _match(cases, observations, False)
    comparisons = []
    for key, case in cases.items():
        row = forecasts[key]
        for source in _SOURCES:
            if source in row:
                comparisons.append((case, source, "measurement", row[source], measured[key]["measurement"]))
        if all(name in row for name in _SOURCES):
            comparisons.append((case, "hardware", "ideal", row["hardware"], row["ideal"]))
    family = sum(case["role"] == "validation" for case,*_ in comparisons)
    rows = [_compare(*c, plan.get("uncertaintyModel"), plan["alpha"], family) for c in comparisons]
    return dict(format="aether.observation.report.v1", scope=plan["scope"],
                digest=expected_digest, measurementDigest=digest, frozenUTC=frozen["utc"],
                alpha=plan["alpha"], adjustment="Bonferroni", familySize=family,
                uncertaintyModel=plan.get("uncertaintyModel"), summary=list(_summaries(rows)),
                rows=rows, independentBlindingVerified=False, experimentReplacementApproved=False)
