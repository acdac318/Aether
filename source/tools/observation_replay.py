"""Freeze observation predictions, open references, or audit a prior local archive.

freeze --plan plan.json --predictions predictions.json --out new-directory
unblind --frozen new-directory --digest HEX --measurements measured.json --out report.json
replay --archive PATH --out new-directory

The archive reader parses data only. It never imports archived code or contacts a provider.
"""
import argparse
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bridge"))
import observation_validation as validation


def _write(path, result):
    with path.open("x", encoding="utf-8") as file:
        json.dump(result, file, indent=2, allow_nan=False)


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _reconstruct(spec, hardware):
    """Reconstruct finite-shot readouts and circuit-level TVD from the recorded counts."""
    _require(hardware["status"] == "DONE" and hardware["hardware"] is True, "missing hardware run")
    values, distances = {}, []
    for row, got in zip(spec["rows"], hardware["rows"], strict=True):
        counts = got["counts"]
        _require(got["name"] == row["name"] and set(counts) <= {"00", "01", "10", "11"}
                 and all(type(n) is int and n >= 0 for n in counts.values())
                 and sum(counts.values()) == row["shots"] > 0, "count or shot mismatch")
        prob = [counts.get(f"{k:02b}", 0)/row["shots"] for k in range(4)]
        ideal = row["ideal"]
        _require(len(ideal) == 4 and min(ideal) >= 0 and abs(sum(ideal)-1) < 1e-9,
                 "invalid ideal probabilities")
        distances.append(.5*math.fsum(abs(x-y) for x,y in zip(prob, ideal)))
        if row.get("kind") == "dynamics":
            key = row["label"], row["k"], row["mode_pair"]
            value = math.fsum(p*s for p,s in zip(prob, row["score"], strict=True))
        else:
            key = row["nm"], row["state"]
            value = prob[0]*row["factor"]
        _require(key not in values, "duplicate circuit condition")
        values[key] = value
    return values, dict(circuits=len(values), shots=sum(r["shots"] for r in spec["rows"]),
                        meanCircuitTVD=math.fsum(distances)/len(distances))


def _fraction(values, nm):
    parts = [values[nm, state] for state in range(3)]
    return parts[2]/math.fsum(parts)


def _yield(values, packets, nm):
    rows = [p for p in packets if p["nm"] == nm]
    weights = math.fsum(p["strength"] for p in rows)
    def forecast(p):
        n = len(p["times_fs"])
        return 2/3 * math.fsum(values[p["label"], k, m] for k in range(n-3, n) for m in range(6))
    return math.fsum(p["strength"]*forecast(p) for p in rows)/weights


def _follow_up(read, checked_lock, digest):
    """Keep calibration on earlier measurements separate from the independent series."""
    opened = read("opened-c.json")
    calibration = checked_lock("calibration-lock.json")
    trial = checked_lock("plan-c.json")
    locked = checked_lock("prediction-c-lock.json")
    _require(opened["predictions"] == digest("prediction-c-lock.json")
             and opened["calibration"] == digest("calibration-lock.json")
             and opened["reference_sha256"] == digest("sealed/channels_HI_C.json")
             and datetime.fromisoformat(calibration["utc"]) < datetime.fromisoformat(trial["utc"])
             < datetime.fromisoformat(locked["utc"]) < datetime.fromisoformat(opened["utc"]),
             "inconsistent calibration or follow-up record")
    hardware = read("hardware-c.json")
    _require(hardware["job_id"] == read("job-c.json")["id"]
             and hardware["spec_sha256"] == digest("spec-c.json")
             and hardware["attempt_sha256"] == digest("attempt-c.json")
             and read("attempt-c.json")["plan_sha256"] == digest("plan-c.json"),
             "follow-up provenance mismatch")
    values, evidence = _reconstruct(read("spec-c.json"), hardware)
    model = read("calibration.json")
    ref = read("sealed/channels_HI_C.json")
    _require(ref["units"] == "dimensionless" and ref["species"] == "HI", "wrong follow-up reference")
    observed = {r["wavelength_nm"]:r["value"] for r in ref["rows"]}
    forecasts = read("forecast-c.json")
    _require(len(forecasts) == len(ref["rows"]) == len(observed) == 5
             and {r["nm"] for r in forecasts} == observed.keys(), "incomplete follow-up series")
    errors = {"uncalibrated":[], "calibrated":[], "ideal":[], "measurementInterpolation":[]}
    for row in forecasts:
        nm = row["nm"]
        p = _fraction(values, nm)
        offset = model["intercept"] + model["per_eV"]*(1239.8419843320026/nm-5)
        adjusted = 1/(1+math.exp(-offset)*(1-p)/p)
        _require(max(abs(p-row["new_raw"]), abs(adjusted-row["new_corrected"])) < 1e-12,
                 "follow-up predictions changed")
        for key, predicted in zip(errors, (p, adjusted, row["new_ideal"], row["linear_measurement_only"])):
            errors[key].append(abs(predicted-observed[nm]))
    return dict(hardwareEvidence=evidence, role="separate-validation", calibration="previous HI series",
                experimentReplacementApproved=False, uncertainty="reference standard errors unavailable",
                comparisons={k:dict(n=len(v), mae=math.fsum(v)/len(v), rmse=math.hypot(*v)/math.sqrt(len(v)),
                                    pointInside=sum(x<.05 for x in v)) for k,v in errors.items()})


def replay(archive, directory):
    """Recheck already opened photodissociation records. No new blind trial is claimed."""
    archive, directory = Path(archive).resolve(), Path(directory).resolve()
    _require(not directory.is_relative_to(archive), "write reports outside the source archive")
    def path(name):
        file = (archive / name).resolve()
        _require(file.is_relative_to(archive), "invalid archive path")
        return file
    def read(name):
        return json.loads(path(name).read_bytes())
    def digest(name):
        return hashlib.sha256(path(name).read_bytes()).hexdigest()
    def checked_lock(name):
        data = read(name)
        for key, expected in data["sha256"].items():
            _require(expected == digest(key), "archive digest mismatch for " + key)
        return data
    opened = read("opened.json")
    plan = checked_lock("plan-lock.json")
    locked = checked_lock("prediction-lock.json")
    _require(opened["prediction_sha256"] == digest("prediction-lock.json")
             and opened["plan_sha256"] == digest("plan-lock.json")
             and opened["files"] == plan["sealed"]
             and datetime.fromisoformat(plan["utc"]) < datetime.fromisoformat(locked["utc"])
             < datetime.fromisoformat(opened["utc"]), "inconsistent opening record")
    original = read("forecast.json")
    _require(original["hardware"] is True, "expected hardware forecasts")
    counts, evidence = {}, {}
    for key in ("oo", "hi"):
        hardware = read(f"hardware-{key}.json")
        _require(hardware["job_id"] == read(f"job-{key}.json")["id"]
                 and hardware["spec_sha256"] == digest(f"spec-{key}.json")
                 and hardware["attempt_sha256"] == digest(f"attempt-{key}.json")
                 and read(f"attempt-{key}.json")["plan_sha256"] == digest("plan-lock.json"),
                 "invalid hardware provenance")
        counts[key], evidence[key] = _reconstruct(read(f"spec-{key}.json"), hardware)
    packets = read("oo_model.json")
    cases, predictions, residuals = [], [], []
    def meta(series, nm):
        peroxide = series == "A"
        return dict(id=f"{series}-{float(nm):g}", unit="OH/absorbed photon" if peroxide else "1",
                    observable="OH yield" if peroxide else "I*/(I+I*)",
                    conditions=dict(molecule="H2O2" if peroxide else "HI",
                                    wavelength_nm=float(nm), series=series))
    def add(series, row, value, ideal, reconstructed):
        item = meta(series, row["nm"])
        cases.append(dict(item, role="validation", kind="scalar" if series=="A" else "binary",
                          margin=.20 if series=="A" else .05))
        residuals.append(abs(value-reconstructed))
        predictions.append(dict(item, hardware=dict(value=value, halfwidth=row["halfwidth"]),
                                ideal=dict(value=ideal)))
    for row in original["peroxide"]:
        if row["nm"] in (193, 248):
            add("A", row, row["OH"], row["ideal_OH"], _yield(counts["oo"], packets, row["nm"]))
    for row in original["iodine"]:
        add(row["series"], row, row["fraction"], row["ideal"], _fraction(counts["hi"], row["nm"]))
    _require(max(residuals) < 1e-12 and len(cases) == 28, "reconstructed forecasts differ")
    directory.mkdir(parents=True, exist_ok=False)
    lock = validation.freeze(dict(scope="retrospective", alpha=.05, cases=cases,
                                  sourceLock=opened["prediction_sha256"]), predictions, directory/"audit")
    # Only the pre-registered primary data are read. Keep other sealed studies closed.
    def reference(name):
        _require(digest("sealed/"+name) == plan["sealed"][name], "reference digest mismatch")
        return read("sealed/"+name)
    measured = []
    for dataset in reference("custodian-02.json")["datasets"]:
        for point in dataset["points"]:
            if point["molecule"] == "H2O2" and point["product"] == "OH":
                measured.append(dict(meta("A", point["wavelength_nm"]),
                                     measurement=dict(value=point["value"], halfwidth=point["uncertainty"])))
    for tag in ("B1", "B2"):
        data = reference("channels_HI_"+tag+".json")
        _require(data["species"] == "HI" and data["units"] == "dimensionless"
                 and data["id"] == tag, "unexpected reference conditions")
        for point in data["rows"]:
            error = (data["uncertainty"]["absolute_error_strictly_less_than"]
                     if tag == "B1" else point["error"])
            measured.append(dict(meta(tag, point["wavelength_nm"]),
                                 measurement=dict(value=point["value"], halfwidth=error)))
    report = validation.unblind(directory/"audit", measured, expected_digest=lock["digest"])
    report.update(hardwareEvidence=evidence, maxReconstructionError=max(residuals),
                  note="Published widths are sensitivity inputs only. No known standard errors.")
    if path("opened-c.json").is_file():
        report["followUp"] = _follow_up(read, checked_lock, digest)
    _write(directory/"report.json", report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="action", required=True)
    for name, options in (("freeze", ("plan","predictions")), ("unblind", ("frozen","measurements")),
                          ("replay", ("archive",))):
        sub = commands.add_parser(name)
        for field in (*options, "out"):
            sub.add_argument("--"+field, type=Path, required=True)
        if name == "unblind":
            sub.add_argument("--digest", required=True)
    args = parser.parse_args()
    if args.action == "freeze":
        result = validation.freeze(args.plan, args.predictions, args.out)
    elif args.action == "unblind":
        report = validation.unblind(args.frozen, args.measurements, expected_digest=args.digest)
        _write(args.out, report)
        result = report["summary"]
    else:
        result = replay(args.archive, args.out)["summary"]
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
