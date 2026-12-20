"""Verify the offline benchmark index and comparison archive without network access."""
from hashlib import sha256
import json
import math
from pathlib import Path
import re
from statistics import median

root = Path(__file__).resolve().parents[2]


def resolve(name):
    relative = Path(name) if name.startswith(("docs/", "source/")) else Path("source") / name
    path = (root / relative).resolve()
    if not path.is_relative_to(root) or not path.is_file():
        raise ValueError(f"Missing evidence {name}")
    return path


def check_digest(name, expected):
    digest = sha256(resolve(name).read_bytes()).hexdigest()
    if digest != expected:
        raise ValueError(f"Unexpected digest for {name}: {digest}")


def verify_molecular_runs():
    limits = (2e-10, 2e-10, 1e-8, 1e-10)

    def check_errors(errors):
        if not all(0 <= e < bound for e, bound in zip(errors, limits, strict=True)):
            raise ValueError("NEO energy, RMS width or normalization error exceeds the comparison threshold")

    data = json.loads(resolve("docs/neo102-linux.json").read_bytes())
    if len(data["rows"]) != 9:
        raise ValueError("Incomplete Linux timing table")
    for row in data["rows"]:
        old, new = row["timesMs"]
        if not (len(old) == len(new) == 3 and min(old + new) > 0):
            raise ValueError("Incomplete timing trials")
        if row["speedup"] != [median(old) / median(new)]:
            raise ValueError("Bad median ratio")
        check_errors(row["maxAbsErrors"][-1])
        delta = abs(row["energyHa"][0] - row["energyHa"][-1])
        last = row["trace"][-1]
        if (delta > row["maxAbsErrors"][-1][0] or last["stage"] != "full-verification"
                or not all(0 <= last[k] < 1e-8 for k in ("electronicGradient", "nuclearResidual", "deltaDensity"))):
            raise ValueError("NEO solution did not pass final verification")
    for name, count in (("neo102-scan", 4), ("neo102-enol", 8), ("neo102-cc", 2)):
        scan = json.loads(resolve("docs/" + name + ".json").read_bytes())["scan"]
        if len(scan["frames"]) != count or len(scan["comparisons"]) != 3:
            raise ValueError("Incomplete scan")
        for result in scan["comparisons"]:
            check_errors(result["peak"])
            if "referenceEnergiesHa" in scan:
                errors = [abs((d - h) - value) for (h, d), value in
                          zip(scan["referenceEnergiesHa"], result["shifts"], strict=True)]
                if max(errors) != result["maxIsotopeErrorHa"]:
                    raise ValueError(f"Incorrect difference stored in {name}")
            if (not result["passed"] or result["speedup"] != scan["referenceSeconds"] / result["wallSeconds"]
                    or not 0 <= result["maxIsotopeErrorHa"] < 2e-10
                    or len(result["shifts"]) != len(scan["frames"])):
                raise ValueError(f"Invalid isotope comparison in {name}")
    print("Verified single-point medians, final residuals and H/D scan summaries.")


def verify_light_energies():
    cases = json.loads(resolve("source/tests/neo_lab102.json").read_bytes())
    report = json.loads(resolve("docs/neo-lab-results.json").read_bytes())
    errors, changes = [], []
    for spec, result in zip(cases["single"], report["single"], strict=True):
        if any(result[k] != spec[k] for k in ("basis", "isotope", "sites")):
            raise ValueError("Reference input mismatch")
        errors.append(abs(result["energyHa"] - spec["energyHa"]))
        if not (result["converged"] and result["solver"] == "joint-verified"
                and result["verificationDeltaHa"] < 1e-11 and result["occupiedOverlap"] >= .98
                and max(result["jointResidual"],result["nuclearResidual"],result["deltaDensity"]) < 1e-8):
            raise ValueError("Unverified single-point energy")
    for spec, result in zip(cases["scans"], report["scans"], strict=True):
        if spec["basis"] != result["basis"] or result["solver"] != ["joint-verified"]*8:
            raise ValueError("Unverified scan")
        for ref, row, detail in zip(spec["referenceEnergiesHa"], result["energiesHa"], result["diagnostics"], strict=True):
            errors.extend(abs(a-b) for a,b in zip(ref,row,strict=True))
            changes.append(abs((row[1]-row[0]) - (ref[1]-ref[0])))
            for entry, value in zip(detail, row, strict=True):
                if not (entry["converged"] and value == entry["energyHa"] and
                        entry["verificationDeltaHa"] < 1e-11 and entry["occupiedOverlap"] >= .98
                        and max(entry["jointResidual"], entry["nuclearResidual"], entry["deltaDensity"]) < 1e-8):
                    raise ValueError("Failed final product checks")
    if len(errors) != 45 or len(changes) != 16 or not all(err < 2e-10 for err in errors+changes):
        raise ValueError("Energy-only regression")
    print(f"45 energies and 16 isotope differences verified, max errors {max(errors):.3g} and {max(changes):.3g} Ha.")
    timings = json.loads(resolve("docs/neo-lab-timing.json").read_bytes())
    for spec, result in zip(cases["single"][:7],timings["rows"],strict=True):
        if any(result[k] != spec[k] for k in ("name","isotope","basis")):
            raise ValueError("Timing and energy input mismatch")
        for path in ("damped", "verifiedEnergy", "experimental"):
            trials = result["timesMs"][path]
            if (len(trials)!=3 or min(trials)<=0 or median(trials)!=result["medianMs"][path]
                    or not abs(result["energyHa"][path]-spec["energyHa"]) < 2e-10):
                raise ValueError("Invalid same-host measurement")
        if result["ratio"] != result["medianMs"]["damped"] / result["medianMs"]["verifiedEnergy"]:
            raise ValueError("Timing ratio mismatch")


def verify():
    text = resolve("docs/BENCHMARKS.json").read_text(encoding="utf-8")
    index = json.loads(text)
    names = set(re.findall(r'(?:docs|examples|bridge)/[\w/.-]+\.(?:jsonl?|py|md|txt|svg|csv)\b', text))
    for name in sorted(names):
        resolve(name)
    records = index["records"]
    if not records or len({r["file"] for r in records}) != len(records):
        raise ValueError("Missing or repeated benchmark records")
    for record in records:
        check_digest(record["file"], record["sha256"])
    comparison = index["independentImplementation"]
    check_digest(comparison["database"], comparison["databaseSHA256"])
    report = json.loads(resolve(comparison["source"]).read_text(encoding="utf-8"))
    if report["fileSHA256"] != comparison["databaseSHA256"]:
        raise ValueError("Reference report was produced with a different database")
    database = json.loads(resolve(comparison["database"]).read_text(encoding="utf-8"))
    energies = {row["digest"]: row["energy"] for row in
                (dict(zip(database["fields"], values, strict=True)) for values in database["rows"])}
    differences = []
    for values in report["rows"]:
        row = dict(zip(report["fields"], values, strict=True))
        delta = energies.pop(row["digest"]) - row["energyHa"]
        if not math.isclose(delta, row["nativeMinusPySCFHa"], abs_tol=1.e-15, rel_tol=0.):
            raise ValueError("Incorrect energy difference for " + row["digest"])
        differences.append(abs(delta))
    if (energies or len(differences) != len(database["rows"])
            or len(differences) != report["success"] or report["failed"]
            or max(differences) != report["maxAbsoluteHa"]
            or not math.isclose(math.fsum(differences) / len(differences), report["meanAbsoluteHa"], rel_tol=1.e-12)):
        raise ValueError("The energy rows do not reproduce the archived statistics")
    for key in ("completed", "failed", "maxAbsoluteHa", "meanAbsoluteHa"):
        if comparison[key] != report["success" if key == "completed" else key]:
            raise ValueError(f"Reference report disagrees on {key}")
    print(f"{len(names)} files found, {len(records)} digests and reference database verified.")
    print(f"Archived comparison: {comparison['completed']} completed, {comparison['failed']} failed.")


if __name__ == "__main__":
    verify()
    verify_molecular_runs()
    verify_light_energies()
