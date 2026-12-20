"""Three-atom angle in a finite molecular geometry. No third-party modules."""
import json
import math
import sys


def analyze(job):
    if job.get("format") != "aether.job.v1":
        raise ValueError("Expected aether.job.v1")
    if any(job.get("pbc", [])):
        raise ValueError("Choose an unwrapped isolated molecule for this example")
    atoms = job["atoms"]
    options = job.get("parameters", {})
    if not isinstance(options, dict) or set(options)-{"i", "center", "k", "unit", "distances"}:
        raise ValueError("Unknown angle option")
    i, j, k = options.get("i", 2), options.get("center", 1), options.get("k", 3)
    unit = options.get("unit", "deg")
    distances = options.get("distances", True)
    if unit not in ("deg", "rad") or type(distances) is not bool:
        raise ValueError("Select deg or rad and a boolean distances flag")
    if not all(type(v) is int and 1 <= v <= len(atoms) for v in (i, j, k)) or len({i, j, k}) != 3:
        raise ValueError("Select three distinct atom numbers starting at one")

    def point(n):
        xyz = tuple(atoms[n-1][a] for a in "xyz")
        if not all(type(x) in (float, int) and -1e6 <= x <= 1e6 for x in xyz):
            raise ValueError("Expected finite Cartesian coordinates in angstrom")
        return xyz

    a, b, c = map(point, (i, j, k))
    u = [x-y for x, y in zip(a, b)]
    v = [x-y for x, y in zip(c, b)]
    left = math.hypot(*u)
    right = math.hypot(*v)
    if min(left, right) < 1e-10:
        raise ValueError("The center must not coincide with an outer atom")
    cross = [u[p]*v[q]-u[q]*v[p] for p, q in ((1, 2), (2, 0), (0, 1))]
    angle = math.atan2(math.hypot(*cross), sum(x*y for x, y in zip(u, v)))
    if unit == "deg":
        angle = math.degrees(angle)
    result = {"format": "aether.result.v1", "summary": f"Angle {i}–{j}–{k} = {angle:.6f} {unit}",
              "values": {"angle": angle, "unit": unit}}
    if distances:
        result["table"] = {"columns": ["Atom", "Center", "Distance (Å)"],
                           "rows": [[i, j, left], [k, j, right]]}
    return result


if __name__ == "__main__":
    try:
        print(json.dumps(analyze(json.load(sys.stdin.buffer)), allow_nan=False))
    except (ValueError, TypeError, KeyError, IndexError, AttributeError, OverflowError) as exc:
        print(str(exc), file=sys.stderr)
        raise SystemExit(1)
