import json
from pathlib import Path
data = Path(__file__).resolve().parent / "data"
pair = json.loads((data / "LiH4-out.json").read_bytes())
assert pair["converged"]

def gap(isotope, centre_only):
    pts = pair[isotope]["points"]
    bands = [p["energiesEV"] for p in pts
             if not centre_only or max(map(abs, p["k"])) < 1e-9]
    return min(b[2] for b in bands) - max(b[1] for b in bands)

for centre in (True, False):
    shift = 1000 * (gap("D", centre) - gap("H", centre))
    print("Gamma" if centre else "Full mesh", round(shift, 1), "meV")
