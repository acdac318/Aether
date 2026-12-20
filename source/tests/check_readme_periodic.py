"""Run from the checkout root after pip install, with no network or data downloads."""
import json
import math
from pathlib import Path

import aether_research as ae


def main():
    job = json.loads(Path("source/examples/periodic-neo.json").read_text(encoding="utf-8"))
    result = ae.crystal_study(job)
    shift = result["deltaGapMeV"]
    difference = 1000 * (result["D"]["gapEV"] - result["H"]["gapEV"])
    print(f"LiH/LiD   D − H = {shift:+.6f} meV")
    print("SCF convergence", result["converged"])
    print("Physical convergence", result["physicalConvergence"])
    assert result["converged"] is True
    assert result["physicalConvergence"] == "unresolved"
    assert math.isclose(shift, difference, abs_tol=1e-8, rel_tol=0)
    # Regression on the bundled 2×2×2 calculation, not an experimental tolerance.
    assert math.isclose(shift, 74.597, abs_tol=0.01, rel_tol=0)
    for isotope in ("H", "D"):
        site = result[isotope]["sites"][0]
        assert math.isclose(site["normalization"], 1.0, abs_tol=1e-7, rel_tol=0)
    assert result["D"]["sites"][0]["rmsA"] < result["H"]["sites"][0]["rmsA"]


if __name__ == "__main__":
    main()
